#include "data/individual/MultiFileMerge.h"

#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

#ifndef _WIN32
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

#ifndef _WIN32
// update_keep reports an inconsistent fam file through LOGGER.e, which exits
// the process, so each rejection runs in a child process.
template <typename Callable>
bool rejected_in_child(Callable action, const char* message) {
    const pid_t child = fork();
    if (child < 0) {
        std::cerr << message << std::endl;
        return false;
    }
    if (child == 0) {
        action();
        _exit(0);
    }
    int status = 0;
    const bool rejected =
        waitpid(child, &status, 0) == child && WIFEXITED(status) && WEXITSTATUS(status) != 0;
    if (!rejected) std::cerr << message << std::endl;
    return rejected;
}
#endif

multi_file_merge::FamRecords make_fam(const std::vector<std::string>& fid,
                                      const std::vector<std::string>& fa,
                                      const std::vector<int>& sex,
                                      const std::vector<double>& pheno) {
    multi_file_merge::FamRecords records;
    records.fid_ = fid;
    records.pid_ = {"I0", "I1"};
    records.fa_id_ = fa;
    records.mo_id_ = {"0", "0"};
    records.sex_ = sex;
    records.pheno_ = pheno;
    return records;
}

bool test_update_keep_initializes() {
    const auto records = make_fam({"F1", "F1"}, {"0", "0"}, {1, 2}, {1.0, 2.0});
    multi_file_merge::FamRecords merged;
    std::map<std::string, int> id_map;
    std::vector<int> keep;
    const int count = multi_file_merge::update_keep(records, "a.fam", merged, id_map, keep);
    return check(count == 2, "initial keep count differs") &&
           check(merged.fid_ == std::vector<std::string>{"F1", "F1"}, "merged fid differs") &&
           check(keep == std::vector<int>{0, 1}, "initial keep differs") &&
           check(id_map == std::map<std::string, int>{{"F1:I0", 0}, {"F1:I1", 1}}, "id map differs");
}

bool test_update_keep_consistent_second_pass() {
    const auto records = make_fam({"F1", "F1"}, {"0", "0"}, {1, 2}, {1.0, 2.0});
    multi_file_merge::FamRecords merged = records;
    std::map<std::string, int> id_map{{"F1:I0", 0}, {"F1:I1", 1}};
    std::vector<int> keep{0, 1};
    const int count = multi_file_merge::update_keep(records, "b.fam", merged, id_map, keep);
    return check(count == 2, "second pass changed the count") &&
           check(merged.fid_.size() == 2, "second pass changed the records");
}

multi_file_merge::BimRecords make_bim(const std::vector<std::string>& names,
                                      const std::vector<int>& chr,
                                      const std::vector<int>& bp) {
    multi_file_merge::BimRecords records;
    records.chr_ = chr;
    records.snp_id_ = names;
    records.genet_dst_ = {0.0, 0.0};
    records.bp_ = bp;
    records.allele1_ = {"A", "A"};
    records.allele2_ = {"G", "G"};
    return records;
}

bool test_update_include_appends() {
    auto records = make_bim({"rs1", "rs2"}, {1, 1}, {100, 200});
    multi_file_merge::BimRecords merged;
    std::map<std::string, std::string> per_chr;
    multi_file_merge::update_include(records, 0, per_chr, merged);
    return check(merged.snp_id_ == std::vector<std::string>{"rs1", "rs2"}, "merged SNP names differ") &&
           check(merged.chr_ == std::vector<int>{1, 1}, "merged chromosomes differ") &&
           check(merged.bp_ == std::vector<int>{100, 200}, "merged positions differ") &&
           check(per_chr == std::map<std::string, std::string>{{"rs1", "0:0"}, {"rs2", "0:1"}},
                 "per-chr positions differ");
}

bool test_update_include_renames_duplicate() {
    auto first = make_bim({"rs1", "rs2"}, {1, 1}, {100, 200});
    multi_file_merge::BimRecords merged;
    std::map<std::string, std::string> per_chr;
    multi_file_merge::update_include(first, 0, per_chr, merged);
    auto second = make_bim({"rs1", "rs3"}, {2, 2}, {300, 400});
    multi_file_merge::update_include(second, 1, per_chr, merged);
    return check(second.snp_id_[0] == "chr3:300:AG", "duplicate SNP was not renamed") &&
           check(per_chr.at("chr3:300:AG") == "1:0", "renamed position differs") &&
           check(merged.snp_id_ == std::vector<std::string>({"rs1", "rs2", "chr3:300:AG", "rs3"}),
                 "merged names after rename differ");
}

bool test_prune_chr_map() {
    std::map<std::string, std::string> chr_map{{"a", "0:0"}, {"b", "0:1"}, {"c", "1:0"}};
    multi_file_merge::prune_chr_map(chr_map, {{"a", 0}});
    return check(chr_map == std::map<std::string, std::string>{{"a", "0:0"}},
                 "pruned chr map differs");
}

bool test_retrieve_snp() {
    std::vector<std::vector<std::pair<int, int>>> rsnp;
    multi_file_merge::retrieve_snp({{"a", "1:2"}, {"b", "0:1"}, {"c", "1:0"}},
                                   {{"a", 5}, {"b", 3}, {"c", 7}}, rsnp, 2);
    return check(rsnp.size() == 2, "file count differs") &&
           check(rsnp[0] == std::vector<std::pair<int, int>>{{1, 3}}, "first file pairs differ") &&
           check(rsnp[1] == std::vector<std::pair<int, int>>{{0, 7}, {2, 5}},
                 "second file pairs differ");
}

bool test_retrieve_snp_empty() {
    std::vector<std::vector<std::pair<int, int>>> rsnp{{}};
    multi_file_merge::retrieve_snp({}, {}, rsnp, 1);
    return check(rsnp.size() == 1 && rsnp[0].empty(), "empty retrieval is not a no-op");
}

#ifndef _WIN32
template <typename Mutate>
bool second_pass_rejected(Mutate mutate, const char* message) {
    return rejected_in_child([mutate] {
        auto records = make_fam({"F1", "F1"}, {"0", "0"}, {1, 2}, {1.0, 2.0});
        auto merged = make_fam({"F1", "F1"}, {"0", "0"}, {1, 2}, {1.0, 2.0});
        std::map<std::string, int> id_map{{"F1:I0", 0}, {"F1:I1", 1}};
        std::vector<int> keep{0, 1};
        mutate(records, merged);
        multi_file_merge::update_keep(records, "b.fam", merged, id_map, keep);
    },
                             message);
}

bool test_update_keep_rejects_inconsistent_files() {
    bool ok = rejected_in_child([] {
        auto records = make_fam({"F1", "F1"}, {"0", "0"}, {1, 2}, {1.0, 2.0});
        records.pid_ = {"I0", "I0"};
        multi_file_merge::FamRecords merged;
        std::map<std::string, int> id_map;
        std::vector<int> keep;
        multi_file_merge::update_keep(records, "a.fam", merged, id_map, keep);
    },
                                "duplicated individual IDs were accepted");
    ok = second_pass_rejected([](auto& records, auto&) { records.fa_id_[0] = "9"; },
                              "inconsistent paternal ID was accepted") &&
         ok;
    ok = second_pass_rejected([](auto& records, auto&) { records.mo_id_[0] = "9"; },
                              "inconsistent maternal ID was accepted") &&
         ok;
    ok = second_pass_rejected([](auto& records, auto&) { records.sex_[0] = 4; },
                              "inconsistent gender was accepted") &&
         ok;
    ok = second_pass_rejected([](auto& records, auto&) { records.pheno_[0] = 9.0; },
                              "inconsistent phenotype was accepted") &&
         ok;
    ok = second_pass_rejected([](auto& records, auto&) {
             records.pid_ = {"I1", "I0"};
             records.sex_ = {2, 1};
             records.pheno_ = {2.0, 1.0};
         },
                              "reordered individuals were accepted") &&
         ok;
    ok = second_pass_rejected([](auto& records, auto&) { records.pid_ = {"I9", "I1"}; },
                              "an unexpected individual ID was accepted") &&
         ok;
    return ok;
}
#endif

} // namespace

int main() {
    bool ok = true;
    ok = test_update_keep_initializes() && ok;
    ok = test_update_keep_consistent_second_pass() && ok;
    ok = test_update_include_appends() && ok;
    ok = test_update_include_renames_duplicate() && ok;
    ok = test_prune_chr_map() && ok;
    ok = test_retrieve_snp() && ok;
    ok = test_retrieve_snp_empty() && ok;
#ifndef _WIN32
    ok = test_update_keep_rejects_inconsistent_files() && ok;
#endif
    if (!ok) return 1;
    std::cout << "multi_file_merge tests passed" << std::endl;
    return 0;
}
