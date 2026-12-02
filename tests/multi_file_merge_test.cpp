#include "individual/MultiFileMerge.h"

#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

MultiFileMerge::FamRecords makeFam(const std::vector<std::string>& fid,
                                   const std::vector<std::string>& fa,
                                   const std::vector<int>& sex,
                                   const std::vector<double>& pheno) {
    MultiFileMerge::FamRecords records;
    records.fid = fid;
    records.pid = {"I0", "I1"};
    records.faId = fa;
    records.moId = {"0", "0"};
    records.sex = sex;
    records.pheno = pheno;
    return records;
}

bool testUpdateKeepInitializes() {
    const auto records = makeFam({"F1", "F1"}, {"0", "0"}, {1, 2}, {1.0, 2.0});
    MultiFileMerge::FamRecords merged;
    std::map<std::string, int> idMap;
    std::vector<int> keep;
    const int count = MultiFileMerge::updateKeep(records, "a.fam", merged, idMap, keep);
    return check(count == 2, "initial keep count differs") &&
           check(merged.fid == std::vector<std::string>{"F1", "F1"}, "merged fid differs") &&
           check(keep == std::vector<int>{0, 1}, "initial keep differs") &&
           check(idMap == std::map<std::string, int>{{"F1:I0", 0}, {"F1:I1", 1}}, "id map differs");
}

bool testUpdateKeepConsistentSecondPass() {
    const auto records = makeFam({"F1", "F1"}, {"0", "0"}, {1, 2}, {1.0, 2.0});
    MultiFileMerge::FamRecords merged = records;
    std::map<std::string, int> idMap{{"F1:I0", 0}, {"F1:I1", 1}};
    std::vector<int> keep{0, 1};
    const int count = MultiFileMerge::updateKeep(records, "b.fam", merged, idMap, keep);
    return check(count == 2, "second pass changed the count") &&
           check(merged.fid.size() == 2, "second pass changed the records");
}

MultiFileMerge::BimRecords makeBim(const std::vector<std::string>& names,
                                   const std::vector<int>& chr,
                                   const std::vector<int>& bp) {
    MultiFileMerge::BimRecords records;
    records.chr = chr;
    records.snpId = names;
    records.genetDst = {0.0, 0.0};
    records.bp = bp;
    records.allele1 = {"A", "A"};
    records.allele2 = {"G", "G"};
    return records;
}

bool testUpdateIncludeAppends() {
    auto records = makeBim({"rs1", "rs2"}, {1, 1}, {100, 200});
    MultiFileMerge::BimRecords merged;
    std::map<std::string, std::string> perChr;
    MultiFileMerge::updateInclude(records, 0, perChr, merged);
    return check(merged.snpId == std::vector<std::string>{"rs1", "rs2"}, "merged SNP names differ") &&
           check(merged.chr == std::vector<int>{1, 1}, "merged chromosomes differ") &&
           check(merged.bp == std::vector<int>{100, 200}, "merged positions differ") &&
           check(perChr == std::map<std::string, std::string>{{"rs1", "0:0"}, {"rs2", "0:1"}},
                 "per-chr positions differ");
}

bool testUpdateIncludeRenamesDuplicate() {
    auto first = makeBim({"rs1", "rs2"}, {1, 1}, {100, 200});
    MultiFileMerge::BimRecords merged;
    std::map<std::string, std::string> perChr;
    MultiFileMerge::updateInclude(first, 0, perChr, merged);
    auto second = makeBim({"rs1", "rs3"}, {2, 2}, {300, 400});
    MultiFileMerge::updateInclude(second, 1, perChr, merged);
    return check(second.snpId[0] == "chr3:300:AG", "duplicate SNP was not renamed") &&
           check(perChr.at("chr3:300:AG") == "1:0", "renamed position differs") &&
           check(merged.snpId == std::vector<std::string>({"rs1", "rs2", "chr3:300:AG", "rs3"}),
                 "merged names after rename differ");
}

bool testPruneChrMap() {
    std::map<std::string, std::string> chrMap{{"a", "0:0"}, {"b", "0:1"}, {"c", "1:0"}};
    MultiFileMerge::pruneChrMap(chrMap, {{"a", 0}});
    return check(chrMap == std::map<std::string, std::string>{{"a", "0:0"}},
                 "pruned chr map differs");
}

bool testRetrieveSnp() {
    std::vector<std::vector<std::pair<int, int>>> rsnp;
    MultiFileMerge::retrieveSnp({{"a", "1:2"}, {"b", "0:1"}, {"c", "1:0"}},
                                {{"a", 5}, {"b", 3}, {"c", 7}}, rsnp, 2);
    return check(rsnp.size() == 2, "file count differs") &&
           check(rsnp[0] == std::vector<std::pair<int, int>>{{1, 3}}, "first file pairs differ") &&
           check(rsnp[1] == std::vector<std::pair<int, int>>{{0, 7}, {2, 5}},
                 "second file pairs differ");
}

bool testRetrieveSnpEmpty() {
    std::vector<std::vector<std::pair<int, int>>> rsnp{{}};
    MultiFileMerge::retrieveSnp({}, {}, rsnp, 1);
    return check(rsnp.size() == 1 && rsnp[0].empty(), "empty retrieval is not a no-op");
}

} // namespace

int main() {
    bool ok = true;
    ok = testUpdateKeepInitializes() && ok;
    ok = testUpdateKeepConsistentSecondPass() && ok;
    ok = testUpdateIncludeAppends() && ok;
    ok = testUpdateIncludeRenamesDuplicate() && ok;
    ok = testPruneChrMap() && ok;
    ok = testRetrieveSnp() && ok;
    ok = testRetrieveSnpEmpty() && ok;
    if (!ok) return 1;
    std::cout << "multi_file_merge tests passed" << std::endl;
    return 0;
}
