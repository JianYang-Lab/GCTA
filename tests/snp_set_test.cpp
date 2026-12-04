#include "data/individual/SnpSet.h"

#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

snp_set::ParseResult parse_text(
    const std::string& text, const std::map<std::string, int>& genotype_name_map) {
    std::istringstream input(text);
    return snp_set::parse(input, genotype_name_map);
}

std::vector<std::string> read_name_list_text(const std::string& text) {
    std::istringstream input(text);
    return snp_set::read_name_list(input);
}

bool test_terminators_and_ordering() {
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const snp_set::ParseResult result = parse_text(
        "\talpha rs2\nrs1 END \n beta\trs3\nend\n", genotype_name_map);
    return check(result.set_names_ == std::vector<std::string>{"alpha", "beta"},
                 "END/end set names differ") &&
           check(result.snp_sets_ == std::vector<std::vector<std::string>>{{"rs2", "rs1"}, {"rs3"}},
                 "whitespace tokenization or candidate order differs") &&
           check(result.snp_names_ == std::vector<std::string>{"rs2", "rs1", "rs3"},
                 "global SNP order differs");
}

bool test_pending_final_set_is_discarded() {
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    const snp_set::ParseResult result = parse_text(
        "complete rs1 END pending rs2 rs3", genotype_name_map);
    return check(result.set_names_ == std::vector<std::string>{"complete"},
                 "pending final set name was retained") &&
           check(result.snp_sets_ == std::vector<std::vector<std::string>>{{"rs1"}},
                 "pending final set SNPs were retained") &&
           check(result.snp_names_ == std::vector<std::string>{"rs1"},
                 "pending final set contributed global SNPs");
}

bool test_empty_input_and_repeated_terminators() {
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}, {"rs2", 1}};
    const snp_set::ParseResult empty = parse_text("", genotype_name_map);
    const snp_set::ParseResult terminators = parse_text(" \nEND\tend END\n", genotype_name_map);
    const snp_set::ParseResult result = parse_text(
        "END end first rs1 END END end second rs2 end", genotype_name_map);
    return check(empty.set_names_.empty() && empty.snp_sets_.empty() && empty.snp_names_.empty(),
                 "empty input produced output") &&
           check(terminators.set_names_.empty() && terminators.snp_sets_.empty() &&
                     terminators.snp_names_.empty(),
                 "terminators with empty token buffers produced output") &&
           check(result.set_names_ == std::vector<std::string>{"first", "second"},
                 "repeated terminators changed set names") &&
           check(result.snp_sets_ == std::vector<std::vector<std::string>>{{"rs1"}, {"rs2"}},
                 "repeated terminators changed set contents") &&
           check(result.snp_names_ == std::vector<std::string>{"rs1", "rs2"},
                 "repeated terminators changed global SNPs");
}

bool test_per_set_dedupe_and_unmatched_snps() {
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}, {"rs2", 1}};
    const snp_set::ParseResult result = parse_text(
        "set rs2 outside rs1 rs2 outside rs2 rs1 END", genotype_name_map);
    return check(result.set_names_ == std::vector<std::string>{"set"},
                 "deduplicated set name differs") &&
           check(result.snp_sets_ == std::vector<std::vector<std::string>>{{"rs2", "rs1"}},
                 "per-set dedupe or first-candidate order differs") &&
           check(result.snp_names_ == std::vector<std::string>{"rs2", "rs1"},
                 "an unmatched or duplicate candidate entered the global SNP list");
}

bool test_empty_sets_and_duplicate_names() {
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}, {"rs2", 1}};
    const snp_set::ParseResult result = parse_text(
        "empty END duplicate missing END duplicate rs1 END duplicate rs2 END", genotype_name_map);
    return check(result.set_names_ == std::vector<std::string>{"empty", "duplicate", "duplicate", "duplicate"},
                 "empty sets or duplicate set names were not retained") &&
           check(result.snp_sets_ == std::vector<std::vector<std::string>>{{}, {}, {"rs1"}, {"rs2"}},
                 "empty set or duplicate-name contents differ") &&
           check(result.snp_names_ == std::vector<std::string>{"rs1", "rs2"},
                 "empty or unmatched-only sets contributed global SNPs");
}

bool test_read_name_list_ordering() {
    const std::vector<std::string> names = read_name_list_text("rs3\nrs1\nrs2\n");
    return check(names == std::vector<std::string>{"rs3", "rs1", "rs2"},
                 "readNameList name order differs");
}

bool test_read_name_list_first_token_only() {
    const std::vector<std::string> names =
        read_name_list_text("rs1 extra fields here\nrs2\tother\nrs3 rs4 rs5\n");
    return check(names == std::vector<std::string>{"rs1", "rs2", "rs3"},
                 "readNameList did not keep exactly the first token per line");
}

bool test_read_name_list_leading_whitespace_and_blank_lines() {
    const std::vector<std::string> names =
        read_name_list_text("   rs1 trailing\n\t\n \t \n\trs2\n  rs3\n");
    return check(names == std::vector<std::string>{"rs1", "rs2", "rs3"},
                 "leading whitespace or blank lines changed readNameList names");
}

bool test_read_name_list_final_line_without_newline() {
    const std::vector<std::string> names = read_name_list_text("rs1\nrs2 discarded fields");
    return check(names == std::vector<std::string>{"rs1", "rs2"},
                 "final line without newline was not read as one name");
}

bool test_read_name_list_empty_input() {
    return check(read_name_list_text("").empty(), "empty input produced names") &&
           check(read_name_list_text(" \n\t \n").empty(),
                 "whitespace-only input produced names");
}

bool test_global_adjacent_unique_only() {
    const std::map<std::string, int> genotype_name_map{{"rs1", 0}, {"rs2", 1}};
    const snp_set::ParseResult result = parse_text(
        "one rs1 END two rs1 END three rs2 END four rs1 END five rs2 END", genotype_name_map);
    return check(result.snp_sets_ == std::vector<std::vector<std::string>>{
                                         {"rs1"}, {"rs1"}, {"rs2"}, {"rs1"}, {"rs2"}},
                 "global adjacent-unique test changed per-set SNPs") &&
           check(result.snp_names_ == std::vector<std::string>{"rs1", "rs2", "rs1", "rs2"}, "global SNPs were not limited to adjacent-duplicate removal");
}

} // namespace

int main() {
    const bool passed = test_terminators_and_ordering() &&
                        test_pending_final_set_is_discarded() &&
                        test_empty_input_and_repeated_terminators() &&
                        test_per_set_dedupe_and_unmatched_snps() &&
                        test_empty_sets_and_duplicate_names() &&
                        test_global_adjacent_unique_only() &&
                        test_read_name_list_ordering() &&
                        test_read_name_list_first_token_only() &&
                        test_read_name_list_leading_whitespace_and_blank_lines() &&
                        test_read_name_list_final_line_without_newline() &&
                        test_read_name_list_empty_input();
    if (!passed) return 1;
    std::cout << "SnpSet tests passed" << std::endl;
    return 0;
}
