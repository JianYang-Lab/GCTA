#include "data/summary/SummaryFile.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>
#include <cstdlib>
#include <string>
#include <sys/types.h>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_strings(const std::vector<std::string>& actual,
                   const std::vector<std::string>& expected,
                   const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool check_map(const std::map<std::string, int>& actual,
               const std::map<std::string, int>& expected,
               const std::string& label) {
    return check(actual == expected, label + " differ");
}

bool check_ints(const std::vector<int>& actual,
                const std::vector<int>& expected,
                const std::string& label) {
    return check(actual == expected, label + " differ");
}

std::filesystem::path case_path(const std::string& name) {
    static int case_index = 0;
    return std::filesystem::temp_directory_path() /
           ("gcta_summary_freq_" + std::to_string(case_index++) + "_" + name);
}

std::string read_file_bytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(input)),
                       std::istreambuf_iterator<char>());
}

std::vector<std::string> read_txt(const std::string& contents,
                                  std::map<std::string, int>& snp_name_map,
                                  double threshold,
                                  const std::string& filename = "summary.ma") {
    std::istringstream input(contents);
    return summary_file::read_snp_list_txt(input, filename, snp_name_map, threshold);
}

std::vector<std::string> read_gz(const std::string& contents,
                                 std::map<std::string, int>& snp_name_map,
                                 double threshold,
                                 const std::string& filename = "summary.ma.gz") {
    std::istringstream input(contents);
    return summary_file::read_snp_list_gz(input, filename, snp_name_map, threshold);
}

template <typename Scalar>
struct SingleTraitColumns {
    std::vector<std::string> snp_a1_;
    std::vector<std::string> snp_a2_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snp_freq_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snp_b_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snp_se_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snp_pval_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> snp_n_;
    std::vector<bool> snp_flag_;
};

template <typename Scalar>
SingleTraitColumns<Scalar> make_single_trait_columns(int size) {
    SingleTraitColumns<Scalar> columns;
    for (int i = 0; i < size; i++) {
        columns.snp_a1_.push_back("a1-" + std::to_string(i));
        columns.snp_a2_.push_back("a2-" + std::to_string(i));
    }
    columns.snp_freq_.resize(size);
    columns.snp_b_.resize(size);
    columns.snp_se_.resize(size);
    columns.snp_pval_.resize(size);
    columns.snp_n_.resize(size);
    columns.snp_freq_.setConstant(static_cast<Scalar>(-7));
    columns.snp_b_.setConstant(static_cast<Scalar>(-7));
    columns.snp_se_.setConstant(static_cast<Scalar>(-7));
    columns.snp_pval_.setConstant(static_cast<Scalar>(-7));
    columns.snp_n_.setConstant(static_cast<Scalar>(-7));
    columns.snp_flag_.assign(size, false);
    return columns;
}

template <typename Scalar>
double read_single_txt(const std::string& contents,
                       const std::map<std::string, int>& id_map,
                       SingleTraitColumns<Scalar>& columns,
                       const std::string& filename = "summary.ma") {
    std::istringstream input(contents);
    return summary_file::read_single_trait_txt<Scalar>(
        input, filename, id_map, columns.snp_a1_, columns.snp_a2_,
        columns.snp_freq_, columns.snp_b_, columns.snp_se_, columns.snp_pval_,
        columns.snp_n_, columns.snp_flag_);
}

template <typename Scalar>
double read_single_gz(const std::string& contents,
                      const std::map<std::string, int>& id_map,
                      SingleTraitColumns<Scalar>& columns,
                      const std::string& filename = "summary.ma.gz") {
    std::istringstream input(contents);
    return summary_file::read_single_trait_gz<Scalar>(
        input, filename, id_map, columns.snp_a1_, columns.snp_a2_,
        columns.snp_freq_, columns.snp_b_, columns.snp_se_, columns.snp_pval_,
        columns.snp_n_, columns.snp_flag_);
}

template <typename Scalar>
bool check_scalar_column(const Eigen::Matrix<Scalar, Eigen::Dynamic, 1>& actual,
                         const std::vector<double>& expected,
                         const std::string& label) {
    if (actual.size() != static_cast<Eigen::Index>(expected.size())) {
        return check(false, label + " size differs");
    }
    for (Eigen::Index i = 0; i < actual.size(); i++) {
        const auto index = static_cast<std::size_t>(i);
        if (std::isnan(expected[index])) {
            if (!std::isnan(static_cast<double>(actual(i)))) {
                std::cerr << label << " at " << i << " should be NaN" << std::endl;
                return false;
            }
        } else if (actual(i) != static_cast<Scalar>(expected[index])) {
            std::cerr << label << " at " << i << ": " << actual(i)
                      << " != " << expected[index] << std::endl;
            return false;
        }
    }
    return true;
}

template <typename Scalar>
bool check_single_trait_result(const SingleTraitColumns<Scalar>& columns,
                               double actual_median, double expected_median,
                               const std::vector<std::string>& expected_a1,
                               const std::vector<std::string>& expected_a2,
                               const std::vector<double>& expected_freq,
                               const std::vector<double>& expected_b,
                               const std::vector<double>& expected_se,
                               const std::vector<double>& expected_pval,
                               const std::vector<double>& expected_n,
                               const std::vector<bool>& expected_flag,
                               const std::string& label) {
    bool ok = true;
    if (actual_median != expected_median) {
        std::cerr << label << " median " << actual_median
                  << " != " << expected_median << std::endl;
        ok = false;
    }
    ok = check_strings(columns.snp_a1_, expected_a1, label + " A1") && ok;
    ok = check_strings(columns.snp_a2_, expected_a2, label + " A2") && ok;
    ok = check_scalar_column(columns.snp_freq_, expected_freq, label + " frequency") && ok;
    ok = check_scalar_column(columns.snp_b_, expected_b, label + " b") && ok;
    ok = check_scalar_column(columns.snp_se_, expected_se, label + " se") && ok;
    ok = check_scalar_column(columns.snp_pval_, expected_pval, label + " p-value") && ok;
    ok = check_scalar_column(columns.snp_n_, expected_n, label + " N") && ok;
    ok = check(columns.snp_flag_ == expected_flag, label + " flag differs") && ok;
    return ok;
}

bool test_init_meta_snp_map_order() {
    std::map<std::string, int> snp_name_map = {{"stale", 9}};
    std::vector<std::string> snp_name = {"stale"};
    std::vector<int> remain_snp = {9};
    summary_file::init_meta_snp_map({"rs3", "rs1", "rs2"}, snp_name_map, snp_name, remain_snp);

    return check_map(snp_name_map, {{"rs3", 0}, {"rs1", 1}, {"rs2", 2}},
                     "init meta SNP map") &&
           check_ints(remain_snp, {0, 1, 2}, "init meta remaining SNPs") &&
           check_strings(snp_name, {"rs3", "rs1", "rs2"}, "init meta SNP names");
}

bool test_init_meta_snp_map_empty() {
    std::map<std::string, int> snp_name_map = {{"stale", 9}};
    std::vector<std::string> snp_name = {"stale"};
    std::vector<int> remain_snp = {9};
    summary_file::init_meta_snp_map({}, snp_name_map, snp_name, remain_snp);

    return check_map(snp_name_map, {}, "empty init meta SNP map") &&
           check_ints(remain_snp, {}, "empty init meta remaining SNPs") &&
           check_strings(snp_name, {}, "empty init meta SNP names");
}

bool test_update_meta_snp_reorder() {
    std::map<std::string, int> snp_name_map = {{"stale", 9}};
    std::vector<std::string> snp_name = {"rsA", "rsB", "rsC"};
    std::vector<int> snp_remain = {2, 0};
    summary_file::update_meta_snp(snp_name_map, snp_name, snp_remain);

    return check_strings(snp_name, {"rsC", "rsA"}, "update meta SNP names") &&
           check_ints(snp_remain, {0, 1}, "update meta remaining SNPs") &&
           check_map(snp_name_map, {{"rsC", 0}, {"rsA", 1}}, "update meta SNP map");
}

bool test_update_meta_snp_empty() {
    std::map<std::string, int> snp_name_map = {{"stale", 9}};
    std::vector<std::string> snp_name;
    std::vector<int> snp_remain;
    summary_file::update_meta_snp(snp_name_map, snp_name, snp_remain);

    return check_strings(snp_name, {}, "empty update meta SNP names") &&
           check_ints(snp_remain, {}, "empty update meta remaining SNPs") &&
           check_map(snp_name_map, {}, "empty update meta SNP map");
}

bool test_update_mtcojo_snp_rm_stable() {
    std::map<std::string, int> snp_id_map = {{"rsA", 2}, {"rsB", 0}, {"rsC", 1}};
    std::vector<int> remain_snp_indx = {7, 8, 9};
    summary_file::update_mtcojo_snp_rm({"rsB", "unknown"}, snp_id_map, remain_snp_indx);

    return check_map(snp_id_map, {{"rsA", 2}, {"rsC", 1}}, "update MTCOJO SNP map") &&
           check_ints(remain_snp_indx, {1, 2}, "update MTCOJO remaining indices");
}

bool test_update_mtcojo_snp_rm_empty() {
    std::map<std::string, int> empty_map;
    std::vector<int> remain_snp_indx = {7};
    summary_file::update_mtcojo_snp_rm({}, empty_map, remain_snp_indx);
    bool ok = check_map(empty_map, {}, "empty update MTCOJO SNP map") &&
              check_ints(remain_snp_indx, {}, "empty update MTCOJO remaining indices");

    std::map<std::string, int> kept_map = {{"rsA", 0}, {"rsB", 1}};
    std::vector<int> kept_indices;
    summary_file::update_mtcojo_snp_rm({}, kept_map, kept_indices);
    ok = check_map(kept_map, {{"rsA", 0}, {"rsB", 1}}, "kept update MTCOJO SNP map") && ok;
    ok = check_ints(kept_indices, {0, 1}, "kept update MTCOJO remaining indices") && ok;
    return ok;
}

bool test_txt_rows() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 A G 0.2 0.2 0.3 0.5 100\n"
        "rs1 A G 0.1 0.2 0.3 0.001 100\n"
        "rs3 A G 0.3 0.2 0.3 0.2 100\n";
    std::map<std::string, int> snp_name_map = {{"rs0", 7}, {"rs2", 3}};
    const std::vector<std::string> snp_list = read_txt(contents, snp_name_map, 0.05);

    return check_strings(snp_list, {"rs1", "rs2", "rs1", "rs3"}, "txt SNP list") &&
           check_map(snp_name_map, {{"rs0", 7}, {"rs1", 2}, {"rs2", 3}}, "txt SNP map");
}

bool test_txt_missing_values() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rsDot A G 0.1 0.2 0.3 . 100\n"
        "rsNA A G 0.1 0.2 0.3 NA 100\n"
        "rsNAN A G 0.1 0.2 0.3 NAN 100\n"
        "rsPrefix A G 0.1 0.2 0.3 0.02junk 100\n"
        "rsExponent A G 0.1 0.2 0.3 1e-3tail 100\n";
    std::map<std::string, int> snp_name_map;
    const std::vector<std::string> snp_list = read_txt(contents, snp_name_map, 0.05);

    return check_strings(snp_list,
                         {"rsDot", "rsNA", "rsNAN", "rsPrefix", "rsExponent"},
                         "txt missing-value SNP list") &&
           check_map(snp_name_map, {{"rsPrefix", 0}, {"rsExponent", 1}},
                     "txt missing-value SNP map");
}

bool test_txt_header_only() {
    std::map<std::string, int> snp_name_map = {{"rs0", 4}};
    const std::vector<std::string> snp_list =
        read_txt("SNP A1 A2 freq b se p N\n", snp_name_map, 0.05);

    return check_strings(snp_list, {}, "txt header-only SNP list") &&
           check_map(snp_name_map, {{"rs0", 4}}, "txt header-only SNP map");
}

bool test_gz_rows() {
    const std::string contents =
        "SNP A1 A2 freq b se p N extra\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100 trailing\n"
        "rs2 A G 0.2 0.2 0.3 0.5 100 extra\n"
        "rs3 A G 0.3 0.2 0.3 0.001 100\n"
        "rs1 A G 0.1 0.2 0.3 0.0001 100\n"
        "rsDot A G 0.1 0.2 0.3 . 100\n";
    std::map<std::string, int> snp_name_map = {{"rs0", 7}};
    const std::vector<std::string> snp_list = read_gz(contents, snp_name_map, 0.05);

    return check_strings(snp_list, {"rs1", "rs2", "rs3", "rs1", "rsDot"},
                         "gz SNP list") &&
           check_map(snp_name_map, {{"rs0", 7}, {"rs1", 1}, {"rs3", 2}},
                     "gz SNP map");
}

bool test_gz_skips_unterminated_final_row() {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n"
        "rs2 A G 0.2 0.2 0.3 0.02 100";
    std::map<std::string, int> snp_name_map;
    const std::vector<std::string> snp_list = read_gz(contents, snp_name_map, 0.05);

    return check_strings(snp_list, {"rs1"}, "gz unterminated SNP list") &&
           check_map(snp_name_map, {{"rs1", 0}}, "gz unterminated SNP map");
}

bool test_gz_overlong_row_is_read() {
    const std::string long_name = "rs2" + std::string(1200, 'x');
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.1 0.2 0.3 0.01 100\n" +
        long_name + " A G 0.2 0.2 0.3 0.02 100\n"
                    "rs3 A G 0.3 0.2 0.3 0.02 100\n";
    std::map<std::string, int> snp_name_map;
    const std::vector<std::string> snp_list = read_gz(contents, snp_name_map, 0.05);

    return check_strings(snp_list, {"rs1", long_name, "rs3"},
                         "gz overlong SNP list") &&
           check_map(snp_name_map, {{"rs1", 0}, {long_name, 1}, {"rs3", 2}},
                     "gz overlong SNP map");
}

bool test_gz_header_only() {
    std::map<std::string, int> snp_name_map = {{"rs0", 4}};
    const std::vector<std::string> snp_list =
        read_gz("SNP A1 A2 freq b se p N\n", snp_name_map, 0.05);

    return check_strings(snp_list, {}, "gz header-only SNP list") &&
           check_map(snp_name_map, {{"rs0", 4}}, "gz header-only SNP map");
}

template <typename Scalar>
bool test_single_trait_txt_known_and_unknown(const std::string& precision) {
    const std::string label = "single-trait txt known/unknown " + precision;
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 a g 0.25 0.5 0.125 0.01 64\n"
        "rs9 t c 0.75 0.2 0.1 0.02 10\n"
        "rs2 c t 0.5 0.25 0.25 0.03 32\n";
    const std::map<std::string, int> id_map = {{"rs1", 1}, {"rs2", 0}};
    auto columns = make_single_trait_columns<Scalar>(3);
    const double median = read_single_txt(contents, id_map, columns);

    return check_single_trait_result(columns, median, 0.75,
                                     {"C", "A", "a1-2"}, {"T", "G", "a2-2"},
                                     {0.5, 0.25, -7}, {0.25, 0.5, -7},
                                     {0.25, 0.125, -7}, {0.03, 0.01, -7},
                                     {32, 64, -7}, {true, true, false}, label);
}

template <typename Scalar>
bool test_single_trait_gz_known_and_unknown(const std::string& precision) {
    const std::string label = "single-trait gz known/unknown " + precision;
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 a g 0.25 0.5 0.125 0.01 64\n"
        "rs9\n"
        "rs2 c t 0.5 0.25 0.25 0.03 32\n";
    const std::map<std::string, int> id_map = {{"rs1", 1}, {"rs2", 0}};
    auto columns = make_single_trait_columns<Scalar>(3);
    const double median = read_single_gz(contents, id_map, columns);

    return check_single_trait_result(columns, median, 0.75,
                                     {"C", "A", "a1-2"}, {"T", "G", "a2-2"},
                                     {0.5, 0.25, -7}, {0.25, 0.5, -7},
                                     {0.25, 0.125, -7}, {0.03, 0.01, -7},
                                     {32, 64, -7}, {true, true, false}, label);
}

template <typename Scalar>
bool test_single_trait_medians(const std::string& precision) {
    const std::string header = "SNP A1 A2 freq b se p N\n";
    const std::string row1 = "rs1 A G 0.25 0.5 0.125 0.01 64\n";
    const std::string row2 = "rs2 A G 0.5 0.25 0.25 0.03 32\n";
    const std::string row3 = "rs3 A G 0.125 0.5 0.0625 0.02 128\n";
    const std::map<std::string, int> id_map = {{"rs1", 0}, {"rs2", 1}, {"rs3", 2}};
    struct MedianCase {
        const char* name_;
        std::string rows_;
        double expected_;
    };
    const MedianCase cases[] = {
        {"rs1", row1, 0.46875},
        {"rs2", row2, 1.03125},
        {"rs3", row3, 0.1640625},
        {"two", row1 + row2, 0.75},
        {"three", row1 + row2 + row3, 0.46875},
    };

    bool ok = true;
    for (const auto& median_case : cases) {
        auto txt_columns = make_single_trait_columns<Scalar>(3);
        const double txt_median = read_single_txt(header + median_case.rows_, id_map, txt_columns);
        ok = check(txt_median == median_case.expected_,
                   "single-trait txt " + std::string(median_case.name_) + " median " + precision + " differs") &&
             ok;

        auto gz_columns = make_single_trait_columns<Scalar>(3);
        const double gz_median = read_single_gz(header + median_case.rows_, id_map, gz_columns);
        ok = check(gz_median == median_case.expected_,
                   "single-trait gz " + std::string(median_case.name_) + " median " + precision + " differs") &&
             ok;
    }
    return ok;
}

template <typename Scalar>
bool test_single_trait_sentinels(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64\n"
        "rs2 A G NA 0.5 0.125 0.01 64\n"
        "rs3 A G 0.5 . 0.25 0.03 32\n"
        "rs4 A G 0.125 0.5 NAN 0.01 128\n"
        "rs5 A G 0.25 0.5 0.125 . 64\n"
        "rs6 A G . NA NAN . NA\n";
    const std::map<std::string, int> id_map = {
        {"rs1", 0}, {"rs2", 1}, {"rs3", 2}, {"rs4", 3}, {"rs5", 4}, {"rs6", 5}};
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> expected_freq = {0.25, nan_value, 0.5, 0.125, 0.25, nan_value};
    const std::vector<double> expected_b = {0.5, 0.5, nan_value, 0.5, 0.5, nan_value};
    const std::vector<double> expected_se = {0.125, 0.125, 0.25, nan_value, 0.125, nan_value};
    const std::vector<double> expected_pval = {0.01, 0.01, 0.03, 0.01, nan_value, nan_value};
    const std::vector<double> expected_n = {64, 64, 32, 128, 64, nan_value};
    const std::vector<std::string> expected_a1(6, "A");
    const std::vector<std::string> expected_a2(6, "G");
    const std::vector<bool> expected_flag(6, true);

    bool ok = true;
    auto txt_columns = make_single_trait_columns<Scalar>(6);
    const double txt_median = read_single_txt(contents, id_map, txt_columns);
    ok = check_single_trait_result(txt_columns, txt_median, 0.46875,
                                   expected_a1, expected_a2, expected_freq, expected_b,
                                   expected_se, expected_pval, expected_n, expected_flag,
                                   "single-trait txt sentinels " + precision) &&
         ok;

    auto gz_columns = make_single_trait_columns<Scalar>(6);
    const double gz_median = read_single_gz(contents, id_map, gz_columns);
    ok = check_single_trait_result(gz_columns, gz_median, 0.46875,
                                   expected_a1, expected_a2, expected_freq, expected_b,
                                   expected_se, expected_pval, expected_n, expected_flag,
                                   "single-trait gz sentinels " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_single_trait_gz_trailing_columns(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N extra\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64 trailing\n"
        "rs2 A G 0.5 0.25 0.25 0.03 32\n";
    const std::map<std::string, int> id_map = {{"rs1", 0}, {"rs2", 1}};
    auto columns = make_single_trait_columns<Scalar>(2);
    const double median = read_single_gz(contents, id_map, columns);

    return check_single_trait_result(columns, median, 0.75,
                                     {"A", "A"}, {"G", "G"},
                                     {0.25, 0.5}, {0.5, 0.25},
                                     {0.125, 0.25}, {0.01, 0.03},
                                     {64, 32}, {true, true},
                                     "single-trait gz trailing columns " + precision);
}

template <typename Scalar>
bool test_single_trait_gz_skips_unterminated_final_row(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64\n"
        "rs2 A G 0.5 0.25 0.25 0.03 32";
    const std::map<std::string, int> id_map = {{"rs1", 0}, {"rs2", 1}};
    auto columns = make_single_trait_columns<Scalar>(2);
    const double median = read_single_gz(contents, id_map, columns);

    return check_single_trait_result(columns, median, 0.46875,
                                     {"A", "a1-1"}, {"G", "a2-1"},
                                     {0.25, -7}, {0.5, -7},
                                     {0.125, -7}, {0.01, -7},
                                     {64, -7}, {true, false},
                                     "single-trait gz unterminated final row " + precision);
}

template <typename Scalar>
bool test_single_trait_gz_overlong_row_is_read(const std::string& precision) {
    const std::string long_name = "rs2" + std::string(1200, 'x');
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs1 A G 0.25 0.5 0.125 0.01 64\n" +
        long_name + " A G 0.5 0.25 0.25 0.03 32\n"
                    "rs3 A G 0.125 0.5 0.0625 0.02 128\n";
    const std::map<std::string, int> id_map = {
        {"rs1", 0}, {long_name, 1}, {"rs3", 2}};
    auto columns = make_single_trait_columns<Scalar>(3);
    const double median = read_single_gz(contents, id_map, columns);

    return check_single_trait_result(columns, median, 0.46875,
                                     {"A", "A", "A"}, {"G", "G", "G"},
                                     {0.25, 0.5, 0.125}, {0.5, 0.25, 0.5},
                                     {0.125, 0.25, 0.0625}, {0.01, 0.03, 0.02},
                                     {64, 32, 128}, {true, true, true},
                                     "single-trait gz overlong row " + precision);
}

template <typename Scalar>
bool test_single_trait_no_known_snps(const std::string& precision) {
    const std::string contents =
        "SNP A1 A2 freq b se p N\n"
        "rs9 T C 0.75 0.2 0.1 0.02 10\n";
    const std::map<std::string, int> id_map = {{"rs1", 0}, {"rs2", 1}};
    const std::vector<std::string> expected_a1 = {"a1-0", "a1-1"};
    const std::vector<std::string> expected_a2 = {"a2-0", "a2-1"};
    const std::vector<double> expected_values = {-7, -7};
    const std::vector<bool> expected_flag = {false, false};

    bool ok = true;
    auto txt_columns = make_single_trait_columns<Scalar>(2);
    const double txt_median = read_single_txt(contents, id_map, txt_columns);
    ok = check_single_trait_result(txt_columns, txt_median, 0.0,
                                   expected_a1, expected_a2, expected_values, expected_values,
                                   expected_values, expected_values, expected_values, expected_flag,
                                   "single-trait txt no known SNPs " + precision) &&
         ok;

    auto gz_columns = make_single_trait_columns<Scalar>(2);
    const double gz_median = read_single_gz(contents, id_map, gz_columns);
    ok = check_single_trait_result(gz_columns, gz_median, 0.0,
                                   expected_a1, expected_a2, expected_values, expected_values,
                                   expected_values, expected_values, expected_values, expected_flag,
                                   "single-trait gz no known SNPs " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_single_trait_readers(const std::string& precision) {
    bool ok = true;
    ok = test_single_trait_txt_known_and_unknown<Scalar>(precision) && ok;
    ok = test_single_trait_gz_known_and_unknown<Scalar>(precision) && ok;
    ok = test_single_trait_medians<Scalar>(precision) && ok;
    ok = test_single_trait_sentinels<Scalar>(precision) && ok;
    ok = test_single_trait_gz_trailing_columns<Scalar>(precision) && ok;
    ok = test_single_trait_gz_skips_unterminated_final_row<Scalar>(precision) && ok;
    ok = test_single_trait_gz_overlong_row_is_read<Scalar>(precision) && ok;
    ok = test_single_trait_no_known_snps<Scalar>(precision) && ok;
    return ok;
}

template <typename Scalar>
struct FreqOrderFixture {
    std::vector<std::string> names_;
    std::map<std::string, int> snp_name_map_;
    std::vector<double> ref_freq_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> meta_freq_;
    std::vector<int> remain_;
    std::vector<std::vector<bool>> snp_flag_;

    FreqOrderFixture()
        : ref_freq_(40, 0.5), meta_freq_(40, 1),
          snp_flag_(1, std::vector<bool>(40, true)) {
        for (int i = 0; i < 40; i++) {
            names_.push_back("rs" + std::to_string(i));
            snp_name_map_[names_.back()] = i;
            meta_freq_(i, 0) = static_cast<Scalar>(0.25);
        }
        // Binary-exact values keep the threshold comparison identical for
        // float and double: rs3 sits exactly on the threshold, rs13 exceeds
        // it through the summary value and rs21 only through the halved
        // reference value.
        meta_freq_(3, 0) = static_cast<Scalar>(0.75);
        meta_freq_(13, 0) = static_cast<Scalar>(0.875);
        meta_freq_(21, 0) = static_cast<Scalar>(0.9375);
        ref_freq_[21] = 0.625;
        remain_ = {21, 3, 13};
        for (int i = 0; i < 40; i++) {
            if (i != 3 && i != 13 && i != 21) remain_.push_back(i);
        }
    }

    std::vector<std::string> run(const std::string& outfile_name) const {
        return summary_file::remove_freq_diff_snps<Scalar>(
            names_, remain_, snp_name_map_, ref_freq_, meta_freq_, snp_flag_, 1, 0.5,
            outfile_name);
    }
};

template <typename Scalar>
bool test_freq_diff_exclusions(const std::string& precision) {
    const std::string label = "freq-diff exclusions " + precision;
    const Scalar nan_value = std::numeric_limits<Scalar>::quiet_NaN();
    bool ok = true;

    {
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> meta_freq(1, 1);
        meta_freq(0, 0) = static_cast<Scalar>(0.9);
        const std::filesystem::path outfile = case_path("freq-absent-reference");
        const auto result = summary_file::remove_freq_diff_snps<Scalar>(
            {"rsMiss"}, {0}, {}, {0.8}, meta_freq, {{true}}, 1, 0.45,
            outfile.string());
        ok = check_strings(result, {}, label + " absent reference") && ok;
        ok = check(!std::filesystem::exists(outfile.string() + ".freq.badsnps"),
                   label + " absent reference wrote a file") &&
             ok;
    }

    {
        Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> meta_freq(2, 3);
        meta_freq(0, 0) = static_cast<Scalar>(0.2);
        meta_freq(0, 1) = static_cast<Scalar>(0.9);
        meta_freq(0, 2) = nan_value;
        meta_freq(1, 0) = static_cast<Scalar>(0.6);
        meta_freq(1, 1) = static_cast<Scalar>(0.9);
        meta_freq(1, 2) = nan_value;
        const std::filesystem::path outfile = case_path("freq-flags-nan");
        const auto result = summary_file::remove_freq_diff_snps<Scalar>(
            {"rsFlag", "rsSingle"}, {0, 1}, {{"rsFlag", 0}}, {0.2},
            meta_freq, {{true, true}, {false, false}, {true, true}}, 3, 0.11,
            outfile.string());
        ok = check_strings(result, {}, label + " flags and NaN") && ok;
        ok = check(!std::filesystem::exists(outfile.string() + ".freq.badsnps"),
                   label + " flags and NaN wrote a file") &&
             ok;
    }

    return ok;
}

template <typename Scalar>
bool test_freq_diff_threshold_order(const std::string& precision) {
    const std::string label = "freq-diff threshold order " + precision;
    const FreqOrderFixture<Scalar> fixture;
    const std::filesystem::path outfile = case_path("freq-threshold-order");
    const std::string bad_snp_file = outfile.string() + ".freq.badsnps";
    const auto result = fixture.run(outfile.string());

    bool ok = check_strings(result, {"rs21", "rs13"}, label + " result");
    ok = check(read_file_bytes(bad_snp_file) == "rs21\nrs13\n",
               label + " file bytes") &&
         ok;
    std::filesystem::remove(bad_snp_file);
    return ok;
}

template <typename Scalar>
struct BadSnpFixture {
    std::vector<std::string> snp_name_;
    std::vector<int> snp_remain_;
    std::vector<std::vector<bool>> snp_flag_;
    std::vector<std::vector<std::string>> snp_a1_;
    std::vector<std::vector<std::string>> snp_a2_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snp_freq_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snp_b_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snp_se_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snp_pval_;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> snp_n_;
    std::map<std::string, int> plink_snp_name_map_;
    std::vector<std::string> snp_ref_a1_;
    std::vector<std::string> snp_ref_a2_;

    BadSnpFixture(const std::vector<std::string>& names, int npheno)
        : snp_name_(names), snp_remain_(names.size()),
          snp_flag_(npheno, std::vector<bool>(names.size(), false)),
          snp_a1_(npheno, std::vector<std::string>(names.size())),
          snp_a2_(npheno, std::vector<std::string>(names.size())),
          snp_freq_(names.size(), npheno),
          snp_b_(names.size(), npheno),
          snp_se_(names.size(), npheno),
          snp_pval_(names.size(), npheno),
          snp_n_(names.size(), npheno) {
        for (std::size_t i = 0; i < names.size(); i++)
            snp_remain_[i] = static_cast<int>(i);
    }

    void set(int snp, int trait, const std::string& a1, const std::string& a2,
             double freq, double beta, double se, double pvalue, double sample_size,
             bool flagged = true) {
        snp_flag_[trait][snp] = flagged;
        snp_a1_[trait][snp] = a1;
        snp_a2_[trait][snp] = a2;
        snp_freq_(snp, trait) = static_cast<Scalar>(freq);
        snp_b_(snp, trait) = static_cast<Scalar>(beta);
        snp_se_(snp, trait) = static_cast<Scalar>(se);
        snp_pval_(snp, trait) = static_cast<Scalar>(pvalue);
        snp_n_(snp, trait) = static_cast<Scalar>(sample_size);
    }

    std::vector<std::string> run(int ntarget, int ncovar,
                                 const std::string& outfile_name) {
        return summary_file::remove_bad_snps<Scalar>(
            snp_name_, snp_remain_, snp_flag_, snp_a1_, snp_a2_, snp_freq_, snp_b_,
            snp_se_, snp_pval_, snp_n_, plink_snp_name_map_, snp_ref_a1_, snp_ref_a2_,
            ntarget, ncovar, outfile_name);
    }
};

template <typename Scalar>
bool test_bad_snp_reference_alignment(const std::string& precision) {
    const std::string label = "bad-snp reference alignment " + precision;
    BadSnpFixture<Scalar> fixture({"rsFlip"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.plink_snp_name_map_ = {{"rsFlip", 1}};
    fixture.snp_ref_a1_ = {"C", "G"};
    fixture.snp_ref_a2_ = {"T", "A"};
    const std::filesystem::path outfile = case_path("bad-snp-ref-align");
    const auto result = fixture.run(1, 0, outfile.string());

    bool ok = check_strings(result, {}, label + " result");
    ok = check(fixture.snp_b_(0, 0) == static_cast<Scalar>(-0.5),
               label + " beta") &&
         ok;
    ok = check(fixture.snp_freq_(0, 0) == static_cast<Scalar>(0.75),
               label + " frequency") &&
         ok;
    ok = check(fixture.snp_a1_[0][0] == "G" && fixture.snp_a2_[0][0] == "A",
               label + " alleles") &&
         ok;
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_bad_snp_reference_index_zero(const std::string& precision) {
    const std::string label = "bad-snp reference index zero " + precision;
    BadSnpFixture<Scalar> fixture({"rsZero"}, 2);
    fixture.set(0, 0, "C", "T", 0.9, 0.3, 0.25, 0.04, 500, false);
    fixture.set(0, 1, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.plink_snp_name_map_ = {{"rsZero", 0}};
    fixture.snp_ref_a1_ = {"G"};
    fixture.snp_ref_a2_ = {"A"};
    const std::filesystem::path outfile = case_path("bad-snp-ref-zero");
    const auto result = fixture.run(1, 1, outfile.string());

    bool ok = check_strings(result, {}, label + " result");
    // The reference pair (G/A) is reversed, so the covariate flips and the
    // unfilled target is restored from the reference pair and the flipped
    // covariate frequency.
    ok = check(fixture.snp_b_(0, 1) == static_cast<Scalar>(-0.5),
               label + " beta") &&
         ok;
    ok = check(fixture.snp_freq_(0, 1) == static_cast<Scalar>(0.75),
               label + " frequency") &&
         ok;
    ok = check(fixture.snp_a1_[1][0] == "G" && fixture.snp_a2_[1][0] == "A",
               label + " alleles") &&
         ok;
    ok = check(fixture.snp_a1_[0][0] == "G" && fixture.snp_a2_[0][0] == "A",
               label + " restored alleles") &&
         ok;
    ok = check(fixture.snp_freq_(0, 0) == static_cast<Scalar>(0.75),
               label + " restored frequency") &&
         ok;
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_bad_snp_missing_and_multiallelic(const std::string& precision) {
    const std::string label = "bad-snp missing and multiallelic " + precision;
    const Scalar nan_value = std::numeric_limits<Scalar>::quiet_NaN();
    BadSnpFixture<Scalar> fixture(
        {"rsNanB", "rsNanSe", "rsNanPval", "rsNanN", "rsTinySe", "rsMulti"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snp_b_(0, 0) = nan_value;
    fixture.set(1, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snp_se_(1, 0) = nan_value;
    fixture.set(2, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snp_pval_(2, 0) = nan_value;
    fixture.set(3, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snp_n_(3, 0) = nan_value;
    fixture.set(4, 0, "A", "G", 0.25, 0.5, 5e-7, 0.01, 1000);
    fixture.set(5, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.plink_snp_name_map_ = {{"rsMulti", 1}};
    fixture.snp_ref_a1_ = {"C", "A"};
    fixture.snp_ref_a2_ = {"T", "C"};
    const std::filesystem::path outfile = case_path("bad-snp-missing");
    const std::string bad_snp_file = outfile.string() + ".badsnps";
    const auto result = fixture.run(1, 0, outfile.string());

    bool ok = check_strings(result,
                            {"rsMulti", "rsNanB", "rsNanN", "rsNanPval",
                             "rsNanSe", "rsTinySe"},
                            label + " result");
    ok = check(read_file_bytes(bad_snp_file) ==
                   "rsNanB\nrsNanSe\nrsNanPval\nrsNanN\nrsTinySe\nrsMulti\n",
               label + " file bytes") &&
         ok;
    std::filesystem::remove(bad_snp_file);
    return ok;
}

template <typename Scalar>
bool test_bad_snp_first_trait_restoration(const std::string& precision) {
    const std::string label = "bad-snp first trait restoration " + precision;
    BadSnpFixture<Scalar> fixture({"rsRestore"}, 3);
    fixture.set(0, 0, "C", "T", 0.9, 0.3, 0.25, 0.04, 500, false);
    fixture.set(0, 1, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.set(0, 2, "A", "G", 0.5, -0.25, 0.2, 0.02, 1000);
    const std::filesystem::path outfile = case_path("bad-snp-restore");
    const auto result = fixture.run(1, 2, outfile.string());

    bool ok = check_strings(result, {}, label + " result");
    ok = check(fixture.snp_a1_[0][0] == "A" && fixture.snp_a2_[0][0] == "G",
               label + " alleles") &&
         ok;
    ok = check(fixture.snp_freq_(0, 0) == static_cast<Scalar>(0.5),
               label + " frequency") &&
         ok;
    ok = check(fixture.snp_b_(0, 0) == static_cast<Scalar>(0.3),
               label + " beta untouched") &&
         ok;
    ok = check(fixture.snp_a1_[1][0] == "A" && fixture.snp_a2_[1][0] == "G",
               label + " first trait alleles") &&
         ok;
    ok = check(fixture.snp_a1_[2][0] == "A" && fixture.snp_a2_[2][0] == "G",
               label + " last trait alleles") &&
         ok;
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

#ifndef _WIN32
std::string strip_ansi(std::string text) {
    std::string clean;
    for (std::size_t i = 0; i < text.size();) {
        if (text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while (i < text.size() && text[i] != 'm') i++;
            if (i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

std::string txt_fatal(const std::string& filename, int line_number) {
    return "Error: the GWAS summary data file [" + filename +
           "] should be in GCTA-COJO format, line " + std::to_string(line_number) + ".\n"
                                                                                    "An error occurs, please check the options or data\n";
}

std::string gz_fatal(const std::string& filename, int line_number, const std::string& row) {
    return "Error: Failed to read [" + filename + "]. An error occurs in line " +
           std::to_string(line_number) + "," + row + "\n"
                                                     "An error occurs, please check the options or data\n";
}

bool expect_exit(const std::function<void()>& action,
                 const std::string& expected,
                 const std::string& label,
                 bool expect_failure) {
    static int case_index = 0;
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_summary_file_" + std::to_string(getpid()) + "_" +
                       std::to_string(case_index++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        action();
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for " + label);
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)),
                               std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    if (!check(WIFEXITED(status), label + " did not exit normally")) return false;
    const bool failed = WEXITSTATUS(status) != 0;
    if (failed != expect_failure) {
        return check(false, expect_failure ? label + " was accepted" : label + " failed");
    }
    if (strip_ansi(contents) == expected) return true;
    std::cerr << label << " diagnostic differs\nexpected:\n[" << expected
              << "]\nactual:\n[" << strip_ansi(contents) << "]" << std::endl;
    return false;
}

bool expect_fatal(const std::function<void()>& action,
                  const std::string& expected,
                  const std::string& label) {
    return expect_exit(action, expected, label, true);
}

bool expect_success_output(const std::function<void()>& action,
                           const std::string& expected,
                           const std::string& label) {
    return expect_exit(action, expected, label, false);
}

bool test_fatal_duplicate_meta_snp() {
    return expect_fatal([] {
        std::map<std::string, int> snp_name_map;
        std::vector<std::string> snp_name;
        std::vector<int> remain_snp;
        summary_file::init_meta_snp_map({"rs1", "rs1"}, snp_name_map, snp_name, remain_snp);
    },
                        "Error: Duplicated SNP ID found: rs1.\n"
                        "An error occurs, please check the options or data\n",
                        "duplicate meta SNP ID");
}

bool test_fatal_txt_rows() {
    bool ok = true;
    ok = expect_fatal([] {
             std::map<std::string, int> snp_name_map;
             read_txt("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3 100\n",
                      snp_name_map, 0.05);
         },
                      txt_fatal("summary.ma", 2), "txt seven-field row") &&
         ok;
    ok = expect_fatal([] {
             std::map<std::string, int> snp_name_map;
             read_txt("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3 0.01 100 extra\n",
                      snp_name_map, 0.05);
         },
                      txt_fatal("summary.ma", 2), "txt nine-field row") &&
         ok;
    ok = expect_fatal([] {
             std::map<std::string, int> snp_name_map;
             read_txt("SNP A1 A2 freq b se p N extra\n", snp_name_map, 0.05);
         },
                      txt_fatal("summary.ma", 1), "txt nine-field header") &&
         ok;
    return ok;
}

bool test_fatal_gz_rows() {
    bool ok = true;
    ok = expect_fatal([] {
             std::map<std::string, int> snp_name_map;
             read_gz("SNP A1 A2 freq b se p N\nrs1 A G 0.1 0.2 0.3\n",
                     snp_name_map, 0.05);
         },
                      gz_fatal("summary.ma.gz", 2, "rs1 A G 0.1 0.2 0.3"), "gz row missing p-value") &&
         ok;
    ok = expect_fatal([] {
             std::map<std::string, int> snp_name_map;
             read_gz("SNP A1 A2 freq b se p N\nrs1\n", snp_name_map, 0.05);
         },
                      gz_fatal("summary.ma.gz", 2, "rs1"), "gz row missing five tokens") &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_fatal_single_trait_txt(const std::string& precision) {
    bool ok = true;
    ok = expect_fatal([] {
             const std::map<std::string, int> id_map = {{"rs1", 0}};
             auto columns = make_single_trait_columns<Scalar>(1);
             read_single_txt<Scalar>(
                 "SNP A1 A2 freq b se p N\nrs1 A G 0.25 0.5 0.125 0.01\n",
                 id_map, columns);
         },
                      txt_fatal("summary.ma", 2), "single-trait txt seven-field row " + precision) &&
         ok;
    ok = expect_fatal([] {
             const std::map<std::string, int> id_map = {{"rs1", 0}};
             auto columns = make_single_trait_columns<Scalar>(1);
             read_single_txt<Scalar>("SNP A1 A2 freq b se p N extra\n", id_map, columns);
         },
                      txt_fatal("summary.ma", 1), "single-trait txt malformed header " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_fatal_single_trait_gz(const std::string& precision) {
    bool ok = true;
    ok = expect_fatal([] {
             const std::map<std::string, int> id_map = {{"rs1", 0}};
             auto columns = make_single_trait_columns<Scalar>(1);
             read_single_gz<Scalar>(
                 "SNP A1 A2 freq b se p N\nrs1 A G 0.25 0.5 0.125 0.01\n",
                 id_map, columns);
         },
                      gz_fatal("summary.ma.gz", 2, "rs1 A G 0.25 0.5 0.125 0.01"), "single-trait gz missing numeric token " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_freq_diff_quiet(const std::string& precision) {
    const std::filesystem::path outfile = case_path("freq-empty");
    const std::string bad_snp_file = outfile.string() + ".freq.badsnps";
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> meta_freq(1, 1);
    meta_freq(0, 0) = static_cast<Scalar>(0.3);
    const std::map<std::string, int> snp_name_map = {{"rsQuiet", 0}};
    const std::vector<double> ref_freq = {0.5};
    const std::vector<std::vector<bool>> snp_flag = {{true}};

    bool ok = expect_success_output([&] {
        summary_file::remove_freq_diff_snps<Scalar>(
            {"rsQuiet"}, {0}, snp_name_map, ref_freq, meta_freq, snp_flag, 1, 0.5,
            outfile.string());
    },
                                    "", "freq-diff empty output " + precision);
    ok = check(!std::filesystem::exists(bad_snp_file),
               "freq-diff empty output wrote a file " + precision) &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_freq_diff_order_log(const std::string& precision) {
    const FreqOrderFixture<Scalar> fixture;
    const std::filesystem::path outfile = case_path("freq-order-log");
    const std::string bad_snp_file = outfile.string() + ".freq.badsnps";
    const std::string expected =
        "2 SNP(s) have large difference of allele frequency between the GWAS "
        "summary data and the reference sample. These SNPs have been saved in [" +
        bad_snp_file + "].\n";

    bool ok = expect_success_output([&] {
        fixture.run(outfile.string());
    },
                                    expected, "freq-diff order log " + precision);
    ok = check(read_file_bytes(bad_snp_file) == "rs21\nrs13\n",
               "freq-diff order log file " + precision) &&
         ok;
    std::filesystem::remove(bad_snp_file);
    return ok;
}

template <typename Scalar>
bool test_fatal_freq_diff_too_many(const std::string& precision) {
    const std::filesystem::path outfile = case_path("freq-too-many");
    const std::string bad_snp_file = outfile.string() + ".freq.badsnps";
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> meta_freq(2, 2);
    meta_freq(0, 0) = static_cast<Scalar>(0.1);
    meta_freq(0, 1) = static_cast<Scalar>(0.9);
    meta_freq(1, 0) = static_cast<Scalar>(0.1);
    meta_freq(1, 1) = static_cast<Scalar>(0.9);
    const std::map<std::string, int> empty_map;
    const std::vector<double> empty_ref;
    const std::vector<std::vector<bool>> snp_flag = {{true, true}, {true, true}};
    const std::string expected =
        "2 SNP(s) have large difference of allele frequency between the GWAS "
        "summary data and the reference sample. These SNPs have been saved in [" +
        bad_snp_file + "].\n"
                       "Error: there are too many SNPs that have large difference in allele "
                       "frequency. Please check the GWAS summary data.\n"
                       "An error occurs, please check the options or data\n";

    bool ok = expect_fatal([&] {
        summary_file::remove_freq_diff_snps<Scalar>(
            {"rsFatalB", "rsFatalA"}, {0, 1}, empty_map, empty_ref, meta_freq,
            snp_flag, 2, 0.05, outfile.string());
    },
                           expected, "freq-diff too many " + precision);
    ok = check(read_file_bytes(bad_snp_file) == "rsFatalB\nrsFatalA\n",
               "freq-diff too many file " + precision) &&
         ok;
    std::filesystem::remove(bad_snp_file);
    return ok;
}

template <typename Scalar>
bool test_fatal_freq_diff_unwritable(const std::string& precision) {
    const std::filesystem::path outfile =
        case_path("freq-unwritable") / "missing" / "nested" / "result";
    const std::string bad_snp_file = outfile.string() + ".freq.badsnps";
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> meta_freq(1, 2);
    meta_freq(0, 0) = static_cast<Scalar>(0.1);
    meta_freq(0, 1) = static_cast<Scalar>(0.9);
    const std::map<std::string, int> empty_map;
    const std::vector<double> empty_ref;
    const std::vector<std::vector<bool>> snp_flag = {{true}, {true}};
    const std::string expected =
        "Error: cannot open file [" + bad_snp_file + "] to write bad SNPs.\n"
                                                     "An error occurs, please check the options or data\n";

    return expect_fatal([&] {
        summary_file::remove_freq_diff_snps<Scalar>(
            {"rsUnwritable"}, {0}, empty_map, empty_ref, meta_freq, snp_flag, 2,
            0.05, outfile.string());
    },
                        expected, "freq-diff unwritable " + precision);
}

template <typename Scalar>
bool test_bad_snp_discovery_order(const std::string& precision) {
    const std::string label = "bad-snp discovery order " + precision;
    const Scalar nan_value = std::numeric_limits<Scalar>::quiet_NaN();
    BadSnpFixture<Scalar> fixture({"rsZeta", "rsAlpha"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, nan_value, 0.125, 0.01, 1000);
    fixture.set(1, 0, "A", "G", 0.25, 0.5, nan_value, 0.01, 1000);
    const std::filesystem::path outfile = case_path("bad-snp-order");
    const std::string bad_snp_file = outfile.string() + ".badsnps";
    const std::string expected =
        "2 SNPs have missing value or mismatched alleles. These SNPs have been "
        "saved in [" +
        bad_snp_file + "].\n";

    bool ok = expect_success_output([&] {
        fixture.run(1, 0, outfile.string());
    },
                                    expected, "bad-snp order log " + precision);
    ok = check(read_file_bytes(bad_snp_file) == "rsZeta\nrsAlpha\n",
               label + " file bytes") &&
         ok;
    std::filesystem::remove(bad_snp_file);

    const auto result = fixture.run(1, 0, outfile.string());
    ok = check_strings(result, {"rsAlpha", "rsZeta"}, label + " result") && ok;
    std::filesystem::remove(bad_snp_file);
    return ok;
}

template <typename Scalar>
bool test_bad_snp_quiet(const std::string& precision) {
    const std::string label = "bad-snp empty output " + precision;
    BadSnpFixture<Scalar> fixture({"rsQuiet"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    const std::filesystem::path outfile = case_path("bad-snp-quiet");

    bool ok = expect_success_output([&] {
        fixture.run(1, 0, outfile.string());
    },
                                    "", label);
    ok = check(!std::filesystem::exists(outfile.string() + ".badsnps"),
               label + " wrote a file") &&
         ok;
    return ok;
}

template <typename Scalar>
bool test_fatal_bad_snp_unwritable(const std::string& precision) {
    const std::filesystem::path outfile =
        case_path("bad-snp-unwritable") / "missing" / "nested" / "result";
    const std::string bad_snp_file = outfile.string() + ".badsnps";
    const Scalar nan_value = std::numeric_limits<Scalar>::quiet_NaN();
    BadSnpFixture<Scalar> fixture({"rsUnwritable"}, 1);
    fixture.set(0, 0, "A", "G", 0.25, 0.5, 0.125, 0.01, 1000);
    fixture.snp_b_(0, 0) = nan_value;
    const std::string expected =
        "Error: cannot open file [" + bad_snp_file + "] to write bad SNPs.\n"
                                                     "An error occurs, please check the options or data\n";

    return expect_fatal([&] {
        fixture.run(1, 0, outfile.string());
    },
                        expected, "bad-snp unwritable " + precision);
}
#endif

} // namespace

int main() {
    bool ok = true;
    ok = test_init_meta_snp_map_order() && ok;
    ok = test_init_meta_snp_map_empty() && ok;
    ok = test_update_meta_snp_reorder() && ok;
    ok = test_update_meta_snp_empty() && ok;
    ok = test_update_mtcojo_snp_rm_stable() && ok;
    ok = test_update_mtcojo_snp_rm_empty() && ok;
    ok = test_txt_rows() && ok;
    ok = test_txt_missing_values() && ok;
    ok = test_txt_header_only() && ok;
    ok = test_gz_rows() && ok;
    ok = test_gz_skips_unterminated_final_row() && ok;
    ok = test_gz_overlong_row_is_read() && ok;
    ok = test_gz_header_only() && ok;
    ok = test_single_trait_readers<double>("double") && ok;
    ok = test_single_trait_readers<float>("float") && ok;
    ok = test_freq_diff_exclusions<double>("double") && ok;
    ok = test_freq_diff_exclusions<float>("float") && ok;
    ok = test_freq_diff_threshold_order<double>("double") && ok;
    ok = test_freq_diff_threshold_order<float>("float") && ok;
    ok = test_bad_snp_reference_alignment<double>("double") && ok;
    ok = test_bad_snp_reference_alignment<float>("float") && ok;
    ok = test_bad_snp_reference_index_zero<double>("double") && ok;
    ok = test_bad_snp_reference_index_zero<float>("float") && ok;
    ok = test_bad_snp_missing_and_multiallelic<double>("double") && ok;
    ok = test_bad_snp_missing_and_multiallelic<float>("float") && ok;
    ok = test_bad_snp_first_trait_restoration<double>("double") && ok;
    ok = test_bad_snp_first_trait_restoration<float>("float") && ok;
#ifndef _WIN32
    ok = test_fatal_duplicate_meta_snp() && ok;
    ok = test_fatal_txt_rows() && ok;
    ok = test_fatal_gz_rows() && ok;
    ok = test_fatal_single_trait_txt<double>("double") && ok;
    ok = test_fatal_single_trait_txt<float>("float") && ok;
    ok = test_fatal_single_trait_gz<double>("double") && ok;
    ok = test_fatal_single_trait_gz<float>("float") && ok;
    ok = test_freq_diff_quiet<double>("double") && ok;
    ok = test_freq_diff_quiet<float>("float") && ok;
    ok = test_freq_diff_order_log<double>("double") && ok;
    ok = test_freq_diff_order_log<float>("float") && ok;
    ok = test_fatal_freq_diff_too_many<double>("double") && ok;
    ok = test_fatal_freq_diff_too_many<float>("float") && ok;
    ok = test_fatal_freq_diff_unwritable<double>("double") && ok;
    ok = test_fatal_freq_diff_unwritable<float>("float") && ok;
    ok = test_bad_snp_discovery_order<double>("double") && ok;
    ok = test_bad_snp_discovery_order<float>("float") && ok;
    ok = test_bad_snp_quiet<double>("double") && ok;
    ok = test_bad_snp_quiet<float>("float") && ok;
    ok = test_fatal_bad_snp_unwritable<double>("double") && ok;
    ok = test_fatal_bad_snp_unwritable<float>("float") && ok;
#endif
    return ok ? 0 : 1;
}
