#include "analysis/fastbat/MBAT.h"
#include "analysis/fastbat/SBAT.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance = 2e-5) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

double expected_combined_pvalue(double mbat_pvalue, double fastbat_pvalue) {
    const double statistic = 0.5 * (std::tan((0.5 - mbat_pvalue) * M_PI) +
                                    std::tan((0.5 - fastbat_pvalue) * M_PI));
    return statistic > 1e15 ? 1.0 / statistic / M_PI : 0.5 - std::atan(statistic) / M_PI;
}

} // namespace

bool test_svd() {
    Eigen::MatrixXf matrix = Eigen::MatrixXf::Zero(4, 4);
    matrix.diagonal() << 1.0, 2.0, 3.0, 4.0;
    const double proportions[] = {0.39, 0.65, 0.95};
    const int counts[] = {1, 2, 4};
    for (int test = 0; test < 3; test++) {
        int count = 0;
        Eigen::VectorXd values;
        Eigen::MatrixXd vectors;
        mbat::svd_decomposition(matrix, proportions[test], count, values, vectors);
        if (!check(count == counts[test] && values.size() == counts[test] && vectors.cols() == counts[test],
                   "mBAT SVD selected dimensions differ") ||
            !check(vectors.rows() == 4, "mBAT SVD vector row count differs")) return false;
        for (int index = 0; index < count; index++) {
            if (!check(close(values[index], 4.0 - count + index + 1.0), "mBAT SVD eigenvalues differ")) return false;
        }
    }
    // A share at or above 1 keeps the whole spectrum instead of stepping
    // below the first column, and a single eigenvalue stays in bounds.
    for (const double proportion : {1.0, 1.5}) {
        int count = 0;
        Eigen::VectorXd values;
        Eigen::MatrixXd vectors;
        mbat::svd_decomposition(matrix, proportion, count, values, vectors);
        if (!check(count == 4 && values.size() == 4 && vectors.cols() == 4,
                   "mBAT SVD share at or above 1 must keep every dimension")) return false;
    }
    Eigen::MatrixXf singleton = Eigen::MatrixXf::Identity(1, 1);
    int count = 0;
    Eigen::VectorXd values;
    Eigen::MatrixXd vectors;
    mbat::svd_decomposition(singleton, 0.9, count, values, vectors);
    return check(count == 1 && values.size() == 1 && vectors.cols() == 1,
                 "mBAT SVD of a single eigenvalue must keep it");
}

#ifndef _WIN32
bool test_negative_eigenvalues_exit() {
    const auto path = std::filesystem::temp_directory_path() /
                      ("gcta_mbat_negative_" + std::to_string(getpid()) + ".log");
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork mBAT negative eigenvalue test");
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        Eigen::MatrixXf matrix = -Eigen::MatrixXf::Identity(3, 3);
        int count = 0;
        Eigen::VectorXd values;
        Eigen::MatrixXd vectors;
        mbat::svd_decomposition(matrix, 0.9, count, values, vectors);
        _exit(0);
    }

    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for mBAT negative eigenvalue test");
    std::ifstream input(path, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
    input.close();
    std::filesystem::remove(path);
    return check(WIFEXITED(status) && WEXITSTATUS(status) != 0,
                 "mBAT accepted an all-negative eigensystem") &&
           check(contents.find("all eigenvector are negative") != std::string::npos,
                 "mBAT negative eigenvalue diagnostic differs");
}
#endif

bool test_association() {
    Eigen::MatrixXf correlation(2, 2);
    correlation << 1.0f, 0.5f, 0.5f, 1.0f;
    Eigen::VectorXd zscores(2);
    zscores << 1.0, 2.0;
    const mbat::AssociationResult both = mbat::association(correlation, 0.9, zscores);
    if (!check(both.eigenvalue_count_ == 2 && close(both.chisq_, 4.0) && close(both.pvalue_, std::exp(-2.0)),
               "mBAT two-component association differs")) return false;
    const mbat::AssociationResult largest = mbat::association(correlation, 0.7, zscores);
    if (!check(largest.eigenvalue_count_ == 1 && close(largest.chisq_, 3.0) &&
                   close(largest.pvalue_, std::erfc(std::sqrt(1.5))),
               "mBAT largest-component association differs")) return false;

    const mbat::AssociationResult singleton = mbat::singleton_association(1.25);
    const float projected = 1.25f;
    const float expected = projected * (1.0f / 0.9999997f) * projected;
    return check(singleton.eigenvalue_count_ == 1 && close(singleton.chisq_, expected) &&
                     close(singleton.pvalue_, std::erfc(std::sqrt(expected / 2.0f))),
                 "mBAT singleton association differs");
}

bool test_set_singleton() {
    bool calculator_called = false;
    const mbat::SetResult result = mbat::evaluate_set(
        {1}, {"snp0", "snp1"}, {0.1, 0.2}, {0.0, 2.5}, {1.0, 2.0}, {9.0, 4.0}, 0.9, 0.9,
        [&calculator_called](const std::vector<int>&) {
            calculator_called = true;
            return sbat::Result{Eigen::MatrixXf(), {}, 0, Eigen::VectorXd()};
        });
    const float projected = 1.25f;
    const float expected_mbat_chisq = projected * (1.0f / 0.9999997f) * projected;
    const double expected_mbat_pvalue = std::erfc(std::sqrt(expected_mbat_chisq / 2.0f));
    const double expected_fastbat_pvalue = std::erfc(std::sqrt(2.0));
    return check(!calculator_called, "mBAT singleton set called the lambda calculator") &&
           check(result.count_ == 1 && !result.multi_snp_ && result.subset_.empty() &&
                     close(result.top_pvalue_, 0.2) && result.top_name_ == "snp1",
                 "mBAT singleton set count, flag, subset, or top SNP differs") &&
           check(close(result.fastbat_chisq_, 4.0) && close(result.fastbat_pvalue_, expected_fastbat_pvalue),
                 "mBAT singleton set fastBAT statistics differ") &&
           check(result.eigenvalue_count_ == 1 && close(result.mbat_chisq_, expected_mbat_chisq) &&
                     close(result.mbat_pvalue_, expected_mbat_pvalue),
                 "mBAT singleton set mBAT statistics differ") &&
           check(close(result.combined_pvalue_, expected_combined_pvalue(expected_mbat_pvalue, expected_fastbat_pvalue)),
                 "mBAT singleton set combined pvalue differs");
}

bool test_set_pruning() {
    int calculator_calls = 0;
    std::vector<int> calculator_indices;
    Eigen::MatrixXf correlation = Eigen::MatrixXf::Zero(3, 3);
    correlation.diagonal() << 1.0f, 2.0f, 4.0f;
    const mbat::SetResult result = mbat::evaluate_set(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.2, 0.3, 0.05}, {2.0, 3.0, 4.0}, {1.0, 1.0, 1.0},
        {4.0, 9.0, 1.0}, 0.9, 0.9,
        [&calculator_calls, &calculator_indices, correlation](const std::vector<int>& indices) {
            calculator_calls++;
            calculator_indices = indices;
            return sbat::Result{correlation, {0, 2}, 2, Eigen::VectorXd::Ones(2)};
        });
    const double expected_mbat_pvalue = std::erfc(std::sqrt(20.25 / 2.0)) +
                                        std::sqrt(2.0 * 20.25 / M_PI) * std::exp(-20.25 / 2.0);
    const double expected_fastbat_pvalue = 0.00689306;
    return check(calculator_calls == 1 && calculator_indices == std::vector<int>({2, 0, 1}),
                 "mBAT pruned set lambda invocation or index order differs") &&
           check(result.multi_snp_ && result.count_ == 2 && result.subset_ == std::vector<int>({0, 2}) &&
                     close(result.top_pvalue_, 0.05) && result.top_name_ == "snp2",
                 "mBAT pruned set flag, count, subset, or top SNP differs") &&
           check(close(result.fastbat_chisq_, 10.0) && close(result.fastbat_pvalue_, expected_fastbat_pvalue),
                 "mBAT pruned set fastBAT statistics differ") &&
           check(result.eigenvalue_count_ == 3 && close(result.mbat_chisq_, 20.25) &&
                     close(result.mbat_pvalue_, expected_mbat_pvalue),
                 "mBAT pruned set z-score order or mBAT statistics differ") &&
           check(close(result.combined_pvalue_, expected_combined_pvalue(result.mbat_pvalue_, result.fastbat_pvalue_)),
                 "mBAT pruned set combined pvalue differs");
}

bool test_set_top_snp_tie() {
    Eigen::MatrixXf correlation = Eigen::MatrixXf::Identity(2, 2);
    const mbat::SetResult result = mbat::evaluate_set(
        {1, 0}, {"snp0", "snp1"}, {0.05, 0.05}, {1.0, 1.0}, {1.0, 1.0}, {4.0, 2.0}, 0.9, 1.0,
        [correlation](const std::vector<int>& indices) {
            return sbat::Result{correlation, {0, 1}, static_cast<int>(indices.size()), Eigen::VectorXd::Ones(2)};
        });
    return check(result.multi_snp_ && result.count_ == 2 && close(result.fastbat_chisq_, 6.0),
                 "mBAT tied set output-relevant fields differ") &&
           check(close(result.top_pvalue_, 0.05) && result.top_name_ == "snp1",
                 "mBAT set did not retain the first top-SNP tie");
}

bool test_set_output_formatting() {
    const std::string compact_header = "Set\tNo.SNPs\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo\n";
    const std::string optional_columns = "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    std::ostringstream compact_header_out;
    mbat::write_set_header(compact_header_out, false);
    std::ostringstream full_header_out;
    mbat::write_set_header(full_header_out, true);

    const mbat::SetOutputRecord record = {"set1", 7, "rs7", 1e-7, 3, 12.5, 2e-8, 3e-6, 9.25, 0.0001};
    const std::string compact_row = "set1\t7\trs7\t1e-07\t3\t12.5\t2e-08\n";
    const std::string optional_values = "\t3e-06\t9.25\t0.0001";
    std::ostringstream compact_row_out;
    mbat::write_set_row(compact_row_out, record, false);
    std::ostringstream full_row_out;
    mbat::write_set_row(full_row_out, record, true);

    return check(compact_header_out.str() == compact_header, "mBAT compact set header differs") &&
           check(full_header_out.str() == compact_header.substr(0, compact_header.size() - 1) + optional_columns + "\n",
                 "mBAT full set header differs") &&
           check(compact_row_out.str() == compact_row, "mBAT compact set row differs") &&
           check(full_row_out.str() == compact_row.substr(0, compact_row.size() - 1) + optional_values + "\n",
                 "mBAT full set row differs");
}

bool test_gene_output_formatting() {
    const std::string compact_header =
        "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo\n";
    const std::string optional_columns = "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    std::ostringstream compact_header_out;
    mbat::write_gene_header(compact_header_out, false);
    std::ostringstream full_header_out;
    mbat::write_gene_header(full_header_out, true);

    const mbat::GeneOutputRecord record = {
        "gene1", 2, 100, 200, 4, "rs1", "rs4", "rs3", 0.00001, 2, 8.5, 1e-6, 0.0002, 6.25, 0.01};
    const std::string compact_row = "gene1\t2\t100\t200\t4\trs1\trs4\trs3\t1e-05\t2\t8.5\t1e-06\n";
    const std::string optional_values = "\t0.0002\t6.25\t0.01";
    std::ostringstream compact_row_out;
    mbat::write_gene_row(compact_row_out, record, false);
    std::ostringstream full_row_out;
    mbat::write_gene_row(full_row_out, record, true);

    return check(compact_header_out.str() == compact_header, "mBAT compact gene header differs") &&
           check(full_header_out.str() == compact_header.substr(0, compact_header.size() - 1) + optional_columns + "\n",
                 "mBAT full gene header differs") &&
           check(compact_row_out.str() == compact_row, "mBAT compact gene row differs") &&
           check(full_row_out.str() == compact_row.substr(0, compact_row.size() - 1) + optional_values + "\n",
                 "mBAT full gene row differs");
}

int main() {
    if (!test_svd() || !test_association() || !test_set_singleton() || !test_set_pruning() || !test_set_top_snp_tie() ||
        !test_set_output_formatting() || !test_gene_output_formatting()) return 1;
#ifndef _WIN32
    if (!test_negative_eigenvalues_exit()) return 1;
#endif
    const double first = 0.2;
    const double second = 0.1;
    const double statistic = 0.5 * (std::tan((0.5 - first) * M_PI) + std::tan((0.5 - second) * M_PI));
    if (!check(close(mbat::combined_pvalue(first, second), 0.5 - std::atan(statistic) / M_PI),
               "mBAT combined p-value differs")) return 1;

    const double tiny = 1e-20;
    const double other = 0.25;
    const double tiny_statistic = 0.5 * (1.0 / tiny / M_PI + std::tan((0.5 - other) * M_PI));
    const double tiny_expected = tiny_statistic > 1e15 ? 1.0 / tiny_statistic / M_PI : 0.5 - std::atan(tiny_statistic) / M_PI;
    if (!check(close(mbat::combined_pvalue(tiny, other), tiny_expected), "mBAT small-p approximation differs")) return 1;

    const double both_statistic = 0.5 * (1.0 / tiny / M_PI + 1.0 / 1e-30 / M_PI);
    const double both_expected = 1.0 / both_statistic / M_PI;
    if (!check(close(mbat::combined_pvalue(tiny, 1e-30), both_expected), "mBAT two-small-p approximation differs")) return 1;

    const double one_statistic = 0.5 * (std::tan((0.5 - (1.0 - 1e-16)) * M_PI) + std::tan((0.5 - second) * M_PI));
    return check(close(mbat::combined_pvalue(1.0, second), 0.5 - std::atan(one_statistic) / M_PI),
                 "mBAT unit-p boundary differs")
               ? 0
               : 1;
}
