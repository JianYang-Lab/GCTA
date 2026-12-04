#include "data/summary/SummaryData.h"

#include <Eigen/Dense>

#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool check_shape(const Eigen::MatrixXd& matrix, int rows, int cols, const std::string& label) {
    return check(matrix.rows() == rows && matrix.cols() == cols, label + " has wrong shape");
}

bool test_shapes() {
    std::vector<std::vector<std::string>> a1(2, std::vector<std::string>(3, "old"));
    std::vector<std::vector<std::string>> a2(1, std::vector<std::string>(4, "old"));
    Eigen::MatrixXd freq(1, 1), snp_b(1, 1), se(1, 1), pval(1, 1), snp_n(1, 1);

    SummaryData::init_gwas_variable(a1, a2, freq, snp_b, se, pval, snp_n, 3, 4);

    bool ok = true;
    ok = check(a1.size() == 3 && a2.size() == 3, "allele vector count differs") && ok;
    for (int trait = 0; trait < 3; trait++) {
        ok = check(a1[trait].size() == 4 && a2[trait].size() == 4,
                   "allele vector size differs") &&
             ok;
        for (int snp = 0; snp < 4; snp++) {
            ok = check(a1[trait][snp].empty() && a2[trait][snp].empty(),
                       "allele vector was not cleared") &&
                 ok;
        }
    }
    ok = check_shape(freq, 4, 3, "frequency") && ok;
    ok = check_shape(snp_b, 4, 3, "effect") && ok;
    ok = check_shape(se, 4, 3, "standard error") && ok;
    ok = check_shape(pval, 4, 3, "p-value") && ok;
    ok = check_shape(snp_n, 4, 3, "sample size") && ok;
    return ok;
}

bool test_same_shape_keeps_matrix_values() {
    std::vector<std::vector<std::string>> a1(1), a2(1);
    Eigen::MatrixXd freq(2, 2), snp_b(2, 2), se(2, 2), pval(2, 2), snp_n(2, 2);
    freq << 1.0, 2.0, 3.0, 4.0;
    snp_b << 5.0, 6.0, 7.0, 8.0;

    SummaryData::init_gwas_variable(a1, a2, freq, snp_b, se, pval, snp_n, 2, 2);

    return check(freq(0, 0) == 1.0 && freq(0, 1) == 2.0 &&
                     freq(1, 0) == 3.0 && freq(1, 1) == 4.0,
                 "same-shape frequency matrix was reset") &&
           check(snp_b(0, 0) == 5.0 && snp_b(1, 1) == 8.0,
                 "same-shape effect matrix was reset");
}

bool test_empty_dimensions() {
    std::vector<std::vector<std::string>> a1(2, std::vector<std::string>(2, "old")), a2(2);
    Eigen::MatrixXd freq(3, 3), snp_b(3, 3), se(3, 3), pval(3, 3), snp_n(3, 3);

    SummaryData::init_gwas_variable(a1, a2, freq, snp_b, se, pval, snp_n, 0, 0);

    return check(a1.empty() && a2.empty(), "zero-trait allele vectors are not empty") &&
           check_shape(freq, 0, 0, "zero frequency") &&
           check_shape(snp_b, 0, 0, "zero effect") &&
           check_shape(se, 0, 0, "zero standard error") &&
           check_shape(pval, 0, 0, "zero p-value") &&
           check_shape(snp_n, 0, 0, "zero sample size");
}

} // namespace

int main() {
    bool ok = true;
    ok = test_shapes() && ok;
    ok = test_same_shape_keeps_matrix_values() && ok;
    ok = test_empty_dimensions() && ok;
    if (!ok) return 1;
    std::cout << "summary_data tests passed" << std::endl;
    return 0;
}
