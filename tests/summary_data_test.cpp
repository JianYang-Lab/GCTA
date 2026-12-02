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

bool checkShape(const Eigen::MatrixXd& matrix, int rows, int cols, const std::string& label) {
    return check(matrix.rows() == rows && matrix.cols() == cols, label + " has wrong shape");
}

bool testShapes() {
    std::vector<std::vector<std::string>> a1(2, std::vector<std::string>(3, "old"));
    std::vector<std::vector<std::string>> a2(1, std::vector<std::string>(4, "old"));
    Eigen::MatrixXd freq(1, 1), snpB(1, 1), se(1, 1), pval(1, 1), snpN(1, 1);

    SummaryData::init_gwas_variable(a1, a2, freq, snpB, se, pval, snpN, 3, 4);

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
    ok = checkShape(freq, 4, 3, "frequency") && ok;
    ok = checkShape(snpB, 4, 3, "effect") && ok;
    ok = checkShape(se, 4, 3, "standard error") && ok;
    ok = checkShape(pval, 4, 3, "p-value") && ok;
    ok = checkShape(snpN, 4, 3, "sample size") && ok;
    return ok;
}

bool testSameShapeKeepsMatrixValues() {
    std::vector<std::vector<std::string>> a1(1), a2(1);
    Eigen::MatrixXd freq(2, 2), snpB(2, 2), se(2, 2), pval(2, 2), snpN(2, 2);
    freq << 1.0, 2.0, 3.0, 4.0;
    snpB << 5.0, 6.0, 7.0, 8.0;

    SummaryData::init_gwas_variable(a1, a2, freq, snpB, se, pval, snpN, 2, 2);

    return check(freq(0, 0) == 1.0 && freq(0, 1) == 2.0 &&
                     freq(1, 0) == 3.0 && freq(1, 1) == 4.0,
                 "same-shape frequency matrix was reset") &&
           check(snpB(0, 0) == 5.0 && snpB(1, 1) == 8.0,
                 "same-shape effect matrix was reset");
}

bool testEmptyDimensions() {
    std::vector<std::vector<std::string>> a1(2, std::vector<std::string>(2, "old")), a2(2);
    Eigen::MatrixXd freq(3, 3), snpB(3, 3), se(3, 3), pval(3, 3), snpN(3, 3);

    SummaryData::init_gwas_variable(a1, a2, freq, snpB, se, pval, snpN, 0, 0);

    return check(a1.empty() && a2.empty(), "zero-trait allele vectors are not empty") &&
           checkShape(freq, 0, 0, "zero frequency") &&
           checkShape(snpB, 0, 0, "zero effect") &&
           checkShape(se, 0, 0, "zero standard error") &&
           checkShape(pval, 0, 0, "zero p-value") &&
           checkShape(snpN, 0, 0, "zero sample size");
}

} // namespace

int main() {
    bool ok = true;
    ok = testShapes() && ok;
    ok = testSameShapeKeepsMatrixValues() && ok;
    ok = testEmptyDimensions() && ok;
    if (!ok) return 1;
    std::cout << "summary_data tests passed" << std::endl;
    return 0;
}
