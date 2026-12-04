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

double expectedCombinedPvalue(double mbatPvalue, double fastbatPvalue) {
    const double statistic = 0.5 * (std::tan((0.5 - mbatPvalue) * M_PI) +
                                    std::tan((0.5 - fastbatPvalue) * M_PI));
    return statistic > 1e15 ? 1.0 / statistic / M_PI : 0.5 - std::atan(statistic) / M_PI;
}

} // namespace

bool testSvd() {
    Eigen::MatrixXf matrix = Eigen::MatrixXf::Zero(4, 4);
    matrix.diagonal() << 1.0, 2.0, 3.0, 4.0;
    const double proportions[] = {0.39, 0.65, 0.95};
    const int counts[] = {1, 2, 4};
    for (int test = 0; test < 3; test++) {
        int count = 0;
        Eigen::VectorXd values;
        Eigen::MatrixXd vectors;
        MBAT::svdDecomposition(matrix, proportions[test], count, values, vectors);
        if (!check(count == counts[test] && values.size() == counts[test] && vectors.cols() == counts[test],
                   "mBAT SVD selected dimensions differ") ||
            !check(vectors.rows() == 4, "mBAT SVD vector row count differs")) return false;
        for (int index = 0; index < count; index++) {
            if (!check(close(values[index], 4.0 - count + index + 1.0), "mBAT SVD eigenvalues differ")) return false;
        }
    }
    return true;
}

#ifndef _WIN32
bool testNegativeEigenvaluesExit() {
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
        MBAT::svdDecomposition(matrix, 0.9, count, values, vectors);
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

bool testAssociation() {
    Eigen::MatrixXf correlation(2, 2);
    correlation << 1.0f, 0.5f, 0.5f, 1.0f;
    Eigen::VectorXd zscores(2);
    zscores << 1.0, 2.0;
    const MBAT::AssociationResult both = MBAT::association(correlation, 0.9, zscores);
    if (!check(both.eigenvalueCount == 2 && close(both.chisq, 4.0) && close(both.pvalue, std::exp(-2.0)),
               "mBAT two-component association differs")) return false;
    const MBAT::AssociationResult largest = MBAT::association(correlation, 0.7, zscores);
    if (!check(largest.eigenvalueCount == 1 && close(largest.chisq, 3.0) &&
                   close(largest.pvalue, std::erfc(std::sqrt(1.5))),
               "mBAT largest-component association differs")) return false;

    const MBAT::AssociationResult singleton = MBAT::singletonAssociation(1.25);
    const float projected = 1.25f;
    const float expected = projected * (1.0f / 0.9999997f) * projected;
    return check(singleton.eigenvalueCount == 1 && close(singleton.chisq, expected) &&
                     close(singleton.pvalue, std::erfc(std::sqrt(expected / 2.0f))),
                 "mBAT singleton association differs");
}

bool testSetSingleton() {
    bool calculatorCalled = false;
    const MBAT::SetResult result = MBAT::evaluateSet(
        {1}, {"snp0", "snp1"}, {0.1, 0.2}, {0.0, 2.5}, {1.0, 2.0}, {9.0, 4.0}, 0.9, 0.9,
        [&calculatorCalled](const std::vector<int>&) {
            calculatorCalled = true;
            return SBAT::Result{Eigen::MatrixXf(), {}, 0, Eigen::VectorXd()};
        });
    const float projected = 1.25f;
    const float expectedMbatChisq = projected * (1.0f / 0.9999997f) * projected;
    const double expectedMbatPvalue = std::erfc(std::sqrt(expectedMbatChisq / 2.0f));
    const double expectedFastbatPvalue = std::erfc(std::sqrt(2.0));
    return check(!calculatorCalled, "mBAT singleton set called the lambda calculator") &&
           check(result.count == 1 && !result.multiSNP && result.subset.empty() &&
                     close(result.topPvalue, 0.2) && result.topName == "snp1",
                 "mBAT singleton set count, flag, subset, or top SNP differs") &&
           check(close(result.fastbatChisq, 4.0) && close(result.fastbatPvalue, expectedFastbatPvalue),
                 "mBAT singleton set fastBAT statistics differ") &&
           check(result.eigenvalueCount == 1 && close(result.mbatChisq, expectedMbatChisq) &&
                     close(result.mbatPvalue, expectedMbatPvalue),
                 "mBAT singleton set mBAT statistics differ") &&
           check(close(result.combinedPvalue, expectedCombinedPvalue(expectedMbatPvalue, expectedFastbatPvalue)),
                 "mBAT singleton set combined pvalue differs");
}

bool testSetPruning() {
    int calculatorCalls = 0;
    std::vector<int> calculatorIndices;
    Eigen::MatrixXf correlation = Eigen::MatrixXf::Zero(3, 3);
    correlation.diagonal() << 1.0f, 2.0f, 4.0f;
    const MBAT::SetResult result = MBAT::evaluateSet(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.2, 0.3, 0.05}, {2.0, 3.0, 4.0}, {1.0, 1.0, 1.0},
        {4.0, 9.0, 1.0}, 0.9, 0.9,
        [&calculatorCalls, &calculatorIndices, correlation](const std::vector<int>& indices) {
            calculatorCalls++;
            calculatorIndices = indices;
            return SBAT::Result{correlation, {0, 2}, 2, Eigen::VectorXd::Ones(2)};
        });
    const double expectedMbatPvalue = std::erfc(std::sqrt(20.25 / 2.0)) +
                                      std::sqrt(2.0 * 20.25 / M_PI) * std::exp(-20.25 / 2.0);
    const double expectedFastbatPvalue = 0.00689306;
    return check(calculatorCalls == 1 && calculatorIndices == std::vector<int>({2, 0, 1}),
                 "mBAT pruned set lambda invocation or index order differs") &&
           check(result.multiSNP && result.count == 2 && result.subset == std::vector<int>({0, 2}) &&
                     close(result.topPvalue, 0.05) && result.topName == "snp2",
                 "mBAT pruned set flag, count, subset, or top SNP differs") &&
           check(close(result.fastbatChisq, 10.0) && close(result.fastbatPvalue, expectedFastbatPvalue),
                 "mBAT pruned set fastBAT statistics differ") &&
           check(result.eigenvalueCount == 3 && close(result.mbatChisq, 20.25) &&
                     close(result.mbatPvalue, expectedMbatPvalue),
                 "mBAT pruned set z-score order or mBAT statistics differ") &&
           check(close(result.combinedPvalue, expectedCombinedPvalue(result.mbatPvalue, result.fastbatPvalue)),
                 "mBAT pruned set combined pvalue differs");
}

bool testSetTopSNPTie() {
    Eigen::MatrixXf correlation = Eigen::MatrixXf::Identity(2, 2);
    const MBAT::SetResult result = MBAT::evaluateSet(
        {1, 0}, {"snp0", "snp1"}, {0.05, 0.05}, {1.0, 1.0}, {1.0, 1.0}, {4.0, 2.0}, 0.9, 1.0,
        [correlation](const std::vector<int>& indices) {
            return SBAT::Result{correlation, {0, 1}, static_cast<int>(indices.size()), Eigen::VectorXd::Ones(2)};
        });
    return check(result.multiSNP && result.count == 2 && close(result.fastbatChisq, 6.0),
                 "mBAT tied set output-relevant fields differ") &&
           check(close(result.topPvalue, 0.05) && result.topName == "snp1",
                 "mBAT set did not retain the first top-SNP tie");
}

bool testSetOutputFormatting() {
    const std::string compactHeader = "Set\tNo.SNPs\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo\n";
    const std::string optionalColumns = "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    std::ostringstream compactHeaderOut;
    MBAT::writeSetHeader(compactHeaderOut, false);
    std::ostringstream fullHeaderOut;
    MBAT::writeSetHeader(fullHeaderOut, true);

    const MBAT::SetOutputRecord record = {"set1", 7, "rs7", 1e-7, 3, 12.5, 2e-8, 3e-6, 9.25, 0.0001};
    const std::string compactRow = "set1\t7\trs7\t1e-07\t3\t12.5\t2e-08\n";
    const std::string optionalValues = "\t3e-06\t9.25\t0.0001";
    std::ostringstream compactRowOut;
    MBAT::writeSetRow(compactRowOut, record, false);
    std::ostringstream fullRowOut;
    MBAT::writeSetRow(fullRowOut, record, true);

    return check(compactHeaderOut.str() == compactHeader, "mBAT compact set header differs") &&
           check(fullHeaderOut.str() == compactHeader.substr(0, compactHeader.size() - 1) + optionalColumns + "\n",
                 "mBAT full set header differs") &&
           check(compactRowOut.str() == compactRow, "mBAT compact set row differs") &&
           check(fullRowOut.str() == compactRow.substr(0, compactRow.size() - 1) + optionalValues + "\n",
                 "mBAT full set row differs");
}

bool testGeneOutputFormatting() {
    const std::string compactHeader =
        "Gene\tChr\tStart\tEnd\tNo.SNPs\tSNP_start\tSNP_end\tTopSNP\tTopSNP_Pvalue\tNo.Eigenvalues\tChisq_mBAT\tP_mBATcombo\n";
    const std::string optionalColumns = "\tP_mBAT\tChisq_fastBAT\tP_fastBAT";
    std::ostringstream compactHeaderOut;
    MBAT::writeGeneHeader(compactHeaderOut, false);
    std::ostringstream fullHeaderOut;
    MBAT::writeGeneHeader(fullHeaderOut, true);

    const MBAT::GeneOutputRecord record = {
        "gene1", 2, 100, 200, 4, "rs1", "rs4", "rs3", 0.00001, 2, 8.5, 1e-6, 0.0002, 6.25, 0.01};
    const std::string compactRow = "gene1\t2\t100\t200\t4\trs1\trs4\trs3\t1e-05\t2\t8.5\t1e-06\n";
    const std::string optionalValues = "\t0.0002\t6.25\t0.01";
    std::ostringstream compactRowOut;
    MBAT::writeGeneRow(compactRowOut, record, false);
    std::ostringstream fullRowOut;
    MBAT::writeGeneRow(fullRowOut, record, true);

    return check(compactHeaderOut.str() == compactHeader, "mBAT compact gene header differs") &&
           check(fullHeaderOut.str() == compactHeader.substr(0, compactHeader.size() - 1) + optionalColumns + "\n",
                 "mBAT full gene header differs") &&
           check(compactRowOut.str() == compactRow, "mBAT compact gene row differs") &&
           check(fullRowOut.str() == compactRow.substr(0, compactRow.size() - 1) + optionalValues + "\n",
                 "mBAT full gene row differs");
}

int main() {
    if (!testSvd() || !testAssociation() || !testSetSingleton() || !testSetPruning() || !testSetTopSNPTie() ||
        !testSetOutputFormatting() || !testGeneOutputFormatting()) return 1;
#ifndef _WIN32
    if (!testNegativeEigenvaluesExit()) return 1;
#endif
    const double first = 0.2;
    const double second = 0.1;
    const double statistic = 0.5 * (std::tan((0.5 - first) * M_PI) + std::tan((0.5 - second) * M_PI));
    if (!check(close(MBAT::combinedPvalue(first, second), 0.5 - std::atan(statistic) / M_PI),
               "mBAT combined p-value differs")) return 1;

    const double tiny = 1e-20;
    const double other = 0.25;
    const double tinyStatistic = 0.5 * (1.0 / tiny / M_PI + std::tan((0.5 - other) * M_PI));
    const double tinyExpected = tinyStatistic > 1e15 ? 1.0 / tinyStatistic / M_PI : 0.5 - std::atan(tinyStatistic) / M_PI;
    if (!check(close(MBAT::combinedPvalue(tiny, other), tinyExpected), "mBAT small-p approximation differs")) return 1;

    const double bothStatistic = 0.5 * (1.0 / tiny / M_PI + 1.0 / 1e-30 / M_PI);
    const double bothExpected = 1.0 / bothStatistic / M_PI;
    if (!check(close(MBAT::combinedPvalue(tiny, 1e-30), bothExpected), "mBAT two-small-p approximation differs")) return 1;

    const double oneStatistic = 0.5 * (std::tan((0.5 - (1.0 - 1e-16)) * M_PI) + std::tan((0.5 - second) * M_PI));
    return check(close(MBAT::combinedPvalue(1.0, second), 0.5 - std::atan(oneStatistic) / M_PI),
                 "mBAT unit-p boundary differs")
               ? 0
               : 1;
}
