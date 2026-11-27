#include "analysis/SBAT.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) < 2e-5 * std::max(1.0, std::abs(expected));
}

}

bool testSegments() {
    std::vector<int> include(12);
    std::vector<int> chromosomes(25, 0);
    std::vector<int> positions(25, 0);
    const std::vector<int> inputPositions{
        1000, 1001, 1002, 20000, 20001, 40000, 100, 101, 102, 70000, 70001, 70002,
    };
    for(int index = 0; index < 12; index++) {
        include[index] = 2 * (index + 1);
        chromosomes[include[index]] = index < 6 ? 1 : 2;
        positions[include[index]] = inputPositions[index];
    }
    const std::vector<SBAT::Segment> segments = SBAT::makeSegments(include, chromosomes, positions, 10000);
    const std::vector<std::vector<int>> expected{{0, 1, 2}, {3, 4}, {5}, {6, 7, 8}, {9, 10, 11}};
    if(!check(segments.size() == expected.size(), "SBAT segment count differs")) return false;
    for(int index = 0; index < static_cast<int>(expected.size()); index++) {
        if(!check(segments[index].indices == expected[index], "SBAT segment indices differ") ||
           !check(segments[index].chromosome == (index < 3 ? 1 : 2), "SBAT segment chromosome differs") ||
           !check(segments[index].start == positions[include[expected[index].front()]] &&
                  segments[index].end == positions[include[expected[index].back()]],
                  "SBAT segment boundaries differ")) return false;
    }
    return true;
}

bool testSetTopSNP() {
    bool calculatorCalled = false;
    const SBAT::SetResult result = SBAT::evaluateSet(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.05, 0.2, 0.05}, {2.0, 4.0, 1.0}, 1.0,
        [&calculatorCalled](const std::vector<int> &indices) {
            calculatorCalled = true;
            return SBAT::Result{Eigen::MatrixXf(), {0, 1, 2}, static_cast<int>(indices.size()),
                                Eigen::VectorXd::Ones(3)};
        });
    return check(calculatorCalled && result.multiSNP, "SBAT set multi-SNP path differs") &&
        check(result.count == 3 && close(result.chisq, 7.0), "SBAT set initial count or chisq sum differs") &&
        check(close(result.topPvalue, 0.05) && result.topName == "snp2", "SBAT set top-SNP tie handling differs");
}

bool testSetSingleton() {
    bool calculatorCalled = false;
    const SBAT::SetResult result = SBAT::evaluateSet(
        {1}, {"snp0", "snp1"}, {0.1, 0.2}, {9.0, 4.0}, 0.9,
        [&calculatorCalled](const std::vector<int> &) {
            calculatorCalled = true;
            return SBAT::Result{Eigen::MatrixXf(), {}, 0, Eigen::VectorXd()};
        });
    return check(!calculatorCalled, "SBAT singleton called the lambda calculator") &&
        check(result.count == 1 && close(result.chisq, 4.0) && !result.multiSNP && result.subset.empty(),
              "SBAT singleton result differs") &&
        check(close(result.pvalue, std::erfc(std::sqrt(2.0))), "SBAT singleton pvalue differs");
}

bool testSetPruning() {
    int calculatorCalls = 0;
    std::vector<int> calculatorIndices;
    const SBAT::SetResult result = SBAT::evaluateSet(
        {2, 0, 1}, {"snp0", "snp1", "snp2"}, {0.2, 0.3, 0.05}, {4.0, 9.0, 1.0}, 0.9,
        [&calculatorCalls, &calculatorIndices](const std::vector<int> &indices) {
            calculatorCalls++;
            calculatorIndices = indices;
            return SBAT::Result{Eigen::MatrixXf(), {0, 2}, 2, Eigen::VectorXd::Ones(2)};
        });
    return check(calculatorCalls == 1 && calculatorIndices == std::vector<int>({2, 0, 1}),
                 "SBAT pruned set lambda invocation differs") &&
        check(result.multiSNP && result.count == 2 && result.subset == std::vector<int>({0, 2}),
              "SBAT pruned set count or subset differs") &&
        check(close(result.chisq, 10.0), "SBAT pruned set chisq differs") &&
        check(close(result.pvalue, 0.00689306), "SBAT pruned set pvalue differs");
}

int main() {
    if(!testSegments() || !testSetTopSNP() || !testSetSingleton() || !testSetPruning()) return 1;
    Eigen::MatrixXf genotypes(4, 3);
    genotypes.col(0) << 1.0f, -1.0f, 1.0f, -1.0f;
    genotypes.col(1) = genotypes.col(0);
    genotypes.col(2) << 1.0f, 1.0f, -1.0f, -1.0f;
    const SBAT::Result unpruned = SBAT::calculateLambda(genotypes, 1.0);
    if(!check(unpruned.count == 3 && unpruned.subset == std::vector<int>({0, 1, 2}),
              "SBAT unpruned subset differs") ||
       !check(unpruned.eigenvalues.size() == 3 && close(unpruned.eigenvalues[0], 0.0) &&
              close(unpruned.eigenvalues[1], 1.0) && close(unpruned.eigenvalues[2], 2.0),
              "SBAT unpruned eigenvalues differ") ||
       !check(close(unpruned.correlation(0, 1), 1.0) && close(unpruned.correlation(0, 2), 0.0) &&
              close(unpruned.correlation(1, 2), 0.0), "SBAT correlation matrix differs")) return 1;
    const std::vector<double> chisq{1.0, 2.0, 3.0};
    const SBAT::FastBATResult unprunedFastBAT = SBAT::evaluateFastBAT(chisq, 6.0, 1.0, unpruned);
    if(!check(close(unprunedFastBAT.chisq, 6.0) && close(unprunedFastBAT.pvalue, 0.1332937630924),
              "SBAT unpruned fastBAT result differs")) return 1;

    genotypes.col(1) = -genotypes.col(0);
    genotypes.col(2) = genotypes.col(0);
    const std::vector<int> removed = SBAT::removeCorrelated(genotypes.transpose() * genotypes, 0.9);
    if(!check(removed == std::vector<int>({1, 2}), "SBAT absolute-correlation removal differs")) return 1;
    const SBAT::Result pruned = SBAT::calculateLambda(genotypes, 0.9);
    const SBAT::FastBATResult prunedFastBAT = SBAT::evaluateFastBAT(chisq, 6.0, 0.9, pruned);
    return (check(pruned.count == 1 && pruned.subset == std::vector<int>({0}), "SBAT pruned subset differs") &&
        check(pruned.eigenvalues.size() == 1 && close(pruned.eigenvalues[0], 1.0),
              "SBAT pruned eigenvalue differs") &&
        check(pruned.correlation.rows() == 3 && pruned.correlation.cols() == 3 &&
              close(pruned.correlation(0, 1), -1.0) && close(pruned.correlation(0, 2), 1.0),
              "SBAT original correlation matrix differs") &&
        check(close(prunedFastBAT.chisq, 1.0) && close(prunedFastBAT.pvalue, std::erfc(std::sqrt(0.5))),
              "SBAT pruned fastBAT result differs")) ? 0 : 1;
}
