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

int main() {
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

    genotypes.col(1) = -genotypes.col(0);
    genotypes.col(2) = genotypes.col(0);
    const std::vector<int> removed = SBAT::removeCorrelated(genotypes.transpose() * genotypes, 0.9);
    if(!check(removed == std::vector<int>({1, 2}), "SBAT absolute-correlation removal differs")) return 1;
    const SBAT::Result pruned = SBAT::calculateLambda(genotypes, 0.9);
    return (check(pruned.count == 1 && pruned.subset == std::vector<int>({0}), "SBAT pruned subset differs") &&
        check(pruned.eigenvalues.size() == 1 && close(pruned.eigenvalues[0], 1.0),
              "SBAT pruned eigenvalue differs") &&
        check(pruned.correlation.rows() == 3 && pruned.correlation.cols() == 3 &&
              close(pruned.correlation(0, 1), -1.0) && close(pruned.correlation(0, 2), 1.0),
              "SBAT original correlation matrix differs")) ? 0 : 1;
}
