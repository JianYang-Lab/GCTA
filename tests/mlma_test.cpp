#include "analysis/MLMA.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

bool invert(int size, float *matrix) {
    Eigen::MatrixXf dense(size, size);
    for(int i = 0; i < size; i++) {
        for(int j = 0; j < size; j++) dense(i, j) = matrix[i * size + j];
    }
    dense = dense.inverse();
    for(int i = 0; i < size; i++) {
        for(int j = 0; j < size; j++) matrix[i * size + j] = dense(i, j);
    }
    return true;
}

template<typename Scalar>
bool testLocoGrm() {
    const std::vector<int> chrs{1, 2, 1, 3};
    std::vector<float> skipped(9, 20.0f);
    std::vector<float> chr2{
        1.0f, 1.0f, 2.0f,
        1.0f, 2.0f, 3.0f,
        2.0f, 3.0f, 4.0f,
    };
    std::vector<float> duplicate(9, 40.0f);
    std::vector<float> chr3{
        3.0f, 5.0f, 7.0f,
        5.0f, 5.0f, 11.0f,
        7.0f, 11.0f, 9.0f,
    };
    const std::vector<float *> grmChrs{skipped.data(), chr2.data(), duplicate.data(), chr3.data()};
    const std::vector<float> markerCount{2.0f, 4.0f, 8.0f, 12.0f};
    const std::vector<int> kp{2, 0, 1};

    const MLMA::Matrix<Scalar> actual = MLMA::makeLocoGrm<Scalar>(0, chrs, grmChrs, markerCount, kp, 3);
    MLMA::Matrix<Scalar> expected(3, 3);
    expected << 7.75f, 5.75f, 9.0f,
                5.75f, 2.5f, 4.0f,
                9.0f, 4.0f, 4.25f;
    for(int i = 0; i < 3; i++) {
        for(int j = 0; j < 3; j++) {
            if(!check(actual(i, j) == expected(i, j), "MLMA LOCO GRM differs")) return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testSmall(double tolerance) {
    float phenotype[] = {1.0f, 2.0f, 3.0f};
    MLMA::Matrix<Scalar> inverseVariance = 2.0 * MLMA::Matrix<Scalar>::Identity(3, 3);
    std::vector<std::pair<int, int>> calls;
    const MLMA::BlockReader reader = [&calls](int start, int count) {
        calls.emplace_back(start, count);
        Eigen::MatrixXf block(3, 3);
        block << 1.0f, 0.0f, 0.0f,
                 0.0f, 1.0f, 0.0f,
                 1.0f, 1.0f, 0.0f;
        return block;
    };
    const MLMA::Input<Scalar> input{phenotype, inverseVariance, 3, 3, reader};
    const MLMA::Result<Scalar> result = MLMA::run(input);
    if(!check(inverseVariance.rows() == 0 && inverseVariance.cols() == 0, "MLMA did not clear Vi") ||
       !check(calls == std::vector<std::pair<int, int>>{{0, 3}}, "MLMA small block calls differ") ||
       !check(close(result.beta[0], 2.0, tolerance) && close(result.se[0], 0.5, tolerance),
              "MLMA first unadjusted estimate differs") ||
       !check(close(result.beta[1], 2.5, tolerance) && close(result.se[1], 0.5, tolerance),
              "MLMA second unadjusted estimate differs") ||
       !check(result.pval[0] >= 0.0 && result.pval[0] <= 1.0 && result.pval[1] >= 0.0 && result.pval[1] <= 1.0,
              "MLMA p-values are invalid")) return false;

    MLMA::Matrix<Scalar> covariance = 2.0 * MLMA::Matrix<Scalar>::Identity(3, 3);
    MLMA::Matrix<Scalar> fixed = MLMA::Matrix<Scalar>::Ones(3, 1);
    const MLMA::CovariateInput<Scalar> covariateInput{
        phenotype, covariance, fixed, 1, 3, 3, reader, invert,
    };
    const MLMA::Result<Scalar> adjusted = MLMA::runWithCovariates(covariateInput);
    if(!check(covariance.rows() == 0 && covariance.cols() == 0, "MLMA covariate path did not clear Vi") ||
       !check(close(adjusted.beta[0], 0.0, tolerance) && close(adjusted.se[0], std::sqrt(0.75), tolerance),
              "MLMA first covariate-adjusted estimate differs") ||
       !check(close(adjusted.beta[1], 1.5, tolerance) && close(adjusted.se[1], std::sqrt(0.75), tolerance),
              "MLMA second covariate-adjusted estimate differs") ||
       !check(adjusted.pval[0] >= 0.0 && adjusted.pval[0] <= 1.0 &&
              adjusted.pval[1] >= 0.0 && adjusted.pval[1] <= 1.0,
              "MLMA covariate-adjusted p-values are invalid")) return false;

    MLMA::Matrix<Scalar> negative = -2.0 * MLMA::Matrix<Scalar>::Identity(3, 3);
    const MLMA::Input<Scalar> negativeInput{phenotype, negative, 3, 3, reader};
    const MLMA::Result<Scalar> sentinel = MLMA::run(negativeInput);
    return check(sentinel.pval[0] == 2.0 && sentinel.pval[1] == 2.0,
                 "MLMA sentinel p-values differ");
}

template<typename Scalar>
bool testLargeBlocks(double tolerance) {
    float phenotype[] = {0.0f, 1.0f};
    std::vector<std::pair<int, int>> calls;
    const MLMA::BlockReader reader = [&calls](int start, int count) {
        calls.emplace_back(start, count);
        Eigen::MatrixXf block(2, count);
        for(int column = 0; column < count; column++) {
            block(0, column) = 0.0f;
            block(1, column) = 1.0f;
        }
        return block;
    };
    MLMA::Matrix<Scalar> inverseVariance = MLMA::Matrix<Scalar>::Identity(2, 2);
    const MLMA::Input<Scalar> input{phenotype, inverseVariance, 2, 10001, reader};
    const MLMA::Result<Scalar> result = MLMA::run(input);
    if(!check(calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
              "MLMA large block calls differ") ||
       !check(close(result.beta[10000], 1.0, tolerance) && close(result.se[10000], 1.0, tolerance),
              "MLMA second-block estimate differs")) return false;

    calls.clear();
    MLMA::Matrix<Scalar> covariance = MLMA::Matrix<Scalar>::Identity(2, 2);
    MLMA::Matrix<Scalar> fixed = MLMA::Matrix<Scalar>::Ones(2, 1);
    const MLMA::CovariateInput<Scalar> covariateInput{
        phenotype, covariance, fixed, 1, 2, 10001, reader, invert,
    };
    const MLMA::Result<Scalar> adjusted = MLMA::runWithCovariates(covariateInput);
    return check(calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
                 "MLMA covariate large block calls differ") &&
        check(close(adjusted.beta[10000], 1.0, tolerance) &&
              close(adjusted.se[10000], std::sqrt(2.0), tolerance),
              "MLMA covariate second-block estimate differs");
}

}

int main() {
    return testLocoGrm<float>() && testLocoGrm<double>() &&
        testSmall<float>(2e-5) && testSmall<double>(2e-5) &&
        testLargeBlocks<float>(2e-5) && testLargeBlocks<double>(2e-5) ? 0 : 1;
}
