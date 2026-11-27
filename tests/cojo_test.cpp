#include "analysis/COJO.h"

#include <Eigen/Dense>
#include <Eigen/SparseCore>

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

bool close(double actual, double expected, double tolerance = 2e-5) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

template<typename Scalar>
COJO::Sparse<Scalar> identity(int size) {
    COJO::Sparse<Scalar> matrix(size, size);
    matrix.setIdentity();
    return matrix;
}

template<typename Scalar>
COJO::Sparse<Scalar> zMatrix(bool normalized) {
    COJO::Sparse<Scalar> matrix(1, 2);
    matrix.insert(0, 1) = normalized ? 0.5 : 0.25;
    matrix.finalize();
    return matrix;
}

template<typename Scalar>
bool testLD() {
    COJO::Sparse<Scalar> B(2, 2);
    B.insert(1, 0) = 1.5;
    B.finalize();
    COJO::Vector<Scalar> variances(2);
    variances << 4.0, 9.0;
    const COJO::Matrix<Scalar> correlation = COJO::ldCorrelation(B, variances, {0, 1});
    return check(close(correlation(0, 0), 1.0) && close(correlation(1, 1), 1.0) &&
                 close(correlation(0, 1), 0.25) && close(correlation(1, 0), 0.25),
                 "COJO LD correlation differs");
}

template<typename Scalar>
bool testPrecision() {
    COJO::Vector<Scalar> beta(2), betaSe(2), D_N(2), Nd(2), MSX(2), MSX_B(2);
    beta << 2.0, 4.0;
    betaSe << 0.5, 0.6;
    D_N << 9.0, 16.0;
    Nd << 100.0, 120.0;
    MSX << 2.0, 3.0;
    MSX_B << 1.0, 1.2;
    COJO::Sparse<Scalar> B_N, B_N_i, B_i, Z_N, Z;
    int initializeBCount = 0;
    int initializeZCount = 0;
    const COJO::Initialize initializeB = [&](const std::vector<int> &) {
        initializeBCount++;
        B_N = identity<Scalar>(1);
        B_N_i = identity<Scalar>(1);
        B_i = identity<Scalar>(1);
        return true;
    };
    const COJO::Initialize initializeZ = [&](const std::vector<int> &) {
        initializeZCount++;
        Z_N = zMatrix<Scalar>(true);
        Z = zMatrix<Scalar>(false);
        return true;
    };
    double variance = 0.0;
    const COJO::Input<Scalar> input{
        beta, betaSe, D_N, Nd, MSX, MSX_B, B_N, B_N_i, B_i, Z_N, Z,
        variance, 100.0, 0.9, 0.0, true, initializeB, initializeZ,
    };

    COJO::Vector<Scalar> effects, standardErrors, pvalues;
    COJO::conditional(input, {0}, {1}, effects, standardErrors, pvalues);
    const double expectedVariance = (99.0 * 100.0 - 324.0) / 99.0;
    const double expectedConditionalSe = std::sqrt((1.0 / 360.0) *
        (expectedVariance - (360.0 * 3.975 * 4.0) / 118.0));
    if(!check(initializeBCount == 1 && initializeZCount == 1, "COJO initialization callbacks differ") ||
       !check(close(variance, expectedVariance), "COJO residual variance differs") ||
       !check(effects.size() == 1 && close(effects[0], 3.975), "COJO conditional effect differs") ||
       !check(close(standardErrors[0], expectedConditionalSe), "COJO conditional SE differs") ||
       !check(pvalues[0] >= 0.0 && pvalues[0] <= 1.0, "COJO conditional p-value is invalid")) return false;

    const COJO::Vector<Scalar> jointEffects = COJO::Vector<Scalar>::Constant(1, 18.0);
    const COJO::Vector<Scalar> marginalEffects = COJO::Vector<Scalar>::Constant(1, 2.0);
    const double directVariance = COJO::residualVariance(input, {0}, jointEffects, marginalEffects);
    if(!check(close(directVariance, expectedVariance), "COJO direct residual variance differs")) return false;

    COJO::joint(input, {0}, effects, standardErrors, pvalues);
    return check(initializeBCount == 1 && initializeZCount == 1, "COJO repeated initialization differs") &&
        check(effects.size() == 1 && close(effects[0], 18.0), "COJO joint effect differs") &&
        check(close(standardErrors[0], std::sqrt(expectedVariance)), "COJO joint SE differs") &&
        check(pvalues[0] >= 0.0 && pvalues[0] <= 1.0, "COJO joint p-value is invalid");
}

}

int main() {
    return testLD<float>() && testLD<double>() && testPrecision<float>() && testPrecision<double>() ? 0 : 1;
}
