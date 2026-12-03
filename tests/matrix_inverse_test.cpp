#include "infra/matrix_inverse.h"

#include <Eigen/Eigen>

#include <cmath>
#include <iostream>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

bool inverse_matches(Eigen::MatrixXd input, INVmethod requested, INVmethod expected) {
    Eigen::MatrixXd actual = input;
    double logdet = 0.0;
    int rank = -1;
    if (!SquareMatrixInverse(actual, logdet, rank, requested)) return false;
    return requested == expected && actual.isApprox(input.inverse(), 1e-10) &&
           std::abs(logdet - std::log(std::abs(input.determinant()))) < 1e-10;
}

int main() {
    Eigen::MatrixXd positive(2, 2);
    positive << 4.0, 1.0, 1.0, 3.0;
    if (!inverse_matches(positive, INVmethod::INV_LLT, INVmethod::INV_LLT)) return fail("LLT inversion failed");
    if (!inverse_matches(positive, INVmethod::INV_LU, INVmethod::INV_LU)) return fail("LU inversion failed");
    if (!inverse_matches(positive, INVmethod::INV_QR, INVmethod::INV_QR)) return fail("QR inversion failed");
    if (!inverse_matches(positive, INVmethod::INV_FQR, INVmethod::INV_QR)) return fail("column-pivoted QR inversion failed");

    Eigen::MatrixXd indefinite(2, 2);
    indefinite << 0.0, 1.0, 1.0, 0.0;
    if (!inverse_matches(indefinite, INVmethod::INV_LLT, INVmethod::INV_LU)) return fail("LLT to LU fallback failed");

    Eigen::MatrixXd singular = Eigen::MatrixXd::Zero(2, 2);
    double logdet = 1.0;
    int rank = -1;
    INVmethod method = INVmethod::INV_LU;
    if (SquareMatrixInverse(singular, logdet, rank, method) || rank != 0 || method != INVmethod::INV_LU) {
        return fail("zero matrix was not rejected");
    }
    singular << 1.0, 2.0, 2.0, 4.0;
    method = INVmethod::INV_FQR;
    if (SquareMatrixInverse(singular, logdet, rank, method) || rank != 1 || method != INVmethod::INV_FQR) {
        return fail("rank-deficient matrix was not rejected");
    }

    method = INVmethod::INV_SVD;
    rank = -1;
    if (SquareMatrixInverse(positive, logdet, rank, method) || rank != 0 || method != INVmethod::INV_ERR) {
        return fail("unsupported inverse method was not rejected");
    }
    if (sgn(-4) != -1 || sgn(0) != 0 || sgn(8) != 1) return fail("sign helper failed");
    return 0;
}
