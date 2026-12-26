#include "infra/matrix_inverse.h"

#include <Eigen/Eigen>

#include <cmath>
#include <iostream>
#include <limits>

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

bool inverse_matches(Eigen::MatrixXd input, INVmethod requested, INVmethod expected) {
    Eigen::MatrixXd actual = input;
    double logdet = 0.0;
    int rank = -1;
    if (!square_matrix_inverse(actual, logdet, rank, requested)) return false;
    return requested == expected && actual.isApprox(input.inverse(), 1e-10) &&
           std::abs(logdet - std::log(std::abs(input.determinant()))) < 1e-10;
}

int main() {
    Eigen::MatrixXd positive(2, 2);
    positive << 4.0, 1.0, 1.0, 3.0;
    if (!inverse_matches(positive, INVmethod::InvLlt, INVmethod::InvLlt)) return fail("LLT inversion failed");
    if (!inverse_matches(positive, INVmethod::InvLu, INVmethod::InvLu)) return fail("LU inversion failed");
    if (!inverse_matches(positive, INVmethod::InvQr, INVmethod::InvQr)) return fail("QR inversion failed");
    if (!inverse_matches(positive, INVmethod::InvFqr, INVmethod::InvQr)) return fail("column-pivoted QR inversion failed");

    Eigen::MatrixXd indefinite(2, 2);
    indefinite << 0.0, 1.0, 1.0, 0.0;
    if (!inverse_matches(indefinite, INVmethod::InvLlt, INVmethod::InvLu)) return fail("LLT to LU fallback failed");

    Eigen::MatrixXd singular = Eigen::MatrixXd::Zero(2, 2);
    double logdet = 1.0;
    int rank = -1;
    INVmethod method = INVmethod::InvLu;
    if (square_matrix_inverse(singular, logdet, rank, method) || rank != 0 || method != INVmethod::InvLu) {
        return fail("zero matrix was not rejected");
    }
    singular << 1.0, 2.0, 2.0, 4.0;
    method = INVmethod::InvFqr;
    if (square_matrix_inverse(singular, logdet, rank, method) || rank != 1 || method != INVmethod::InvFqr) {
        return fail("rank-deficient matrix was not rejected");
    }

    method = INVmethod::InvSvd;
    rank = -1;
    if (square_matrix_inverse(positive, logdet, rank, method) || rank != 0 || method != INVmethod::InvErr) {
        return fail("unsupported inverse method was not rejected");
    }
    if (sgn(-4) != -1 || sgn(0) != 0 || sgn(8) != 1) return fail("sign helper failed");

    // Empty and larger dense matrices through backend-dispatched LU inversion.
    Eigen::MatrixXd empty(0, 0);
    double empty_logdet = 1.0;
    if (!matrix_operations::inverse_lu(empty, empty_logdet) || empty_logdet != 0.0) {
        return fail("empty LU inversion failed");
    }
    Eigen::MatrixXd larger = Eigen::MatrixXd::Identity(64, 64) * 4.0;
    for (int i = 0; i < 64; i++) {
        for (int j = 0; j < 64; j++) {
            larger(i, j) += 0.05 * static_cast<double>(((i * 17 + j * 31) % 13) - 6);
        }
    }
    if (!inverse_matches(larger, INVmethod::InvLu, INVmethod::InvLu)) return fail("64x64 LU inversion failed");

    // Near-singular tiny determinant must fail LU inversion cleanly.
    Eigen::MatrixXd tiny = Eigen::MatrixXd::Identity(2, 2) * 1e-8;
    double tiny_logdet = 0.0;
    if (matrix_operations::inverse_lu(tiny, tiny_logdet)) return fail("tiny determinant was accepted by LU");

    // The 1x1 case isolates determinant validation from pivot selection.
    Eigen::MatrixXd nan_matrix(1, 1);
    nan_matrix(0, 0) = std::numeric_limits<double>::quiet_NaN();
    double nan_logdet = 0.0;
    if (matrix_operations::inverse_lu(nan_matrix, nan_logdet)) return fail("NaN determinant was accepted by LU");
    return 0;
}
