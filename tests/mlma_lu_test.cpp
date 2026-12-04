#include "analysis/mlma/MLMA.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <iostream>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance) {
    return std::fabs(actual - expected) <= tolerance * std::max(1.0, std::fabs(expected));
}

bool test_single_element() {
    float matrix[] = {2.0f};
    double logdet = 0.0;
    if (!check(mlma::invert_flat_lu(1, matrix, logdet), "MLMA LU single-element inversion failed")) return false;
    if (!check(close(matrix[0], 0.5, 1e-6), "MLMA LU single-element inverse differs")) return false;
    return check(close(logdet, std::log(2.0), 1e-6),
                 "MLMA LU single-element log determinant differs");
}

bool test_pivot_required() {
    // Row-major [[0, 2], [3, 4]] needs a row interchange; det = -6.
    float matrix[] = {0.0f, 2.0f, 3.0f, 4.0f};
    double logdet = 0.0;
    if (!check(mlma::invert_flat_lu(2, matrix, logdet), "MLMA LU pivoted inversion failed")) return false;
    if (!check(close(matrix[0], -2.0 / 3.0, 1e-6) && close(matrix[1], 1.0 / 3.0, 1e-6),
               "MLMA LU pivoted inverse first row differs")) return false;
    if (!check(close(matrix[2], 1.0 / 2.0, 1e-6) && close(matrix[3], 0.0, 1e-6),
               "MLMA LU pivoted inverse second row differs")) return false;
    return check(close(logdet, std::log(6.0), 1e-6),
                 "MLMA LU pivoted log determinant differs");
}

bool test_non_symmetric_layout() {
    // Row-major [[1, 2], [3, 5]] has inverse [[-5, 2], [3, -1]]; any transposed
    // interpretation would produce a different matrix.
    float matrix[] = {1.0f, 2.0f, 3.0f, 5.0f};
    double logdet = 0.0;
    if (!check(mlma::invert_flat_lu(2, matrix, logdet), "MLMA LU non-symmetric inversion failed")) return false;
    if (!check(close(matrix[0], -5.0, 1e-6) && close(matrix[1], 2.0, 1e-6),
               "MLMA LU non-symmetric inverse first row differs")) return false;
    if (!check(close(matrix[2], 3.0, 1e-6) && close(matrix[3], -1.0, 1e-6),
               "MLMA LU non-symmetric inverse second row differs")) return false;
    return check(close(logdet, 0.0, 1e-6),
                 "MLMA LU non-symmetric log determinant differs");
}

bool test_singular_matrix() {
    float matrix[] = {1.0f, 2.0f, 2.0f, 4.0f};
    float original[4];
    std::memcpy(original, matrix, sizeof(matrix));
    const double sentinel = 123.5;
    double logdet = sentinel;
    if (!check(!mlma::invert_flat_lu(2, matrix, logdet), "MLMA LU singular matrix reported success")) return false;
    if (!check(std::memcmp(matrix, original, sizeof(matrix)) == 0, "MLMA LU singular matrix modified the buffer")) return false;
    return check(logdet == sentinel, "MLMA LU singular matrix modified the log determinant");
}

} // namespace

int main() {
    return test_single_element() && test_pivot_required() && test_non_symmetric_layout() && test_singular_matrix() ? 0 : 1;
}
