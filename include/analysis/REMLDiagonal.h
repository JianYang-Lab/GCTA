#ifndef REML_DIAGONAL_H
#define REML_DIAGONAL_H

#include <Eigen/Dense>

namespace REMLDiagonal {
    template<typename Scalar>
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    // Scales a GRM to a unit diagonal the way --reml-diag-one always has. The
    // mean of the diagonal is read from the unmodified matrix and logged only;
    // it does not enter the scaling. Rows are then walked in order and every
    // entry on or below the diagonal is divided by that row's current diagonal,
    // which is still the original value because the diagonal is only divided by
    // itself at j == i. The mirror copy overwrites whatever an earlier row
    // wrote, so the later row fixes the scale of each off-diagonal pair: entry
    // (i, j) becomes the original (i, j) divided by the later row's diagonal,
    // not by sqrt(diag(i) * diag(j)) and not by both diagonals. No zero or non-finite
    // guard is applied, so the caller must supply a matrix with non-zero
    // diagonals.
    template<typename Scalar>
    void normalizeToUnitDiagonal(Matrix<Scalar> &matrix);

    extern template void normalizeToUnitDiagonal<float>(Matrix<float> &);
    extern template void normalizeToUnitDiagonal<double>(Matrix<double> &);
}

#endif
