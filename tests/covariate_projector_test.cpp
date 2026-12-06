// Check the fixed-effects projection against the dense $M = I - QQ^T$ product,
// its idempotence, and the Projected and Shifted operator compositions, in both
// precisions.
#include "linalg/CovariateProjector.h"
#include "linalg/Projected.hpp"
#include "linalg/Shifted.hpp"
#include "linalg/SymmetricOperator.hpp"
#include <Eigen/Dense>

#include <iostream>

namespace {

/// Report an operator's size through the operator interface. The helper stays
/// out of line so the virtual dispatch is not folded into the call sites: the
/// size() definitions are part of the interface contract and are exercised as
/// real dispatches, the way linked backends are consumed.
template <typename Scalar>
__attribute__((noinline)) Eigen::Index reported_size(const gcta_linalg::SymmetricOperator<Scalar>& op) {
    return op.size();
}

/// Dense symmetric operator standing in for a backend operator.
template <typename Scalar>
struct DenseOperator : gcta_linalg::SymmetricOperator<Scalar> {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    Matrix matrix_;

    Eigen::Index size() const override {
        return matrix_.rows();
    }

  private:
    Matrix apply_matrix(const Matrix& rhs) const override {
        return matrix_ * rhs;
    }
};

template <typename Scalar>
int check_precision(double tolerance) {
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
    constexpr int DIM = 60;
    constexpr int COVARIATES = 5;
    constexpr int VECTORS = 9;
    const Eigen::HouseholderQR<Matrix> basis_qr(Matrix::Random(DIM, COVARIATES));
    const Matrix basis = basis_qr.householderQ() * Matrix::Identity(DIM, COVARIATES);
    const gcta_linalg::CovariateProjector<Scalar> projector(basis);
    const Matrix vectors = Matrix::Random(DIM, VECTORS);
    const Eigen::MatrixXd dense_projection = Eigen::MatrixXd::Identity(DIM, DIM) -
                                             basis.template cast<double>() * basis.transpose().template cast<double>();

    // The projection removes the basis component of every column.
    Matrix projected = vectors;
    projector.remove_fixed_effects(projected);
    const Eigen::MatrixXd reference = dense_projection * vectors.template cast<double>();
    double relative = (projected.template cast<double>() - reference).norm() / reference.norm();
    if (!(relative < tolerance)) {
        std::cerr << "projection relative error=" << relative << '\n';
        return 1;
    }

    // Projection is idempotent: applying it twice changes nothing.
    Matrix twice_projected = projected;
    projector.remove_fixed_effects(twice_projected);
    relative = (twice_projected.template cast<double>() - projected.template cast<double>()).norm() /
               projected.template cast<double>().norm();
    if (!(relative < tolerance)) {
        std::cerr << "idempotence relative error=" << relative << '\n';
        return 2;
    }

    // Projected composes the projection on both sides of an inner operator.
    const Matrix factors = Matrix::Random(DIM, DIM);
    DenseOperator<Scalar> inner;
    inner.matrix_ = (factors * factors.transpose()).template cast<Scalar>() / DIM +
                    Matrix::Identity(DIM, DIM);
    const gcta_linalg::Projected<Scalar> composed(inner, projector);
    const Eigen::MatrixXd composition_reference =
        dense_projection * inner.matrix_.template cast<double>() * dense_projection * vectors.template cast<double>();
    const Eigen::MatrixXd composition = composed.apply(vectors).template cast<double>();
    relative = (composition.template cast<double>() - composition_reference).norm() / composition_reference.norm();
    if (!(relative < tolerance)) {
        std::cerr << "projected composition relative error=" << relative << '\n';
        return 3;
    }

    // Shifted adds the uniform diagonal shift to the composed operator.
    constexpr double SHIFT = 0.75;
    const gcta_linalg::Shifted<Scalar> shifted(composed, static_cast<Scalar>(SHIFT));
    const Eigen::MatrixXd shift_reference = composition_reference + SHIFT * vectors.template cast<double>();
    const Eigen::MatrixXd shifted_product = shifted.apply(vectors).template cast<double>();
    relative = (shifted_product.template cast<double>() - shift_reference).norm() / shift_reference.norm();
    if (!(relative < tolerance)) {
        std::cerr << "shifted composition relative error=" << relative << '\n';
        return 4;
    }

    // The composed operators report the inner operator's dimension.
    if (reported_size(composed) != DIM || reported_size(shifted) != DIM) {
        std::cerr << "composed size=" << reported_size(composed) << " shifted size=" << reported_size(shifted)
                  << '\n';
        return 5;
    }
    return 0;
}

} // namespace

int main() {
    if (const int status = check_precision<double>(1e-12); status != 0) return status;
    if (const int status = check_precision<float>(1e-5); status != 0) return status;
    return 0;
}
