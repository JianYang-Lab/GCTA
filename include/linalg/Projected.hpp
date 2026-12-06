#pragma once

// Fixed-effects projection composed with an inner symmetric operator.
#include "linalg/CovariateProjector.h"
#include "linalg/SymmetricOperator.hpp"

namespace gcta_linalg {

/// Evaluate $MAMX$ for $M=I-QQ^T$ without forming $M$; each column is
/// independent. The inner operator and the projector's basis are referenced,
/// not owned, and must outlive the projected operator.
template <typename Scalar>
class Projected final : public SymmetricOperator<Scalar> {
  public:
    using Matrix = typename SymmetricOperator<Scalar>::Matrix;

    /// Compose the fixed-effects projector with an inner operator.
    /// @param[in] inner Operator $A$ applied between the two projections.
    /// @param[in] projector Fixed-effects projector defining $M$.
    Projected(const SymmetricOperator<Scalar>& inner, const CovariateProjector<Scalar>& projector)
        : inner_(inner), projector_(projector) {
    }

    Eigen::Index size() const override {
        return inner_.size();
    }

  private:
    /// Apply $MAMX$ without forming $M$; input columns are processed together.
    Matrix apply_matrix(const Matrix& mat) const override {
        Matrix projected = mat;
        projector_.remove_fixed_effects(projected);
        Matrix product = inner_.apply(projected);
        projector_.remove_fixed_effects(product);
        return product;
    }

    const SymmetricOperator<Scalar>& inner_;
    CovariateProjector<Scalar> projector_;
};

} // namespace gcta_linalg
