#pragma once

// Uniform diagonal shift of a symmetric operator.
#include "linalg/SymmetricOperator.hpp"

namespace gcta_linalg {

/// The shifted operator $A+\theta I$. The inner operator is referenced, not
/// owned, and must outlive the shift.
template <typename Scalar>
class Shifted final : public SymmetricOperator<Scalar> {
  public:
    using Matrix = typename SymmetricOperator<Scalar>::Matrix;

    /// Construct $A+\theta I$.
    /// @param[in] inner Operator $A$.
    /// @param[in] shift Scalar $\theta$ added to every diagonal entry.
    Shifted(const SymmetricOperator<Scalar>& inner, Scalar shift) : inner_(inner), shift_(shift) {
    }

    Eigen::Index size() const override {
        return inner_.size();
    }

  private:
    /// Apply $(A+\theta I)X$ without forming the shifted matrix.
    Matrix apply_matrix(const Matrix& mat) const override {
        Matrix product = inner_.apply(mat);
        product += shift_ * mat;
        return product;
    }

    const SymmetricOperator<Scalar>& inner_;
    Scalar shift_;
};

} // namespace gcta_linalg
