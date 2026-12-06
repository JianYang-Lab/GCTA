#pragma once

// Fixed-effects projection composed with symmetric operators.
#include <Eigen/Dense>

namespace gcta_linalg {

/// Apply the fixed-effects projection $M=I-QQ^T$ without forming $M$.
/// $Q$ is an $n \times c$ orthonormal covariate basis. The projector caches $Q^T$
/// once and evaluates $X\leftarrow X-Q(Q^TX)$, avoiding an $n \times n$ matrix.
/// The input basis is referenced and must remain alive and unchanged; the cached
/// transpose is owned by the projector. float and double are instantiated.
template <typename Scalar>
class CovariateProjector {
  public:
    using Matrix = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;

    /// Construct a projector from a covariate basis. Defined out of line so that
    /// callers bind to the instantiated library copies.
    /// @param[in] basis Orthonormal basis $Q$; it must outlive the projector and remain unchanged.
    explicit CovariateProjector(const Matrix& basis);

    /// Remove fixed effects from each column in place.
    /// @param[in,out] mat Matrix $X$ to premultiply by $M$; its row count must match $Q$.
    void remove_fixed_effects(Matrix& mat) const;

  private:
    const Matrix& basis_;
    Matrix basis_transpose_;
};

} // namespace gcta_linalg
