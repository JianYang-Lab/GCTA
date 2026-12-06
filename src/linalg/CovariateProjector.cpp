#include "linalg/CovariateProjector.h"

namespace gcta_linalg {

template <typename Scalar>
CovariateProjector<Scalar>::CovariateProjector(const Matrix& basis) : basis_(basis), basis_transpose_(basis.transpose()) {
}

template <typename Scalar>
void CovariateProjector<Scalar>::remove_fixed_effects(Matrix& mat) const {
    const Matrix coefficients = basis_transpose_ * mat;
    mat.noalias() -= basis_ * coefficients;
}

// Both precisions are instantiated here so that users need only the header.
template class CovariateProjector<float>;
template class CovariateProjector<double>;

} // namespace gcta_linalg
