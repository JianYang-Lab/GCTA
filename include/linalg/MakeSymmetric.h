#pragma once

// Backend selection point for the symmetric operator.
#include "linalg/SymmetricOperator.hpp"

#include <memory>

namespace gcta_linalg {

/// Construct the linked backend's symmetric operator from folded storage.
/// The CPU build returns the host implementation; a device backend replaces
/// this definition at link time. The buffers follow the HostFolded contract:
/// $A=\begin{bmatrix}T&C^T\\C&B\end{bmatrix}$ split at $h=\lceil n/2\rceil$,
/// with $T$'s and $B$'s packed triangles in packed_triangles, $C$ in
/// cross_block, and $A$'s diagonal stored separately. float and double are
/// instantiated; float is what fastGREML uses, and double serves matrices
/// that originate in double precision.
/// @param[in] packed_triangles An $h \times h$ buffer with zero diagonal and odd-$n$ padding.
/// @param[in] cross_block An $h \times h$ buffer holding the bottom-by-top block.
/// @param[in] diagonal A length-$n$ vector holding each $A(i,i)$.
/// @return An immutable operator that owns the three moved buffers.
template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal);

} // namespace gcta_linalg
