#include "BackendHooks.h"

#include "HostFolded.h"

#include <utility>

namespace gcta_linalg {
namespace cpu {

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal) {
    return std::make_unique<HostFolded<Scalar>>(std::move(packed_triangles), std::move(cross_block),
                                                std::move(diagonal));
}

template std::unique_ptr<const SymmetricOperator<float>> make_symmetric<float>(
    Eigen::MatrixXf&&, Eigen::MatrixXf&&, Eigen::VectorXf&&);
template std::unique_ptr<const SymmetricOperator<double>> make_symmetric<double>(
    Eigen::MatrixXd&&, Eigen::MatrixXd&&, Eigen::VectorXd&&);

} // namespace cpu
} // namespace gcta_linalg
