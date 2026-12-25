#include "BackendHooks.h"

#include <stdexcept>
#include <string>

namespace gcta_linalg {
namespace metal {
namespace {

[[noreturn]] void throw_metal_disabled(const char* operation) {
    throw std::runtime_error(std::string(operation) +
                             ": Metal backend requested, but GCTA was built without GCTA_ENABLE_METAL");
}

} // namespace

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext&,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&&,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&&,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&&) {
    throw_metal_disabled("make_symmetric");
}

template <typename Scalar>
void gemm(const ExecutionContext&, ConstMatrixView<Scalar>, ConstMatrixView<Scalar>, MatrixView<Scalar>, Transpose,
          Transpose, Scalar, Scalar) {
    throw_metal_disabled("gemm");
}

template <typename Scalar>
void syrk_lower(const ExecutionContext&, ConstMatrixView<Scalar>, MatrixView<Scalar>, Scalar, Scalar) {
    throw_metal_disabled("syrk_lower");
}

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(const ExecutionContext&, Eigen::Index,
                                                                            Eigen::Index, MatrixView<double>, bool) {
    throw_metal_disabled("make_partitioned_grm_accumulator");
}

bool cholesky_inverse(const ExecutionContext&, Eigen::MatrixXd&, double&) {
    throw_metal_disabled("cholesky_inverse");
}

SymmetricEigenResult symmetric_eigen(const ExecutionContext&, const Eigen::MatrixXd&) {
    throw_metal_disabled("symmetric_eigen");
}

void require_backend(const ExecutionContext&) {
    throw_metal_disabled("--device metal");
}

std::string device_name(const ExecutionContext&) {
    throw_metal_disabled("device_name");
}

void compute_ld_window(const ExecutionContext&, ConstMatrixView<double>, ConstMatrixView<double>, double,
                       const std::vector<uint32_t>&, const LdStripConsumer&) {
    throw_metal_disabled("compute_ld_window");
}

template std::unique_ptr<const SymmetricOperator<float>> make_symmetric<float>(
    const ExecutionContext&, Eigen::MatrixXf&&, Eigen::MatrixXf&&, Eigen::VectorXf&&);
template std::unique_ptr<const SymmetricOperator<double>> make_symmetric<double>(
    const ExecutionContext&, Eigen::MatrixXd&&, Eigen::MatrixXd&&, Eigen::VectorXd&&);

template void gemm<float>(const ExecutionContext&, ConstMatrixView<float>, ConstMatrixView<float>, MatrixView<float>,
                          Transpose, Transpose, float, float);
template void gemm<double>(const ExecutionContext&, ConstMatrixView<double>, ConstMatrixView<double>,
                           MatrixView<double>, Transpose, Transpose, double, double);

template void syrk_lower<float>(const ExecutionContext&, ConstMatrixView<float>, MatrixView<float>, float, float);
template void syrk_lower<double>(const ExecutionContext&, ConstMatrixView<double>, MatrixView<double>, double, double);

} // namespace metal
} // namespace gcta_linalg
