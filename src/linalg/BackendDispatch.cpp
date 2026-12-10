#include "BackendHooks.h"

#include "linalg/Gemm.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/Syrk.h"

#include <stdexcept>
#include <utility>

namespace gcta_linalg {

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext& context,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("make_symmetric: context.num_threads must not be negative");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        return cpu::make_symmetric<Scalar>(std::move(packed_triangles), std::move(cross_block),
                                           std::move(diagonal));
    case BackendKind::Cuda:
        return cuda::make_symmetric<Scalar>(context, std::move(packed_triangles), std::move(cross_block),
                                            std::move(diagonal));
    }
    throw std::invalid_argument("make_symmetric: unknown backend");
}

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal) {
    return make_symmetric<Scalar>(ExecutionContext{}, std::move(packed_triangles), std::move(cross_block),
                                  std::move(diagonal));
}

template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, const Transpose transpose_lhs, const Transpose transpose_rhs, const Scalar alpha,
          const Scalar beta) {
    switch (context.backend) {
    case BackendKind::Cpu:
        cpu::gemm<Scalar>(context, lhs, rhs, output, transpose_lhs, transpose_rhs, alpha, beta);
        return;
    case BackendKind::Cuda:
        cuda::gemm<Scalar>(context, lhs, rhs, output, transpose_lhs, transpose_rhs, alpha, beta);
        return;
    }
    throw std::invalid_argument("gemm: unknown backend");
}

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                const Scalar alpha, const Scalar beta) {
    switch (context.backend) {
    case BackendKind::Cpu:
        cpu::syrk_lower<Scalar>(context, input, output, alpha, beta);
        return;
    case BackendKind::Cuda:
        cuda::syrk_lower<Scalar>(context, input, output, alpha, beta);
        return;
    }
    throw std::invalid_argument("syrk_lower: unknown backend");
}

template std::unique_ptr<const SymmetricOperator<float>> make_symmetric<float>(
    const ExecutionContext&, Eigen::MatrixXf&&, Eigen::MatrixXf&&, Eigen::VectorXf&&);
template std::unique_ptr<const SymmetricOperator<double>> make_symmetric<double>(
    const ExecutionContext&, Eigen::MatrixXd&&, Eigen::MatrixXd&&, Eigen::VectorXd&&);

template std::unique_ptr<const SymmetricOperator<float>> make_symmetric<float>(
    Eigen::MatrixXf&&, Eigen::MatrixXf&&, Eigen::VectorXf&&);
template std::unique_ptr<const SymmetricOperator<double>> make_symmetric<double>(
    Eigen::MatrixXd&&, Eigen::MatrixXd&&, Eigen::VectorXd&&);

template void gemm<float>(const ExecutionContext&, ConstMatrixView<float>, ConstMatrixView<float>, MatrixView<float>,
                          Transpose, Transpose, float, float);
template void gemm<double>(const ExecutionContext&, ConstMatrixView<double>, ConstMatrixView<double>,
                           MatrixView<double>, Transpose, Transpose, double, double);

template void syrk_lower<float>(const ExecutionContext&, ConstMatrixView<float>, MatrixView<float>, float, float);
template void syrk_lower<double>(const ExecutionContext&, ConstMatrixView<double>, MatrixView<double>, double, double);

} // namespace gcta_linalg
