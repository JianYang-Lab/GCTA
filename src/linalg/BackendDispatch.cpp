#include "BackendHooks.h"

#include "linalg/DenseSolvers.h"
#include "linalg/Gemm.h"
#include "linalg/GrmConstruction.h"
#include "linalg/LdWindow.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/PartitionedGrmAccumulator.h"
#include "linalg/Syrk.h"

#include <limits>
#include <stdexcept>
#include <utility>

namespace gcta_linalg {

PartitionedGrmAccumulator::~PartitionedGrmAccumulator() = default;

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext& context,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("make_symmetric: context.num_threads must not be negative");
    }
    const Eigen::Index size = diagonal.size();
    const Eigen::Index top_count = size / 2 + size % 2;
    if (packed_triangles.rows() != top_count || packed_triangles.cols() != top_count ||
        cross_block.rows() != top_count || cross_block.cols() != top_count) {
        throw std::invalid_argument("make_symmetric: inconsistent folded storage dimensions");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        return cpu::make_symmetric<Scalar>(std::move(packed_triangles), std::move(cross_block),
                                           std::move(diagonal));
    case BackendKind::Cuda:
        return cuda::make_symmetric<Scalar>(context, std::move(packed_triangles), std::move(cross_block),
                                            std::move(diagonal));
    case BackendKind::Metal:
        return metal::make_symmetric<Scalar>(context, std::move(packed_triangles), std::move(cross_block),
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
    if (context.num_threads < 0) {
        throw std::invalid_argument("gemm: context.num_threads must not be negative");
    }
    // Negative GPU device_id fails before device queries and before stub or
    // FP64 rejections; CPU ignores device_id.
    if ((context.backend == BackendKind::Cuda || context.backend == BackendKind::Metal) && context.device_id < 0) {
        throw std::invalid_argument("gemm: context.device_id must not be negative");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        cpu::gemm<Scalar>(context, lhs, rhs, output, transpose_lhs, transpose_rhs, alpha, beta);
        return;
    case BackendKind::Cuda:
        cuda::gemm<Scalar>(context, lhs, rhs, output, transpose_lhs, transpose_rhs, alpha, beta);
        return;
    case BackendKind::Metal:
        metal::gemm<Scalar>(context, lhs, rhs, output, transpose_lhs, transpose_rhs, alpha, beta);
        return;
    }
    throw std::invalid_argument("gemm: unknown backend");
}

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                const Scalar alpha, const Scalar beta) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("syrk_lower: context.num_threads must not be negative");
    }
    // Negative GPU device_id fails before device queries and before stub or
    // FP64 rejections; CPU ignores device_id.
    if ((context.backend == BackendKind::Cuda || context.backend == BackendKind::Metal) && context.device_id < 0) {
        throw std::invalid_argument("syrk_lower: context.device_id must not be negative");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        cpu::syrk_lower<Scalar>(context, input, output, alpha, beta);
        return;
    case BackendKind::Cuda:
        cuda::syrk_lower<Scalar>(context, input, output, alpha, beta);
        return;
    case BackendKind::Metal:
        metal::syrk_lower<Scalar>(context, input, output, alpha, beta);
        return;
    }
    throw std::invalid_argument("syrk_lower: unknown backend");
}

void gram_product(const ExecutionContext& context, ConstMatrixView<float> input, MatrixView<float> output,
                  const GramOutput triangles) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("gram_product: context.num_threads must not be negative");
    }
    if ((context.backend == BackendKind::Cuda || context.backend == BackendKind::Metal) && context.device_id < 0) {
        throw std::invalid_argument("gram_product: context.device_id must not be negative");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        gemm<float>(context, input, input, output, Transpose::No, Transpose::Yes, 1.0f, 0.0f);
        return;
    case BackendKind::Cuda:
    case BackendKind::Metal:
        if (triangles == GramOutput::LowerTriangle) {
            syrk_lower<float>(context, input, output, 1.0f, 0.0f);
        } else {
            gemm<float>(context, input, input, output, Transpose::No, Transpose::Yes, 1.0f, 0.0f);
        }
        return;
    }
    throw std::invalid_argument("gram_product: unknown backend");
}

int partitioned_grm_marker_block_size(const ExecutionContext& context) {
    switch (context.backend) {
    case BackendKind::Cpu:
        return 128;
    case BackendKind::Cuda:
    case BackendKind::Metal:
        return 1024;
    }
    throw std::invalid_argument("partitioned_grm_marker_block_size: unknown backend");
}

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(
    const ExecutionContext& context, Eigen::Index part_first, Eigen::Index part_rows, MatrixView<double> host_grm,
    bool use_fp64_on_cuda) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("make_partitioned_grm_accumulator: context.num_threads must not be negative");
    }
    if (part_first < 0 || part_rows < 0) {
        throw std::invalid_argument("make_partitioned_grm_accumulator: partition bounds must not be negative");
    }
    if (part_first > std::numeric_limits<Eigen::Index>::max() - part_rows) {
        throw std::overflow_error("make_partitioned_grm_accumulator: part_first + part_rows exceeds Eigen::Index range");
    }
    const Eigen::Index total_samples = part_first + part_rows;
    if (host_grm.rows() != part_rows || host_grm.cols() != total_samples) {
        throw std::invalid_argument("make_partitioned_grm_accumulator: host_grm shape does not match partition");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        return cpu::make_partitioned_grm_accumulator(context, part_first, part_rows, host_grm);
    case BackendKind::Cuda:
        return cuda::make_partitioned_grm_accumulator(context, part_first, part_rows, host_grm, use_fp64_on_cuda);
    case BackendKind::Metal:
        return metal::make_partitioned_grm_accumulator(context, part_first, part_rows, host_grm, use_fp64_on_cuda);
    }
    throw std::invalid_argument("make_partitioned_grm_accumulator: unknown backend");
}

bool cholesky_inverse(const ExecutionContext& context, Eigen::MatrixXd& matrix, double& logdet) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("cholesky_inverse: context.num_threads must not be negative");
    }
    if (matrix.rows() != matrix.cols()) {
        throw std::invalid_argument("cholesky_inverse: matrix must be square");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        return cpu::cholesky_inverse(context, matrix, logdet);
    case BackendKind::Cuda:
        return cuda::cholesky_inverse(context, matrix, logdet);
    case BackendKind::Metal:
        return metal::cholesky_inverse(context, matrix, logdet);
    }
    throw std::invalid_argument("cholesky_inverse: unknown backend");
}

SymmetricEigenResult symmetric_eigen(const ExecutionContext& context, const Eigen::MatrixXd& matrix) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("symmetric_eigen: context.num_threads must not be negative");
    }
    if (matrix.rows() != matrix.cols()) {
        throw std::invalid_argument("symmetric_eigen: matrix must be square");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        return cpu::symmetric_eigen(context, matrix);
    case BackendKind::Cuda:
        return cuda::symmetric_eigen(context, matrix);
    case BackendKind::Metal:
        return metal::symmetric_eigen(context, matrix);
    }
    throw std::invalid_argument("symmetric_eigen: unknown backend");
}

void require_backend(const ExecutionContext& context) {
    switch (context.backend) {
    case BackendKind::Cpu:
        return;
    case BackendKind::Cuda:
        cuda::require_backend(context);
        return;
    case BackendKind::Metal:
        metal::require_backend(context);
        return;
    }
    throw std::invalid_argument("require_backend: unknown backend");
}

std::string device_name(const ExecutionContext& context) {
    switch (context.backend) {
    case BackendKind::Cpu:
        return "";
    case BackendKind::Cuda:
        return cuda::device_name(context);
    case BackendKind::Metal:
        return metal::device_name(context);
    }
    throw std::invalid_argument("device_name: unknown backend");
}

void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip) {
    if (context.num_threads < 0) {
        throw std::invalid_argument("compute_ld_window: context.num_threads must not be negative");
    }
    if (next.cols() > 0 && next.rows() != current.rows()) {
        throw std::invalid_argument("compute_ld_window: next window sample count disagrees with current window");
    }
    if (static_cast<Eigen::Index>(band_sizes.size()) != current.cols()) {
        throw std::invalid_argument("compute_ld_window: band_sizes length must match current window marker count");
    }
    switch (context.backend) {
    case BackendKind::Cpu:
        cpu::compute_ld_window(context, current, next, alpha, band_sizes, on_strip);
        return;
    case BackendKind::Cuda:
        cuda::compute_ld_window(context, current, next, alpha, band_sizes, on_strip);
        return;
    case BackendKind::Metal:
        metal::compute_ld_window(context, current, next, alpha, band_sizes, on_strip);
        return;
    }
    throw std::invalid_argument("compute_ld_window: unknown backend");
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
