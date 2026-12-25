#pragma once

// Internal backend entry points called only by BackendDispatch.cpp.
// Keeping the CPU, CUDA and Metal declarations in separate namespaces lets
// CMake link CPU unconditionally alongside either each real GPU backend or its
// loud-failure stub, with zero backend #ifdefs in shared code.
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/LdWindow.h"
#include "linalg/MatrixView.hpp"
#include "linalg/PartitionedGrmAccumulator.h"
#include "linalg/SymmetricOperator.hpp"

#include <memory>
#include <string>

namespace gcta_linalg {

namespace cpu {

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal);

template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, Transpose transpose_lhs, Transpose transpose_rhs, Scalar alpha, Scalar beta);

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                Scalar alpha, Scalar beta);

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(const ExecutionContext& context,
                                                                            Eigen::Index part_first,
                                                                            Eigen::Index part_rows,
                                                                            MatrixView<double> host_grm);

bool cholesky_inverse(const ExecutionContext& context, Eigen::MatrixXd& matrix, double& logdet);

SymmetricEigenResult symmetric_eigen(const ExecutionContext& context, const Eigen::MatrixXd& matrix);

void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip);

} // namespace cpu

namespace cuda {

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext& context,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal);

template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, Transpose transpose_lhs, Transpose transpose_rhs, Scalar alpha, Scalar beta);

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                Scalar alpha, Scalar beta);

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(const ExecutionContext& context,
                                                                            Eigen::Index part_first,
                                                                            Eigen::Index part_rows,
                                                                            MatrixView<double> host_grm,
                                                                            bool use_fp64);

bool cholesky_inverse(const ExecutionContext& context, Eigen::MatrixXd& matrix, double& logdet);

SymmetricEigenResult symmetric_eigen(const ExecutionContext& context, const Eigen::MatrixXd& matrix);

void require_backend(const ExecutionContext& context);

std::string device_name(const ExecutionContext& context);

void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip);

} // namespace cuda

namespace metal {

template <typename Scalar>
std::unique_ptr<const SymmetricOperator<Scalar>> make_symmetric(
    const ExecutionContext& context,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& packed_triangles,
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>&& cross_block,
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1>&& diagonal);

template <typename Scalar>
void gemm(const ExecutionContext& context, ConstMatrixView<Scalar> lhs, ConstMatrixView<Scalar> rhs,
          MatrixView<Scalar> output, Transpose transpose_lhs, Transpose transpose_rhs, Scalar alpha, Scalar beta);

template <typename Scalar>
void syrk_lower(const ExecutionContext& context, ConstMatrixView<Scalar> input, MatrixView<Scalar> output,
                Scalar alpha, Scalar beta);

std::unique_ptr<PartitionedGrmAccumulator> make_partitioned_grm_accumulator(const ExecutionContext& context,
                                                                            Eigen::Index part_first,
                                                                            Eigen::Index part_rows,
                                                                            MatrixView<double> host_grm,
                                                                            bool use_fp64);

bool cholesky_inverse(const ExecutionContext& context, Eigen::MatrixXd& matrix, double& logdet);

SymmetricEigenResult symmetric_eigen(const ExecutionContext& context, const Eigen::MatrixXd& matrix);

void require_backend(const ExecutionContext& context);

std::string device_name(const ExecutionContext& context);

void compute_ld_window(const ExecutionContext& context, ConstMatrixView<double> current, ConstMatrixView<double> next,
                       double alpha, const std::vector<uint32_t>& band_sizes, const LdStripConsumer& on_strip);

} // namespace metal

} // namespace gcta_linalg
