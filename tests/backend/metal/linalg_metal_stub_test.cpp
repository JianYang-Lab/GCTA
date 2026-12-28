// Contract of the Metal stub: a build without GCTA_ENABLE_METAL links
// src/linalg/backends/metal/MetalStub.cpp instead of the real backend, and
// CMake builds this test exactly when linalg_metal_test.cpp is not built.
#include "linalg/Buffer.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/GrmConstruction.h"
#include "linalg/LdWindow.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/PartitionedGrmAccumulator.h"
#include "linalg/Syrk.h"
#include <Eigen/Dense>

#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

template <typename Exception, typename Callable>
bool throws(const Callable& callable) {
    try {
        callable();
    } catch (const Exception&) {
        return true;
    } catch (...) {
        return false;
    }
    return false;
}

} // namespace

int main() {
    gcta_linalg::Buffer<float> lhs_f(2, 2);
    gcta_linalg::Buffer<float> rhs_f(2, 2);
    gcta_linalg::Buffer<float> out_f(2, 2);
    gcta_linalg::Buffer<double> lhs_d(2, 2);
    gcta_linalg::Buffer<double> rhs_d(2, 2);
    gcta_linalg::Buffer<double> out_d(2, 2);
    lhs_f.view().map().setIdentity();
    rhs_f.view().map().setIdentity();
    out_f.view().map().setZero();
    lhs_d.view().map().setIdentity();
    rhs_d.view().map().setIdentity();
    out_d.view().map().setZero();

    // When built without GCTA_ENABLE_METAL, every Metal dispatch entry point
    // must fail loudly with std::runtime_error instead of falling back to CPU.
    {
        gcta_linalg::ExecutionContext metal_ctx;
        metal_ctx.backend = gcta_linalg::BackendKind::Metal;
        const bool ok =
            throws<std::runtime_error>([&] {
                gcta_linalg::gemm(metal_ctx, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                  gcta_linalg::ConstMatrixView<float>(rhs_f.view()), out_f.view());
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::gemm(metal_ctx, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                  gcta_linalg::ConstMatrixView<double>(rhs_d.view()), out_d.view());
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::syrk_lower(metal_ctx, gcta_linalg::ConstMatrixView<float>(lhs_f.view()), out_f.view());
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::syrk_lower(metal_ctx, gcta_linalg::ConstMatrixView<double>(lhs_d.view()), out_d.view());
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::gram_product(metal_ctx, gcta_linalg::ConstMatrixView<float>(lhs_f.view()), out_f.view(),
                                          gcta_linalg::GramOutput::LowerTriangle);
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::gram_product(metal_ctx, gcta_linalg::ConstMatrixView<float>(lhs_f.view()), out_f.view(),
                                          gcta_linalg::GramOutput::FullMatrix);
            }) &&
            throws<std::runtime_error>([&] {
                Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(1, 1);
                Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(1, 1);
                Eigen::VectorXf diag = Eigen::VectorXf::Ones(1);
                (void)gcta_linalg::make_symmetric(metal_ctx, std::move(packed), std::move(cross), std::move(diag));
            }) &&
            throws<std::runtime_error>([&] {
                Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(1, 1);
                Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(1, 1);
                Eigen::VectorXd diag = Eigen::VectorXd::Ones(1);
                (void)gcta_linalg::make_symmetric(metal_ctx, std::move(packed), std::move(cross), std::move(diag));
            }) &&
            throws<std::runtime_error>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(metal_ctx, 0, 2, out_d.view());
            }) &&
            throws<std::runtime_error>([&] {
                Eigen::MatrixXd spd = Eigen::MatrixXd::Identity(2, 2);
                double logdet = 0.0;
                (void)gcta_linalg::cholesky_inverse(metal_ctx, spd, logdet);
            }) &&
            throws<std::runtime_error>([&] {
                Eigen::MatrixXd sym = Eigen::MatrixXd::Identity(2, 2);
                (void)gcta_linalg::symmetric_eigen(metal_ctx, sym);
            }) &&
            throws<std::runtime_error>([&] { gcta_linalg::require_backend(metal_ctx); }) &&
            throws<std::runtime_error>([&] { (void)gcta_linalg::device_name(metal_ctx); }) &&
            throws<std::runtime_error>([&] {
                Eigen::MatrixXd win = Eigen::MatrixXd::Identity(2, 2);
                std::vector<uint32_t> bands = {2, 1};
                gcta_linalg::compute_ld_window(
                    metal_ctx, gcta_linalg::ConstMatrixView<double>(win),
                    gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, bands,
                    [](int, int, int, int, const float*, const float*) {});
            });
        if (!ok) {
            std::cerr << "Non-Metal build did not reject Metal backend requests loudly\n";
            return 14;
        }
    }

    // ExecutionContext validation precedes the stub's disabled-backend error.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.backend = gcta_linalg::BackendKind::Metal;
        bad_threads.num_threads = -1;
        gcta_linalg::ExecutionContext neg_device = bad_threads;
        neg_device.num_threads = 0;
        neg_device.device_id = -1;
        const auto rejects_invalid_argument = [&](const gcta_linalg::ExecutionContext& context) {
            return throws<std::invalid_argument>([&] {
                       gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                         gcta_linalg::ConstMatrixView<float>(rhs_f.view()), out_f.view());
                   }) &&
                   throws<std::invalid_argument>([&] {
                       gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                         gcta_linalg::ConstMatrixView<double>(rhs_d.view()), out_d.view());
                   }) &&
                   throws<std::invalid_argument>([&] {
                       gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                               out_f.view());
                   }) &&
                   throws<std::invalid_argument>([&] {
                       gcta_linalg::syrk_lower(context, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                               out_d.view());
                   }) &&
                   throws<std::invalid_argument>([&] {
                       gcta_linalg::gram_product(context, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                                 out_f.view(), gcta_linalg::GramOutput::LowerTriangle);
                   }) &&
                   throws<std::invalid_argument>([&] {
                       gcta_linalg::gram_product(context, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                                 out_f.view(), gcta_linalg::GramOutput::FullMatrix);
                   });
        };
        if (!rejects_invalid_argument(bad_threads) || !rejects_invalid_argument(neg_device)) {
            std::cerr << "Metal stub did not reject negative context fields with std::invalid_argument\n";
            return 15;
        }
    }

    // Block-width policy is compile-independent and still reports 1024 on a
    // Metal stub build; device rejection belongs to accumulator creation.
    {
        gcta_linalg::ExecutionContext metal_ctx;
        metal_ctx.backend = gcta_linalg::BackendKind::Metal;
        if (gcta_linalg::partitioned_grm_marker_block_size(metal_ctx) != 1024) {
            std::cerr << "Metal stub build reported a non-GPU marker block width\n";
            return 16;
        }
    }

    std::cout << "linalg_metal_stub_test: all checks passed\n";
    return 0;
}
