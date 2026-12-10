// Check runtime backend dispatch in gcta::linalg: unknown backends and negative
// thread counts fail loudly, and when GCTA_ENABLE_CUDA is OFF, requesting
// BackendKind::Cuda throws std::runtime_error instead of silently falling back
// to CPU.
#include "linalg/Buffer.hpp"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/Syrk.h"
#include <Eigen/Dense>

#include <iostream>
#include <stdexcept>
#include <utility>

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

    // Negative num_threads is rejected by make_symmetric before dispatching (both precisions).
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        if (!throws<std::invalid_argument>([&] {
                Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(1, 1);
                Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(1, 1);
                Eigen::VectorXf diag = Eigen::VectorXf::Ones(1);
                (void)gcta_linalg::make_symmetric(bad_threads, std::move(packed), std::move(cross), std::move(diag));
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(1, 1);
                Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(1, 1);
                Eigen::VectorXd diag = Eigen::VectorXd::Ones(1);
                (void)gcta_linalg::make_symmetric(bad_threads, std::move(packed), std::move(cross), std::move(diag));
            })) {
            std::cerr << "make_symmetric accepted negative num_threads\n";
            return 1;
        }
    }

    // Invalid BackendKind values fail loudly for all three operators in both precisions.
    {
        gcta_linalg::ExecutionContext invalid_backend;
        invalid_backend.backend = static_cast<gcta_linalg::BackendKind>(99);
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::gemm(invalid_backend, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                  gcta_linalg::ConstMatrixView<float>(rhs_f.view()), out_f.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::gemm(invalid_backend, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                  gcta_linalg::ConstMatrixView<double>(rhs_d.view()), out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::syrk_lower(invalid_backend, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                        out_f.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::syrk_lower(invalid_backend, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                        out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(1, 1);
                Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(1, 1);
                Eigen::VectorXf diag = Eigen::VectorXf::Ones(1);
                (void)gcta_linalg::make_symmetric(invalid_backend, std::move(packed), std::move(cross),
                                                  std::move(diag));
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(1, 1);
                Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(1, 1);
                Eigen::VectorXd diag = Eigen::VectorXd::Ones(1);
                (void)gcta_linalg::make_symmetric(invalid_backend, std::move(packed), std::move(cross),
                                                  std::move(diag));
            })) {
            std::cerr << "unknown BackendKind was not rejected\n";
            return 2;
        }
    }

#if !defined(GCTA_CUDA_ENABLED)
    // In a CPU-only build, every CUDA dispatch entry point must fail loudly
    // with std::runtime_error instead of falling back to CPU.
    {
        gcta_linalg::ExecutionContext cuda_ctx;
        cuda_ctx.backend = gcta_linalg::BackendKind::Cuda;
        const bool ok =
            throws<std::runtime_error>([&] {
                gcta_linalg::gemm(cuda_ctx, gcta_linalg::ConstMatrixView<float>(lhs_f.view()),
                                  gcta_linalg::ConstMatrixView<float>(rhs_f.view()), out_f.view());
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::gemm(cuda_ctx, gcta_linalg::ConstMatrixView<double>(lhs_d.view()),
                                  gcta_linalg::ConstMatrixView<double>(rhs_d.view()), out_d.view());
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::syrk_lower(cuda_ctx, gcta_linalg::ConstMatrixView<float>(lhs_f.view()), out_f.view());
            }) &&
            throws<std::runtime_error>([&] {
                gcta_linalg::syrk_lower(cuda_ctx, gcta_linalg::ConstMatrixView<double>(lhs_d.view()), out_d.view());
            }) &&
            throws<std::runtime_error>([&] {
                Eigen::MatrixXf packed = Eigen::MatrixXf::Zero(1, 1);
                Eigen::MatrixXf cross = Eigen::MatrixXf::Zero(1, 1);
                Eigen::VectorXf diag = Eigen::VectorXf::Ones(1);
                (void)gcta_linalg::make_symmetric(cuda_ctx, std::move(packed), std::move(cross), std::move(diag));
            }) &&
            throws<std::runtime_error>([&] {
                Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(1, 1);
                Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(1, 1);
                Eigen::VectorXd diag = Eigen::VectorXd::Ones(1);
                (void)gcta_linalg::make_symmetric(cuda_ctx, std::move(packed), std::move(cross), std::move(diag));
            });
        if (!ok) {
            std::cerr << "CPU-only build did not reject CUDA backend requests loudly\n";
            return 3;
        }
    }
#endif

    std::cout << "linalg_dispatch_test: all checks passed\n";
    return 0;
}
