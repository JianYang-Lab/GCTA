// Check runtime backend dispatch in gcta::linalg: unknown backends and negative
// thread counts fail loudly, and the CPU backend serves every operator. The
// contract of a device backend that is not built lives in that backend's stub
// test under tests/backend/<backend>/.
#include "linalg/Buffer.hpp"
#include "linalg/DenseSolvers.h"
#include "linalg/ExecutionContext.hpp"
#include "linalg/Gemm.h"
#include "linalg/LdWindow.h"
#include "linalg/MakeSymmetric.h"
#include "linalg/PartitionedGrmAccumulator.h"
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

// Valid shapes, mismatched shapes and LP64-overflowing strides must all yield
// std::invalid_argument when the context itself is invalid: context validation
// runs before shape checks, stride narrowing and any backend entry point.
template <typename Scalar>
bool product_context_checked_before_shapes(const gcta_linalg::ExecutionContext& context) {
    gcta_linalg::Buffer<Scalar> lhs(2, 3);
    gcta_linalg::Buffer<Scalar> rhs(3, 4);
    gcta_linalg::Buffer<Scalar> mismatched_rhs(4, 4);
    gcta_linalg::Buffer<Scalar> output(2, 4);
    gcta_linalg::Buffer<Scalar> square_output(2, 2);
    lhs.view().map().setZero();
    rhs.view().map().setZero();
    mismatched_rhs.view().map().setZero();
    output.view().map().setZero();
    square_output.view().map().setZero();

    alignas(Scalar) Scalar fake_storage[4] = {};
    const Eigen::Index huge_stride = static_cast<Eigen::Index>(1) << 31;
    const gcta_linalg::ConstMatrixView<Scalar> wide_input(fake_storage, 2, 3, huge_stride);
    const gcta_linalg::MatrixView<Scalar> wide_gemm_output(fake_storage, 2, 4, huge_stride);
    const gcta_linalg::MatrixView<Scalar> wide_square_output(fake_storage, 2, 2, huge_stride);

    return throws<std::invalid_argument>([&] {
               gcta_linalg::gemm(context, lhs.const_view(), rhs.const_view(), output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::syrk_lower(context, lhs.const_view(), square_output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::gemm(context, lhs.const_view(), mismatched_rhs.const_view(), output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::syrk_lower(context, lhs.const_view(), output.view());
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::gemm(context, wide_input, rhs.const_view(), wide_gemm_output);
           }) &&
           throws<std::invalid_argument>([&] {
               gcta_linalg::syrk_lower(context, wide_input, wide_square_output);
           });
}

bool product_context_checked_for_both_precisions(const gcta_linalg::ExecutionContext& context) {
    return product_context_checked_before_shapes<float>(context) &&
           product_context_checked_before_shapes<double>(context);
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

    // require_backend is what a command calls before creating its output: the
    // CPU backend always passes and an unknown backend fails loudly. CPU has
    // no operator-layer device name, and device_name rejects unknown backends.
    {
        gcta_linalg::require_backend(gcta_linalg::ExecutionContext{});
        gcta_linalg::ExecutionContext invalid_backend;
        invalid_backend.backend = static_cast<gcta_linalg::BackendKind>(99);
        if (!throws<std::invalid_argument>([&] { gcta_linalg::require_backend(invalid_backend); }) ||
            !gcta_linalg::device_name(gcta_linalg::ExecutionContext{}).empty() ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::device_name(invalid_backend); })) {
            std::cerr << "require_backend or device_name rejected/accepted an unexpected context\n";
            return 13;
        }
    }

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

    // gemm and syrk_lower reject negative num_threads before any backend runs
    // (including stubs and Metal FP64), on every backend and unknown backends.
    {
        for (const auto backend : {gcta_linalg::BackendKind::Cpu, gcta_linalg::BackendKind::Cuda,
                                   gcta_linalg::BackendKind::Metal, static_cast<gcta_linalg::BackendKind>(99)}) {
            gcta_linalg::ExecutionContext context;
            context.backend = backend;
            context.num_threads = -1;
            if (!product_context_checked_for_both_precisions(context)) {
                std::cerr << "gemm/syrk_lower did not prioritize negative num_threads on backend "
                          << static_cast<int>(backend) << '\n';
                return 16;
            }
        }
    }

    // A negative device_id is rejected with std::invalid_argument on GPU
    // backends (real or stub, FP32 or FP64) before device queries, shape or
    // stride errors; CPU ignores device_id and keeps computing.
    {
        for (const auto backend : {gcta_linalg::BackendKind::Cuda, gcta_linalg::BackendKind::Metal}) {
            gcta_linalg::ExecutionContext neg_device;
            neg_device.backend = backend;
            neg_device.device_id = -1;
            if (!product_context_checked_for_both_precisions(neg_device)) {
                std::cerr << "gemm/syrk_lower did not reject negative GPU device_id on backend "
                          << static_cast<int>(backend) << '\n';
                return 17;
            }
            neg_device.num_threads = -1;
            if (!product_context_checked_for_both_precisions(neg_device)) {
                std::cerr << "gemm/syrk_lower mishandled combined negative num_threads and device_id on backend "
                          << static_cast<int>(backend) << '\n';
                return 18;
            }
        }

        gcta_linalg::ExecutionContext cpu_default;
        cpu_default.num_threads = 1;
        gcta_linalg::ExecutionContext cpu_neg_device = cpu_default;
        cpu_neg_device.device_id = -1;
        gcta_linalg::Buffer<float> lhs_f_small(2, 3);
        gcta_linalg::Buffer<float> rhs_f_small(3, 2);
        gcta_linalg::Buffer<float> gemm_f_expected(2, 2);
        gcta_linalg::Buffer<float> gemm_f_actual(2, 2);
        gcta_linalg::Buffer<float> syrk_f_expected(2, 2);
        gcta_linalg::Buffer<float> syrk_f_actual(2, 2);
        gcta_linalg::Buffer<double> lhs_d_small(2, 3);
        gcta_linalg::Buffer<double> rhs_d_small(3, 2);
        gcta_linalg::Buffer<double> gemm_d_expected(2, 2);
        gcta_linalg::Buffer<double> gemm_d_actual(2, 2);
        gcta_linalg::Buffer<double> syrk_d_expected(2, 2);
        gcta_linalg::Buffer<double> syrk_d_actual(2, 2);
        for (Eigen::Index col = 0; col < 3; ++col) {
            for (Eigen::Index row = 0; row < 2; ++row) {
                lhs_f_small.view()(row, col) = static_cast<float>(row + 2 * col + 1);
                lhs_d_small.view()(row, col) = static_cast<double>(row + 2 * col + 1);
            }
        }
        for (Eigen::Index col = 0; col < 2; ++col) {
            for (Eigen::Index row = 0; row < 3; ++row) {
                rhs_f_small.view()(row, col) = static_cast<float>(row - col + 2);
                rhs_d_small.view()(row, col) = static_cast<double>(row - col + 2);
            }
        }
        gcta_linalg::gemm(cpu_default, lhs_f_small.const_view(), rhs_f_small.const_view(), gemm_f_expected.view());
        gcta_linalg::gemm(cpu_neg_device, lhs_f_small.const_view(), rhs_f_small.const_view(), gemm_f_actual.view());
        gcta_linalg::syrk_lower(cpu_default, lhs_f_small.const_view(), syrk_f_expected.view());
        gcta_linalg::syrk_lower(cpu_neg_device, lhs_f_small.const_view(), syrk_f_actual.view());
        gcta_linalg::gemm(cpu_default, lhs_d_small.const_view(), rhs_d_small.const_view(), gemm_d_expected.view());
        gcta_linalg::gemm(cpu_neg_device, lhs_d_small.const_view(), rhs_d_small.const_view(), gemm_d_actual.view());
        gcta_linalg::syrk_lower(cpu_default, lhs_d_small.const_view(), syrk_d_expected.view());
        gcta_linalg::syrk_lower(cpu_neg_device, lhs_d_small.const_view(), syrk_d_actual.view());

        bool cpu_results_match = true;
        for (Eigen::Index col = 0; col < 2; ++col) {
            for (Eigen::Index row = 0; row < 2; ++row) {
                cpu_results_match = cpu_results_match &&
                                    gemm_f_expected.view()(row, col) == gemm_f_actual.view()(row, col) &&
                                    gemm_d_expected.view()(row, col) == gemm_d_actual.view()(row, col);
            }
        }
        // SYRK updates only the lower triangle; compare that triangle.
        for (Eigen::Index col = 0; col < 2; ++col) {
            for (Eigen::Index row = col; row < 2; ++row) {
                cpu_results_match = cpu_results_match &&
                                    syrk_f_expected.view()(row, col) == syrk_f_actual.view()(row, col) &&
                                    syrk_d_expected.view()(row, col) == syrk_d_actual.view()(row, col);
            }
        }
        if (!cpu_results_match) {
            std::cerr << "CPU gemm/syrk_lower did not preserve results with negative device_id\n";
            return 19;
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
            }) ||
            !throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(invalid_backend, 0, 2, out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd spd = Eigen::MatrixXd::Identity(2, 2);
                double logdet = 0.0;
                (void)gcta_linalg::cholesky_inverse(invalid_backend, spd, logdet);
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd sym = Eigen::MatrixXd::Identity(2, 2);
                (void)gcta_linalg::symmetric_eigen(invalid_backend, sym);
            }) ||
            !throws<std::invalid_argument>([&] {
                Eigen::MatrixXd win = Eigen::MatrixXd::Identity(2, 2);
                std::vector<uint32_t> bands = {2, 1};
                gcta_linalg::compute_ld_window(
                    invalid_backend, gcta_linalg::ConstMatrixView<double>(win),
                    gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, bands,
                    [](int, int, int, int, const float*, const float*) {});
            })) {
            std::cerr << "unknown BackendKind was not rejected\n";
            return 2;
        }
    }

    // compute_ld_window argument validation and CPU execution.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        Eigen::MatrixXd win = Eigen::MatrixXd::Identity(3, 2);
        Eigen::MatrixXd bad_next = Eigen::MatrixXd::Identity(2, 2);
        std::vector<uint32_t> bands = {2, 1};
        std::vector<uint32_t> bad_bands = {2};
        auto noop = [](int, int, int, int, const float*, const float*) {};
        if (!throws<std::invalid_argument>([&] {
                gcta_linalg::compute_ld_window(bad_threads, gcta_linalg::ConstMatrixView<double>(win),
                                               gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, bands,
                                               noop);
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::compute_ld_window(gcta_linalg::ExecutionContext{},
                                               gcta_linalg::ConstMatrixView<double>(win),
                                               gcta_linalg::ConstMatrixView<double>(bad_next), 1.0, bands, noop);
            }) ||
            !throws<std::invalid_argument>([&] {
                gcta_linalg::compute_ld_window(gcta_linalg::ExecutionContext{},
                                               gcta_linalg::ConstMatrixView<double>(win),
                                               gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, bad_bands,
                                               noop);
            })) {
            std::cerr << "compute_ld_window did not validate arguments\n";
            return 14;
        }
        int strip_calls = 0;
        gcta_linalg::compute_ld_window(gcta_linalg::ExecutionContext{},
                                       gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0),
                                       gcta_linalg::ConstMatrixView<double>(nullptr, 0, 0, 0), 1.0, {},
                                       [&](int, int, int, int, const float*, const float*) { ++strip_calls; });
        if (strip_calls != 0) {
            std::cerr << "compute_ld_window invoked callback on empty window\n";
            return 15;
        }
    }

    // Dense solvers validate thread count, square shape, and run on CPU.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        Eigen::MatrixXd rect(2, 3);
        rect.setZero();
        Eigen::MatrixXd spd = Eigen::MatrixXd::Identity(3, 3) * 2.0;
        double logdet = 0.0;
        if (!throws<std::invalid_argument>([&] { (void)gcta_linalg::cholesky_inverse(bad_threads, spd, logdet); }) ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::cholesky_inverse(gcta_linalg::ExecutionContext{}, rect, logdet); }) ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::symmetric_eigen(bad_threads, spd); }) ||
            !throws<std::invalid_argument>([&] { (void)gcta_linalg::symmetric_eigen(gcta_linalg::ExecutionContext{}, rect); })) {
            std::cerr << "dense solvers did not validate arguments\n";
            return 8;
        }
        Eigen::MatrixXd empty(0, 0);
        if (!gcta_linalg::cholesky_inverse(gcta_linalg::ExecutionContext{}, empty, logdet) || logdet != 0.0) {
            std::cerr << "CPU cholesky_inverse failed on empty matrix\n";
            return 9;
        }
        if (!gcta_linalg::cholesky_inverse(gcta_linalg::ExecutionContext{}, spd, logdet) ||
            std::abs(spd(0, 0) - 0.5) > 1e-12 || std::abs(logdet - 3.0 * std::log(2.0)) > 1e-12) {
            std::cerr << "CPU cholesky_inverse mismatch on 2*I\n";
            return 10;
        }
        const auto empty_eig = gcta_linalg::symmetric_eigen(gcta_linalg::ExecutionContext{}, empty);
        if (empty_eig.eigenvalues_.size() != 0 || empty_eig.eigenvectors_.size() != 0) {
            std::cerr << "CPU symmetric_eigen failed on empty matrix\n";
            return 11;
        }
        Eigen::MatrixXd diag = Eigen::Vector3d(1.0, 3.0, 2.0).asDiagonal();
        const auto eig = gcta_linalg::symmetric_eigen(gcta_linalg::ExecutionContext{}, diag);
        if (eig.eigenvalues_.size() != 3 || std::abs(eig.eigenvalues_(0) - 1.0) > 1e-12 ||
            std::abs(eig.eigenvalues_(1) - 2.0) > 1e-12 || std::abs(eig.eigenvalues_(2) - 3.0) > 1e-12) {
            std::cerr << "CPU symmetric_eigen mismatch on diagonal matrix\n";
            return 12;
        }
    }

    // PartitionedGrmAccumulator rejects negative bounds and mismatched host shapes.
    {
        gcta_linalg::ExecutionContext bad_threads;
        bad_threads.num_threads = -1;
        if (!throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(bad_threads, 0, 2, out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, -1, 2,
                                                                    out_d.view());
            }) ||
            !throws<std::invalid_argument>([&] {
                (void)gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, 1, 2,
                                                                    out_d.view());
            })) {
            std::cerr << "make_partitioned_grm_accumulator did not validate arguments\n";
            return 4;
        }
    }

    // CPU PartitionedGrmAccumulator matches dense XX^T across multiple marker blocks
    // for both first partition (part_first == 0) and trailing partition (part_first > 0).
    {
        const Eigen::Index total = 9;
        const Eigen::MatrixXd markers = Eigen::MatrixXd::Random(total, 15);
        const Eigen::MatrixXd expected = markers * markers.transpose();

        // First partition: rows [0, 5)
        {
            gcta_linalg::Buffer<double> grm(5, 5);
            grm.view().map().setZero();
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, 0, 5, grm.view());
            const Eigen::MatrixXd block1 = markers.topLeftCorner(5, 7);
            const Eigen::MatrixXd block2 = markers.topRightCorner(5, 8);
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block1));
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block2));
            acc->finish(grm.view());
            // Mismatched marker row count fails loudly; empty marker block is a no-op.
            const Eigen::MatrixXd wrong_rows = Eigen::MatrixXd::Zero(3, 2);
            const Eigen::MatrixXd empty_cols(5, 0);
            if (!throws<std::invalid_argument>([&] {
                    acc->accumulate(gcta_linalg::ConstMatrixView<double>(wrong_rows));
                })) {
                std::cerr << "CPU PartitionedGrmAccumulator accepted wrong marker row count\n";
                return 7;
            }
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(empty_cols));
            for (Eigen::Index col = 0; col < 5; ++col) {
                for (Eigen::Index row = col; row < 5; ++row) {
                    if (std::abs(grm.view()(row, col) - expected(row, col)) > 1e-11) {
                        std::cerr << "CPU PartitionedGrmAccumulator first partition mismatch\n";
                        return 5;
                    }
                }
            }
        }
        // Second partition: rows [5, 9), part_first = 5, part_rows = 4
        {
            gcta_linalg::Buffer<double> grm(4, total);
            grm.view().map().setZero();
            auto acc = gcta_linalg::make_partitioned_grm_accumulator(gcta_linalg::ExecutionContext{}, 5, 4, grm.view());
            const Eigen::MatrixXd block1 = markers.leftCols(6);
            const Eigen::MatrixXd block2 = markers.rightCols(9);
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block1));
            acc->accumulate(gcta_linalg::ConstMatrixView<double>(block2));
            acc->finish(grm.view());
            for (Eigen::Index row = 0; row < 4; ++row) {
                for (Eigen::Index col = 0; col <= 5 + row; ++col) {
                    if (std::abs(grm.view()(row, col) - expected(5 + row, col)) > 1e-11) {
                        std::cerr << "CPU PartitionedGrmAccumulator trailing partition mismatch\n";
                        return 6;
                    }
                }
            }
        }
    }

    std::cout << "linalg_dispatch_test: all checks passed\n";
    return 0;
}
