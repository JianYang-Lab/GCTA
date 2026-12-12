// One-operation micro-benchmark executable for the linalg CPU kernels.
// tests/benchmark/linalg_micro.py spawns it once per measured run through the
// shared measure() helper, so warmup and repeats stay external to this
// process. Not registered with CTest: timing must never gate commits. The
// printed checksum pins the output so the measured work cannot be optimized
// away and must stay identical across repeated runs.
#include "linalg/Buffer.hpp"
#include "linalg/Gemm.h"
#include "linalg/MakeSymmetric.h"
#include <Eigen/Dense>

#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

/// Deterministic element pattern; identical in both precisions at double rank.
template <typename Scalar>
Scalar pattern_value(Eigen::Index row, Eigen::Index col) {
    return static_cast<Scalar>(static_cast<double>((row * 31 + col * 17) % 101) / 101.0 - 0.5);
}

template <typename Scalar>
double checksum_of(const gcta_linalg::MatrixView<const Scalar>& view) {
    double total = 0.0;
    for (Eigen::Index col = 0; col < view.cols(); ++col) {
        for (Eigen::Index row = 0; row < view.rows(); ++row) {
            total += static_cast<double>(view(row, col));
        }
    }
    return total;
}

/// Benchmark output = lhs * rhs through the selected GEMM backend on Buffer/View
/// storage. The context pins the backend, device and Operator-owned thread count;
/// vendor BLAS threading follows the process environment set by the driver.
template <typename Scalar>
double run_gemm(Eigen::Index rows, Eigen::Index inner, Eigen::Index cols, const gcta_linalg::ExecutionContext& context) {
    gcta_linalg::Buffer<Scalar> lhs(rows, inner);
    gcta_linalg::Buffer<Scalar> rhs(inner, cols);
    gcta_linalg::Buffer<Scalar> output(rows, cols);
    for (Eigen::Index col = 0; col < inner; ++col) {
        for (Eigen::Index row = 0; row < rows; ++row) {
            lhs.view()(row, col) = pattern_value<Scalar>(row, col);
        }
    }
    for (Eigen::Index col = 0; col < cols; ++col) {
        for (Eigen::Index row = 0; row < inner; ++row) {
            rhs.view()(row, col) = pattern_value<Scalar>(row, col + rows);
        }
    }
    gcta_linalg::gemm(context, gcta_linalg::ConstMatrixView<Scalar>(lhs.view()),
                      gcta_linalg::ConstMatrixView<Scalar>(rhs.view()), output.view());
    return checksum_of(gcta_linalg::ConstMatrixView<Scalar>(output.view()));
}

/// Benchmark the folded symmetric operator apply on an implicitly built
/// symmetric matrix of the shared pattern in the folded storage layout.
/// repeats > 1 amortizes one-time operator construction (device upload on CUDA)
/// across multiple apply calls, matching iterative solves such as BatchCG.
template <typename Scalar>
double run_folded_apply(Eigen::Index num_samples, Eigen::Index rhs_cols, const gcta_linalg::ExecutionContext& context,
                        int repeats) {
    const Eigen::Index half = (num_samples + 1) / 2;
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> packed = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(half, half);
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> cross = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>::Zero(half, half);
    Eigen::Matrix<Scalar, Eigen::Dynamic, 1> diagonal(num_samples);
    // Symmetric pattern A(i,j) = pattern(i,j) + pattern(j,i), packed into the
    // folded split without materializing A.
    for (Eigen::Index col = 0; col < num_samples; ++col) {
        diagonal(col) = pattern_value<Scalar>(col, col) * Scalar(2);
        for (Eigen::Index row = col + 1; row < num_samples; ++row) {
            const Scalar value = pattern_value<Scalar>(row, col) + pattern_value<Scalar>(col, row);
            if (row < half) {
                packed(row, col) = value;
            } else if (col < half) {
                cross(row - half, col) = value;
            } else {
                packed(col - half, row - half) = value;
            }
        }
    }
    Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic> rhs(num_samples, rhs_cols);
    for (Eigen::Index col = 0; col < rhs_cols; ++col) {
        for (Eigen::Index row = 0; row < num_samples; ++row) {
            rhs(row, col) = pattern_value<Scalar>(row, col + num_samples);
        }
    }
    const auto folded_operator =
        gcta_linalg::make_symmetric(context, std::move(packed), std::move(cross), std::move(diagonal));
    double total = 0.0;
    for (int iter = 0; iter < repeats; ++iter) {
        const auto product = folded_operator->apply(context, rhs);
        if (iter == repeats - 1) {
            for (Eigen::Index col = 0; col < product.cols(); ++col) {
                for (Eigen::Index row = 0; row < product.rows(); ++row) {
                    total += static_cast<double>(product(row, col));
                }
            }
        }
    }
    return total;
}

/// Parse the fixed keyword/value command line of a one-operation run.
bool parse_options(int argc, char** argv, std::string* operator_name, std::string* precision, std::string* backend,
                   int* device_id, Eigen::Index* rows, Eigen::Index* inner, Eigen::Index* cols, int* context_threads,
                   int* repeats) {
    for (int arg = 1; arg < argc; arg += 2) {
        if (arg + 1 >= argc) {
            std::cerr << "missing value for " << argv[arg] << '\n';
            return false;
        }
        const std::string key = argv[arg];
        const std::string value = argv[arg + 1];
        try {
            if (key == "--operator") {
                *operator_name = value;
            } else if (key == "--precision") {
                *precision = value;
            } else if (key == "--backend") {
                *backend = value;
            } else if (key == "--device-id") {
                *device_id = std::stoi(value);
            } else if (key == "--rows") {
                *rows = std::stoll(value);
            } else if (key == "--inner") {
                *inner = std::stoll(value);
            } else if (key == "--cols") {
                *cols = std::stoll(value);
            } else if (key == "--context-threads") {
                *context_threads = std::stoi(value);
            } else if (key == "--repeats") {
                *repeats = std::stoi(value);
            } else {
                std::cerr << "unknown option " << key << '\n';
                return false;
            }
        } catch (const std::invalid_argument&) {
            std::cerr << "unparsable value for " << key << ": " << value << '\n';
            return false;
        }
    }
    return true;
}

} // namespace

int main(int argc, char** argv) {
    std::string operator_name = "gemm";
    std::string precision = "float";
    std::string backend = "cpu";
    int device_id = 0;
    Eigen::Index rows = 1024;
    Eigen::Index inner = 1024;
    Eigen::Index cols = 256;
    int context_threads = 0;
    int repeats = 1;
    if (!parse_options(argc, argv, &operator_name, &precision, &backend, &device_id, &rows, &inner, &cols,
                       &context_threads, &repeats)) {
        return 2;
    }
    if (operator_name != "gemm" && operator_name != "folded_apply") {
        std::cerr << "unknown operator: " << operator_name << '\n';
        return 2;
    }
    if (precision != "float" && precision != "double") {
        std::cerr << "unknown precision: " << precision << '\n';
        return 2;
    }
    if (backend != "cpu" && backend != "cuda" && backend != "metal") {
        std::cerr << "unknown backend: " << backend << '\n';
        return 2;
    }
    if (rows < 1 || inner < 1 || cols < 1 || repeats < 1) {
        std::cerr << "dimensions and repeats must be positive\n";
        return 2;
    }
    if (context_threads < 0 || device_id < 0) {
        std::cerr << "context threads and device_id must not be negative\n";
        return 2;
    }
    gcta_linalg::ExecutionContext context;
    context.num_threads = context_threads;
    context.backend = backend == "cuda"    ? gcta_linalg::BackendKind::Cuda
                      : backend == "metal" ? gcta_linalg::BackendKind::Metal
                                           : gcta_linalg::BackendKind::Cpu;
    context.device_id = device_id;

    double checksum = 0.0;
    if (precision == "float") {
        checksum = operator_name == "gemm" ? run_gemm<float>(rows, inner, cols, context)
                                           : run_folded_apply<float>(rows, cols, context, repeats);
    } else {
        checksum = operator_name == "gemm" ? run_gemm<double>(rows, inner, cols, context)
                                           : run_folded_apply<double>(rows, cols, context, repeats);
    }
    std::cout << "linalg_benchmark operator=" << operator_name << " precision=" << precision << " backend=" << backend
              << " rows=" << rows << " inner=" << inner << " cols=" << cols << " repeats=" << repeats
              << " context_threads=" << context_threads << " checksum=" << std::setprecision(9) << checksum << '\n';
    return 0;
}
