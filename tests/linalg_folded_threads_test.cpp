// Regression test for folded make_symmetric apply with context.num_threads=1
// against an independent full-matrix oracle. n=1150 crosses the 512-row panel
// boundary with a small right-hand side, which makes Eigen's parallelize_gemm
// enter a nested inner team from the outer size-1 OpenMP team if Eigen is not
// pinned to one thread (observed errors above 1.0 when OMP max threads > 1).
// The runner sets OMP_NUM_THREADS=4 explicitly so the check does not depend on
// the caller's environment; the test links only gcta::linalg like an ordinary
// package consumer, without extra OpenMP compile options on this file.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MakeSymmetric.h"
#include "linalg/SymmetricOperator.hpp"
#include <Eigen/Dense>

#include <cmath>
#include <cstdlib>
#include <iostream>

namespace {

constexpr double TOLERANCE = 1e-10;
constexpr int REPETITIONS = 100;

} // namespace

int main() {
    const Eigen::Index num_samples = 1150;
    const Eigen::Index half = (num_samples + 1) / 2;
    Eigen::MatrixXd packed = Eigen::MatrixXd::Zero(half, half);
    Eigen::MatrixXd cross = Eigen::MatrixXd::Zero(half, half);
    Eigen::VectorXd diagonal(num_samples);
    Eigen::MatrixXd full = Eigen::MatrixXd::Zero(num_samples, num_samples);
    for (Eigen::Index row = 0; row < num_samples; ++row) {
        diagonal(row) = 2.0 + 0.001 * row;
        full(row, row) = diagonal(row);
        for (Eigen::Index col = row + 1; col < num_samples; ++col) {
            const double value = 1.0 / (1.0 + std::abs(static_cast<double>(col) - static_cast<double>(row)));
            full(col, row) = value;
            full(row, col) = value;
            if (col < half) packed(col, row) = value;
            else if (row < half) cross(col - half, row) = value;
            else packed(row - half, col - half) = value;
        }
    }
    Eigen::MatrixXd rhs(num_samples, 8);
    for (Eigen::Index col = 0; col < rhs.cols(); ++col) {
        for (Eigen::Index row = 0; row < rhs.rows(); ++row) {
            rhs(row, col) = std::sin(0.01 * (row + 1) * (col + 1));
        }
    }
    const Eigen::MatrixXd reference = full * rhs;

    gcta_linalg::ExecutionContext make_context;
    const auto folded = gcta_linalg::make_symmetric<double>(make_context, std::move(packed), std::move(cross),
                                                            std::move(diagonal));

    int total_failures = 0;
    for (const int num_threads : {1, 2, 4, 0}) {
        int failed_runs = 0;
        double max_error = 0.0;
        for (int iteration = 0; iteration < REPETITIONS; ++iteration) {
            gcta_linalg::ExecutionContext context;
            context.num_threads = num_threads;
            const double error = (folded->apply(context, rhs) - reference).cwiseAbs().maxCoeff();
            if (!(error < TOLERANCE)) ++failed_runs;
            if (error > max_error) max_error = error;
        }
        std::cout << "linalg_folded_threads_test num_threads=" << num_threads << " fails=" << failed_runs << '/'
                  << REPETITIONS << " max_abs_err=" << max_error << std::endl;
        total_failures += failed_runs;
    }
    return total_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
