// Regression test for folded make_symmetric apply against an independent
// full-matrix oracle, covering both explicit Eigen thread overrides and the
// original OpenMP-only thread pinning.
//
// Part 1 calls Eigen::setNbThreads(4) first so Parallelizer.h's process-wide
// m_maxThreads overrides omp_get_max_threads(). With the old ScopedSingleThreadBlas
// (omp_set_num_threads only), a size-1 panel team still saw Eigen::nbThreads() == 4,
// so Eigen's parallelize_gemm entered its multi-thread session from context.num_threads
// == 1 and recomputed blocking for four threads. Part 1 covers context.num_threads
// in {1, 2, 4, 0}, apply called from a caller-owned outer size-1 team, concurrent
// multi-worker callers, and unrelated concurrent Eigen products checking that
// nbThreads() stays 4. It checks both the 1e-10 full-matrix oracle tolerance and
// (on the EIGEN backend) bit-identity with apply computed under Eigen::setNbThreads(1)
// and context.num_threads = 1: on the old implementation the size-1 path entered
// the parallel session and differed bitwise on macOS (and historically exceeded
// 1.0 on other builds). The runner sets OMP_NUM_THREADS=4 so the checks do not
// depend on the caller's environment.
//
// Part 2 restores Eigen's default (setNbThreads(0) -> omp_get_max_threads()) and
// keeps the original context.num_threads = 1 / 2 / 4 / 0 scenario under OpenMP
// pinning. Like an OpenMP-enabled package consumer, this file links OpenMP itself.
#include "linalg/ExecutionContext.hpp"
#include "linalg/MakeSymmetric.h"
#include "linalg/SymmetricOperator.hpp"
#include <Eigen/Dense>
#include <omp.h>

#include <atomic>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

namespace numeric_backend {
// Defined by the numeric backend the package was built with.
extern std::string current_name;
} // namespace numeric_backend

namespace {

constexpr double TOLERANCE = 1e-10;
constexpr int REPETITIONS = 100;
constexpr int OVERRIDE_REPETITIONS = 20;

struct FoldedProblem {
    Eigen::MatrixXd packed;
    Eigen::MatrixXd cross;
    Eigen::VectorXd diagonal;
    Eigen::MatrixXd full;
    Eigen::MatrixXd rhs;
};

FoldedProblem make_problem() {
    const Eigen::Index num_samples = 1150;
    const Eigen::Index half = (num_samples + 1) / 2;
    FoldedProblem problem{
        Eigen::MatrixXd::Zero(half, half),
        Eigen::MatrixXd::Zero(half, half),
        Eigen::VectorXd(num_samples),
        Eigen::MatrixXd::Zero(num_samples, num_samples),
        Eigen::MatrixXd(num_samples, 8),
    };
    for (Eigen::Index row = 0; row < num_samples; ++row) {
        problem.diagonal(row) = 2.0 + 0.001 * row;
        problem.full(row, row) = problem.diagonal(row);
        for (Eigen::Index col = row + 1; col < num_samples; ++col) {
            const double value = 1.0 / (1.0 + std::abs(static_cast<double>(col) - static_cast<double>(row)));
            problem.full(col, row) = value;
            problem.full(row, col) = value;
            if (col < half) problem.packed(col, row) = value;
            else if (row < half) problem.cross(col - half, row) = value;
            else problem.packed(row - half, col - half) = value;
        }
    }
    for (Eigen::Index col = 0; col < problem.rhs.cols(); ++col) {
        for (Eigen::Index row = 0; row < problem.rhs.rows(); ++row) {
            problem.rhs(row, col) = std::sin(0.01 * (row + 1) * (col + 1));
        }
    }
    return problem;
}

} // namespace

int main() {
    omp_set_dynamic(0);
    Eigen::setNbThreads(4);
    omp_set_num_threads(4);
    if (Eigen::nbThreads() != 4 || omp_get_max_threads() != 4) {
        std::cerr << "failed to establish Eigen::setNbThreads(4) before folded checks\n";
        return EXIT_FAILURE;
    }

    FoldedProblem problem = make_problem();
    gcta_linalg::ExecutionContext make_context;
    const auto folded = gcta_linalg::make_symmetric<double>(
        make_context, std::move(problem.packed), std::move(problem.cross), std::move(problem.diagonal));

    // Independent full-matrix oracle and serial Eigen::setNbThreads(1) folded
    // baseline, both computed on one serial Eigen thread.
    Eigen::setNbThreads(1);
    omp_set_num_threads(1);
    const Eigen::MatrixXd reference = problem.full * problem.rhs;
    gcta_linalg::ExecutionContext serial_context;
    serial_context.num_threads = 1;
    const Eigen::MatrixXd serial_baseline = folded->apply(serial_context, problem.rhs);
    Eigen::setNbThreads(4);
    omp_set_num_threads(4);

    const bool is_eigen = numeric_backend::current_name == "EIGEN";
    int total_failures = 0;

    // Part 1a: context.num_threads = 1, 2, 4, 0 from the main thread under setNbThreads(4).
    for (const int num_threads : {1, 2, 4, 0}) {
        int failed_runs = 0;
        int mismatch_runs = 0;
        double max_error = 0.0;
        for (int iteration = 0; iteration < OVERRIDE_REPETITIONS; ++iteration) {
            gcta_linalg::ExecutionContext context;
            context.num_threads = num_threads;
            const Eigen::MatrixXd product = folded->apply(context, problem.rhs);
            const double error = (product - reference).cwiseAbs().maxCoeff();
            if (!(error < TOLERANCE)) ++failed_runs;
            if (error > max_error) max_error = error;
            if (is_eigen && (product.array() != serial_baseline.array()).any()) ++mismatch_runs;
        }
        std::cout << "linalg_folded_threads_test setNbThreads(4) num_threads=" << num_threads
                  << " fails=" << failed_runs << '/' << OVERRIDE_REPETITIONS << " serial_mismatch=" << mismatch_runs
                  << " max_abs_err=" << max_error << std::endl;
        total_failures += failed_runs + mismatch_runs;
    }
    if (Eigen::nbThreads() != 4 || omp_get_max_threads() != 4) {
        std::cerr << "folded apply changed the caller's Eigen/OpenMP thread settings\n";
        ++total_failures;
    }

    // Part 1b: caller itself runs inside an outer size-1 OpenMP team.
    std::atomic<int> size1_team_failures(0);
    #pragma omp parallel num_threads(1)
    {
        if (omp_get_num_threads() != 1 || omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) {
            size1_team_failures.fetch_add(1);
        }
        for (int iteration = 0; iteration < OVERRIDE_REPETITIONS; ++iteration) {
            for (const int num_threads : {1, 2}) {
                gcta_linalg::ExecutionContext context;
                context.num_threads = num_threads;
                const Eigen::MatrixXd product = folded->apply(context, problem.rhs);
                if ((product - reference).cwiseAbs().maxCoeff() >= TOLERANCE) size1_team_failures.fetch_add(1);
                if (is_eigen && (product.array() != serial_baseline.array()).any()) size1_team_failures.fetch_add(1);
            }
        }
        if (omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) size1_team_failures.fetch_add(1);
    }
    std::cout << "linalg_folded_threads_test setNbThreads(4) outer_size1_team fails=" << size1_team_failures.load()
              << std::endl;
    total_failures += size1_team_failures.load();

    // Part 1c: multiple consumer threads concurrently call folded apply, mixing
    // size-1 and multi-worker outer panel teams.
    std::atomic<int> concurrent_failures(0);
    #pragma omp parallel num_threads(4)
    {
        const int worker = omp_get_thread_num();
        for (int iteration = 0; iteration < OVERRIDE_REPETITIONS; ++iteration) {
            gcta_linalg::ExecutionContext context;
            context.num_threads = (worker % 2 == 0) ? 1 : 4;
            const Eigen::MatrixXd product = folded->apply(context, problem.rhs);
            if ((product - reference).cwiseAbs().maxCoeff() >= TOLERANCE) concurrent_failures.fetch_add(1);
            if (is_eigen && (product.array() != serial_baseline.array()).any()) concurrent_failures.fetch_add(1);
        }
        if (Eigen::nbThreads() != 4) concurrent_failures.fetch_add(1);
    }
    std::cout << "linalg_folded_threads_test setNbThreads(4) concurrent_callers fails=" << concurrent_failures.load()
              << std::endl;
    total_failures += concurrent_failures.load();

    // Part 1d: while other threads run apply, unrelated consumer threads doing
    // their own Eigen products must keep observing nbThreads() == 4 throughout.
    const Eigen::MatrixXd gemm_lhs = Eigen::MatrixXd::Random(512, 512);
    const Eigen::MatrixXd gemm_rhs = Eigen::MatrixXd::Random(512, 512);
    std::atomic<int> interference_failures(0);
    #pragma omp parallel num_threads(2)
    {
        if (omp_get_thread_num() == 0) {
            for (int iteration = 0; iteration < OVERRIDE_REPETITIONS; ++iteration) {
                gcta_linalg::ExecutionContext context;
                context.num_threads = 4;
                if (!((folded->apply(context, problem.rhs) - reference).cwiseAbs().maxCoeff() < TOLERANCE)) {
                    interference_failures.fetch_add(1);
                }
            }
        } else {
            for (int iteration = 0; iteration < OVERRIDE_REPETITIONS * 20; ++iteration) {
                if (Eigen::nbThreads() != 4) interference_failures.fetch_add(1);
                const Eigen::MatrixXd unrelated_product = gemm_lhs * gemm_rhs;
                if (unrelated_product.rows() != gemm_lhs.rows() || Eigen::nbThreads() != 4) {
                    interference_failures.fetch_add(1);
                }
            }
        }
    }
    std::cout << "linalg_folded_threads_test setNbThreads(4) global_state_isolation fails="
              << interference_failures.load() << std::endl;
    total_failures += interference_failures.load();

    // Part 2: original omp_set_num_threads scenario without an Eigen::setNbThreads
    // override (setNbThreads(0) restores Eigen's omp_get_max_threads() default).
    Eigen::setNbThreads(0);
    omp_set_num_threads(4);
    if (Eigen::nbThreads() != 4) {
        std::cerr << "Eigen::setNbThreads(0) did not restore OpenMP default thread count\n";
        ++total_failures;
    }
    for (const int num_threads : {1, 2, 4, 0}) {
        int failed_runs = 0;
        double max_error = 0.0;
        for (int iteration = 0; iteration < REPETITIONS; ++iteration) {
            gcta_linalg::ExecutionContext context;
            context.num_threads = num_threads;
            const double error = (folded->apply(context, problem.rhs) - reference).cwiseAbs().maxCoeff();
            if (!(error < TOLERANCE)) ++failed_runs;
            if (error > max_error) max_error = error;
        }
        std::cout << "linalg_folded_threads_test num_threads=" << num_threads << " fails=" << failed_runs << '/'
                  << REPETITIONS << " max_abs_err=" << max_error << std::endl;
        total_failures += failed_runs;
    }

    Eigen::setNbThreads(1);
    return total_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
