// Check ScopedSingleThreadBlas of the Eigen fallback directly: inside an
// OpenMP team with more than one thread available to Eigen, the guard must
// pin the calling task's OpenMP thread limit to one and restore its previous
// OpenMP limit on exit, both with OpenMP-only pinning and with an explicit
// caller Eigen::setNbThreads(4) override active (where the guard must not write
// or clobber Eigen's process-wide thread static). Built by
// tests/linalg_package_consumer against the Eigen package and run by
// tests/linalg_package_smoke.cmake, so root coverage of an unselected math
// backend does not absorb this header's unused wrappers.
#include "infra/numeric_backend.h"

#include <Eigen/Dense>
#include <omp.h>

#include <atomic>
#include <cstdlib>
#include <iostream>

namespace {

int fail(const char* message) {
    std::cerr << message << std::endl;
    return 1;
}

bool check_gemm(const Eigen::MatrixXd& lhs, const Eigen::MatrixXd& rhs, const Eigen::MatrixXd& reference) {
    const Eigen::MatrixXd product = lhs * rhs;
    return (product - reference).cwiseAbs().maxCoeff() < 1e-10;
}

} // namespace

int main() {
    // Establish max threads > 1 through OpenMP itself so neither the ambient
    // OMP_NUM_THREADS nor a size-1 outer team hides the nesting condition.
    omp_set_dynamic(0);
    omp_set_num_threads(4);
    if (omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) {
        return fail("failed to establish four OpenMP threads before the guard");
    }

    const Eigen::MatrixXd lhs = Eigen::MatrixXd::Random(384, 384);
    const Eigen::MatrixXd rhs = Eigen::MatrixXd::Random(384, 384);
    omp_set_num_threads(1);
    const Eigen::MatrixXd reference = lhs * rhs;
    omp_set_num_threads(4);

    // Reproduce the folded panel loop's outer size-1 team: Eigen's parallelizer
    // sees omp_get_num_threads()==1 and only stays serial if nbThreads()==1.
    std::atomic<bool> serial_team_ok(true);
    #pragma omp parallel num_threads(1)
    {
        if (omp_get_num_threads() != 1 || omp_get_max_threads() != 4) {
            serial_team_ok.store(false);
        }
        {
            const numeric_backend::ScopedSingleThreadBlas guard;
            if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 1 ||
                !check_gemm(lhs, rhs, reference)) {
                serial_team_ok.store(false);
            }
            {
                const numeric_backend::ScopedSingleThreadBlas nested_guard;
                if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 1) {
                    serial_team_ok.store(false);
                }
            }
            if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 1) {
                serial_team_ok.store(false);
            }
        }
        if (omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) {
            serial_team_ok.store(false);
        }
    }
    if (!serial_team_ok.load()) return fail("ScopedSingleThreadBlas failed inside a size-1 parallel team");
    if (omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) {
        return fail("ScopedSingleThreadBlas leaked OpenMP thread state outside the parallel region");
    }

    // Each concurrent worker must pin and restore only its own task ICV.
    std::atomic<bool> workers_ok(true);
    #pragma omp parallel num_threads(4)
    {
        const int worker_threads = omp_get_thread_num() + 2;
        omp_set_num_threads(worker_threads);
        {
            const numeric_backend::ScopedSingleThreadBlas worker_guard;
            if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 1) {
                workers_ok.store(false);
            }
        }
        if (omp_get_max_threads() != worker_threads || Eigen::nbThreads() != worker_threads) {
            workers_ok.store(false);
        }
    }
    if (!workers_ok.load()) return fail("per-worker ScopedSingleThreadBlas state was not isolated");
    if (omp_get_max_threads() != 4) {
        return fail("parallel worker changed the main thread's OpenMP thread limit");
    }

    // Explicit Eigen::setNbThreads(4) override scenario. Eigen stores this in a
    // process-wide non-atomic static in Parallelizer.h that overrides the task
    // ICV read by nbThreads(). The guard must still pin and restore the calling
    // task's OpenMP limit per worker without writing or clobbering that global
    // static: on both the old and fixed guard Eigen::nbThreads() inside a bare
    // guard remains 4 (> 1) even inside a size-1 team, which is precisely why
    // HostFoldedEigen's seriality cannot rely on ScopedSingleThreadBlas alone
    // (covered end-to-end by linalg_folded_threads_test).
    Eigen::setNbThreads(4);
    if (Eigen::nbThreads() != 4 || omp_get_max_threads() != 4) {
        return fail("failed to establish Eigen::setNbThreads(4)");
    }

    int override_nbthreads_in_guard = 0;
    std::atomic<bool> override_team_ok(true);
    #pragma omp parallel num_threads(1)
    {
        if (omp_get_num_threads() != 1 || omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) {
            override_team_ok.store(false);
        }
        {
            const numeric_backend::ScopedSingleThreadBlas guard;
            override_nbthreads_in_guard = Eigen::nbThreads();
            if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 4) {
                override_team_ok.store(false);
            }
            {
                const numeric_backend::ScopedSingleThreadBlas nested_guard;
                if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 4) {
                    override_team_ok.store(false);
                }
            }
            if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 4) {
                override_team_ok.store(false);
            }
        }
        if (omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) {
            override_team_ok.store(false);
        }
    }
    if (!override_team_ok.load()) return fail("ScopedSingleThreadBlas OpenMP ICV handling failed under setNbThreads(4)");
    std::cout << "numeric_backend_eigen_test under setNbThreads(4): Eigen::nbThreads() inside size-1 guard = "
              << override_nbthreads_in_guard << " (process-wide override untouched)\n";

    std::atomic<bool> override_workers_ok(true);
    #pragma omp parallel num_threads(4)
    {
        const int worker_threads = omp_get_thread_num() + 2;
        omp_set_num_threads(worker_threads);
        {
            const numeric_backend::ScopedSingleThreadBlas worker_guard;
            if (omp_get_max_threads() != 1 || Eigen::nbThreads() != 4) {
                override_workers_ok.store(false);
            }
        }
        if (omp_get_max_threads() != worker_threads || Eigen::nbThreads() != 4) {
            override_workers_ok.store(false);
        }
    }
    if (!override_workers_ok.load()) return fail("per-worker guard isolation failed under setNbThreads(4)");
    if (omp_get_max_threads() != 4 || Eigen::nbThreads() != 4) {
        return fail("setNbThreads(4) leaked OpenMP or Eigen thread state outside guard scopes");
    }

    Eigen::setNbThreads(0);
    std::cout << "numeric_backend_eigen_test: all checks passed\n";
    return EXIT_SUCCESS;
}
