// Test-only libomp interposer for the Metal host OpenMP thread-count contract.
// Interposes libomp's 64-bit per-loop workshare initialization entry points
// (static and dynamic schedules, matching Eigen::Index loop bounds) and records
// omp_get_num_threads() inside the parallel team on threads where recording is
// enabled through metal_omp_probe_begin(). Both thread_local state and direct
// calls to the original entry points keep the interposer side-effect free on
// other threads and avoid heap allocation inside the OpenMP runtime.

#include <omp.h>

#include <cstddef>
#include <cstdint>

extern "C" void __kmpc_for_static_init_8(void* loc, int gtid, int sched, int* plastiter, std::int64_t* plower,
                                         std::int64_t* pupper, std::int64_t* pstride, std::int64_t incr,
                                         std::int64_t chunk);
extern "C" void __kmpc_dispatch_init_8(void* loc, int gtid, int sched, std::int64_t lower, std::int64_t upper,
                                       std::int64_t stride, int chunk);

namespace {

constexpr std::size_t MAX_RECORDED_LOOPS = 512;

thread_local bool recording = false;
thread_local std::size_t recorded_count = 0;
thread_local int recorded_teams[MAX_RECORDED_LOOPS];

void record_team_size() {
    if (recording && recorded_count < MAX_RECORDED_LOOPS) {
        recorded_teams[recorded_count++] = omp_get_num_threads();
    }
}

struct InterposeEntry {
    void* replacement;
    void* original;
};

} // namespace

extern "C" void metal_omp_interpose_for_static_init_8(void* loc, int gtid, int sched, int* plastiter,
                                                      std::int64_t* plower, std::int64_t* pupper, std::int64_t* pstride,
                                                      std::int64_t incr, std::int64_t chunk) {
    record_team_size();
    __kmpc_for_static_init_8(loc, gtid, sched, plastiter, plower, pupper, pstride, incr, chunk);
}

extern "C" void metal_omp_interpose_dispatch_init_8(void* loc, int gtid, int sched, std::int64_t lower,
                                                    std::int64_t upper, std::int64_t stride, int chunk) {
    record_team_size();
    __kmpc_dispatch_init_8(loc, gtid, sched, lower, upper, stride, chunk);
}

__attribute__((used)) static InterposeEntry interpose_entries[] __attribute__((section("__DATA,__interpose"))) = {
    {reinterpret_cast<void*>(&metal_omp_interpose_for_static_init_8), reinterpret_cast<void*>(&__kmpc_for_static_init_8)},
    {reinterpret_cast<void*>(&metal_omp_interpose_dispatch_init_8), reinterpret_cast<void*>(&__kmpc_dispatch_init_8)},
};

extern "C" void metal_omp_probe_begin() {
    recorded_count = 0;
    recording = true;
}

extern "C" void metal_omp_probe_end() {
    recording = false;
}

extern "C" const int* metal_omp_probe_teams(std::size_t* count) {
    *count = recorded_count;
    return recorded_teams;
}
