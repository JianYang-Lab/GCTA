#include <chrono>

// Test-only interposition for Monte Carlo code seeded from the wall clock.
// Keeping time constant gives the legacy and next processes the same external
// random seed without changing the scientific implementation or its artifacts.

std::chrono::system_clock::time_point std::chrono::system_clock::now() noexcept {
    return time_point(nanoseconds(123456789));
}
