#include <chrono>

// Test-only interposition for Monte Carlo code seeded from the wall clock.
// Keeping time constant gives the legacy and next processes the same external
// random seed without changing the scientific implementation or its artifacts.

#if defined(__APPLE__)
// libc++ declares system_clock::now() in the SDK and exports it from
// libc++.1.dylib, so a replacement is possible, but a duplicate definition
// alone is not enough: dyld's two-level namespace binds every reference to
// the image that exported the symbol. The __interpose entry below makes dyld
// rebind all references to the replacement when the test drivers load this
// library through DYLD_INSERT_LIBRARIES.

namespace {

// libc++ counts system_clock in microseconds, so the nanosecond spelling of
// the Linux definition does not convert here; the cast keeps the same instant.
// The seed derived from the count therefore differs from Linux's, which is
// harmless: no comparison spans both platforms.
std::chrono::system_clock::time_point fixed_now() noexcept {
    return std::chrono::system_clock::time_point(
        std::chrono::duration_cast<std::chrono::system_clock::duration>(std::chrono::nanoseconds(123456789)));
}

} // namespace

__attribute__((used)) static struct {
    const void* replacement_;
    const void* replacee_;
} system_clock_interpose __attribute__((section("__DATA,__interpose"))) = {
    reinterpret_cast<const void*>(&fixed_now),
    reinterpret_cast<const void*>(&std::chrono::system_clock::now),
};

#else
std::chrono::system_clock::time_point std::chrono::system_clock::now() noexcept {
    return time_point(nanoseconds(123456789));
}
#endif
