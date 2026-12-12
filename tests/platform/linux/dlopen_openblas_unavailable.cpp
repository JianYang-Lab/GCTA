#include <dlfcn.h>

#include <cstring>

namespace {

using DlopenFunc = void* (*)(const char*, int);

// Resolved once, on the first call: the real dlopen sits behind this shim in
// the preload order, or behind the sanitizer runtime, which calls through it.
DlopenFunc real_dlopen() {
    static const DlopenFunc real = reinterpret_cast<DlopenFunc>(dlsym(RTLD_NEXT, "dlopen"));
    return real;
}

bool names_openblaso(const char* filename) {
    return filename != nullptr && std::strstr(filename, "openblaso") != nullptr;
}

} // namespace

// Test-only interposition. The OpenBLAS runtime override reports "OpenBLAS
// was requested but libopenblaso with dsyrk/dgemm is unavailable" only when
// dlopen cannot load the library, which never happens on a host that has it
// installed; hiding the library from dlopen keeps that diagnostic testable
// everywhere.
extern "C" void* dlopen(const char* filename, int flags) {
    if (names_openblaso(filename)) return nullptr;
    const DlopenFunc real = real_dlopen();
    return real == nullptr ? nullptr : real(filename, flags);
}
