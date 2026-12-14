#include "infra/numeric_backend.h"

#include "infra/Logger.h"

#include "runtime_override.h"

#include <cpuid.h>
#include <dlfcn.h>

#include <cstdlib>
#include <cstring>
#include <string>

namespace numeric_backend {

// Defined by the selected src/infra/backends/<backend>/numeric_backend.cpp.
extern std::string current_name;

namespace detail {

namespace {

using OpenblasSetNumThreadsFunc = void (*)(int);

void* openblas_handle = nullptr;
OpenblasSetNumThreadsFunc openblas_set_num_threads = nullptr;
int configured_threads = 0;

void apply_openblas_threads() {
    if (openblas_set_num_threads && configured_threads > 0) {
        openblas_set_num_threads(configured_threads);
    }
}

bool is_amd() {
    unsigned int eax, ebx, ecx, edx;
    if (!__get_cpuid(0, &eax, &ebx, &ecx, &edx)) return false;
    char vendor[13] = {};
    memcpy(vendor, &ebx, 4);
    memcpy(vendor + 4, &edx, 4);
    memcpy(vendor + 8, &ecx, 4);
    std::string vendor_string(vendor);
    return vendor_string == "AuthenticAMD" || vendor_string == "HygonGenuine";
}

bool load_openblas() {
    if (openblas_handle) return true;
    void* handle = dlopen("libopenblaso.so.0", RTLD_NOW | RTLD_LOCAL);
    if (!handle) handle = dlopen("libopenblaso.so", RTLD_NOW | RTLD_LOCAL);
    if (!handle) return false;
    DsyrkFunc openblas_dsyrk = reinterpret_cast<DsyrkFunc>(dlsym(handle, "dsyrk_"));
    DgemmFunc openblas_dgemm = reinterpret_cast<DgemmFunc>(dlsym(handle, "dgemm_"));
    if (!openblas_dsyrk || !openblas_dgemm) {
        dlclose(handle);
        return false;
    }
    openblas_handle = handle;
    openblas_set_num_threads = reinterpret_cast<OpenblasSetNumThreadsFunc>(dlsym(handle, "openblas_set_num_threads"));
    dsyrk = openblas_dsyrk;
    dgemm = openblas_dgemm;
    current_name = "OPENBLAS";
    apply_openblas_threads();
    return true;
}

} // namespace

void set_override_num_threads(int num_threads) {
    configured_threads = num_threads;
    apply_openblas_threads();
}

// Honors GCTA_NUMERIC_BACKEND: "openblas" rebinds dsyrk/dgemm to a dlopened
// OpenBLAS, anything else keeps the MKL binding selected at link time.
void apply_runtime_override() {
    const char* requested = getenv("GCTA_NUMERIC_BACKEND");
    std::string choice = requested ? requested : "auto";
    if (choice != "auto" && choice != "mkl" && choice != "openblas") {
        LOGGER.e(0, "unknown numerical backend: " + choice + ". Expected auto, mkl, or openblas.");
    }
    bool use_openblas = choice == "openblas";
    if (choice == "auto" && is_amd()) {
        LOGGER.i(0, "AMD CPU detected; keeping MKL as the conservative GRM default.");
    }
    if (use_openblas && !load_openblas()) {
        LOGGER.e(0, "OpenBLAS was requested but libopenblaso with dsyrk/dgemm is unavailable.");
    }
}

} // namespace detail
} // namespace numeric_backend
