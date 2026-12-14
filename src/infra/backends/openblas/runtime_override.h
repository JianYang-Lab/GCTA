#pragma once

// The one piece that needs both platform axes: the GCTA_NUMERIC_BACKEND
// runtime override, with its CPUID vendor check and its dlopen of
// libopenblaso. The combination table in cmake/GCTAPlatform.cmake selects
// exactly one definition, runtime_loader.cpp in this directory where the
// override exists (Linux with MKL on x86) and no_override.cpp everywhere
// else, so numeric_backend::initialize() calls the same entry point
// whichever file was selected. The declaration lives in a header rather
// than in numeric_backend.cpp so that a changed signature is a compile
// error on every platform, including those without the override.
namespace numeric_backend::detail {
void apply_runtime_override();
void set_override_num_threads(int num_threads);
} // namespace numeric_backend::detail
