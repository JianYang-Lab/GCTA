#pragma once

// CPU architecture and ISA feature detection as compile-time 0/1 macros. Raw
// compiler architecture, SIMD feature and endianness macros belong only in this
// header. Architecture-specific kernel translation units under src/infra/arch/
// branch on the GCTA_* feature macros defined here, so every target slice of a
// universal build and every cross-compiled target selects its own instructions
// from the compiler's target macros. GCTA_CPU_x86 is also tested by CMake's
// OpenBLAS target probe (cmake/GCTAPlatform.cmake).

#if defined(__x86_64__) || (defined(_M_X64) && !defined(_M_ARM64EC)) || defined(__amd64)
  #define GCTA_ARCH_x86_64 1
#else
  #define GCTA_ARCH_x86_64 0
#endif

#if defined(__i386__) || defined(_M_IX86) || defined(_X86_) || defined(__i386)
  #define GCTA_ARCH_i386 1
#else
  #define GCTA_ARCH_i386 0
#endif

#if GCTA_ARCH_x86_64 || GCTA_ARCH_i386
  #define GCTA_CPU_x86 1
#else
  #define GCTA_CPU_x86 0
#endif

#if defined(__arm__)
  #define GCTA_ARCH_ARM 1
#else
  #define GCTA_ARCH_ARM 0
#endif

#if defined(__aarch64__) || defined(_M_ARM64) || defined(_M_ARM64EC)
  #define GCTA_ARCH_ARM64 1
#else
  #define GCTA_ARCH_ARM64 0
#endif

#if GCTA_ARCH_ARM || GCTA_ARCH_ARM64
  #define GCTA_CPU_ARM 1
#else
  #define GCTA_CPU_ARM 0
#endif

// Little-endian target byte order. A compiler that defines neither endianness
// macro is treated as little-endian, matching the BED decoder's previous guard.
#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
  #define GCTA_CPU_LITTLE_ENDIAN 1
#else
  #define GCTA_CPU_LITTLE_ENDIAN 0
#endif

#if defined(__ARM_NEON) || defined(__ARM_NEON__)
  #define GCTA_SIMD_NEON 1
#else
  #define GCTA_SIMD_NEON 0
#endif

#if defined(__ARM_NEON) && defined(__ARM_FEATURE_CRYPTO)
  #define GCTA_SIMD_NEON_CRYPTO 1
#else
  #define GCTA_SIMD_NEON_CRYPTO 0
#endif

#if defined(__AVX512F__)
  #define GCTA_SIMD_AVX512F 1
#else
  #define GCTA_SIMD_AVX512F 0
#endif

#if defined(__AVX2__)
  #define GCTA_SIMD_AVX2 1
#else
  #define GCTA_SIMD_AVX2 0
#endif

#if defined(__AVX__)
  #define GCTA_SIMD_AVX 1
#else
  #define GCTA_SIMD_AVX 0
#endif

// get_ss_evar() has always tested __SSE4_1 (without trailing underscores); keep
// that exact spelling so the label it reports cannot change on existing builds.
#if defined(__SSE4_1)
  #define GCTA_SIMD_SSE4_1 1
#else
  #define GCTA_SIMD_SSE4_1 0
#endif

#if defined(__SSE2__)
  #define GCTA_SIMD_SSE2 1
#else
  #define GCTA_SIMD_SSE2 0
#endif

// GCC/Clang popcount function multiversioning on Linux x86, matching the
// previous guards in GRM.cpp and Geno.cpp. The coverage gate builds with 0 so
// one instrumented body is measured instead of an unexecuted default clone.
#ifndef GCTA_ISA_POPCNT_CLONES
  #if defined(__linux__) && GCTA_CPU_x86 && defined(__has_attribute)
    #if __has_attribute(target_clones)
      #define GCTA_ISA_POPCNT_CLONES 1
    #endif
  #endif
#endif
#ifndef GCTA_ISA_POPCNT_CLONES
  #define GCTA_ISA_POPCNT_CLONES 0
#endif

// Runtime BMI2 dispatch of the pdep bit interleave on Linux x86: the kernel
// compiles _pdep_u64 under target("bmi2") and the selector calls
// __builtin_cpu_supports, both needing GCC/Clang on x86 Linux. Other compilers
// keep the portable SWAR implementation instead of seeing x86 intrinsics.
#if defined(__linux__) && GCTA_CPU_x86 && (defined(__GNUC__) || defined(__clang__))
  #define GCTA_ISA_X86_BMI2_DISPATCH 1
#else
  #define GCTA_ISA_X86_BMI2_DISPATCH 0
#endif

#if defined(_WIN64)
  #define GCTA_ISA_WIN64_BITSCAN 1
#else
  #define GCTA_ISA_WIN64_BITSCAN 0
#endif

// MSVC's __popcnt64 from <intrin.h> is used for _MSC_VER targets, matching the
// previous popcount.hpp guard.
#if defined(_MSC_VER)
  #define GCTA_ISA_MSVC_POPCNT 1
#else
  #define GCTA_ISA_MSVC_POPCNT 0
#endif

// Compiler bit-reverse builtin (RBIT on ARM64): GCC and Clang expose
// __builtin_bitreverse64 when the target provides it.
#if defined(__has_builtin)
  #if __has_builtin(__builtin_bitreverse64)
    #define GCTA_ISA_BUILTIN_BITREVERSE64 1
  #else
    #define GCTA_ISA_BUILTIN_BITREVERSE64 0
  #endif
#else
  #define GCTA_ISA_BUILTIN_BITREVERSE64 0
#endif
