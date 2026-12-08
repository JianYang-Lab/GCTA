set(CMAKE_SYSTEM_NAME Linux)

# Westlake HPC module paths: GCC 8.4.0, Intel MKL and GSL live under /soft.
# scripts/hpc/build.sh passes GCC_ROOT and MKL_ROOT so another installation
# can reuse this toolchain without editing it.
set(GCC_ROOT "/soft/compiler/gcc/gcc-8.4.0" CACHE PATH "GCC installation root")
set(MKL_ROOT "/soft/compiler/intel/oneapi-2022.2/mkl/2022.1.0" CACHE PATH "Intel MKL installation root")
set(CMAKE_C_COMPILER ${GCC_ROOT}/bin/gcc)
set(CMAKE_CXX_COMPILER ${GCC_ROOT}/bin/g++)
set(CMAKE_PREFIX_PATH "/soft/mathlib/gsl-2.6;")
set(MKL_DIR ${MKL_ROOT}/lib/cmake/mkl)
