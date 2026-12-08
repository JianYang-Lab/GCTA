#!/usr/bin/env sh

set -e
set -o pipefail

# Run from the project root; the packaging tools come from the caller's
# environment because they are not installed on the build nodes.
CWD="$(pwd)"
echo "Current working directory: ${CWD}"
echo "Path of linuxdeploy ${LINUX_DEPLOY_BIN}"
echo "Path of appimagetool ${APP_IMAGE_TOOL_BIN}"
echo "Path of appimagetool ${APP_IMAGE_RUNTIME_FILE}"

module load gcc/8.4.0 cmake intelmkl gsl

# Toolchain roots; the defaults match the Westlake HPC cluster and can be
# overridden for another installation without editing the script.
GCC_ROOT="${GCC_ROOT:-/soft/compiler/gcc/gcc-8.4.0}"
MKL_ROOT="${MKL_ROOT:-/soft/compiler/intel/oneapi-2022.2/mkl/2022.1.0}"

cmake -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_TOOLCHAIN_FILE=cmake/hpc-toolchain.cmake \
    -DGCC_ROOT="${GCC_ROOT}" \
    -DMKL_ROOT="${MKL_ROOT}" \
    -DCMAKE_INSTALL_PREFIX="${CWD}/build/Release/installed/usr" \
    -B build/Release -S .

cmake --build build/Release
cmake --install build/Release

# MKL dispatches to these kernels at runtime, so they must ship with the app.
cp "${MKL_ROOT}/lib/intel64/libmkl_avx512.so.2" build/Release/installed/usr/lib/
cp "${MKL_ROOT}/lib/intel64/libmkl_avx2.so.2" build/Release/installed/usr/lib/
cp "${MKL_ROOT}/lib/intel64/libmkl_def.so.2" build/Release/installed/usr/lib/
cp "${MKL_ROOT}/lib/intel64/libmkl_vml_avx512.so.2" build/Release/installed/usr/lib/
cp "${MKL_ROOT}/lib/intel64/libmkl_vml_avx2.so.2" build/Release/installed/usr/lib/
cp "${MKL_ROOT}/lib/intel64/libmkl_vml_def.so.2" build/Release/installed/usr/lib/
strip build/Release/installed/usr/lib/libmkl_avx512.so.2
strip build/Release/installed/usr/lib/libmkl_avx2.so.2
strip build/Release/installed/usr/lib/libmkl_def.so.2
strip build/Release/installed/usr/lib/libmkl_vml_avx512.so.2
strip build/Release/installed/usr/lib/libmkl_vml_avx2.so.2
strip build/Release/installed/usr/lib/libmkl_vml_def.so.2

"${LINUX_DEPLOY_BIN}" --appdir build/Release/installed \
    --executable build/Release/installed/usr/bin/gcta64 \
    --desktop-file build/Release/installed/usr/share/applications/gcta64.desktop \
    --icon-file build/Release/installed/usr/share/icons/hicolor/256x256/apps/gcta64.png

# appimagetool needs network access; provide it through the build environment.
"${APP_IMAGE_TOOL_BIN}" build/Release/installed --runtime-file "${APP_IMAGE_RUNTIME_FILE}"
