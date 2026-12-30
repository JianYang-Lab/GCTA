#!/bin/bash

set -euo pipefail

# Packages gcta::linalg as a relocatable CMake package:
#   ${OUTPUT_DIR}/gcta_linalg-<os>-<arch>.tar.gz
#
# The tarball has one top-level directory, gcta_linalg-<os>-<arch>, with one
# install tree per math backend so that a project selects the tree matching
# its own math library through gcta_linalg_DIR or CMAKE_PREFIX_PATH:
#   mkl/    built against MKL (Linux)
#   eigen/  the Eigen fallback without a math library
# tests/linalg_package_smoke.cmake consumes both trees, staged and extracted,
# before the archive is published.
#
# Environment:
#   BUILD_DIR         build trees of the two variants (default build/Linalg)
#   OUTPUT_DIR        artifact directory (default <repo>/build)
#   MKL_DIR           directory of MKLConfig.cmake (default: oneMKL under
#                     MKLROOT or /opt/intel/oneapi; Linux only)
#   Eigen3_DIR        directory of Eigen3Config.cmake (default: system Eigen 3.4.0
#                     when found, otherwise Eigen 3.4.0 fetched through CPM)
#   GCTA_LIBOMP_ROOT  libomp prefix on macOS, passed as -DGCTA_LIBOMP_ROOT to
#                     the package and consumer configures (default: the
#                     Homebrew libomp prefixes)
#   CPM_SOURCE_CACHE  CPM source cache, read by CPM itself
#   GCTA_LINALG_ARCH  -march policy for the package (default auto)
#   JOBS              parallel build jobs (default 4)
#   KEEP_STAGE=1      keep the staging directory after success
#
# The script runs on Linux and on macOS, where it builds the eigen tree; the
# staging directory stays beside BUILD_DIR, outside every build tree. Apple's
# bash 3.2 reports an empty array as unbound, so arrays that can be empty are
# expanded through the ${name+...} guard.

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MACHINE="$(uname -m)"

case "$(uname -s)" in
    Linux) PACKAGE_OS=linux; VARIANTS="mkl eigen" ;;
    Darwin) PACKAGE_OS=macos; VARIANTS="eigen" ;;
    *) printf 'error: unsupported operating system: %s\n' "$(uname -s)" >&2; exit 1 ;;
esac

BUILD_DIR="${BUILD_DIR:-build/Linalg}"
case "${BUILD_DIR}" in
    /*) ;;
    *) BUILD_DIR="${PROJECT_ROOT}/${BUILD_DIR}" ;;
esac

OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_ROOT}/build}"
case "${OUTPUT_DIR}" in
    /*) ;;
    *) OUTPUT_DIR="${PROJECT_ROOT}/${OUTPUT_DIR}" ;;
esac

JOBS="${JOBS:-4}"
ARCH="${GCTA_LINALG_ARCH:-auto}"

step() {
    printf '\n==> %s\n' "$*"
}

die() {
    printf 'error: %s\n' "$*" >&2
    exit 1
}

# sha256sum on Linux, shasum on macOS.
sha256() {
    if command -v sha256sum >/dev/null 2>&1; then sha256sum "$@"; else shasum -a 256 "$@"; fi
}

usage() {
    cat <<EOF
Usage: $(basename "$0")

Package gcta::linalg, the linear algebra operator library, as a relocatable
CMake package:
  ${OUTPUT_DIR}/gcta_linalg-${PACKAGE_OS}-${MACHINE}.tar.gz

The tar contains one top-level directory, gcta_linalg-<os>-<arch>, with an
install tree per math backend. A project consumes the tree that matches its
math library with find_package(gcta_linalg) after pointing gcta_linalg_DIR at
<tree>/lib/cmake/gcta_linalg or CMAKE_PREFIX_PATH at the tree:
  mkl/    built against MKL (Linux)
  eigen/  the Eigen fallback without a math library

This ${PACKAGE_OS} package holds: ${VARIANTS}

The trees are consumed by tests/linalg_package_consumer, staged and again
after extraction, before the archive is published.

Environment:
  BUILD_DIR                 Build trees of the variants (default build/Linalg)
  OUTPUT_DIR                Artifact directory (default <repo>/build)
  MKL_DIR                   Directory of MKLConfig.cmake (default: oneMKL under
                            MKLROOT or /opt/intel/oneapi; Linux only)
  Eigen3_DIR                Directory of Eigen3Config.cmake (default: Eigen 3.4.0
                            fetched through CPM)
  GCTA_LIBOMP_ROOT          libomp prefix on macOS, passed as -DGCTA_LIBOMP_ROOT
                            to the package and consumer configures (default:
                            the Homebrew libomp prefixes)
  CPM_SOURCE_CACHE          CPM source cache, read by CPM itself
  GCTA_LINALG_ARCH          -march policy for the package (default auto)
  JOBS                      Parallel build jobs (default 4)
  KEEP_STAGE=1              Keep the staging directory after success

The package carries no binaries of MKL; a consumer provides the same MKL
itself. The archives are position independent, so they also link into shared
libraries and plugins.
EOF
}

if [ "$#" -gt 0 ]; then
    case "$1" in
        -h|--help) usage; exit 0 ;;
        *) usage >&2; die "unexpected argument: $1" ;;
    esac
fi

for tool in tar cmake ninja; do
    command -v "${tool}" >/dev/null 2>&1 || die "required tool not found: ${tool}"
done
if ! command -v sha256sum >/dev/null 2>&1 && ! command -v shasum >/dev/null 2>&1; then
    die "required tool not found: sha256sum or shasum"
fi

VERSION="$(sed -n 's/^#define GCTA_VERSION "v\{0,1\}\([0-9.]*\)"$/\1/p' \
    "${PROJECT_ROOT}/include/infra/version.h")"
[ -n "${VERSION}" ] || die "cannot read the GCTA version from include/infra/version.h"

mkdir -p "${PROJECT_ROOT}/build" "${OUTPUT_DIR}"
WORK="$(mktemp -d "${PROJECT_ROOT}/build/linalg-package.XXXXXX")"

cleanup() {
    local status=$?
    if [ "${status}" -ne 0 ] || [ "${KEEP_STAGE:-0}" = "1" ]; then
        printf 'staging retained: %s\n' "${WORK}" >&2
    else
        rm -rf "${WORK}"
    fi
}
trap cleanup EXIT

PACKAGE_NAME="gcta_linalg-${PACKAGE_OS}-${MACHINE}"
STAGE_DIR="${WORK}/stage/${PACKAGE_NAME}"
mkdir -p "${STAGE_DIR}"

# The settings every build of this script shares.
configure_arguments=()
if [ -n "${MKL_DIR:-}" ]; then
    configure_arguments+=("-DMKL_DIR=${MKL_DIR}")
fi
if [ -n "${Eigen3_DIR:-}" ]; then
    configure_arguments+=("-DEigen3_DIR=${Eigen3_DIR}")
fi
# Also read by tests/linalg_package_smoke.cmake and forwarded to its consumers.
if [ -n "${GCTA_LIBOMP_ROOT:-}" ]; then
    configure_arguments+=("-DGCTA_LIBOMP_ROOT=${GCTA_LIBOMP_ROOT}")
fi

run_logged() {
    local log="$1"
    shift
    if ! "$@" >"${log}" 2>&1; then
        cat "${log}" >&2
        die "command failed: $*"
    fi
}

# The install tree of one variant holds the package alone: its headers below
# include/linalg and include/infra, and below the library directory (lib or
# lib64) the archives beside cmake/gcta_linalg. A consumer provides the
# dependencies of the package again, so anything else in the tree, such as an
# Eigen below include/eigen3, is a packaging defect.
check_variant_tree() {
    local variant="$1"
    local prefix="$2"
    local entry
    local library
    local below
    while IFS= read -r entry; do
        [ -n "${entry}" ] || continue
        library="${entry%%/*}"
        below="${entry#*/}"
        case "${entry}" in
            include|include/linalg|include/infra|include/linalg/*|include/infra/*) continue ;;
        esac
        case "${library}" in
            lib*) ;;
            *) die "the ${variant} variant installed unexpected content: ${entry}" ;;
        esac
        case "${below}" in
            "${entry}") continue ;;
            cmake|cmake/gcta_linalg|cmake/gcta_linalg/*|libgcta_linalg*.a) continue ;;
        esac
        die "the ${variant} variant installed unexpected content: ${entry}"
    done <<<"$(cd "${prefix}" && find . -mindepth 1 | LC_ALL=C sort | sed 's#^\./##')"
}

# Reused build trees can resolve different Eigen configurations per variant.
consumer_eigen_dirs=()
variant_index=0
for variant in ${VARIANTS}; do
    step "Build and install the ${variant} variant"
    build="${BUILD_DIR}/${variant}"
    prefix="${STAGE_DIR}/${variant}"
    run_logged "${WORK}/configure-${variant}.log" \
        cmake -S "${PROJECT_ROOT}/linalg" -B "${build}" -G Ninja \
            -DCMAKE_BUILD_TYPE=Release \
            "-DGCTA_LINALG_MATH_BACKEND=${variant}" \
            "-DGCTA_LINALG_ARCH=${ARCH}" \
            "-DCMAKE_INSTALL_PREFIX=${prefix}" \
            ${configure_arguments[@]+"${configure_arguments[@]}"}
    run_logged "${WORK}/build-${variant}.log" cmake --build "${build}" --parallel "${JOBS}"
    run_logged "${WORK}/install-${variant}.log" cmake --install "${build}"
    ls "${prefix}"/lib*/cmake/gcta_linalg/gcta_linalgConfig.cmake >/dev/null 2>&1 \
        || die "the ${variant} variant did not install its package configuration"
    check_variant_tree "${variant}" "${prefix}"
    # The consumer provides Eigen again and, told no directory, searches for it
    # by itself, so it depends on what its own search reaches (the CMake user
    # package registry) and not on the Eigen the package was built with. A build
    # tree that was configured before keeps the Eigen its configure found in
    # Eigen3_DIR, so a value that names an existing directory is handed to the
    # consumer; find_package leaves NOTFOUND there instead when the package
    # build fell back to the sources configured below.
    consumer_eigen_dir="${Eigen3_DIR:-}"
    if [ -z "${consumer_eigen_dir}" ]; then
        eigen_dir="$(sed -n 's/^Eigen3_DIR:[^=]*=//p' "${build}/CMakeCache.txt")"
        if [ -n "${eigen_dir}" ] && [ -d "${eigen_dir}" ]; then
            consumer_eigen_dir="${eigen_dir}"
        fi
    fi
    # The package build fetched the Eigen sources through CPM when no
    # Eigen3_DIR was given. It uses the headers only, so the consumer gets a
    # configuration of its own, without tests and without an entry in the CMake
    # user package registry; it lives in the staging directory.
    eigen_source="$(sed -n 's/^GCTA_LINALG_EIGEN_SOURCE_DIR:[^=]*=//p' "${build}/CMakeCache.txt")"
    if [ -z "${consumer_eigen_dir}" ] && [ -n "${eigen_source}" ]; then
        consumer_eigen_dir="${WORK}/eigen-config-${variant}"
        run_logged "${WORK}/configure-eigen-${variant}.log" \
            cmake -S "${eigen_source}" -B "${consumer_eigen_dir}" -G Ninja \
                -DBUILD_TESTING=OFF -DCMAKE_EXPORT_NO_PACKAGE_REGISTRY=ON
    fi
    consumer_eigen_dirs[${variant_index}]="${consumer_eigen_dir}"
    if [ -n "${consumer_eigen_dir}" ]; then
        printf 'The %s consumer uses the Eigen configuration at %s\n' \
            "${variant}" "${consumer_eigen_dir}"
    fi
    variant_index=$((variant_index + 1))
done

# Consumes the installed packages of one directory tree: every variant of the
# staging area before archiving and of the extracted tarball afterwards.
consume() {
    local root="$1"
    local work="$2"
    local consumer_arguments=()
    local variant
    local upper
    local variant_index=0
    for variant in ${VARIANTS}; do
        upper="$(printf '%s' "${variant}" | tr '[:lower:]' '[:upper:]')"
        consumer_arguments=()
        if [ -n "${consumer_eigen_dirs[${variant_index}]}" ]; then
            consumer_arguments+=("-DEigen3_DIR=${consumer_eigen_dirs[${variant_index}]}")
        fi
        cmake \
            -DGCTA_LINALG_SOURCE_DIR="${PROJECT_ROOT}/linalg" \
            -DGCTA_LINALG_WORK_DIR="${work}/${variant}" \
            -DGCTA_LINALG_JOBS="${JOBS}" \
            -DGCTA_LINALG_ARCH="${ARCH}" \
            "-DGCTA_LINALG_VARIANTS=${variant}" \
            "-DGCTA_LINALG_PREFIX_${upper}=${root}/${variant}" \
            -DCMAKE_GENERATOR=Ninja \
            ${configure_arguments[@]+"${configure_arguments[@]}"} \
            ${consumer_arguments[@]+"${consumer_arguments[@]}"} \
            -P "${PROJECT_ROOT}/tests/linalg_package_smoke.cmake"
        variant_index=$((variant_index + 1))
    done
}

step "Consume the staged packages"
consume "${STAGE_DIR}" "${WORK}/smoke-stage"

TAR_NAME="${PACKAGE_NAME}.tar.gz"
TMP_TAR="${WORK}/${TAR_NAME}"

step "Create tarball"
# COPYFILE_DISABLE keeps macOS tar from adding AppleDouble ._* entries for the
# extended attributes of the staged files; GNU tar ignores the variable.
COPYFILE_DISABLE=1 tar -czf "${TMP_TAR}" -C "${WORK}/stage" -- "${PACKAGE_NAME}"

step "Validate tarball"
EXTRACT_DIR="${WORK}/extract"
mkdir -p "${EXTRACT_DIR}"
tar -xzf "${TMP_TAR}" -C "${EXTRACT_DIR}"
STAGED_ENTRIES="$(cd "${WORK}/stage" && find "${PACKAGE_NAME}" | LC_ALL=C sort)"
EXTRACTED_ENTRIES="$(cd "${EXTRACT_DIR}" && find "${PACKAGE_NAME}" | LC_ALL=C sort)"
if [ "${STAGED_ENTRIES}" != "${EXTRACTED_ENTRIES}" ]; then
    printf 'extracted tar entries:\n%s\n' "${EXTRACTED_ENTRIES}" >&2
    die "the tarball does not reproduce the staged package"
fi
while IFS= read -r entry; do
    [ "${entry}" = "${PACKAGE_NAME}" ] && continue
    inside=no
    for variant in ${VARIANTS}; do
        case "${entry}" in
            "${PACKAGE_NAME}/${variant}"|"${PACKAGE_NAME}/${variant}/"*) inside=yes ;;
        esac
    done
    [ "${inside}" = "yes" ] || die "tar entry is outside the install trees: ${entry}"
done <<<"${EXTRACTED_ENTRIES}"
if find "${EXTRACT_DIR}" -type l | grep -q .; then
    die "the package contains symbolic links"
fi

step "Consume the extracted packages"
consume "${EXTRACT_DIR}/${PACKAGE_NAME}" "${WORK}/smoke-extract"

step "Publish artifact"
mv -f "${TMP_TAR}" "${OUTPUT_DIR}/${TAR_NAME}"

printf '\nCreated:\n'
printf '  %s\n' "${OUTPUT_DIR}/${TAR_NAME}"
printf '\ngcta_linalg %s, %s files:\n' "${VERSION}" "$(printf '%s\n' "${EXTRACTED_ENTRIES}" | wc -l)"
sha256 "${OUTPUT_DIR}/${TAR_NAME}"
