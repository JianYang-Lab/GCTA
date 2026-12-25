#!/bin/bash

set -euo pipefail

# Packages an existing release build as a portable flat tarball and an
# AppImage. Both outputs carry the same library payload; only the executable's
# RUNPATH differs ($ORIGIN for the flat tar, $ORIGIN/../lib for the AppImage).
#
# The package targets a glibc 2.35 (Ubuntu 22.04) baseline. Build the binaries
# and gather the system libraries on such a host; a package built against a
# newer glibc cannot be repaired here.
#
# AppImage tools are deliberately passed in, mirroring scripts/hpc/build.sh.
# Pinned releases suitable for reproducible packaging:
#   appimagetool 1.9.1
#     https://github.com/AppImage/appimagetool/releases/download/1.9.1/appimagetool-x86_64.AppImage
#     sha256 ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0
#   type2 runtime 20251108
#     https://github.com/AppImage/type2-runtime/releases/download/20251108/runtime-x86_64
#     sha256 2fca8b443c92510f1483a883f60061ad09b46b978b2631c807cd873a47ec260d
#   patchelf 0.19.3 (static x86_64 build, or the distribution package)
#     https://github.com/NixOS/patchelf/releases/download/0.19.3/patchelf-0.19.3-x86_64.tar.gz
#     sha256 38861b171079e440b25ac86483284f690d0ee7921dba98b0c8fe04a9b0a11667

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MACHINE="$(uname -m)"

BUILD_DIR="${BUILD_DIR:-build/Release}"
case "${BUILD_DIR}" in
    /*) ;;
    *) BUILD_DIR="${PROJECT_ROOT}/${BUILD_DIR}" ;;
esac

OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_ROOT}/build}"
case "${OUTPUT_DIR}" in
    /*) ;;
    *) OUTPUT_DIR="${PROJECT_ROOT}/${OUTPUT_DIR}" ;;
esac

PATCHELF="${PATCHELF:-patchelf}"
APP_IMAGE_TOOL_BIN="${APP_IMAGE_TOOL_BIN:-}"
APP_IMAGE_RUNTIME_FILE="${APP_IMAGE_RUNTIME_FILE:-}"
MAX_GLIBC="${GCTA_PACKAGE_MAX_GLIBC:-2.35}"

case "${MACHINE}" in
    armv7l) APPIMAGE_ARCH="armhf" ;;
    i?86) APPIMAGE_ARCH="i686" ;;
    *) APPIMAGE_ARCH="${MACHINE}" ;;
esac

step() {
    printf '\n==> %s\n' "$*"
}

die() {
    printf 'error: %s\n' "$*" >&2
    exit 1
}

usage() {
    cat <<EOF
Usage: $(basename "$0")

Package an existing GCTA build as:
  ${OUTPUT_DIR}/gcta-linux-${MACHINE}.tar.gz
  ${OUTPUT_DIR}/gcta-linux-${MACHINE}.AppImage

The tar contains one top-level directory, gcta-linux-<arch>. Inside it, gcta
and every bundled library share one flat directory and use RUNPATH \$ORIGIN.
The AppImage uses usr/bin and usr/lib with RUNPATH \$ORIGIN/../lib for gcta and
\$ORIGIN for the libraries.

Environment:
  BUILD_DIR                 Build tree containing gcta (default: build/Release)
  OUTPUT_DIR                Artifact directory (default: <repo>/build)
  PATCHELF                  patchelf executable (default: patchelf on PATH)
  APP_IMAGE_TOOL_BIN        appimagetool executable (required)
  APP_IMAGE_RUNTIME_FILE    type2 runtime file (optional; pinned recommended)
  OPENBLAS_LIB              OpenMP libopenblaso.so.0 or libopenblas.so.0 to bundle
                            (default: ldconfig)
  GCTA_PACKAGE_MAX_GLIBC    Maximum GLIBC symbol version (default: 2.35)
  KEEP_STAGE=1              Keep the staging directory after success

The package includes GSL, zlib, OpenMP, libstdc++, libgcc, MKL (including its
CPU dispatch and VML modules) and OpenMP OpenBLAS with its transitive libraries.
glibc, the dynamic loader and the other base-system libraries are not bundled.
EOF
}

if [ "$#" -gt 0 ]; then
    case "$1" in
        -h|--help) usage; exit 0 ;;
        *) usage >&2; die "unexpected argument: $1" ;;
    esac
fi

if ! [[ "${MAX_GLIBC}" =~ ^[0-9]+(\.[0-9]+)+$ ]]; then
    die "GCTA_PACKAGE_MAX_GLIBC must be a dotted version, got '${MAX_GLIBC}'"
fi

for tool in readelf ldd tar install cmake sha256sum; do
    command -v "${tool}" >/dev/null 2>&1 || die "required tool not found: ${tool}"
done

if [[ "${PATCHELF}" == */* ]]; then
    [ -x "${PATCHELF}" ] || die "patchelf is not executable: ${PATCHELF}"
    PATCHELF="$(readlink -f "${PATCHELF}")"
else
    PATCHELF_BIN="$(command -v "${PATCHELF}" || true)"
    [ -n "${PATCHELF_BIN}" ] || die "patchelf not found; install it or set PATCHELF"
    PATCHELF="$(readlink -f "${PATCHELF_BIN}")"
fi

[ -n "${APP_IMAGE_TOOL_BIN}" ] || die "APP_IMAGE_TOOL_BIN is not set"
if [[ "${APP_IMAGE_TOOL_BIN}" == */* ]]; then
    [ -x "${APP_IMAGE_TOOL_BIN}" ] || die "APP_IMAGE_TOOL_BIN is not executable: ${APP_IMAGE_TOOL_BIN}"
    APP_IMAGE_TOOL_BIN="$(readlink -f "${APP_IMAGE_TOOL_BIN}")"
else
    APP_IMAGE_TOOL_PATH="$(command -v "${APP_IMAGE_TOOL_BIN}" || true)"
    [ -n "${APP_IMAGE_TOOL_PATH}" ] || die "APP_IMAGE_TOOL_BIN not found: ${APP_IMAGE_TOOL_BIN}"
    APP_IMAGE_TOOL_BIN="$(readlink -f "${APP_IMAGE_TOOL_PATH}")"
fi
if [ -n "${APP_IMAGE_RUNTIME_FILE}" ]; then
    [ -f "${APP_IMAGE_RUNTIME_FILE}" ] || die "APP_IMAGE_RUNTIME_FILE not found: ${APP_IMAGE_RUNTIME_FILE}"
    APP_IMAGE_RUNTIME_FILE="$(readlink -f "${APP_IMAGE_RUNTIME_FILE}")"
fi

# appimagetool is usually an AppImage itself. Run it directly when FUSE is
# available and fall back to its own extraction mode otherwise.
APPIMAGE_TOOL_ENV=()
if ! "${APP_IMAGE_TOOL_BIN}" --version >/dev/null 2>&1; then
    if APPIMAGE_EXTRACT_AND_RUN=1 "${APP_IMAGE_TOOL_BIN}" --version >/dev/null 2>&1; then
        APPIMAGE_TOOL_ENV=(env APPIMAGE_EXTRACT_AND_RUN=1)
    else
        die "appimagetool cannot be executed: ${APP_IMAGE_TOOL_BIN}"
    fi
fi

[ -d "${BUILD_DIR}" ] || die "build directory not found: ${BUILD_DIR} (build first)"
[ -x "${BUILD_DIR}/gcta" ] || die "executable not found: ${BUILD_DIR}/gcta"

mkdir -p "${PROJECT_ROOT}/build" "${OUTPUT_DIR}"
WORK="$(mktemp -d "${PROJECT_ROOT}/build/linux-package.XXXXXX")"

cleanup() {
    local status=$?
    if [ "${status}" -ne 0 ] || [ "${KEEP_STAGE:-0}" = "1" ]; then
        printf 'staging retained: %s\n' "${WORK}" >&2
    else
        rm -rf "${WORK}"
    fi
}
trap cleanup EXIT

APP_DIR="${WORK}/AppDir"
PACKAGE_NAME="gcta-linux-${MACHINE}"
TAR_DIR="${WORK}/portable/${PACKAGE_NAME}"
LIB_STAGE="${WORK}/libs"
TOY="${PROJECT_ROOT}/tests/data/gcta_legacy/toy"
mkdir -p "${APP_DIR}/usr/bin" "${APP_DIR}/usr/lib" \
    "${APP_DIR}/usr/share/applications" \
    "${APP_DIR}/usr/share/icons/hicolor/256x256/apps" \
    "${APP_DIR}/usr/share/icons/hicolor/scalable/apps" \
    "${TAR_DIR}" "${LIB_STAGE}"

step "Stage installation"
# cmake install supplies the executable and the desktop/icon resources with a
# conventional prefix; RUNPATH is repaired below for each layout.
if ! env -u DESTDIR cmake --install "${BUILD_DIR}" --prefix "${APP_DIR}/usr" >"${WORK}/cmake-install.log" 2>&1; then
    cat "${WORK}/cmake-install.log" >&2
    die "cmake --install failed for ${BUILD_DIR}"
fi
[ -x "${APP_DIR}/usr/bin/gcta" ] || die "cmake install did not produce usr/bin/gcta"

DESKTOP="${APP_DIR}/usr/share/applications/gcta.desktop"
ICON="${APP_DIR}/usr/share/icons/hicolor/256x256/apps/gcta.png"
if [ ! -f "${DESKTOP}" ]; then
    install -Dm644 "${PROJECT_ROOT}/resources/gcta.desktop" "${DESKTOP}"
fi
if [ ! -f "${ICON}" ]; then
    install -Dm644 "${PROJECT_ROOT}/resources/gcta.png" "${ICON}"
fi
[ -s "${DESKTOP}" ] || die "desktop file missing: ${DESKTOP}"
[ -s "${ICON}" ] || die "icon missing: ${ICON}"

# --- Dependency collection -------------------------------------------------

declare -A LIB_REAL=()
LIB_NAMES=()

needed_sonames() {
    readelf -d "$1" | awk '/\(NEEDED\)/ { sub(/^.*\[/, ""); sub(/\].*$/, ""); print }'
}

is_system_library() {
    case "$1" in
        linux-vdso.so.*|ld-linux*.so.*|ld64.so.*|\
        libc.so.*|libm.so.*|libdl.so.*|libpthread.so.*|librt.so.*|\
        libmvec.so.*|libresolv.so.*|libutil.so.*|libanl.so.*|\
        libBrokenLocale.so.*|libthread_db.so.*|libnss_*.so.*)
            return 0
            ;;
    esac
    return 1
}

# Resolve one DT_NEEDED entry with ldd. Only the object's own directory is put
# on the search path, so an MKL dispatch module can find its sibling core
# without letting unrelated host directories shadow system libraries.
resolve_dependency() {
    local file="$1" soname="$2" object_dir line path
    object_dir="$(dirname "${file}")"
    line="$(env -u LD_PRELOAD -u LD_LIBRARY_PATH LC_ALL=C \
        LD_LIBRARY_PATH="${object_dir}" ldd "${file}" 2>&1 \
        | awk -v name="${soname}" '$1 == name { print; exit }')"
    [ -n "${line}" ] || die "ldd did not report ${soname} for ${file}"
    case "${line}" in
        *"not found"*) die "missing dependency ${soname} required by ${file}" ;;
    esac
    path="$(awk '{ print $3 }' <<<"${line}")"
    [ -n "${path}" ] || die "cannot parse ldd output for ${soname}: ${line}"
    printf '%s\n' "${path}"
}

collect_from() {
    local file="$1" soname path names
    if ! names="$(needed_sonames "${file}")"; then
        die "readelf failed for ${file}"
    fi
    while IFS= read -r soname; do
        [ -n "${soname}" ] || continue
        if is_system_library "${soname}"; then
            continue
        fi
        path="$(resolve_dependency "${file}" "${soname}")"
        register_library "${soname}" "${path}"
    done <<<"${names}"
}

register_library() {
    local soname="$1" path="$2" real
    real="$(realpath -e -- "${path}" 2>/dev/null)" || die "cannot resolve ${path}"
    if [ -n "${LIB_REAL[${soname}]+set}" ]; then
        if [ "${LIB_REAL[${soname}]}" != "${real}" ]; then
            die "ambiguous copy of ${soname}: ${LIB_REAL[${soname}]} and ${real}"
        fi
        return 0
    fi
    LIB_REAL["${soname}"]="${real}"
    LIB_NAMES+=("${soname}")
    collect_from "${real}"
}

step "Collect gcta dependencies"
collect_from "${APP_DIR}/usr/bin/gcta"

# MKL ships CPU dispatch and VML kernels separately from the directly linked
# libraries; they are loaded with dlopen at runtime and never appear in ldd.
# Select the same ABI suffix as the directly linked MKL libraries so one
# script works for both the current .so.3 and the older HPC .so.2 layouts.
MKL_DIRECT=()
for soname in "${LIB_NAMES[@]}"; do
    case "${soname}" in
        libmkl_*.so.*) MKL_DIRECT+=("${soname}") ;;
    esac
done
[ "${#MKL_DIRECT[@]}" -gt 0 ] || die "gcta does not link any MKL library; cannot bundle MKL"

MKL_REF="${MKL_DIRECT[0]}"
MKL_DIR="$(dirname "${LIB_REAL[${MKL_REF}]}")"
MKL_MAJOR="${MKL_REF##*.}"
case "${MKL_MAJOR}" in
    ''|*[!0-9]*) die "cannot determine MKL ABI version from ${MKL_REF}" ;;
esac
for soname in "${MKL_DIRECT[@]}"; do
    [ "$(dirname "${LIB_REAL[${soname}]}")" = "${MKL_DIR}" ] \
        || die "MKL libraries are split across directories: ${MKL_DIR} and ${LIB_REAL[${soname}]}"
    case "${soname}" in
        *.so."${MKL_MAJOR}") ;;
        *) die "mixed MKL ABI versions: ${soname} does not match .so.${MKL_MAJOR}" ;;
    esac
done

shopt -s nullglob
MKL_MODULES=(
    "${MKL_DIR}"/libmkl_avx*.so.*
    "${MKL_DIR}"/libmkl_mc*.so.*
    "${MKL_DIR}"/libmkl_p4*.so.*
    "${MKL_DIR}"/libmkl_def.so.*
    "${MKL_DIR}"/libmkl_vml_*.so.*
)
shopt -u nullglob
[ "${#MKL_MODULES[@]}" -gt 0 ] || die "no MKL CPU dispatch/VML modules found in ${MKL_DIR}"
for module in "${MKL_MODULES[@]}"; do
    base="$(basename "${module}")"
    case "${base}" in
        *.so."${MKL_MAJOR}") ;;
        *) die "MKL module ${module} does not match the direct MKL ABI .so.${MKL_MAJOR}" ;;
    esac
    register_library "${base}" "${module}"
done

# GCTA loads the OpenBLAS runtime with dlopen, so it is invisible to ldd.
step "Locate OpenBLAS runtime"
OPENBLAS_PATH=""
if [ -n "${OPENBLAS_LIB:-}" ]; then
    OPENBLAS_PATH="$(realpath -e -- "${OPENBLAS_LIB}" 2>/dev/null)" \
        || die "OPENBLAS_LIB does not exist: ${OPENBLAS_LIB}"
else
    LDCONFIG="$(command -v ldconfig || true)"
    if [ -z "${LDCONFIG}" ]; then
        for candidate in /sbin/ldconfig /usr/sbin/ldconfig; do
            if [ -x "${candidate}" ]; then
                LDCONFIG="${candidate}"
                break
            fi
        done
    fi
    [ -n "${LDCONFIG}" ] || die "ldconfig not found; set OPENBLAS_LIB"
    OPENBLAS_CANDIDATES=()
    while IFS= read -r candidate; do
        [ -n "${candidate}" ] || continue
        resolved="$(realpath -e -- "${candidate}" 2>/dev/null)" \
            || die "cannot resolve OpenBLAS candidate: ${candidate}"
        OPENBLAS_CANDIDATES+=("${resolved}")
    done < <("${LDCONFIG}" -p | awk '$1 == "libopenblaso.so.0" || $1 == "libopenblas.so.0" { print $NF }')
    [ "${#OPENBLAS_CANDIDATES[@]}" -gt 0 ] \
        || die "OpenMP OpenBLAS not found (libopenblaso.so.0 or libopenblas.so.0); install OpenBLAS or set OPENBLAS_LIB"
    mapfile -t OPENBLAS_UNIQUE < <(printf '%s\n' "${OPENBLAS_CANDIDATES[@]}" | LC_ALL=C sort -u)
    case "${#OPENBLAS_UNIQUE[@]}" in
        1)
            OPENBLAS_PATH="${OPENBLAS_UNIQUE[0]}"
            ;;
        *)
            die "ambiguous OpenBLAS runtime copies: ${OPENBLAS_UNIQUE[*]}; set OPENBLAS_LIB"
            ;;
    esac
fi
OPENBLAS_SONAME="$(readelf -d "${OPENBLAS_PATH}" 2>/dev/null \
    | awk '/\(SONAME\)/ { sub(/^.*\[/, ""); sub(/\].*$/, ""); print; exit }')"
case "${OPENBLAS_SONAME:-$(basename "${OPENBLAS_PATH}")}" in
    libopenblaso.so*|libopenblaso-*.so)
        ;;
    libopenblas.so*)
        # Debian/Ubuntu share the generic SONAME between threading variants;
        # only the OpenMP build is compatible with GCTA's runtime override.
        OPENBLAS_NEEDED="$(needed_sonames "${OPENBLAS_PATH}")" \
            || die "readelf failed for ${OPENBLAS_PATH}"
        if ! grep -qx 'libgomp.so.1' <<<"${OPENBLAS_NEEDED}"; then
            die "generic OpenBLAS is not the OpenMP variant (DT_NEEDED libgomp.so.1 missing): ${OPENBLAS_PATH}"
        fi
        ;;
    *)
        die "OPENBLAS_LIB is not an LP64 OpenMP OpenBLAS runtime (expected libopenblaso.so.0 or libopenblas.so.0 with DT_NEEDED libgomp.so.1): ${OPENBLAS_PATH} (SONAME ${OPENBLAS_SONAME:-unknown})"
        ;;
esac
register_library "libopenblaso.so.0" "${OPENBLAS_PATH}"

mapfile -t LIB_NAMES < <(printf '%s\n' "${LIB_NAMES[@]}" | LC_ALL=C sort)
[ "${#LIB_NAMES[@]}" -gt 0 ] || die "no libraries collected"
for soname in "${LIB_NAMES[@]}"; do
    [ -n "${LIB_REAL[${soname}]+set}" ] || die "internal error: ${soname} was not resolved"
    if is_system_library "${soname}"; then
        die "system library ${soname} entered the bundle"
    fi
done

# --- glibc baseline --------------------------------------------------------

step "Check glibc baseline ${MAX_GLIBC}"
TOO_NEW=()
check_glibc() {
    local file="$1" max
    max="$(readelf -V "${file}" 2>/dev/null \
        | grep -oE 'GLIBC_[0-9]+(\.[0-9]+)+' \
        | sed 's/^GLIBC_//' | LC_ALL=C sort -Vu | tail -n1 || true)"
    [ -n "${max}" ] || return 0
    if [ "${max}" != "${MAX_GLIBC}" ] \
        && [ "$(printf '%s\n%s\n' "${max}" "${MAX_GLIBC}" | LC_ALL=C sort -V | tail -n1)" = "${max}" ]; then
        TOO_NEW+=("${file} requires GLIBC_${max}")
    fi
}
check_glibc "${APP_DIR}/usr/bin/gcta"
for soname in "${LIB_NAMES[@]}"; do
    check_glibc "${LIB_REAL[${soname}]}"
done
if [ "${#TOO_NEW[@]}" -gt 0 ]; then
    printf '%s\n' "${TOO_NEW[@]}" >&2
    if [ "${MAX_GLIBC}" = "2.35" ]; then
        die "package exceeds the Ubuntu 22.04 glibc 2.35 baseline; build on glibc 2.35 or older"
    fi
    printf 'warning: overriding the 2.35 baseline with %s; the package may not run on Ubuntu 22.04\n' \
        "${MAX_GLIBC}" >&2
elif [ "${MAX_GLIBC}" != "2.35" ]; then
    printf 'warning: overriding the 2.35 baseline with %s; the package may not run on Ubuntu 22.04\n' \
        "${MAX_GLIBC}" >&2
fi

# --- RUNPATH repair --------------------------------------------------------

set_rpath() {
    local file="$1" rpath="$2"
    "${PATCHELF}" --remove-rpath "${file}" >/dev/null
    "${PATCHELF}" --set-rpath "${rpath}" "${file}" >/dev/null
}

step "Stage libraries and repair RUNPATH"
for soname in "${LIB_NAMES[@]}"; do
    install -m 0644 "${LIB_REAL[${soname}]}" "${LIB_STAGE}/${soname}"
done
for library in "${LIB_STAGE}"/*; do
    set_rpath "${library}" "\$ORIGIN"
done

# Keep the installed executable for the AppImage before making the flat copy.
install -m 0755 "${APP_DIR}/usr/bin/gcta" "${TAR_DIR}/gcta"
set_rpath "${APP_DIR}/usr/bin/gcta" "\$ORIGIN/../lib"
set_rpath "${TAR_DIR}/gcta" "\$ORIGIN"

for soname in "${LIB_NAMES[@]}"; do
    install -m 0644 "${LIB_STAGE}/${soname}" "${TAR_DIR}/${soname}"
    install -m 0644 "${LIB_STAGE}/${soname}" "${APP_DIR}/usr/lib/${soname}"
done

# --- AppImage metadata -----------------------------------------------------

install -m 0644 "${DESKTOP}" "${APP_DIR}/gcta.desktop"
install -m 0644 "${ICON}" "${APP_DIR}/gcta.png"
ln -sf gcta.png "${APP_DIR}/.DirIcon"

cat >"${APP_DIR}/AppRun" <<'EOF'
#!/bin/sh
set -e
HERE=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "$HERE/usr/bin/gcta" "$@"
EOF
chmod 0755 "${APP_DIR}/AppRun"

# --- Validation helpers ----------------------------------------------------

check_runpath() {
    local file="$1" expected="$2" entries count value
    entries="$(readelf -d "${file}" | awk '/\(RPATH\)/ || /\(RUNPATH\)/ { print }')"
    [ -n "${entries}" ] || die "${file} has no RUNPATH"
    count="$(printf '%s\n' "${entries}" | wc -l)"
    [ "${count}" -eq 1 ] || die "${file} has ${count} RPATH/RUNPATH entries, expected one"
    case "${entries}" in
        *"(RUNPATH)"*) ;;
        *) die "${file} uses DT_RPATH; DT_RUNPATH is required" ;;
    esac
    value="$(printf '%s\n' "${entries}" | sed -n 's/.*\[\(.*\)\]/\1/p')"
    [ "${value}" = "${expected}" ] || die "${file} RUNPATH is '${value}', expected '${expected}'"
}

check_ldd() {
    local file="$1" package_root="$2" root_real soname line path real
    root_real="$(realpath -e -- "${package_root}")"
    local output
    if ! output="$(env -u LD_PRELOAD -u LD_LIBRARY_PATH LC_ALL=C ldd "${file}" 2>&1)"; then
        printf '%s\n' "${output}" >&2
        die "ldd failed for ${file}"
    fi
    local names
    if ! names="$(needed_sonames "${file}")"; then
        die "readelf failed for ${file}"
    fi
    while IFS= read -r soname; do
        [ -n "${soname}" ] || continue
        if is_system_library "${soname}"; then
            continue
        fi
        line="$(awk -v name="${soname}" '$1 == name { print; exit }' <<<"${output}")"
        [ -n "${line}" ] || die "ldd did not report ${soname} for ${file}"
        case "${line}" in
            *"not found"*) die "missing dependency ${soname} for ${file}" ;;
        esac
        path="$(awk '{ print $3 }' <<<"${line}")"
        [ -n "${path}" ] || die "cannot parse ldd output for ${soname}: ${line}"
        real="$(realpath -e -- "${path}" 2>/dev/null)" || die "cannot resolve ${path}"
        case "${real}" in
            "${root_real}"/*) ;;
            *) die "${file} resolves ${soname} outside the package: ${real}" ;;
        esac
    done <<<"${names}"
}

validate_layout() {
    local root="$1" exe="$2" exe_rpath="$3" lib_dir="$4" soname liblsp_path
    [ -x "${exe}" ] || die "package executable is not executable: ${exe}"
    check_runpath "${exe}" "${exe_rpath}"
    check_ldd "${exe}" "${root}"
    for soname in "${LIB_NAMES[@]}"; do
        [ -f "${lib_dir}/${soname}" ] || die "missing bundled library: ${lib_dir}/${soname}"
        check_runpath "${lib_dir}/${soname}" "\$ORIGIN"
        check_ldd "${lib_dir}/${soname}" "${root}"
    done
    liblsp_path="$(find "${root}" -name 'liblsp*' -print -quit)"
    [ -z "${liblsp_path}" ] || die "LD_PRELOAD-injected liblsp was copied into ${root}"
}

assert_same_libraries() {
    local dir="$1" soname
    for soname in "${LIB_NAMES[@]}"; do
        cmp -s "${LIB_STAGE}/${soname}" "${dir}/${soname}" \
            || die "library payload differs: ${dir}/${soname}"
    done
}

run_smoke() {
    local exe="$1" label="$2" work="$3" prefix backend expected suffix output
    local -a env_args
    mkdir -p "${work}"

    if ! output="$(cd "${work}" && env -u LD_PRELOAD -u LD_LIBRARY_PATH "${exe}" --version 2>&1)"; then
        printf '%s\n' "${output}" >&2
        die "${label}: --version failed"
    fi
    case "${output}" in
        *"gcta v"*) ;;
        *)
            printf '%s\n' "${output}" >&2
            die "${label}: unexpected --version output"
            ;;
    esac
    if ! (cd "${work}" && env -u LD_PRELOAD -u LD_LIBRARY_PATH "${exe}" --help >/dev/null 2>&1); then
        die "${label}: --help failed"
    fi

    if [ ! -f "${TOY}.bed" ]; then
        printf 'warning: %s: toy data not found; skipping GRM smoke tests\n' "${label}" >&2
        return 0
    fi

    for backend in mkl openblas; do
        prefix="${work}/${backend}"
        output="${work}/${backend}.out"
        case "${backend}" in
            mkl) expected="MKL" ;;
            openblas) expected="OPENBLAS" ;;
        esac
        env_args=(-u LD_PRELOAD -u LD_LIBRARY_PATH)
        if [ "${backend}" = "openblas" ]; then
            env_args+=("GCTA_NUMERIC_BACKEND=openblas")
        else
            env_args+=(-u GCTA_NUMERIC_BACKEND)
        fi
        env_args+=(LD_DEBUG=libs)
        if ! (cd "${work}" && env "${env_args[@]}" "${exe}" grm build \
            --bfile "${TOY}" --out "${prefix}" --threads 1 >"${output}" 2>&1); then
            cat "${output}" >&2
            die "${label}: ${backend} toy GRM failed"
        fi
        grep -aq "GRM BLAS backend: ${expected}" "${output}" \
            || die "${label}: ${backend} backend was not selected"
        for suffix in grm.bin grm.N.bin grm.id; do
            [ -s "${prefix}.${suffix}" ] || die "${label}: ${backend} did not create ${prefix}.${suffix}"
        done
        if [ "${backend}" = "openblas" ]; then
            grep -aFq "libopenblaso.so.0" "${output}" \
                || die "${label}: OpenBLAS was not loaded"
        fi
    done
}

# --- Validate staged layouts ----------------------------------------------

step "Validate staged layouts"
validate_layout "${TAR_DIR}" "${TAR_DIR}/gcta" "\$ORIGIN" "${TAR_DIR}"
validate_layout "${APP_DIR}/usr" "${APP_DIR}/usr/bin/gcta" "\$ORIGIN/../lib" "${APP_DIR}/usr/lib"
assert_same_libraries "${APP_DIR}/usr/lib"

# --- Build artifacts -------------------------------------------------------

TAR_NAME="${PACKAGE_NAME}.tar.gz"
APPIMAGE_NAME="${PACKAGE_NAME}.AppImage"
TMP_TAR="${WORK}/${TAR_NAME}"
TMP_APPIMAGE="${WORK}/${APPIMAGE_NAME}"

step "Create flat tar"
tar -czf "${TMP_TAR}" -C "$(dirname "${TAR_DIR}")" -- "${PACKAGE_NAME}"

step "Create AppImage"
APPIMAGE_ARGS=(--no-appstream)
if [ -n "${APP_IMAGE_RUNTIME_FILE}" ]; then
    APPIMAGE_ARGS+=(--runtime-file "${APP_IMAGE_RUNTIME_FILE}")
else
    printf 'warning: APP_IMAGE_RUNTIME_FILE is not set; using the runtime embedded in appimagetool\n' >&2
fi

printf 'patchelf: %s\n' "$("${PATCHELF}" --version)"
printf 'appimagetool: %s\n' "$("${APPIMAGE_TOOL_ENV[@]}" "${APP_IMAGE_TOOL_BIN}" --version 2>&1 | head -n1 || true)"
printf 'appimagetool sha256: %s\n' "$(sha256sum "${APP_IMAGE_TOOL_BIN}" | awk '{ print $1 }')"
if [ -n "${APP_IMAGE_RUNTIME_FILE}" ]; then
    printf 'runtime sha256: %s\n' "$(sha256sum "${APP_IMAGE_RUNTIME_FILE}" | awk '{ print $1 }')"
fi

ARCH="${APPIMAGE_ARCH}" "${APPIMAGE_TOOL_ENV[@]}" \
    "${APP_IMAGE_TOOL_BIN}" "${APPIMAGE_ARGS[@]}" "${APP_DIR}" "${TMP_APPIMAGE}"
[ -s "${TMP_APPIMAGE}" ] || die "appimagetool did not create ${TMP_APPIMAGE}"
chmod 0755 "${TMP_APPIMAGE}"

# --- Validate artifacts ----------------------------------------------------

step "Validate tar artifact"
TAR_EXTRACT="${WORK}/tar-extract"
mkdir -p "${TAR_EXTRACT}"
if ! ACTUAL_ENTRIES="$(tar -tzf "${TMP_TAR}" | LC_ALL=C sort)"; then
    die "cannot list ${TMP_TAR}"
fi
TAR_PATHS=("${PACKAGE_NAME}/" "${PACKAGE_NAME}/gcta")
for soname in "${LIB_NAMES[@]}"; do
    TAR_PATHS+=("${PACKAGE_NAME}/${soname}")
done
EXPECTED_ENTRIES="$(printf '%s\n' "${TAR_PATHS[@]}" | LC_ALL=C sort)"
if [ "${ACTUAL_ENTRIES}" != "${EXPECTED_ENTRIES}" ]; then
    printf 'actual tar entries:\n%s\n' "${ACTUAL_ENTRIES}" >&2
    die "tar contents do not match the flat package layout"
fi
while IFS= read -r entry; do
    case "${entry}" in
        "${PACKAGE_NAME}/"*"/"*) die "tar entry is nested below the package root: ${entry}" ;;
    esac
done <<<"${ACTUAL_ENTRIES}"
tar -xzf "${TMP_TAR}" -C "${TAR_EXTRACT}"
TAR_PACKAGE="${TAR_EXTRACT}/${PACKAGE_NAME}"
assert_same_libraries "${TAR_PACKAGE}"
validate_layout "${TAR_PACKAGE}" "${TAR_PACKAGE}/gcta" "\$ORIGIN" "${TAR_PACKAGE}"
run_smoke "${TAR_PACKAGE}/gcta" "tar" "${WORK}/smoke-tar"

step "Validate AppImage artifact"
APPIMAGE_EXTRACT="${WORK}/appimage-extract"
mkdir -p "${APPIMAGE_EXTRACT}"
if ! (cd "${APPIMAGE_EXTRACT}" && "${TMP_APPIMAGE}" --appimage-extract >/dev/null); then
    die "cannot extract AppImage"
fi
SQUASHFS="${APPIMAGE_EXTRACT}/squashfs-root"
[ -x "${SQUASHFS}/AppRun" ] || die "AppImage has no executable AppRun"
[ -f "${SQUASHFS}/gcta.desktop" ] || die "AppImage has no gcta.desktop"
[ -f "${SQUASHFS}/gcta.png" ] || die "AppImage has no gcta.png"
assert_same_libraries "${SQUASHFS}/usr/lib"
validate_layout "${SQUASHFS}/usr" "${SQUASHFS}/usr/bin/gcta" "\$ORIGIN/../lib" "${SQUASHFS}/usr/lib"
run_smoke "${SQUASHFS}/AppRun" "AppImage" "${WORK}/smoke-appimage"
if ! "${TMP_APPIMAGE}" --version >/dev/null 2>&1; then
    # FUSE is unavailable on some build hosts; the bundled runtime can extract
    # itself instead. Both paths execute the same AppRun.
    if ! APPIMAGE_EXTRACT_AND_RUN=1 "${TMP_APPIMAGE}" --version >/dev/null 2>&1; then
        die "AppImage runtime cannot execute the bundled gcta"
    fi
fi

# The debug run above proves the default and OpenBLAS paths load; check that
# the loaded MKL and OpenBLAS objects came from the package itself.
if [ -f "${TOY}.bed" ]; then
    for backend in mkl openblas; do
        for suffix in grm.bin grm.N.bin grm.id; do
            cmp -s "${WORK}/smoke-tar/${backend}.${suffix}" \
                "${WORK}/smoke-appimage/${backend}.${suffix}" \
                || die "tar and AppImage ${backend} ${suffix} differ"
        done
    done
    for smoke_log in "${WORK}/smoke-tar/mkl.out" "${WORK}/smoke-tar/openblas.out" \
        "${WORK}/smoke-appimage/mkl.out" "${WORK}/smoke-appimage/openblas.out"; do
        [ -s "${smoke_log}" ] || die "missing smoke log: ${smoke_log}"
    done
    grep -aFq "calling init: ${TAR_PACKAGE}/libmkl_" "${WORK}/smoke-tar/mkl.out" \
        || die "tar MKL modules did not load from the package"
    grep -aFq "calling init: ${TAR_PACKAGE}/libopenblaso.so.0" "${WORK}/smoke-tar/openblas.out" \
        || die "tar OpenBLAS did not load from the package"
    grep -aFq "calling init: ${SQUASHFS}/usr/bin/../lib/libmkl_" "${WORK}/smoke-appimage/mkl.out" \
        || grep -aFq "calling init: ${SQUASHFS}/usr/lib/libmkl_" "${WORK}/smoke-appimage/mkl.out" \
        || die "AppImage MKL modules did not load from the package"
    grep -aFq "calling init: ${SQUASHFS}/usr/bin/../lib/libopenblaso.so.0" "${WORK}/smoke-appimage/openblas.out" \
        || grep -aFq "calling init: ${SQUASHFS}/usr/lib/libopenblaso.so.0" "${WORK}/smoke-appimage/openblas.out" \
        || die "AppImage OpenBLAS did not load from the package"
else
    printf 'warning: toy data not found; skipping bundled-library runtime checks\n' >&2
fi

# --- Publish ---------------------------------------------------------------

step "Publish artifacts"
mv -f "${TMP_TAR}" "${OUTPUT_DIR}/${TAR_NAME}"
mv -f "${TMP_APPIMAGE}" "${OUTPUT_DIR}/${APPIMAGE_NAME}"

printf '\nCreated:\n'
printf '  %s\n' "${OUTPUT_DIR}/${TAR_NAME}"
printf '  %s\n' "${OUTPUT_DIR}/${APPIMAGE_NAME}"
printf '\nBundled %d libraries:\n' "${#LIB_NAMES[@]}"
printf '  %s\n' "${LIB_NAMES[@]}"
sha256sum "${OUTPUT_DIR}/${TAR_NAME}" "${OUTPUT_DIR}/${APPIMAGE_NAME}"
