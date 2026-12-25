#!/bin/bash

set -euo pipefail

# Every path below is relative to the repository root, so the script runs from
# there whatever the caller's directory is.
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${PROJECT_ROOT}"

APP_NAME="gcta"
BUILD_DIR="build/Release"
INSTALL_DIR="${BUILD_DIR}/installed"
PACKAGE_DIR="${APP_NAME}-package"
ARCHIVE="build/${APP_NAME}-macos-$(uname -m).tar.gz"
EXECUTABLE_PATH="${INSTALL_DIR}/usr/bin/${APP_NAME}"

# The oldest macOS a Mach-O file loads on, as LC_BUILD_VERSION states it.
build_version() {
    vtool -show-build "$1" | awk '$1 == "minos" { print $2 }'
}

# Succeeds when the dotted version $1 is not newer than $2.
version_at_most() {
    awk -v left="$1" -v right="$2" 'BEGIN {
        split(left, left_parts, "."); split(right, right_parts, ".")
        for (i = 1; i <= 3; i++) {
            if ((left_parts[i] + 0) < (right_parts[i] + 0)) exit 0
            if ((left_parts[i] + 0) > (right_parts[i] + 0)) exit 1
        }
        exit 0
    }'
}

echo "[1/5] CMake 构建..."
# The release preset leaves the build directory as the developer configured
# it: the install prefix is passed at install time, so a package build never
# writes its own prefix into the cache of the day-to-day build.
cmake --preset release
cmake --build "${BUILD_DIR}" --target "${APP_NAME}"
cmake --install "${BUILD_DIR}" --prefix "${INSTALL_DIR}/usr"

echo "[2/5] 准备打包目录..."
# The package is assembled in a staging directory, under its final name, and
# takes the place of gcta-package/ only after every check has passed: a
# refused run used to leave the new package directory next to the previous
# archive, so the old archive could pass for the new package.
STAGE_ROOT="$(mktemp -d "${PROJECT_ROOT}/build/${PACKAGE_DIR}.XXXXXX")"
STAGE_DIR="${STAGE_ROOT}/${PACKAGE_DIR}"
STAGE_ARCHIVE="${STAGE_ROOT}/${ARCHIVE##*/}"
PUBLISHED=""
cleanup() {
    status=$?
    rm -rf "${STAGE_ROOT}"
    if [ "${status}" -ne 0 ] && [ -z "${PUBLISHED}" ]; then
        echo "${PACKAGE_DIR}/ 和 ${ARCHIVE} 没有改动，仍是本次运行之前的内容。" >&2
    fi
}
trap cleanup EXIT
mkdir -p "${STAGE_DIR}"
cp "${EXECUTABLE_PATH}" "${STAGE_DIR}/${APP_NAME}"

echo "[3/5] 修复 dylib 路径并重签..."
# The package is flat: the executable and every bundled library sit in the
# same directory, and @executable_path finds them without a launcher script.
# Do not use -od here: it erases the destination, including the executable.
dylibbundler -b \
    -x "${STAGE_DIR}/${APP_NAME}" \
    -d "${STAGE_DIR}" \
    -p @executable_path \
    -s "${INSTALL_DIR}/usr/lib"

# Rewriting Mach-O load commands invalidates the existing ad-hoc signature,
# which causes dyld to kill the process on Apple Silicon; re-sign and verify
# every Mach-O file inside the package.
while IFS= read -r LIBRARY; do
    codesign --force --sign - "${LIBRARY}"
    codesign --verify --strict "${LIBRARY}"
done < <(find "${STAGE_DIR}" -name '*.dylib' | sort)
codesign --force --sign - "${STAGE_DIR}/${APP_NAME}"
codesign --verify --strict "${STAGE_DIR}/${APP_NAME}"

echo "[4/5] 检查 macOS 版本下限..."
# The deployment target in CMakeLists.txt is the oldest macOS the executable
# supports. A bundled library built for a newer system may not load there, and
# the linker only warns about it, so such a package is not archived.
# GCTA_PACKAGE_MIN_MACOS states a higher floor when the libraries cannot be
# rebuilt for the executable's own one.
EXECUTABLE_MIN_MACOS="$(build_version "${STAGE_DIR}/${APP_NAME}")"
if [ -z "${EXECUTABLE_MIN_MACOS}" ]; then
    echo "无法读取 ${APP_NAME} 的构建版本" >&2
    exit 1
fi
MIN_MACOS="${GCTA_PACKAGE_MIN_MACOS:-${EXECUTABLE_MIN_MACOS}}"
TOO_NEW=""
while IFS= read -r LIBRARY; do
    LIBRARY_MIN_MACOS="$(build_version "${LIBRARY}")"
    if [ -z "${LIBRARY_MIN_MACOS}" ]; then
        echo "无法读取 ${LIBRARY#"${STAGE_ROOT}/"} 的构建版本" >&2
        exit 1
    fi
    if ! version_at_most "${LIBRARY_MIN_MACOS}" "${MIN_MACOS}"; then
        TOO_NEW="${TOO_NEW}
  ${LIBRARY#"${STAGE_ROOT}/"}（要求 macOS ${LIBRARY_MIN_MACOS}）"
    fi
done < <(find "${STAGE_DIR}" -name '*.dylib' | sort)
if [ -n "${TOO_NEW}" ]; then
    echo "以下打包库要求的 macOS 比下限 ${MIN_MACOS} 更新，在更旧的系统上可能无法加载：${TOO_NEW}" >&2
    echo "请在 macOS ${MIN_MACOS} 上打包，或按该部署目标重新构建这些库；确实要提高下限时设置 GCTA_PACKAGE_MIN_MACOS。" >&2
    exit 1
fi

echo "[5/5] 自检并归档..."
# The package is complete only when nothing outside it and the system is left
# among the executable's dependencies.
OUTSIDE="$(otool -L "${STAGE_DIR}/${APP_NAME}" | tail -n +2 | awk '{print $1}' \
    | grep -v -E '^(@executable_path/|/usr/lib/|/System/Library/)' || true)"
if [ -n "${OUTSIDE}" ]; then
    echo "可执行文件仍依赖包外的库：" >&2
    echo "${OUTSIDE}" >&2
    exit 1
fi

# Run from another directory: the bundled libraries must be found through the
# executable's own path, not through the working directory.
SMOKE_DIR="${STAGE_ROOT}/smoke"
mkdir "${SMOKE_DIR}"
(cd "${SMOKE_DIR}" && "${STAGE_DIR}/${APP_NAME}" --help > /dev/null)
TOY="tests/data/gcta_legacy/toy"
if [ -f "${TOY}.bed" ]; then
    (cd "${SMOKE_DIR}" && "${STAGE_DIR}/${APP_NAME}" grm build \
        --bfile "${PROJECT_ROOT}/${TOY}" --out "${SMOKE_DIR}/smoke" --threads 1 > /dev/null)
    for SUFFIX in grm.bin grm.N.bin grm.id; do
        if [ ! -s "${SMOKE_DIR}/smoke.${SUFFIX}" ]; then
            echo "自检没有生成 smoke.${SUFFIX}" >&2
            exit 1
        fi
    done
fi

# COPYFILE_DISABLE keeps macOS tar from adding AppleDouble ._* entries for the
# extended attributes of the packaged files. The archive is created in the
# staging directory, so a failing tar cannot damage the previous one.
COPYFILE_DISABLE=1 tar -czf "${STAGE_ARCHIVE}" -C "${STAGE_ROOT}" "${PACKAGE_DIR}"

# Publishing replaces the previous archive and package directory with the
# staged ones; from here on cleanup() can no longer report that nothing changed.
PUBLISHED=1
mv "${STAGE_ARCHIVE}" "${ARCHIVE}"
rm -rf "${PACKAGE_DIR}"
mv "${STAGE_DIR}" "${PACKAGE_DIR}"
echo "完成：${ARCHIVE}"
