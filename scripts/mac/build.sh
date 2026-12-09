#!/bin/bash

set -euo pipefail

# Every path below is relative to the repository root, so the script runs from
# there whatever the caller's directory is.
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${PROJECT_ROOT}"

APP_NAME="gcta64"
BUILD_DIR="build/Release"
INSTALL_DIR="${BUILD_DIR}/installed"
PACKAGE_DIR="${APP_NAME}-package"
ARCHIVE="build/${APP_NAME}-macos-$(uname -m).tar.gz"
EXECUTABLE_PATH="${INSTALL_DIR}/usr/bin/${APP_NAME}"

echo "[1/5] CMake 构建..."
# Match the release preset's generator: an existing build/Release configured by
# `cmake --preset release` uses Ninja, and the default Makefiles generator
# cannot reuse that directory.
cmake -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${INSTALL_DIR}/usr" \
    -G Ninja \
    -B "${BUILD_DIR}" -S .
cmake --build "${BUILD_DIR}" --target install

echo "[2/5] 准备打包目录..."
rm -rf "${PACKAGE_DIR}"
mkdir -p "${PACKAGE_DIR}/bin"
cp "${EXECUTABLE_PATH}" "${PACKAGE_DIR}/bin/${APP_NAME}"

echo "[3/5] 修复 dylib 路径..."
dylibbundler -od -b \
    -x "${PACKAGE_DIR}/bin/${APP_NAME}" \
    -d "${PACKAGE_DIR}/lib" \
    -p @executable_path/../lib \
    -s "${INSTALL_DIR}/usr/lib"

echo "[4/5] 创建运行脚本..."
cat > "${PACKAGE_DIR}/run.sh" <<EOF
#!/bin/bash
DIR=\$(cd "\$(dirname "\$0")"; pwd)
export DYLD_LIBRARY_PATH="\$DIR/lib"
"\$DIR/bin/${APP_NAME}" "\$@"
EOF

chmod +x "${PACKAGE_DIR}/run.sh"

echo "[5/5] 自检并归档..."
# The bundle is complete only when nothing outside it and the system is left
# among the executable's dependencies.
OUTSIDE="$(otool -L "${PACKAGE_DIR}/bin/${APP_NAME}" | tail -n +2 | awk '{print $1}' \
    | grep -v -E '^(@executable_path/|/usr/lib/|/System/Library/)' || true)"
if [ -n "${OUTSIDE}" ]; then
    echo "可执行文件仍依赖包外的库：" >&2
    echo "${OUTSIDE}" >&2
    exit 1
fi

# Run from another directory: the bundled libraries must be found through the
# executable's own path, not through the working directory.
SMOKE_DIR="$(mktemp -d)"
trap 'rm -rf "${SMOKE_DIR}"' EXIT
(cd "${SMOKE_DIR}" && "${PROJECT_ROOT}/${PACKAGE_DIR}/bin/${APP_NAME}" --help > /dev/null)
TOY="tests/data/gcta_legacy/toy"
if [ -f "${TOY}.bed" ]; then
    (cd "${SMOKE_DIR}" && "${PROJECT_ROOT}/${PACKAGE_DIR}/bin/${APP_NAME}" grm build \
        --bfile "${PROJECT_ROOT}/${TOY}" --out "${SMOKE_DIR}/smoke" --threads 1 > /dev/null)
    for SUFFIX in grm.bin grm.N.bin grm.id; do
        if [ ! -s "${SMOKE_DIR}/smoke.${SUFFIX}" ]; then
            echo "自检没有生成 smoke.${SUFFIX}" >&2
            exit 1
        fi
    done
fi

tar -czf "${ARCHIVE}" -C "${PROJECT_ROOT}" "${PACKAGE_DIR}"
echo "完成：${ARCHIVE}"
