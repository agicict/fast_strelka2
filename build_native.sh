#!/usr/bin/env bash
set -euo pipefail

# Portable native build script for fast_strelka2 (Ubuntu/Debian/CentOS/RHEL Linux).
# Builds with -march=x86-64 -msse4.2 -mpopcnt (NO -march=native) + runtime SIMD dispatch.

PREFIX="${1:-/opt/fast-strelka2}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="${BUILD_DIR:-/tmp/fast_strelka2_native_build}"
JOBS="${JOBS:-$(nproc)}"

echo "[build_native] Source:  ${SCRIPT_DIR}"
echo "[build_native] Build:   ${BUILD_DIR}"
echo "[build_native] Install: ${PREFIX}"
echo "[build_native] Jobs:    ${JOBS}"

for tool in cmake g++ pkg-config python3; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "[build_native] ERROR: required tool '${tool}' not found in PATH" >&2
        exit 1
    fi
done

if ! pkg-config --exists htslib; then
    echo "[build_native] ERROR: htslib not found via pkg-config. Install htslib >= 1.15 (with libdeflate) and set PKG_CONFIG_PATH." >&2
    exit 1
fi

GENERATOR="Unix Makefiles"
if command -v ninja >/dev/null 2>&1; then
    GENERATOR="Ninja"
fi

cmake -S "${SCRIPT_DIR}" -B "${BUILD_DIR}" -G "${GENERATOR}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DFAST_STRELKA_USE_LTO=ON \
    -DFAST_STRELKA_BUILD_TESTS=ON

cmake --build "${BUILD_DIR}" -j "${JOBS}"
ctest --test-dir "${BUILD_DIR}" --output-on-failure -j "${JOBS}"
cmake --install "${BUILD_DIR}"

mkdir -p "${PREFIX}/bin" "${PREFIX}/lib" "${PREFIX}/share"
cp -a "${SCRIPT_DIR}/bin/." "${PREFIX}/bin/"
cp -a "${SCRIPT_DIR}/lib/." "${PREFIX}/lib/"
cp -a "${SCRIPT_DIR}/share/." "${PREFIX}/share/"
chmod 755 "${PREFIX}/bin/configureStrelkaGermlineWorkflow.py" \
          "${PREFIX}/bin/configureStrelkaSomaticWorkflow.py" \
          "${PREFIX}/bin/fast-strelka2"
chmod -R a+rX "${PREFIX}"

echo "[build_native] Done. Add ${PREFIX}/bin to PATH."
