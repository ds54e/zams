#!/usr/bin/env bash
# Reproducible fetch, build, and SHA-256 verification script for the external
# OSDI 0.4 + ngspice-47 + IHP Open-PDK SG13G2 (PSP103) toolchain bundle.
#
# Usage:
#   ./scripts/setup_osdi_toolchain.sh              # Fetch, build, and verify
#   ./scripts/setup_osdi_toolchain.sh --check-only # Verify existing bundle only
#
# Environment:
#   ZAMS_OSDI_DIR        Target bundle root (default: <repo>/third_party/osdi)
#   JOBS                 Parallel build jobs for ngspice (default: nproc or 2)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
OSDI_DIR="${ZAMS_OSDI_DIR:-${REPO_ROOT}/third_party/osdi}"
JOBS="${JOBS:-$(nproc 2>/dev/null || echo 2)}"

# Pinned upstream versions & commits (see docs/phase1_toolchain_manifest.md)
OPENVAF_VERSION="v24.0.2mob"
OPENVAF_ARCHIVE="openvaf-r-${OPENVAF_VERSION}-linux-x86_64.tar.gz"
OPENVAF_URL="https://github.com/OpenVAF/OpenVAF-Reloaded/releases/download/${OPENVAF_VERSION}/${OPENVAF_ARCHIVE}"
NGSPICE_VERSION="47"
NGSPICE_URL="https://sourceforge.net/projects/ngspice/files/ng-spice-rework/${NGSPICE_VERSION}/ngspice-${NGSPICE_VERSION}.tar.gz/download"
IHP_PDK_REPO="https://github.com/IHP-GmbH/IHP-Open-PDK.git"
IHP_PDK_COMMIT="e73adb4045731ddec21634146d536380057f6a26"

CHECK_ONLY=0
for arg in "$@"; do
  case "$arg" in
    --check-only) CHECK_ONLY=1 ;;
    -h|--help)
      sed -n '2,12p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown option: $arg" >&2
      exit 2
      ;;
  esac
done

verify_input() {
  local file="$1" sum
  sum=$(awk -v file="$file" '$2 == file {print $1}' "${SCRIPT_DIR}/osdi-inputs.sha256")
  [[ "$sum" =~ ^[0-9a-f]{64}$ ]]
  (cd "${OSDI_DIR}" && printf '%s  %s\n' "$sum" "$file" | sha256sum -c -)
}

verify_bundle() {
  local root="$1"
  local failed=0

  echo "=== Verifying OSDI toolchain bundle at: ${root} ==="
  for req in \
    "bin/openvaf-r" \
    "local/bin/ngspice" \
    "osdi/psp103.osdi" \
    "osdi/psp103_nqs.osdi" \
    "osdi.h"; do
    if [[ ! -e "${root}/${req}" ]]; then
      echo "MISSING: ${root}/${req}" >&2
      failed=1
    fi
  done

  (cd "${root}" && sha256sum --quiet -c "${SCRIPT_DIR}/osdi-inputs.sha256") || failed=1

  if [[ -f "${root}/oracle/oracle.sha256" ]]; then
    echo "--- Checking oracle/oracle.sha256 ---"
    (cd "${root}/oracle" && sha256sum -c oracle.sha256 --quiet) || failed=1
    echo "PASS: oracle/oracle.sha256 ($(wc -l < "${root}/oracle/oracle.sha256") files)"
  fi

  if [[ -f "${root}/oracle/kt5/kt5.sha256" ]]; then
    echo "--- Checking oracle/kt5/kt5.sha256 ---"
    (cd "${root}/oracle/kt5" && sha256sum -c kt5.sha256 --quiet) || failed=1
    echo "PASS: oracle/kt5/kt5.sha256 ($(wc -l < "${root}/oracle/kt5/kt5.sha256") files)"
  fi

  if [[ "$failed" -ne 0 ]]; then
    echo "FAIL: OSDI toolchain bundle verification failed." >&2
    exit 1
  fi

  echo "=== OSDI toolchain bundle verified cleanly ==="
  "${root}/bin/openvaf-r" --version || true
  "${root}/local/bin/ngspice" --version | head -n 2 || true
}

if [[ "$CHECK_ONLY" -eq 1 ]]; then
  verify_bundle "${OSDI_DIR}"
  exit 0
fi

mkdir -p "${OSDI_DIR}"/{bin,tarballs,osdi,local,ihp_sg13g2}

echo "=== [1/4] Fetching OpenVAF-Reloaded ${OPENVAF_VERSION} ==="
if [[ ! -x "${OSDI_DIR}/bin/openvaf-r" ]]; then
  curl -fL "${OPENVAF_URL}" -o "${OSDI_DIR}/tarballs/${OPENVAF_ARCHIVE}"
  verify_input "tarballs/${OPENVAF_ARCHIVE}"
  OVAF_TMP="$(mktemp -d)"
  tar -xzf "${OSDI_DIR}/tarballs/${OPENVAF_ARCHIVE}" -C "${OVAF_TMP}"
  OVAF_BIN="$(find "${OVAF_TMP}" -type f -name 'openvaf-r' | head -n 1)"
  cp -a "${OVAF_BIN}" "${OSDI_DIR}/bin/openvaf-r"
  chmod +x "${OSDI_DIR}/bin/openvaf-r"
  rm -rf "${OVAF_TMP}"
fi
if [[ ! -f "${OSDI_DIR}/osdi.h" ]] && [[ -f "${REPO_ROOT}/crates/zams-osdi/tests/osdi_mock/osdi_0_4.h" ]]; then
  cp -a "${REPO_ROOT}/crates/zams-osdi/tests/osdi_mock/osdi_0_4.h" "${OSDI_DIR}/osdi.h"
fi

echo "=== [2/4] Fetching and building ngspice-${NGSPICE_VERSION} (OSDI 0.4 + KLU + XSPICE) ==="
if [[ ! -x "${OSDI_DIR}/local/bin/ngspice" ]]; then
  curl -fL "${NGSPICE_URL}" -o "${OSDI_DIR}/tarballs/ngspice-${NGSPICE_VERSION}.tar.gz"
  verify_input "tarballs/ngspice-${NGSPICE_VERSION}.tar.gz"
  BUILD_TMP="$(mktemp -d)"
  trap 'rm -rf "${BUILD_TMP}"' EXIT
  tar -xzf "${OSDI_DIR}/tarballs/ngspice-${NGSPICE_VERSION}.tar.gz" -C "${BUILD_TMP}"
  (
    cd "${BUILD_TMP}/ngspice-${NGSPICE_VERSION}"
    ./configure \
      --prefix="${OSDI_DIR}/local" \
      --without-x \
      --enable-osdi \
      --enable-klu \
      --enable-xspice \
      --with-readline=yes \
      --disable-debug \
      --disable-openmp \
      CFLAGS="-O2"
    make -j"${JOBS}"
    make install
  )
  ln -sf "${OSDI_DIR}/local/bin/ngspice" "${OSDI_DIR}/bin/ngspice"
fi

echo "=== [3/4] Fetching IHP Open-PDK SG13G2 @ ${IHP_PDK_COMMIT} ==="
if [[ ! -d "${OSDI_DIR}/ihp_sg13g2/psp103" ]]; then
  PDK_TMP="$(mktemp -d)"
  git clone --filter=blob:none --no-checkout "${IHP_PDK_REPO}" "${PDK_TMP}"
  (
    cd "${PDK_TMP}"
    git sparse-checkout init --cone
    git sparse-checkout set ihp-sg13g2/libs.tech/verilog-a/psp103 ihp-sg13g2/libs.tech/ngspice/models
    git checkout "${IHP_PDK_COMMIT}"
  )
  cp -a "${PDK_TMP}/ihp-sg13g2/libs.tech/verilog-a/psp103" "${OSDI_DIR}/ihp_sg13g2/psp103"
  cp -a "${PDK_TMP}/ihp-sg13g2/libs.tech/ngspice/models" "${OSDI_DIR}/ihp_sg13g2/models"
  cp -a "${PDK_TMP}/LICENSE" "${OSDI_DIR}/ihp_sg13g2/LICENSE"
  rm -rf "${PDK_TMP}"
fi

(cd "${OSDI_DIR}" && sha256sum --quiet -c "${SCRIPT_DIR}/osdi-inputs.sha256")

echo "=== [4/4] Compiling PSP103 OSDI 0.4 binaries ==="
"${OSDI_DIR}/bin/openvaf-r" --target_cpu generic \
  -o "${OSDI_DIR}/osdi/psp103.osdi" \
  "${OSDI_DIR}/ihp_sg13g2/psp103/psp103.va"
"${OSDI_DIR}/bin/openvaf-r" --target_cpu generic \
  -o "${OSDI_DIR}/osdi/psp103_nqs.osdi" \
  "${OSDI_DIR}/ihp_sg13g2/psp103/psp103_nqs.va"

verify_bundle "${OSDI_DIR}"
