#!/usr/bin/env bash
# Reproducible fetch, build, and SHA-256 verification script for the external
# OSDI 0.4 + ngspice-47 + IHP SG13G2 (PSP103) + Berkeley BSIM4 bundle.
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

# Pinned upstream versions & commits (see docs/provenance.md)
OPENVAF_VERSION="v24.0.2mob"
OPENVAF_ARCHIVE="openvaf-r-${OPENVAF_VERSION}-linux-x86_64.tar.gz"
OPENVAF_URL="https://github.com/OpenVAF/OpenVAF-Reloaded/releases/download/${OPENVAF_VERSION}/${OPENVAF_ARCHIVE}"
NGSPICE_VERSION="47"
NGSPICE_ARCHIVE="ngspice-${NGSPICE_VERSION}.tar.gz"
NGSPICE_URL="https://sourceforge.net/projects/ngspice/files/ng-spice-rework/${NGSPICE_VERSION}/${NGSPICE_ARCHIVE}/download"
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

fetch_archive() {
  local file="tarballs/$1" url="$2" sum
  if [[ ! -f "${OSDI_DIR}/${file}" ]]; then
    curl -fL --remove-on-error "$url" -o "${OSDI_DIR}/${file}"
  fi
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
    "osdi/bsim4_ecl.osdi" \
    "osdi.h"; do
    if [[ ! -f "${root}/${req}" || ! -s "${root}/${req}" ]]; then
      echo "MISSING: ${root}/${req}" >&2
      failed=1
    elif [[ "$req" == *bin/* && ! -x "${root}/${req}" ]]; then
      echo "NOT EXECUTABLE: ${root}/${req}" >&2
      failed=1
    fi
  done

  (cd "${root}" && sha256sum --quiet -c "${SCRIPT_DIR}/osdi-inputs.sha256") || failed=1

  # Apply the archive policy to existing bundles as well as fresh builds.
  if [[ "$(uname -s)" == Linux ]]; then
    python3 "${REPO_ROOT}/crates/zams-osdi/pdk/check_osdi_isa.py" --march "$march" \
      --bsim4 "${root}/osdi/bsim4_ecl.osdi" \
      "${root}/osdi/psp103.osdi" "${root}/osdi/psp103_nqs.osdi" || failed=1
  fi

  for manifest in oracle/oracle.sha256 oracle/kt5/kt5.sha256; do
    if [[ -f "${root}/${manifest}" ]]; then
      echo "--- Checking ${manifest} ---"
      if (cd "${root}/${manifest%/*}" && sha256sum -c "${manifest##*/}" --quiet); then
        echo "PASS: ${manifest} ($(wc -l < "${root}/${manifest}") files)"
      else
        failed=1
      fi
    fi
  done

  if [[ "$failed" -ne 0 ]]; then
    echo "FAIL: OSDI toolchain bundle verification failed." >&2
    exit 1
  fi

  echo "=== OSDI toolchain bundle verified cleanly ==="
  "${root}/bin/openvaf-r" --version || true
  "${root}/local/bin/ngspice" --version | head -n 2 || true
}

case "$(uname -m)" in
  x86_64|amd64) march=x86-64 ;;
  aarch64|arm64) march=armv8-a ;;
  *) echo "Unsupported OSDI bundle architecture: $(uname -m)" >&2; exit 1 ;;
esac

if [[ "$CHECK_ONLY" -eq 1 ]]; then
  verify_bundle "${OSDI_DIR}"
  exit 0
fi

mkdir -p "${OSDI_DIR}"/{bin,tarballs,osdi,local,ihp_sg13g2}

echo "=== [1/4] Fetching OpenVAF-Reloaded ${OPENVAF_VERSION} ==="
fetch_archive "${OPENVAF_ARCHIVE}" "${OPENVAF_URL}"
if [[ ! -x "${OSDI_DIR}/bin/openvaf-r" ]]; then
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
fetch_archive "${NGSPICE_ARCHIVE}" "${NGSPICE_URL}"
if [[ ! -x "${OSDI_DIR}/local/bin/ngspice" ]]; then
  BUILD_TMP="$(mktemp -d)"
  trap 'rm -rf "${BUILD_TMP}"' EXIT
  tar -xzf "${OSDI_DIR}/tarballs/${NGSPICE_ARCHIVE}" -C "${BUILD_TMP}"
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

echo "=== [4/4] Compiling PSP103 and Berkeley BSIM4 OSDI binaries ==="
"${OSDI_DIR}/bin/openvaf-r" --target_cpu generic \
  -o "${OSDI_DIR}/osdi/psp103.osdi" \
  "${OSDI_DIR}/ihp_sg13g2/psp103/psp103.va"
"${OSDI_DIR}/bin/openvaf-r" --target_cpu generic \
  -o "${OSDI_DIR}/osdi/psp103_nqs.osdi" \
  "${OSDI_DIR}/ihp_sg13g2/psp103/psp103_nqs.va"
python3 "${REPO_ROOT}/crates/zams-osdi/pdk/prepare_bsim4_ecl.py" \
  --march "$march" "${OSDI_DIR}" "${OSDI_DIR}/osdi/bsim4_ecl.osdi"

# Record checksums only for outputs freshly built from the pinned inputs.
for model in psp103 psp103_nqs bsim4_ecl; do
  library="${OSDI_DIR}/osdi/${model}.osdi"
  sha256sum < "${library}" | cut -d ' ' -f 1 > "${library}.sha256"
done

verify_bundle "${OSDI_DIR}"
