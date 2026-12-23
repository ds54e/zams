#!/usr/bin/env bash
# The PDK suite is mandatory here even on machines without a local bundle.
set -euo pipefail
cd "$(dirname "$0")/.."
: "${ZAMS_OSDI_DIR:?set ZAMS_OSDI_DIR to the PSP103 and ngspice-47 bundle}"
: "${XEZIM_BIN:?set XEZIM_BIN to the Xezim executable}"
test -s "$ZAMS_OSDI_DIR/osdi/psp103.osdi"
test -s "$ZAMS_OSDI_DIR/decks/ihp_sg13g2_lv_flat.mod"
test -x "$XEZIM_BIN"
cargo test --offline --locked -p zams-cli --test v033_eenet_svrnm
cargo test --offline --locked -p zams-cli --test cosim psp103::psp103_ -- --ignored
