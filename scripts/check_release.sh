#!/usr/bin/env bash
# Run from a checkout with a populated Cargo cache and the pinned OSDI bundle.
set -euo pipefail
cd "$(dirname "$0")/.."

version=0.4.0
bundle=${ZAMS_OSDI_DIR:-third_party/osdi}
if [[ ! -d "$bundle" ]]; then
  echo "Missing release bundle directory: $bundle. Set ZAMS_OSDI_DIR to a complete release bundle." >&2
  exit 1
fi
bundle=$(cd "$bundle" && pwd)

# The live workflow and corpus also need fixtures that setup does not generate.
missing=0
for input in decks/ihp_sg13g2_lv_flat.mod \
             oracle/decks/psp103_inv_tran_0p5ps.sp \
             oracle/models/ihp_sg13g2_lv_flat_tt.mod; do
  if [[ ! -f "$bundle/$input" || ! -s "$bundle/$input" ]]; then
    echo "MISSING: $bundle/$input" >&2
    missing=1
  fi
done
ZAMS_OSDI_DIR="$bundle" ./scripts/setup_osdi_toolchain.sh --check-only || missing=1
if (( missing )); then
  echo "Incomplete release bundle. Set ZAMS_OSDI_DIR to a verified toolchain with the flattened SG13G2 model and oracle fixtures." >&2
  exit 1
fi

# Keep the ordinary workspace run independent of the live model bundle.
unset ZAMS_OSDI_DIR
cargo metadata --offline --locked --format-version 1 --no-deps |
  python3 -c '
import json, sys
data = json.load(sys.stdin)
for package in data["packages"]:
    if package["id"] in data["workspace_members"] and package["version"] != sys.argv[1]:
        sys.exit("Release version mismatch in {}".format(package["name"]))
' "$version"

cargo fmt --all -- --check
cargo clippy --offline --locked --workspace --all-targets -- -D warnings
cargo test --offline --locked --workspace
cargo build --offline --locked --workspace --release
actual=$(cargo run --offline --locked --quiet --release -p zams-cli --bin zams -- --version)
if [[ "$actual" != "zams $version" ]]; then
  echo "Release CLI version mismatch ($actual)" >&2
  exit 1
fi

export ZAMS_OSDI_DIR="$bundle"
cargo test --offline --locked --release -p zams-cli \
  --test workflow --test silicon_corpus -- --ignored --test-threads=2
cargo test --offline --locked --release -p zams-cli --test pdk_certification -- --test-threads=2
./scripts/zams-bench.sh --verify

echo "v$version release gate passed"
