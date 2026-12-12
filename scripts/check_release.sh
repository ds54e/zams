#!/usr/bin/env bash
# Run from a checkout with a populated Cargo cache and the pinned OSDI bundle.
set -euo pipefail
cd "$(dirname "$0")/.."

version=0.2.0
bundle=$(cd "${ZAMS_OSDI_DIR:-third_party/osdi}" && pwd)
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
actual=$(cargo run --offline --locked --quiet --release -p zams-cli -- --version)
if [[ "$actual" != "zams $version" ]]; then
  echo "Release CLI version mismatch ($actual)" >&2
  exit 1
fi

export ZAMS_OSDI_DIR="$bundle"
./scripts/setup_osdi_toolchain.sh --check-only
cargo test --offline --locked --release -p zams-cli \
  --test workflow --test silicon_corpus -- --ignored --test-threads=2

echo "v$version release gate passed"
