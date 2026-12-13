#!/usr/bin/env bash
# Run from a source checkout. Cargo locates both binaries even with a custom target directory.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
export LC_ALL=C
cargo build --quiet --release --locked --offline -p zams-cli --bin zams
exec cargo run --quiet --release --locked --offline -p zams-cli --bin zams-bench -- "$@"
