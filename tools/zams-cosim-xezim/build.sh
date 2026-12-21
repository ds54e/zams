#!/usr/bin/env bash
# Build outside the Zams workspace. The upstream repository has no Cargo.lock.
set -euo pipefail
pin="$(cd "$(dirname "$0")" && pwd)/PIN.json"
commit=$(jq -er .commit "$pin")
version=$(jq -er .version "$pin")
src="${RUNNER_TEMP:?}/xezim-src"
mkdir "$src"
git init -q "$src"
cd "$src"
git fetch --depth=1 https://github.com/aionhw/xezim.git "$commit"
git checkout --detach FETCH_HEAD
test "$(git rev-parse HEAD)" = "$commit"
python3 - "$pin" <<'PY'
import json, pathlib, sys, tomllib

pin = json.loads(pathlib.Path(sys.argv[1]).read_text())
manifest = tomllib.loads(pathlib.Path("Cargo.toml").read_text())
if pin["repository"] != "aionhw/xezim" or manifest["package"]["version"] != pin["version"]:
    sys.exit("Unexpected Xezim pin")
core = pin["xezim-core"]
for name in ("xezim-core", "sv-parser"):
    dep = manifest["dependencies"][name]
    if dep["git"] != f'https://github.com/{core["repository"]}.git' or dep["rev"] != core["commit"]:
        sys.exit(f"Unexpected {name} pin")
PY

# Suppress upstream's optional UVM checkout for its integration tests.
export XEZIM_UVM_DIR
XEZIM_UVM_DIR=$(mktemp -d "$RUNNER_TEMP/empty-uvm.XXXXXXXX")
export CARGO_TARGET_DIR="$src/target"
cargo +1.100.0 build --release --bin xezim
strip -o "$RUNNER_TEMP/zams-xezim" target/release/xezim
banner=$("$RUNNER_TEMP/zams-xezim" -V)
test "${banner%%$'\n'*}" = "xezim version $version"
