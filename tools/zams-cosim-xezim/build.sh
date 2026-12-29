#!/usr/bin/env bash
# Build outside the Zams workspace. The upstream repository has no Cargo.lock.
set -euo pipefail
tools="$(cd "$(dirname "$0")" && pwd)"
pin="$tools/PIN.json"
commit=$(jq -er .commit "$pin")
version=$(jq -er .version "$pin")
src="${RUNNER_TEMP:?}/xezim-src"
checkout_pin() {
  local dir=$1 repo=$2 rev=$3
  mkdir "$dir"
  git init -q "$dir"
  git -C "$dir" fetch --depth=1 "https://github.com/aionhw/$repo.git" "$rev"
  git -C "$dir" checkout --detach FETCH_HEAD
  test "$(git -C "$dir" rev-parse HEAD)" = "$rev"
}
checkout_pin "$src" xezim "$commit"
cd "$src"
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

# Keep the patched elaborator private to this build, including its parser.
core="$RUNNER_TEMP/xezim-core"
checkout_pin "$core" xezim-core "$(jq -er '."xezim-core".commit' "$pin")"
git -C "$core" apply --index "$tools/xezim-core.patch"
git apply --index "$tools/xezim.patch"
# Keep both the flat and multidimensional memory readers on the same lexer.
git apply --index "$tools/readmem-comments.patch"
scripts/use-local-core.sh "$core"

# Suppress upstream's optional UVM checkout for its integration tests.
export XEZIM_UVM_DIR
XEZIM_UVM_DIR=$(mktemp -d "$RUNNER_TEMP/empty-uvm.XXXXXXXX")
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$src/target}"
# Upstream .cargo/config.toml sets CC=clang, AR=llvm-ar, and clang-linker.sh.
# Fall back to standard system cc/c++/ar/ranlib when llvm-ar or clang is absent.
cargo_args=()
if ! command -v llvm-ar >/dev/null 2>&1 \
  || ! command -v llvm-ranlib >/dev/null 2>&1 \
  || ! command -v clang >/dev/null 2>&1; then
  export CC=cc
  export CXX=c++
  export AR=ar
  export RANLIB=ranlib
  cargo_args+=(
    --config 'env.CC="cc"'
    --config 'env.CXX="c++"'
    --config 'env.AR="ar"'
    --config 'env.RANLIB="ranlib"'
    --config 'target.x86_64-unknown-linux-gnu.linker="cc"'
  )
fi
cargo +1.100.0 build --release --bin xezim "${cargo_args[@]}"
strip -o "$RUNNER_TEMP/zams-xezim" "$CARGO_TARGET_DIR/release/xezim"
banner=$("$RUNNER_TEMP/zams-xezim" -V)
test "${banner%%$'\n'*}" = "xezim version $version"

# Check the actual companion. Comments separate adjacent data words and
# addresses in a comment must not redirect the next write.
cd "$(mktemp -d "$RUNNER_TEMP/readmem.XXXXXXXX")"
printf '/* 00 //\n @1 ff */@0 05/* @0 0 */07 // /*\n' > trim.hex
cat > readmem.sv <<'SV'
module readmem;
  logic [7:0] trim [0:1];
  logic [7:0] matrix [0:0][0:1];
  initial begin
    $readmemh("trim.hex", trim);
    $readmemh("trim.hex", matrix);
    $display("trim = %h %h, matrix = %h %h", trim[0], trim[1], matrix[0][0], matrix[0][1]);
  end
endmodule
SV
"$RUNNER_TEMP/zams-xezim" -s readmem readmem.sv | grep -Fx 'trim = 05 07, matrix = 05 07'
