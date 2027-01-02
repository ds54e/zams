#!/usr/bin/env bash
# Run from a checkout with a populated Cargo cache and the pinned OSDI bundle.
# For separate dev and release builds under the selected Cargo target, use
# RUSTC_WRAPPER="" CARGO_INCREMENTAL=0 ZAMS_PARALLEL_T3=1 ./scripts/check_release.sh
set -euo pipefail
unset CDPATH
if [[ -n ${CARGO_TARGET_DIR:-} && $CARGO_TARGET_DIR != /* ]]; then
  export CARGO_TARGET_DIR="$PWD/$CARGO_TARGET_DIR"
fi

version=0.83.0

# The public export checks the same pinned version without a live bundle.
release_target() {
  cargo metadata --offline --locked --format-version 1 --no-deps |
    python3 -c '
import json, os, sys
try:
    data = json.load(sys.stdin)
    members = data["workspace_members"]
    packages = data["packages"]
    target = data["target_directory"]
    if not isinstance(members, list) or not members or not isinstance(packages, list):
        raise ValueError("expected workspace members and packages")
    if not all(isinstance(i, str) and i for i in members) or len(set(members)) != len(members):
        raise ValueError("invalid workspace member IDs")
    by_id = {p["id"]: p for p in packages}
    if len(by_id) != len(packages):
        raise ValueError("duplicate package ID")
    names = set()
    for member in members:
        package = by_id[member]
        name = package["name"]
        if not isinstance(name, str) or not name or name in names:
            raise ValueError("invalid workspace package name")
        names.add(name)
        if package["version"] != sys.argv[1]:
            sys.exit(f"Release version mismatch in {name} (expected {sys.argv[1]})")
    if "zams-cli" not in names:
        raise ValueError("missing zams-cli workspace member")
    if not isinstance(target, str) or not os.path.isabs(target) or any(c in target for c in "\0\r\n"):
        raise ValueError("invalid target_directory")
    requested = os.environ.get("CARGO_TARGET_DIR")
    if requested and os.path.realpath(target) != os.path.realpath(requested):
        raise ValueError("target_directory differs from CARGO_TARGET_DIR")
except (KeyError, TypeError, ValueError) as error:
    sys.exit(f"Invalid Cargo metadata: {error}")
print(target)
' "$version"
}

if [[ $# == 2 && $1 == --metadata-only ]]; then
  cd -- "$2"
  message=$(git log -1 --format=%B)
  closing='(fix(es|ed)?|close[sd]?|resolve[sd]?)'
  issue='(([[:alnum:]_.-]+/[[:alnum:]_.-]+)?#[0-9]+|https://github\.com/[^[:space:]]+/issues/[0-9]+)'
  if grep -Eiq "(^|[^[:alnum:]_])${closing}[[:space:]:]+${issue}" <<< "$message"; then
    echo "Export commit must not close issues automatically" >&2
    exit 1
  fi
  # Compare all assignments so an obsolete pin cannot hide a later override.
  if [[ $(grep -E '^[[:blank:]]*version=' scripts/check_release.sh) != "version=$version" ]]; then
    echo "Release version mismatch in exported scripts/check_release.sh (expected $version)" >&2
    exit 1
  fi
  release_target
  exit 0
elif (( $# )); then
  echo "Usage: scripts/check_release.sh [--metadata-only CHECKOUT]" >&2
  exit 2
fi

# Rule B is opt-in. Keep the metadata-only and ordinary sequential paths intact.
parallel=${ZAMS_PARALLEL_T3:-0}
case "$parallel" in
  0) ;;
  1)
    if [[ ${CARGO_INCREMENTAL:-} != 0 || -n ${RUSTC_WRAPPER:-} ]]; then
      echo "Parallel T3 requires CARGO_INCREMENTAL=0 and RUSTC_WRAPPER unset or empty" >&2
      exit 2
    fi
    # An empty override also disables build.rustc-wrapper in Cargo config.
    export RUSTC_WRAPPER=""
    unset ZAMS_BIN
    ;;
  *) echo "ZAMS_PARALLEL_T3 must be 0 or 1" >&2; exit 2 ;;
esac

cd "$(dirname "$0")/.."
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
unset ZAMS_OSDI_DIR XEZIM_AMS_OSDI_DIR
target_dir=$(release_target)

dev_checks() {
  cargo fmt --all -- --check
  if (( parallel )); then
    ZAMS_BIN="" ./scripts/check_docs.sh
  else
    ./scripts/check_docs.sh
  fi

  local cli_features core=tools/zams-cosim-runner-core/Cargo.toml
  CARGO_NET_OFFLINE=true cargo fmt --manifest-path "$core" --all -- --check
  cargo clippy --offline --locked --manifest-path "$core" --workspace --all-targets -- -D warnings
  cargo test --offline --locked --manifest-path "$core" --workspace

  cargo clippy --offline --locked --workspace --all-targets -- -D warnings
  RUST_TEST_THREADS="${RUST_TEST_THREADS:-4}" cargo test --offline --locked --workspace

  # Keep test support and research solvers out of the default CLI.
  cli_features=$(cargo tree --offline --locked -e features -p zams-cli --format '{f}')
  if [[ $cli_features == *test-support* ]]; then
    echo "The shipped zams-cli graph must not enable test-support" >&2
    exit 1
  fi
  if [[ $cli_features == *legacy-islands* ]]; then
    echo "The default zams-cli build must not enable legacy-islands" >&2
    exit 1
  fi
  RUST_TEST_THREADS="${RUST_TEST_THREADS:-4}" cargo test --offline --locked -p zams-solve --features legacy-islands
}

release_sha256() {
  local digest
  if [[ ! -f $ZAMS_BIN || ! -x $ZAMS_BIN || $(realpath -- "$ZAMS_BIN") != "$ZAMS_BIN" ]]; then
    echo "Missing or redirected release executable: $ZAMS_BIN" >&2
    return 1
  fi
  digest=$(sha256sum < "$ZAMS_BIN") || return 1
  if [[ ! $digest =~ ^([[:xdigit:]]{64})[[:space:]]+-$ ]]; then
    echo "Invalid SHA-256 for $ZAMS_BIN" >&2
    return 1
  fi
  printf '%s\n' "${BASH_REMATCH[1]}"
}

# Check even failed commands. Stop before another check can use a replaced CLI.
post_check() {
  local rc=0 actual
  "$@" || rc=$?
  if (( parallel )); then
    actual=$(release_sha256)
    if [[ $actual != "$release_sha" ]]; then
      echo "Release SHA-256 changed during verification: $release_sha -> $actual" >&2
      return 1
    fi
  fi
  return "$rc"
}

stop_t3_jobs() {
  trap '' INT TERM
  # Snapshot the active groups, including a job interrupted before storing $!.
  local pgid groups
  groups=$(jobs -p)
  for pgid in $groups; do
    kill -TERM -- "-$pgid" 2>/dev/null || true
  done
  for pgid in $groups; do
    wait "$pgid" || true
  done
}

if (( parallel )); then
  # Use disjoint children of the selected Cargo target, including custom slots.
  mkdir -p "$target_dir"
  target_dir=$(cd "$target_dir" && pwd -P)
  TARGET_T3_REL="$target_dir/target-t3-rel"
  TARGET_T3_DEV="$target_dir/target-t3-dev"
  if [[ -L $TARGET_T3_REL || -L $TARGET_T3_DEV || $TARGET_T3_REL -ef $TARGET_T3_DEV ]]; then
    echo "Parallel T3 requires distinct target directories" >&2
    exit 1
  fi

  # Give each job its own process group so cleanup reaches Cargo and rustc
  # even when the dev shell is waiting for a foreground command.
  trap stop_t3_jobs EXIT
  trap 'exit 130' INT
  trap 'exit 143' TERM
  set -m
  # Override any shared build.build-dir as well as Cargo's final output path.
  CARGO_TARGET_DIR="$TARGET_T3_REL" CARGO_BUILD_BUILD_DIR="$TARGET_T3_REL" \
    cargo build --offline --locked --workspace --release </dev/null &
  rel_pid=$!
  (
    export CARGO_TARGET_DIR="$TARGET_T3_DEV" CARGO_BUILD_BUILD_DIR="$TARGET_T3_DEV"
    dev_checks
  ) </dev/null &
  dev_pid=$!
  set +m

  # Reap both jobs even when the first fails under errexit.
  rel_rc=0 dev_rc=0
  wait "$rel_pid" || rel_rc=$?
  wait "$dev_pid" || dev_rc=$?
  trap - INT TERM EXIT
  if (( rel_rc || dev_rc )); then
    echo "Parallel T3 failed (release=$rel_rc dev=$dev_rc)" >&2
    exit "$((rel_rc ? rel_rc : dev_rc))"
  fi

  export CARGO_TARGET_DIR="$TARGET_T3_REL" CARGO_BUILD_BUILD_DIR="$TARGET_T3_REL"
  # Keep the frozen override local to this shell and the live docs check.
  readonly ZAMS_BIN="$TARGET_T3_REL/release/zams"
  REL_BIN=$ZAMS_BIN
  release_sha=$(release_sha256)
  readonly release_sha
  echo "T3 release SHA-256 at barrier: $release_sha  $REL_BIN"
else
  dev_checks
  cargo build --offline --locked --workspace --release
  REL_BIN="$target_dir/release/zams"
fi

# Compare the complete byte stream. Command substitution strips trailing newlines.
post_check python3 - "$REL_BIN" "$version" <<'PY'
import subprocess, sys
try:
    result = subprocess.run([sys.argv[1], "--version"], capture_output=True)
except OSError as error:
    sys.exit(f"Cannot run release CLI: {error}")
if result.returncode or result.stderr or result.stdout != f"zams {sys.argv[2]}\n".encode():
    sys.exit(f"Release CLI version mismatch (exit {result.returncode}, "
             f"stdout {result.stdout!r}, stderr {result.stderr!r})")
PY

if (( parallel )); then
  post_check env ZAMS_BIN="$ZAMS_BIN" ./scripts/check_docs.sh
fi

export ZAMS_OSDI_DIR="$bundle"
post_check cargo test --offline --locked --release -p zams-cli --test workflow -- --ignored --test-threads=2
post_check cargo test --offline --locked --release -p zams-cli --test g_inv_1 issue_2346_rf_transmission_gate -- --exact
# The silicon corpus and certification tests share the consolidated PDK target.
post_check cargo test --offline --locked --release -p zams-cli --test suite_l6_pdk silicon_corpus:: -- --ignored --test-threads=2
post_check cargo test --offline --locked --release -p zams-cli --test suite_l6_pdk pdk_certification:: -- --test-threads=4
post_check ./scripts/zams-bench.sh --verify

if (( parallel )); then
  echo "T3 release SHA-256 verified: $release_sha  $ZAMS_BIN"
fi

echo "v$version release gate passed"
