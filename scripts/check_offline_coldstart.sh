#!/usr/bin/env bash
# Strict Linux gate for the portable cold-home test. Requires a systemd user
# manager with seccomp and permission to create user and network namespaces.
set -euo pipefail

# systemd-run -E passes an empty string for an unset TMPDIR. The test
# changes directories before spawning its copy of zams, so use an absolute path.
if [[ -n ${TMPDIR:-} ]]; then
    TMPDIR=$(realpath -e -- "$TMPDIR")
else
    TMPDIR=$(mktemp -d)
    trap 'rmdir -- "$TMPDIR"' EXIT
fi
export TMPDIR

cd "$(dirname "$0")/.."
host=$(rustc -vV | sed -n 's/^host: //p')
[[ $host == *-linux-* ]] || { echo "Linux host required" >&2; exit 1; }

# Only sandbox the test and its descendants. A network namespace cuts off
# connectivity. The syscall filter also kills a lookup that tries and falls back.
# Keep the parent worker's isolated scratch root across the service boundary.
runner='systemd-run --user --pipe --wait -E TMPDIR -p SystemCallFilter=~@network-io -p LimitCORE=0 unshare -Urn --'
cargo test --offline --locked --config "target.$host.runner='$runner'" \
    -p zams-cli --test v0460_cli_native_bsim4 -- --exact offline::offline_cold_start_bsim4 |
    awk '{print} /^test result: ok\. 1 passed;/ {ran=1} END {exit !ran}'
