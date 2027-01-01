#!/usr/bin/env bash
# Run the CLI's probe directly on the stripped or unpacked companion.
set -euo pipefail
tools="$(cd "$(dirname "$0")" && pwd)"
result=$("$1" --no-cache -s zams_rtl_probe "$tools/../../crates/zams-cli/src/digital/xezim_probe.sv")
printf '%s\n' "$result"
test "$(grep '^zams-rtl ' <<< "$result")" = 'zams-rtl fc 08 04 f0'
