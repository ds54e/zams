#!/usr/bin/env bash
# Linux C99 consumer and exact dynamic symbol set.
set -euo pipefail
cd "$(dirname "$0")/.."
lib=${ZAMS_LIB:?Set ZAMS_LIB to the absolute path of libzams.so}
work=$(mktemp -d "${TMPDIR:-/tmp}/zw.XXXXXXXXXX")
export TMPDIR="$work" CLAUDE_CODE_TMPDIR="$work"
trap 'rm -f -- "${work:?}/smoke" "$work/analyses" "$work/rf_pool" "$work/op_sens" && rmdir -- "$work"' EXIT

for test in smoke analyses rf_pool op_sens; do
    cc -std=c99 -Wall -Wextra -Werror -pedantic -Iinclude "tests/$test.c" \
        "$lib" -Wl,-rpath,"$(dirname "$lib")" -o "$work/$test"
    "$work/$test"
done

python3 - "$lib" <<'PY'
import pathlib
import re
import subprocess
import sys

header = pathlib.Path("include/zams.h").read_text()
expected = set(re.findall(r"\b(zams_\w+)\s*\(", header))
if "zams_session_op_sens" not in expected:
    sys.exit("missing ABI 2 OP sensitivity declaration")
symbols = subprocess.check_output(
    ["nm", "-D", "--defined-only", sys.argv[1]], text=True
)
actual = {line.split()[-1] for line in symbols.splitlines() if line.strip()}
if not expected or actual != expected:
    sys.exit(f"missing exports {expected - actual}, unexpected exports {actual - expected}")
print(f"libzams exports match all {len(expected)} functions in zams.h")
PY
