#!/usr/bin/env bash
# M58 is based on the integration commit. No v0.25 tag exists in this export.
set -euo pipefail
cd "$(dirname "$0")/.."
base=a476169866eb3de00c323802cc8909db8021823c
if [[ $# == 1 && $1 == --static ]]; then
    ./scripts/check_invariants.sh "$base"
    python3 - "$base" <<'PY'
import re, subprocess, sys
patch = subprocess.check_output(['git', 'diff', '-U0', sys.argv[1], '--', 'crates/*/src/*.rs'], text=True)
# Count added occurrences net of moved declarations, including test allocators.
for pattern in (r'\bunsafe\b', r'extern\s+"C"', r'\bthread_local!', r'\bZAMS_\w+'):
    def matches(sign):
        return {token for line in patch.splitlines() if line.startswith(sign)
                for token in re.findall(pattern, line)}
    def count(sign):
        return sum(len(re.findall(pattern, line)) for line in patch.splitlines() if line.startswith(sign))
    if matches('+') - matches('-') or count('+') > count('-'):
        sys.exit(f'check M58 budget for {pattern}')
PY
    ./scripts/check_docs.sh
    exec cargo run --offline --locked --quiet -p zams-cli --bin zams-bench -- --verify
fi
if [[ ${1:-} != --bench ]]; then
    echo 'Usage: verify_v6_baseline.sh --static | --bench --out DIR [--baseline BIN] [--m56-receipt FILE --m57-receipt FILE]' >&2
    exit 2
fi
shift
cargo build --offline --locked --release -p zams-cli --bin zams
target=$(cargo metadata --offline --locked --no-deps --format-version 1 | python3 -c 'import json,sys; print(json.load(sys.stdin)["target_directory"])')
exec python3 scripts/m58.py --zams "$target/release/zams" --inherited "$(git rev-parse HEAD)" "$@"
