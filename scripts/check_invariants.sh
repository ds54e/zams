#!/usr/bin/env bash
# Compare the staged and working trees against the branch point.
set -euo pipefail
cd "$(git rev-parse --show-toplevel)"
base=$(git merge-base HEAD "${1:-a476169866eb3de00c323802cc8909db8021823c}")
git diff --exit-code "$base" -- 'docs/status.*' docs/timings.json 'docs/subsystems.*'
test "$(wc -l <Cargo.lock)" -eq 65
test "$(grep -c '^source = ' Cargo.lock)" -eq 3
python3 - "$base" <<'PY'
from collections import Counter
import pathlib, re, subprocess, sys
base = sys.argv[1]
def git(*args):
    return subprocess.check_output(['git', *args]).decode()
# The hybrid release changes only the six workspace package versions.
old_version = git('show', base+':VERSION').strip()
version = pathlib.Path('VERSION').read_text().strip()
expected = git('show', base+':Cargo.lock').replace(f'version = "{old_version}"', f'version = "{version}"')
if pathlib.Path('Cargo.lock').read_text() != expected:
    sys.exit('Cargo.lock changed beyond the workspace version bump')
tests = re.compile(r'#\[test\]\s*(?:#\[[^\n]*\]\s*)*(?:pub\s+)?fn\s+(\w+)')
restricted = re.compile(r'\bunsafe\b|extern\s+"C"|\bZAMS_\w+|thread_local!')
for path in git('diff', '--name-only', base, '--', '*.rs').splitlines():
    before = git('show', base+':'+path) if git('ls-tree', base, '--', path) else ''
    after = pathlib.Path(path).read_text() if pathlib.Path(path).exists() else ''
    missing = Counter(tests.findall(before)) - Counter(tests.findall(after))
    if missing:
        sys.exit(f'{path} lost tests {missing}')
    if '/src/' in path:
        added = Counter(restricted.findall(after)) - Counter(restricted.findall(before))
        if added:
            sys.exit(f'{path} added restricted tokens {added}')
print('invariants OK against', base)
PY
