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
    return subprocess.check_output(['git', *args]).decode(errors='surrogateescape')

# Keep the external layout experiment out of all crate sources and fixtures.
# Check the index independently so an unstaged edit cannot hide a staged leak.
for tree in ('--cached', '--untracked'):
    leaks = subprocess.run(['git', 'grep', tree, '-l', '-F', '-e', '--moves',
                            '-e', 'sky130A.moves.toml', '--', 'crates/'], stdout=subprocess.PIPE)
    if leaks.returncode == 0:
        sys.exit('forbidden --moves or sky130A.moves.toml in crates/\n'
                 + leaks.stdout.decode(errors='replace'))
    if leaks.returncode != 1:
        leaks.check_returncode()
names = git('ls-files', '--cached', '--others', '--exclude-standard', '--',
            'crates/sky130A.moves.toml', 'crates/*/sky130A.moves.toml')
if names:
    sys.exit('forbidden sky130A.moves.toml in crates/\n' + names)

# NULs keep a keyword in one commit from matching an issue in the next.
messages = git('log', base+'..HEAD', '--format=%B', '-z')
closing = re.search(r'(?i)\b(?:fix(?:e[ds])?|close[ds]?|resolve[ds]?):?\s+'
                    r'(?:[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+)?#\d+', messages)
if closing:
    sys.exit(f'commit message would auto-close an issue: {closing[0]}')

# The hybrid release changes only the six workspace package versions.
old_version = git('show', base+':VERSION').strip()
version = pathlib.Path('VERSION').read_text().strip()
expected = git('show', base+':Cargo.lock').replace(f'version = "{old_version}"', f'version = "{version}"')
if pathlib.Path('Cargo.lock').read_text() != expected:
    sys.exit('Cargo.lock changed beyond the workspace version bump')

# Count raw identifiers and test templates such as fn $name() as well.
tests = re.compile(r'#\s*\[\s*test\s*\]\s*(?:#\[[^\n]*?\]\s*)*'
                   r'(?:pub(?:\([^)]*\))?\s+)?fn\s+((?:r#|\$)?\w+)')
shared = r'\bZAMS_\w*|\bthread_local\s*!|\bdebug_assert\w*\s*!'
core = re.compile(shared + r'|\bunsafe\b|\bextern\s+"C"')
ffi = re.compile(shared)

def rust_changes():
    # Treat moves as deletion plus addition so neither the old tests nor the
    # destination's token policy can be bypassed by Git's rename detection.
    diff = git('diff', '--name-status', '--no-renames', '-z', base, '--', '*.rs')
    fields = iter(diff.split('\0')[:-1])
    for status in fields:
        yield status, next(fields)
    untracked = git('ls-files', '--others', '--exclude-standard', '-z', '--', '*.rs')
    for path in untracked.split('\0')[:-1]:
        yield 'A', path

for status, path in rust_changes():
    before = '' if status == 'A' else git('show', base+':'+path)
    after = '' if status == 'D' else pathlib.Path(path).read_text(encoding='utf-8')
    missing = Counter(tests.findall(before)) - Counter(tests.findall(after))
    if missing:
        sys.exit(f'{path} lost tests {missing}')
    if path.startswith(('tools/zams-capi/src/', 'tools/zams-capi/ffi/')):
        restricted = ffi
    elif '/src/' in path or path.startswith('tools/zams-capi/'):
        restricted = core
    else:
        continue
    added = Counter(restricted.findall(after)) - Counter(restricted.findall(before))
    if added:
        sys.exit(f'{path} added restricted tokens {added}')
print('invariants OK against', base)
PY
