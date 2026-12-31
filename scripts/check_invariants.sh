#!/usr/bin/env bash
# Compare the staged and working trees against the branch point.
set -euo pipefail
script_dir=$(cd "$(dirname "$0")" && pwd)
cd "$(git rev-parse --show-toplevel)"
head=$(git rev-parse HEAD)
if (( $# )); then
    base=$(git merge-base -- HEAD "$1" 2>/dev/null) || {
        printf "cannot resolve explicit base '%s' against HEAD\n" "$1" >&2
        exit 1
    }
    if [[ $base == "$head" ]]; then
        echo 'warning: explicit base resolves to HEAD; only staged and working changes will be checked' >&2
    fi
elif ! base=$(git merge-base HEAD a476169866eb3de00c323802cc8909db8021823c 2>/dev/null); then
    # The public history may not share the original integration commit.
    if ! base=$(git merge-base HEAD origin/main 2>/dev/null) || [[ $base == "$head" ]]; then
        echo 'no branch point to compare; pass an explicit base' >&2
        exit 1
    fi
fi
printf 'invariants base: %s\n' "$base" >&2
git diff --exit-code "$base" -- 'docs/status.*' docs/timings.json 'docs/subsystems.*'
python3 - "$base" "$script_dir" <<'PY'
from collections import Counter
from functools import cache
import pathlib, re, subprocess, sys

base = sys.argv[1]
sys.path.insert(0, sys.argv[2])
from check_workspace_dag import CURRENT, check_lock_edges, moved_assertions, workspace
from rust_source import snapshots
from workspace_lock import check_lock
from check_test_migration_ledger import check_ledger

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

# Enforce the exact workspace and external pins even when the base is HEAD.
try:
    members = workspace()
    check_lock_edges(check_lock(members))
except (OSError, ValueError, KeyError, TypeError) as error:
    sys.exit(str(error))

# Replay only the exact pattern and linear solver splits missing from the base.
old_version = git('show', base+':VERSION').strip()
version = pathlib.Path('VERSION').read_text().strip()
expected = git('show', base+':Cargo.lock').replace(f'version = "{old_version}"', f'version = "{version}"')
if 'name = "zams-pattern"' not in expected:
    pattern = f'[[package]]\nname = "zams-pattern"\nversion = "{version}"\n\n'
    solve = (f'[[package]]\nname = "zams-solve"\nversion = "{version}"\n'
             'dependencies = [\n "zams-api",\n "zams-osdi",\n')
    expected = expected.replace(solve + ']', pattern + solve + ' "zams-pattern",\n]', 1)
if 'name = "zams-lin"' not in expected:
    lin = (f'[[package]]\nname = "zams-lin"\nversion = "{version}"\n'
           'dependencies = [\n "zams-api",\n "zams-pattern",\n]\n\n')
    osdi = '[[package]]\nname = "zams-osdi"'
    solve = (f'[[package]]\nname = "zams-solve"\nversion = "{version}"\n'
             'dependencies = [\n "zams-api",\n')
    expected = expected.replace(osdi, lin + osdi, 1).replace(solve, solve + ' "zams-lin",\n', 1)
if members.keys() == CURRENT.keys() and pathlib.Path('Cargo.lock').read_bytes() != expected.encode():
    sys.exit('Cargo.lock changed beyond the pattern and linear solver splits or workspace version bump')

# Count raw identifiers and test templates such as fn $name() as well.
tests = re.compile(r'#\s*\[\s*test\s*\]\s*(?:#\[[^\n]*?\]\s*)*'
                   r'(?:pub(?:\([^)]*\))?\s+)?fn\s+((?:r#|\$)?\w+)')
shared = r'\bZAMS_\w*|\bthread_local\s*!|\bdebug_assert\w*\s*!'
core = re.compile(shared + r'|\bunsafe\b|\bextern\s+"C"')
ffi = re.compile(shared)
# Include cfg_attr(..., target_feature(...)) but allow cfg!(target_feature = "...").
# A ')' inside a comment must not truncate the enable list.
comment = r'//[^\n]*\n|/\*.*?\*/'
feature = re.compile(rf'\btarget_feature(?:\s|{comment})*\((?:[^)/]|{comment})*\)', re.S)

def rust_changes(cached):
    # Treat moves as deletion plus addition so neither the old tests nor the
    # destination's token policy can be bypassed by Git's rename detection.
    options = ['--cached'] if cached else []
    diff = git('diff', *options, '--name-status', '--no-renames', '-z', base, '--', '*.rs')
    fields = iter(diff.split('\0')[:-1])
    for status in fields:
        yield status, next(fields)
    if cached:
        return
    untracked = git('ls-files', '--others', '--exclude-standard', '-z', '--', '*.rs')
    for path in untracked.split('\0')[:-1]:
        yield 'A', path

@cache
def assertion_snapshots(cached):
    return snapshots(base, cached=cached)

def check_rust(path, before, after, dispositions, cached):
    if path.startswith('crates/'):
        added = Counter(feature.findall(after)) - Counter(feature.findall(before))
        if added:
            sys.exit(f'{path} added target_feature attributes')
    missing = Counter(tests.findall(before)) - Counter(tests.findall(after))
    if missing:
        missing -= dispositions.get(path, Counter())
    if missing:
        sys.exit(f'{path} lost tests {missing}')
    if path.startswith(('tools/zams-capi/src/', 'tools/zams-capi/ffi/')):
        restricted = ffi
    elif '/src/' in path or path.startswith('tools/zams-capi/'):
        restricted = core
    else:
        return
    added = Counter(restricted.findall(after)) - Counter(restricted.findall(before))
    if added and path.startswith('crates/zams-lin/src/'):
        added -= moved_assertions(pathlib.Path(path), after, *assertion_snapshots(cached))
    if added:
        sys.exit(f'{path} added restricted tokens {added}')

# Check the index independently even if the working copy was restored.
for cached in (True, False):
    # A working-tree disposition must never excuse an unverified staged deletion.
    dispositions = {}
    try:
        for test in check_ledger(base, cached=cached, dispositions_only=True):
            dispositions.setdefault(test.path, Counter())[test.name] += 1
    except (OSError, ValueError, KeyError, TypeError, AttributeError, IndexError,
            subprocess.CalledProcessError) as error:
        sys.exit(f'Invalid test dispositions: {error}')
    for status, path in rust_changes(cached):
        before = '' if status == 'A' else git('show', base+':'+path)
        if status == 'D':
            after = ''
        elif cached:
            after = git('show', ':'+path)
        else:
            after = pathlib.Path(path).read_text(encoding='utf-8')
        check_rust(path, before, after, dispositions, cached)
print('invariants OK against', base)
PY
