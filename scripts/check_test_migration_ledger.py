#!/usr/bin/env python3
"""Compare Rust tests in crates/ with a Git base, accounting for relocations.

Walk Cargo targets, modules and literal includes in both snapshots. Match
tests in place by file and inline module path. Relocations must preserve
the name, normalized body and behavioral attributes. Guards may be removed
or simple disjunctions widened. Unproven cfg changes fail closed.

To authorize specific body changes during relocation, pass a signed Git
commit and JSON path as --manifest REV:FILE and pin the signing key with
--signer-fingerprint. The manifest contains the full base commit ID in
"base" and a "relocations" array of objects with "from", "to" (file paths),
"name" (function), "before_sha256" and "after_sha256" (body digests).
The Git signature must verify locally. No exception permits dropping a test.
"""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
import os
from pathlib import Path
import subprocess
import sys

if __package__:
    from .cargo_toml import read_toml
    from .rust_source import (ModuleGraph, git, group_end, read_source, resolve, scan_source,
                              snapshots, target_roots)
else:
    from cargo_toml import read_toml
    from rust_source import (ModuleGraph, git, group_end, read_source, resolve, scan_source,
                             snapshots, target_roots)


@dataclass(frozen=True)
class Test:
    path: str
    modules: tuple
    name: str
    cfg: frozenset
    ignored: bool
    attributes: tuple
    body: str

    def label(self):
        return self.path + ": " + "::".join((*self.modules, self.name))


def arguments(items):
    """Split at top-level commas while preserving nested predicates and literals."""
    i = start = 0
    while i < len(items):
        if items[i] in ("(", "[", "{"):
            i = group_end(items, i)
        else:
            if items[i] == ",":
                yield items[start:i]
                start = i + 1
            i += 1
    if start < i:
        yield items[start:]


def clauses(predicate):
    # A sequence of cfg attributes is a conjunction. Keep not(...) and
    # unfamiliar forms opaque rather than guessing at their implications.
    if predicate[:2] == ("all", "("):
        for term in arguments(predicate[2:-1]):
            yield from clauses(term)
    elif predicate[:2] == ("any", "("):
        yield frozenset(arguments(predicate[2:-1]))
    else:
        yield frozenset([predicate])


def guards(attributes):
    result = set()
    for attr in attributes:
        if attr[:2] == ("cfg", "("):
            for predicate in arguments(attr[2:-1]):
                result.update(clauses(predicate))
        elif attr[:1] == ("cfg_attr",):
            # cfg_attr can introduce cfg or ignore.
            result.add(frozenset([attr]))
    return frozenset(result)


def test_record(path, function, inherited):
    attrs = function.attributes
    cfg = guards(inherited + function.inherited + attrs)
    ignored = any(a and a[0] == "ignore" for a in attrs)
    behavior = tuple(a for a in attrs if a and a[0] not in ("doc", "allow", "cfg", "test"))
    return Test(path.as_posix(), function.modules, function.name, cfg, ignored, behavior, function.body)


def extract_tests(path, source):
    """Extract local tests and body digests for a relocation manifest."""
    path = Path(path)
    _, functions = scan_source(path, path.parent, source)
    for function in functions:
        yield test_record(path, function, ())


def inventory(files, graph):
    def manifest(path):
        return read_toml(path, read_source(path, files[path]))

    root = Path("Cargo.toml")
    ws = manifest(root)["workspace"] if root in files else {"members": ["crates/*"]}
    roots = {}
    for path in files:
        if path.name != "Cargo.toml" or path.parent.parent != Path("crates"):
            continue
        directory = path.parent
        if not any(directory.match(pattern) for pattern in ws["members"]):
            continue
        if any(directory.match(pattern) for pattern in ws.get("exclude", [])):
            continue
        for target in target_roots(directory, manifest(path), files):
            roots[target] = target.parent
    for path, inherited, functions in graph.walk(files, roots):
        for function in functions:
            yield test_record(path, function, inherited)


def signed_moves(spec, fingerprint, base):
    if spec is None and fingerprint is None:
        return set()
    if not spec or not fingerprint or ":" not in spec:
        raise ValueError("use --manifest REV:FILE together with --signer-fingerprint")
    ref, path = spec.split(":", 1)
    commit = resolve(ref)
    # Git verifies the commit signature when rendering %G? and %GF. Read
    # the manifest out of that very commit, never from a mutable path.
    signature = git("log", "-1", "--format=%G?%n%GF", commit).decode().splitlines()
    if signature != ["G", fingerprint]:
        raise ValueError("invalid relocation manifest signature or signer")
    data = json.loads(git("show", f"{commit}:{path}"))
    if data["base"] != base:
        raise ValueError("relocation manifest does not match base")
    return {(r["from"], r["to"], r["name"], r["before_sha256"], r["after_sha256"])
            for r in data["relocations"]}


def compatible(old, new, allow_body_edits, exceptions):
    if old.name != new.name or (new.ignored and not old.ignored):
        return False
    if any(not any(original <= clause for original in old.cfg) for clause in new.cfg):
        return False
    if (old.path != new.path or not allow_body_edits) and old.attributes != new.attributes:
        return False
    if old.path == new.path:
        return old.modules == new.modules and (allow_body_edits or old.body == new.body)
    return (old.body == new.body
            or (old.path, new.path, old.name, old.body, new.body) in exceptions)


def check_tests(before, after, allow_body_edits=True, exceptions=()):
    """Reserve unchanged occurrences, then find a distinct destination for each loss."""
    old, new = Counter(before), Counter(after)
    by_name = defaultdict(list)
    for test in (new - old).elements():
        by_name[test.name].append(test)
    # Augmenting paths handle multiple tests with the same name/body and
    # different guards. A greedy assignment can use up the only valid match.
    assigned = {}

    def place(test, seen):
        for index, candidate in enumerate(by_name[test.name]):
            slot = (test.name, index)
            if slot in seen or not compatible(test, candidate, allow_body_edits, exceptions):
                continue
            seen.add(slot)
            if slot not in assigned or place(assigned[slot], seen):
                assigned[slot] = test
                return True
        return False

    for test in (old - new).elements():
        if not place(test, set()):
            raise ValueError(f"{test.label()}: lost test or incompatible relocation "
                             f"(check body, cfg and attributes, original SHA-256 {test.body})")


def check_ledger(base, allow_body_edits=True, exceptions=()):
    # Even an untouched child can lose its only route from a Cargo target.
    old, new = snapshots(base)
    graph = ModuleGraph(collect_tests=True)
    before, after = list(inventory(old, graph)), list(inventory(new, graph))
    check_tests(before, after, allow_body_edits, exceptions)
    return len(before), len(after)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                     allow_abbrev=False)
    parser.add_argument("revision", nargs="?", help="base Git revision")
    parser.add_argument("--base", help="base Git revision instead of the positional argument")
    parser.add_argument("--allow-body-edits", action=argparse.BooleanOptionalAction, default=True,
                        help="allow in-place edits (default)")
    parser.add_argument("--manifest", metavar="REV:FILE")
    parser.add_argument("--signer-fingerprint")
    args = parser.parse_args()
    if (args.revision is None) == (args.base is None):
        parser.error("supply exactly one base revision")
    os.chdir(os.fsdecode(git("rev-parse", "--show-toplevel")).rstrip("\n"))
    base = resolve(args.revision if args.base is None else args.base)
    moves = signed_moves(args.manifest, args.signer_fingerprint, base)
    before, after = check_ledger(base, args.allow_body_edits, moves)
    print(f"Test migration ledger OK: {before} -> {after} reachable test occurrences")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError, AttributeError, IndexError,
            subprocess.CalledProcessError) as error:
        sys.exit(f"Test migration ledger failed: {error}")
