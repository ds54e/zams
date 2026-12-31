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
The Git signature must verify locally. A signed move cannot drop a test.

arch/test-dispositions.toml records verified exact moves and narrowly scoped
feature retirements. Only new, individually proven retirements can remove a
test. See the ledger for the required approval and replacement evidence.
"""

import argparse
from collections import defaultdict
from dataclasses import dataclass, field
import json
import os
from pathlib import Path
import re
import subprocess
import sys

if __package__:
    from .cargo_toml import read_toml
    from .workspace_lock import declared_member, excluded_member
    from .rust_source import (ModuleGraph, Target, WrapperCheck, cargo_targets, declarations, git,
                              group_end, read_source, resolve, scan_source, snapshots, tokens)
else:
    from cargo_toml import read_toml
    from workspace_lock import declared_member, excluded_member
    from rust_source import (ModuleGraph, Target, WrapperCheck, cargo_targets, declarations, git,
                             group_end, read_source, resolve, scan_source, snapshots, tokens)


@dataclass(frozen=True)
class Test:
    path: str
    modules: tuple
    name: str
    cfg: frozenset
    ignored: bool
    attributes: tuple
    body: str
    # Provenance belongs to a route, not to the test's identity.
    target: Target = field(default=None, compare=False)
    via_crate_root_include: bool = field(default=False, compare=False)
    sound_wrapper: bool = field(default=False, compare=False)
    include_paths: tuple = field(default=(), compare=False)
    self_alias: str = field(default=None, compare=False)

    def identity(self):
        return self.path, self.modules, self.name, self.attributes, self.body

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


def test_record(path, function, inherited, target=None, included=False, sound=False, paths=(), alias=None):
    attrs = function.attributes
    cfg = guards(inherited + function.inherited + attrs)
    # rustc --test already sets cfg(test) for every test in this harness.
    # Keep all other clauses, including any feature or platform restrictions.
    if target and target.default_target and target.test_enabled and target.harness_enabled:
        cfg = cfg - {frozenset({("test",)})}
    ignored = any(a and a[0] == "ignore" for a in attrs)
    behavior = tuple(a for a in attrs if a and a[0] not in ("doc", "allow", "cfg", "test"))
    return Test(path.as_posix(), function.modules, function.name, cfg, ignored, behavior,
                function.body, target, included, sound, paths, alias)


def extract_tests(path, source):
    """Extract local tests and body digests for a relocation manifest."""
    path = Path(path)
    _, functions = scan_source(path, path.parent, source)
    for function in functions:
        yield test_record(path, function, ())


def inventory(files, graph, *, destinations=None, production=None):
    def manifest(path):
        return read_toml(path, read_source(path, files[path]))

    root = Path("Cargo.toml")
    ws = manifest(root)["workspace"] if root in files else {"members": ["crates/*"]}
    targets, libraries, dependencies = [], {}, {}
    for path in sorted(files):
        if path.name != "Cargo.toml" or path == root:
            continue
        directory = path.parent
        if not declared_member(ws, directory) or excluded_member(ws, directory):
            continue
        cargo = manifest(path)
        package = cargo["package"]["name"]
        dependencies[package] = {name.replace("-", "_") for section in
                                 (cargo, *cargo.get("target", {}).values())
                                 for key in ("dependencies", "dev-dependencies", "build-dependencies")
                                 for name in section.get(key, {})}
        for target in cargo_targets(directory, cargo, files):
            targets.append(target)
            if target.root_kind == "lib":
                name = cargo.get("lib", {}).get("name", package.replace("-", "_"))
                libraries[name] = target.root_path
                dependencies[package].add(name)

    roots = {(t.package, t.root_path) for t in targets if t.root_kind in ("bin", "lib")}
    wrappers = WrapperCheck(files, libraries, dependencies, destinations)
    checked = {}
    for target in targets:
        root = target.root_path
        alias = wrappers.self_alias(root, unconditional=True) if root in files else None
        outer_alias = wrappers.self_alias(root) if root in files else None
        for path, inherited, functions, route in graph.routes(files, {root: root.parent}):
            if (production is not None and target.default_target
                    and target.root_kind in ("bin", "lib") and not guards(inherited)):
                production.add(path)
            if not functions:
                continue
            includes = [(parent, edge) for parent, edge in route if edge.include
                        and (target.package, edge.candidates[0]) in roots]
            sound = False
            if len(includes) == 1:
                parent, edge = includes[0]
                key = target, edge
                if parent == root and edge.top_level and key not in checked:
                    try:
                        checked[key] = wrappers.check(root, edge.candidates[0], target.package,
                                                      edge.attributes)
                    except (ValueError, KeyError, IndexError):
                        checked[key] = False
                sound = checked.get(key, False)
            paths = tuple(edge.candidates[0] for _, edge in route if edge.include)
            for function in functions:
                yield test_record(path, function, inherited, target, bool(includes), sound,
                                  paths, outer_alias if sound else alias)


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


def eligible(test):
    t = test.target
    return (t is not None and not test.via_crate_root_include and t.root_kind in ("lib", "bin")
            and t.default_target and t.test_enabled and t.harness_enabled)


def order(test):
    return (not eligible(test), test.sound_wrapper, str(test.target), test.identity(),
            test.ignored, sorted(sorted(c) for c in test.cfg))


def match(before, after, allow_body_edits, exceptions):
    """Match individual slots, never letting equal keys erase distinct origins."""
    # Reserve unchanged keys first. Keep the actual records, since Counter
    # would coalesce routes with different matching and collapse privileges.
    available = defaultdict(list)
    for candidate in sorted(after, key=order, reverse=True):
        available[candidate].append(candidate)
    matches, pending = [], []
    for test in sorted(before, key=order):
        if available[test]:
            matches.append((test, available[test].pop()))
        else:
            pending.append(test)
    by_name = defaultdict(list)
    for group in available.values():
        for candidate in reversed(group):
            by_name[candidate.name].append(candidate)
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

    residue = [test for test in pending if not place(test, set())]
    matches.extend((test, by_name[name][i]) for (name, i), test in assigned.items())
    return residue, matches


def lost(test):
    raise ValueError(f"{test.label()}: lost test or incompatible relocation "
                     f"(check body, cfg and attributes, original SHA-256 {test.body})")


DISPOSITIONS = Path("arch/test-dispositions.toml")
COMMON = {"from", "name", "body_sha256"}
FIELDS = {"move": COMMON | {"to"}, "feature_removal": COMMON | {"feature", "oracles", "authorization"}}


def read_dispositions(files):
    data = read_toml(DISPOSITIONS, read_source(DISPOSITIONS, files[DISPOSITIONS]))
    if (type(data.get("schema")) is not int or data["schema"] != 1
            or data.keys() - {"schema", *FIELDS}):
        raise ValueError(f"{DISPOSITIONS}: unknown schema or disposition")
    for kind, fields in FIELDS.items():
        rows = data.get(kind, [])
        if not isinstance(rows, list):
            raise ValueError(f"{DISPOSITIONS}: expected [[{kind}]] records")
        for row in rows:
            if not isinstance(row, dict) or set(row) != fields:
                raise ValueError(f"{DISPOSITIONS}: {kind} requires {sorted(fields)}")
            for key in fields - {"oracles"}:
                if not isinstance(row[key], str) or not row[key].strip() or "\n" in row[key]:
                    raise ValueError(f"{DISPOSITIONS}: invalid {kind}.{key}")
            if not re.fullmatch("[0-9a-f]{64}", row["body_sha256"]):
                raise ValueError(f"{DISPOSITIONS}: invalid body_sha256")
            if kind == "feature_removal":
                refs = row["oracles"]
                if (not isinstance(refs, list) or not refs
                        or not all(isinstance(r, str) and "::" in r for r in refs)
                        or len(set(refs)) != len(refs)):
                    raise ValueError(f"{DISPOSITIONS}: expected distinct replacement oracles")
    return data


def new_dispositions(old, new):
    # The Git base is the trust boundary. Historical evidence can never
    # authorize a second loss, even when comparing a checkout to HEAD.
    previous = read_dispositions(old) if DISPOSITIONS in old else {}
    current = read_dispositions(new)
    for kind in FIELDS:
        history = previous.get(kind, [])
        rows = current.get(kind, [])
        if rows[:len(history)] != history:
            raise ValueError(f"{DISPOSITIONS}: {kind} history changed")
        for row in rows[len(history):]:
            yield kind, row


def unique_test(tests, path, name):
    found = [t for t in tests if t.path == path and t.name == name]
    if len(found) != 1 or found[0].via_crate_root_include:
        raise ValueError(f"{path}::{name}: expected one reachable direct test")
    return found[0]


def runnable(test):
    target = test.target
    return (not test.ignored and target.default_target and target.test_enabled
            and target.harness_enabled and not test.via_crate_root_include)


def body_tokens(test, files):
    path = Path(test.path)
    _, functions = scan_source(path, path.parent, read_source(path, files[path]), keep_bodies=True)
    (function,) = [f for f in functions if f.name == test.name and f.body == test.body]
    return function.body_tokens


def calls_function(body, symbol):
    # A local function can shadow an unqualified call anywhere in its block.
    shadowed = any(body[i-1] == "fn" and body[i].removeprefix("r#") == symbol.removeprefix("r#")
                   for i in range(1, len(body)))
    return any(body[i:i+2] == (symbol, "(") and body[i-1] not in ("fn", ".")
               and (not shadowed or body[i-1] == "::") for i in range(1, len(body)))


def verify_removal(row, source, after, old, new, production):
    feature = row["feature"]
    filename, _, symbol = feature.rpartition("::")
    path = Path(filename)
    if (not re.fullmatch(r"crates/[^/]+/src/.+\.rs", filename) or path not in production
            or not re.fullmatch(r"(?:r#)?\w+", symbol)):
        raise ValueError(f"{feature}: expected a base production function")
    approval = Path(row["authorization"])
    oracles = json.dumps(row["oracles"], ensure_ascii=False)
    grant = f" approves removal of {feature} and {source.path}::{source.name} with oracles {oracles}"
    if (approval not in old or not approval.is_relative_to("arch")
            or {authority + grant for authority in ("Founder", "Charter")}.isdisjoint(
                read_source(approval, old[approval]).splitlines())):
        raise ValueError(f"{source.label()}: missing base Founder or Charter authorization "
                         f"for removal with oracles {oracles}")

    # Require positive evidence for the implementation and the call site.
    # An unrelated deleted file or a commented example cannot pay for a test.
    items = tuple(tokens(read_source(path, old[path])))
    functions = [body for attrs, head, body in declarations(items)
                 if head[:2] == ("fn", symbol) and body
                 and not any(a.removeprefix("r#") in ("test", "cfg", "cfg_attr") for a in attrs)]
    if len(functions) != 1 or not calls_function(body_tokens(source, old), symbol):
        raise ValueError(f"{feature}: cannot verify the tested production function")
    # A definition can survive anywhere in the repository. Also reject its
    # unchanged token body reintroduced under a new name in a changed file.
    implementation = ("{", *functions[0], "}")
    for file in new:
        if not file.name.endswith(".rs"):
            continue
        text = read_source(file, new[file])
        changed = file not in old or old[file] is not None
        if changed or symbol.removeprefix("r#") in text:
            words = tuple(tokens(text))
            for i, word in enumerate(words):
                if (word == "fn" and i + 1 < len(words)
                        and words[i+1].removeprefix("r#") == symbol.removeprefix("r#")):
                    raise ValueError(f"{feature}: feature still defined in {file}")
                if changed and word == "{" and words[i:i+len(implementation)] == implementation:
                    raise ValueError(f"{feature}: implementation still present in {file}")
    for ref in row["oracles"]:
        oracle = unique_test(after, *ref.rsplit("::", 1))
        evidence = body_tokens(oracle, new)
        if (oracle.name == source.name or oracle.body == source.body or not runnable(oracle)
                or not oracle.cfg <= source.cfg or len(evidence) <= 2 or symbol in evidence):
            raise ValueError(f"{ref}: expected an independent runnable replacement oracle")


def verify_dispositions(rows, before, after, old, new, production):
    """Reserve each declared source and destination before ordinary matching."""
    moved, removed = [], []
    for kind, row in rows:
        source = unique_test(before, row["from"], row["name"])
        if source.body != row["body_sha256"]:
            raise ValueError(f"{source.label()}: body_sha256 mismatch")
        path = Path(source.path)
        if path in new and any(t.name == source.name
                               for t in extract_tests(path, read_source(path, new[path]))):
            raise ValueError(f"{source.label()}: source test still present")
        if kind == "move":
            dest = unique_test(after, row["to"], source.name)
            if (not compatible(source, dest, False, ()) or not runnable(dest)
                    or any(t.path == dest.path and t.name == dest.name for t in before)
                    or any(other == dest for _, other in moved)):
                raise ValueError(f"{source.label()}: incompatible or reused move destination")
            moved.append((source, dest))
        else:
            verify_removal(row, source, after, old, new, production)
            removed.append(source)
    sources = [source for source, _ in moved] + removed
    if len(set(sources)) != len(sources):
        raise ValueError(f"{DISPOSITIONS}: duplicate disposition for one test")
    return moved, removed


def check_tests(before, after, allow_body_edits=True, exceptions=(), moved=(), removed=()):
    """Match direct routes, then include routes, then prove redundant residue."""
    def partition(tests):
        direct, copies = [], []
        for test in tests:
            (copies if test.via_crate_root_include else direct).append(test)
        return direct, copies

    old, old_copies = partition(before)
    new, new_copies = partition(after)
    old_roots = {t.target.root_path for t in old if t.target and t.target.root_kind in ("bin", "lib")}
    for source, dest in moved:
        old.remove(source)
        new.remove(dest)
    for source in removed:
        old.remove(source)
    missing, matched = match(old, new, allow_body_edits, exceptions)
    matched.extend(moved)
    if missing:
        lost(missing[0])
    # An unchanged safe wrapper cannot pay for the loss of a different,
    # potentially shadowing wrapper that happened to include the same file.
    def by_route(copies):
        routes = defaultdict(list)
        for t in copies:
            routes[t.target.package, t.target.root_path, t.include_paths].append(t)
        return routes

    remaining = by_route(new_copies)
    residue = []
    for route, group in by_route(old_copies).items():
        extra, _ = match(group, remaining[route], allow_body_edits, exceptions)
        residue.extend(extra)

    # Only a direct destination actually consumed in phase 1 is evidence.
    # Removing a manifest entry must not promote a bin which still
    # includes that former root to the status of an independent survivor.
    survivors = defaultdict(list)
    for direct, survivor in matched:
        # A removed copy shares the original body. Only an in-place edit
        # can change that body without changing the test's other identity fields.
        in_place = (direct.path == survivor.path and direct.modules == survivor.modules
                    and direct.attributes == survivor.attributes)
        if direct.identity() != survivor.identity() and not (allow_body_edits and in_place):
            continue
        if eligible(survivor) and old_roots.isdisjoint(survivor.include_paths):
            survivors[survivor.target.package, direct.identity()].append(survivor)
    for old in residue:
        if not old.sound_wrapper or not any(
                (old.ignored or not new.ignored) and new.cfg <= old.cfg
                and (not old.self_alias or (new.target.root_kind == "lib"
                     and new.target.root_path == old.target.root_path
                     and new.self_alias == old.self_alias))
                for new in survivors[old.target.package, old.identity()]):
            lost(old)
    return len(residue)


def check_ledger(base, allow_body_edits=True, exceptions=(), *, cached=False, dispositions_only=False):
    # Even an untouched child can lose its only route from a Cargo target.
    old, new = snapshots(base, cached=cached)
    rows = list(new_dispositions(old, new))
    if dispositions_only and not rows:
        return []
    graph = ModuleGraph(collect_tests=True)
    production = set() if any(kind == "feature_removal" for kind, _ in rows) else None
    before = list(inventory(old, graph, destinations=new, production=production))
    after = list(inventory(new, graph))
    moved, removed = verify_dispositions(rows, before, after, old, new, production)
    count = check_tests(before, after, allow_body_edits, exceptions, moved, removed)
    if dispositions_only:
        return [source for source, _ in moved] + removed
    if rows:
        print(f"verified {len(moved)} moves and {len(removed)} feature removals")
    if count:
        print(f"deduplicated {count} crate-root include copies")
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
