#!/usr/bin/env python3
"""Check workspace package boundaries, locked external pins and restricted Rust constructs.

By default verify the current census and compare local changes with HEAD.
--base REF checks additions per source file against a specific commit and
is required for --track.
All dependency kinds count, including inactive target configurations.
"""

import argparse
from collections import Counter
import os
from pathlib import Path
import re
import subprocess
import sys

if __package__:
    from .cargo_toml import read_toml
    from .workspace_lock import PINS, check_lock, member_dirs
    from .rust_source import (ModuleGraph, git, group_end, join, literal, read_source, resolve,
                              snapshots, target_roots, tokens)
else:
    from cargo_toml import read_toml
    from workspace_lock import PINS, check_lock, member_dirs
    from rust_source import (ModuleGraph, git, group_end, join, literal, read_source, resolve,
                             snapshots, target_roots, tokens)


# Direct internal dependencies. Keep the four transitional packages separate
# so retiring a package also removes its admission to the workspace.
LEGACY = {
    "zams-api": set(),
    "zams-osdi": set(),
    "zams-solve": {"zams-api", "zams-lin", "zams-osdi", "zams-pattern"},
    "zams-vams": {"zams-api"},
}
TARGET = {
    "zams-device-ir": set(),
    "zams-pattern": set(),
    "zams-detmath": set(),
    "zams-detmath-preload": {"zams-detmath"},
    "zams-ir": {"zams-device-ir", "zams-pattern"},
    "zams-front": {"zams-ir", "zams-device-ir"},
    "zams-dev": {"zams-device-ir", "zams-pattern", "zams-detmath"},
    "zams-models": {"zams-dev", "zams-device-ir", "zams-detmath"},
    "zams-dir-interp": {"zams-dev", "zams-device-ir", "zams-detmath"},
    "zams-osdi-legacy": {"zams-dev", "zams-device-ir", "zams-detmath"},
    "zams-lin": {"zams-api", "zams-pattern"},
    "zams-dae": {"zams-ir", "zams-dev", "zams-pattern", "zams-lin", "zams-detmath"},
    "zams-analyses": {"zams-dae", "zams-ir", "zams-lin", "zams-detmath", "zams-result"},
    "zams-result": {"zams-ir", "zams-detmath"},
    "zams-cli": {"zams-api", "zams-osdi", "zams-solve", "zams-vams", "zams-front",
                 "zams-ir", "zams-dev", "zams-models", "zams-dir-interp", "zams-osdi-legacy",
                 "zams-analyses", "zams-result", "zams-detmath"},
}
ALLOWED = {**LEGACY, **TARGET}
# Keep the current graph exact while allowing declared additions under TARGET.
CURRENT = {
    **LEGACY,
    "zams-lin": TARGET["zams-lin"],
    "zams-pattern": set(),
    "zams-detmath": set(),
    "zams-cli": {"zams-api", "zams-osdi", "zams-solve", "zams-vams"},
}
ENTRY_POINTS = {"zams-cli", "zams-detmath-preload"}
FFI = {"zams-detmath", "zams-detmath-preload", "zams-osdi", "zams-osdi-legacy"}
SAFE = set(TARGET) - FFI - {"zams-cli", "zams-dev"}

# Only the OSDI adapters may load libraries. The other pins are transitive.
EXTERNAL = {
    "zams-osdi": {"libloading"},
    "zams-osdi-legacy": {"libloading"},
    "libloading": {"cfg-if", "windows-link"},
}


def check_lock_edges(packages):
    local = {p["name"] for p in packages if "source" not in p}
    current = local == CURRENT.keys()
    version = Path("VERSION").read_text(encoding="utf-8").strip()
    for package in packages:
        name = package["name"]
        for dep in package.get("dependencies", []):
            child = dep.split()[0]
            if child not in EXTERNAL.get(name, set()) and child not in ALLOWED.get(name, set()):
                raise ValueError(f"Cargo.lock: forbidden dependency {name} -> {child}")
        if current:
            edges = CURRENT.get(name, set()) | EXTERNAL.get(name, set())
            if Counter(package.get("dependencies", [])) != Counter(edges):
                raise ValueError(f"Cargo.lock: expected {name} dependencies {sorted(edges)}")
            if name in CURRENT and package["version"] != version:
                raise ValueError(f"Cargo.lock: expected exactly {sorted(CURRENT)} at version {version}")
    if current:
        text = Path("Cargo.lock").read_bytes()
        if text.count(b"\n") != 79 or not text.endswith(b"\n"):
            raise ValueError("Cargo.lock: expected 79 lines ending with a newline")


def dependencies(manifest, directory, shared):
    """Resolve Cargo package aliases, including root-relative inherited paths."""
    for section in (manifest, *manifest.get("target", {}).values()):
        for kind in ("dependencies", "dev-dependencies", "build-dependencies",
                     "dev_dependencies", "build_dependencies"):
            for key, spec in section.get(kind, {}).items():
                origin = directory
                if isinstance(spec, dict) and spec.get("workspace") is True:
                    spec = shared[key]
                    origin = Path(".")
                if isinstance(spec, str):
                    spec = {"version": spec}
                path = (origin / spec["path"]).resolve() if "path" in spec else None
                yield spec.get("package", key), path, spec


def check_graph(graph):
    visited = set()

    def visit(name, stack):
        if name in stack:
            raise ValueError("dependency cycle: " + " -> ".join(stack + [name]))
        if name not in visited:
            for dep in sorted(graph[name]):
                visit(dep, stack + [name])
            visited.add(name)

    for name in graph:
        visit(name, [])
    for name, edges in graph.items():
        for dep in sorted(edges):
            if dep in ENTRY_POINTS or dep not in ALLOWED[name]:
                raise ValueError(f"forbidden dependency {name} -> {dep}")


def workspace_graph():
    """Validate all declared edges against the transitional and target boundaries."""
    root = read_toml(Path("Cargo.toml"))
    if any(key in root for key in ("package", "patch", "replace")):
        raise ValueError("expected a virtual workspace without dependency overrides")
    ws = root["workspace"]
    shared = ws.get("dependencies", {})
    members = {}
    for directory in member_dirs(ws):
        if not directory.resolve().is_relative_to(Path("crates").resolve()):
            raise ValueError(f"workspace member outside crates: {directory}")
        manifest = read_toml(directory / "Cargo.toml")
        name = manifest["package"]["name"]
        if name not in ALLOWED or name in members:
            raise ValueError(f"unapproved or duplicate workspace package {name}")
        members[name] = (directory, manifest)
    if not members:
        raise ValueError("empty workspace")
    other = {p.parent for p in Path("crates").glob("*/Cargo.toml")} - {d for d, _ in members.values()}
    if other:
        raise ValueError(f"unregistered crates: {sorted(map(str, other))}")

    tools = set()
    for path in Path("tools").glob("*/Cargo.toml"):
        tool = read_toml(path)
        tools.add(tool["package"]["name"])
        for dep, _, _ in dependencies(tool, path.parent, tool.get("workspace", {}).get("dependencies", {})):
            if dep in ENTRY_POINTS:
                raise ValueError(f"{path}: forbidden dependency on {dep}")

    graph = {name: set() for name in members}
    external = set()
    for name, (directory, manifest) in members.items():
        for dep, path, spec in dependencies(manifest, directory, shared):
            if dep in tools or (path and path.is_relative_to(Path("tools").resolve())):
                raise ValueError(f"{name} -> tools dependency {dep}")
            if dep in members:
                if path != members[dep][0].resolve():
                    raise ValueError(f"{name} -> {dep}: expected workspace path")
                graph[name].add(dep)
            elif dep in ALLOWED:
                raise ValueError(f"{name} -> {dep}: missing workspace member")
            elif (dep not in EXTERNAL.get(name, set()) or path
                  or {"git", "registry", "registry-index"} & spec.keys()
                  or spec.get("version", "").lstrip("=^~") != PINS[dep][0]):
                raise ValueError(f"{name}: unapproved external dependency {dep}")
            else:
                external.add((name, dep))
    check_graph(graph)
    return members, graph, external


def workspace():
    members, graph, external = workspace_graph()
    if (not CURRENT.keys() <= graph.keys()
            or any(graph[name] & CURRENT.keys() != edges for name, edges in CURRENT.items())
            or ("zams-osdi", "libloading") not in external):
        raise ValueError(f"expected the current workspace graph, got {graph} and {external}")
    return members


INTEREST = re.compile(r"unsafe|extern|ZAMS_|thread_local|debug_assert|target_feature")


def restricted(text):
    """Count complete constructs. Preserve ABI, feature and environment key literals."""
    counts = Counter()
    if not INTEREST.search(text):
        return counts
    items = list(tokens(text))
    for i, token in enumerate(items):
        if token == "unsafe":
            counts[token] += 1
        elif token == "extern" and i + 1 < len(items):
            abi = items[i+1]
            if abi in ("{", "fn"):
                counts["extern"] += 1
            elif re.match(r'(?:r#*)?"', abi):
                counts[f'extern "{literal(abi)}"'] += 1
        elif token in ("target_feature", "r#target_feature") and items[i+1:i+2] == ["("]:
            counts["".join(items[i:group_end(items, i+1)])] += 1
        elif token.startswith(("thread_local", "debug_assert", "r#")) and items[i+1:i+2] == ["!"]:
            name = token.removeprefix("r#")
            if name == "thread_local" or name.startswith("debug_assert"):
                counts[name + "!"] += 1
        elif "ZAMS_" in token:
            # Environment keys normally appear in quotes, including env! and var().
            match = re.match(r'(?:(?:[bc]?(?:r#*)?")|r#)?(ZAMS_\w*)', token)
            if match:
                counts[match[1]] += 1
    return counts


def forbids_unsafe(text):
    """Only unconditional crate-level inner attributes count."""
    items = list(tokens(text))
    i = 0
    while items[i:i+3] == ["#", "!", "["]:
        end = group_end(items, i + 2)
        if items[i+3:i+5] == ["forbid", "("] and "unsafe_code" in items[i+5:end-2]:
            return True
        i = end
    return False


def package_sources(directory, manifest, files, graph):
    """Cover all src files, build scripts and modules they pull in from elsewhere."""
    roots = {}
    for path in files:
        if path.suffix == ".rs" and path.is_relative_to(directory / "src"):
            roots[path] = path.parent if path.name == "mod.rs" else path.with_suffix("")
    for path in target_roots(directory, manifest, files, ("lib", "bin")):
        roots[path] = path.parent
    build = manifest["package"].get("build")
    if isinstance(build, str):
        path = join(directory, build)
        roots[path] = path.parent
    roots[directory / "build.rs"] = directory
    return {path for path, _, _ in graph.walk(files, roots)}


def check_growth(name, location, added):
    if name in FFI:
        added.pop("unsafe", None)
        added.pop('extern "C"', None)
    if added:
        raise ValueError(f"{location}: added restricted constructs {dict(added)}")


def check_track_locks(before, after, track, post_f4b):
    path = Path("arch/track-locks.toml")
    policy = read_toml(path, read_source(path))
    # Do not let a change to the lock itself silently lift an R3.6 exclusion.
    src = "crates/zams-solve/src/"
    rules = policy.get("feature_exclusions", {})
    required = {
        "tracks": ["S1", "S2"],
        "always": [src + "condense.rs", src + "condense/", src + "schur_ddm.rs"],
        "post_f4b": [src + "hb.rs", src + "hb/"],
    }
    linear = {"package": "zams-lin", "dependencies": sorted(CURRENT["zams-lin"]),
              "consumer": "zams-solve"}
    if (set(policy) != {"schema", "banned", "feature_exclusions", "linear_solver"}
            or policy["linear_solver"] != linear or linear["package"] not in CURRENT[linear["consumer"]]
            or type(policy["schema"]) is not int or policy["schema"] != 1
            or policy["banned"] != ["tools/zams-fuzz"] or set(rules) != set(required)
            or any(not isinstance(rules[k], list) or sorted(rules[k]) != v for k, v in required.items())):
        raise ValueError(f"{path}: invalid Rev 3.0 R3.6 track locks")
    # Gitlinks and dangling symlinks have no regular file in the source snapshot.
    banned = git("ls-files", "--cached", "--others", "--exclude-standard", "-z", "--",
                 *policy["banned"])
    if banned:
        file = os.fsdecode(banned).partition("\0")[0]
        raise ValueError(f"{path}: banned path {file}")
    excluded = rules["always"] + (rules["post_f4b"] if post_f4b else [])
    for file in sorted(after):
        if track in rules["tracks"] and (file not in before or before[file]):
            if any(file.is_relative_to(p) if p.endswith("/") else file == Path(p) for p in excluded):
                raise ValueError(f"{path}: {track} feature work excluded in {file}")


def moved_assertions(path, source, before, after):
    """Credit only identical macro calls removed from the corresponding solve file."""
    root = Path("crates/zams-lin/src")
    if (not path.is_relative_to(root) or path in before
            or Path("crates/zams-lin/Cargo.toml") in before or "debug_assert" not in source):
        return Counter()
    origin = Path("crates/zams-solve/src") / path.relative_to(root)
    if origin not in before or not before[origin]:
        return Counter()

    def calls(text):
        items = list(tokens(text))
        return Counter(tuple(items[i:group_end(items, i+2)]) for i, t in enumerate(items)
                       if t in ("debug_assert", "debug_assert_eq") and items[i+1:i+3] == ["!", "("])

    original = calls(read_source(origin, before[origin]))
    retained = calls(read_source(origin, after[origin])) if origin in after else Counter()
    # Replacing a call in the source while moving it would still grow the total.
    if retained - original:
        return Counter()
    moved = (original - retained) & calls(source)
    return Counter(call[0] + "!" for call in moved.elements())


def census(members, base, track, post_f4b):
    before, after = snapshots(base)
    check_track_locks(before, after, track, post_f4b)
    graph = ModuleGraph()
    totals = {}
    for name, (directory, manifest) in members.items():
        if name in SAFE:
            roots = target_roots(directory, manifest, after, ("lib", "bin"))
            for root in roots or {directory / "src/lib.rs"}:
                if root not in after or not forbids_unsafe(read_source(root)):
                    raise ValueError(f"{root}: {name} requires #![forbid(unsafe_code)]")
        # A new edge can bring an unchanged file across a package boundary.
        previous = set()
        cargo = directory / "Cargo.toml"
        if cargo in before:
            old_manifest = read_toml(cargo, read_source(cargo, before[cargo]))
            previous = package_sources(directory, old_manifest, before, graph)
        counts = Counter()
        for path in sorted(package_sources(directory, manifest, after, graph)):
            current = restricted(read_source(path))
            counts.update(current)
            if current and (path not in previous or before[path]):
                old = read_source(path, before[path]) if path in previous else ""
                added = current - restricted(old)
                # Permit one build-time lookup of the existing CI commit key.
                # It still counts toward the CLI's overall environment ceiling.
                if (name == "zams-cli" and path == Path("crates/zams-cli/build.rs")
                        and current["ZAMS_BUILD_SHA"] == 1):
                    added.pop("ZAMS_BUILD_SHA", None)
                if name == "zams-lin" and added:
                    added -= moved_assertions(path, read_source(path), before, after)
                check_growth(name, path, added)
        totals[name] = counts
    return totals


# Committed ceilings also protect shallow CI checkouts without a parent.
# Only unsafe and the C ABI may grow inside an FFI boundary.
REGISTER = {
    "zams-api": {"ZAMS_*": 17, "thread_local!": 1},
    "zams-detmath": {"unsafe": 2, 'extern "C"': 2},
    "zams-lin": {"debug_assert!": 3, "debug_assert_eq!": 4},
    "zams-osdi": {"unsafe": 138, 'extern "C"': 31, 'extern "system"': 1, "ZAMS_*": 25,
                  "debug_assert!": 1, "debug_assert_eq!": 3, "thread_local!": 1,
                  'target_feature(enable="sha,ssse3,sse4.1")': 1},
    "zams-solve": {"unsafe": 170, 'extern "C"': 1, 'extern "system"': 1, "ZAMS_*": 32,
                   "thread_local!": 14, "debug_assert!": 41, "debug_assert_eq!": 41,
                   'target_feature(enable="sha,ssse3,sse4.1")': 1},
    "zams-vams": {"ZAMS_*": 1, "debug_assert!": 2, "thread_local!": 1},
    "zams-cli": {"unsafe": 27, 'extern "C"': 3, "ZAMS_*": 113, "debug_assert!": 3,
                 "thread_local!": 2, 'target_feature(enable="sha,ssse3,sse4.1")': 1},
}


def verify_head(totals):
    for name, counts in totals.items():
        categories = Counter()
        for key, count in counts.items():
            categories["ZAMS_*" if key.startswith("ZAMS_") else key] += count
        check_growth(name, f"{name} register", categories - Counter(REGISTER.get(name, {})))


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--base", help="compare source files with this Git revision")
    mode.add_argument("--verify-head", action="store_true", help="verify the current census (default)")
    parser.add_argument("--track", choices=("S1", "S2"), help="check feature changes on this track")
    parser.add_argument("--post-f4b", action="store_true", help="apply the legacy HB lock after F4b")
    args = parser.parse_args()
    if args.track and not args.base:
        parser.error("--track requires --base")
    if args.post_f4b and not args.track:
        parser.error("--post-f4b requires --track")
    os.chdir(os.fsdecode(git("rev-parse", "--show-toplevel")).rstrip("\n"))
    members = workspace()
    check_lock_edges(check_lock(members))
    base = resolve(args.base if args.base is not None else "HEAD")
    totals = census(members, base, args.track, args.post_f4b)
    if args.base is None:
        verify_head(totals)
    print(f"Workspace DAG OK: {len(members)} packages, {len(PINS)} external pins, "
          f"{sum(sum(t.values()) for t in totals.values())} restricted occurrences")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, TypeError, AttributeError, IndexError,
            subprocess.CalledProcessError) as error:
        sys.exit(f"Workspace DAG failed: {error}")
