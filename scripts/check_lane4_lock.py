#!/usr/bin/env python3
"""Reject changes to the Lane 4 transient core and its Rust module graph."""

import argparse
import ast
import fnmatch
from functools import lru_cache
import os
from pathlib import Path
import posixpath
import re
import subprocess
import sys


SOLVE = "crates/zams-solve/"
MANIFEST = SOLVE + "Cargo.toml"
SRC = SOLVE + "src/"
LIB = SRC + "lib.rs"
CORE = {
    "circuit.rs", "window.rs", "integrate.rs", "checkpoint.rs", "tral.rs",
    "dormancy.rs", "array_dormancy.rs", "driver_breaks.rs", "osdi.rs",
    "noise.rs", "circuit_components.rs", "tral_checkpoint.rs",
}


CORE_B_PATTERNS = (
    SRC + "hb.rs",
    SRC + "hb/*",
    SRC + "floquet.rs",
    SRC + "floquet/*",
    SRC + "envelope/*",
    SRC + "oscillator*",
    SRC + "pole_zero*",
    SRC + "tline*",
    SRC + "lti*",
)


def is_core_a_root(path):
    if path.startswith(SRC):
        name = path[len(SRC):]
        return (name in CORE or name.startswith(("condense/", "ccc/", "osdi/", "sparse_lu/", "device/"))
                or ("/" not in name and name.startswith("sparse_lu")))
    return path.startswith("crates/zams-osdi/") or path == "crates/zams-cli/src/sim/windows.rs"


def is_core_b_leaf(path):
    return (not is_core_a_root(path)) and any(fnmatch.fnmatch(path, pat) for pat in CORE_B_PATTERNS)


def protected(path):
    return is_core_a_root(path) or is_core_b_leaf(path)


def git(*args):
    return subprocess.check_output(["git", *args])


def paths(*args):
    return os.fsdecode(git(*args)).split("\0")[:-1]


def changes(base):
    """Keep both ends of a rename, including names with tabs or newlines."""
    old, new = set(), set()
    fields = iter(paths("diff", "--name-status", "-M", "-z", base, "--"))
    for status in fields:
        path = next(fields)
        if status[0] not in "AC":
            old.add(path)
        if status[0] in "RC":
            path = next(fields)
        if status[0] != "D":
            new.add(path)
    new.update(paths("ls-files", "--others", "--exclude-standard", "-z"))
    return old, new


# Preserve offsets into the source for extracting literal paths and comparing
# the exact circuit block. Rust block comments may nest.
NON_CODE = re.compile(r"""
    //[^\n]* | /\* | '(?:\\.|[^'\\])'
  | (?P<string>[bc]?r(?P<hash>\#*)".*?"(?P=hash) | "(?:[^"\\]|\\.)*")
""", re.VERBOSE | re.DOTALL)
COMMENT = re.compile(r"/\*|\*/")
ITEM = re.compile(r"""
    \#\s*\[\s*path\s*=\s*(?P<path>"[ ]*")\s*\]
  | \binclude\s*!\s*[(\[{]\s*(?P<include>"[ ]*")\s*,?\s*[)\]}]
  | \b(?:pub(?:\s*\([^)]*\))?\s+)?mod\s+(?:r\#)?(?P<name>\w+)\s*(?P<end>[;{])
  | [;{}]
""", re.VERBOSE)


def masked_source(text):
    """Blank comments and literal contents so their braces and declarations are ignored."""
    parts = []
    pos = 0
    while match := NON_CODE.search(text, pos):
        parts.append(text[pos:match.start()])
        pos = match.end()
        if match[0] == "/*":
            depth = 1
            while depth:
                mark = COMMENT.search(text, pos)
                if not mark:
                    raise ValueError("unterminated Rust block comment")
                depth += 1 if mark[0] == "/*" else -1
                pos = mark.end()
        width = pos - match.start()
        parts.append('"' + " " * (width - 2) + '"' if match["string"] else " " * width)
    parts.append(text[pos:])
    return "".join(parts)


def literal(text, match, group):
    value = text[match.start(group):match.end(group)]
    if value.startswith("r"):
        return value.split('"', 1)[1].rsplit('"', 1)[0]
    return ast.literal_eval(value)


def join(directory, name):
    return posixpath.normpath(posixpath.join(directory, name))


@lru_cache(maxsize=None)
def references(ref, path, module_dir):
    """Find (file, child module directory) edges and the protected lib.rs block."""
    data = git("show", f"{ref}:{path}") if ref else Path(path).read_bytes()
    text = data.decode("utf-8")
    file_dir = path_dir = posixpath.dirname(path)
    edges, blocks, scopes = [], [], []
    override = start = None
    for token in ITEM.finditer(masked_source(text)):
        active = path != LIB or start is not None
        if token["path"]:
            override = token
        elif token["include"] and active:
            target = join(file_dir, literal(text, token, "include"))
            edges.append((target, posixpath.dirname(target)))
        elif token["name"]:
            name = token["name"]
            if path == LIB and not scopes and name == "circuit":
                start = (override or token).start()
                active = True
            if override:
                target = join(path_dir, literal(text, override, "path"))
            else:
                target = join(module_dir, name)
            if token["end"] == "{":
                scopes.append((module_dir, path_dir))
                module_dir = path_dir = target
            elif active:
                if override:
                    edges.append((target, posixpath.dirname(target)))
                else:
                    edges.extend([(target + ".rs", target), (target + "/mod.rs", target)])
                if path == LIB and not scopes:
                    blocks.append(text[start:token.end()])
                    start = None
            override = None
        elif token[0] == "{":
            scopes.append((module_dir, path_dir))
        elif token[0] == "}":
            if not scopes:
                raise ValueError("unexpected closing brace")
            module_dir, path_dir = scopes.pop()
            if start is not None and not scopes:
                blocks.append(text[start:token.end()])
                start = None
        elif token[0] == ";":
            override = None
    if start is not None:
        raise ValueError("unterminated mod circuit")
    return edges, blocks


def module_directory(path):
    if posixpath.basename(path) in ("lib.rs", "main.rs", "mod.rs"):
        return posixpath.dirname(path)
    return posixpath.splitext(path)[0]


def graph(files, changed, ref=None):
    roots = {path for path in files if protected(path)}
    pending = [(path, module_directory(path)) for path in roots if path.endswith(".rs")]
    pending.append((LIB, SRC))
    visited, blocks = set(), []
    while pending:
        path, directory = pending.pop()
        if path not in files or (path, directory) in visited:
            continue
        visited.add((path, directory))
        # Unchanged sources can be read and parsed once for both snapshots.
        try:
            edges, circuit = references(ref if path in changed else None, path, directory)
        except (ValueError, SyntaxError) as error:
            raise ValueError(f"{path}: {error}") from error
        pending.extend(edges)
        if path == LIB:
            blocks = circuit
        else:
            roots.add(path)
    return roots, blocks


def uses_solver_lib():
    # The graph starts at src/lib.rs. Other Cargo targets have independent paths.
    try:
        import tomllib
    except ModuleNotFoundError as error:
        raise ValueError(f"checking edits to {MANIFEST} requires Python 3.11 or newer") from error
    lib = tomllib.loads(Path(MANIFEST).read_text(encoding="utf-8")).get("lib", {})
    return isinstance(lib, dict) and lib.get("path") in (None, "src/lib.rs")


def violations(base):
    old, new = changes(base)
    files = set(paths("ls-tree", "-r", "--name-only", "-z", base))
    before, old_blocks = graph(files, old, base)
    if not old_blocks:
        raise ValueError(f"no mod circuit in base {LIB}")
    after, new_blocks = graph((files - old) | new, new)
    blocked = (old & before) | (new & after)
    if old_blocks != new_blocks:
        blocked.add(LIB)
    if MANIFEST in old or MANIFEST in new:
        if MANIFEST not in new or not uses_solver_lib():
            blocked.add(MANIFEST)
    return blocked


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("base_ref")
    parser.add_argument("--allow-lane4", action="store_true", help="permit Lane 4 changes")
    parser.add_argument(
        "--allow-lane4-paths",
        default="",
        help="comma-separated non-root leaf path globs (or 'core-b') permitted under exclusive Core-B lease",
    )
    args = parser.parse_args()
    if args.allow_lane4:
        print("Lane 4 lock BYPASSED (--allow-lane4)", file=sys.stderr)
        return 0
    os.chdir(os.fsdecode(git("rev-parse", "--show-toplevel")).rstrip("\n"))
    base = git("rev-parse", "--verify", "--end-of-options", args.base_ref + "^{commit}").decode().strip()
    blocked = violations(base)
    if args.allow_lane4_paths:
        raw = [x.strip() for x in args.allow_lane4_paths.split(",") if x.strip()]
        patterns = list(CORE_B_PATTERNS) if raw == ["core-b"] else raw
        remaining = set()
        for path in blocked:
            if path in (LIB, MANIFEST) or is_core_a_root(path) or not any(fnmatch.fnmatch(path, pat) for pat in patterns):
                remaining.add(path)
        blocked = remaining
    if blocked:
        print("Lane 4 protected paths changed:", *sorted(blocked), sep="\n", file=sys.stderr)
        return 1
    mode = f" (--allow-lane4-paths={args.allow_lane4_paths})" if args.allow_lane4_paths else ""
    print(f"Lane 4 lock OK{mode} against", base)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"Lane 4 lock failed: {error}")
