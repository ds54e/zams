#!/usr/bin/env python3
"""Reject new source inclusions into workspace production code or shared Cargo roots."""

from collections import Counter
import os
from pathlib import Path
import re
import sys

if __package__:
    from .cargo_toml import read_toml
    from .rust_source import cargo_targets, group_end, literal, read_source, tokens
else:
    from cargo_toml import read_toml
    from rust_source import cargo_targets, group_end, literal, read_source, tokens


def sources():
    for tree in ("crates", "tools"):
        for parent, directories, names in os.walk(tree):
            directories[:] = sorted(d for d in directories if d != ".git" and
                                    not (d == "target" and (Path(parent) / d / "CACHEDIR.TAG").is_file()))
            for name in sorted(names):
                if name == "Cargo.toml" or name.endswith(".rs"):
                    yield Path(parent, name)


def resolve_path(directory, value):
    # Check Windows separators on the Linux CI host as well.
    path = (directory / value.replace("\\", "/")).resolve()
    if not path.is_relative_to(Path.cwd()):
        raise ValueError(f"{directory}: source path outside repository: {value}")
    return path.relative_to(Path.cwd())


def string_arg(path, args):
    if len(args) != 1 or not re.match(r'(?:r#*)?"', args[0]):
        raise ValueError(f"{path}: nonliteral source path")
    return literal(args[0])


def links(path, root):
    source = read_source(path)
    if "include" not in source and "path" not in source:
        return
    items = tuple(t[2:] if t.startswith("r#") and t[2:].isidentifier() else t
                  for t in tokens(source))
    directory = path.parent if root or path.name == "mod.rs" else path.with_suffix("")
    # A path attribute within an inline module is relative to that module.
    parents = []
    base = path.parent
    override = None
    for i, word in enumerate(items):
        if word == "include" and items[i+1:i+2] == ("!",) and items[i+2] in ("(", "[", "{"):
            end = group_end(items, i+2)
            args = items[i+3:end-1]
            name = string_arg(path, args[:-1] if args[-1:] == (",",) else args)
            yield "include", resolve_path(path.parent, name)
        elif word == "#" and items[i+1:i+2] in (("[",), ("!",)):
            start = i + (2 if items[i+1] == "!" else 1)
            if items[start:start+1] != ("[",):
                continue
            end = group_end(items, start)
            for k in range(start+1, end-1):
                if items[k:k+2] != ("path", "="):
                    continue
                if items[k+3] not in (",", ")", "]"):
                    raise ValueError(f"{path}: nonliteral source path")
                name = string_arg(path, items[k+2:k+3])
                override = resolve_path(base, name)
                yield "path", override
        elif word == "{":
            parents.append((base, directory))
            if i >= 2 and items[i-2] == "mod":
                base = directory = override or directory / items[i-1]
            override = None
        elif word == "}":
            base, directory = parents.pop()
        elif word == ";":
            override = None


def in_workspace_src(path):
    return re.match(r"^crates/[^/]+/src(?:/|$)", path.as_posix(), re.I)


def cargo_roots(files):
    packages = {p.parent: read_toml(p, read_source(p)) for p in files if p.name == "Cargo.toml"}
    roots = {}
    for directory, manifest in packages.items():
        if "package" not in manifest:
            continue
        for target in cargo_targets(directory, manifest, files):
            path = resolve_path(Path(), target.root_path.as_posix())
            if in_workspace_src(path) and not path.is_relative_to(directory / "src"):
                raise ValueError(f"{directory}: target points into another package's src: {path}")
            if path in roots:
                raise ValueError(f"{directory}: target shares crate root {path} with {roots[path]}")
            for other in packages:
                if directory != other and path.is_relative_to(other / "src"):
                    raise ValueError(f"{directory}: target points into another package's src: {path}")
            roots[path] = directory
    return roots


def source_links():
    files = set(sources())
    roots = cargo_roots(files)
    pending = [p for p in files if p.suffix == ".rs"]
    pending.extend(p for p in roots if p.is_file())
    visited = set()
    while pending:
        path = pending.pop()
        if path in visited:
            continue
        visited.add(path)
        for kind, dest in links(path, path in roots):
            if in_workspace_src(dest):
                yield path.as_posix(), kind, dest.as_posix()
            if dest.is_file():
                pending.append(dest)


# Legacy internal modules, shared kernels and test fixtures. Each specific
# edge has a fixed multiplicity, so a second copy fails even in the same file.
BASELINE = Path(__file__).with_name("source_links.txt")


def check():
    baseline = (tuple(row.split()) for row in BASELINE.read_text(encoding="utf-8").splitlines()
                if row and not row.startswith("#"))
    new = Counter(source_links()) - Counter(baseline)
    if new:
        raise ValueError("\n".join(f"{p}: {kind} into {dest}" for p, kind, dest in sorted(new)))


if __name__ == "__main__":
    try:
        check()
    except (OSError, ValueError, IndexError, KeyError) as error:
        sys.exit(f"Source link guard failed: {error}")
