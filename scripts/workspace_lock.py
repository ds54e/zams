# SPDX-License-Identifier: Apache-2.0
"""Shared root Cargo.lock policy for the DAG, invariants and documentation gates."""

from collections import Counter
from pathlib import Path
import sys

if __package__:
    from .cargo_toml import read_toml
else:
    from cargo_toml import read_toml


REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"
PINS = {
    "cfg-if": ("1.0.5", REGISTRY, "4e7648175b45a9a48536d676f68d918270699102aa8dab5496df06904c914600"),
    "libloading": ("0.8.9", REGISTRY, "d7c4b02199fee7c5d21a5ae7d8cfa79a6ef5bb2fc834d6e9058e89c825efdc55"),
    "windows-link": ("0.2.1", REGISTRY, "f0805222e57f7521d6a62e36fa9163bc891acd422f971defe97d64e70d0a4fe5"),
}


def member_patterns(workspace):
    # Validate all patterns before a matching entry can short-circuit the search.
    for pattern in workspace["members"]:
        if "**" in pattern:
            raise ValueError(f"unsupported recursive workspace member pattern: {pattern}")
    return workspace["members"]


def declared_member(workspace, directory):
    """Match the whole workspace-relative path. Path.match alone accepts suffixes."""
    return any(len(pattern.parts) == len(directory.parts) and directory.match(str(pattern))
               for pattern in map(Path, member_patterns(workspace)))


def excluded_member(workspace, directory):
    """Cargo checks literal workspace-relative prefixes of the manifest path."""
    manifest = directory / "Cargo.toml"
    for root in workspace.get("exclude", []):
        if manifest.is_relative_to(root):
            # Cargo gives explicit members precedence. Reject conflicting
            # declarations instead of hiding a package Cargo will build.
            if any(directory.is_relative_to(member) for member in workspace["members"]):
                raise ValueError(f"explicit workspace member {directory} overlaps exclude {root}")
            return True
    return False


def member_dirs(workspace):
    """Expand declared member paths, respecting explicit exclusions."""
    for pattern in member_patterns(workspace):
        paths = list(Path(".").glob(pattern))
        if not paths:
            raise ValueError(f"missing workspace member {pattern}")
        for directory in paths:
            if not excluded_member(workspace, directory):
                yield directory


def external_pins(packages):
    # A missing source or checksum must not turn a partial pin into a local crate.
    return Counter((p["name"], p["version"], p.get("source"), p.get("checksum"))
                   for p in packages if "source" in p or "checksum" in p)


def check_lock(members=None):
    if members is None:
        workspace = read_toml(Path("Cargo.toml"))["workspace"]
        members = {read_toml(d / "Cargo.toml")["package"]["name"] for d in member_dirs(workspace)}
    packages = read_toml(Path("Cargo.lock"))["package"]
    actual = external_pins(packages)
    expected = Counter((name, *pin) for name, pin in PINS.items())
    if actual != expected:
        changed = (actual - expected) + (expected - actual)
        raise ValueError(f"Cargo.lock: unexpected external pins for {sorted({p[0] for p in changed})}")
    members = set(members)
    local = set()
    for package in packages:
        if "source" in package or "checksum" in package:
            continue
        name = package["name"]
        if name not in members or name in local:
            raise ValueError(f"Cargo.lock: undeclared or duplicate workspace package {name}")
        local.add(name)
    if local != members:
        raise ValueError(f"Cargo.lock: missing workspace packages {sorted(members - local)}")
    return packages


if __name__ == "__main__":
    try:
        check_lock()
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as error:
        sys.exit(f"Workspace lock failed: {error}")
