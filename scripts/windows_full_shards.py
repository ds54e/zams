# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: zams contributors
"""List or run a Windows Full zams-solve integration shard from the workspace root."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import tomllib


INT_A = ("suite_l1_core", "suite_l3_speed")


def partition(package, manifest):
    # Cargo metadata omits the harness flag. Custom bench harnesses are unrelated.
    if not manifest.get("lib", {}).get("harness", True):
        raise ValueError("solve-lib: harness = false cannot accept --test-threads")
    for target in manifest.get("test", []):
        if not target.get("harness", True):
            raise ValueError(f"{target['name']}: harness = false cannot accept --test-threads")

    # --no-deps omits the resolved features. Follow local default feature aliases.
    features = package["features"]
    enabled = set()
    pending = ["default"] if "default" in features else []
    while pending:
        feature = pending.pop()
        if feature not in enabled:
            enabled.add(feature)
            pending.extend(features.get(feature, ()))

    targets = set()
    for t in package["targets"]:
        missing = set(t.get("required-features", ())) - enabled
        if missing:
            raise ValueError(f"{t['name']}: unmet required-features {sorted(missing)}")
        if "test" in t["kind"] and t.get("test", True):
            targets.add(t["name"])
        elif t.get("test", True) and "lib" not in t["kind"]:
            raise ValueError(f"{t['name']}: unaccounted testable kind {t['kind']}")

    if not set(INT_A) <= targets:
        raise ValueError(f"missing solve-int-a targets: {sorted(set(INT_A) - targets)}")
    int_b = sorted(targets - set(INT_A))
    if not int_b:
        raise ValueError("solve-int-b is empty")
    return {"solve-int-a": INT_A, "solve-int-b": int_b}


def shards():
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--offline", "--locked", "--no-deps", "--format-version", "1"],
        encoding="utf-8",
    ))
    package, = (p for p in metadata["packages"] if p["name"] == "zams-solve")
    with Path("crates/zams-solve/Cargo.toml").open("rb") as f:
        return partition(package, tomllib.load(f))


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("list", "run"))
    parser.add_argument("shard", choices=("solve-int-a", "solve-int-b"))
    # Preserve libtest arguments verbatim, including any subsequent "--".
    end = argv.index("--") if "--" in argv else len(argv)
    args = parser.parse_args(argv[:end])
    if args.command == "list" and end < len(argv):
        parser.error("only run accepts arguments after --")
    try:
        targets = shards()[args.shard]
    except ValueError as error:
        parser.error(str(error))
    if args.command == "list":
        print(*targets, sep="\n")
        return

    cmd = ["cargo", "test", "--offline", "--locked", "--no-fail-fast", "-p", "zams-solve"]
    for target in targets:
        cmd.extend(["--test", target])
    cmd.extend(argv[end:])
    sys.exit(subprocess.run(cmd).returncode)


if __name__ == "__main__":
    main(sys.argv[1:])
