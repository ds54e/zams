#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Check an external OSDI and PDK installation against the provenance SBOM.

Run with --root DIR, where DIR contains the inventory directories below.
Coverage includes both missing pins and unexpected files. Metadata describes
upstream sources and licenses. No libraries are loaded or pins updated.
The v0.59 default warns. Use --strict for the v0.60 fail-closed gate.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import sys


SBOM = Path(__file__).with_name("provenance.json")
# Scan independently of the SBOM so dropping an entry cannot hide a new model.
# The runtime tree contains shared objects with platform-specific suffixes.
SCOPES = {
    "osdi": (".osdi",),
    "bin": (".osdi",),
    "openvaf-rt": None,
    "pdk_signoff_v045": (".osdi", ".mod", ".spice", ".lib", ".inc", ".scs"),
}
UNKNOWN = {"", "NONE", "NOASSERTION", "UNKNOWN", "TBD"}


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def pins(path):
    data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
    if not isinstance(data, dict) or data.get("schema") != "zams.provenance/1":
        raise ValueError("expected schema zams.provenance/1")
    entries = data.get("entries")
    if not isinstance(entries, list) or not entries:
        raise ValueError("expected a nonempty entries array")
    result = {}
    for index, entry in enumerate(entries):
        name = entry.get("path") if isinstance(entry, dict) else None
        if not isinstance(name, str) or not name or "\\" in name or "\0" in name:
            raise ValueError(f"entries[{index}] has invalid path {name!r}")
        rel = PurePosixPath(name)
        if (len(rel.parts) < 2 or rel.parts[0] not in SCOPES or ".." in rel.parts
                or rel.as_posix() != name):
            raise ValueError(f"expected a relative inventory path, got {name!r}")
        if name in result:
            raise ValueError(f"duplicate SBOM path {name}")
        result[name] = entry
    return result


def discover(root, warnings):
    files = {}

    def onerror(error):
        warnings.append(f"cannot scan inventory: {error}")

    for directory, suffixes in SCOPES.items():
        base = root / directory
        if base.is_symlink() or (base.exists() and not base.is_dir()):
            warnings.append(f"{directory}: expected a directory without symlinks")
            continue
        if not base.exists():
            continue
        for parent, dirs, names in os.walk(base, onerror=onerror):
            parent = Path(parent)
            for name in sorted(dirs):
                path = parent / name
                if path.is_symlink():
                    dirs.remove(name)
                    warnings.append(f"{path.relative_to(root)}: symlink directory")
            for name in names:
                if suffixes is None or name.lower().endswith(suffixes):
                    path = parent / name
                    files[path.relative_to(root).as_posix()] = path
    return files


def sha256(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected a regular file without symlinks")
    if path.stat().st_size == 0:
        raise ValueError("empty artifact")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def audit(root, manifest):
    warnings = []
    try:
        expected = pins(manifest)
    except (OSError, ValueError) as error:
        warnings.append(f"invalid SBOM: {error}")
        expected = {}
    found = discover(root, warnings)
    files = []
    verified = 0
    # Open only paths discovered under the installation, never an SBOM operand.
    for name in sorted(expected.keys() | found.keys()):
        entry = expected.get(name, {})
        pin = entry.get("sha256")
        problems = []
        if not entry:
            problems.append("unlisted file")
        else:
            if not isinstance(pin, str) or not re.fullmatch("[0-9a-f]{64}", pin):
                problems.append("invalid SHA-256 pin")
                pin = None
            for key in ("license", "upstream_source"):
                value = entry.get(key)
                if not isinstance(value, str) or value.strip().upper() in UNKNOWN:
                    problems.append(f"missing {key}")
        actual = None
        if name not in found:
            problems.append("missing file")
        else:
            try:
                actual = sha256(found[name])
            except (OSError, ValueError) as error:
                problems.append(str(error))
            if actual and pin and actual != pin:
                problems.append(f"SHA-256 mismatch (expected {pin}, got {actual})")
        if problems:
            warnings.append(f"{name}: {', '.join(problems)}")
        else:
            verified += 1
        files.append({"path": name, "sha256": actual, "expected_sha256": pin,
                      "license": entry.get("license"), "upstream_source": entry.get("upstream_source"),
                      "verified": not problems})
    return {"schema": "zams.provenance-check/1", "verified": verified, "total": len(files),
            "files": files, "warnings": sorted(warnings)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--root", type=Path, default=Path.cwd(),
                        help="parent of osdi, bin, openvaf-rt and pdk_signoff_v045 (default cwd)")
    parser.add_argument("--sbom", "--manifest", type=Path, default=SBOM,
                        help="reference JSON (default scripts/provenance.json)")
    parser.add_argument("--strict", action="store_true", help="exit 1 for any coverage gap")
    parser.add_argument("--json", action="store_true", help="include observed hashes in a JSON report")
    args = parser.parse_args()
    report = audit(args.root, args.sbom)
    warnings = report["warnings"]
    if args.json:
        print(json.dumps(report, sort_keys=True))
    else:
        for warning in warnings:
            print(f"warning: {warning}", file=sys.stderr)
        print(f"Provenance: {report['verified']}/{report['total']} verified, {len(warnings)} warnings")
    return int(args.strict and bool(warnings))


if __name__ == "__main__":
    sys.exit(main())
