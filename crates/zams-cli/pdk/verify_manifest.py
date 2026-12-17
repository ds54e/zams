# SPDX-License-Identifier: Apache-2.0
"""Validate the certification inputs at their installed (possibly relocated) paths."""
import hashlib
import json
from pathlib import Path
import sys

bundle = Path(sys.argv[1])
manifest = bundle / "pdk_manifest.json"
try:
    entries = json.loads(manifest.read_text())["osdi_libraries"]
except FileNotFoundError:
    sys.exit(f"{manifest}: missing PDK manifest")
# Older bundles have a retired slot. Never load or require that binary.
files = [entry["file"] for entry in entries]
expected = list(sys.argv[2:])
ecl = "bsim4_ecl.osdi"
if ecl not in files:
    expected.remove(ecl)
    if "bsim4.osdi" in files:
        expected.append("bsim4.osdi")
if sorted(files) != sorted(expected):
    sys.exit(f"{manifest}: OSDI library inventory mismatch")
for entry in entries:
    if entry["file"] == "bsim4.osdi":
        continue
    path = bundle / "osdi" / entry["file"]
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != entry["sha256"]:
        sys.exit(f"{path}: SHA-256 mismatch: expected {entry['sha256']}, got {actual}")
    if entry["file"] == ecl and [d["name"] for d in entry["descriptors"]] != ["bsim4_ecl"]:
        sys.exit(f"{path}: expected bsim4_ecl descriptor")
print("installed" if ecl in files else "build")
