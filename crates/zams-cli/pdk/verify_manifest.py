# SPDX-License-Identifier: Apache-2.0
"""Validate the certification inputs at their installed (possibly relocated) paths."""
import hashlib
import json
from pathlib import Path
import sys

bundle = Path(sys.argv[1])
manifest = bundle / "pdk_manifest.json"
entries = json.loads(manifest.read_text())["osdi_libraries"]
if sorted(entry["file"] for entry in entries) != sorted(sys.argv[2:]):
    sys.exit(f"{manifest}: OSDI library inventory mismatch")
for entry in entries:
    path = bundle / "osdi" / entry["file"]
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != entry["sha256"]:
        sys.exit(f"{path}: SHA-256 mismatch: expected {entry['sha256']}, got {actual}")
