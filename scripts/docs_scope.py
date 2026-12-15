#!/usr/bin/env python3
"""Fail-closed classifier for docs-only public exports and CI runs.

Reads `git diff-tree -r --raw -z --no-renames --no-abbrev` output from stdin
(or a file passed via --diff-file) and an allowlist file (always read from the
previous public tree). Exits 0 and prints `DOCS_ONLY=true` ONLY if:
  - >= 1 changed entry exists,
  - EVERY entry has status `M`, old mode `100644`, new mode `100644`,
  - EVERY path is an exact match in the allowlist.
Any other file, status (A/D/R/C/T), mode change, empty diff, or parse error
fails closed with exit 1 and prints `DOCS_ONLY=false`.
"""
import argparse
import sys
from pathlib import Path


def fail(reason: str) -> None:
    print("DOCS_ONLY=false")
    print(f"docs_scope: {reason}", file=sys.stderr)
    sys.exit(1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--allowlist", required=True, help="Path to docs_only_paths.txt")
    ap.add_argument("--diff-file", default=None, help="Optional file containing raw -z diff-tree output (default: stdin)")
    args = ap.parse_args()

    try:
        allow_lines = Path(args.allowlist).read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        fail(f"cannot read allowlist: {exc}")

    allowlist = {line.strip() for line in allow_lines if line.strip() and not line.strip().startswith("#")}
    if not allowlist:
        fail("empty allowlist")

    try:
        if args.diff_file is not None:
            raw = Path(args.diff_file).read_bytes()
        else:
            raw = sys.stdin.buffer.read()
    except OSError as exc:
        fail(f"cannot read diff input: {exc}")

    if not raw:
        fail("empty diff")

    parts = raw.split(b"\0")
    if parts[-1] != b"":
        fail("malformed NUL-terminated diff-tree output")
    parts.pop()

    if len(parts) < 2 or len(parts) % 2 != 0:
        fail(f"unexpected NUL record count: {len(parts)}")

    count = 0
    for i in range(0, len(parts), 2):
        meta = parts[i].decode("utf-8", errors="strict")
        path = parts[i + 1].decode("utf-8", errors="strict")
        if not meta.startswith(":"):
            fail(f"invalid diff-tree metadata header: {meta!r}")
        fields = meta[1:].split()
        if len(fields) != 5:
            fail(f"invalid diff-tree metadata fields: {meta!r}")
        old_mode, new_mode, _old_sha, _new_sha, status = fields
        if status != "M":
            fail(f"disallowed status {status!r} for {path}")
        if old_mode != "100644" or new_mode != "100644":
            fail(f"disallowed mode {old_mode}->{new_mode} for {path}")
        if path not in allowlist:
            fail(f"path not in docs-only allowlist: {path}")
        count += 1

    if count == 0:
        fail("zero changed entries")

    print("DOCS_ONLY=true")
    sys.exit(0)


if __name__ == "__main__":
    main()
