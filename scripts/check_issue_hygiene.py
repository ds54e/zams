#!/usr/bin/env python3
"""Check public issue records and reject GitHub auto-close references."""

import argparse
from decimal import Decimal, DecimalException, InvalidOperation
import json
from pathlib import Path
import re
import subprocess
import sys


AUTO_CLOSE = re.compile(
    r"(?i)\b(fix(e[sd])?|close[sd]?|resolve[sd]?)\b\s*:?\s*"
    r"(https?://(www\.)?github\.com/[\w.-]+/[\w.-]+/issues/|([\w.-]+/[\w.-]+)?(#|GH-))\d+"
)
INTERNAL = re.compile(r"w\d{2}-s|dot-worker|(?:slot|lane)\s*:", re.IGNORECASE)
MANIFEST = "issue-manifest.jsonl"
LEDGER = "golden-ledger.jsonl"
MANIFEST_FIELDS = {
    "id", "priority", "repro", "cluster", "blocks_proof", "golden_impact",
    "test_fn", "fixture_path", "pr", "milestone", "verified_on", "demotion_rationale",
}
LEDGER_FIELDS = {
    "observable", "old", "expected", "source", "tolerance", "new", "issue_ids", "reviewer",
}


def check_text(text, origin):
    match = AUTO_CLOSE.search(text)
    if match:
        line = text.count("\n", 0, match.start()) + 1
        raise ValueError(f"{origin}:{line}: auto-close reference {match[0]!r}, use Refs instead")


def check_commit_range(revisions):
    base, _, tip = revisions.partition("..")
    if not base or base.startswith("-") or tip != "HEAD":
        raise ValueError("expected a commit range BASE..HEAD")
    # Keep bodies intact and never match a keyword across commit boundaries.
    log = subprocess.check_output([
        "git", "log", "-z", "--format=%H%n%B", "--no-notes", "--end-of-options", revisions, "--",
    ])
    for entry in log.decode("utf-8", errors="replace").split("\0"):
        if entry:
            commit, _, message = entry.partition("\n")
            check_text(message, commit)


def issue_id(value):
    return type(value) is int and value > 0


def check_manifest(row):
    unknown = row.keys() - MANIFEST_FIELDS
    if unknown:
        raise ValueError(f"unknown manifest fields: {', '.join(sorted(unknown))}")
    if not issue_id(row.get("id")):
        raise ValueError("id must be a positive issue number")
    if row.get("priority") not in ("P0", "P1", "P2"):
        raise ValueError("priority must be P0, P1 or P2")


def number(value):
    """Treat quoted numbers like JSON numbers, while allowing textual observations."""
    if type(value) is int:
        return value
    if isinstance(value, str) and value.strip():
        try:
            value = Decimal(value)
        except InvalidOperation:
            return None
    if not isinstance(value, Decimal) or not value.is_finite():
        raise ValueError("expected a finite number or non-empty text")
    return value


def check_ledger(row):
    if row.keys() != LEDGER_FIELDS:
        fields = sorted(row.keys() ^ LEDGER_FIELDS)
        raise ValueError(f"missing or unexpected ledger fields: {', '.join(fields)}")
    if row["source"] not in ("analytic", "ngspice"):
        raise ValueError("source must be an independent oracle (analytic or ngspice)")
    for field in ("observable", "reviewer"):
        if not isinstance(row[field], str) or not row[field].strip():
            raise ValueError(f"{field} must be non-empty text")
    ids = row["issue_ids"]
    if not isinstance(ids, list) or not ids or not all(map(issue_id, ids)):
        raise ValueError("issue_ids must list positive issue numbers")
    tolerance = number(row["tolerance"])
    if tolerance is None or tolerance < 0:
        raise ValueError("tolerance must be a non-negative number")
    values = [number(row[key]) for key in ("old", "expected", "new")]
    if all(value is None for value in values):
        return
    if None in values:
        raise ValueError("old, expected and new must all be numeric or all be text")
    old, expected, new = values
    if abs(new - expected) >= abs(old - expected):
        raise ValueError("new must be strictly closer to expected than old")


def unique_fields(pairs):
    row = dict(pairs)
    if len(row) != len(pairs):
        raise ValueError("duplicate JSON field")
    return row


def invalid_constant(token):
    raise ValueError(f"invalid JSON number {token}")


def check_jsonl(path, validate):
    with path.open(encoding="utf-8") as lines:
        for index, line in enumerate(lines, start=1):
            try:
                row = json.loads(line, object_pairs_hook=unique_fields, parse_float=Decimal,
                                 parse_constant=invalid_constant)
                if not isinstance(row, dict):
                    raise ValueError("expected a JSON object")
                # Inspect decoded strings too, including escaped keys and nested values.
                if INTERNAL.search(line) or INTERNAL.search(json.dumps(row, default=str)):
                    raise ValueError("internal routing marker in public data")
                if validate:
                    validate(row)
            except (ValueError, DecimalException) as error:
                raise ValueError(f"{path}:{index}: {error}") from error


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--check-text", metavar="FILE", action="append", default=[],
                        help="read a commit message, PR title or body (use - for stdin)")
    parser.add_argument("--check-manifest", type=Path, metavar="FILE", help="validate issue JSONL")
    parser.add_argument("--check-ledger", type=Path, metavar="FILE", help="validate golden JSONL")
    parser.add_argument("--check-commit-range", metavar="BASE..HEAD", help="check full commit messages")
    args = parser.parse_args()
    if not any(vars(args).values()):
        parser.error("specify at least one check")

    for name in args.check_text:
        content = sys.stdin.read() if name == "-" else Path(name).read_text(encoding="utf-8")
        check_text(content, name)
    for path, validate, partner in ((args.check_manifest, check_manifest, LEDGER),
                                    (args.check_ledger, check_ledger, MANIFEST)):
        if path:
            check_jsonl(path, validate)
            # Either standalone check protects both public files against leaks.
            sibling = path.with_name(partner)
            if sibling not in (args.check_manifest, args.check_ledger) and sibling.exists():
                check_jsonl(sibling, None)
    if args.check_commit_range is not None:
        check_commit_range(args.check_commit_range)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"issue hygiene: {error}")
