#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Verify the rules used for a binary against its Git history (R3.4).

Supply the full embedded commit ID, a repository-relative rules path and
a JSON manifest containing rules_hash_commit and rules_file_sha256.
The checked-out rules must be clean and identical to the pinned blob.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate manifest key {key!r}")
        result[key] = value
    return result


def verify(repo, binary_git_sha, rules_file, rules_hash_commit, rules_file_sha256):
    """Return a result/3 CausalRulesLock only after all checks succeed."""
    path = PurePosixPath(rules_file)
    if (path.is_absolute() or not path.parts or ".." in path.parts
            or "\\" in rules_file or path.as_posix() != rules_file):
        raise ValueError("expected a repository-relative rules file")
    if not isinstance(rules_file_sha256, str) or not re.fullmatch("[0-9a-f]{64}", rules_file_sha256):
        raise ValueError("invalid rules_file_sha256")

    # Use the named checkout and actual commit graph, even under a Git hook
    # or in a repository with local replacement refs or grafts.
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    env.update(GIT_GRAFT_FILE=os.devnull, GIT_NO_LAZY_FETCH="1")

    def git(*args):
        process = subprocess.run(
            ["git", "--no-replace-objects", "--literal-pathspecs",
             "-c", "core.commitGraph=false", "-c", "advice.graftFileDeprecated=false", *args],
            cwd=repo, env=env, capture_output=True,
        )
        if process.returncode:
            if args[0] == "merge-base" and process.returncode == 1:
                raise ValueError("rules_hash_commit is not an ancestor of binary_git_sha")
            detail = process.stderr.decode(errors="replace").strip()
            raise ValueError(f"git {args[0]} failed: {detail}")
        return process.stdout

    repo = Path(os.fsdecode(git("rev-parse", "--show-toplevel").rstrip(b"\n")))
    oid_length = len(git("rev-parse", "--verify", "HEAD").strip())
    for name, oid in (("rules_hash_commit", rules_hash_commit), ("binary_git_sha", binary_git_sha)):
        if (not isinstance(oid, str) or len(oid) != oid_length or not re.fullmatch("[0-9a-f]+", oid)
                or git("cat-file", "-t", oid) != b"commit\n"):
            raise ValueError(f"expected a full commit ID for {name}")
    git("merge-base", "--is-ancestor", rules_hash_commit, binary_git_sha)

    # Read the pinned blob independently. A later clean checkout might
    # contain different rules whose hash matches a substituted manifest.
    entry = git("ls-tree", "-z", rules_hash_commit, "--", rules_file)
    if not entry.startswith((b"100644 blob ", b"100755 blob ")):
        raise ValueError("expected a regular rules file at rules_hash_commit")
    blob = git("cat-file", "blob", f"{rules_hash_commit}:{rules_file}")
    if hashlib.sha256(blob).hexdigest() != rules_file_sha256:
        raise ValueError("rules SHA-256 mismatch at rules_hash_commit")

    git("ls-files", "--error-unmatch", "--", rules_file)
    if git("status", "--porcelain=v1", "--", rules_file):
        raise ValueError("dirty rules file")
    current = repo / path
    if current.resolve(strict=True) != current or not current.is_file():
        raise ValueError("expected a regular rules file without symlinks")
    if current.read_bytes() != blob:
        raise ValueError("checked-out rules differ from the pinned blob")

    return {
        "rules_hash_sha256": rules_file_sha256,
        "rules_hash_commit": rules_hash_commit,
        "binary_git_sha": binary_git_sha,
        "ancestor_verified": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--binary-git-sha", required=True)
    parser.add_argument("--rules-file", required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--json", action="store_true", help="emit the verified result/3 rules_lock")
    args = parser.parse_args()
    try:
        manifest = json.loads(args.manifest.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
        if not isinstance(manifest, dict) or set(manifest) != {"rules_hash_commit", "rules_file_sha256"}:
            raise ValueError("expected rules_hash_commit and rules_file_sha256 in manifest")
        lock = verify(args.repo, args.binary_git_sha, args.rules_file, **manifest)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    print(json.dumps(lock, separators=(",", ":")) if args.json else "PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
