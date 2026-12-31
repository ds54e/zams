# SPDX-License-Identifier: Apache-2.0
"""Exercise the rules lock against real local commit graphs with equal timestamps."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "check_causal_rules_lock.py"


class CausalRulesLockTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.repo = root / "repo"
        self.repo.mkdir()
        self.manifest = root / "manifest.json"
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
        self.env.update(HOME=str(root), XDG_CONFIG_HOME=str(root), GIT_CONFIG_NOSYSTEM="1")
        for role in ("AUTHOR", "COMMITTER"):
            self.env[f"GIT_{role}_NAME"] = "Test"
            self.env[f"GIT_{role}_EMAIL"] = "test@example.invalid"
            self.env[f"GIT_{role}_DATE"] = "2001-01-01T00:00:00Z"
        self.git("init", "-q", "-b", "main")
        self.git("config", "core.autocrlf", "false")
        self.path = "policy/check [a].json"
        self.rules = self.repo / self.path
        self.rules.parent.mkdir()
        self.rules.write_bytes(b'{"limit":1}\n')
        self.git("add", "policy")
        self.pin = self.commit("pin rules")
        self.digest = hashlib.sha256(self.rules.read_bytes()).hexdigest()
        self.binary = self.commit("build binary")

    def git(self, *args):
        return subprocess.check_output(
            ["git", *args], cwd=self.repo, env=self.env, text=True, timeout=10,
        ).strip()

    def commit(self, message):
        self.git("commit", "-q", "--allow-empty", "-m", message)
        return self.git("rev-parse", "HEAD")

    def check(self, *, pin=None, binary=None, digest=None, error=None, raw=None, as_json=False):
        data = {"rules_hash_commit": self.pin if pin is None else pin,
                "rules_file_sha256": self.digest if digest is None else digest}
        self.manifest.write_text(json.dumps(data) if raw is None else raw, encoding="utf-8")
        args = [sys.executable, SCRIPT, "--repo", self.repo, "--manifest", self.manifest,
                "--binary-git-sha", self.binary if binary is None else binary,
                "--rules-file", self.path]
        if as_json:
            args.append("--json")
        result = subprocess.run(args, cwd=self.repo.parent, env=self.env,
                                text=True, capture_output=True, timeout=10)
        self.assertEqual(result.returncode, 1 if error else 0, result.stdout + result.stderr)
        if error:
            self.assertEqual(result.stdout, "")
            self.assertTrue(result.stderr.startswith("FAIL:"), result.stderr)
            self.assertIn(error, result.stderr)
        elif as_json:
            return json.loads(result.stdout)
        else:
            self.assertEqual(result.stdout, "PASS\n")

    def test_ancestor_and_same_commit_pass(self):
        self.check()
        self.check(binary=self.pin)
        self.assertEqual(self.check(as_json=True), {
            "rules_hash_sha256": self.digest, "rules_hash_commit": self.pin,
            "binary_git_sha": self.binary, "ancestor_verified": True,
        })

    def test_future_and_sibling_fail_even_with_identical_rules(self):
        self.check(pin=self.commit("future"), error="not an ancestor")
        self.git("checkout", "-q", "-b", "sibling", self.pin)
        sibling = self.commit("sibling")
        self.check(pin=sibling, error="not an ancestor")
        self.git("replace", "--graft", self.binary, sibling)
        self.check(pin=sibling, error="not an ancestor")

    def test_mismatch_and_substitution_from_a_later_commit_fail(self):
        self.check(digest="0" * 64, error="SHA-256 mismatch")
        self.rules.write_bytes(b'{"limit":2}\n')
        self.git("add", "policy")
        self.commit("change rules")
        self.check(digest=hashlib.sha256(self.rules.read_bytes()).hexdigest(),
                   error="SHA-256 mismatch")
        self.check(error="differ from the pinned blob")

    def test_missing_or_non_commit_ids_fail(self):
        blob = self.git("rev-parse", f"{self.pin}:{self.path}")
        missing = "0" * len(self.pin)
        self.check(pin=missing, error="cat-file")
        self.check(binary=missing, error="cat-file")
        for bad in ["HEAD", self.pin[:12], "x" * len(self.pin), blob]:
            with self.subTest(oid=bad):
                self.check(pin=bad, error="full commit ID")
                self.check(binary=bad, error="full commit ID")

    def test_corrupt_commit_object_fails(self):
        obj = self.repo / ".git" / "objects" / self.pin[:2] / self.pin[2:]
        obj.unlink()
        obj.write_bytes(b"corrupt")
        self.check(error="git ")

    def test_dirty_staged_deleted_and_untracked_rules_fail(self):
        self.rules.write_bytes(b"edited")
        self.check(error="dirty")
        self.git("add", "policy")
        self.check(error="dirty")
        self.rules.unlink()
        self.check(error="dirty")
        self.git("restore", "--source=HEAD", "--staged", "--worktree", "policy")
        self.git("rm", "-q", "--cached", "-r", "policy")
        self.commit("untrack rules")
        self.check(error="ls-files")

    def test_hidden_worktree_change_fails(self):
        self.git("update-index", "--assume-unchanged", self.path)
        self.rules.write_bytes(b"edited")
        self.check(error="differ from the pinned blob")

    def test_bad_manifest_or_non_literal_path_fails(self):
        self.check(raw="{}", error="expected")
        self.check(raw='{"rules_hash_commit":1,"rules_hash_commit":2}', error="duplicate")
        self.check(digest="invalid", error="invalid rules_file_sha256")
        self.path = "../manifest.json"
        self.check(error="repository-relative")
        self.path = "policy/*"
        self.check(error="regular rules file")


if __name__ == "__main__":
    unittest.main()
