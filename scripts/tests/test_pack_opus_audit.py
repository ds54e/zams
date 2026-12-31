# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: zams contributors
"""Exercise the audit CLI against real Git history and faults in disposable clones."""

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]
PACKER = "scripts/pack_opus_audit.sh"
BASE = "5a73dea7b188545538179fae2125b44d5acfc998"
HEAD = "e6e508b52bd7fdc7c92cdf8339499967d090de45"
TAIL = "5d8e018844ec52d71e7395279363fa48a1f490392faa5487a7f05aa82b325026"
FILES = ["MANIFEST.json", "commits.txt", "diffstat.txt", "invariants.txt",
         "remerge.diff", "t3_summary.txt", "tests.delta"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


class PackOpusAudit(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.repo = Path(tmp.name) / "repo"
        self.out = Path(tmp.name) / "packet"
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
        self.env.update(LC_ALL="C", TZ="UTC", GH_TOKEN="must-never-appear-in-packet")
        subprocess.run(["git", "clone", "-q", "--shared", "--no-checkout", ROOT, self.repo],
                       env=self.env, check=True)
        self.git("checkout", "-q", "--detach", HEAD)
        self.git("config", "user.name", "Audit fixture")
        self.git("config", "user.email", "fixture@example.invalid")
        self.git("config", "commit.gpgsign", "false")

    def git(self, *args):
        return subprocess.check_output(["git", *args], cwd=self.repo, env=self.env)

    def commit(self, message="Seed a fault"):
        self.git("add", "-A")
        self.git("commit", "-q", "--allow-empty", "-m", message)
        return self.git("rev-parse", "HEAD").decode().strip()

    def pack(self, base=HEAD, head=HEAD, *extra, error=None):
        result = subprocess.run([ROOT / PACKER, "--base", base, "--head", head,
                                 "--out", self.out, *extra], cwd=self.repo, env=self.env,
                                capture_output=True, timeout=300)
        self.assertEqual(result.stdout, b"")
        self.assertNotIn(self.env["GH_TOKEN"].encode(), result.stderr)
        if error:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr.decode())
            if error != "already exists":
                self.assertFalse(self.out.exists())
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertCountEqual([p.name for p in self.out.iterdir()], [*FILES, "SHA256SUMS"])
        files = {name: (self.out / name).read_bytes() for name in FILES}
        self.assertNotIn(self.env["GH_TOKEN"].encode(), b"".join(files.values()))
        sums = "".join(f"{sha(files[name])}  {name}\n" for name in sorted(files))
        self.assertEqual((self.out / "SHA256SUMS").read_text(), sums)
        return files

    def test_live_release_range(self):
        # The helpers must see HEAD's snapshot even when the caller has BASE checked out.
        self.git("checkout", "-q", "--detach", BASE)
        files = self.pack(BASE, HEAD)
        self.assertEqual(self.git("rev-parse", "HEAD").strip(), BASE.encode())
        self.assertEqual(self.git("status", "--porcelain"), b"")
        info = json.loads(files["MANIFEST.json"])
        self.assertEqual(info["running_packer_sha256"], sha((ROOT / PACKER).read_bytes()))
        self.assertEqual(info["scripts"][PACKER], dict(base_sha256=None, head_sha256=None, status="NEW"))
        self.assertEqual(info["timestamp"], self.git("show", "-s", "--format=%cI", HEAD).decode().strip())
        self.assertTrue({"git", "cargo", "rustc", "python"} <= info["toolchain"].keys())
        checks = ["scripts/check_invariants.sh", "scripts/check_workspace_dag.py",
                  "scripts/check_test_migration_ledger.py", "scripts/check_docs.sh"]
        report = files["invariants.txt"].decode()
        for label, rev in (("base", BASE), ("head", HEAD)):
            self.assertEqual(info[label], rev)
            self.assertEqual(info[label + "_tree"], self.git("rev-parse", rev + "^{tree}").decode().strip())
            self.assertIn(f"{label} JumpSolve SHA-256: {TAIL}", report)
            self.assertIn(f"{label} Cargo.lock lines=65 external-3=", report)
            self.assertIn(f"{label} workspace: zams-api zams-cli zams-detmath zams-osdi zams-solve zams-vams", report)
            for path in checks:
                self.assertEqual(info["scripts"][path][label + "_sha256"], sha(self.git("show", rev + ":" + path)))
        for path in checks:
            self.assertEqual(info["scripts"][path]["status"], "CHANGED" if path == checks[-1] else "MATCH")
            self.assertIn("$ " + path, report)
        self.assertIn("sealed docs git diff --exit-code: 0", report)
        self.assertIn("README.md git diff --exit-code: 0", report)
        self.assertIn("Test migration ledger OK: 14208 -> 14383", report)
        self.assertIn("$ reuse lint" if shutil.which("reuse") else "reuse lint: not installed", report)
        self.assertEqual(report.count("exit=0\n"), 4 + bool(shutil.which("reuse")))
        span = BASE + ".." + HEAD
        log = self.git("log", "--format=%H %P | %an <%ae> | %s", span)
        self.assertTrue(files["commits.txt"].startswith(log))
        self.assertIn(b"auto-close keywords (subjects and bodies): 0", files["commits.txt"])
        self.assertEqual(files["diffstat.txt"], self.git("diff", "--stat", span))
        merges = self.git("rev-list", "--merges", span).decode().splitlines()
        self.assertEqual(files["remerge.diff"], b"".join(self.git("show", "--remerge-diff", m) for m in merges))
        self.assertIn(b"remerge CONFLICT", files["remerge.diff"])
        self.assertIn(b"No --t3-dir", files["t3_summary.txt"])
        self.assertIn(b"#[ignore] attribute delta", files["tests.delta"])
        self.assertIn(b"[[test]] / integration binary inventory delta", files["tests.delta"])
        self.assertTrue(files["tests.delta"].endswith(self.git("diff", "--no-renames", "--binary", span)))

    def test_new_packer_changed_helper_and_t3(self):
        shutil.copy2(ROOT / PACKER, self.repo / PACKER)
        helper = "scripts/check_invariants.sh"
        with (self.repo / helper).open("a") as out:
            out.write('\necho "head helper ${GH_TOKEN-unset}"\n')
        with (self.repo / "crates/zams-api/Cargo.toml").open("a") as out:
            out.write('\n[[test]]\nname = "fixture"\npath = "tests/fixture.rs"\n')
        path = self.repo / "crates/zams-api/tests/fixture.rs"
        path.parent.mkdir(exist_ok=True)
        path.write_text("#[test]\n#[ignore]\nfn fixture() {}\n")
        t3 = self.out.parent / "t3"
        (t3 / "nested").mkdir(parents=True)
        (t3 / "nested/result").write_bytes(self.env["GH_TOKEN"].encode())
        head = self.commit()
        self.git("checkout", "-q", "--detach", HEAD)
        files = self.pack(HEAD, head, "--t3-dir", t3)
        scripts = json.loads(files["MANIFEST.json"])["scripts"]
        self.assertEqual(scripts[PACKER]["status"], "NEW")
        self.assertEqual(scripts[PACKER]["head_sha256"], sha((ROOT / PACKER).read_bytes()))
        self.assertEqual(scripts[helper]["status"], "CHANGED")
        self.assertIn(b"head helper unset\nexit=0", files["invariants.txt"])
        self.assertIn(sha(self.env["GH_TOKEN"].encode()).encode(), files["t3_summary.txt"])
        self.assertIn(b"nested/result", files["t3_summary.txt"])
        summary = files["tests.delta"].split(b"Full diff")[0]
        for marker in (b"+#[ignore]", b"+ zams-api [[test]]", b"+ zams-api fixture"):
            self.assertIn(marker, summary)

    def test_deleted_test(self):
        path = self.repo / "crates/zams-api/src/tests/manifest.rs"
        prefix, _, rest = path.read_text().partition("#[test]\nfn parses_typed_content_and_defaults")
        self.assertTrue(rest)
        path.write_text(prefix + rest.split("\n}\n", 1)[1])
        self.pack(head=self.commit(), error="check_invariants.sh failed")

    def test_extra_external_dependency(self):
        with (self.repo / "Cargo.lock").open("a") as out:
            out.write('\n[[package]]\nname = "extra"\nversion = "1"\nsource = "registry+fixture"\n'
                      'checksum = "' + "0" * 64 + '"\n')
        self.pack(head=self.commit(), error="Cargo.lock")

    def test_lock_size_must_match_workspace_roster(self):
        lock = self.repo / "Cargo.lock"
        legacy = lock.read_bytes()
        current = (ROOT / "Cargo.lock").read_bytes()
        for invalid in (legacy + b"\n" * 5, current.replace(b'zams-pattern', b'zams-api')):
            lock.write_bytes(invalid)
            self.pack(head=self.commit(), error="head Cargo.lock")

    def test_sealed_document(self):
        with (self.repo / "docs/status.md").open("a") as out:
            out.write("\nseed\n")
        self.pack(head=self.commit(), error="sealed docs")

    def test_auto_close(self):
        for message in ("Fixes #123", "Subject\n\nReSoLvEs #123"):
            with self.subTest(message=message):
                head = self.commit(message)
                self.pack(head=head, error="auto-close")
                self.git("checkout", "-q", "--detach", HEAD)

    def test_dirty_worktree(self):
        path = self.repo / "untracked"
        path.touch()
        self.pack(error="dirty")
        self.git("add", path.name)
        self.pack(error="dirty")
        self.git("reset", "-q", "HEAD", "--", path.name)
        path.unlink()
        (self.repo / "VERSION").write_text("dirty")
        self.pack(error="dirty")

    def test_abbreviated_sha(self):
        self.pack(base=HEAD[:12], error="40-hex")
        self.pack(head=HEAD[:12], error="40-hex")

    def test_other_preconditions(self):
        self.pack(head=BASE, error="not an ancestor")
        self.pack(base=self.git("rev-parse", "HEAD^{tree}").decode().strip(), error="40-hex")
        self.pack(HEAD, HEAD, "--manifest", "HEAD:moves.json", error="together")
        self.out.mkdir()
        self.pack(error="already exists")
        self.assertEqual(list(self.out.iterdir()), [])

    def test_jump_tail_and_marker(self):
        path = self.repo / "crates/zams-solve/src/linear.rs"
        original = path.read_text()
        path.write_text(original + "\n")
        self.pack(head=self.commit(), error="JumpSolve tail SHA-256 mismatch")
        path.write_text(original.replace("enum JumpSolve {", "enum Missing {"))
        self.pack(head=self.commit(), error="JumpSolve marker")

    def test_unsigned_manifest(self):
        self.pack(HEAD, HEAD, "--manifest", "HEAD:moves.json", "--signer-fingerprint", "A" * 40,
                  error="check_test_migration_ledger.py failed")


if __name__ == "__main__":
    unittest.main()
