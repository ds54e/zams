"""Exercise the issue hygiene CLI with disposable inputs."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


SCRIPTS = Path(__file__).resolve().parents[1]
with patch.object(sys, "path", [str(SCRIPTS), *sys.path]):
    import check_issue_hygiene as hygiene


ISSUE = {"id": 1332, "priority": "P0", "cluster": "ticer-shunt"}
GOLDEN = {
    "observable": "v(o)", "old": 0.67, "expected": 0.19, "source": "analytic",
    "tolerance": 0.001, "new": 0.1901, "issue_ids": [1332], "reviewer": "reviewer",
}


class HygieneTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.manifest = self.root / "issue-manifest.jsonl"
        self.ledger = self.root / "golden-ledger.jsonl"
        self.env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}

    def check(self, *args, stdin="", error=None):
        result = subprocess.run(
            [sys.executable, SCRIPTS / "check_issue_hygiene.py", *args],
            cwd=self.root, env=self.env, input=stdin, text=True, capture_output=True, timeout=10,
        )
        self.assertEqual(result.returncode, 1 if error else 0, result.stdout + result.stderr)
        if error:
            self.assertIn(error, result.stderr)
            self.assertNotIn("Traceback", result.stderr)

    def write(self, path, *rows):
        path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")

    def test_checked_in_records(self):
        ci = SCRIPTS.parent / "ci"
        self.check("--check-manifest", ci / "issue-manifest.jsonl",
                   "--check-ledger", ci / "golden-ledger.jsonl")

    def test_auto_close_forms_in_stdin(self):
        for phrase in ("Fixes #123", "close: ds54e/zams#45",
                       "Resolved https://github.com/ds54e/zams/issues/99", "Closes GH-12",
                       "Fix#9", "FIXED : org-name/foo.bar#2", "Closed\n#7",
                       "resolve:\tHTTP://www.github.com/a/b/issues/1", "resolves #5"):
            with self.subTest(phrase=phrase):
                self.check("--check-text", "-", stdin=phrase, error="auto-close")

    def test_neutral_text_and_word_boundaries(self):
        text = "Refs #123\nFix 0-ULP drift\nresolve 2 conflicts\nprefixes #44\nenclosed #99"
        self.check("--check-text", "-", stdin=text)

    def test_file_body_and_combined_checks(self):
        body = self.root / "body"
        body.write_text("Refs #45\n\nWill CLOSE: #45\n", encoding="utf-8")
        self.write(self.ledger)
        self.check("--check-ledger", self.ledger, "--check-text", body, error="body:3:")

    def test_priorities_and_empty_ledger(self):
        self.write(self.manifest, *(dict(ISSUE, id=n + 1, priority=f"P{n}") for n in range(3)))
        self.write(self.ledger)
        self.check("--check-manifest", self.manifest, "--check-ledger", self.ledger)
        for priority in ("P3", "p0", "urgent", None, 1):
            with self.subTest(priority=priority):
                self.write(self.manifest, ISSUE, dict(ISSUE, priority=priority))
                self.check("--check-manifest", self.manifest, error=":2: priority")

    def test_public_fields_only(self):
        for row, error in ((dict(ISSUE, worker="team"), "unknown manifest fields"),
                           ({"id": 1}, "priority"), ({"priority": "P0"}, "id"),
                           (dict(ISSUE, id=True), "id")):
            with self.subTest(row=row):
                self.write(self.manifest, row)
                self.check("--check-manifest", self.manifest, error=error)

    def test_no_routing_in_any_field(self):
        for marker in ("w08-s8", "w04-s1", "w07-s", "dot-worker-04", "slot:s1", "LANE: 4"):
            with self.subTest(marker=marker):
                self.write(self.manifest, dict(ISSUE, repro=f"see {marker} for the deck"))
                self.check("--check-manifest", self.manifest, error="issue-manifest.jsonl:1: internal")
                self.write(self.ledger, dict(GOLDEN, reviewer=marker))
                self.check("--check-ledger", self.ledger, error="golden-ledger.jsonl:1: internal")

    def test_standalone_checks_scan_sibling_including_escaped_markers(self):
        self.write(self.manifest, ISSUE)
        self.ledger.write_text(json.dumps(GOLDEN).replace('"v(o)"', r'"slot\u003as1"'),
                               encoding="utf-8")
        self.check("--check-manifest", self.manifest, error="golden-ledger.jsonl:1: internal")
        self.write(self.ledger, GOLDEN)
        self.manifest.write_text(
            r'{"id":1,"priority":"P1","repro":[{"note":"\u007708-s8"}]}', encoding="utf-8",
        )
        self.check("--check-ledger", self.ledger, error="issue-manifest.jsonl:1: internal")

    def test_invalid_jsonl_and_duplicate_fields(self):
        for text in ("# a comment", "null", "[]", "{", '{"id":1,"priority":"P3","priority":"P0"}',
                     '{"id":1,"priority":"P0","pr":NaN}'):
            with self.subTest(text=text):
                self.manifest.write_text(json.dumps(ISSUE) + "\n" + text, encoding="utf-8")
                self.check("--check-manifest", self.manifest, error="issue-manifest.jsonl:2:")

    def test_independent_sources_and_strict_improvement(self):
        self.write(self.ledger, GOLDEN, dict(GOLDEN, source="ngspice", old=-3, expected=0, new=1))
        self.check("--check-ledger", self.ledger)
        for source in ("zams", "ZAMS", "zams/ngspice", "unknown", None):
            with self.subTest(source=source):
                self.write(self.ledger, dict(GOLDEN, source=source))
                self.check("--check-ledger", self.ledger, error="independent oracle")
        for new in (1, -1, 2, "-1.0", "2e0"):
            with self.subTest(new=new):
                self.write(self.ledger, dict(GOLDEN, old=1, expected=0, new=new, tolerance=5))
                self.check("--check-ledger", self.ledger, error="strictly closer")

    def test_exact_numeric_distances(self):
        self.write(self.ledger, dict(GOLDEN, old=10**30, expected=0, new=10**30 - 1))
        self.check("--check-ledger", self.ledger)
        # A binary floating-point subtraction can make this tie look closer.
        self.write(self.ledger, dict(GOLDEN, old=0.1, expected=0.2, new=0.3))
        self.check("--check-ledger", self.ledger, error="strictly closer")

    def test_ledger_schema_and_text_observations(self):
        self.write(self.ledger, dict(GOLDEN, old="PASS", expected="FAIL", new="FAIL"))
        self.check("--check-ledger", self.ledger)
        for row, error in (({k: v for k, v in GOLDEN.items() if k != "reviewer"}, "reviewer"),
                           (dict(GOLDEN, extra=True), "extra"), (dict(GOLDEN, issue_ids=[]), "issue_ids"),
                           (dict(GOLDEN, tolerance=-1), "tolerance"), (dict(GOLDEN, reviewer=""), "reviewer"),
                           (dict(GOLDEN, new="PASS"), "all be numeric"), (dict(GOLDEN, new=True), "number"),
                           (dict(GOLDEN, new="NaN"), "finite")):
            with self.subTest(row=row):
                self.write(self.ledger, row)
                self.check("--check-ledger", self.ledger, error=error)

    def test_commit_body_before_clean_tip(self):
        messages = b"abc\nRefs #2\n\0def\nSubject\n\nCloses GH-12\n\0"
        with patch.object(subprocess, "check_output", return_value=messages):
            with self.assertRaisesRegex(ValueError, "def:3: auto-close"):
                hygiene.check_commit_range("base..HEAD")

    def test_real_git_range_and_message_boundaries(self):
        def git(*args):
            return subprocess.check_output(["git", *args], cwd=self.root, env=self.env, text=True).strip()

        git("init", "--quiet")
        git("config", "user.name", "Hygiene test")
        git("config", "user.email", "test@example.invalid")
        git("config", "commit.gpgsign", "false")
        for subject in ("Baseline", "#123 remains open", "Fixes"):
            git("commit", "--allow-empty", "--quiet", "-m", subject)
        self.check("--check-commit-range", git("rev-parse", "HEAD~2") + "..HEAD")
        self.check("--check-commit-range", "HEAD..HEAD")
        self.check("--check-commit-range", "missing..HEAD", error="missing")
        self.check("--check-commit-range=--all..HEAD", error="BASE..HEAD")


if __name__ == "__main__":
    unittest.main()
