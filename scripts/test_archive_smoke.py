# SPDX-License-Identifier: Apache-2.0
"""Exercise the native archive contract without a Cargo build or installed PDK."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from scripts import archive_smoke as smoke


class ArchiveSmoke(unittest.TestCase):
    sha = "0123456789abcdef" * 2 + "01234567"

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(tmp.name)
        self.root = Path(tmp.name)
        self.home = self.root / "cold home"
        self.home.mkdir()
        self.version = "zams " + (smoke.ROOT / "VERSION").read_text()
        self.reports = {
            "demo": {"schema": "zams.result/3", "git_sha": self.sha},
            "pdk": {"schema": "zams.result/3",
                    "summary": {"ok": False, "error": "no OSDI engines installed"}},
            "check": {"schema": "zams.result/3", "status": "PASS", "verdict": "PASS"},
        }
        self.threads = []
        self.csv = "source_value,v(out)\n0,0\n2,1\n2,1\n1,0.5\n0,0\n"
        self.sweeps = dict.fromkeys(("1", "4", "8"), self.csv)
        self.exits = {}
        self.digest = self.root / "cross-os-digest-linux-x86_64.txt"

    def cli(self, argv, *, cwd, env, **kwargs):
        self.assertEqual(cwd, self.root)
        self.assertEqual(env["HOME"], env["USERPROFILE"])
        self.assertEqual(env["HOME"], str(self.home))
        self.assertNotIn("ZAMS_OSDI_DIR", env)
        self.assertNotIn("ZAMS_CACHE_DIR", env)
        _, cmd, *args = argv
        code, error = self.exits.get(cmd, 0), ""
        if cmd == "--version":
            output = self.version + "\n"
        elif cmd in self.reports:
            self.assertEqual(args, {"demo": ["--json"], "pdk": ["doctor", "--json"],
                                    "check": ["--erc", "inverter.sp", "--json"]}[cmd])
            output = json.dumps(self.reports[cmd])
        elif cmd == "dc":
            self.assertEqual(args[:-1], ["--netlist", smoke.DIVIDER, "--probe", "v(out)", "--threads"])
            self.threads.append(args[-1])
            output = self.sweeps[args[-1]]
        elif cmd == "peak.sp" or "peak.sp" in args:
            code = int("PWL" in Path("peak.sp").read_text())
            output, error = json.dumps({"violated": bool(code)}), ".assert" if code else ""
        elif "inverter.sp" in args:
            output = '{"violated": false, "value": 1.2}'
        else:
            self.assertIn("rc.sp", args)
            output = "time,v(out)\n" + "0,0\n" * 50
        return subprocess.CompletedProcess(argv, code, output, error)

    def exercise(self, sha=sha, target="linux-x86_64"):
        with patch.dict(os.environ, ZAMS_OSDI_DIR="foreign", ZAMS_CACHE_DIR="foreign"), \
                patch.object(subprocess, "run", side_effect=self.cli):
            smoke.smoke(self.root / "zams", self.root, str(self.home), sha, target)

    def test_digest_uses_only_the_measured_csv(self):
        self.exercise()
        self.assertEqual(self.threads, ["1", "4", "8"])
        digest = hashlib.sha256(self.csv.encode()).hexdigest()
        self.assertEqual(self.digest.read_bytes(), f"{digest}  linux-x86_64\n".encode())

    def test_smoke_without_digest(self):
        self.exercise(target=None)
        self.assertEqual(self.threads, ["1"])
        self.assertFalse(self.digest.exists())

    def test_wrong_version_and_invalid_sha(self):
        for sha in ("", "a" * 39, "g" * 40, "a" * 41, "0" * 40, "f" * 40):
            with self.subTest(sha=sha), self.assertRaises(SystemExit):
                self.exercise(sha=sha)
        self.version += "-rc.0"
        with self.assertRaisesRegex(SystemExit, "Unexpected version"):
            self.exercise()

    def test_dirty_commit_is_not_a_release(self):
        self.version += f" {self.sha}-dirty"
        with self.assertRaisesRegex(SystemExit, "Unexpected version"):
            self.exercise()

    def test_requires_result_schema_and_exact_fields(self):
        for cmd in self.reports:
            with self.subTest(cmd=cmd), patch.dict(self.reports[cmd], schema="zams.result/2"):
                with self.assertRaisesRegex(SystemExit, "expected zams.result/3"):
                    self.exercise()
        for cmd, fields in [
            ("demo", {"git_sha": None}), ("demo", {"git_sha": self.sha[:7]}),
            ("pdk", {"summary": {"ok": 0, "error": "no OSDI engines installed"}}),
            ("pdk", {"summary": {"ok": False, "error": "different error"}}),
            ("check", {"status": "INCONCLUSIVE"}), ("check", {"verdict": "FAIL"}),
        ]:
            with self.subTest(fields=fields), patch.dict(self.reports[cmd], fields), self.assertRaises(SystemExit):
                self.exercise()
        with self.assertRaisesRegex(SystemExit, "invalid JSON"):
            smoke.result("{", "demo")
        self.assertFalse(self.digest.exists())

    def test_nonzero_exit_is_fatal_even_with_expected_json(self):
        for cmd in self.reports:
            with self.subTest(cmd=cmd), patch.dict(self.exits, {cmd: 1}), self.assertRaisesRegex(
                    SystemExit, "expected 0, got 1"):
                self.exercise()

    def test_rejects_wrong_sweep_or_any_thread_mismatch(self):
        for threads in self.sweeps:
            with self.subTest(threads=threads), patch.dict(self.sweeps, {threads: "different\n"}):
                with self.assertRaisesRegex(SystemExit, "divider"):
                    self.exercise()
        self.assertFalse(self.digest.exists())


if __name__ == "__main__":
    unittest.main()
