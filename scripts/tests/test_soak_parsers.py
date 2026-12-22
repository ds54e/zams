#!/usr/bin/env python3
"""Short end-to-end parser soak with the local CLI."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
import soak_parsers as soak


class SoakTests(unittest.TestCase):
    def test_panic_detection(self):
        self.assertEqual(soak.failure(101, b""), "panic")
        self.assertEqual(soak.failure(0, b"thread panicked at x"), "panic")
        self.assertTrue(soak.failure(-11, b""))
        self.assertIsNone(soak.failure(3, b"invalid netlist"))

    def test_plateau_tracks_new_outcomes_only(self):
        budget = soak.Budget(0, 720, 250000, 45)
        with patch.object(soak.time, "monotonic") as clock:
            clock.return_value = 1
            budget.observe("scs", 3, b"zams: /tmp/0/case.scs:2: missing a", None)
            clock.return_value = 40
            budget.observe("scs", 3, b"zams: /tmp/1/case.scs:5: invalid b", None)
            clock.return_value = 50
            self.assertTrue(budget.reserve())
            budget.observe("scs", 3, b"zams: /tmp/2/case.scs:9: missing c", None)
            clock.return_value = 85
            self.assertFalse(budget.reserve())
            self.assertEqual(len(budget.outcomes), 2)
            self.assertEqual(budget.reason, "plateau")

    def test_shared_case_limit(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "soak.json"
            argv = ["soak_parsers.py", "--zams-bin", sys.executable, "--report-json", str(report),
                    "--workers", "4", "--max-cases", "17"]

            def invoke(binary, args, directory, timeout):
                if args[0] == "seed.sp":
                    (directory / "seed.zwf").write_bytes(b"ZAMSWF2\0" * 6)
                return 0, b"", None

            with patch.object(sys, "argv", argv), patch("builtins.print"), \
                    patch.object(soak, "invoke", side_effect=invoke) as run:
                self.assertEqual(soak.main(), 0)
            data = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(run.call_count, 18)
            self.assertEqual(data["cases"], 17)
            self.assertEqual(data["stop_reason"], "max_cases")
            self.assertEqual((data["duration_s"], data["plateau_s"]), (720, 45))

    def test_seed_failures_write_report(self):
        timeout = subprocess.TimeoutExpired("zams", 10, stderr=b"stalled")
        empty = subprocess.CompletedProcess("zams", 0, stdout=b"", stderr=b"")
        for result, reason in [(timeout, "timeout"), (empty, "missing or invalid seed waveform")]:
            with self.subTest(reason=reason), tempfile.TemporaryDirectory() as tmp:
                report = Path(tmp) / "soak.json"
                argv = ["soak_parsers.py", "--zams-bin", sys.executable, "--report-json", str(report)]
                with patch.object(sys, "argv", argv), patch("builtins.print"), \
                        patch.object(subprocess, "run", side_effect=[result]):
                    self.assertEqual(soak.main(), 1)
                data = json.loads(report.read_text(encoding="utf-8"))
                self.assertEqual(data["cases"], 0)
                self.assertEqual(data["failures"][0]["error"], reason)

    def test_five_seconds(self):
        binary = soak.default_binary()
        if not binary.exists():
            subprocess.run(["cargo", "build", "--offline", "--locked", "-p", "zams-cli",
                            "--bin", "zams"], cwd=soak.ROOT, check=True)
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp) / "soak.json"
            result = subprocess.run(
                [sys.executable, str(SCRIPTS / "soak_parsers.py"), "--duration-s", "5",
                 "--workers", "2", "--seed", "42", "--report-json", str(report),
                 "--zams-bin", str(binary.resolve())],
                capture_output=True, text=True, timeout=25,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            data = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(data, json.loads(result.stdout))
            self.assertEqual((data["seed"], data["workers"], data["panics"]), (42, 2, 0))
            self.assertEqual(data["failures"], [])
            self.assertEqual(data["stop_reason"], "duration")
            self.assertEqual(data["max_cases"], 250000)
            self.assertGreaterEqual(data["elapsed_s"], 5)
            self.assertEqual(set(data["by_format"]), set(soak.FORMATS))
            self.assertEqual(data["cases"], sum(data["by_format"].values()))


if __name__ == "__main__":
    unittest.main()
