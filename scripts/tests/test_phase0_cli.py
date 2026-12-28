# SPDX-License-Identifier: Apache-2.0
"""Exercise the solver options through the CLI, including process policy and publication."""

import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


DECK = """Phase-0 test
V1 in 0 DC 1 AC 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1p
.tran 1n 3n
.dc V1 0 1 .5
.ac lin 2 1k 2k
.end
"""


@unittest.skipUnless(os.environ.get("ZAMS_BIN"), "set ZAMS_BIN to a matching zams binary")
class Phase0CLI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.binary = Path(os.environ["ZAMS_BIN"]).resolve()
        (self.root / "deck.sp").write_text(DECK)

    def invoke(self, *args, code=0, legacy=None):
        env = os.environ.copy()
        env.pop("ZAMS_OSDI_BATCH", None)
        if legacy is not None:
            env["ZAMS_OSDI_BATCH"] = legacy
        result = subprocess.run([self.binary, *args], cwd=self.root, env=env,
                                text=True, capture_output=True, timeout=30)
        self.assertEqual(result.returncode, code, (args, result.stderr, result.stdout))
        return result

    def check_profile(self, record, command, mode):
        self.assertEqual(record["schema"], "zams.phase0/1")
        self.assertEqual(record["command"], command)
        self.assertEqual(record["batch_mode"], mode)
        self.assertIs(record["osdi_batch"], False if mode == "solo" else None)
        self.assertEqual(record["deck_points"], 1)
        fields = [record[k] for k in ("load_inputs_ns", "plan_ns", "run_ns")]
        self.assertTrue(all(isinstance(n, int) and n >= 0 for n in fields))
        self.assertEqual(sum(fields), record["wall_ns"])

    def test_auto_and_solo_preserve_stdout(self):
        for command in ("sim", "ac", "op", "dc"):
            with self.subTest(command=command):
                args = [command, "deck.sp"]
                if command != "op":
                    args.extend(["--probe", "v(out)"])
                baseline = self.invoke(*args)
                self.assertNotIn("profile_phase0=", baseline.stderr)
                auto = self.invoke(*args, "--profile-phase0", "--batch-mode", "auto", legacy="0")
                self.assertEqual(baseline.stdout, auto.stdout)
                self.check_profile(json.loads(auto.stderr.removeprefix("profile_phase0=")), command, "auto")
                path = self.root / (command + " timing.json")
                solo = self.invoke(*args, "--batch-mode", "solo", "--profile-phase0", path, legacy="1")
                self.assertEqual(baseline.stdout, solo.stdout)
                self.assertNotIn("profile_phase0=", solo.stderr)
                self.check_profile(json.loads(path.read_text()), command, "solo")

    def test_json_and_diagnostics_are_independent(self):
        args = ["--json", "tran", "deck.sp", "--probe", "v(out)"]
        result = self.invoke(*args, "--profile-phase0", "--profile", "--phase-counters")
        self.assertEqual(json.loads(result.stdout)["exit_code"], 0)
        records = [line.split("=", 1)[1] for line in result.stderr.splitlines()
                   if line.startswith("profile_phase0=")]
        self.assertEqual(len(records), 1)
        self.check_profile(json.loads(records[0]), "sim", "auto")
        self.assertIn("startup_timings=", result.stderr)

    def test_batch_selection_is_part_of_checkpoint_identity(self):
        args = ["sim", "deck.sp", "--probe", "v(out)"]
        self.invoke(*args, "--batch-mode", "solo", "--save-state", "state", "--save-at", "1n")
        resume = [*args, "--restart", "state"]
        solo = self.invoke(*resume, "--batch-mode", "solo")
        self.assertEqual(self.invoke(*resume, legacy="0").stdout, solo.stdout)
        self.assertIn("configuration mismatch", self.invoke(*resume, "--batch-mode", "auto", code=3).stderr)

    def test_usage_and_output_collisions(self):
        for extra in (["--batch-mode"], ["--batch-mode", "fast"],
                      ["--batch-mode", "auto", "--batch-mode", "solo"],
                      ["--profile-phase0", "--profile-phase0"]):
            result = self.invoke("op", "deck.sp", "--json", *extra, code=2)
            self.assertEqual(json.loads(result.stdout)["exit_code"], 2)
        self.invoke("op", "deck.sp", "--profile-phase0", "deck.sp", code=6)
        self.assertEqual((self.root / "deck.sp").read_text(), DECK)
        self.invoke("op", "deck.sp", "--profile-phase0", "out.json", "-o", "./out.json", code=2)
        self.assertFalse((self.root / "out.json").exists())
        for command, output in (("sim", "wave.zwf"), ("dc", "sweep.raw"), ("op", "bias.raw")):
            with self.subTest(command=command):
                self.invoke(command, "deck.sp", "--probe", "v(out)", "-o", output,
                            "--profile-phase0", "./" + output, code=6)
                self.assertFalse((self.root / output).exists())
