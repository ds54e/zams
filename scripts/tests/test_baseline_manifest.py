"""Synthetic timing and determinism evidence for the baseline gate."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from scripts import check_baseline_manifest as baseline


def circuit():
    threads = [1, 4, 8, 16]
    return {
        "device_cards": 12,
        "mna_unknowns": 7,
        "binary_sha256": "a" * 64,
        "netlist_sha256": "B" * 64,
        "threads": threads,
        "records": {
            str(count): {
                "accepted_steps": 100,
                "trajectory_hash": "0123456789abcdef",
                "runs": [
                    {"wall_s": 10 * scale, "t_step_s": 8 * scale, "t_setup_s": scale,
                     "t_smooth_step_s": 6 * scale, "t_event_proj_s": 2 * scale, "t_io_s": scale}
                    for scale in (2, 1, 3)
                ],
            }
            for count in threads
        },
        "shares_8t": {"s": 0.6, "e": 0.2, "r": 0.2, "f": 0.25, "c": 0.125},
        "targets": {"s_star_smooth": 1.2307692307692308, "s_star_step": 1.1962616822429908,
                    "s_star_e2e": 1.1510791366906477},
        "reference": {"classification": "DUAL_EXTERNAL", "engine_disagreement_ps": 0.2,
                      "digital_code_diff": 0},
    }


class BaselineManifest(unittest.TestCase):
    def setUp(self):
        self.data = {"schema": "zams.baseline/1", "tiers": {t: circuit() for t in baseline.TIERS}}
        self.tier = self.data["tiers"]["T2"]
        self.records = self.tier["records"]
        self.run = self.records["4"]["runs"][1]

    def reject(self, message):
        with self.assertRaisesRegex(ValueError, message):
            baseline.validate_manifest(self.data)

    def cli(self, *args, error=None):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "manifest.json"
            path.write_text(json.dumps(self.data), encoding="utf-8")
            result = subprocess.run([sys.executable, baseline.__file__, path, *args],
                                    text=True, capture_output=True)
            self.assertEqual(result.returncode, 1 if error else 0, result.stderr)
            if error:
                self.assertIn(error, result.stderr)

    def test_all_tiers_and_thread_medians(self):
        self.records.pop("16")
        self.tier["threads"].pop()
        for record in self.records.values():
            record.update(trajectory_hash="A" * 64, accepted_steps=1)
        result = baseline.validate_manifest(self.data)
        self.assertEqual(result["T2"][8]["wall_s"], 20)
        self.assertEqual(result["T3"][16]["t_step_s"], 16)
        self.cli("--public")

    def test_selection_is_explicit(self):
        self.data["tiers"] = {"T2": self.tier, "T0": circuit()}
        self.cli(error="expected exactly")
        self.cli("--tiers", "T0,T2")
        for selection in ("", "T2,T0,T4", "T2,T2,T0"):
            self.cli("--tiers", selection, error="selection")

    def test_schema_and_provenance(self):
        self.data["schema"] = "other"
        self.reject("schema|baseline/1")
        self.data["schema"] = "zams.baseline/1"
        for key in ("device_cards", "mna_unknowns", "binary_sha256", "netlist_sha256"):
            value = self.tier.pop(key)
            self.reject(key)
            for bad in (0, -1, True, 1.5, "a" * 63, "g" * 64):
                self.tier[key] = bad
                self.reject(key)
            self.tier[key] = value

    def test_missing_and_duplicate_threads(self):
        for bad in ([1, 4], [4, 8], [1, 4, 8, 8], [True, 4, 8]):
            self.tier["threads"] = bad
            self.reject("threads must include")
        self.tier["threads"] = [1, 4, 8]
        self.reject("records must match threads")

    def test_matching_1t_and_8t_records_cannot_omit_4t(self):
        self.tier["threads"] = [1, 8]
        self.tier["records"] = {key: self.records[key] for key in ("1", "8")}
        self.reject("threads must include 1, 4 and 8")

    def test_hash_and_steps_must_match(self):
        for bad in ("A" * 16, "X" * 16, "F" * 32, None):
            self.records["1"]["trajectory_hash"] = bad
            self.reject("trajectory_hash")
        self.records["1"].update(self.records["8"])
        for bad in (0, True, 101):
            self.records["8"]["accepted_steps"] = bad
            self.reject("accepted_steps")

    def test_censoring_requires_a_common_completed_prefix(self):
        self.tier["right_censored_24h"] = True
        self.data["tiers"]["T3"]["right_censored_24h"] = True
        baseline.validate_manifest(self.data)
        self.records["16"]["accepted_steps"] = 101
        self.reject("accepted_steps mismatch")
        for record in self.records.values():
            record["accepted_steps"] = 99
        self.reject(">= 100")

    def test_censoring_scope_and_boolean(self):
        for tier, value in (("T0", True), ("T1", True), ("T2", 1), ("T3", "false")):
            self.data["tiers"][tier]["right_censored_24h"] = value
            self.reject("right_censored")
            self.data["tiers"][tier]["right_censored_24h"] = False

    def test_outlier_cannot_hide_behind_median(self):
        for io in (0.8, 1.2, 1.3, 0.5):
            self.run["t_io_s"] = io
            self.reject("T2: 4T: run 2: unattributed")
        self.run["t_io_s"] = 1.19999
        baseline.validate_manifest(self.data)

    def test_step_is_checked_separately(self):
        self.run["t_step_s"] += 1e-9
        baseline.validate_manifest(self.data)
        self.run["t_step_s"] += 1e-9
        self.reject("t_step_s")

    def test_invalid_times_and_sample_count(self):
        for key in list(self.run):
            original = self.run.pop(key)
            self.reject(key)
            for value in (float("nan"), float("inf"), -0.01, False):
                self.run[key] = value
                self.reject(key)
            self.run[key] = original
        self.run["wall_s"] = 0
        self.reject("wall_s")
        self.records["4"]["runs"].pop()
        self.reject("three timing runs")

    def test_shares_must_follow_8t_medians(self):
        self.tier["shares_8t"].update(s=0.5, e=0.3)
        self.reject("s must equal")
        self.tier["shares_8t"].update(s=0.6, e=0.2, c=1.1)
        self.reject("phase shares")

    def test_preregistered_targets_and_caps(self):
        targets = self.tier["targets"]
        for key in targets:
            original = targets[key]
            targets[key] = 1
            self.reject(key)
            targets[key] = original
        self.tier["shares_8t"].update(f=1, c=1)
        self.tier["targets"] = dict.fromkeys(targets, 1.5)
        baseline.validate_manifest(self.data)

    def test_zero_step_target_is_undefined(self):
        for run in self.records["8"]["runs"]:
            run.update(t_step_s=0, t_smooth_step_s=0, t_event_proj_s=0, t_setup_s=run["wall_s"] - run["t_io_s"])
        self.tier["shares_8t"].update(s=0, e=0, r=1)
        self.tier["targets"].update(s_star_step=None, s_star_e2e=1)
        baseline.validate_manifest(self.data)
        self.tier["targets"]["s_star_step"] = 1
        self.reject("null")

    def test_reference_ladder_and_disputes(self):
        ref = self.tier["reference"]
        for label in ("DUAL_EXTERNAL", "SINGLE_EXTERNAL", "LADDER_INCOMPLETE",
                      "SELF_CONVERGED_PLUS_CONE_EXTERNAL"):
            ref["classification"] = label
            baseline.validate_manifest(self.data)
        for label in ("REFERENCE_DISPUTED", "OTHER"):
            ref["classification"] = label
            self.reject("classification")
        ref.update(classification="DUAL_EXTERNAL", engine_disagreement_ps=0.20001)
        self.reject("disagreement")
        ref.update(engine_disagreement_ps=0.1, digital_code_diff=1)
        self.reject("digital code")
        del ref["digital_code_diff"]
        self.reject("digital_code_diff")

    def test_null_disagreement_requires_fewer_than_two_full_engines(self):
        ref = self.tier["reference"]
        ref["engine_disagreement_ps"] = None
        self.reject("engine_disagreement_ps")
        for label in ("SINGLE_EXTERNAL", "LADDER_INCOMPLETE", "SELF_CONVERGED_PLUS_CONE_EXTERNAL"):
            ref["classification"] = label
            baseline.validate_manifest(self.data)
        del ref["engine_disagreement_ps"]
        self.reject("engine_disagreement_ps")

    def test_supplied_disagreement_is_always_bounded(self):
        ref = self.tier["reference"]
        for label in baseline.REFERENCES:
            for value in (False, "0", -0.01, 0.20001, float("inf"), float("nan")):
                with self.subTest(label=label, value=value):
                    ref.update(classification=label, engine_disagreement_ps=value)
                    self.reject("disagreement")

    def test_public_scans_decoded_text_including_keys(self):
        for token in ("Desktop" + "-GPU", "dot-" + "worker", "dot-" + "dev", "." + "farm", "/" + "home/"):
            self.tier["notes"] = [{token: "internal"}]
            self.cli("--public", error="private")
        self.cli()


if __name__ == "__main__":
    unittest.main()
