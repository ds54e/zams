"""Fast live-CLI harness tests. Set ZAMS_BIN to exercise all six real workflows."""

import contextlib
import io
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

BENCH = Path(__file__).resolve().parents[1] / "bench"
sys.path.insert(0, str(BENCH))
import k1_k6_live_cli as live


class TimingTests(unittest.TestCase):
    def test_three_complete_blocks_and_ratio_of_medians(self):
        calls = []

        def observe(side):
            calls.append(side)
            return side

        # A = 1,3 and B = 1,9 in each block. Median(A/B) would give 2/3.
        times = []
        now = 0
        for elapsed in [1, 1, 9, 3] * 3:
            times.extend([now, now + elapsed])
            now += elapsed
        with patch.object(live.time, "perf_counter", side_effect=times):
            timing, a, b = live.abba(3, lambda: observe("A"), lambda: observe("B"))
        self.assertEqual("".join(calls), "ABBAABBAABBA")
        self.assertEqual((a, b), ("A", "B"))
        self.assertEqual(timing["baseline"]["samples_s"], [1, 3] * 3)
        self.assertEqual(timing["candidate"]["samples_s"], [1, 9] * 3)
        self.assertEqual(timing["speedup"], 2 / 5)

    def test_quartiles_are_inclusive_even_for_one_pair(self):
        s = live.stats([9, 1])
        self.assertEqual((s["min_s"], s["q1_s"], s["median_s"], s["q3_s"], s["max_s"]),
                         (1, 3, 5, 7, 9))
        self.assertEqual(s["iqr_s"], 4)
        self.assertEqual(live.stats([7, 1, 3, 90, 2, 4])["iqr_s"], 4)
        for samples in ([], [1], [1, 0], [-1, 1], [1, float("inf")], [float("nan"), 1]):
            with self.subTest(samples=samples), self.assertRaises(ValueError):
                live.stats(samples)
        with self.assertRaises(ValueError):
            live.schedule(0)

    def test_rejects_late_divergence_on_either_side(self):
        for side in ("A", "B"):
            changed = Mock(side_effect=[b"same"] * 5 + [b"different"])
            stable = Mock(return_value=b"same")
            arms = (changed, stable) if side == "A" else (stable, changed)
            with self.subTest(side=side), self.assertRaisesRegex(ValueError, "nondeterministic"):
                live.abba(3, *arms)


class SemanticTests(unittest.TestCase):
    def test_rpc_checks_intermediate_samples_on_every_turn(self):
        cold, replies = Mock(), []
        for r in live.EDITS:
            rows = [(0, 0, 1, 0), (1e-9, r, 1, -1), (1.6e-9, r, 1, 0)]
            waves = dict(zip(("time", *live.TURN_PROBES), map(list, zip(*rows))))
            metrics = {"samples": 3, "final": dict(zip(live.TURN_PROBES, rows[-1][1:]))}
            replies.append({"waveforms": waves, "analysis": "tran", "metrics": metrics})

        def wave(deck, probes, *flags):
            r = int(flags[flags.index("--set") + 1].split("=")[1])
            return [(0, 0, 1, 0), (1e-9, r, 1, -1), (1.6e-9, r, 1, 0)]

        cold.wave.side_effect = wave
        replies[30]["waveforms"]["i(v1)"][1] = -1.0000000000000002
        with patch.object(live, "session", return_value=replies), \
                self.assertRaisesRegex(ValueError, "RPC parity failed at bias=2300"):
            live.k1(cold, Mock(), 1)

    def test_delta_requires_complete_certified_waveform(self):
        cold = [[i * 1e-9] + [0.] * 8 for i in range(9)]
        cold[4][1:3] = [0.45, 0.5]
        table = {"columns": [{"name": n} for n in ("time_s", *live.ISLAND_PROBES)],
                 "total_rows": 9, "rows": [r[:] for r in cold], "truncated": False}
        summary = {"certified": True, "mode": "incremental", "fallback_reason": None,
                   "dirty_partitions": 1, "reused_partitions": 8, "changed_blocks": ["x0"],
                   "samples": 9, "tstop_s": 8e-9, "endpoints": dict.fromkeys(live.ISLAND_PROBES, 0.)}
        doc = {"schema": "zams.result/2", "command": "delta", "status": "COMPLETED",
               "exit_code": 0, "truncated": False, "checks": [], "diagnostics": [],
               "summary": summary, "runs": [{"table": table}]}
        table["rows"][3][8] = 1e-10
        self.assertEqual(live.check_delta(json.dumps(doc), cold)["max_abs_error_v"], 1e-10)
        for obj, change in [(summary, {"reused_partitions": 0}), (summary, {"certified": False}),
                            (table, {"truncated": True}), (doc, {"status": "FAIL"})]:
            with self.subTest(change=change), patch.dict(obj, change), self.assertRaises(ValueError):
                live.check_delta(json.dumps(doc), cold)
        table["rows"][3][8] = 1.01e-10
        with self.assertRaisesRegex(ValueError, "waveform parity"):
            live.check_delta(json.dumps(doc), cold)

    def test_pass_verdict_alone_is_insufficient_for_opt(self):
        doc = {"schema": "zams.result/2", "command": "opt", "status": "PASS",
               "exit_code": 0, "truncated": False, "checks": [], "diagnostics": [],
               "summary": {"method": "dbo", "converged": False}}
        with self.assertRaisesRegex(ValueError, "converge"):
            live.optimum(json.dumps(doc), "dbo")

    def test_fd_counts_all_dc_calls_until_target(self):
        def divider(cli, top, bot):
            return 0.6 + (top - 1000) * 1e-4, -0.0005

        with patch.object(live, "dc", side_effect=divider) as dc:
            solution = live.fd_size(Mock())
        self.assertEqual(dc.call_count, 6)
        self.assertEqual(solution["evaluations"], dc.call_count)
        self.assertAlmostEqual(solution["parameters"]["top"], 1000)

    def test_pvt_rejects_an_incorrect_nonlimiting_corner(self):
        margins = [0.05] + [0.1] * 7
        pvt = {"constraint_margins": {f"corner[{i}]": m for i, m in enumerate(margins)},
               "initial_objective": -0.05, "objective": 0.05, "parameters": {"r": 1.0},
               "evaluations": 2, "circuit_evaluations": 16}
        pvt["constraint_margins"].update({"r": 0.5, "corner[6]": 0.09})
        outputs = {"pvt": b"same", "sigma": b"same"}
        with patch.object(live, "grid", return_value=(1, margins, 0.5, 7)), \
                patch.object(live, "robust_size", return_value=outputs), \
                patch.object(live, "optimum", side_effect=[pvt, {}]), \
                self.assertRaisesRegex(ValueError, "PVT corner certificate"):
            live.k4(Mock(), Mock(threads=1), 1)

    def test_rejects_sensitivity_fallback_and_mislabelled_axes(self):
        payload = {"analysis": "tran", "probes": ["v(out)"], "fallback": "", "values": [0.3],
                   "work": {"taped": 1, "plain": 0, "accepted": 3, "adjoints": 1, "fd": 0},
                   "parameters": [{"name": "p0", "value": live.PARAMETERS["p0"],
                                   "method": "adjoint", "derivatives": [1]}]}
        doc = {"schema": "zams.sens.design/1", "status": "UNKNOWN", "payload": payload}
        for obj, change in [(payload, {"fallback": "unsupported"}), (payload["work"], {"fd": 2}),
                            (payload["work"], {"adjoints": 2}),
                            (payload["parameters"][0], {"name": "p1"}),
                            (payload["parameters"][0], {"method": "fd"})]:
            with self.subTest(change=change), patch.dict(obj, change), self.assertRaises(ValueError):
                live.sensitivities(Mock(return_value=json.dumps(doc)), ["p0"], "tran")

    def test_thread_check_covers_unmodified_bytes_for_each_command(self):
        streams = {k: b'{"value":0}\n' for k in ("sim", "delta", "opt")}
        for key in streams:
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                live.identical(streams, {**streams, key: b'{"value":-0}\n'})


class CommandTests(unittest.TestCase):
    def test_args(self):
        args = live.parse_args([])
        self.assertEqual(args.pairs, 3)
        self.assertEqual(args.cases, ["K1", "K2", "K3", "K4", "K5", "K6"])
        args = live.parse_args(["--cases", "k4, K1", "--pairs", "1", "--threads", "256",
                                "--zams-bin", "new", "--baseline-zams-bin", "old"])
        self.assertEqual((args.cases, args.pairs, args.threads), (["K4", "K1"], 1, 256))
        self.assertEqual((args.zams_bin, args.baseline_zams_bin), ("new", "old"))
        for flags in (["--threads", "0"], ["--threads", "257"], ["--pairs", "0"],
                      ["--pairs", "-1"], ["--pairs", "1.5"], ["--cases", "K1,k1"],
                      ["--cases", "K7"], ["--cases", ""], ["--cases", "K1,"],
                      ["--out-json", "same", "--out-md", "./same"]):
            with self.subTest(flags=flags), contextlib.redirect_stderr(io.StringIO()), \
                    self.assertRaises(SystemExit) as error:
                live.parse_args(flags)
            self.assertEqual(error.exception.code, 2)

    def test_parity_and_command_failure_exit_nonzero_without_reports(self):
        # A real subprocess that either disagrees by one byte or exits 3.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake = root / "fake-zams"
            fake.write_text(f"""#!{sys.executable}
import sys
if sys.argv[1] == '--version':
    print('zams 0.44.0')
elif sys.argv[1] == 'sim':
    print(sys.argv[-1])
elif sys.argv[1] == 'dc':
    sys.exit(3)
else:
    print('same')
""", encoding="utf-8")
            fake.chmod(0o700)
            paths = [root / "out.json", root / "out.md"]
            for case, message in [("K6", "sim 1T/4T byte parity"), ("K3", "dc exited 3")]:
                cmd = [sys.executable, live.__file__, "--zams-bin", fake, "--pairs", "1",
                       "--cases", case, "--out-json", paths[0], "--out-md", paths[1]]
                proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
                self.assertEqual(proc.returncode, 1, proc)
                self.assertIn(message, proc.stderr)
                self.assertNotIn("Traceback", proc.stderr)
                self.assertFalse(any(path.exists() for path in paths))

    @unittest.skipUnless(os.environ.get("ZAMS_BIN"), "set ZAMS_BIN for the live CLI smoke test")
    def test_live_one_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            report, md = Path(tmp) / "scores.json", Path(tmp) / "scores.md"
            cmd = [sys.executable, live.__file__, "--zams-bin", os.environ["ZAMS_BIN"],
                   "--pairs", "1", "--threads", "4", "--out-json", report, "--out-md", md]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            doc = json.loads(report.read_bytes())
            text = md.read_text(encoding="utf-8")
        self.assertEqual((doc["status"], doc["order"], doc["threads"]), ("PASS", "ABBA", 4))
        self.assertTrue(doc["host"]["cpu_model"])
        self.assertTrue(doc["binaries"]["candidate"]["version"].startswith("zams "))
        cases = {}
        for row in doc["results"]:
            name = row["workload"]
            self.assertIn(f"| {name} |", text)
            self.assertEqual(row["status"], "PASS")
            a, b = (row[side]["samples_s"] for side in ("baseline", "candidate"))
            self.assertEqual((len(a), len(b)), (2, 2))
            self.assertEqual(row["speedup"], statistics.median(a) / statistics.median(b))
            cases[name] = row["checks"]
        self.assertEqual(list(cases), list(live.CASES))
        self.assertEqual(cases["K1"]["turns"], 32)
        self.assertEqual(cases["K1"]["max_abs_error"], 0)
        self.assertGreater(cases["K2"]["reused_partitions"], 0)
        self.assertLessEqual(cases["K2"]["max_abs_error_v"], 1e-10)
        self.assertGreater(cases["K3"]["evaluation_speedup"], 1)
        self.assertAlmostEqual(cases["K3"]["dc_replay_v"], 0.6, delta=1e-8)
        self.assertEqual(cases["K4"]["corners"], 8)
        self.assertGreaterEqual(cases["K4"]["beta"], 6)
        self.assertEqual(cases["K5"]["fd_runs"], 48)
        self.assertEqual([s["parameters"] for s in cases["K5"]["scaling"]], [4, 24])
        self.assertEqual(cases["K5"]["max_abs_error"], 0)
        for key, commands in [("K4", {"pvt", "sigma"}), ("K6", {"sim", "delta", "opt"})]:
            self.assertEqual(set(cases[key]["sha256"]), commands)
            for hashes in cases[key]["sha256"].values():
                self.assertEqual(hashes["1T"], hashes["4T"])
                self.assertRegex(hashes["1T"], r"^[0-9a-f]{64}$")
                self.assertIn(hashes["1T"], text)


if __name__ == "__main__":
    unittest.main()
