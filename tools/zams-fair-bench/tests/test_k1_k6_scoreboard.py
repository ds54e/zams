"""Offline harness checks and an optional release-fast end-to-end smoke."""

import contextlib
import hashlib
import io
import json
import math
import os
import struct
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import k1_k6_scoreboard as bench


SCRIPT = Path(bench.__file__).resolve()
TARGET = Path(os.getenv("CARGO_TARGET_DIR", SCRIPT.parents[2] / "target"))
ZAMS = os.getenv("ZAMS_BIN") or TARGET / "release-fast" / "zams"
ENGINES = {s: {"path": s, "binary_sha256": s * 64, "engine": "zams"} for s in "AB"}


def invoke(*args):
    return subprocess.run([sys.executable, SCRIPT, *args], capture_output=True, text=True)


class DeckTests(unittest.TestCase):
    def test_pinned_inputs(self):
        for key in bench.IDS:
            for portable in (False, True):
                with self.subTest(key=key, portable=portable):
                    case = bench.generate(key, portable)
                    self.assertEqual(case, bench.generate(key, portable))
                    manifest = bench.manifest(case)
                    for name, data in case.files.items():
                        digest = hashlib.sha256(data.encode("ascii")).hexdigest()
                        self.assertEqual(digest, manifest["files_sha256"][name])
                        if name.endswith(".sp"):
                            self.assertTrue(data.startswith(key + " "))
                            self.assertTrue(data.endswith("\n.end\n"))
                            self.assertEqual(data.count("\n.end\n"), 1)
                    if case.analysis == "tran":
                        self.assertIn(".tran ", case.files[key + ".sp"])
                        self.assertTrue(case.probes and case.stop_s > case.gap_s > 0)

    def test_circuit_contents(self):
        rc = bench.k1().files["K1.sp"]
        self.assertEqual(rc.count("\nCg"), 4096)
        self.assertEqual(rc.count("\nCx"), 63**2)
        sram = bench.k2().files["K2.sp"]
        self.assertEqual(sram.count("\nM"), 6 * 4 * 16)
        self.assertEqual(sram.count("\nVbl"), 16)
        self.assertIn("Dfree", bench.k3().files["K3.sp"])
        self.assertIn("Kpkg Lp Lg", bench.k4().files["K4.sp"])
        self.assertIn("Bamp", bench.k5().files["K5.sp"])
        self.assertIn(".sp lin", bench.k5().files["K5_ports.sp"])
        self.assertIn("k6_runner.py", bench.k6().files)
        self.assertIn("--mode", bench.commands(bench.k6(), ENGINES["B"], 1)[0])
        self.assertIn("qphb", bench.commands(bench.k5(), ENGINES["B"], 1)[0])

    def test_manifest_covers_auxiliary_files(self):
        case = bench.k5()
        files = dict(case.files)
        files["K5_ports.sp"] = files["K5_ports.sp"].replace("25", "26")
        with self.assertRaisesRegex(ValueError, "pinned manifest"):
            bench.manifest(replace(case, files=files))

    def test_ngspice_uses_common_transient_and_declared_threads(self):
        args = bench.parse_args(["--dry-run", "--baseline-bin", "ngspice",
                                 "--ngspice-mode", "klu", "--threads", "1,4,8"])
        with patch.object(subprocess, "run", side_effect=AssertionError):
            plan = bench.scoreboard(args, [])
        self.assertEqual(len(plan["planned_commands"]), 6 * 3 * 2)
        self.assertTrue(all(c["analysis"] == "tran" for c in plan["manifest"]))
        for key in bench.IDS:
            deck = bench.ngspice_deck(bench.generate(key, True), 8, "klu")
            self.assertIn("set num_threads=8", deck)
            self.assertIn(".option klu", deck)
            self.assertIn("write $rawfile", deck)


class TimingTests(unittest.TestCase):
    def test_default_abba_and_real_execution_order(self):
        order = bench.schedule(bench.parse_args([]).pairs)
        self.assertEqual(order, "ABBAABBAABBA")
        calls = []

        def observe(case, binary, threads, argv, timeout):
            calls.append((threads, argv[0][0]))
            return len(calls), bench.Observation({"gain_db": 6.0}, binary["path"])

        with patch.object(bench, "measure", side_effect=observe):
            rows = bench.run_case(bench.k5(), ENGINES, [1, 4], order, 5)
        self.assertEqual(calls, [(n, side) for n in (1, 4) for side in order])
        self.assertEqual(rows[0]["baseline"]["wall_ns"], [1, 4, 5, 8, 9, 12])
        self.assertEqual(rows[0]["candidate"]["wall_ns"], [2, 3, 6, 7, 10, 11])
        self.assertEqual(rows[0]["speedup"]["ratios"], [1/2, 4/3, 5/6, 8/7, 9/10, 12/11])
        self.assertTrue(rows[1]["determinism"]["hash_1t_eq_4t"])

    def test_type_7_quartiles_and_block_bounds(self):
        a, b = [10, 20, 90, 40, 50, 60], [2, 10, 9, 10, 50, 4]
        s = bench.paired_stats(a, b)
        self.assertEqual(s["ratios"], [5, 2, 10, 4, 1, 15])
        self.assertEqual((s["q1"], s["median"], s["q3"], s["iqr"]), (2.5, 4.5, 8.75, 6.25))
        self.assertEqual(bench.paired_stats(a, b), s)
        self.assertLessEqual(s["bootstrap_95"][0], s["median"])
        self.assertGreaterEqual(s["bootstrap_95"][1], s["median"])
        one = bench.paired_stats([12, 4], [3, 2])
        self.assertIsNone(one["bootstrap_95"])
        self.assertEqual((one["paired_min"], one["paired_max"]), (2, 4))

    def test_bad_samples_do_not_get_ratios(self):
        for samples in ([], [1], [1, 0], [1, -3], [1, math.nan], [1, math.inf]):
            with self.assertRaises(ValueError):
                bench.paired_stats([1, 2], samples)

    def test_late_repeat_or_thread_drift_stops_comparison(self):
        ok = (100, bench.Observation({"gain_db": 6.0}, "old"))
        drift = (100, bench.Observation({"gain_db": 6.0}, "new"))
        for index in (2, 3, 4, 5):
            with self.subTest(index=index), patch.object(bench, "measure", side_effect=[ok]*index + [drift]):
                with self.assertRaisesRegex(ValueError, "determinism FAIL"):
                    bench.run_case(bench.k5(), ENGINES, [1, 4], "ABBA", 5)


def ramp(extra=()):
    # Independently constructed 540 ps and 530 ps ramps on accepted steps.
    def value(ps):
        return min(1.0, max(0.0, (ps - 340) / 400))

    rows = [(ps * 1e-12, value(ps), value(ps + 10)) for ps in range(0, 2001, 5)]
    return sorted(rows + list(extra))


def raw(rows, date="today"):
    header = (f"Title: K1\nDate: {date}\nPlotname: Transient Analysis\nFlags: real\n"
              f"No. Variables: 3\nNo. Points: {len(rows)}\nVariables:\n"
              "0 time time\n1 v(out) voltage\n2 v(n2080) voltage\nBinary:\n")
    return header.encode() + b"".join(struct.pack("=ddd", *row) for row in rows)


class AccuracyTests(unittest.TestCase):
    def test_wave_hash_ignores_header_but_preserves_signed_zero(self):
        rows = ramp()
        case = bench.k1()
        a = bench.read_wave(case, raw(rows))
        b = bench.read_wave(case, raw(rows, "yesterday"))
        self.assertEqual(a.digest, b.digest)
        rows[0] = (0, -0.0, 0)
        self.assertNotEqual(a.digest, bench.read_wave(case, raw(rows)).digest)

    def test_only_one_grid_contains_spike(self):
        case = bench.k1()
        a = bench.read_wave(case, raw(ramp()))
        b = bench.read_wave(case, raw(ramp([(801e-12, 1, 0.9995)])))
        check = bench.compare(case, a, b)
        self.assertAlmostEqual(check["max_abs_err"], 0.0005)
        self.assertAlmostEqual(check["rel_err"], 0.0005)
        bad = bench.read_wave(case, raw(ramp([(801e-12, 1, 0.99)])))
        for left, right in ((a, bad), (bad, a)):
            with self.assertRaisesRegex(ValueError, "accuracy FAIL peak"):
                bench.compare(case, left, right)

    def test_malformed_and_dead_reference_rejected(self):
        rows = ramp()
        good = raw(rows)
        for data in (b"", good[:-1], good + b"x", raw(rows[:-1]),
                     raw([rows[0]] + rows), raw(rows[:5] + rows[10:]),
                     raw([(0, math.nan, 0)] + rows[1:]),
                     good.replace(b"v(n2080)", b"v(other)"),
                     raw([(t, 0, 0) for t, _, _ in rows])):
            with self.assertRaises(ValueError):
                bench.read_wave(bench.k1(), data)

    def test_metric_failures_and_analytic_rf_gates(self):
        for name, value in (("lower_iip3_dbm", 6.5), ("yield_57_5ps", 0.875),
                            ("ir_drop_v", 0.055), ("delay2_ps", 38)):
            a = bench.Observation({name: value}, "a")
            b = bench.Observation({name: value + 1}, "b")
            with self.assertRaisesRegex(ValueError, "accuracy FAIL"):
                bench.compare(bench.k5(), a, b)
        with self.assertRaisesRegex(ValueError, "iip3"):
            bench.check_amp({}, "lower", 6.02, 10, 12.5)
        with self.assertRaisesRegex(ValueError, "s11"):
            bench.check_ports({}, 1e9, [0j] * 4)
        with self.assertRaises(ValueError):
            bench.table('{"columns":["x"],"rows":[[NaN]]}', 1)

    def test_portable_rf_uses_both_sidebands_and_both_port_directions(self):
        # Solve the two voltage dividers independently of the ABCD checks.
        jw_c = 2j * math.pi * 1e9 * 2e-12
        forward = 1 / (1/50 + jw_c)
        reverse = 1 / (1/75 + jw_c)
        d = reverse / (50 + reverse)
        voltages = ((25 + forward) / (75 + forward), forward / (75 + forward), d*2/3, d)
        w = {node: [] for node in ("time", "out", "a", "b", "c", "d")}
        for i in range(4097):
            phase = 2 * math.pi * i / 2048
            x = 0.03 * (math.sin(10 * phase) + math.sin(11 * phase))
            w["time"].append(i * 1e-8 / 2048)
            w["out"].append(2*x - 6*x**3)
            for name, voltage in zip("abcd", voltages):
                w[name].append(voltage.real * math.sin(10*phase) + voltage.imag * math.cos(10*phase))
        metrics = bench.dft_metrics(w)
        for side in ("lower", "upper"):
            self.assertAlmostEqual(metrics[side + "_iip3_dbm"], 6.45, delta=0.01)
        w["c"] = w["d"]
        with self.assertRaisesRegex(ValueError, "s12"):
            bench.dft_metrics(w)

    def test_event_log_requires_every_transition(self):
        data = json.dumps({"command": "cosim", "status": "COMPLETED", "exit_code": 0,
                           "summary": {"committed_trajectory_hash": "0"*16},
                           "runs": [{"results": {"v(out)": 1.0}}]})
        events = []
        for i in range(21):
            t = 0 if i == 0 else 57 + (i-1)*200
            for port, direction in (("clk", "a2d"), ("drive", "d2a"), ("sense", "a2d")):
                edge = t + (38 if t and port == "sense" else 0)
                bit = (i % 2) ^ (port == "sense")
                events.append(f"{edge}.0000000000000000 {direction} {port} {bit}\n")
        log = "".join(events).encode()
        self.assertEqual(bench.event_observation(data, log).metrics["delay20_ps"], 38)
        for bad in (log.split(b"\n", 1)[1], log.replace(b"drive 1", b"drive 0")):
            with self.assertRaises(ValueError):
                bench.event_observation(data, bad)


class ReportTests(unittest.TestCase):
    def test_dry_run_no_binary_no_claims_and_create_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = ["--dry-run", "--zams-bin", "/missing/zams", "--deck-dir", root / "inputs",
                    "--out-json", root / "plan.json", "--out-md", root / "plan.md"]
            output = invoke(*args)
            self.assertEqual(output.returncode, 0, output.stderr)
            doc = json.loads((root / "plan.json").read_text())
            self.assertEqual(doc["status"], "DRY_RUN")
            self.assertEqual(doc["order"], "ABBA" * 3)
            self.assertEqual(doc["results"], [])
            self.assertNotIn("speedup", str(doc))
            self.assertIn("DRY_RUN", (root / "plan.md").read_text())
            self.assertEqual([x["workload"] for x in doc["manifest"]], list(bench.IDS))
            for item in doc["manifest"]:
                for name, digest in item["files_sha256"].items():
                    self.assertEqual(bench.sha256((root / "inputs" / name).read_bytes()), digest)
            self.assertNotEqual(invoke(*args).returncode, 0)
            self.assertEqual(json.loads((root / "plan.json").read_text()), doc)

    def test_invalid_budget_or_selector(self):
        for flag, value in (("--pairs", "0"), ("--threads", "4,4"), ("--threads", "0"),
                            ("--timeout", "nan"), ("--cases", "K1,K1"), ("--cases", "K7")):
            with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                bench.parse_args([flag, value])

    def test_rendered_observations(self):
        args = bench.parse_args(["--cases", "K1", "--pairs", "1", "--threads", "1",
                                 "--baseline-bin", "A", "--zams-bin", "B"])
        sample = bench.read_wave(bench.k1(), raw(ramp()))
        with patch.object(bench, "inspect_binary", side_effect=[ENGINES["B"], ENGINES["A"]]), \
                patch.object(bench, "measure", side_effect=[(n, sample) for n in (80, 40, 50, 150)]):
            report = bench.scoreboard(args, ["example"])
        text = bench.render_json(report)
        self.assertEqual(text, bench.render_json(report))
        doc = json.loads(text)
        row = doc["results"][0]
        self.assertEqual(doc["argv"], ["example"])
        self.assertEqual(row["speedup"]["median"], 2.5)
        self.assertEqual(row["baseline"]["wall_ns"], [80, 150])
        self.assertEqual(row["candidate"]["wall_ms"]["median"], 45 / 1e6)
        self.assertTrue(row["accuracy"]["pass"])
        self.assertIsNone(row["determinism"]["hash_1t_eq_4t"])
        md = bench.render_markdown(report)
        self.assertIn("2.500× [2.000, 3.000]", md)
        self.assertIn("PASS | unmeasured", md)
        self.assertEqual(md, bench.render_markdown(report))

    def test_broken_children_or_accuracy_failure_never_publish(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "good").write_bytes(raw(ramp()))
            (root / "bad").write_bytes(raw(ramp([(801e-12, 0.99, 1)])))

            def emit(name):
                return f"import shutil; shutil.copyfile({str(root / name)!r}, 'wave.raw')"

            paths = [root / "board.json", root / "board.md"]
            cli = ["scoreboard", "--pairs", "1", "--cases", "K1", "--baseline-bin", "A",
                   "--timeout", "0.5", "--out-json", str(paths[0]), "--out-md", str(paths[1])]
            for code, error in (("raise SystemExit(4)", "exited 4"),
                                ("import time; time.sleep(10)", "timed out"),
                                ("pass", "wave.raw"), (emit("bad"), "accuracy FAIL"),
                                (emit("good") + "; print('Error: aborted')", "Error: aborted")):
                def command(case, binary, threads):
                    return [[sys.executable, "-c", emit("good") if binary["path"] == "A" else code]]

                stderr, stdout = io.StringIO(), io.StringIO()
                with self.subTest(error=error), patch.object(sys, "argv", cli), \
                        patch.object(bench, "inspect_binary", side_effect=[ENGINES["B"], ENGINES["A"]]), \
                        patch.object(bench, "commands", side_effect=command), \
                        contextlib.redirect_stderr(stderr), contextlib.redirect_stdout(stdout):
                    self.assertEqual(bench.main(), 1)
                    self.assertIn(error, stderr.getvalue())
                    self.assertEqual(stdout.getvalue(), "")
                    self.assertFalse(any(path.exists() for path in paths))

    def test_klu_requires_confirmation_even_on_zero_exit(self):
        binary = {"engine": "ngspice", "mode": "klu"}
        with self.assertRaisesRegex(ValueError, "did not confirm KLU"):
            bench.measure(bench.k3(), binary, 1, [[sys.executable, "-c", "pass"]], 5)


class LiveTests(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("ZAMS_BIN") or Path(ZAMS).is_file(),
                         "set CARGO_TARGET_DIR for release-fast or supply ZAMS_BIN")
    def test_all_six_native_cases(self):
        result = invoke("--zams-bin", ZAMS, "--pairs", "1", "--threads", "1")
        self.assertEqual(result.returncode, 0, result.stderr)
        doc = json.loads(result.stdout)
        self.assertTrue(doc["self_comparison"])
        self.assertEqual(doc["status"], "PASS")
        self.assertIn("Same binary", result.stderr)
        self.assertEqual([r["workload"] for r in doc["results"]], list(bench.IDS))
        for row in doc["results"]:
            self.assertEqual(row["accuracy"]["max_abs_err"], 0)
            self.assertIsNone(row["determinism"]["hash_1t_eq_4t"])
            self.assertEqual(row["baseline"]["result_sha256"], row["candidate"]["result_sha256"])
            self.assertEqual(len(row["candidate"]["wall_ns"]), 2)
        self.assertIn("lower_iip3_dbm", doc["results"][4]["candidate"]["metrics"])
        self.assertIn("delay20_ps", doc["results"][5]["candidate"]["metrics"])


if __name__ == "__main__":
    unittest.main()
