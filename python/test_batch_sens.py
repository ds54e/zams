"""In-process parameter sweep and operating point adjoint certification."""

import ctypes as ct
import math
from pathlib import Path
import struct
import tempfile
import threading
import unittest
from unittest import mock

if __package__:
    from . import pyzams as z
    from .test_pool import BUDGET, CAPACITY, NOISE, PAD, bits
    from .test_pyzams import DECK
else:
    import pyzams as z
    from test_pool import BUDGET, CAPACITY, NOISE, PAD, bits
    from test_pyzams import DECK


AMPLIFIER = """nonlinear source-degenerated MOS1 amplifier
.param load=2k width=8u length=1u gate=0.85 tail=100
Vdd dd 0 1.8
Vg g 0 DC {gate}
Rload dd out {load}
M1 out g src 0 nch W={width} L={length}
Rs src 0 {tail}
.model nch NMOS (LEVEL=1 VTO=0.42 KP=200u LAMBDA=0.025)
.save v(out)
.op
.end"""

FEEDBACK = """controlled feedback
.param g=0 r=1k
I1 0 out 1m
R1 out 0 {r}
G1 out 0 out 0 {-g}
.save v(out)
.end"""


def sensitivity_bits(rows):
    return [(name, struct.pack("=ddd", row["nominal"], row["sensitivity"], row["normalized"]))
            for name, row in rows.items()]


class BatchTests(unittest.TestCase):
    def test_64_points_all_splits_and_cold_verification(self):
        rc = DECK.replace("AC 1 32", "AC 1 32 PULSE(0 1.25 20n 1n 1n 600n 2u)")
        rc = rc.replace("dec 6 1k 1meg", "lin 257 1k 1meg")
        for deck, key, start, analyses in (
            (rc, "top", 1000, ("op", "dc", "ac", "tran")),
            (PAD.replace("lin 5", "lin 257"), "r", 120, ("sp",)),
            (NOISE, "load", 750, ("noise",)),
        ):
            points = [{key: start + (37 * i % 64) / 3} for i in range(64)]
            expected = {mode: [] for mode in analyses}
            with z.ZamsSession(threads=1) as serial:
                serial.source_text(deck)
                for params in points:
                    serial.patch_params(params)
                    for mode in analyses:
                        expected[mode].append(bits(serial.eval(mode)))
            for mode in analyses:
                self.assertEqual(len(set(expected[mode])), len(points), mode)

            for workers in (1, 2, 4):
                if workers > BUDGET:
                    break
                threads = BUDGET // workers
                with self.subTest(workers=workers, threads=threads, key=key), \
                        z.ZamsSessionPool(deck, workers, threads, max_in_flight=5) as pool:
                    for mode in analyses:
                        plain = pool.sweep_params(iter(points), mode)
                        self.assertEqual([bits(plot) for plot in plain], expected[mode], mode)
                        verified = getattr(pool, "sweep_" + mode)(points, verify_cold=True)
                        self.assertEqual([bits(plot) for plot in verified], expected[mode], mode)
                self.assertEqual(bits(verified[-1]), expected[mode][-1])

    def test_atomic_edits_and_recovery_after_invalid_points(self):
        deck = """joint edits
.param a=3 b=2
V1 in 0 1
R1 in out {1k/(a-b)}
R2 out 0 1k
.save v(out)
.end"""
        with z.ZamsSessionPool(deck, workers=1, max_in_flight=1) as pool:
            original = bits(pool.run_sweep([{}])[0].result)
            # Patching a alone would divide by zero. The batch must commit both.
            self.assertEqual(bits(pool.sweep_op([{"a": 2, "b": 1}])[0]), original)
            for bad in ({"a": 2}, {"a": 1, "b": 1}, {"a": 5, "A": 1}, {"": 2},
                        {"unknown": 2}, {"bad name": 3}, {"a": ""}, {"a": None},
                        {"temp": -273.15}, {"a": math.inf}, {"a": -math.inf},
                        {"a": math.nan}, {"a\0b": 1}, {}, [], None):
                with self.subTest(bad=bad), self.assertRaisesRegex(z.ZamsError, "point 1"):
                    pool.sweep_op([{"a": 7, "temp": -30}, bad, {"a": 5}])
                # The same worker must see the default a, b and temperature.
                self.assertEqual(bits(pool.sweep_op([{"b": 2}])[0]), original)
                self.assertEqual(bits(pool.run_sweep([{}])[0].result), original)
            with self.assertRaisesRegex(z.ZamsError, "boolean"):
                pool.sweep_op([{"a": 5}], verify_cold=1)
            with self.assertRaisesRegex(ValueError, "unknown analysis"):
                pool.sweep_params([], "missing")
            self.assertEqual(pool.sweep_op([]), [])
        with self.assertRaisesRegex(RuntimeError, "closed"):
            pool.sweep_op([])

    def test_solver_failure_does_not_contaminate_the_worker(self):
        with z.ZamsSessionPool(FEEDBACK, workers=1, max_in_flight=1) as pool:
            before = bits(pool.sweep_op([{"r": 1000}])[0])
            with self.assertRaisesRegex(z.ZamsError, "point 1") as error:
                pool.sweep_op([{"r": 500}, {"g": 0.001}], verify_cold=True)
            self.assertEqual(error.exception.status, z.ZAMS_E_SOLVE)
            self.assertEqual(bits(pool.sweep_op([{"r": 1000}])[0]), before)
            self.assertEqual(bits(pool.map(lambda s, _: s.run_op(), [None])[0].result), before)

    def test_sparse_edits_generator_snapshot_and_one_file_load(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "source.sp"
            path.write_text("test\n.include rc.inc\n.end\n", encoding="utf-8")
            (path.parent / "rc.inc").write_text(DECK.split("\n", 1)[1], encoding="utf-8")
            pool = z.ZamsSessionPool(path, verify_cold=True)
        points = [{"top": 100, "temp": 80}, {"bottom": 100}, {"top": 100},
                  {"top": 200, "bottom": 500}, {"TEMP": 75}, {"bottom": 100}]

        def items():
            shared = {}
            for point in points:
                shared.clear()
                shared.update(point)
                yield shared

        native = z._lib.zams_session_eval
        with pool, mock.patch.object(z._lib, "zams_session_eval", wraps=native) as checked:
            plots = pool.sweep_op(items())
            self.assertEqual(checked.call_count, len(points))
            self.assertTrue(all(call.args[2] == 1 for call in checked.call_args_list))
        for plot, point in zip(plots, points):
            with z.ZamsSession() as fresh:
                fresh.source_text(DECK)
                fresh.patch_params(point)
                self.assertEqual(bits(plot), bits(fresh.run_op()))

    def test_parallel_workers_and_reentry_guards(self):
        workers = min(2, CAPACITY)
        barrier = threading.Barrier(workers)
        handles = set()
        native = z._lib.zams_session_patch_params

        def patch(handle, *args):
            handles.add(handle.value)
            barrier.wait(timeout=10)
            return native(handle, *args)

        with z.ZamsSessionPool(DECK, workers) as pool:
            with mock.patch.object(z._lib, "zams_session_patch_params", patch):
                plots = pool.sweep_op([{"top": 100 + i} for i in range(workers)])
            self.assertEqual(len(handles), workers)
            self.assertEqual(len(plots), workers)

            class Recursive:
                def __iter__(self):
                    pool.sweep_op([])
                    return iter(())

            with self.assertRaisesRegex(RuntimeError, "re-entrant"):
                pool.sweep_op(Recursive())
            with self.assertRaisesRegex(RuntimeError, "re-entrant"):
                pool.map(lambda s, _: pool.sweep_params([], "op"), [0])
            self.assertEqual(bits(pool.sweep_op([{"top": 100}])[0]), bits(plots[0]))

    def test_per_batch_verification_and_literal_parameter_names(self):
        deck = """literal keys
.param analysis=1000 params=1000
V1 in 0 2
R1 in out {analysis}
R2 out 0 {params}
.save v(out)
.end"""
        native = z._lib.zams_session_eval
        point = {"analysis": 3000, "params": 1000}
        with z.ZamsSessionPool(deck) as pool, \
                mock.patch.object(z._lib, "zams_session_eval", wraps=native) as checked:
            audited = pool.sweep_params([point], analysis="op", verify_cold=True)[0]
            plain = pool.sweep_op([point])[0]
            checked.assert_called_once()
            self.assertEqual(checked.call_args.args[2], 1)
            self.assertAlmostEqual(audited.vector("v(out)")[0], 0.5)
            self.assertEqual(bits(audited), bits(plain))


class AdjointTests(unittest.TestCase):
    def test_temperature_and_arithmetic_chain_rule_at_patched_bias(self):
        with z.ZamsSession() as session:
            session.source_text(DECK)
            session.patch_params({"top": 1431.25, "temp": 77})
            rows = session.op_sens("out", ["top", "r1"])
            self.assertEqual(rows["top"]["nominal"], 1431.25)
            self.assertEqual(rows["r1"]["nominal"], 1431.25 * 1.1)
            self.assertEqual(rows["top"]["sensitivity"], rows["r1"]["sensitivity"] * 1.1)

    def test_mos1_adjoint_matches_patch_central_differences_and_thread_bits(self):
        names = ["load", "width", "length", "gate", "tail"]
        flat = ["rload", "m1.w", "m1.l", "vg.dc", "rs"]
        with z.ZamsSession(1) as session:
            session.source_text(AMPLIFIER)
            session.patch_params({"gate": 0.92, "load": 1850., "width": 9e-6})
            bias = session.run_op().vector("v(out)")[0]
            rows = session.op_sens("v(out)", params=names)
            self.assertEqual(list(rows), names)
            all_axes = session.op_sens("OUT")
            for name, axis in zip(names, flat):
                self.assertEqual(rows[name], all_axes[axis])
            expected = sensitivity_bits(rows)
            for workers in (1, 2, 4):
                with session.clone(workers) as clone:
                    for _ in range(3):
                        self.assertEqual(sensitivity_bits(clone.op_sens("V(OUT)", names)), expected)
                        self.assertEqual(sensitivity_bits(clone.op_sens("out")),
                                         sensitivity_bits(all_axes))
            for name, row in rows.items():
                with self.subTest(name=name):
                    p = row["nominal"]
                    step = p * 1e-5
                    try:
                        session.patch_param(name, p + step)
                        high = session.run_op().vector("v(out)")[0]
                        session.patch_param(name, p - step)
                        low = session.run_op().vector("v(out)")[0]
                    finally:
                        session.patch_param(name, p)
                    fd = (high - low) / (2 * step)
                    self.assertNotEqual(fd, 0)
                    self.assertLessEqual(abs((row["sensitivity"] - fd) / fd), 1e-6)
                    self.assertAlmostEqual(row["normalized"], p * row["sensitivity"] / bias)
            self.assertEqual(sensitivity_bits(session.op_sens("out", names)), expected)
        self.assertEqual(sensitivity_bits(rows), expected)

    def test_reject_bad_probes_params_and_buffers_without_changing_bias(self):
        with z.ZamsSession() as session:
            session.source_text(AMPLIFIER)
            original = sensitivity_bits(session.op_sens("out"))
            for probe in (None, "", "\ud800", "a\0b", "v()", "v(out,)", "v(never)", "i(vdd)", "0"):
                with self.subTest(probe=probe), self.assertRaises(z.ZamsError):
                    session.op_sens(probe)
            for names in ([], [""], [None], ["missing"], ["load", "LOAD"], ["m1.w", "m1.W"],
                          ["vdd\0.dc"], ["\ud800"], ["load"] * 1025):
                with self.subTest(names=names), self.assertRaises(z.ZamsError):
                    session.op_sens("out", names)
            native = z._lib.zams_session_op_sens
            buf = (ct.c_void_p * 2)(0x1234, 0x5678)
            bad = ct.cast(ct.byref(buf, 1), ct.POINTER(ct.c_char_p))
            out = ct.c_void_p(1)
            self.assertEqual(native(session._handle, b"out", bad, 1, ct.byref(out)),
                             z.ZAMS_E_INVALID_ARG)
            self.assertIsNone(out.value)
            slot = ct.cast(ct.byref(buf, 1), ct.POINTER(ct.c_void_p))
            self.assertEqual(native(session._handle, b"out", None, 0, slot),
                             z.ZAMS_E_INVALID_ARG)
            self.assertEqual(list(buf), [0x1234, 0x5678])
            self.assertEqual(sensitivity_bits(session.op_sens("out")), original)
        with self.assertRaisesRegex(z.ZamsError, "closed"):
            session.op_sens("out")

    def test_zero_bias_keeps_the_absolute_derivative(self):
        with z.ZamsSession() as session:
            session.source_text("zero\nV1 in 0 0\nR1 in out 1k\nR2 out 0 1k\n.end")
            row = session.op_sens("out", ["V1.DC"])["V1.DC"]
            self.assertIsNone(row["normalized"])
            self.assertAlmostEqual(row["sensitivity"], 0.5)


if __name__ == "__main__":
    unittest.main()
