"""Live tests of atomic parameter edits and native cold certification."""

import math
from pathlib import Path
import tempfile
import unittest
from unittest import mock

if __package__:
    from . import pyzams as z
    from .test_analyses import LOAD
    from .test_pool import CAPACITY, NOISE, PAD, bits
    from .test_pyzams import DECK
else:
    import pyzams as z
    from test_analyses import LOAD
    from test_pool import CAPACITY, NOISE, PAD, bits
    from test_pyzams import DECK


class PatchTests(unittest.TestCase):
    def test_100_sequential_verified_patches_per_analysis(self):
        divider = DECK.replace("AC 1 32", "AC 1 32 PULSE(0 1.25 20n 1n 1n 600n 2u)")
        divider = divider.replace("C1 out", "D1 out 0 dn\n.model dn d(is=1e-14 n=1.1)\nC1 out")
        for deck, name, default, modes in (
            (divider, "top", 1430, ("op", "dc", "ac", "tran")),
            (PAD, "r", 150, ("sp",)),
            (NOISE, "load", 1000, ("noise",)),
        ):
            seen = {mode: set() for mode in modes}
            with z.ZamsSession() as session:
                session.source_text(deck)
                for step in range(100):
                    # Traverse 100 distinct values in non-monotone order.
                    value = default + (1 + (step * 37) % 100) / 7
                    session.patch_param(name.upper(), value)
                    # Also compare to physical literals, independently of both
                    # the override machinery and native verification.
                    literal = deck.replace(f"{name}={default}", f"{name}={value!r}")
                    with z.ZamsSession() as cold:
                        cold.source_text(literal)
                        for mode in modes:
                            with self.subTest(step=step, mode=mode):
                                run = getattr(session, "run_" + mode)
                                actual = bits(run(verify_cold=True))
                                self.assertEqual(actual, bits(cold.eval(mode)))
                                seen[mode].add(actual)
                session.patch_param(name, default)
                with z.ZamsSession() as original:
                    original.source_text(deck)
                    for mode in modes:
                        self.assertEqual(len(seen[mode]), 100, mode)
                        self.assertEqual(bits(session.eval(mode, verify_cold=True)),
                                         bits(original.eval(mode)))

    def test_patch_rejected_at_second_grid_point_keeps_both_curves(self):
        deck = """grid
.param a=3 b=1
V1 in 0 1
R1 in out {1k/(a-b)}
R2 out 0 1k
.step param b list 1 2
.save v(out)
.end"""
        with z.ZamsSession() as session:
            session.source_text(deck)
            before = bits(session.run_op())
            with self.assertRaisesRegex(z.ZamsError, "division by zero"):
                session.patch_param("a", 2)
            self.assertEqual(bits(session.run_op(verify_cold=True)), before)

    def test_rollback_includes_temperature_and_conditional_dependencies(self):
        guarded = PAD.replace(".param r=150", ".param r=150 ext=0").replace(
            ".end", '.if (ext>0)\nYload b 0 nport file="absent.s1p"\n.endif\n.end')
        with z.ZamsSession() as session:
            with self.assertRaises(z.ZamsError):
                session.patch_params({})
            for deck, mode, name in ((DECK, "ac", "top"), (guarded, "sp", "r"),
                                     (NOISE, "noise", "load")):
                session.source_text(deck)
                session.patch_params({name: 180, "TEMP": 75.5})
                previous = bits(session.eval(mode, verify_cold=True))
                session.patch_params({})
                for invalid in (
                    {name: 100, "temp": -15, "missing": 1},
                    {name: 200, name.upper(): 100},
                    {name: 300, "temp": -273.15},
                    {name: 400, "bad name": 2},
                    {name: 500, "temp": math.nan},
                    {name: 600, "temp": math.inf},
                    {name: 700, "temp": -5, "ext": 1},
                ):
                    with self.assertRaises(z.ZamsError) as error:
                        session.patch_params(invalid)
                    if "ext" in invalid and mode == "sp":
                        self.assertEqual(error.exception.status, z.ZAMS_E_UNSUPPORTED)
                    self.assertEqual(bits(session.eval(mode, verify_cold=True)), previous)
                with session.clone() as child:
                    child.patch_param(name, 190)
                    self.assertNotEqual(bits(child.eval(mode, verify_cold=True)), previous)
                self.assertEqual(bits(session.eval(mode)), previous)

    def test_cold_uses_closed_file_snapshot_even_after_clone_and_failed_load(self):
        with z.ZamsSession(verify_cold=True) as session:
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp) / "root.sp"
                root.write_text("test\n.include sub.inc\n.end\n", encoding="utf-8")
                sub = root.with_name("sub.inc")
                sub.write_text("\n.include parts.inc\n", encoding="utf-8")
                parts = root.with_name("parts.inc")
                parts.write_text(PAD.split("\n", 1)[1], encoding="utf-8")
                session.source_file(root)
                old = bits(session.sp())
                parts.write_text(PAD.split("\n", 1)[1].replace("r=150", "r=160"),
                                 encoding="utf-8")
                self.assertEqual(bits(session.sp()), old)
                session.source_file(root)
                self.assertNotEqual(bits(session.sp()), old)
                session.patch_param("r", 150)
            with self.assertRaises(z.ZamsError):
                session.source_file(root)
            with session.clone() as child:
                session.close()
                self.assertEqual(bits(child.run_sp(verify_cold=True)), old)

    def test_verified_pool_interleaves_analyses_and_sparse_overrides(self):
        deck = PAD.replace(".end", NOISE.split("\n", 1)[1]).replace(
            ".end", ".op\n.dc V1 0 1 0.5\n.ac lin 3 1k 100k\n.tran 1n 3n\n.end")
        tasks = [z.ZamsTask(mode, params, temp)
                 for params, temp in (({"r": 130, "load": 300}, 75), ({"load": 2300}, None),
                                      ({"r": 150}, -10), ({}, None))
                 for mode in ("op", "ac", "dc", "tran", "sp", "noise")]
        with z.ZamsSessionPool(deck, workers=min(2, CAPACITY), verify_cold=True) as pool:
            rows = pool.run_sweep(tasks)
        self.assertEqual(len(rows), len(tasks))
        for task, row in zip(tasks, rows):
            with z.ZamsSession() as cold:
                cold.source_text(deck)
                for name, value in task.params.items():
                    cold.set_param(name, value)
                if task.temp is not None:
                    cold.set_temp(task.temp)
                self.assertEqual(bits(row.result), bits(cold.eval(task.analysis)))

    def test_verified_pool_inherits_mode_for_clones_callbacks_and_typed_noise(self):
        native = z._lib.zams_session_eval
        with mock.patch.object(z._lib, "zams_session_eval", wraps=native) as checked:
            with z.ZamsSessionPool(LOAD, verify_cold=True) as pool:
                rows = pool.run_sweep([{"load": 300}, {}, {"load": 1000}], analysis="tran")
                self.assertNotEqual(bits(rows[0].result), bits(rows[1].result))
                self.assertEqual(bits(rows[1].result), bits(rows[2].result))
                noisy = pool.map(lambda s, seed: s.run_tran(noise_fmax=1e9, noise_seed=seed),
                                 [2**64 - 1])[0].result
            self.assertEqual(checked.call_count, 4)
            self.assertTrue(all(call.args[2] == 1 for call in checked.call_args_list))
            with z.ZamsSession() as plain:
                plain.source_text(LOAD)
                other = plain.run_tran(noise_fmax=1e9, noise_seed=2**64 - 1)
                self.assertEqual(bits(noisy), bits(other))
                self.assertEqual(noisy.report, other.report)
                for flag in (1, "true", None):
                    with self.assertRaises(z.ZamsError):
                        plain.run_op(verify_cold=flag)
                    with self.assertRaises(z.ZamsError):
                        z.ZamsSessionPool(LOAD, verify_cold=flag)
            self.assertEqual(checked.call_count, 4)


if __name__ == "__main__":
    unittest.main()
