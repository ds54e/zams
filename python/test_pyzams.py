"""Run from the checkout with ZAMS_LIB and ZAMS_BIN pointing at release builds."""

import ast
import concurrent.futures
import ctypes as ct
import gc
import multiprocessing as mp
import os
from pathlib import Path
import pickle
import struct
import subprocess
import tempfile
import unittest
from unittest import mock
import weakref

if __package__:
    from . import pyzams as z
else:
    import pyzams as z


BASE = """parametric divider
.param top=1430 bottom=2380
.temp 27
V1 in 0 DC 1.25 AC 1 32
R1 in out {top*(1+0.002*(temper-27))}
R2 out 0 {bottom}
C1 out 0 1n
.save v(in) v(out) i(v1)
"""
CARDS = {
    "op": ".op",
    "dc": ".dc V1 0 2 0.125",
    "ac": ".ac dec 6 1k 1meg",
    "tran": ".tran 50n 2u",
}
DECK = BASE + "\n".join(CARDS.values()) + "\n.end\n"
CONTROL = "* ignored .control\r\n   .CoNtRoL;comment\r\nwrite forbidden.raw\r\n.endc\r\n"


def cold(text, threads, *overrides):
    """Read CLI NPY v1 records as bytes, preserving sign bits and NaN payloads."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "cold.sp"
        output = path.with_suffix(".npy")
        path.write_text(text, encoding="utf-8")
        subprocess.run(
            [os.environ["ZAMS_BIN"], str(path), "--threads", str(threads),
             *overrides, "-o", str(output)],
            check=True, stdout=subprocess.DEVNULL,
        )
        with output.open("rb") as f:
            if f.read(8) != b"\x93NUMPY\x01\x00":
                raise ValueError("unexpected NPY format")
            length, = struct.unpack("<H", f.read(2))
            header = ast.literal_eval(f.read(length).decode("ascii"))
            names = []
            for name, dtype in header["descr"]:
                if dtype == "<c16":
                    names.extend((f"real({name})", f"imag({name})"))
                elif dtype == "<f8":
                    names.append(name)
                else:
                    raise ValueError(dtype)
            rows, = header["shape"]
            data = f.read()
    if len(data) != 8 * len(names) * rows:
        raise ValueError("wrong NPY length")
    return tuple(names), rows, data


def _parallel_results(threads):
    with z.ZamsSession(threads) as session:
        session.source_text(DECK)
        ac = session.run_ac().vector("real(v(out))")
        tran = session.run_tran().vector("v(out)")
        return float(ac[-1]), float(tran[-1])


class SessionTests(unittest.TestCase):
    @unittest.skipUnless("fork" in mp.get_all_start_methods(), "requires fork")
    def test_fork_after_parallel_session(self):
        expected = _parallel_results(4)
        with mp.get_context("fork").Pool(1) as pool:
            for threads in (4, 2):
                result = pool.apply_async(_parallel_results, (threads,))
                self.assertEqual(result.get(timeout=10), expected)
        self.assertEqual(_parallel_results(4), expected)

    def assert_status(self, expected, func, *args):
        with self.assertRaises(z.ZamsError) as raised:
            func(*args)
        self.assertEqual(raised.exception.status, expected)
        return str(raised.exception)

    def test_native_error_pickle_round_trip(self):
        with z.ZamsSession() as session:
            session.source_text(DECK)
            with self.assertRaises(z.ZamsError) as raised:
                session.set_param("nope", 2000)
        error = raised.exception
        restored = pickle.loads(pickle.dumps(error))
        self.assertIsInstance(restored, z.ZamsError)
        self.assertEqual(restored.status, z.ZAMS_E_NOT_FOUND)
        self.assertEqual(restored.args, (str(error),))
        self.assertEqual(str(restored), str(error))
        self.assertIn("nope", str(restored))

    def test_sweep_without_source_files(self):
        with z.ZamsSession() as session:
            session.source_text(DECK)
            for temp in (-40, 27, 105):
                session.set_temp(temp)
                for top, bottom in ((1000, 1000), (3571.5, 720), (200, 3931.125)):
                    session.set_param("TOP", top)
                    session.set_param("bottom", bottom)
                    out = session.run_op().vector("v(out)")
                    self.assertAlmostEqual(out[0], 1.25 * bottom /
                                           (bottom + top * (1 + .002 * (temp - 27))))
            session.source_text(DECK)
            self.assertAlmostEqual(session.run_op().vector("v(out)")[0],
                                   1.25 * 2380 / (1430 + 2380))

    def test_file_snapshot_includes_and_control(self):
        with z.ZamsSession() as session:
            with tempfile.TemporaryDirectory() as tmp:
                deck = Path(tmp) / "root.sp"
                inc = Path(tmp) / "parts.inc"
                deck.write_text("demo\n.include parts.inc\n.op\n.end\n")
                inc.write_text(BASE.split("\n", 1)[1])
                session.source_file(deck)
                inc.write_text(CONTROL)
                self.assert_status(z.ZAMS_E_UNSUPPORTED, session.source_file, deck)
                deck.write_text(CONTROL)
                self.assert_status(z.ZAMS_E_UNSUPPORTED, session.source_file, deck)
            self.assert_status(z.ZAMS_E_NOT_FOUND, session.source_file, deck)
            session.set_param("top", 2380)
            self.assertAlmostEqual(session.run_op().vector("v(out)")[0], .625)

    def test_transient_verdicts_follow_session_edits(self):
        divider = """Divider with a limit
.param a=1
V1 in 0 PULSE(0 {a} 1n 1n 1n 5n 20n)
R1 in out 1k
R2 out 0 1k
.save v(out)
.tran 0.1n 20n
"""
        with tempfile.TemporaryDirectory() as tmp, z.ZamsSession() as session:
            path = Path(tmp) / "limits.sp"
            for card, value, reason in [
                (".assert v(out) max=0.6", 3, ".assert violated"),
                (".meas tran t1 when v(out)=0.3", 0.2, "measurement t1 did not resolve"),
            ]:
                with self.subTest(card=card):
                    path.write_text(divider + card + "\n.end\n")
                    session.source_file(path)
                    session.set_param("a", value)
                    detail = self.assert_status(z.ZAMS_E_SOLVE, session.run_tran)
                    self.assertIn(reason, detail)
                    session.set_param("a", 1)
                    result = session.run_tran()
                    self.assertAlmostEqual(max(result.vector("v(out)")), 0.5)

    def test_cold_cli_binary_parity(self):
        with z.ZamsSession(1) as one, z.ZamsSession(4) as four:
            for mode, card in CARDS.items():
                text = BASE + card + "\n.end\n"
                if mode == "tran":
                    text = text.replace("AC 1 32", "AC 1 32 PULSE(0 1.25 20n 1n 1n 600n 2u)")
                one.source_text(text)
                four.source_text(text)
                for temp, top, bottom in ((-17.5, 1433.125, 3500), (84.25, 713, 901.25)):
                    for workers, session in ((1, one), (4, four)):
                        with self.subTest(mode=mode, threads=workers, temp=temp):
                            session.set_temp(temp)
                            session.set_param("top", top)
                            session.set_param("bottom", bottom)
                            result = getattr(session, "run_" + mode)()
                            # A new process with a physically edited deck, no ABI state.
                            edited = text.replace(".temp 27", f".temp {temp}").replace(
                                "top=1430 bottom=2380", f"top={top} bottom={bottom}")
                            self.assert_exact(result, cold(edited, workers))

    def test_select_analysis_after_full_precision_edits(self):
        temp, top, bottom = 25.0 / 3, 8400.0 / 11, 16000.0 / 7
        edited = BASE.replace(".temp 27", f".temp {temp}").replace(
            "top=1430 bottom=2380", f"top={top} bottom={bottom}")
        for workers in (1, 4):
            with z.ZamsSession(workers) as session:
                session.source_text(DECK)
                session.set_param("top", top)
                session.set_temp(temp)
                session.set_param("bottom", bottom)
                for mode, card in CARDS.items():
                    with self.subTest(mode=mode, threads=workers):
                        result = getattr(session, "run_" + mode)()
                        self.assert_exact(result, cold(edited + card + "\n.end\n", workers))

    def assert_exact(self, result, reference):
        names, count, data = reference
        self.assertEqual(result.names, names)
        vectors = [result.vector(name) for name in names]
        self.assertGreater(count, 0)
        self.assertEqual({len(v) for v in vectors}, {count})
        for row, values in enumerate(zip(*vectors)):
            start = row * 8 * len(names)
            self.assertEqual(struct.pack(f"<{len(names)}d", *values),
                             data[start:start + 8 * len(names)], f"row {row}: {names}")

    def test_concurrent_sessions_and_independent_errors(self):
        # Enough frequencies to exercise several solver work chunks.
        ac = BASE + ".ac lin 2049 1 1meg\n.end\n"
        with z.ZamsSession(1) as a, z.ZamsSession(4) as b:
            a.source_text(ac)
            b.source_text(ac)
            a.set_param("top", 1010.125)
            b.set_temp(-15)
            self.assertIn(".control", self.assert_status(
                z.ZAMS_E_UNSUPPORTED, a.source_text, CONTROL))
            self.assertEqual(z._lib.zams_last_error(b._handle), b"")
            with concurrent.futures.ThreadPoolExecutor(2) as pool:
                for _ in range(2):
                    first, second = pool.submit(a.run_ac), pool.submit(b.run_ac)
                    self.assert_exact(first.result(), cold(ac, 1, "--set", "top=1010.125"))
                    self.assert_exact(second.result(), cold(ac, 4, "--temp", "-15"))

    @unittest.skipUnless(Path("/proc/self/task").is_dir(), "requires Linux procfs")
    def test_native_worker_counts_per_session(self):
        ac = BASE + ".ac lin 2049 1 1meg\n.end\n"

        def tasks():
            return set(os.listdir("/proc/self/task"))

        # The solver keeps helpers on the calling thread until that thread
        # exits. Start with a fresh caller so earlier tests cannot hide spawns.
        with concurrent.futures.ThreadPoolExecutor(1) as caller:
            baseline = caller.submit(tasks).result()
            with z.ZamsSession(1) as one, z.ZamsSession(4) as four:
                caller.submit(one.source_text, ac).result()
                caller.submit(four.source_text, ac).result()
                self.assertFalse(tasks() - baseline, "validation spawned helpers")
                serial = caller.submit(one.run_ac).result()
                self.assertFalse(tasks() - baseline, "1T spawned helpers")
                parallel = caller.submit(four.run_ac).result()
                # The caller runs one lane, with three new OS threads for 4T.
                self.assertEqual(len(tasks() - baseline), 3)
                self.assertEqual(tuple(serial.vector("real(v(out))")),
                                 tuple(parallel.vector("real(v(out))")))

    def test_nonlinear_temperature_sweep(self):
        deck = """diode
.param top=1300
V1 in 0 1.14
R1 in out {top}
D1 out 0 dn
.model dn d(is=1e-14 n=1.1)
.dc V1 0 1.3 0.05
.end
"""
        with z.ZamsSession(4) as session:
            session.source_text(deck)
            session.set_param("top", 1000)
            for temp in (-20, 74, -20):
                session.set_temp(temp)
                self.assert_exact(session.run_dc(), cold(
                    deck, 4, "--temp", str(temp), "--set", "top=1000"))

    def test_multiple_curves_and_nested_dc_axes(self):
        with z.ZamsSession(4) as session:
            stepped = BASE + ".step param top list 1200 1530 2780\n.op\n.end"
            session.source_text(stepped)
            self.assert_exact(session.run_op(), cold(stepped, 4))
            nested = BASE + ("V2 plus 0 0\nR3 plus out 2k\n"
                             ".dc V1 0 1 .25 V2 0 1 .5\n.end")
            session.source_text(nested)
            self.assert_exact(session.run_dc(), cold(nested, 4))

    def test_memory_decks_cannot_reopen_inputs(self):
        with z.ZamsSession() as session:
            text = ("* UTF-8\nV1 in 0 1\nR1 in café 1k\nR2 café 0 1k\n"
                    ".save v(in) i(v1)\n.op\n.end")
            session.source_text(text)
            self.assert_exact(session.run_op(), cold(text, 1))
            for card in ('.include "missing.inc"', 'pre_osdi absent.osdi',
                         'V1 x 0 PWL FILE="absent.csv"', '.vec "absent.vec"'):
                self.assert_status(z.ZAMS_E_UNSUPPORTED, session.source_text,
                                   f"title\n{card}\nR1 x 0 1000\n.op\n.end")
            self.assert_status(z.ZAMS_E_UNSUPPORTED, session.source_text,
                               "\ufeff* title\r.CONTROL\runknown command")

    def test_zero_copy_slice_pins_native_result(self):
        with z.ZamsSession() as session:
            session.source_text(DECK)
            result = session.run_dc()
            finalizer = result._finalizer
            ref = weakref.ref(result)
            view = result.vector("v(out)")
            self.assertTrue(memoryview(view).readonly)
            self.assertEqual(memoryview(view).itemsize, 8)
            with self.assertRaises((TypeError, ValueError)):
                view[0] = 100
            # Check that the exporter addresses the actual C allocation.
            ptr, length = z._double_p(), ct.c_size_t()
            self.assertEqual(z._lib.zams_result_vector_view(
                result._handle, b"v(out)", ct.byref(ptr), ct.byref(length)), z.ZAMS_OK)
            address = (ct.addressof(view.obj) if isinstance(view, memoryview)
                       else view.ctypes.data)
            self.assertEqual(address, ct.addressof(ptr.contents))
            self.assertEqual(length.value, len(view))
            tail = view[1:]
            expected = tuple(tail)
            del view, result
            session.set_temp(81)
            session.run_dc()
        gc.collect()
        self.assertIsNotNone(ref())
        self.assertTrue(finalizer.alive)
        self.assertEqual(tuple(tail), expected)
        del tail
        gc.collect()
        self.assertIsNone(ref())
        self.assertFalse(finalizer.alive)

    def test_finalizers_skip_interpreter_exit(self):
        session = z.ZamsSession()
        session.source_text(DECK)
        result = session.run_op()
        for finalizer in (session._finalizer, result._finalizer):
            self.assertTrue(finalizer.alive)
            self.assertFalse(finalizer.atexit)
        close = session._finalizer
        del session
        gc.collect()
        self.assertFalse(close.alive)
        self.assertTrue(result._finalizer.alive)

    def test_interrupted_run_releases_native_result_once(self):
        def interrupt_after_run(handle, out):
            self.assertEqual(z._lib.zams_session_run_op(handle, out), z.ZAMS_OK)
            raise KeyboardInterrupt

        with z.ZamsSession() as session:
            with mock.patch.object(z._lib, "zams_result_free",
                                   wraps=z._lib.zams_result_free) as free:
                self.assert_status(z.ZAMS_E_INVALID_ARG, session.run_op)
                free.assert_not_called()
                session.source_text(DECK)
                try:
                    session._run(interrupt_after_run)
                except KeyboardInterrupt:
                    # Check while the traceback still owns the wrapper.
                    free.assert_called_once()
                    self.assertTrue(free.call_args.args[0])
                else:
                    self.fail("run swallowed the interrupt")
                gc.collect()
                free.assert_called_once()

    def test_statuses_and_transactional_edits(self):
        for workers in (0, 21, -1, 2**32 + 1):
            self.assert_status(z.ZAMS_E_INVALID_ARG, z.ZamsSession, workers)
        with z.ZamsSession() as s:
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.run_op)
            s.source_text(BASE + ".end")
            s.set_param("top", 1500)
            old = s.run_op().vector("v(out)")[0]
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.source_file, None)
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.source_text, "bad\x01title\n.op")
            self.assert_status(z.ZAMS_E_UNSUPPORTED, s.source_text, CONTROL)
            self.assert_status(z.ZAMS_E_PARSE, s.source_text, "bad\nR1 x\n.end")
            self.assert_status(z.ZAMS_E_NOT_FOUND, s.set_param, "no_such_param", 1)
            self.assert_status(z.ZAMS_E_NOT_FOUND, s.run_ac)
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.set_temp, -273.15)
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.set_temp, float("inf"))
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.set_temp, None)
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.set_param, "top", float("nan"))
            self.assert_status(z.ZAMS_E_INVALID_ARG, s.set_param, "top\0extra", 1)
            result = s.run_op()
            self.assertEqual(old, result.vector("v(out)")[0])
            self.assert_status(z.ZAMS_E_NOT_FOUND, result.vector, "missing")
            s.source_text("singular\nV1 x 0 1\nV2 x 0 2\n.op\n.end")
            self.assert_status(z.ZAMS_E_SOLVE, s.run_op)
        s.close()
        self.assert_status(z.ZAMS_E_INVALID_ARG, s.run_op)

    def test_invalid_c_inputs_clear_out_parameters(self):
        lib = z._lib
        invalid = z.ZAMS_E_INVALID_ARG
        out = ct.c_void_p(42)
        self.assertEqual(lib.zams_session_open(0, ct.byref(out)), invalid)
        self.assertFalse(out)
        self.assertEqual(lib.zams_session_open(1, None), invalid)
        self.assertEqual(lib.zams_session_close(None), invalid)
        self.assertIsNone(lib.zams_last_error(None))
        self.assertEqual(lib.zams_result_free(None), invalid)
        self.assertEqual(lib.zams_result_vector_count(None), 0)
        self.assertIsNone(lib.zams_result_vector_name(None, 0))
        data = ct.pointer(ct.c_double(1))
        count = ct.c_size_t(123)
        self.assertEqual(lib.zams_result_vector_view(
            None, None, ct.byref(data), ct.byref(count)), invalid)
        self.assertFalse(data)
        self.assertEqual(count.value, 0)
        with z.ZamsSession() as s:
            h = s._handle
            for mode in CARDS:
                run = getattr(lib, "zams_session_run_" + mode)
                out.value = 42
                self.assertEqual(run(None, ct.byref(out)), invalid)
                self.assertFalse(out)
                self.assertEqual(run(h, None), invalid)
            for text, length in ((None, 42), (b"x", 0), (b"\xff", 1),
                                 (b"x\0y", 3), (b"x", -1)):
                self.assertEqual(lib.zams_session_source_text(h, text, length), invalid)
            self.assertEqual(lib.zams_session_source_file(h, None), invalid)
            self.assertEqual(lib.zams_session_set_param(h, None, 1), invalid)
            self.assertEqual(lib.zams_session_set_temp(None, 1), invalid)
            s.source_text(DECK)
            result = s.run_op()
            self.assertEqual(lib.zams_result_vector_view(
                result._handle, None, ct.byref(data), ct.byref(count)), invalid)
            self.assertEqual(lib.zams_result_vector_view(
                result._handle, b"v(out)", None, ct.byref(count)), invalid)
            self.assertEqual(lib.zams_result_vector_view(
                result._handle, b"v(out)", ct.byref(data), None), invalid)


if __name__ == "__main__":
    unittest.main()
