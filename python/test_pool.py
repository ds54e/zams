"""Live ABI checks for shared deck snapshots, RF sweeps and bounded workers."""

import concurrent.futures
import math
import os
from pathlib import Path
import struct
import tempfile
import threading
import unittest
from unittest import mock

if __package__:
    from . import pyzams as z
    from .test_pyzams import BASE, cold
else:
    import pyzams as z
    from test_pyzams import BASE, cold


AC = BASE + ".ac lin 1025 1 1meg\n.end"
PAD = """matched attenuator
.param r=150
P1 a 0
P2 b 0
Ra a 0 {r}
Rb b 0 {r}
Rs a b 37.5
.sp lin 5 1k 5k 0
.end"""
NOISE = """thermal noise
.param load=1000
V1 in 0 dc 0 ac 1
R1 in out 1k
R2 out 0 {load}
.noise V(out) V1 lin 5 1k 5k
.end"""
CAPACITY = os.cpu_count() or 1
BUDGET = 4 if CAPACITY >= 4 else 2 if CAPACITY >= 2 else 1


def bits(result):
    return tuple((name, bytes(result.vector(name))) for name in result.names)


class PoolTests(unittest.TestCase):
    def assert_status(self, status, func, *args, **kwargs):
        with self.assertRaises(z.ZamsError) as error:
            func(*args, **kwargs)
        self.assertEqual(error.exception.status, status)

    def test_siblings_inherit_edits_and_outlive_source(self):
        with z.ZamsSession() as parent:
            self.assert_status(z.ZAMS_E_INVALID_ARG, parent.clone)
            parent.source_text(AC)
            for threads in (0, 21, -1, True, 2**64 + 1):
                self.assert_status(z.ZAMS_E_INVALID_ARG, parent.clone, threads=threads)
            parent.set_param("top", 2000)
            parent.set_temp(85)
            original = bits(parent.run_ac())
            with parent.clone(threads=1) as a, parent.clone(threads=4) as b:
                self.assertEqual(bits(a.run_ac()), original)
                self.assertEqual(bits(b.run_ac()), original)
                a.set_param("top", 3000)
                changed = bits(a.run_ac())
                self.assertNotEqual(changed, original)
                self.assertEqual(bits(b.run_ac()), original)
                a.set_temp(-10)
                self.assertNotEqual(bits(a.run_ac()), changed)
                self.assertEqual(bits(parent.run_ac()), original)
                self.assert_status(z.ZAMS_E_NOT_FOUND, a.set_param, "no_such", 2)
                self.assertEqual(z._lib.zams_last_error(b._handle), b"")
                parent.source_text(NOISE)
                parent.close()
                a.close()
                self.assertEqual(bits(b.run_ac()), original)
            self.assert_status(z.ZAMS_E_INVALID_ARG, parent.clone)

    def test_rf_matches_cli_and_pool(self):
        for ports in (2, 4):
            extra = "P3 c 0\nP4 d 0\nRc c 0 50\nRd d 0 50\nC1 c d 1u\n"
            deck = PAD if ports == 2 else PAD.replace(".sp ", extra + ".sp ")
            with z.ZamsSession() as session:
                session.source_text(deck)
                result = session.sp()
                self.assert_status(z.ZAMS_E_NOT_FOUND, session.noise)
            expected = ["frequency_hz"]
            for matrix in "syz":
                for i in range(1, ports + 1):
                    for j in range(1, ports + 1):
                        expected.extend([f"{matrix}_{i}_{j}_re", f"{matrix}_{i}_{j}_im"])
            self.assertEqual(result.names, tuple(expected))
            self.assertAlmostEqual(result.vector("s_2_1_re")[0], .5)
            if ports == 4:
                self.assertNotEqual(result.vector("s_4_3_im")[0], 0.)
            self.assert_cli_bytes(deck, result, result.names)
            with z.ZamsSessionPool(deck, workers=min(2, CAPACITY)) as pool:
                rows = pool.run_sweep([{"r": 130}, {"r": 150}, {"r": 170}], analysis="sp")
            self.assertEqual(bits(rows[1].result), bits(result))
            self.assertNotEqual(bits(rows[0].result), bits(rows[2].result))

        with z.ZamsSession() as session:
            session.source_text(NOISE)
            noise = session.noise()
            self.assert_status(z.ZAMS_E_NOT_FOUND, session.sp)
        self.assertEqual(noise.names, ("frequency_hz", "output_psd", "input_psd",
                                       "onoise_total", "inoise_total"))
        self.assert_cli_bytes(NOISE, noise, noise.names[:3])
        psd = 4 * 1.380649e-23 * 300.15 * 500
        for i, hz in enumerate(noise.vector("frequency_hz")):
            self.assertAlmostEqual(noise.vector("output_psd")[i] / psd, 1.)
            self.assertAlmostEqual(noise.vector("input_psd")[i] / psd, 4.)
            rms = math.sqrt((hz - 1000) * psd)
            self.assertAlmostEqual(noise.vector("onoise_total")[i], rms, delta=1e-20)
            self.assertAlmostEqual(noise.vector("inoise_total")[i], 2*rms, delta=1e-20)
        with z.ZamsSessionPool(NOISE, workers=min(2, CAPACITY)) as pool:
            hot, nominal = pool.map([z.ZamsTask("noise", temp=100), {"analysis": "noise"}])
        self.assertEqual(bits(nominal.result), bits(noise))
        self.assertGreater(hot.result.vector("output_psd")[0], psd)

    def assert_cli_bytes(self, deck, result, columns):
        names, count, data = cold(deck, 1)
        self.assertEqual(len(names), len(columns))
        vectors = [result.vector(name) for name in columns]
        self.assertEqual({len(v) for v in vectors}, {count})
        self.assertEqual(b"".join(struct.pack(f"<{len(columns)}d", *row)
                                  for row in zip(*vectors)), data)

    def test_cpu_splits_order_and_one_load(self):
        tasks = [z.ZamsTask("ac", {"top": 800 + i * 137.25}, 93 - i * 7) for i in range(13)]
        expected = []
        with z.ZamsSession() as session:
            session.source_text(AC)
            for task in tasks:
                session.set_param("top", task.params["top"])
                session.set_temp(task.temp)
                expected.append(bits(session.run_ac()))
        self.assertEqual(len(set(expected)), len(tasks))
        for workers in (1, 2, 4):
            if workers > BUDGET:
                break
            threads = BUDGET // workers
            lib = z._lib
            with self.subTest(workers=workers, threads=threads), \
                    mock.patch.object(lib, "zams_session_source_text",
                                      wraps=lib.zams_session_source_text) as source, \
                    mock.patch.object(lib, "zams_session_clone",
                                      wraps=lib.zams_session_clone) as clone, \
                    mock.patch.object(lib, "zams_session_close",
                                      wraps=lib.zams_session_close) as close:
                with z.ZamsSessionPool(AC, workers, threads, max_in_flight=5) as pool:
                    rows = pool.run_sweep(iter(tasks))
                pool.close()
                source.assert_called_once()
                self.assertEqual(clone.call_count, workers)
                self.assertEqual([c.args[1] for c in clone.call_args_list], [threads] * workers)
                self.assertEqual(close.call_count, workers + 1)
                self.assertTrue(all(isinstance(row, z.ZamsTaskResult) for row in rows))
                self.assertEqual([row.index for row in rows], list(range(len(tasks))))
                self.assertEqual([bits(row.result) for row in rows], expected)

    def test_interleaved_rf_thread_splits(self):
        deck = PAD.replace(".end", NOISE.split("\n", 1)[1]).replace("lin 5", "lin 257")
        tasks = [z.ZamsTask("sp" if i % 2 else "noise", {"r": 130 + i, "load": 500 + i}, 20 + i)
                 for i in range(10)]
        expected = []
        with z.ZamsSession() as session:
            session.source_text(deck)
            for task in tasks:
                for name, value in task.params.items():
                    session.set_param(name, value)
                session.set_temp(task.temp)
                expected.append(bits(getattr(session, task.analysis)()))
        for workers in (1, 2, 4):
            if workers > BUDGET:
                break
            with z.ZamsSessionPool(deck, workers, BUDGET // workers) as pool:
                rows = pool.run_sweep(tasks)
            self.assertEqual([r.index for r in rows], list(range(len(tasks))))
            self.assertEqual([bits(r.result) for r in rows], expected)

    def test_interrupted_pool_construction_releases_all_handles(self):
        lib = z._lib
        clone = lib.zams_session_clone
        workers = min(2, CAPACITY)
        created = []

        def interrupt_last(src, threads, out):
            status = clone(src, threads, out)
            self.assertEqual(status, z.ZAMS_OK)
            created.append(out._obj.value)
            if len(created) == workers:
                raise KeyboardInterrupt
            return status

        with mock.patch.object(lib, "zams_session_clone", interrupt_last), \
                mock.patch.object(lib, "zams_session_close", wraps=lib.zams_session_close) as close:
            self.assertRaises(KeyboardInterrupt, z.ZamsSessionPool, PAD, workers)
            self.assertEqual(close.call_count, workers + 1)
            for handle in created:
                self.assertIsNone(lib.zams_last_error(handle))

    def test_sparse_edits_and_failures_do_not_leak_between_tasks(self):
        with z.ZamsSession() as session:
            session.source_text(AC)
            default = bits(session.run_op())
        with z.ZamsSessionPool(AC, max_in_flight=1) as pool:
            self.assertEqual(pool.run_sweep([]), [])
            edited, reset, again = pool.run_sweep([{"params": {"top": 100}, "temp": -20},
                                                   {}, {"top": 100, "temp": -20}])
            self.assertNotEqual(bits(edited.result), default)
            self.assertEqual(bits(edited.result), bits(again.result))
            self.assertEqual(bits(reset.result), default)
            self.assert_status(z.ZAMS_E_NOT_FOUND, pool.run_sweep,
                               [{"bottom": 100, "missing": 2}])
            self.assertEqual(bits(pool.run_sweep([{}])[0].result), default)

            def fail(worker, _):
                worker.source_text(NOISE)
                raise ValueError("callback failed")

            with self.assertRaisesRegex(ValueError, "callback failed"):
                pool.map(fail, [1])
            self.assertEqual(bits(pool.run_sweep([{}])[0].result), default)
        self.assertRaisesRegex(RuntimeError, "closed", pool.run_sweep, [])
        self.assertRaisesRegex(RuntimeError, "closed", pool.map, [1])

    def test_in_flight_limit_and_caller_order(self):
        workers = min(2, CAPACITY)
        entered = threading.Barrier(workers + 1)
        release = threading.Event()
        consumed = []
        handles = set()

        def source():
            for i in range(8):
                consumed.append(i)
                yield i

        def run(worker, i):
            if i < workers:
                handles.add(worker._handle.value)
                entered.wait(timeout=10)
            if i == 0:
                self.assertTrue(release.wait(10))
            return i * i

        with z.ZamsSessionPool(AC, workers, max_in_flight=workers) as pool, \
                concurrent.futures.ThreadPoolExecutor(1) as caller:
            job = caller.submit(pool.map, run, source())
            try:
                entered.wait(timeout=10)
                self.assertEqual(len(handles), workers)
            finally:
                release.set()
            self.assertEqual([r.result for r in job.result()], [i*i for i in range(8)])

        # One outstanding job must finish before the iterator advances,
        # even if the executor has additional idle threads.
        finished = []

        def check_submission():
            for i in range(8):
                self.assertEqual(finished, list(range(i)))
                yield i

        with z.ZamsSessionPool(AC, workers, max_in_flight=1) as pool:
            pool.map(lambda s, i: finished.append(i), check_submission())
        self.assertEqual(consumed, finished)

    def test_same_pool_reentry_from_callbacks_and_iterators_raises(self):
        with z.ZamsSessionPool(PAD, max_in_flight=1) as pool:
            # Bound a regression so a missing guard fails the test instead of
            # leaving a worker waiting forever on the submitter's lock.
            lock = pool._lock

            class BoundedLock:
                def __enter__(self):
                    if not lock.acquire(timeout=2):
                        raise AssertionError("recursive pool lock acquisition")

                def __exit__(self, *exc):
                    lock.release()

            pool._lock = BoundedLock()
            for reenter in (pool.close, lambda: pool.map([]),
                            lambda: pool.map(lambda s, i: i, []),
                            lambda: pool.run_sweep([])):
                def tasks():
                    yield {"r": 130}
                    reenter()

                class ReenterOnIter:
                    def __iter__(self):
                        reenter()
                        return iter(())

                with self.assertRaisesRegex(RuntimeError, "re-entrant"):
                    pool.map(lambda s, i: reenter(), [1])
                with self.assertRaisesRegex(RuntimeError, "re-entrant"):
                    pool.run_sweep(tasks(), analysis="sp")
                with self.assertRaisesRegex(RuntimeError, "re-entrant"):
                    pool.run_sweep(ReenterOnIter())
                with self.assertRaisesRegex(RuntimeError, "re-entrant"):
                    pool.map(lambda s, i: i, tasks())
                # Both the submitting thread and the worker can be reused.
                self.assertEqual(pool.map(lambda s, i: i, [3])[0].result, 3)
            with z.ZamsSessionPool(PAD) as other:
                row = pool.map(lambda s, i: other.run_sweep([{}], analysis="sp"), [1])[0]
                self.assertAlmostEqual(row.result[0].result.vector("s_2_1_re")[0], .5)

    def test_file_snapshot_never_needs_original_includes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "pad.sp"
            path.write_text("pad\n.include circuit.inc\n.end\n", encoding="utf-8")
            (path.parent / "circuit.inc").write_text(PAD.split("\n", 1)[1], encoding="utf-8")
            pool = z.ZamsSessionPool(path)
        with pool:
            rows = pool.run_sweep([{"r": 200}, {}], analysis="sp")
            self.assertAlmostEqual(rows[1].result.vector("s_2_1_re")[0], .5)

    def test_pool_guards_before_native_calls(self):
        for kwargs in ({"workers": 0}, {"workers": -1}, {"workers": True},
                       {"threads_per_worker": 0}, {"threads_per_worker": 21},
                       {"workers": CAPACITY, "threads_per_worker": 2},
                       {"workers": CAPACITY + 1}, {"isolation": "other"},
                       {"max_in_flight": 0}, {"max_in_flight": -1}):
            with self.assertRaises(ValueError):
                z.ZamsSessionPool(AC, **kwargs)
        with self.assertRaisesRegex(NotImplementedError, "zams rpc --stdio.*V13-3b"):
            z.ZamsSessionPool(AC, isolation="process")

    def test_rf_fail_closed_and_transactional(self):
        with z.ZamsSession() as session:
            session.source_text(PAD)
            before = bits(session.sp())
            for source in (PAD, NOISE):
                for card in (".lib absent.lib tt", "pre_osdi absent.osdi",
                             'Yload out 0 nport file="absent.s1p"',
                             "M1 d g 0 0 nch l=1u w=2u\n.model nch nmos level=54"):
                    bad = source.replace(".end", card + "\n.end")
                    self.assert_status(z.ZAMS_E_UNSUPPORTED, session.source_text, bad)
                    self.assert_status(z.ZAMS_E_UNSUPPORTED, z.ZamsSessionPool, bad)
            for option in ("0 mode=mm", "1"):
                self.assert_status(z.ZAMS_E_UNSUPPORTED, session.source_text,
                                   PAD.replace("5k 0", "5k " + option))
            self.assertEqual(bits(session.sp()), before)
            session.source_text(BASE + ".op\n.end")
            self.assert_status(z.ZAMS_E_NOT_FOUND, session.sp)
            self.assert_status(z.ZAMS_E_NOT_FOUND, session.noise)


if __name__ == "__main__":
    unittest.main()
