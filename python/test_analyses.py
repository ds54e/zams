"""End-to-end ABI 2 tests. Set ZAMS_LIB to the freshly built shared library."""

import concurrent.futures
import copy
import ctypes as ct
import json
import math
import statistics
import struct
import unittest

if __package__:
    from . import pyzams as z
    from .test_pyzams import cold
else:
    import pyzams as z
    from test_pyzams import cold


LOAD = """switched load
.param load=1000 gain=1
V1 in 0 PULSE(0 {gain} 3n 1n 1n 30n 50n)
R1 in out 1k
Rload out 0 {load}
C1 out 0 1p
.tran 0.1n 10n
.end"""
FORK = 3e-9
EDITS = [{"load": r} for r in (1000, 2000, 3000, 4000)]


def graph(r):
    # The driver and an isolated block should both survive the edit.
    ground = z.ZAMS_GROUND
    devices = [("IPULSE", 0, ground, 0, 0., 0.001, 1e-9, 1e-9, 1e-9, 3e-9, 8e-9)]
    ports = []
    for i in range(8):
        devices.extend([("R", i, 0, ground, r if i == 1 else 1000),
                        ("C", i, 0, ground, 0.2e-12)])
        if 0 < i < 7:
            ports.append((0 if i == 1 else 1, 0, i, 0, 0.001, False))
    return z.EcoGraph([1] * 8, devices, ports)


class AnalysisTests(unittest.TestCase):
    def assert_error(self, code, func, *args, **kwargs):
        with self.assertRaises(z.ZamsError) as raised:
            func(*args, **kwargs)
        self.assertEqual(raised.exception.status, code)
        return str(raised.exception)

    def test_four_edited_forks_against_cold_suffix_zero_ulp(self):
        with z.ZamsSession(4) as session:
            session.source_text(LOAD)
            mark = session.snapshot(FORK, editable=["Rload"])
            session.set_param("gain", 2)
            session.source_text("replacement\nV1 x 0 1\nR1 x 0 1k\n.end")
        with mark:
            reports = mark.fork_many(EDITS, threads=4)
            self.assertEqual(reports, mark.fork_many(EDITS, threads=1))
            self.assertEqual(len({r["waveform_hash"] for r in reports}), 4)
            with concurrent.futures.ThreadPoolExecutor(4) as pool:
                results = list(pool.map(mark.fork_result, EDITS))
            for edit, report, branch in zip(EDITS, reports, results):
                # Before the first pulse all loads have zero V, I and stored
                # charge. A cold run with the edited load has the same prefix.
                with z.ZamsSession(1) as ref:
                    ref.source_text(LOAD.replace("load=1000", f"load={edit['load']}"))
                    with ref.snapshot(0, editable=["Rload"]) as bias:
                        cold = bias.fork_result()
                index = list(cold.vector("time_s")).index(FORK)
                self.assertGreater(index, 0)
                self.assertEqual(report["prefix_steps"], index)
                self.assertEqual(report, branch.report)
                self.assertEqual(branch.names, cold.names)
                for name in branch.names:
                    self.assertEqual(bytes(branch.vector(name)), bytes(cold.vector(name)[index:]))
            tail = results[-1].vector("v(out)")[-2:]
            with self.assertRaises(TypeError):
                copy.copy(mark)
        mark.close()
        self.assert_error(z.ZAMS_E_INVALID_ARG, mark.fork)
        self.assertGreater(tail[-1], 0.79)

    def test_concurrent_fork_errors_are_private(self):
        with z.ZamsSession() as session:
            session.source_text(LOAD)
            with session.snapshot(5e-9, ["Rload"]) as mark:
                self.assert_error(z.ZAMS_E_NOT_FOUND, session.set_param, "no_such", 1)
                original = z._lib.zams_last_error(session._handle)
                expected = mark.fork({"load": 300})
                self.assert_error(z.ZAMS_E_UNSUPPORTED, mark.fork, {"gain": 2})

                def run(i):
                    if i % 2:
                        return self.assert_error(z.ZAMS_E_NOT_FOUND, mark.fork, {f"bad{i}": 1})
                    return mark.fork({"load": 300})

                with concurrent.futures.ThreadPoolExecutor(8) as pool:
                    for i, out in enumerate(pool.map(run, range(64))):
                        if i % 2:
                            self.assertEqual(out, f"unknown parameter bad{i}")
                        else:
                            self.assertEqual(out, expected)
                self.assertEqual(z._lib.zams_last_error(session._handle), original)
                self.assert_error(z.ZAMS_E_INVALID_ARG, mark.fork, {"load": 0})
                self.assert_error(z.ZAMS_E_INVALID_ARG, mark.fork, {"load": 3, "LOAD": 4})
                self.assertNotEqual(mark.fork()["waveform_hash"], expected["waveform_hash"])

    def test_multiple_load_edits_and_reversed_current(self):
        deck = ("bias\n.param demand=1m load=1k\nI1 0 out dc {demand}\n"
                "R1 out 0 {load}\n.tran 1n 10n\n.end")
        with z.ZamsSession() as session:
            session.source_text(deck)
            session.set_param("load", 2000)
            with session.snapshot(5e-9, ["I1", "R1"]) as mark:
                edits = {"load": 3000, "demand": 2e-3}
                self.assertEqual(mark.fork_result(edits).vector("v(out)")[-1], 6.)
                self.assertEqual(mark.fork_result().vector("v(out)")[-1], 2.)
            with session.snapshot(5e-9, ["I1"], noise=z.TransientNoise(1e9, 42)) as mark:
                self.assertNotEqual(mark.fork(), mark.fork({"demand": 2e-3}))
            self.assert_error(z.ZAMS_E_UNSUPPORTED, session.snapshot, 5e-9, ["R1"],
                              noise=z.TransientNoise(1e9))

    def test_watch_pass_fail_and_deadline(self):
        with z.ZamsSession() as session:
            session.source_text(LOAD)
            passed = [z.NoRailCollapse("out", 0.4, 6e-9),
                      z.MustCrossBy("out", 0.4, 7e-9),
                      z.SettleWithinBy("out", 0.5, 0.01, 1e-9, 9e-9)]
            failed = [z.NoRailCollapse("out", 0.6, 6e-9),
                      z.MustCrossBy("out", 0.4, 7e-9, rising=False),
                      z.SettleWithinBy("out", 0.8, 0.01, 1e-9, 8e-9)]
            with session.snapshot(0.) as mark:
                full = mark.fork()
                for spec in passed:
                    self.assertEqual(session.run_watch(spec), full)
                for spec in failed:
                    report = session.run_watch(spec)
                    self.assertEqual(report, mark.fork(watch=spec))
                    self.assertTrue(report["aborted"])
                    self.assertFalse(report["passed"])
                    self.assertEqual(report["violated_clause"], 0)
                    self.assertLess(report["accepted_steps"], full["accepted_steps"])
                    self.assertLess(report["abort_time"], 1e-8)
                    self.assertNotEqual(report["waveform_hash"], full["waveform_hash"])
                    json.dumps(report, allow_nan=False)
            at_stop = session.run_watch(z.MustCrossBy("out", 2., 1e-8))
            self.assertFalse(at_stop["aborted"])
            self.assertFalse(at_stop["passed"])
            self.assertIsNone(at_stop["abort_time"])
            self.assertEqual(at_stop["violated_clause"], 0)
            with session.snapshot(FORK) as mark:
                abort = mark.fork(watch=z.NoRailCollapse("out", 0.8))
                self.assertEqual(abort["abort_time"], FORK)
                self.assertEqual(abort["accepted_steps"], 0)

    def test_watch_and_snapshot_validation(self):
        with z.ZamsSession() as session:
            session.source_text(LOAD)
            for t in (math.nan, math.inf, -1., 1.):
                self.assert_error(z.ZAMS_E_INVALID_ARG, session.snapshot, t)
            for spec in (None, z.NoRailCollapse("out", math.nan),
                         z.NoRailCollapse("out", 0, -1.),
                         z.MustCrossBy("out", math.inf, 1e-9),
                         z.MustCrossBy("out", 0., 1e-9, rising=2),
                         z.MustCrossBy("out", 0., 5.),
                         z.SettleWithinBy("out", 0., -1., 1e-9, 1e-9),
                         z.SettleWithinBy("out", 0., 1., 0., 1e-9),
                         z.SettleWithinBy("out", 1e308, 1e308, 1e-9, 2e-9)):
                self.assert_error(z.ZAMS_E_INVALID_ARG, session.run_watch, spec)
            self.assert_error(z.ZAMS_E_NOT_FOUND, session.run_watch,
                              z.NoRailCollapse("missing", 1))
            self.assert_error(z.ZAMS_E_UNSUPPORTED, session.snapshot, FORK, ["C1"])

    def test_typed_noise_replay_and_flicker_opt_in(self):
        seed = 2**64 - 1
        with z.ZamsSession(1) as one, z.ZamsSession(4) as four:
            for session in (one, four):
                session.source_text(LOAD)
            def run(session, seed, scale=1.):
                return session.run_tran(noise_fmax=1e9, noise_seed=seed, noise_scale=scale)
            a, b = run(one, seed), run(four, seed)
            self.assertEqual(a.report, b.report)
            self.assertEqual(bytes(a.vector("v(out)")), bytes(b.vector("v(out)")))
            self.assertNotEqual(a.report, run(one, seed - 1).report)
            self.assertEqual(run(one, 17, 0.).report, run(one, 18, 0.).report)
            cfg = z.TransientNoise(1e9, seed)
            self.assertEqual(a.report, one.run_watch(z.NoRailCollapse("out", -1), noise=cfg))
            with four.snapshot(3.2e-9, noise=cfg) as mark:
                self.assertEqual(mark.fork_many([{}] * 4, threads=4), [mark.fork()] * 4)
            self.assertIsNone(one.run_tran().report)
            for kw in (dict(noise_fmax=0), dict(noise_fmax=math.nan),
                       dict(noise_seed=1), dict(noise_fmax=1e9, noise_seed=-1),
                       dict(noise_fmax=1e9, noise_seed=2**64),
                       dict(noise_fmax=1e9, noise_scale=-1.),
                       dict(noise_fmax=1e9, noise_flicker=2)):
                self.assert_error(z.ZAMS_E_INVALID_ARG, one.run_tran, **kw)
            one.source_text("diode\nV1 in 0 1.2\nR1 in out 1k\nD1 out 0 dn\n"
                            ".model dn d(is=1e-14 n=1.1 kf=1e-20 af=1)\n.tran 1n 100n\n.end")
            self.assert_error(z.ZAMS_E_UNSUPPORTED, run, one, seed)
            flicker = one.run_tran(noise_fmax=1e9, noise_seed=seed, noise_flicker=True)
            self.assertTrue(all(map(math.isfinite, flicker.vector("v(out)"))))

    def test_legacy_noise_print_grid_matches_cli(self):
        card = ".trannoise fmax=1g seed=18446744073709551615 scale=1 flicker=no"
        deck = LOAD.replace(".end", f".save v(out)\n{card}\n.end")
        with z.ZamsSession() as session:
            session.source_text(deck)
            self.assert_error(z.ZAMS_E_UNSUPPORTED, session.run_tran, noise_fmax=1e9)
            result = session.run_tran()
        names, count, data = cold(deck, 1)
        self.assertEqual(result.names, names)
        rows = list(zip(*(result.vector(name) for name in names)))
        self.assertEqual(len(rows), count)
        self.assertEqual(b"".join(struct.pack("<dd", *row) for row in rows), data)

    def test_mfmc_nested_draws_exclude_pilot_and_match_estimator(self):
        draws = {}

        def measure(tier, sample, x):
            draws[tier, sample] = x[0]
            return (-x[0], 1) if tier else (x[0], 10)

        def run(threads):
            return z.mfmc(measure, [1.], n_pilot=8, budget=512, threads=threads, seed=42)

        report = run(1)
        self.assertEqual(report, run(4))
        self.assertEqual(report["mode"], "MultiFidelity")
        self.assertEqual(report["rho"], [1., -1.])
        self.assertEqual(report["alpha"], [1., -1.])
        self.assertEqual(report["samples"], [2, 404])
        # Exact negative control leaves the fresh, long-prefix mean.
        low = [draws[1, i] for i in range(8, 412)]
        self.assertEqual([draws[0, 8], draws[0, 9]], low[:2])
        self.assertAlmostEqual(report["mean"], statistics.mean(low), places=14)
        self.assertAlmostEqual(report["variance"], statistics.variance(low[:2]) / 404)
        radius = 12.706204736432095 * math.sqrt(report["variance"])
        self.assertEqual(report["ci95"], [report["mean"] - radius, report["mean"] + radius])
        self.assertEqual(report["speedup"], 4040/512)
        scaled = z.mfmc(lambda t, i, x: (-x[0], 0.125) if t else (x[0], 1.25),
                        [1.], n_pilot=8, budget=64, seed=42)
        self.assertEqual(scaled, dict(report, total_cost=report["total_cost"] / 8))
        fallback = z.mfmc(lambda t, i, x: (1., 1.), [0.], budget=20, n_pilot=4)
        self.assertEqual(fallback["mode"], "FallbackPlainMc")
        self.assertIsNone(fallback["speedup"])
        json.dumps(fallback, allow_nan=False)

    def test_danskin_six_sigma_and_competing_modes(self):
        def margin(u, p):
            if p[0] - u[0] <= p[1] - u[1]:
                return p[0] - u[0], [-1, 0], [1, 0]
            return p[1] - u[1], [0, -1], [0, 1]

        smooth = z.danskin_mpp(margin, [6., 7.], 2)
        self.assertEqual(smooth["beta"], 6.)
        self.assertEqual(smooth["u_star"], [6., 0.])
        self.assertEqual(smooth["smoothness"], "Smooth")
        self.assertEqual(smooth["grad_beta_wrt_p"], [1., 0.])
        self.assertGreater(smooth["eval_count"], 0)
        tied = z.danskin_mpp(margin, [6., 6.], 2)
        self.assertEqual(tied, z.danskin_mpp(margin, [6., 6.], 2, threads=4))
        self.assertEqual(tied["smoothness"], "MultiMppSubgradient")
        self.assertIsNone(tied["grad_beta_wrt_p"])
        self.assertEqual([mode["u_star"] for mode in tied["active_modes"]], [[6., 0.], [0., 6.]])

    def test_callback_failure_is_terminal(self):
        def fail(*args):
            raise ValueError("unresolved draw")

        with self.assertRaisesRegex(ValueError, "unresolved draw"):
            z.mfmc(fail, [1.], threads=4)
        self.assert_error(z.ZAMS_E_INVALID_ARG, z.mfmc, lambda *args: (math.nan, 1), [1.])
        self.assert_error(z.ZAMS_E_INVALID_ARG, z.danskin_mpp, lambda u, p: (6, [], [1]), [6], 1)
        self.assert_error(z.ZAMS_E_SOLVE, z.danskin_mpp, lambda u, p: (6, [0], [1]), [6], 1)
        self.assert_error(z.ZAMS_E_INVALID_ARG, z.mfmc, fail, [1], budget=1e100)

    def test_merkle_delta_fanout_is_deterministic(self):
        base, new = graph(1000), graph(1100)

        def run(edited, threads):
            return z.delta_eco(base, edited, step_s=1e-10, steps=80, threads=threads)

        report = run(new, 1)
        self.assertEqual(report, run(new, 4))
        self.assertEqual(report["mode"], "SynchronousReuse")
        self.assertEqual(report["cone_ratio"], 6/8)
        self.assertEqual(report["reused_blocks"], [0, 7])
        self.assertLess(report["peak_err_v"], 1e-12)
        self.assertLess(report["kcl_residual_a"], 1e-12)
        same = run(base, 4)
        self.assertEqual(same["cone_ratio"], 0.)
        self.assertNotEqual(report["cert_hash"], same["cert_hash"])
        reordered = z.EcoGraph(new.nodes, new.devices[::-1], new.ports[::-1])
        self.assertEqual(report, run(reordered, 4))

    def test_certificate_distinguishes_identical_quiet_waveforms(self):
        def quiet(r):
            return z.EcoGraph([1], [("R", 0, 0, z.ZAMS_GROUND, r)])

        a = z.delta_eco(quiet(1), quiet(1), step_s=1e-9, steps=4)
        b = z.delta_eco(quiet(1), quiet(2), step_s=1e-9, steps=4)
        self.assertEqual(a["waveform_hash"], b["waveform_hash"])
        self.assertNotEqual(a["cert_hash"], b["cert_hash"])

    def test_delta_rejects_bad_graphs_and_excessive_total_work(self):
        for bad in (z.EcoGraph([], []), z.EcoGraph([1025, 1024], []),
                    z.EcoGraph([1], [("R", 0, 1, 0, 1)]),
                    z.EcoGraph([1], [("R", 0, 0, z.ZAMS_GROUND, math.inf)]),
                    z.EcoGraph([1], [], [(0, 0, 1, 0, 1, False)])):
            self.assert_error(z.ZAMS_E_INVALID_ARG, z.delta_eco, bad, graph(1000),
                              steps=2, step_s=1e-9)
        self.assert_error(z.ZAMS_E_INVALID_ARG, z.delta_eco, graph(1000), graph(1000),
                          steps=100_000, step_s=1e-9)

    def test_raw_abi_rejects_bad_sizes_and_stale_handles(self):
        lib = z._lib
        out = ct.c_void_p(42)
        with z.ZamsSession() as session:
            session.source_text(LOAD)
            mark = session.snapshot(0.)
            stale = mark._handle.value
            mark.close()
            buf = ct.create_string_buffer(12)
            self.assertEqual(lib.zams_snapshot_fork(stale, None, 0, None, ct.byref(out),
                                                     buf, len(buf)), z.ZAMS_E_INVALID_ARG)
            self.assertFalse(out)
            self.assertTrue(buf.value)
            self.assertEqual(lib.zams_snapshot_free(stale), z.ZAMS_E_INVALID_ARG)
            noise = z._Noise(1, 1e9, 0, 1, 0)
            self.assertEqual(lib.zams_session_run_tran_noise(session._handle, noise,
                                                             ct.byref(out)), z.ZAMS_E_INVALID_ARG)
            self.assertFalse(out)
            self.assertEqual(lib.zams_result_free(session._handle), z.ZAMS_E_INVALID_ARG)
        self.assertEqual(lib.zams_session_close(session._handle), z.ZAMS_E_INVALID_ARG)
        self.assertIsNone(lib.zams_last_error(session._handle))


if __name__ == "__main__":
    unittest.main()
