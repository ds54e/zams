#!/usr/bin/env python3
"""Measure live Zams workflows. Each pair is a complete A-B-B-A block.

A uses cold CLI calls or a grid. B uses the new commands. K6 instead compares
the candidate executable at 1T and 4T. No network, external decks or Python
packages are needed. For a smoke test, pass --zams-bin PATH --pairs 1.
"""

import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import struct
import subprocess
import sys
import tempfile
import threading
import time


TIMEOUT = 120
TURN_DECK = """* Diode clamp with a transient load step
.param bias=1000
V1 in 0 1
R1 in out {bias}
D1 out 0 1e-12 0.026
C1 out 0 0.5p
I1 0 out PWL(0 0 0.1n 0 0.2n 100u 2n 100u)
.option method=trbdf2 reltol=1e-6 abstol=1e-13 vntol=1e-9
.tran 100p 1.6n
.end
"""
EDITS = range(800, 2400, 50)
TURN_PROBES = ("v(out)", "v(in)", "i(v1)")
ISLAND_PROBES = tuple(f"v(n{i})" for i in range(8))


def island_deck(edited):
    # Only slope changes need breakpoints. Delta needs two steps per segment.
    # Resolve the cold waveform to better than the 1e-10 V parity limit.
    # Stay below delta's 20-row preview cap, including the initial bias.
    lines = ["""* Independent nonlinear clamp islands
.model clamp d(is=1p n=1)
.options method=be reltol=1e-8 abstol=1e-16 vntol=1e-11
.subckt cell rail out r=1k
R1 rail out {r}
R2 out 0 2k
D1 out 0 clamp
.ends
Vin rail 0 pwl(0 0 4n 1.2 8n 0)"""]
    for i in range(len(ISLAND_PROBES)):
        resistance = 1600 if edited and i == 0 else 900 + 50 * i
        lines.append(f"X{i} rail n{i} cell r={resistance}")
    lines.extend([".tran 1n 8n", ".save " + " ".join(ISLAND_PROBES), ".end"])
    return "\n".join(lines) + "\n"


SIZING = """* Diode-loaded divider
.param top=1600 bot=900
.options reltol=1e-10 abstol=1e-15 vntol=1e-12
Vdd rail 0 1.2
Rtop rail out {top}
Rbot out 0 {bot}
D1 out 0 junction
.model junction D(is=1e-14 n=1)
.op
.end
"""
TARGET = "v(out)=0.6;v(out)>=580m;v(out)<=620m;i(vdd)>=-800u"
PVT = """* Process, supply and temperature dependent divider
.param vdd=1 r=2 process=1
.step param vdd list 0.9 1.1
.step param process list 0.9 1.1
.temp -40 60
Vdd rail 0 {vdd}
R1 rail out {r*1k}
R2 out 0 {1k*(process+(temp-10)/500)}
C1 out 0 1p
.tran 1n 4n
.save v(out)
.end
"""
SIGMA = """* Reference with 10 mV input sigma
.param ref=0.46
Vref in 0 {ref}
R1 in out 1k
R2 out 0 1k
.op
.end
"""
PARAMETERS = {f"p{i}": (i + 1) * 2**-15 for i in range(24)}


def summer_deck():
    # A weighted transconductance summer with an independent filtered ramp.
    # Dyadic gains and perturbations make each nonzero derivative exact in
    # binary64. The same 24-input circuit is used at both parameter counts.
    lines = ["* Weighted trim DAC", ".options method=trap reltol=1e-4 abstol=1e-15 vntol=1e-8"]
    for i, (name, value) in enumerate(PARAMETERS.items()):
        lines.extend([f".param {name}={value}", f"V{i} x{i} 0 {{{name}}}",
                      f"G{i} 0 out x{i} 0 {(i+1) * 2**-10}"])
    lines.append("""R1 out 0 1024
Rf ramp 0 1024
Cf ramp 0 1p
Gstep 0 out ramp 0 0.0009765625
Istep 0 ramp pwl(0 0 1n 0.000244140625 2n 0.0001220703125)
.tran 250p 2n
.save v(out)
.end
""")
    return "\n".join(lines)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def number(x):
    require(type(x) in (int, float) and math.isfinite(x), f"invalid number {x!r}")
    return x


def schedule(pairs):
    require(type(pairs) is int and pairs > 0, "expected positive --pairs")
    return "ABBA" * pairs


def stats(samples):
    require(len(samples) >= 2 and all(math.isfinite(x) and x > 0 for x in samples),
            "invalid wall times")
    q1, _, q3 = statistics.quantiles(samples, n=4, method="inclusive")
    return {"samples_s": samples, "min_s": min(samples), "max_s": max(samples),
            "median_s": statistics.median(samples), "q1_s": q1, "q3_s": q3, "iqr_s": q3 - q1}


def abba(pairs, baseline, candidate):
    """Time complete workflows. Keep grading and independent replays off the clock."""
    samples = {"A": [], "B": []}
    first = {}
    for index, side in enumerate(schedule(pairs), 1):
        run = baseline if side == "A" else candidate
        start = time.perf_counter()
        result = run()
        samples[side].append(time.perf_counter() - start)
        # Each side must reproduce its entire observation on every repetition.
        if side in first:
            require(first[side] == result, f"nondeterministic result at sample {index} ({side})")
        else:
            first[side] = result
        del result  # Release repeated waveforms before the next timer starts.
    a, b = stats(samples["A"]), stats(samples["B"])
    timing = {"baseline": a, "candidate": b, "speedup": a["median_s"] / b["median_s"]}
    return timing, first["A"], first["B"]


class Cli:
    def __init__(self, path, work, threads):
        self.path, self.work, self.threads = path, work, threads
        self.env = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS=str(threads),
                        OMP_DYNAMIC="FALSE", TMPDIR=str(work), CLAUDE_CODE_TMPDIR=str(work))

    def workers(self, threads):
        return Cli(self.path, self.work, threads)

    def argv(self, *args):
        return [self.path, *args, "--threads", str(self.threads)]

    def __call__(self, *args):
        proc = subprocess.run(self.argv(*args), cwd=self.work, env=self.env,
                              capture_output=True, timeout=TIMEOUT)
        if proc.returncode:
            log = (proc.stdout + proc.stderr).decode(errors="replace")[-800:]
            raise ValueError(f"{args[0]} exited {proc.returncode}: {log}")
        return proc.stdout

    def wave(self, deck, probes, *args):
        # Consume then remove each private recording so a missing output can
        # never inherit the previous solve. RAW includes t=0 and binary64 data.
        path = self.work / "wave.raw"
        self("sim", deck, *args, "--raw-out", path.name)
        data = path.read_bytes()
        path.unlink()
        header, payload = data.split(b"Binary:\n", 1)
        fields, variables = header.decode("ascii").split("Variables:\n")
        meta = dict(line.split(": ", 1) for line in fields.splitlines())
        names = [line.split()[1] for line in variables.splitlines()]
        require(names == ["time", *probes] and meta["Plotname"] == "Transient Analysis"
                and meta["Flags"] == "real" and int(meta["No. Variables"]) == len(names),
                f"{deck}: unexpected RAW signals {names}")
        rows = list(struct.iter_unpack(f"={len(names)}d", payload))
        require(len(rows) == int(meta["No. Points"]) and len(rows) >= 2
                and all(math.isfinite(x) for row in rows for x in row)
                and rows[0][0] == 0 and all(a[0] < b[0] for a, b in zip(rows, rows[1:])),
                f"{deck}: invalid RAW waveform")
        return rows


def csv_rows(data, header, count):
    lines = data.decode("ascii").splitlines()
    require(lines and lines[0] == header and len(lines) == count + 1,
            f"expected {count} rows of {header}")
    width = len(header.split(","))
    rows = [tuple(number(float(x)) for x in line.split(",")) for line in lines[1:]]
    require(all(len(row) == width for row in rows), "bad CSV width")
    return rows


def result(data, command):
    doc = json.loads(data)
    require(doc["schema"] in ("zams.result/2", "zams.result/3") and doc["command"] == command
            and doc["exit_code"] == 0 and doc["status"] in ("PASS", "COMPLETED")
            and doc["truncated"] is False
            and all(c["status"] == "PASS" for c in doc["checks"])
            and all(d["severity"] != "error" for d in doc["diagnostics"]),
            f"failed or incomplete {command} result")
    return doc


def optimum(data, method):
    doc = result(data, "opt")
    s = doc["summary"]
    require(doc["status"] == "PASS" and s["method"] == method and s["converged"] is True
            and type(s["evaluations"]) is int and 0 < s["evaluations"] <= 64
            and type(s["circuit_evaluations"]) is int and s["circuit_evaluations"] >= s["evaluations"]
            and s["constraint_margins"]
            and all(number(m) >= 0 for m in s["constraint_margins"].values()),
            f"{method} failed to converge or certify its constraints")
    number(s["objective"])
    number(s["initial_objective"])
    require({c["name"]: c["margin"] for c in doc["checks"]} == s["constraint_margins"],
            f"{method} checks do not certify every margin")
    return s


def session(cli):
    """Wait for each reply before issuing the next turn in one live process."""
    with tempfile.TemporaryFile(dir=cli.work) as log, subprocess.Popen(
            cli.argv("rpc", "--stdio"), cwd=cli.work, env=cli.env,
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log) as proc:
        def call(index, method, **params):
            msg = {"jsonrpc": "2.0", "id": index, "method": method, "params": params}
            proc.stdin.write((json.dumps(msg) + "\n").encode())
            proc.stdin.flush()
            line = proc.stdout.readline()
            require(line.endswith(b"\n"), f"RPC stopped or timed out at {method} #{index}")
            reply = json.loads(line)
            require(isinstance(reply, dict) and reply.get("jsonrpc") == "2.0"
                    and type(reply.get("id")) is int and reply["id"] == index
                    and "result" in reply and "error" not in reply,
                    f"invalid {method} reply #{index}: {line[:240]!r}")
            return reply["result"]

        timer = threading.Timer(TIMEOUT, proc.kill)
        timer.start()
        try:
            sid = call(1, "session.open")["session"]
            require(type(sid) is int and sid > 0, "invalid RPC session")
            loaded = call(2, "session.load_deck", session=sid, deck=TURN_DECK)
            require(loaded["loaded"] is True, "RPC failed to load circuit")
            turns = [call(i, "sim.run", session=sid, analysis="tran", overrides={"bias": r})
                     for i, r in enumerate(EDITS, 3)]
            closed = call(len(EDITS) + 3, "session.close", session=sid)
            require(closed["closed"] is True, "RPC failed to close")
            proc.stdin.close()
            require(not proc.stdout.read(), "extra RPC replies")
            code = proc.wait()
            log.seek(0)
            require(code == 0, f"rpc exited {code}: {log.read(800)!r}")
            return turns
        finally:
            timer.cancel()
            if proc.poll() is None:
                proc.kill()


def k1(a, b, pairs):
    def cold():
        return [a.wave("turn.sp", TURN_PROBES, "--probe", ",".join(TURN_PROBES),
                       "--set", f"bias={r}", "--wave-grid", "accepted") for r in EDITS]

    timing, reference, turns = abba(pairs, cold, lambda: session(b))
    require(len(turns) == len(reference) == 32, "missing RPC turns")
    endpoints = []
    for r, rows, turn in zip(EDITS, reference, turns):
        waves, metrics = turn["waveforms"], turn["metrics"]
        require(turn["analysis"] == "tran" and metrics["samples"] == len(rows)
                and rows[-1][0] == 1.6e-9, f"incomplete turn at bias={r}")
        for name, column in zip(("time", *TURN_PROBES), zip(*rows)):
            require(tuple(map(number, waves[name])) == column,
                    f"RPC parity failed at bias={r} for {name}")
            if name != "time":
                require(number(metrics["final"][name]) == column[-1],
                        f"RPC final {name} mismatch at bias={r}")
        endpoints.append(rows[-1][1])
    require(len(set(endpoints)) == len(EDITS), "bias overrides did not take effect")
    return timing, {"turns": len(turns), "samples": sum(map(len, reference)),
                    "bias_ohm": list(EDITS), "final_v": endpoints, "max_abs_error": 0.0}


def delta(cli):
    return cli("delta", "base.sp", "edited.sp", "--json")


def check_delta(data, cold):
    doc = result(data, "delta")
    s = doc["summary"]
    require(s["certified"] is True and s["mode"] == "incremental"
            and s["fallback_reason"] is None
            and type(s["reused_partitions"]) is int and s["reused_partitions"] > 0
            and s["dirty_partitions"] == 1 and s["changed_blocks"] == ["x0"],
            "ECO did not certify localized partition reuse")
    run, = doc["runs"]
    table = run["table"]
    rows = table["rows"]
    require([c["name"] for c in table["columns"]] == ["time_s", *ISLAND_PROBES]
            and table["truncated"] is False
            and table["total_rows"] == len(rows) == len(cold) == s["samples"] == 9
            and s["tstop_s"] == 8e-9, "incomplete ECO waveform")
    peak = 0.0
    for i, (x, y) in enumerate(zip(cold, rows)):
        require(len(x) == len(y) == len(ISLAND_PROBES) + 1 and x[0] == y[0] == i * 1e-9,
                f"ECO grid mismatch at sample {i}")
        peak = max(peak, max(abs(number(u) - number(v)) for u, v in zip(x[1:], y[1:])))
    require(peak <= 1e-10, f"ECO waveform parity failed: {peak:g} V")
    require(rows[4][1] > 0.4 and rows[4][2] > rows[4][1]
            and all(s["endpoints"][p] == v for p, v in zip(ISLAND_PROBES, rows[-1][1:])),
            "invalid ECO response or endpoints")
    return {"certified": True, "reused_partitions": s["reused_partitions"],
            "dirty_partitions": s["dirty_partitions"], "samples": len(rows),
            "probes": len(ISLAND_PROBES), "max_abs_error_v": peak, "limit_v": 1e-10}


def k2(a, b, pairs):
    timing, cold, edited = abba(pairs, lambda: a.wave("edited.sp", ISLAND_PROBES),
                                lambda: delta(b))
    return timing, check_delta(edited, cold)


def dc(cli, top, bot):
    data = cli("dc", "sizing.sp", "--probe", "v(out),i(vdd)",
               "--set", f"top={top}", "--set", f"bot={bot}")
    return csv_rows(data, "v(out),i(vdd)", 1)[0]


def fd_size(cli):
    # Minimum-norm Gauss-Newton update for the same squared voltage residual.
    # Count both sides of every central difference and the final design.
    evaluations = 0

    def evaluate(top, bot):
        nonlocal evaluations
        require(evaluations < 64, "finite-difference sizing exhausted its evaluation budget")
        evaluations += 1
        return dc(cli, top, bot)

    top, bot, h = 1600., 900., 0.1
    while True:
        v, current = evaluate(top, bot)
        if evaluations == 1:
            initial = (v - 0.6)**2
        if abs(v - 0.6) <= 1e-8 and current >= -8e-4:
            return {"evaluations": evaluations, "parameters": {"top": top, "bot": bot},
                    "initial_objective": initial, "objective": (v - 0.6)**2,
                    "responses": {"v(out)": v, "i(vdd)": current}}
        require(500 + h <= top <= 2000 - h and 500 + h <= bot <= 3000 - h,
                "finite-difference stencil outside sizing bounds")
        dt = (evaluate(top + h, bot)[0] - evaluate(top - h, bot)[0]) / (2 * h)
        db = (evaluate(top, bot + h)[0] - evaluate(top, bot - h)[0]) / (2 * h)
        scale = (0.6 - v) / (dt * dt + db * db)
        top, bot = top + scale * dt, bot + scale * db


def size(cli):
    return cli("opt", "sizing.sp", "--method", "dbo", "--param", "top=500:2000",
               "--param", "bot=500:3000", "--objective", TARGET, "--budget", "64", "--json")


def check_size(s):
    top, bot = (number(s["parameters"][k]) for k in ("top", "bot"))
    v, current = (number(s["responses"][k]) for k in ("v(out)", "i(vdd)"))
    require(500 <= top <= 2000 and 500 <= bot <= 3000 and current >= -8e-4
            and abs(v - 0.6) <= 1e-8 and abs((v - 0.6)**2 - number(s["objective"])) <= 1e-22
            and s["objective"] < number(s["initial_objective"]), "sizing objective or bounds failed")
    return v, current


def k3(a, b, pairs):
    timing, fd, data = abba(pairs, lambda: fd_size(a), lambda: size(b))
    opt = optimum(data, "dbo")
    va, _ = check_size(fd)
    vb, current = check_size(opt)
    # Independent primal replay is validation, outside both timing arms.
    v, i = dc(b, **opt["parameters"])
    require(abs(v - vb) <= 1e-10 and abs(i - current) <= 1e-12
            and abs(va - vb) <= 1e-8
            and abs(fd["initial_objective"] - opt["initial_objective"]) <= 1e-12,
            "sizing failed DC replay or equal-accuracy parity")
    na, nb = fd["evaluations"], opt["circuit_evaluations"]
    require(nb == opt["evaluations"] < na, "no reduction in circuit evaluations")
    return timing, {"baseline_evaluations": na, "candidate_evaluations": nb,
                    "evaluation_speedup": na / nb, "baseline_v": va, "candidate_v": vb,
                    "baseline_objective": fd["objective"], "candidate_objective": opt["objective"],
                    "initial_objective": opt["initial_objective"], "target_v": 0.6,
                    "tolerance_v": 1e-8, "dc_replay_v": v, "converged": True}


CORNERS = tuple(itertools.product((0.9, 1.1), (0.9, 1.1), (-40, 60)))


def grid(cli):
    # Batch each sweep into a single invocation. Both grids have 21 designs
    # and contain the exact optimum of their respective linear dividers.
    ratios = [i / 10 for i in range(5, 26)]
    refs = [i / 100 for i in range(40, 61)]
    tran = cli("study", "sim", "--corner", "PVT=pvt.sp", "--jobs", "1",
               "--set", "r=" + ",".join(map(str, ratios)))
    bias = cli("dc", "sigma.sp", "--probe", "v(out)", "--set", "ref=" + ",".join(map(str, refs)))
    title, body = tran.split(b"\n", 1)
    require(title == b"[PVT]", "missing study corner")
    rows = csv_rows(body, "vdd,process,temp,r,time_s,v(out)", len(CORNERS) * len(ratios) * 4)
    margins = {r: [] for r in ratios}
    points = itertools.product(CORNERS, ratios, range(1, 5))
    for (corner, r, step), row in zip(points, rows):
        require(row[:3] == corner and row[3] == r and row[4] == step * 1e-9,
                "unexpected PVT sweep coordinates")
        if step == 4:
            margins[r].append(min(row[5] - 0.35, 0.65 - row[5]))
    r = max(ratios, key=lambda x: min(margins[x]))
    # This linear circuit halves both the reference and its standard deviation.
    betas = {}
    for ref, (setting, v) in zip(refs, csv_rows(bias, "ref,v(out)", len(refs))):
        require(setting == ref and abs(v - ref / 2) <= 1e-12, "invalid reference sweep")
        betas[ref] = min(v - 0.215, 0.285 - v) / 0.005
    ref = max(refs, key=betas.get)
    return r, margins[r], ref, betas[ref]


def robust_size(cli):
    return {
        "pvt": cli("opt", "pvt.sp", "--method", "pvt", "--param", "r=0.5:2.5",
                   "--objective", "v(out)>=0.35;v(out)<=0.65", "--budget", "64", "--json"),
        "sigma": cli("opt", "sigma.sp", "--method", "dbo", "--param", "ref=0.4:0.6:0.01",
                     "--sigma", "6", "--objective", "v(out)>=0.215;v(out)<=0.285",
                     "--budget", "64", "--json"),
    }


def identical(serial, parallel):
    require(serial.keys() == parallel.keys() and serial, "missing thread comparison")
    hashes = {}
    for command, data in serial.items():
        one, four = sha256(data), sha256(parallel[command])
        require(data and data == parallel[command] and one == four,
                f"{command} 1T/4T byte parity failed: {one} != {four}")
        hashes[command] = {"1T": one, "4T": four}
    return hashes


def k4(a, b, pairs):
    timing, reference, data = abba(pairs, lambda: grid(a), lambda: robust_size(b))
    # Keep extra worker checks out of the measured opt workflow.
    serial = data if b.threads == 1 else robust_size(b.workers(1))
    parallel = data if b.threads == 4 else robust_size(b.workers(4))
    hashes = identical(serial, parallel)
    require(data == serial, "requested threads differ from serial opt output")
    pvt, sigma = optimum(data["pvt"], "pvt"), optimum(data["sigma"], "dbo")
    r, expected, ref, expected_beta = reference
    margins = [number(pvt["constraint_margins"][f"corner[{i}]"]) for i in range(len(CORNERS))]
    require(len(pvt["constraint_margins"]) == len(CORNERS) + 1
            and pvt["circuit_evaluations"] == len(CORNERS) * pvt["evaluations"]
            and pvt["initial_objective"] < 0 and abs(pvt["parameters"]["r"] - r) <= 1e-8
            and abs(pvt["objective"] - min(margins)) <= 1e-8
            and abs(min(margins) - 0.05) <= 1e-8
            and max(abs(x - y) for x, y in zip(expected, margins)) <= 1e-8,
            "PVT corner certificate disagrees with study grid")
    beta = number(sigma["responses"]["beta"])
    require(sigma["initial_objective"] < 6 <= beta and abs(sigma["objective"] - beta) <= 1e-8
            and abs(sigma["parameters"]["ref"] - ref) <= 1e-8
            and abs(sigma["constraint_margins"]["beta>=6"] - (beta - 6)) <= 1e-8
            and abs(beta - expected_beta) <= 1e-8, "six-sigma beta certificate failed")
    return timing, {"corners": len(CORNERS), "corner_margins_v": margins,
                    "pvt_ratio": pvt["parameters"]["r"], "reference_v": sigma["parameters"]["ref"],
                    "worst_margin_v": min(margins), "grid_worst_margin_v": min(expected),
                    "beta": beta, "grid_beta": expected_beta, "sigma_target": 6,
                    "converged": True, "sha256": hashes,
                    "sigma_diagnostics": json.loads(data["sigma"])["diagnostics"]}


def fd_gradients(cli, names):
    # Each transient includes a DC solve. Use both endpoints of exactly 2P
    # cold runs to differentiate the DC and transient readouts together.
    h = 2**-24
    derivatives, midpoints = [], []
    for name in names:
        minus, plus = [cli.wave("summer.sp", ("v(out)",), "--set", f"{name}={PARAMETERS[name] + d}")
                       for d in (-h, h)]
        require(minus[-1][0] == plus[-1][0] == 2e-9, "incomplete FD transient")
        derivatives.append(tuple((plus[i][1] - minus[i][1]) / (2 * h) for i in (0, -1)))
        midpoints.append(tuple((plus[i][1] + minus[i][1]) / 2 for i in (0, -1)))
    return derivatives, midpoints


def sensitivities(cli, names, analysis):
    data = cli("sens", "summer.sp", "--analysis", analysis, "--design", ",".join(names),
               "--probe", "v(out)")
    doc = json.loads(data)
    # sens --design uses an envelope without a spec verdict. Certify the
    # actual solver method and counters, including any silent FD fallback.
    p = doc["payload"]
    require(doc["schema"] == "zams.sens.design/1" and doc["status"] in ("UNKNOWN", "PASS")
            and p["analysis"] == analysis and p["probes"] == ["v(out)"] and p["fallback"] == "",
            f"invalid {analysis} sensitivity result")
    value, = p["values"]
    work = p["work"]
    require(work["fd"] == 0 and work["adjoints"] == 1
            and work["plain"] == int(analysis == "dc") and work["taped"] == int(analysis == "tran")
            and (analysis != "tran" or work["accepted"] > 0),
            f"expected one {analysis} primal and one adjoint, got {work}")
    require([c["name"] for c in p["parameters"]] == names, "incomplete sensitivity axes")
    gradient = []
    for col in p["parameters"]:
        require(col["method"] == "adjoint" and col["value"] == PARAMETERS[col["name"]],
                f"unexpected sensitivity method or bias for {col['name']}")
        d, = col["derivatives"]
        gradient.append(number(d))
    return {"value": number(value), "gradient": gradient, "work": work}


def k5(a, b, pairs):
    scaling = []
    for count in (4, len(PARAMETERS)):
        names = list(PARAMETERS)[:count]
        timing, (fd, midpoints), adj = abba(
            pairs, lambda: fd_gradients(a, names),
            lambda: [sensitivities(b, names, mode) for mode in ("dc", "tran")])
        dc_sens, tran_sens = adj
        require(midpoints == [(dc_sens["value"], tran_sens["value"])] * count,
                f"DC or terminal voltage mismatch for P={count}")
        actual = list(zip(dc_sens["gradient"], tran_sens["gradient"]))
        require(actual == fd == [(i, i) for i in range(1, count + 1)],
                f"exact DC/transient derivative parity failed for P={count}")
        scaling.append({"parameters": count, "fd_runs": 2 * count, "dc": dc_sens,
                        "tran": tran_sens, "max_abs_error": 0.0, **timing})
    # The main row is the full workload. Expose both measured regimes so
    # constant reverse solve counts can be distinguished from front-end cost.
    small, large = scaling
    return timing, {"parameters": count, "fd_runs": 2 * count, "max_abs_error": 0.0,
                    "scaling": scaling, "wall_time_growth": {
                        arm: large[arm]["median_s"] / small[arm]["median_s"]
                        for arm in ("baseline", "candidate")}}


def canonical(cli):
    # sim JSON embeds the worker budget. Its native full-precision CSV and
    # the complete delta and opt JSON streams are directly byte-comparable.
    return {"sim": cli("sim", "edited.sp"), "delta": delta(cli), "opt": size(cli)}


def k6(a, b, pairs):
    one, four = b.workers(1), b.workers(4)
    timing, serial, parallel = abba(pairs, lambda: canonical(one), lambda: canonical(four))
    hashes = identical(serial, parallel)
    rows = csv_rows(serial["sim"], "time_s," + ",".join(ISLAND_PROBES), 8)
    # sim CSV starts at TSTEP. The zero-drive circuit has zero initial bias.
    check_delta(serial["delta"], [(0.,) * (len(ISLAND_PROBES) + 1), *rows])
    check_size(optimum(serial["opt"], "dbo"))
    return timing, {"sha256": hashes, "byte_identical": True,
                    "stdout_formats": {"sim": "csv", "delta": "json", "opt": "json"}}


CASES = {
    "K1": (k1, "32 cold sim runs", "One RPC session"),
    "K2": (k2, "Cold edited sim", "Certified delta"),
    "K3": (k3, "Central FD with dc", "Adjoint opt (d-BO/SQP)"),
    "K4": (k4, "study sim and dc grids", "PVT and 6σ opt"),
    "K5": (k5, "48 cold sim runs", "DC and transient sens"),
    "K6": (k6, "sim, delta, opt at 1T", "Same commands at 4T"),
}


def read_optional(path):
    try:
        return Path(path).read_text(encoding="utf-8", errors="replace").strip()
    except OSError:
        return ""


def host():
    cpu = re.search(r"^(?:model name|Hardware|Processor)\s*:\s*(.+)",
                    read_optional("/proc/cpuinfo"), re.M)
    instance = os.getenv("AWS_INSTANCE_TYPE")
    if not instance and "Amazon EC2" in read_optional("/sys/class/dmi/id/sys_vendor"):
        instance = read_optional("/sys/class/dmi/id/product_name")
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    return {"cpu_model": cpu[1] if cpu else platform.processor() or "unknown",
            "os": platform.platform(), "arch": platform.machine(), "logical_cpus": os.cpu_count(),
            "affinity": affinity, "aws_instance_type": instance,
            "aws_region": os.getenv("AWS_REGION") or os.getenv("AWS_DEFAULT_REGION")}


def git_sha():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=Path(__file__).parent,
                                       stderr=subprocess.DEVNULL, timeout=5).decode().strip()
    except (OSError, subprocess.SubprocessError):
        return None


def binary(name):
    path = shutil.which(name)
    require(path, f"executable not found: {name}")
    path = Path(path).resolve()
    version = subprocess.check_output([str(path), "--version"], timeout=TIMEOUT).decode().strip()
    require(version.startswith("zams "), f"unrecognized Zams version: {version!r}")
    return {"path": str(path), "version": version, "sha256": sha256(path.read_bytes())}


def scoreboard(args):
    candidate = binary(args.zams_bin)
    baseline = binary(args.baseline_zams_bin) if args.baseline_zams_bin else candidate
    decks = {"turn.sp": TURN_DECK, "base.sp": island_deck(False), "edited.sp": island_deck(True),
             "sizing.sp": SIZING, "pvt.sp": PVT, "sigma.sp": SIGMA, "summer.sp": summer_deck()}
    report = {
        "schema": "zams.k1-k6-live-cli/1", "host": host(), "git_sha": git_sha(),
        "harness_sha256": sha256(Path(__file__).read_bytes()), "python": platform.python_version(),
        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "binaries": {"baseline": baseline, "candidate": candidate},
        "decks_sha256": {name: sha256(deck.encode()) for name, deck in decks.items()},
        "pairs": args.pairs, "order": schedule(args.pairs), "threads": args.threads,
        "timing": {"clock": "time.perf_counter", "scope": "end-to-end CLI workflows",
                   "includes": "process startup through exit, client I/O and search steps",
                   "excludes": "deck generation, cross-arm grading, DC replay, extra thread gates",
                   "speedup": "median(baseline) / median(candidate)", "quartiles": "inclusive",
                   "timeout_per_process_s": TIMEOUT},
        "results": [],
    }
    with tempfile.TemporaryDirectory(prefix="zams-live-") as directory:
        work = Path(directory).resolve()
        for name, deck in decks.items():
            (work / name).write_bytes(deck.encode())
        a, b = [Cli(engine["path"], work, args.threads) for engine in (baseline, candidate)]
        for key in args.cases:
            run, label_a, label_b = CASES[key]
            try:
                timing, checks = run(a, b, args.pairs)
            except (ValueError, KeyError, TypeError, IndexError, ArithmeticError, OSError,
                    subprocess.SubprocessError, struct.error) as error:
                raise ValueError(f"{key}: {error}") from error
            timing["baseline"] = dict(timing["baseline"], label=label_a,
                                      threads=1 if key == "K6" else args.threads,
                                      binary="candidate" if key == "K6" else "baseline")
            timing["candidate"] = dict(timing["candidate"], label=label_b,
                                       threads=4 if key == "K6" else args.threads, binary="candidate")
            report["results"].append({"workload": key, **timing, "checks": checks, "status": "PASS"})
    report["status"] = "PASS"
    return report


def evidence(key, c):
    if key == "K1":
        return f"{c['turns']} edits, {c['samples']} matching samples across all probes"
    if key == "K2":
        return (f"{c['reused_partitions']} partitions reused, "
                f"peak error {c['max_abs_error_v']:.3g} V ≤ {c['limit_v']:g} V")
    if key == "K3":
        return (f"{c['baseline_evaluations']} → {c['candidate_evaluations']} circuit evaluations "
                f"({c['evaluation_speedup']:.2f}×), both within {c['tolerance_v']:g} V of 0.6 V")
    if key == "K4":
        return (f"{c['corners']} corners, worst margin {c['worst_margin_v']:.6g} V, "
                f"β = {c['beta']:.6g} ≥ 6, both opt outputs identical at 1T and 4T")
    if key == "K5":
        return "Exact DC and terminal derivatives, one adjoint per analysis at both parameter counts"
    return "1T and 4T stdout bytes identical for sim (CSV), delta and opt (JSON)"


def render_markdown(report):
    host_info = report["host"]
    lines = [f"# K1–K6 live CLI · {report['status']}", "",
             f"{host_info['cpu_model']} · {host_info['os']} · "
             f"{host_info['aws_instance_type'] or 'instance type unavailable'}", "",
             f"Measured {report['utc']} at checkout `{report['git_sha'] or 'unavailable'}`.",
             ""]
    for side, engine in report["binaries"].items():
        lines.append(f"- {side.title()} · `{engine['version']}` · SHA-256 `{engine['sha256']}`")
    lines.extend(["", f"ABBA × {report['pairs']} at {report['threads']}T. "
                  "K6 compares the candidate at 1T and 4T. Times include process startup, "
                  "client I/O and search steps. Each time is the median in ms "
                  "followed by the IQR and [min, max]. Speedup divides median A by median B.",
                  "", "| Case | A · baseline | B · candidate | A ms | B ms | Speedup |",
                  "|---|---|---|---:|---:|---:|"])

    def wall(s):
        return (f"{1000 * s['median_s']:.3f} ({1000 * s['iqr_s']:.3f}) "
                f"[{1000 * s['min_s']:.3f}, {1000 * s['max_s']:.3f}]")

    for row in report["results"]:
        a, b = row["baseline"], row["candidate"]
        lines.append(f"| {row['workload']} | {a['label']} | {b['label']} | "
                     f"{wall(a)} | {wall(b)} | {row['speedup']:.4f}× |")
    lines.extend(["", "## Semantic checks", ""])
    for row in report["results"]:
        key, c = row["workload"], row["checks"]
        lines.append(f"- **{key}** · {evidence(key, c)}.")
        if key == "K4":
            for warning in c["sigma_diagnostics"]:
                lines.append(f"  - {warning['code']} · {warning['message']}")
        if key == "K5":
            for scale in c["scaling"]:
                lines.append(f"  - P = {scale['parameters']} · {scale['fd_runs']} FD runs · "
                             f"A {1000 * scale['baseline']['median_s']:.3f} ms · "
                             f"B {1000 * scale['candidate']['median_s']:.3f} ms · "
                             f"{scale['speedup']:.4f}×")
            growth = c["wall_time_growth"]
            lines.append(f"  - From 4 to 24 parameters, median time changed by "
                         f"{growth['baseline']:.2f}× for FD and {growth['candidate']:.2f}× for sens.")
        for cmd, hashes in c.get("sha256", {}).items():
            lines.append(f"  - {cmd} 1T = 4T · SHA-256 `{hashes['1T']}`")
    return "\n".join(lines) + "\n"


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--zams-bin", default=os.environ.get("ZAMS_BIN", "zams"), help="candidate executable")
    p.add_argument("--baseline-zams-bin", help="cold/grid executable for K1–K5 (default same binary)")
    p.add_argument("--pairs", type=int, default=3, help="complete ABBA blocks per workload (default 3)")
    p.add_argument("--threads", type=int, default=1, help="workers per CLI process (default 1)")
    p.add_argument("--cases", default=",".join(CASES), help="comma-separated K1–K6 IDs")
    p.add_argument("--out-json", type=Path, help="new JSON report (default stdout)")
    p.add_argument("--out-md", type=Path, help="new Markdown report (default stderr)")
    args = p.parse_args(argv)
    if args.pairs < 1:
        p.error("--pairs must be positive")
    if not 1 <= args.threads <= 256:
        p.error("--threads must be between 1 and 256")
    args.cases = [x.strip().upper() for x in args.cases.split(",")]
    if len(set(args.cases)) != len(args.cases) or not set(args.cases) <= CASES.keys():
        p.error("--cases requires distinct K1–K6 IDs")
    if args.out_json and args.out_md and args.out_json.resolve() == args.out_md.resolve():
        p.error("--out-json and --out-md must be distinct")
    return args


def main(argv=None):
    args = parse_args(argv)
    try:
        for path in (args.out_json, args.out_md):
            if path:
                require(path.parent.is_dir() and not os.path.lexists(path), f"expected new file: {path}")
        report = scoreboard(args)
        outputs = [(args.out_json, sys.stdout, json.dumps(report, indent=2, allow_nan=False) + "\n"),
                   (args.out_md, sys.stderr, render_markdown(report))]
        for path, stream, content in outputs:
            if path:
                with path.open("x", encoding="utf-8") as f:
                    f.write(content)
            else:
                stream.write(content)
        return 0
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        print(f"k1_k6_live_cli: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
