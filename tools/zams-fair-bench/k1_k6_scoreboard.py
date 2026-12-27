#!/usr/bin/env python3
"""K1–K6 fair bench. A = baseline, B = Zams, two adjacent pairs per ABBA."""

import argparse
import cmath
import hashlib
import json
import math
import os
import platform
import random
import re
import shutil
import statistics
import struct
import subprocess
import sys
import tempfile
import time
from bisect import bisect_left
from dataclasses import dataclass
from pathlib import Path


HERE = Path(__file__).resolve().parent
SEED = 44
BOOTSTRAP_DRAWS = 4096
IDS = ("K1", "K2", "K3", "K4", "K5", "K6")
OPTIONS = ".options reltol=1e-5 abstol=1e-13 vntol=1e-9\n"


@dataclass(frozen=True)
class Case:
    key: str
    name: str
    analysis: str
    files: dict
    probes: tuple = ()
    stop_s: float = 0
    gap_s: float = 0
    max_v: float = 0


def transient(key, name, circuit, probes, step, stop, max_v):
    deck = (f"{key} {name}\n{OPTIONS}{circuit}"
            f".tran {step:g} {stop:g} 0 {step:g}\n.end\n")
    return Case(key, name, "tran", {key + ".sp": deck}, tuple(probes),
                stop, 2 * step, max_v)


def k1():
    # Keep both the mid-grid and far-corner taps observable after reduction.
    side = 64
    lines = ["Vin in 0 pulse(0 1 200p 400p 400p 4n 8n)", "Rdrv in n0 10",
             "Cload out 0 5p"]
    for i in range(side**2):
        x, y = i % side, i // side
        node = "out" if i == side**2 - 1 else f"n{i}"
        lines.append(f"Cg{i} {node} 0 {1 + i % 3}f")
        for pos, stride in ((x, 1), (y, side)):
            if pos:
                lines.append(f"R{i}_{stride} {node} n{i-stride} {400 + i % 301}m")
        if x and y:
            lines.append(f"Cx{i} {node} n{i-side-1} 0.5f")
    return transient("K1", "PEX coupled RC mesh", "\n".join(lines) + "\n",
                     ("out", "n2080"), 5e-12, 2e-9, 1e-3)


def k2():
    # Select one row for writing. Every other column holds its original data.
    # Small, seeded access-width variation gives eight independent write trials.
    rng = random.Random(SEED)
    lines = ["Vdd dd 0 1.2", ".model n nmos(level=1 vto=0.35 kp=150u)",
             ".model p pmos(level=1 vto=-0.35 kp=70u)",
             "Vsel sel 0 pulse(1.2 0 4n 100p 100p 6n 10n)",
             "Vinit init 0 pulse(1.2 0 1n 100p 100p 8n 10n)"]
    probes = []
    for col in range(16):
        for bit, high, low in (("bl", "1.2", "0"), ("bb", "0", "1.2")):
            drive = high if col % 2 else f"pulse({high} {low} 2n 100p 100p 3n 10n)"
            lines.append(f"V{bit}{col} {bit}{col} 0 {drive}")
        for row in range(4):
            q, b = f"q{col}_{row}", f"b{col}_{row}"
            if row == 0:
                probes.extend((q, b))
            word = "sel" if row == 0 else "init"
            for x, y, bit in ((q, b, "bl"), (b, q, "bb")):
                width = 3600 + int(800 * rng.random())
                lines.extend((f"Mn{x} {x} {y} 0 0 n w=2u l=1u",
                              f"Mp{x} {x} {y} dd dd p w=1u l=1u",
                              f"Ma{x} {x} {word} {bit}{col} 0 n w={width}n l=1u",
                              f"C{x} {x} 0 10f"))
    return transient("K2", "6T SRAM write and retention", "\n".join(lines) + "\n",
                     probes + ["q0_3"], 2.5e-12, 5e-9, 2e-3)


def k3():
    return transient("K3", "Buck startup and ripple",
                     (HERE / "circuits/buck.inc").read_text(encoding="ascii"),
                     ("out",), 5e-9, 24e-6, 5e-3)


def k4():
    lines = ["Vdd dd 0 1", "Lp dd pad 80p", "Lg ret 0 60p", "Kpkg Lp Lg 0.2",
             "Rpad pad p0 0.12", "Rret ret g0 0.08"]
    for i in range(64):
        x, y = i % 8, i // 8
        p, g = (f"p{i}", f"g{i}") if i < 63 else ("out", "bounce")
        lines.append(f"C{i} {p} {g} 0.8p")
        for pos, stride in ((x, 1), (y, 8)):
            if pos:
                lines.extend((f"Rp{i}_{stride} {p} p{i-stride} 0.18",
                              f"Rg{i}_{stride} {g} g{i-stride} 0.12"))
        if x >= 5 and y >= 5:
            lines.append(f"I{i} {p} {g} pulse(0 5m 400p 100p 100p 1n 5n)")
    return transient("K4", "RLC supply and return grid", "\n".join(lines) + "\n",
                     ("out", "bounce"), 4e-12, 5e-9, 5e-4)


def k5(portable=False):
    amp = ("Rin in 0 50\nBamp driver 0 V=4*v(in)-12*v(in)*v(in)*v(in)\n"
           "Rout driver out 50\n")
    if portable:
        # Same two-tone drive and matched ports, both directions of the RC
        # two-port in parallel. One coherent beat for settling, one for DFT.
        circuit = ("V1 t 0 sin(0 0.06 1g)\nV2 src t sin(0 0.06 1.1g)\n"
                   "Rs src in 50\nRload out 0 50\n" + amp +
                   "Vtest ref 0 sin(0 1 1g)\n"
                   "Ra ref a 50\nRab a b 25\nCb b 0 2p\nRb b 0 50\n"
                   "Rd ref d 50\nRcd c d 25\nCd d 0 2p\nRc c 0 50\n")
        return transient("K5", "Two-tone IIP3 and two-port DFT", circuit,
                         ("out", "a", "b", "c", "d"), 4e-12, 20e-9, 1e-3)
    return Case("K5", "Two-tone IIP3 and passive two-port", "qphb+sp", {
        "K5.sp": ("K5 matched cubic RF amplifier\nP1 in 0 port=1 z0=50\n"
                  "P2 out 0 port=2 z0=50\n" + amp + ".end\n"),
        "K5_ports.sp": ("K5 passive low pass\nP1 a 0 port=1 z0=50\n"
                        "P2 b 0 port=2 z0=50\nR1 a b 25\nC1 b 0 2p\n"
                        ".sp lin 3 1g 1.2g 0\n.end\n")})


def k6(portable=False):
    circuit = ("Vdd dd 0 1\nVclk clk 0 pulse(0 1 50p 10p 10p 190p 400p)\n"
               "R1 pad gate 250\nC1 gate 0 50f\n"
               "Mn out gate 0 0 n w=4u l=0.25u\nMp out gate dd dd p w=8u l=0.25u\n"
               ".model n nmos(level=1 vto=0.3 kp=150u)\n"
               ".model p pmos(level=1 vto=-0.3 kp=75u)\nC2 out 0 10f\n")
    if portable:
        return transient("K6", "Digital pad and CMOS receiver",
                         circuit + "Rdrive clk pad 50\n", ("clk", "out"), 1e-12, 4e-9, 1e-3)
    pins = {"schema_version": 3, "structure": {
        "settings": {"vdd": "dd"}, "sample_ps": 1, "ports": {
            "a2d": [{"port": "clk", "node": "clk"}, {"port": "sense", "node": "out"}],
            "d2a": [{"port": "drive", "node": "pad", "r_on": 50,
                     "trise_ps": 5, "tfall_ps": 5}]}}, "observe": {"probes": ["out"]}}
    return Case("K6", "Event-driven CMOS interface", "cosim", {
        "K6.sp": "K6 mixed signal\n" + circuit + ".tran 1p 4n 0 2p\n.end\n",
        "K6.json": json.dumps(pins, sort_keys=True) + "\n",
        "K6.sv": "module Top(input clk, input sense, output drive); assign drive = clk; endmodule\n",
        "k6_runner.py": (HERE / "k6_runner.py").read_text(encoding="utf-8")},
        probes=("out",), stop_s=4e-9)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def between(name, value, low, high):
    require(type(value) in (float, int) and low <= value <= high,
            f"{name}={value} outside [{low:g}, {high:g}]")
    return value


def sha256(data):
    return hashlib.sha256(data).hexdigest()


@dataclass
class Observation:
    metrics: dict
    digest: str
    wave: dict = None


def read_wave(case, data):
    """One real, point-major SPICE3 binary plot, with exactly the requested taps."""
    header, payload = data.split(b"Binary:\n", 1)
    fields, variables = header.decode("ascii").split("Variables:\n")
    meta = dict(line.split(": ", 1) for line in fields.splitlines())
    names = []
    for i, line in enumerate(variables.splitlines()):
        index, name, kind = line.lower().split()
        require(index == str(i) and kind == ("time" if not i else "voltage"),
                f"bad RAW variable {line}")
        names.append(name)
    expected = ["time"] + [f"v({n})" for n in case.probes]
    require(meta["Plotname"] == "Transient Analysis" and meta["Flags"] == "real"
            and int(meta["No. Variables"]) == len(names)
            and names[0] == "time" and sorted(names) == sorted(expected),
            f"unexpected RAW plot or signals {names}")
    count = int(meta["No. Points"])
    row = struct.Struct(f"={len(names)}d")
    require(count >= 2 and len(payload) == count * row.size, "invalid RAW length")
    columns = dict(zip(names, zip(*row.iter_unpack(payload))))
    wave = {n: columns[f"v({n})"] for n in case.probes}
    t = wave["time"] = columns["time"]
    require(all(math.isfinite(x) for values in wave.values() for x in values),
            "non-finite sample")
    require(t[0] == 0 and abs(t[-1] - case.stop_s) <= 8 * math.ulp(case.stop_s),
            "incomplete transient")
    require(all(0 < b - a <= case.gap_s for a, b in zip(t, t[1:])),
            "non-increasing time or excessive sample gap")
    # Ignore RAW header timestamps. Preserve signed zero and every accepted step.
    digest = sha256("\0".join(names).encode() + payload)
    return Observation(wave_metrics(case.key, wave), digest, wave)


def interpolate(t, v, x):
    i = bisect_left(t, x)
    if i == len(t):
        return v[-1]
    if t[i] == x or not i:
        return v[i]
    return v[i-1] + (v[i] - v[i-1]) * ((x - t[i-1]) / (t[i] - t[i-1]))


def crossings(t, v, level, count):
    edges = [t[i] + (level - a) * (t[i+1] - t[i]) / (b - a)
             for i, (a, b) in enumerate(zip(v, v[1:])) if (a < level) != (b < level)]
    require(len(edges) == count, f"expected {count} crossings of {level}, got {len(edges)}")
    return edges


def sram_metrics(wave):
    t = wave["time"]
    latencies = []
    metrics = {}
    for col in range(16):
        q, b = wave[f"q{col}_0"], wave[f"b{col}_0"]
        # No UIC. The first transient sample is the DC operating point.
        require(q[0] > 1.19 and b[0] < 0.01, f"column {col} DC bias")
        if col % 2:
            require(min(q) > 1.15 and max(b) < 0.05, f"dormant column {col} disturbed")
            continue
        write = crossings(t, q, 0.6, 1)[0]
        complement = crossings(t, b, 0.6, 1)[0]
        require(write < complement < 2.3e-9 and q[-1] < 0.05 and b[-1] > 1.15,
                f"column {col} write or retention failed")
        latency = between("write latency ps", write * 1e12 - 2050, 40, 80)
        metrics[f"col{col}_ps"] = latency
        latencies.append(latency)
    require(min(wave["q0_3"]) > 1.15, "unselected row disturbed")
    metrics["latency_ps"] = statistics.median(latencies)
    metrics["yield_57_5ps"] = sum(x <= 57.5 for x in latencies) / len(latencies)
    return metrics


def wave_metrics(key, w):
    t = w["time"]
    low, high = {"K3": (-0.1, 3.5), "K5": (-0.7, 0.7)}.get(key, (-0.1, 1.3))
    for node, values in w.items():
        if node != "time":
            require(low <= min(values) and max(values) <= high, f"{node} outside voltage envelope")
    if key == "K2":
        return sram_metrics(w)
    v = w["out"]
    if key == "K1":
        taps = {}
        for node in ("out", "n2080"):
            y = w[node]
            require(abs(y[0]) < 0.001 and min(y) > -0.001 and max(y) < 1.001
                    and min(y[bisect_left(t, 1.6e-9):]) > 0.999, "RC settling")
            taps[node + "_ps"] = between("RC t50 ps", crossings(t, y, 0.5, 1)[0] * 1e12,
                                         500, 575)
        require(taps["out_ps"] > taps["n2080_ps"], "RC tap order")
        return taps
    if key == "K3":
        startup = crossings(t, v, 1, 1)[0] * 1e9
        require(abs(v[0]) < 0.001 and min(v) >= -0.01 and 2.8 < max(v) < 3.2,
                "buck startup envelope")
        previous = v[bisect_left(t, 22e-6):bisect_left(t, 23e-6)]
        last = v[bisect_left(t, 23e-6):]
        require(1.8 < min(last) and max(last) < 2.6
                and all(abs(f(previous) - f(last)) < 0.02 for f in (min, max)),
                "buck did not settle")
        return {"startup_ns": between("startup ns", startup, 450, 560),
                "ripple_v": between("buck ripple", max(last) - min(last), 0.25, 0.45)}
    if key == "K4":
        g = w["bounce"]
        crossings(t, v, 0.98, 4)
        for signal, rail in ((v, 1), (g, 0)):
            require(abs(signal[0] - rail) < 1e-4
                    and max(abs(x - rail) for x in signal[bisect_left(t, 4e-9):]) < 0.002,
                    "grid bias or recovery")
        return {"ir_drop_v": between("peak IR", 1 - min(v), 0.050, 0.060),
                "bounce_v": between("ground bounce", max(g), 0.035, 0.045),
                "rail_loss_v": between("rail loss", max(1-a+b for a, b in zip(v, g)), 0.08, 0.11)}
    if key == "K5":
        return dft_metrics(w)
    require(key == "K6" and w["clk"][0] < 0.01 and v[0] > 0.99 and v[-1] > 0.99,
            "CMOS bias or final state")
    edges = crossings(t, w["clk"], 0.5, 20)
    inverted = crossings(t, v, 0.5, 20)
    return {f"delay{i}_ps": between("CMOS delay ps", (b - a) * 1e12, 25, 40)
            for i, (a, b) in enumerate(zip(edges, inverted), 1)}


def check_amp(metrics, side, gain, iip3, oip3):
    # With matched loads and input peak x, Vfund ~ 2x and Vim3 = 4.5 x^3.
    expected = 10 * math.log10(1000 * (4 / 9) / (2 * 50))
    for name, value, target in (("gain_db", gain, 20 * math.log10(2)),
                                ("iip3_dbm", iip3, expected),
                                ("oip3_dbm", oip3, expected + 20 * math.log10(2))):
        metrics[f"{side}_{name}"] = between(name, value, target - 0.12, target + 0.12)


def check_ports(metrics, freq, values):
    # Series Z then shunt Y, normalized to 50 ohms. Check phase as well as gain.
    z, y = 25/50, 2j * math.pi * freq * 2e-12 * 50
    den = 2 + z + y + z*y
    expected = ((z*y + z - y)/den, 2/den, 2/den, (z - y - z*y)/den)
    for name, s, exact in zip(("s11", "s12", "s21", "s22"), values, expected):
        require(abs(s - exact) < 5e-4, f"{name} at {freq} Hz disagrees with RC two-port")
        metrics[f"{freq}_{name}_re"] = s.real
        metrics[f"{freq}_{name}_im"] = s.imag


def dft_metrics(w):
    # A sine of unit peak at a coherent bin has phasor +1 in this convention.
    n = 2048

    def phasor(node, k):
        return 2j / n * sum(interpolate(w["time"], w[node], (1 + i/n) * 10e-9)
                            * cmath.exp(-2j * math.pi * k * i/n) for i in range(n))

    metrics = {}
    pin = 10 * math.log10(1000 * 0.03**2 / (2 * 50))
    for side, k, im3 in (("lower", 10, 9), ("upper", 11, 12)):
        v, product = abs(phasor("out", k)), abs(phasor("out", im3))
        require(v > product > 0, "unresolved IM3")
        gain = 20 * math.log10(v / 0.03)
        iip3 = pin + 10 * math.log10(v / product)
        check_amp(metrics, side, gain, iip3, iip3 + gain)
    a, b, c, d = (2 * phasor(node, 10) for node in "abcd")
    check_ports(metrics, 10**9, (a - 1, c, b, d - 1))
    return metrics


def table(data, count):
    doc = json.loads(data)
    names, rows = doc["columns"], doc["rows"]
    require(len(set(names)) == len(names) and len(rows) == count
            and all(len(row) == len(names) and all(type(x) in (float, int)
                    and math.isfinite(x) for x in row) for row in rows), "invalid RF table")
    return [dict(zip(names, row)) for row in rows]


def rf_observation(rf, sp):
    metrics = {}
    for row, side, carrier, product in zip(table(rf, 2), ("lower", "upper"),
                                           (1e9, 1.1e9), (0.9e9, 1.2e9)):
        require((row["f1_hz"], row["f2_hz"], row["carrier_hz"], row["im3_hz"])
                == (1e9, 1.1e9, carrier, product), "wrong two-tone frequencies")
        check_amp(metrics, side, row["gain_db"], row["iip3_dbm"], row["oip3_dbm"])
    for row, freq in zip(table(sp, 3), (1000000000, 1100000000, 1200000000)):
        require(row["frequency_hz"] == freq, "wrong SP frequency")
        check_ports(metrics, freq, [complex(row[k+"_re"], row[k+"_im"])
                                    for k in ("s11", "s12", "s21", "s22")])
    return Observation(metrics, sha256(b"".join(struct.pack(">d", x) for x in metrics.values())))


def event_observation(data, events):
    doc = json.loads(data)
    require(doc["command"] == "cosim" and doc["exit_code"] == 0
            and doc["status"] in ("PASS", "COMPLETED") and len(doc["runs"]) == 1
            and not doc.get("truncated"), "failed or incomplete co-simulation")
    trajectory = doc["summary"]["committed_trajectory_hash"]
    require(re.fullmatch("[0-9a-f]{16}", trajectory), "invalid trajectory hash")
    final = doc["runs"][0]["results"]["v(out)"]
    metrics = {"final_v": between("receiver high", final, 0.99, 1.01)}
    rows = events.decode("ascii").splitlines()
    require(len(rows) == 63, "expected initial states and 20 clock, drive and receiver edges")
    for i in range(21):
        times = {}
        for line in rows[3*i:3*i+3]:
            stamp, direction, port, bit = line.split()
            ps, frac = stamp.split(".")
            require(re.fullmatch("[0-9a-f]{16}", frac) and ps.isdecimal(), "bad event time")
            times[port] = int(ps) + int(frac, 16) / 2**64
            require(direction == ("d2a" if port == "drive" else "a2d")
                    and bit == str((i % 2) ^ (port == "sense")), "wrong boundary logic")
        clk, drive, sense = (times[k] for k in ("clk", "drive", "sense"))
        if i == 0:
            require(clk == drive == sense == 0, "missing initial state")
            continue
        expect = 57 + 200 * (i - 1)
        require(expect - 1 < clk <= drive == expect, "unexpected clock or drive time")
        metrics[f"clock{i}_ps"] = clk
        metrics[f"delay{i}_ps"] = between("event delay ps", sense - drive, 30, 45)
    return Observation(metrics, sha256(events + trajectory.encode() + struct.pack(">d", final)))


# Pin the entire file set, including the port deck and the event peer.
MANIFEST_SHA256 = {
    ("K1", "tran"): "17890a142e09349928472126163c79db6bcd339a50d32f17f6ac279cf87e52d1",
    ("K2", "tran"): "901208c77e48f91602c2cfcfa85607d0db0dd0953935a794843f7cb0a85a5a12",
    ("K3", "tran"): "a70b1e8f1a7a516a53916ee2c58dd6559668f1616f2fc15c13846c8c4c414956",
    ("K4", "tran"): "6592283d7d4ef12a8b230f0eca03b312dc4dd69c048c9b5414fdba8758fdae3e",
    ("K5", "qphb+sp"): "1ac55cfd1a5c5f6a57f30c8fbf0e18272e5ebdc06b73e9dab4940b56832efc77",
    ("K6", "cosim"): "7a96557f327bb2c9d83bf1936c54204aa7ddd3fe734a8783c3aa3046074146f4",
    ("K5", "tran"): "2918065650dd861d0dcc5c64cea0ee8d1ca443d587378d55478149af1ce87a31",
    ("K6", "tran"): "2fceefb2222c541553e226b0b1e5172930d254c41af1559fefb644df871d746d",
}


def generate(key, portable=False):
    if key in ("K5", "K6"):
        return (k5 if key == "K5" else k6)(portable)
    return {"K1": k1, "K2": k2, "K3": k3, "K4": k4}[key]()


def manifest(case):
    digest = sha256(json.dumps(case.files, sort_keys=True).encode())
    require(digest == MANIFEST_SHA256[case.key, case.analysis],
            f"{case.key} generated files do not match the pinned manifest")
    files = {name: sha256(data.encode()) for name, data in case.files.items()}
    return {"workload": case.key, "name": case.name, "analysis": case.analysis,
            "deck_sha256": files[case.key + ".sp"], "files_sha256": files,
            "probes": case.probes, "stop_s": case.stop_s or None,
            "max_gap_s": case.gap_s or None, "max_abs_v": case.max_v or None}


def write_case(case, directory):
    for name, data in case.files.items():
        path = directory / name
        with path.open("xb") as f:
            f.write(data.encode())
        if name == "k6_runner.py":
            path.chmod(0o700)


def metric_limit(name):
    if name == "yield_57_5ps":
        return 0
    if name.endswith("_ps"):
        return 0.5
    if name.endswith("_ns"):
        return 1
    if name.endswith(("_db", "_dbm")):
        return 0.05
    if name.endswith("_v"):
        return 1e-3
    if name.endswith(("_re", "_im")):
        return 5e-4
    raise ValueError(f"ungraded metric {name}")


def compare(case, a, b):
    require(a.metrics and a.metrics.keys() == b.metrics.keys(), "missing or changed metrics")
    errors = {}
    for key, ref in a.metrics.items():
        value = b.metrics[key]
        error = abs(value - ref)
        limit = metric_limit(key)
        require(error <= limit, f"accuracy FAIL {key}: {error:g} > {limit:g}")
        scale = max(abs(ref), abs(value))
        errors[key] = {"abs_err": error, "rel_err": error / scale if scale else 0,
                       "limit": limit}
    if case.analysis == "tran":
        # The maximum of a piecewise-linear difference lies at a knot. Test
        # both grids so that a narrow excursion on either side cannot vanish.
        peak = 0.0
        scale = max(abs(x) for node in case.probes for x in a.wave[node])
        if a.digest != b.digest:
            for x, y in ((a.wave, b.wave), (b.wave, a.wave)):
                for node in case.probes:
                    peak = max(peak, max(abs(v - interpolate(y["time"], y[node], t))
                                         for t, v in zip(x["time"], x[node])))
        require(peak <= case.max_v, f"accuracy FAIL peak {peak:g} V > {case.max_v:g} V")
        relative = peak / scale
        basis = "waveform_v"
    else:
        basis = max(errors, key=lambda k: errors[k]["abs_err"])
        peak = errors[basis]["abs_err"]
        relative = max(e["rel_err"] for e in errors.values())
    return {"pass": True, "max_abs_err": peak, "basis": basis, "rel_err": relative,
            "metrics": errors}


def schedule(pairs):
    require(pairs > 0, "expected positive --pairs")
    return "ABBA" * pairs


def quantile(ordered, p):
    index = (len(ordered) - 1) * p
    left = ordered[math.floor(index)]
    return left + (index % 1) * (ordered[math.ceil(index)] - left)


def stats(samples):
    ordered = sorted(samples)
    q1, median, q3 = (quantile(ordered, p) for p in (0.25, 0.5, 0.75))
    return {"q1": q1, "median": median, "q3": q3, "iqr": q3 - q1}


def paired_stats(a, b):
    require(len(a) == len(b) and a and len(a) % 2 == 0
            and all(math.isfinite(x) and x > 0 for x in (*a, *b)), "invalid ABBA samples")
    ratios = [x/y for x, y in zip(a, b)]
    result = stats(ratios)
    result.update(ratios=ratios, paired_min=min(ratios), paired_max=max(ratios))
    # Resample whole ABBA blocks so every bootstrap draw stays balanced.
    blocks = list(zip(ratios[::2], ratios[1::2]))
    bounds = None
    if len(blocks) > 1:
        rng = random.Random(SEED)
        draws = sorted(statistics.median(r for _ in blocks for r in rng.choice(blocks))
                       for _ in range(BOOTSTRAP_DRAWS))
        bounds = [quantile(draws, p) for p in (0.025, 0.975)]
    result["bootstrap_95"] = bounds
    return result


def read_optional(path):
    try:
        return Path(path).read_text().strip()
    except OSError:
        return ""


def host():
    cpu = read_optional("/proc/cpuinfo")
    model = re.search(r"^(?:model name|Hardware|Processor)\s*:\s*(.+)", cpu, re.M)
    cores = set()
    for block in cpu.split("\n\n"):
        fields = dict(line.split(":", 1) for line in block.splitlines() if ":" in line)
        fields = {k.strip(): v.strip() for k, v in fields.items()}
        if "core id" in fields:
            cores.add((fields.get("physical id"), fields["core id"]))
    affinity = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
    instance = os.getenv("AWS_INSTANCE_TYPE")
    if not instance and "Amazon EC2" in read_optional("/sys/class/dmi/id/sys_vendor"):
        instance = read_optional("/sys/class/dmi/id/product_name")
    return {"os": sys.platform, "arch": platform.machine(), "kernel": platform.release(),
            "cpu_model": model.group(1) if model else "unknown",
            "core_count": len(cores) or os.cpu_count(), "logical_cpus": os.cpu_count(),
            "affinity": affinity, "available_parallelism": len(affinity) if affinity else os.cpu_count(),
            "aws_instance_type": instance, "aws_availability_zone": os.getenv("AWS_AVAILABILITY_ZONE"),
            "aws_region": os.getenv("AWS_REGION") or os.getenv("AWS_DEFAULT_REGION")}


def git_sha():
    try:
        return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=HERE,
                                       stderr=subprocess.DEVNULL, timeout=5).decode().strip()
    except (OSError, subprocess.SubprocessError):
        return None


def inspect_binary(name, commit, dry_run, timeout):
    engine = "ngspice" if "ngspice" in Path(name).name.lower() else "zams"
    if dry_run:
        return {"path": name, "engine": engine, "engine_commit": commit}
    path = shutil.which(name)
    require(path, f"executable not found: {name}")
    path = str(Path(path).resolve())
    argv = [path] + (["-n"] if engine == "ngspice" else []) + ["--version"]
    version = subprocess.run(argv, capture_output=True, timeout=timeout,
                             env=dict(os.environ, LC_ALL="C"), check=True)
    banner = (version.stdout + b"\n" + version.stderr).decode(errors="replace")
    match = re.search(r"^[* ]*(zams |ngspice[- ])([^:\n]+)", banner, re.M | re.I)
    require(match, f"unrecognized version from {path}")
    return {"path": path, "engine": "ngspice" if match[1].lower().startswith("ng") else "zams",
            "engine_version": match[0].strip("* "), "engine_commit": commit,
            "origin": {"kind": "measured_local"},
            "version_argv": argv, "binary_sha256": sha256(Path(path).read_bytes())}


def commands(case, binary, threads):
    exe = binary["path"]
    deck = case.key + ".sp"
    workers = ["--threads", str(threads)]
    if binary["engine"] == "ngspice":
        require(case.analysis == "tran", "ngspice needs a common transient deck")
        return [[exe, "-n", "-b", "-r", "wave.raw", "ngspice.sp"]]
    if case.analysis == "qphb+sp":
        return [[exe, "rf", "--netlist", deck, "--engine", "qphb", "--f1", "1g",
                 "--ip3", "1.1g", "--rs", "50", "--rl", "50", "--start-dbm", "-40",
                 "--stop-dbm", "-35", "--step-db", "5", "--report", "summary",
                 "--format", "json", *workers],
                [exe, "sp", "--netlist", "K5_ports.sp", "--format", "json", *workers]]
    if case.analysis == "cosim":
        return [[exe, "cosim", deck, "K6.sv", "--connect", "K6.json", "--top", "Top",
                 "--digital-backend", "cmd", "--digital-bin", "./k6_runner.py",
                 "--mode", "event", "--json", "--probe", "v(out)", *workers]]
    return [[exe, "sim", "--netlist", deck, "--preset", "cx", *workers,
             "--probe", ",".join(f"v({n})" for n in case.probes),
             "--wave-grid", "accepted", "--raw-out", "wave.raw"]]


def ngspice_deck(case, threads, mode):
    title, body = case.files[case.key + ".sp"].split("\n", 1)
    probes = " ".join(f"v({n})" for n in case.probes)
    solver = ".option klu\n" if mode == "klu" else ""
    return (f"{title}\n{solver}.save {probes}\n.control\nset num_threads={threads}\n"
            f"run\nwrite $rawfile\nquit\n.endc\n{body}")


def environment(threads):
    return {"LC_ALL": "C", "OMP_NUM_THREADS": str(threads), "OMP_DYNAMIC": "FALSE"}


def measure(case, binary, threads, argv, timeout):
    env = {**os.environ, **environment(threads)}
    with tempfile.TemporaryDirectory(prefix="fair-bench-") as tmp:
        work = Path(tmp)
        write_case(case, work)
        start = time.perf_counter_ns()
        if binary["engine"] == "ngspice":
            (work / "ngspice.sp").write_bytes(ngspice_deck(case, threads, binary["mode"]).encode())
        runs = []
        for args in argv:
            remaining = timeout - (time.perf_counter_ns() - start) / 1e9
            require(remaining > 0, "run timed out")
            run = subprocess.run(args, cwd=work, env=env, capture_output=True, timeout=remaining)
            if run.returncode:
                raise ValueError(f"{args[0]} exited {run.returncode}: "
                                 + (run.stdout + run.stderr).decode(errors="replace")[-800:])
            runs.append(run)
        elapsed = time.perf_counter_ns() - start
        require(0 < elapsed <= timeout * 1e9, "invalid or timed out wall measurement")
        for run in runs:
            log = run.stdout + b"\n" + run.stderr
            error = re.search(rb"^\s*(?:fatal|error:|.*osdi: fatal:|.*simulation\(s\) aborted|"
                              rb".*run simulation\(s\) interrupted).*", log, re.I | re.M)
            if error:
                raise ValueError(error[0].decode(errors="replace"))
            if binary.get("mode") == "klu":
                require(b"Using KLU as Direct Linear Solver" in log, "ngspice did not confirm KLU")
        if case.analysis == "qphb+sp":
            observation = rf_observation(runs[0].stdout, runs[1].stdout)
        elif case.analysis == "cosim":
            observation = event_observation(runs[0].stdout, (work / "cosim.events").read_bytes())
        else:
            observation = read_wave(case, (work / "wave.raw").read_bytes())
        return elapsed, observation


def run_case(case, engines, threads, order, timeout):
    # The first A is the fixed accuracy reference. The timing reference is
    # always the adjacent A, including when it comes after B.
    first = {}
    accuracy = None
    hashes = {"A": {}, "B": {}}
    rows = []
    for workers in threads:
        sides = {s: {"argv": commands(case, exe, workers), "wall_ns": []}
                 for s, exe in engines.items()}
        a, b = sides["A"], sides["B"]
        if engines["A"]["engine"] == "ngspice":
            adapted = ngspice_deck(case, workers, engines["A"]["mode"])
            a["adapted_deck_sha256"] = sha256(adapted.encode())
        for index, side in enumerate(order, 1):
            entry = sides[side]
            try:
                ns, result = measure(case, engines[side], workers, entry["argv"], timeout)
                original = first.setdefault(side, result)
                require(original.digest == result.digest,
                        "determinism FAIL across repetitions or thread counts")
                # Every repeat has passed its physical checks and must match
                # the first sample bit for bit. Reuse the union-grid comparison.
                if side == "B" and accuracy is None:
                    accuracy = compare(case, first["A"], result)
                    if engines["A"]["binary_sha256"] == engines["B"]["binary_sha256"]:
                        require(first["A"].digest == result.digest,
                                "same binary produced different results")
            except (OSError, ValueError, KeyError, TypeError, IndexError, ArithmeticError,
                    subprocess.SubprocessError) as error:
                raise ValueError(f"{case.key} {workers}T run {index} ({side}) FAIL: {error}") from error
            hashes[side][workers] = result.digest
            entry["wall_ns"].append(ns)
        for side, entry in sides.items():
            entry["metrics"] = first[side].metrics
            entry["result_sha256"] = hashes[side][workers]
            entry["wall_ms"] = stats([x / 1e6 for x in entry["wall_ns"]])
            entry["e2e_s"] = entry["wall_ms"]["median"] / 1000
        rows.append({"workload": case.key, "threads": workers, "baseline": a, "candidate": b,
                     "env": environment(workers), "accuracy": accuracy,
                     "speedup": paired_stats(a["wall_ns"], b["wall_ns"])})
    match = None
    if 1 in threads and 4 in threads:
        match = all(values[1] == values[4] for values in hashes.values())
    for row in rows:
        row["determinism"] = {"repeat_match": True, "hash_1t_eq_4t": match}
    return rows


def scoreboard(args, argv):
    candidate = inspect_binary(args.zams_bin, args.zams_commit, args.dry_run, args.timeout)
    require(candidate["engine"] == "zams", "--zams-bin must identify Zams")
    baseline = (inspect_binary(args.baseline_bin, args.baseline_commit, args.dry_run, args.timeout)
                if args.baseline_bin else candidate)
    if baseline["engine"] == "ngspice":
        baseline["mode"] = args.ngspice_mode or "default"
    else:
        require(not args.ngspice_mode, "--ngspice-mode requires an ngspice reference")
    engines = {"A": baseline, "B": candidate}
    cases = [generate(key, baseline["engine"] == "ngspice") for key in args.cases]
    order = schedule(args.pairs)
    report = {"schema": "zams.k1-k6-scoreboard/1", "status": "DRY_RUN" if args.dry_run else "PASS",
              "host": host(), "argv": argv, "git_sha": None if args.dry_run else git_sha(),
              "harness_sha256": sha256(Path(__file__).read_bytes()), "python": sys.version,
              "python_executable": sys.executable,
              "timing": {"clock": "perf_counter_ns", "scope": "end_to_end",
                         "statistic": "median adjacent A/B", "bootstrap_unit": "ABBA",
                         "bootstrap_draws": BOOTSTRAP_DRAWS if args.pairs > 1 else 0},
              "engines": engines, "pairs": args.pairs, "order": order, "threads": args.threads,
              "timeout_s": args.timeout, "seed": SEED, "manifest": [manifest(c) for c in cases],
              "results": []}
    if args.deck_dir:
        args.deck_dir.mkdir(parents=True, exist_ok=True)
        for case in cases:
            write_case(case, args.deck_dir)
    if args.dry_run:
        report["planned_commands"] = [
            {"workload": case.key, "threads": n, "side": side, "env": environment(n),
             "argv": commands(case, exe, n)}
            for case in cases for n in args.threads for side, exe in engines.items()]
    else:
        report["self_comparison"] = baseline["binary_sha256"] == candidate["binary_sha256"]
        for case in cases:
            report["results"].extend(run_case(case, engines, args.threads, order, args.timeout))
    return report


def render_json(report):
    return json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"


READOUTS = {
    "K1": ("out_ps", "n2080_ps"),
    "K2": ("latency_ps", "yield_57_5ps"),
    "K3": ("startup_ns", "ripple_v"),
    "K4": ("ir_drop_v", "bounce_v", "rail_loss_v"),
    "K5": ("lower_iip3_dbm", "upper_iip3_dbm", "1000000000_s21_re", "1000000000_s21_im"),
    "K6": ("delay1_ps", "delay20_ps"),
}


def render_markdown(report):
    h = report["host"]
    lines = [f"# K1–K6 fair bench — {report['status']}", "",
             f"{h['cpu_model']} · {h['core_count']} cores · {h['available_parallelism']} available "
             f"CPUs · {h['arch']} {h['os']} · {h['aws_instance_type'] or 'local'}", "",
             f"ABBA × {report['pairs']} per workload and thread count "
             f"({', '.join(str(t)+'T' for t in report['threads'])}). "
             "A is the baseline. B is the candidate.", ""]
    for side, engine in report["engines"].items():
        mode = " " + engine["mode"] if "mode" in engine else ""
        sha = engine.get("engine_commit")
        commit = f" · commit `{sha}`" if sha else ""
        lines.append(f"* {side} · `{engine.get('engine_version', engine['path'])}{mode}` · "
                     f"`{engine.get('binary_sha256', 'unmeasured')}`{commit}")
    lines.extend(["", f"Harness commit `{report['git_sha'] or 'unavailable'}`.", "",
                  "| Workload | Analysis | Deck SHA-256 |", "|---|---|---|"])
    for case in report["manifest"]:
        lines.append(f"| {case['workload']} {case['name']} | {case['analysis']} | "
                     f"`{case['deck_sha256']}` |")
    if report["status"] == "DRY_RUN":
        return "\n".join(lines) + "\n\nManifest validated. No simulator was run.\n"
    if report["self_comparison"]:
        lines.extend(["", "**Same binary on both sides. Ratios measure run-to-run noise.**"])
    lines.extend(["", "Wall times include process startup through exit. "
                  "Parentheses give the IQR. Ratios use adjacent A/B times. "
                  "Brackets give the 95% block bootstrap interval, or the paired range for one block.",
                  "", "| Case | T | A ms | B ms | A/B | Max abs error | Relative | Accuracy | 1T = 4T |",
                  "|---|---:|---:|---:|---:|---:|---:|---|---|"])

    def wall(side):
        w = side["wall_ms"]
        return f"{w['median']:.3f} ({w['iqr']:.3f})"

    for row in report["results"]:
        speed, acc = row["speedup"], row["accuracy"]
        lo, hi = speed["bootstrap_95"] or (speed["paired_min"], speed["paired_max"])
        match = row["determinism"]["hash_1t_eq_4t"]
        lines.append(f"| {row['workload']} | {row['threads']} | {wall(row['baseline'])} | "
                     f"{wall(row['candidate'])} | {speed['median']:.3f}× [{lo:.3f}, {hi:.3f}] | "
                     f"{acc['max_abs_err']:.3g} ({acc['basis']}) | {acc['rel_err']:.3g} | "
                     f"PASS | {'PASS' if match else 'unmeasured'} |")
    lines.extend(["", "## Selected measurements", "",
                  "| Case | Metric | A | B | Absolute error | Limit |", "|---|---|---:|---:|---:|---:|"])
    for row in report["results"]:
        # Results are bit-identical across worker budgets within each side.
        if row["threads"] == report["threads"][0]:
            key = row["workload"]
            for name in READOUTS[key]:
                a, b = (row[side]["metrics"][name] for side in ("baseline", "candidate"))
                err = row["accuracy"]["metrics"][name]
                lines.append(f"| {key} | `{name}` | {a:.7g} | {b:.7g} | "
                             f"{err['abs_err']:.3g} | {err['limit']:.3g} |")
    return "\n".join(lines) + "\n"


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--zams-bin", default="zams", help="candidate Zams executable")
    p.add_argument("--baseline-bin", help="reference Zams or ngspice (default: self-comparison)")
    p.add_argument("--ngspice-mode", choices=("default", "klu"), help="optionally require KLU")
    p.add_argument("--zams-commit", help="declared 40-hex source commit of candidate")
    p.add_argument("--baseline-commit", help="declared 40-hex source commit of reference")
    p.add_argument("--pairs", type=int, default=3, help="ABBA blocks, two runs per side each (default: 3)")
    p.add_argument("--threads", default="1,4", help="comma-separated worker budgets (default: 1,4)")
    p.add_argument("--cases", default=",".join(IDS), help="comma-separated workloads (default: K1–K6)")
    p.add_argument("--timeout", type=float, default=120, help="seconds per A or B (default: 120)")
    p.add_argument("--dry-run", action="store_true", help="validate inputs without starting simulators")
    p.add_argument("--deck-dir", type=Path, help="retain generated inputs in this directory")
    p.add_argument("--out-json", type=Path, help="new JSON report (default: stdout)")
    p.add_argument("--out-md", type=Path, help="new Markdown report (default: stderr)")
    args = p.parse_args(argv)
    if not math.isfinite(args.timeout) or args.timeout <= 0 or args.pairs < 1:
        p.error("--pairs and --timeout must be positive and finite")
    try:
        args.threads = [int(x) for x in args.threads.split(",")]
    except ValueError:
        p.error("expected comma-separated integers for --threads")
    if len(set(args.threads)) != len(args.threads) or not all(1 <= n <= 256 for n in args.threads):
        p.error("--threads requires distinct budgets from 1 to 256")
    args.cases = [x.strip().upper() for x in args.cases.split(",")]
    if len(set(args.cases)) != len(args.cases) or not set(args.cases) <= set(IDS):
        p.error("--cases requires distinct K1–K6 IDs")
    for sha in (args.zams_commit, args.baseline_commit):
        if sha is not None and (not re.fullmatch("[0-9a-fA-F]{40}", sha) or not int(sha, 16)):
            p.error("expected full nonzero 40-hex git commit")
    if args.baseline_commit and not args.baseline_bin:
        p.error("--baseline-commit requires --baseline-bin")
    return args


def main():
    args = parse_args(sys.argv[1:])
    try:
        paths = [p for p in (args.out_json, args.out_md) if p]
        require(len(set(p.resolve() for p in paths)) == len(paths), "reports need distinct paths")
        for path in paths:
            require(path.parent.is_dir() and not os.path.lexists(path), f"expected new file: {path}")
        report = scoreboard(args, sys.argv)
        outputs = [(args.out_json, sys.stdout, render_json(report)),
                   (args.out_md, sys.stderr, render_markdown(report))]
        for path, stream, text in outputs:
            if path:
                with path.open("x", encoding="utf-8") as f:
                    f.write(text)
            else:
                stream.write(text)
        return 0
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        print(f"k1_k6_scoreboard: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
