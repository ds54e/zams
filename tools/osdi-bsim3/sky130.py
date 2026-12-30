#!/usr/bin/env -S python3 -B
# SPDX-License-Identifier: Apache-2.0
"""Qualify bsim3v32 against native ngspice-47 on the frozen SKY130 special cells."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

import build
import parity

PIN = json.loads((build.HERE / "SKY130.json").read_text())
NAMES = ["sky130_fd_pr__special_" + n for n in ("nfet_pass", "nfet_latch", "pfet_pass")]
BOUNDS = ("lmin", "lmax", "wmin", "wmax")
CURRENTS = ("Id", "Ig", "Is", "Ib")
CHARGES = ("Qg", "Qd", "Qs", "Qb")
CAPS = ("Cgg", "Cgd", "Cgs")
OBS = (*CURRENTS, *CHARGES, *CAPS)
RTOL = 0.005
FREQ = 1e6
HEADER = """SKY130 special cells
.temp 27
.option scale=1u abstol=1e-18 reltol=1e-10 vntol=1e-12
.param MC_MM_SWITCH=0
"""


def cards(data):
    # Read just these frozen files. Do not follow the corner's unrelated includes.
    files = {}
    for rel, digest in PIN["files"].items():
        source = data / "sky130A" / rel
        files[source.name] = build.checked(source.read_bytes(), digest, rel).decode()
    tt = files["specialized_cells.spice"].splitlines()
    invariant = files["invariant.spice"].splitlines()
    result = {}
    for model in NAMES:
        # Keep the actual .subckt, instance, bin family and parameter expressions.
        params = [s for s in invariant if s.startswith(("+ lv_dlc_rotweak =",
                                                       f"+ {model}__dlc_rotweak ="))]
        params += [s for s in tt if s.startswith("+ " + model + "__")]
        result[model] = (".param\n" + "\n".join(params) + "\n"
                         + files[model + "__mismatch.corner.spice"] + "\n"
                         + files[model + ".pm3.spice"])
    return result


def bins(card):
    return [{k: float(v) for k, v in re.findall(r"(lmin|lmax|wmin|wmax) = (\S+)", line)}
            for line in re.findall(r"^\+ lmin = .+$", card, re.M)]


def cases(card):
    for index, bounds in enumerate(bins(card)):
        length = 40e-9 if index else 150e-9
        width = (bounds["wmin"] + bounds["wmax"]) / 2
        for v in (0., .05, .3, .6, .9, 1.2, 1.5, 1.8):
            yield index, bounds, "Vgs", length, width, (1.2, v, 0., 0.)
            yield index, bounds, "Vds", length, width, (v, 1.5, 0., 0.)
        yield index, bounds, "reverse", length, width, (0., 1.5, 1.2, 0.)
        yield index, bounds, "body", length, width, (1.2, 1.5, 0., -.3)
        for key, edge in bounds.items():
            for offset in (-.25, 0., .25, 1.25):
                value = edge + (-1 if key.endswith("min") else 1) * offset * 1e-9
                l, w = (value, width) if key[0] == "l" else (length, value)
                label = f"{key} outward {offset:g} nm"
                yield (None if offset > 1 else index), bounds, label, l, w, (1.2, 1.1, 0., 0.)


def comparison(name, actual, reference):
    floor = 1e-15 if name in CURRENTS else 1e-18
    error = abs(actual - reference)
    limit = floor + RTOL * abs(reference)
    if not math.isfinite(error):
        raise ValueError(f"{name}: non-finite comparison")
    return dict(zams=actual, ngspice=reference, abs_error=error, limit=limit, passed=error <= limit)


def oracle(model):
    # Sample Q at OP, before any subsequent AC initialization. Drive only one
    # terminal at a time, keeping DC biases and grounded AC returns unchanged.
    q = " ".join(f"@m.x1.m{model}[q{t}]" for t in "gdb")
    ac = "".join(f"alter v{t} acmag=1\nac lin 1 {FREQ} {FREQ}\n"
                 f"wrdata {t}.dat i(vg)\nalter v{t} acmag=0\n" for t in "gds")
    return f""".control
set numdgt=17
set wr_singlescale
op
showmod : lmin lmax wmin wmax version
wrdata op.dat i(vd) i(vg) i(vs) i(vb) {q}
{ac}quit
.endc
.end
"""


def reference(work, sign, log, card):
    if re.search(r"error|aborted|unrecognized|unknown parameter|unsupported|ignored", log, re.I):
        raise ValueError(log)
    if "BSIM3v32 models" not in log:
        raise ValueError("expected native BSIM3v32")

    def read_model(key):
        value, = re.findall(rf"^\s*{key}\s+(\S+)", log, re.M)
        return float(value)

    if read_model("version") != 3.2:
        raise ValueError("wrong ngspice version")
    index = bins(card).index({key: read_model(key) for key in BOUNDS})

    def read(name, width):
        rows = (line.split() for line in (work / name).read_text().splitlines())
        row, = parity.table(rows, width)
        return row

    _, *currents, qg, qd, qb = read("op.dat", 8)
    # Native BSIM3 reports type-normalized charges and has no Qs output.
    values = [-i for i in currents] + [sign*q for q in (qg, qd, -(qg+qd+qb), qb)]
    for terminal in "gds":
        freq, _, imag = read(terminal + ".dat", 3)
        parity.check_grid([(freq,)], [FREQ])
        values.append((-1 if terminal == "g" else 1) * imag / (math.tau * freq))
    return index, values


def candidate(work, command, model):
    info, = csv.DictReader(parity.run(command("op") + ["--op-info"], work).stdout.splitlines())
    instance = "x1.m" + model
    prefix = f"x1.{model}__model%2e"
    if (info["descriptor"] != "bsim3v32" or info["instance"] != instance or
            not info["model"].startswith(prefix)):
        raise ValueError(f"wrong Zams binding: {info}")

    def sample(mode, options, header):
        proc = parity.run(command(mode) + options, work)
        rows = csv.reader(proc.stdout.splitlines())
        if list(next(rows, ())) != header:
            raise ValueError(f"unexpected {mode} table: {proc.stdout}")
        row, = parity.table(rows, len(header))
        return row

    probes = [f"i(v{t})" for t in "dgsb"] + [f"@{instance}[q{t}_terminal]" for t in "gdsb"]
    op = sample("op", ["--probe", ",".join(probes), "--raw-out", "op.raw"], probes)
    values = [-i for i in op[:4]] + list(op[4:])
    for terminal in "gds":
        freq, _, imag, _, _ = sample(
            "ac", ["--source", "v" + terminal, "--start", str(FREQ), "--probe", "i(vg)"],
            ["frequency_hz", "real(i(vg))", "imag(i(vg))", "magnitude", "phase_deg"])
        parity.check_grid([(freq,)], [FREQ])
        values.append((-1 if terminal == "g" else 1) * imag / (math.tau * freq))
    return int(info["model"][len(prefix):]), values


def measure(args, lib, model, card, case):
    index, bounds, label, length, width, bias = case
    sign = -1 if "pfet" in model else 1
    volts = {t: v if sign == 1 else round(1.8-v, 12) for t, v in zip("dgsb", bias)}
    deck = HEADER + card + "\n" + "".join(f"v{t} {t} 0 {v:.15g}\n" for t, v in volts.items())
    deck += (f"x1 d g s b {model} l={length*1e6:.15g} w={width*1e6:.15g} "
             "ad=.03 as=.04 pd=.68 ps=.72\n")
    record = dict(model=model, bounds_m=bounds, case=label, length_m=length, width_m=width,
                  bias_V=volts)
    with tempfile.TemporaryDirectory(dir=args.work) as tmp:
        work = Path(tmp)
        (work / "test.sp").write_text(deck + ".op\n.end\n")
        (work / "oracle.sp").write_text(deck + oracle(model))
        ng = [args.ngspice, "-n", "-b", "oracle.sp"]

        def zams(mode):
            return [args.zams, mode, "--netlist", "test.sp", "--osdi", lib]

        if index is None:
            for cmd, diagnostic in [(ng, "could not find a valid modelname"), (zams("op"), "bin gap")]:
                proc = subprocess.run(cmd, cwd=work, text=True, capture_output=True, timeout=120,
                                      env=build.compiler_env(work))
                if proc.returncode <= 0 or diagnostic not in proc.stdout + proc.stderr:
                    raise ValueError(f"expected {diagnostic} for {record}: {proc}")
            return dict(record, zams_bin=None, ngspice_bin=None, passed=True,
                        outcome="both rejected gap")
        proc = parity.run(ng, work)
        ng_bin, expected = reference(work, sign, proc.stdout + proc.stderr, card)
        zams_bin, actual = candidate(work, zams, model)
        if len(expected) != len(OBS) or len(actual) != len(OBS):
            raise ValueError("incomplete terminal data")
        metrics = {k: comparison(k, a, b) for k, a, b in zip(OBS, actual, expected)}
        passed = ng_bin == zams_bin == index and all(m["passed"] for m in metrics.values())
        return dict(record, zams_bin=zams_bin, ngspice_bin=ng_bin, metrics=metrics, passed=passed)


def determinism(args, lib, models):
    deck = HEADER + models[NAMES[0]] + "\n" + models[NAMES[2]] + f"""
Vdd dd 0 1.8
Xn out in 0 0 {NAMES[0]} l=.15 w=.14
Xp out in dd dd {NAMES[2]} l=.15 w=.14
Cout out 0 5f
"""
    result = {}
    for mode, stimulus, grid in [
        ("dc", "Vin in 0 0\n.dc Vin 0 1.8 .05", [i/20 for i in range(37)]),
        ("sim", "Vin in 0 pulse(0 1.8 .5n .2n .2n 2n 5n)\n.tran 10p 6n 0 2p",
         [i*1e-11 for i in range(1, 601)]),
    ]:
        hashes = {}
        with tempfile.TemporaryDirectory(dir=args.work) as tmp:
            work = Path(tmp)
            (work / "cell.sp").write_text(deck + stimulus + "\n.end\n")
            for threads in (1, 4, 8):
                proc = parity.run([args.zams, mode, "--netlist", "cell.sp", "--osdi", lib,
                                   "--probe", "v(out),i(vdd)", "--threads", str(threads)], work)
                rows = csv.reader(proc.stdout.splitlines())
                header = ["time_s" if mode == "sim" else "source_value", "v(out)", "i(vdd)"]
                if next(rows, []) != header:
                    raise ValueError(f"unexpected {mode} cell signals: {proc.stdout[:200]}")
                values = parity.table(rows, len(header))
                parity.check_grid(values, grid)
                if min(r[1] for r in values) > .3 or max(r[1] for r in values) < 1.5:
                    raise ValueError(f"{mode} cell failed to switch")
                if threads == 1:
                    first = values
                else:
                    parity.same_bits(first, values, threads)
                packed = b"".join(struct.pack(">3d", *r) for r in values)
                hashes[threads] = hashlib.sha256(packed).hexdigest()
        result[mode] = dict(rows=len(grid), columns=header, sha256_be_f64=hashes, max_ulp=0)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True, help="published v0.1 data root")
    args = parity.arguments(parser)
    models = cards(args.data)
    lib, digest, audit = parity.library(args, "bsim3v32", build.MODELS["bsim3v32"]["sha256"])
    rows = []
    for model, card in models.items():
        start = len(rows)
        for case in cases(card):
            try:
                rows.append(measure(args, lib, model, card, case))
            except (OSError, ValueError, subprocess.SubprocessError) as error:
                raise ValueError(f"{model} {case}: {error}") from error
        print(f"{model}: {len(rows)-start} cases", flush=True)
    if len(rows) != 4*34:
        raise ValueError("expected four published bins")
    results = [r["metrics"] for r in rows if "metrics" in r]
    summary = {k: max(m[k]["abs_error"] for m in results) for k in OBS}
    failed = sum(not r["passed"] for r in rows)

    def tool_hash(path):
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()

    report = dict(inputs=PIN, builder=build.PIN, library=str(lib), sha256=digest, audit=audit,
                  zams=args.version, zams_sha256=tool_hash(args.zams),
                  ngspice=args.ngspice, ngspice_sha256=tool_hash(args.ngspice),
                  currents="A into device via independent voltage sources",
                  charges="C signed OSDI rows vs polarity-adjusted OP, reference Qs = -(Qg + Qd + Qb)",
                  capacitances="F from gate susceptance, independent unit G/D/S drives",
                  bin_selection="Zams OP model suffix and ngspice showmod bounds",
                  corner="tt", temperature_C=27, frequency_Hz=FREQ, relative_tolerance=RTOL,
                  absolute_tolerance={"A": 1e-15, "F": 1e-18, "C": 1e-18},
                  determinism=determinism(args, lib, models), max_abs_error=summary,
                  comparisons=len(results)*len(OBS), failed_cases=failed,
                  rejected_gaps=len(rows)-len(results), cases=rows)
    ledger = args.work / "sky130.json"
    with tempfile.TemporaryDirectory(dir=args.work) as tmp:
        staged = Path(tmp) / ledger.name
        staged.write_text(json.dumps(report, allow_nan=False, indent=2) + "\n")
        staged.replace(ledger)
    print(f"{ledger}: {len(rows)} cases, {failed} failures, DC and transient 0 ULP")
    if failed:
        raise ValueError(f"out of tolerance: {summary}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        sys.exit(f"SKY130 parity failed: {error}")
