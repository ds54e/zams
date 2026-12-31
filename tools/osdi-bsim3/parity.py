#!/usr/bin/env -S python3 -B
# SPDX-License-Identifier: Apache-2.0
"""Compare Zams OSDI (1, 4 and 8 workers) with native ngspice-47 BSIM3."""
import argparse
from bisect import bisect_left
import csv
import hashlib
import math
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile

import build
from build import MODELS

HEADERS = {
    "dc": ("source_value", "i(vd)"),
    "ac": ("frequency_hz", *(f"{part}(i({v}))" for v in ("vd", "vg")
                             for part in ("real", "imag", "magnitude", "phase_deg"))),
    "noise": ("frequency_hz", "output_psd", "input_psd"),
    "sim": ("time_s", "v(out)"),
}
# ngspice wrdata writes two real columns for each complex AC vector.
VECTORS = {"dc": "i(vd)", "ac": "i(vd) i(vg)", "noise": "onoise_spectrum", "sim": "v(out)"}
PROBES = {"dc": "i(vd)", "ac": "i(vd),i(vg)", "sim": "v(out)"}


def table(rows, width):
    values = [tuple(map(float, row)) for row in rows]
    if not values or any(len(row) != width or not all(map(math.isfinite, row)) for row in values):
        raise ValueError(f"expected nonempty finite table with {width} columns")
    if any(b[0] <= a[0] for a, b in zip(values, values[1:])):
        raise ValueError("non-increasing sample grid")
    return values


def same_bits(one, other, threads=4):
    if len(one) != len(other):
        raise ValueError(f"1T/{threads}T row count mismatch")
    for i, (a, b) in enumerate(zip(one, other)):
        if struct.pack(f">{len(a)}d", *a) != struct.pack(f">{len(b)}d", *b):
            raise ValueError(f"1T/{threads}T bit mismatch at row {i}: {a} vs {b}")


def check_grid(rows, grid):
    if len(rows) != len(grid) or any(
            not math.isclose(r[0], t, rel_tol=1e-12, abs_tol=1e-20)
            for r, t in zip(rows, grid)):
        raise ValueError(f"expected {len(grid)} points on [{grid[0]}, {grid[-1]}]")


def interpolate(rows, times):
    if rows[0][0] > times[0] or rows[-1][0] < times[-1]*(1-1e-12):
        raise ValueError("reference does not cover transient")
    result = []
    for t in times:
        i = min(len(rows)-1, max(1, bisect_left(rows, (t,))))
        (t0, v0), (t1, v1) = rows[i-1:i+1]
        result.append(v0 + (v1-v0)*((t-t0)/(t1-t0)))
    return result


def compare(name, actual, reference, atol, rtol=1e-6):
    if not reference or len(actual) != len(reference):
        raise ValueError(f"{name}: mismatched or empty samples")
    errors = []
    for i, (x, y) in enumerate(zip(actual, reference)):
        delta = abs(x-y)
        if not math.isfinite(delta) or delta > atol + rtol*abs(y):
            raise ValueError(f"{name}[{i}]: Zams={x:.12g}, ngspice={y:.12g}, error={delta:.6g}")
        errors.append(delta)
    print(f"  {name:23} n={len(errors):4}  max_abs={max(errors):.6g}")


def run(command, cwd):
    proc = subprocess.run(command, cwd=cwd, text=True, capture_output=True, timeout=120,
                          env=build.compiler_env(cwd))
    if proc.returncode:
        raise ValueError(f"{command} exited {proc.returncode}\n{proc.stderr}\n{proc.stdout[-500:]}")
    return proc


def measure(args, library, mode, body, grid):
    with tempfile.TemporaryDirectory(dir=args.work, prefix=f"bsim3-{mode}-") as tmp:
        work = Path(tmp)
        deck = f"BSIM3 {mode}\n.temp 27\n{body}\n"
        (work / "test.sp").write_text(deck + ".end\n")
        cmd = [args.zams, mode, "--netlist", "test.sp", "--osdi", library]
        if mode in PROBES:
            cmd.extend(["--probe", PROBES[mode]])
        if mode == "sim":
            cmd.extend(["--preset", "cx"])
        runs = []
        for threads in ("1", "4", "8"):
            rows = csv.reader(run(cmd + ["--threads", threads], work).stdout.splitlines())
            header = tuple(next(rows, ()))
            if header != HEADERS[mode]:
                raise ValueError(f"unexpected {mode} columns: {header}")
            runs.append(table(rows, len(header)))
            check_grid(runs[-1], grid)
            if len(runs) > 1:
                same_bits(runs[0], runs[-1], threads)

        # Only the reference deck runs a control block. No .osdi, .include
        # or user startup file can redirect ngspice's built-in level 49.
        plot = "setplot noise1\n" if mode == "noise" else ""
        (work / "oracle.cir").write_text(deck + f""".control
set wr_singlescale
set numdgt=17
run
{plot}wrdata oracle.dat {VECTORS[mode]}
quit
.endc
.end
""")
        ng = run([args.ngspice, "-n", "-b", "oracle.cir"], work)
        log = ng.stdout + ng.stderr
        if re.search(r"error|aborted|unrecognized|unknown parameter|unsupported|ignored", log, re.I):
            raise ValueError(log)
        ref = table((line.split() for line in (work / "oracle.dat").read_text().splitlines()),
                    5 if mode == "ac" else 2)
        if mode != "sim":
            check_grid(ref, grid)
        return runs[0], ref


def check_noise(args, lib, circuit, selector):
    # A noiseless 1-ohm CCVS senses drain current without a noisy load.
    circuit += f" noimod={selector}"
    spectra = []
    for traps in (" noia=0 noib=0 noic=0", ""):
        body = circuit + traps + "\nHout out 0 Vd 1\n.noise v(out) Vg dec 1 1 1g"
        a, b = measure(args, lib, "noise", body, [10**i for i in range(10)])
        # ngspice reports amplitude density. Zams reports power density.
        spectra.append(([r[1] for r in a], [r[1]**2 for r in b]))
    thermal, total = spectra
    flicker = [[y-x for x, y in zip(cold, full)] for cold, full in zip(thermal, total)]
    for label, series in (("thermal", thermal), ("flicker", flicker), ("total", total)):
        if any(min(values) <= 0 for values in series):
            raise ValueError(f"missing {label} noise")
        compare(f"Noise {selector} {label} (A²/Hz)", *series, 0)


def library(args, name, expected=None):
    lib = args.osdi_dir / (name + ".osdi")
    sidecar = lib.with_suffix(".osdi.sha256")
    if lib.is_symlink() or sidecar.is_symlink():
        raise ValueError(f"expected regular library and sidecar: {lib}")
    digest = hashlib.sha256(lib.read_bytes()).hexdigest()
    if sidecar.read_text().strip() != digest or (expected and digest != expected):
        raise ValueError(f"digest mismatch for {lib}")
    audit = build.audit(lib)
    with tempfile.TemporaryDirectory(dir=args.work, prefix="bsim3-inspect-") as work:
        inspection = run([args.zams, "pdk", "inspect", "--osdi", lib], work)
        descriptors = {r["descriptor"] for r in csv.DictReader(inspection.stdout.splitlines())}
        if descriptors != {name}:
            raise ValueError(f"expected only {name} in {lib}, found {sorted(descriptors)}")
    return lib, digest, audit


def qualify(args, name, version):
    lib, digest, _ = library(args, name)
    print(f"{name} {version}  {digest}", flush=True)
    common = f"level=49 version={version} tox=8n"
    nmos = f".model nch nmos {common} vth0=0.5 u0=450"
    pmos = f".model pch pmos {common} vth0=-0.5 u0=225"

    def mos(gate=1.1, drive="", drain=1.2):
        return f"""Vd d 0 {drain} {'ac 1' if drive == 'd' else ''}
Vg g 0 {gate} {'ac 1' if drive == 'g' else ''}
Vs s 0 0 {'ac 1' if drive == 's' else ''}
M1 d g s 0 nch w=10u l=1u pd=12u ps=12u
{nmos}"""

    # Tighten convergence so the oracle resolves sub-pA leakage.
    dc = mos() + "\n.option abstol=1e-18 reltol=1e-10 vntol=1e-12"
    for sweep in ("g", "d"):
        a, b = measure(args, lib, "dc", dc + f"\n.dc V{sweep} 0 1.8 0.1",
                       [i/10 for i in range(19)])
        compare(f"DC Id-V{sweep}s (A)", [-r[1] for r in a], [-r[1] for r in b], 1e-14)

    for drive in ("g", "s", "d"):
        caps, conductances = [], []
        for gate in (0.3, 0.9, 1.5):
            a, b = measure(args, lib, "ac", mos(gate, drive) + "\n.ac dec 1 1k 1meg",
                           [1e3, 1e4, 1e5, 1e6])
            # Unit drive on one terminal, all others AC-grounded.
            # Cgj = Im(Igate)/omega, with a sign flip for mutual capacitances.
            sign = -1 if drive == "g" else 1
            caps.extend((sign*x[6]/math.tau/x[0], sign*y[4]/math.tau/y[0]) for x, y in zip(a, b))
            conductances.extend((-x[1], -y[1]) for x, y in zip(a, b))
        compare(f"CV Cg{drive} (F)", *zip(*caps), 1e-20)
        if drive != "s":
            label = "gm" if drive == "g" else "gds"
            compare(f"AC {label} (S)", *zip(*conductances), 1e-13)

    for ring in (False, True):
        lines = ["Vdd dd 0 1.8", nmos, pmos]
        if ring:
            lines.append("Ikick out 0 pulse(0 200u 100p 100p 100p 400p 100n)")
            stages = [("out", "a"), ("a", "b"), ("b", "out")]
        else:
            lines.append("Vin g 0 pulse(0 1.8 0.5n 0.3n 0.3n 1.5n 4n)")
            stages = [("g", "out")]
        for gate, out in stages:
            lines.extend([f"Mn{out} {out} {gate} 0 0 nch w=10u l=1u",
                          f"Mp{out} {out} {gate} dd dd pch w=20u l=1u",
                          f"C{out} {out} 0 {50 if ring else 100}f"])
        stop = 12 if ring else 4
        lines.append(f".tran 10p {stop}n 0 2p")
        times = [i*1e-11 for i in range(1, stop*100+1)]
        a, b = measure(args, lib, "sim", "\n".join(lines), times)
        wave = [r[1] for r in a]
        if sum((x < 0.9) != (y < 0.9) for x, y in zip(wave, wave[1:])) < (6 if ring else 2):
            raise ValueError("missing transient transitions")
        compare("Tran ring (V)" if ring else "Tran inverter (V)", wave,
                interpolate(b, times), 2e-4, 0)

    check_noise(args, lib, mos(drive="g"), 2)
    if version == "3.3.0":
        # Exercise 3.3's linear-region thermal correction and effective noise length.
        check_noise(args, lib, mos(drive="g", drain=0.1) + " lintnoi=100n", 6)
    print("  All 1T/4T/8T numeric columns identical (0 ULP)")


def arguments(parser):
    parser.add_argument("--osdi-dir", type=Path, help="default: $WORK/osdi")
    parser.add_argument("--ngspice", default=shutil.which("ngspice-47") or "ngspice")
    parser.add_argument("--zams", default="zams")
    args = parser.parse_args()
    args.work = build.workspace()
    args.osdi_dir = build.contained(args.work, args.osdi_dir or args.work / "osdi")
    for tool in ("zams", "ngspice"):
        path = shutil.which(str(getattr(args, tool)))
        if not path:
            parser.error(f"provide --{tool} PATH")
        setattr(args, tool, str(Path(path).absolute()))
    ng = run([args.ngspice, "-v"], args.work)
    if not re.search(r"\bngspice-47(?=\s|$)", ng.stdout + ng.stderr):
        parser.error("requires ngspice-47")
    args.version = run([args.zams, "--version"], args.work).stdout.strip()
    print(args.version, "vs ngspice-47")
    return args


def main():
    args = arguments(argparse.ArgumentParser(description=__doc__))
    for name, spec in MODELS.items():
        qualify(args, name, spec["version"])


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        sys.exit(f"parity failed: {error}")
