#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Differential SPICE smoke and fuzz runs (Python standard library only).

    scripts/fuzz/diff_fuzz.py --seed 20261221 --count 50
    scripts/fuzz/diff_fuzz.py --minimize target/diff-fuzz/20261221-0.sp

Only failures are saved. Replay trusted, standalone, single-analysis decks.
Use --zams-only for offline determinism checks without a reference simulator.
"""
import argparse
import bisect
import cmath
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import random
import shutil
import struct
import subprocess
import sys
import tempfile
import time


ROOT = Path(__file__).resolve().parents[2]
TARGET = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
NGSPICE = Path("/usr/local/bin/ngspice")
FAMILIES = ("rc", "rlc", "clip", "bjt", "mos1", "E", "G", "F", "H")
ANALYSES = ("op", "dc", "ac", "tran")


def generate(seed, count):
    rng = random.Random(seed)
    families, analyses = list(FAMILIES), list(ANALYSES)
    # Coprime cycles cover every pairing in 36 cases, even for a short run.
    rng.shuffle(families)
    rng.shuffle(analyses)
    for index in range(count):
        family = families[index % len(families)]
        analysis = analyses[index % len(analyses)]
        deck = [f"* seed={seed} case={index} {family} {analysis}",
                ".options reltol=1e-6 abstol=1e-12"]
        low, high = rng.randint(35, 55), rng.randint(90, 150)  # hundredths of a volt
        if family == "bjt":
            low, high = 70, 95
        elif family == "mos1":
            low, high = 65, 125
        bias = rng.randint(low, high) / 100
        drive = f"DC {bias:g} AC 1"
        if analysis == "tran":
            drive = (f"PWL(0 {low/100:g} 200n {low/100:g} 1.2u {high/100:g} "
                     f"1.8u {high/100:g} 2.8u {low/100:g})")
        deck.append(f"Vin in 0 {drive}")

        # Each stage has a DC path. Series resistance separates every ideal
        # driver (including inductors at DC) from other voltage constraints.
        r = rng.randint(600, 1600)
        step = "1n"
        if family in ("rc", "rlc", "clip"):
            prev = "in"
            if family == "rlc":
                deck.append(f"L1 in series {rng.randint(30, 100)}u")
                prev = "series"
            for i in range(rng.randrange(3)):
                # Ladder input current can cross zero sharply as the PWL
                # ramp ends. Resolve its curvature down to the 1 nA floor.
                step = "200p"
                deck += [f"R{i} {prev} n{i} {rng.randint(200, 700)}",
                         f"C{i} n{i} 0 {rng.randint(30, 100)}p"]
                prev = f"n{i}"
            deck.append(f"Rin {prev} out {r}")
            if family == "clip":
                deck += [f".model clamp D(IS={rng.randint(1, 30)}f N=1)",
                         "Dhi out 0 clamp"]
                if rng.getrandbits(1):
                    deck.append("Dlo 0 out clamp")
        elif family in ("bjt", "mos1"):
            deck += ["Vdd rail 0 3.3", f"Rd rail out {r}"]
            if family == "bjt":
                deck += [f".model np NPN(IS=1e-15 BF={rng.randint(70, 200)})",
                         "Q1 out in em np", f"Re em 0 {rng.randint(400, 900)}"]
            else:
                deck += [f".model nm NMOS(LEVEL=1 VTO=0.45 KP={rng.randint(60, 140)}u)",
                         f"M1 out in 0 0 nm W={rng.randint(5, 14)}u L=1u",
                         "Rg in 0 100k"]
        else:
            # Vin's current is defined by Rin. E/H drive through a resistor,
            # while F/G inject into the shunt load.
            deck.append(f"Rin in 0 {r}")
            gain = rng.randint(2, 25) / 10
            deck.append({
                "E": f"E1 buf 0 in 0 {gain:g}",
                "G": f"G1 0 out in 0 {gain:g}m",
                "F": f"F1 out 0 Vin {gain:g}",
                "H": f"H1 0 buf Vin {gain:g}k",
            }[family])
            if family in ("E", "H"):
                deck.append(f"Rs buf out {rng.randint(200, 900)}")

        deck += [f"Rload out 0 {rng.randint(1000, 2500)}",
                 f"Cload out 0 {rng.randint(40, 130)}p",
                 {"op": ".op", "dc": f".dc Vin {low/100:g} {high/100:g} 0.01",
                  "ac": ".ac dec 5 1k 10meg", "tran": f".tran {step} 3u 0 {step}"}[analysis],
                 ".end"]
        yield analysis, "\n".join(deck) + "\n"


@dataclass
class Plot:
    grid: list
    traces: dict
    payload: bytes


def read_raw(raw, analysis, reference=False):
    """Read one point-major SPICE3 binary plot, keeping all f64 bits for replay."""
    header, marker, payload = raw.partition(b"Binary:\n")
    fields, _, variables = header.decode().partition("Variables:\n")
    meta = dict(line.split(": ", 1) for line in fields.splitlines() if ": " in line)
    names = [line.split()[1].lower() for line in variables.splitlines()]
    ac = analysis == "ac"
    points = int(meta["No. Points"])
    if (not marker or not names or points < 1 or len(names) != int(meta["No. Variables"])
            or len(set(names)) != len(names) or meta["Flags"] != ("complex" if ac else "real")):
        raise ValueError("invalid RAW header")
    width = len(names) * (2 if ac else 1)
    if len(payload) != 8 * points * width:
        raise ValueError("truncated or multiple RAW plots")
    order = "=" if reference else "<"  # ngspice native, Zams little-endian
    rows = struct.iter_unpack(f"{order}{width}d", payload)
    columns = list(zip(*rows))
    if ac and reference:
        # ngspice's imaginary frequency slot is unspecified padding.
        columns[1] = (0.0,) * points
    if any(not math.isfinite(x) for col in columns for x in col):
        raise ValueError("non-finite sample")
    if ac:
        columns = [list(map(complex, re, im)) for re, im in zip(columns[::2], columns[1::2])]
    if analysis == "op":
        if points != 1:
            raise ValueError("expected one operating point")
        grid = [0.0]
    else:
        axis = names.pop(0)
        if axis not in {"tran": ("time",), "dc": ("v(v-sweep)", "i(i-sweep)"),
                        "ac": ("frequency",)}[analysis]:
            raise ValueError(f"unexpected axis {axis}")
        grid = [x.real for x in columns.pop(0)]
        if grid[0] > grid[-1] and analysis == "dc":
            grid.reverse()
            columns = [col[::-1] for col in columns]
        if any(a >= b for a, b in zip(grid, grid[1:])):
            raise ValueError("non-increasing grid")
    if not names:
        raise ValueError("empty plot")
    return Plot(grid, dict(zip(names, columns)), payload)


def interpolate(grid, values, x):
    i = bisect.bisect_left(grid, x)
    if i == 0 or i == len(grid) or grid[i] == x:
        return values[min(i, len(grid) - 1)]
    fraction = (x - grid[i - 1]) / (grid[i] - grid[i - 1])
    return values[i - 1] + fraction * (values[i] - values[i - 1])


def ac_close(actual, expected):
    if not actual or not expected:
        return actual == expected
    db = 20 * (math.log10(abs(actual)) - math.log10(abs(expected)))
    angle = math.remainder(cmath.phase(actual) - cmath.phase(expected), math.tau)
    return abs(db) <= 0.1 and abs(math.degrees(angle)) <= 1


def real_close(actual, expected, current):
    relative = 0.01 * abs(expected)
    tolerance = relative + 1e-9 if current else max(0.002, relative)
    return abs(actual - expected) <= tolerance


class Failure(Exception):
    def __init__(self, kind, signal, detail):
        self.signature = kind, signal
        super().__init__(f"{kind} {signal}: {detail}")


def deterministic(one, four):
    # The payload includes the scale and every real and imaginary component.
    return list(one.traces) == list(four.traces) and one.payload == four.payload


def compare(analysis, actual, ref):
    missing = actual.traces.keys() ^ ref.traces.keys()
    if missing:
        raise Failure("missing", min(missing), "different sets of signals")
    a, b = actual.grid, ref.grid
    if analysis == "ac":
        if len(a) != len(b) or not all(map(math.isclose, a, b)):
            raise Failure("grid", analysis, "different frequencies")
        samples = a
    else:
        # Zams starts at the first print interval, ngspice at t=0.
        if (not math.isclose(a[-1], b[-1]) or
                (not math.isclose(a[0], b[0]) and not (analysis == "tran" and b[0] < a[0]))):
            raise Failure("grid", analysis, "different sweep bounds")
        # Check both sets of knots so a narrow excursion between print
        # samples on either adaptive grid cannot slip through.
        samples = sorted(set(a).union(x for x in b if a[0] <= x <= a[-1]))
    for name, values in actual.traces.items():
        expected = ref.traces[name]
        for i, x in enumerate(samples):
            if analysis == "ac":
                y, z = values[i], expected[i]
                ok = ac_close(y, z)
            else:
                y, z = interpolate(a, values, x), interpolate(b, expected, x)
                ok = real_close(y, z, name.startswith("i("))
            if not ok:
                raise Failure("difference", name, f"at {x:g}: zams={y}, ngspice={z}")


def run(binary, work, analysis, threads=None):
    reference = threads is None
    label = "ngspice" if reference else f"zams-{threads}T"
    raw = work / f"{label}.raw"
    if reference:
        cmd = [binary, "-n", "-b", "-r", raw, "case.sp"]
    else:
        cmd = [binary, "dc" if analysis == "op" else analysis, "--threads", str(threads),
               "--netlist", "case.sp", "--raw-out", raw]
    try:
        result = subprocess.run(cmd, cwd=work, capture_output=True, timeout=30)
    except subprocess.TimeoutExpired as error:
        raise Failure("timeout", label, f"over {error.timeout}s") from None
    log = (result.stdout + result.stderr).decode(errors="replace")
    if result.returncode < 0 or "panicked" in log.lower() or result.returncode == 101:
        raise Failure("panic", label, f"exit {result.returncode} {log[-500:]}")
    if result.returncode or not raw.is_file() or "aborted" in log.lower():
        raise Failure("exit", label, f"exit {result.returncode} {log[-500:]}")
    try:
        return read_raw(raw.read_bytes(), analysis, reference)
    except (ValueError, IndexError, KeyError) as error:
        raise Failure("invalid", label, str(error)) from error


def check(deck, analysis, zams, ngspice):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "case.sp").write_text(deck)
        # Run the full matrix even on rejected decks. Report a panic in
        # preference to a coincident solver error, counting each deck once.
        jobs = [(zams, 1), (zams, 4)]
        if ngspice:
            jobs.append((ngspice, None))
        plots = []
        failures = []
        for binary, threads in jobs:
            try:
                plots.append(run(binary, work, analysis, threads))
            except Failure as error:
                failures.append(error)
        if failures:
            raise max(failures, key=lambda error: error.signature[0] == "panic")
        one, four = plots[:2]
        if not deterministic(one, four):
            raise Failure("determinism", analysis, "1T and 4T raw samples differ")
        if ngspice:
            compare(analysis, one, plots[2])


def reduce_lines(lines, reproduces):
    """ddmin with a final single-line fixed point (1-minimal subset)."""
    parts = 2
    while lines:
        size = math.ceil(len(lines) / parts)
        for i in range(0, len(lines), size):
            candidate = lines[:i] + lines[i + size:]
            if reproduces(candidate):
                lines = candidate
                parts = max(2, parts - 1)
                break
        else:
            if size == 1:
                break
            parts = min(len(lines), parts * 2)
    return lines


def well_formed(lines):
    """Check DC paths and card dependencies in the generated subset of SPICE."""
    nodes = set()
    edges = []
    sources, models = set(), set()
    required_sources, required_models = set(), set()
    for line in lines:
        tokens = line.lower().split()
        if len(tokens) >= 2:
            if tokens[0] == ".model":
                models.add(tokens[1])
            if tokens[0] == ".dc":
                required_sources.add(tokens[1])
        if not tokens or tokens[0][0] in "*.+":
            continue
        kind = tokens[0][0]
        count = {"q": 3, "m": 4, "e": 4, "g": 4}.get(kind, 2)
        nodes.update(tokens[1:1 + count])
        if kind in "vi":
            sources.add(tokens[0])
        if kind in "fh" and len(tokens) > 3:
            required_sources.add(tokens[3])
        if kind in "dqm" and len(tokens) > count + 1:
            required_models.add(tokens[count + 1])
        if kind in "rvlhed" and len(tokens) >= 3:
            edges.append(tokens[1:3])
    if not required_sources <= sources or not required_models <= models:
        return False
    connected = {"0"}
    while True:
        before = len(connected)
        for a, b in edges:
            if a in connected or b in connected:
                connected.update((a, b))
        if before == len(connected):
            return bool(nodes) and nodes <= connected


def minimize(path, out_dir, zams, ngspice):
    lines = path.read_text().splitlines()
    cards = [line for line in lines[1:] if line.strip() and line.strip().lower() != ".end"]
    analyses = [line for line in cards if line.split()[0].lower() in
                (".op", ".dc", ".ac", ".tran")]
    if len(analyses) != 1:
        raise ValueError("expected a SPICE title and exactly one analysis card")
    analysis = analyses[0].split()[0][1:].lower()

    def render(subset):
        return "\n".join([lines[0], *subset, ".end", ""])

    def failure(subset):
        try:
            check(render(subset), analysis, zams, ngspice)
        except Failure as error:
            return error
        return None

    original = failure(cards)
    if not original:
        raise ValueError("deck passes; cannot reproduce failure")
    print(original, file=sys.stderr)

    def reproduces(subset):
        if analyses[0] not in subset or not well_formed(subset):
            return False
        error = failure(subset)
        return error is not None and error.signature == original.signature

    reduced = reduce_lines(cards, reproduces)
    dest = out_dir / f"{path.stem}.min.sp"
    out_dir.mkdir(parents=True, exist_ok=True)
    dest.write_text(render(reduced))
    return dict(reproducer=str(dest), removed=len(cards) - len(reduced))


def self_test():
    batch = list(generate(42, 36))
    assert batch == list(generate(42, 36))
    assert len({(deck.splitlines()[0].split()[-2], a) for a, deck in batch}) == 36
    assert all(well_formed(deck.splitlines()) for _, deck in batch)
    assert not well_formed(["R1 in 0 1k", "C1 out in 1n"])
    assert not well_formed(["R1 out 0 1k", "F1 out 0 Vin 2"])
    assert not well_formed(["Dhi out 0 clamp"])

    header = (b"Flags: real\nNo. Variables: 1\nNo. Points: 1\n"
              b"Variables:\n0 v(out) voltage\nBinary:\n")
    one = read_raw(header + struct.pack("<d", 1.0), "op")
    adjacent = read_raw(header + struct.pack("<d", 1.0 + sys.float_info.epsilon), "op")
    assert deterministic(one, one) and not deterministic(one, adjacent)
    for payload in (b"", struct.pack("<d", math.nan), struct.pack("<d", math.inf)):
        try:
            read_raw(header + payload, "op")
        except ValueError:
            continue
        raise AssertionError("accepted invalid samples")

    assert real_close(0.002, 0, False) and not real_close(0.0021, 0, False)
    assert real_close(1.009, 1, False) and not real_close(1.011, 1, False)
    assert real_close(1e-9, 0, True) and not real_close(1.1e-9, 0, True)
    assert ac_close(complex(-1, 0.005), complex(-1, -0.005))
    assert not ac_close(1.02, 1) and not ac_close(cmath.rect(1, 0.02), 1)
    assert ac_close(0, 0) and not ac_close(0, 1)
    ramp = Plot([0, 1], {"v(out)": [0, 1]}, b"")
    fine = Plot([0, 0.2, 1], {"v(out)": [0, 0.2, 1]}, b"")
    compare("tran", ramp, fine)
    fine.traces["v(out)"][1] = 0.25
    for pair in ((ramp, fine), (fine, ramp)):
        try:
            compare("tran", *pair)
        except Failure as error:
            assert error.signature == ("difference", "v(out)")
        else:
            raise AssertionError("missed intermediate knot")
    assert reduce_lines(list("abcdef"), lambda s: "b" in s and "e" in s) == ["b", "e"]


def executable(path):
    if path is None:
        binary = "zams.exe" if os.name == "nt" else "zams"
        for profile in ("debug", "release"):
            local = TARGET / profile / binary
            if local.is_file():
                return local.resolve()
        return executable("zams")
    found = shutil.which(path)
    if not found:
        raise ValueError(f"executable not found: {path}")
    return Path(found).resolve()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--count", type=int, default=50)
    parser.add_argument("--seed", type=int, default=20261221)
    parser.add_argument("--out-dir", type=Path, default=TARGET / "diff-fuzz")
    parser.add_argument("--zams-bin")
    ref = parser.add_mutually_exclusive_group()
    ref.add_argument("--ngspice-bin")
    ref.add_argument("--zams-only", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--minimize", type=Path)
    mode.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        print(json.dumps(dict(self_test=True)))
        return 0
    if args.count < 1:
        parser.error("--count must be positive")

    start = time.monotonic()
    zams = executable(args.zams_bin)
    ngspice = None
    if not args.zams_only and (args.ngspice_bin or NGSPICE.exists()):
        ngspice = executable(args.ngspice_bin or str(NGSPICE))
    if args.minimize:
        print(json.dumps(minimize(args.minimize, args.out_dir, zams, ngspice)))
        return 0

    passed = mismatches = panics = 0
    for i, (analysis, deck) in enumerate(generate(args.seed, args.count)):
        try:
            check(deck, analysis, zams, ngspice)
            passed += 1
        except Failure as error:
            if error.signature[0] == "panic":
                panics += 1
            else:
                mismatches += 1
            args.out_dir.mkdir(parents=True, exist_ok=True)
            path = args.out_dir / f"{args.seed}-{i}.sp"
            path.write_text(deck)
            print(f"{path}: {error}", file=sys.stderr)
    print(json.dumps(dict(passed=passed, mismatches=mismatches, panics=panics,
                          elapsed_s=round(time.monotonic() - start, 6),
                          ngspice=bool(ngspice))))
    return int(bool(mismatches or panics))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as exc:
        sys.exit(str(exc))
