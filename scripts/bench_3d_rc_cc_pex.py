#!/usr/bin/env python3
"""Reproducible 3D RC+CC PEX and MOS-dense inverter benchmarks for Zams.

  bench_3d_rc_cc_pex.py --zams-bin ./zams --smoke --out-dir smoke
  bench_3d_rc_cc_pex.py --preset small --ordering-policy auto-pex --out-dir exact
  bench_3d_rc_cc_pex.py --preset medium --rc-fmax 1e10 --out-dir reduced
  bench_3d_rc_cc_pex.py --preset finfet_dense --osdi-dir kit --out-dir dense

PEX runs Table A before optional Table B (--rc-fmax). The separate MOS-dense
array always runs unreduced. Both workloads observe each inverter's far end
on a 2 ps print grid. Timing includes the CLI process from launch to exit.
Use a fresh output directory for the decks, results.json and summary.md.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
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


# Inverters and distinct non-ground nodes (including in and vdd).
PRESETS = {
    "small": (31, 6700),
    "medium": (127, 16384),
    "large": (511, 37500),
    "xlarge": (2047, 60435),
}
SMOKE = (7, 300)
DENSE_INVERTERS, DENSE_SMOKE = 1024, 16
VDD = 0.7
STEP_PS, STOP_PS = 2, 300


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def host():
    try:
        info = Path("/proc/cpuinfo").read_text(encoding="utf-8", errors="replace")
    except OSError:
        info = ""
    model = re.search(r"^(?:model name|Hardware|Processor)\s*:\s*(.+)", info, re.MULTILINE)
    try:
        affinity = sorted(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        affinity = None
    return {"cpu_model": model[1] if model else platform.processor() or platform.machine() or "unknown",
            "logical_cpus": os.cpu_count(), "affinity": affinity}


def inverter_header(title, asap7):
    lines = [f"* {title}", f"Vdd vdd 0 {VDD}", f"Vin in 0 PULSE(0 {VDD} 10p 35p 35p 110p 300p)"]
    if asap7:
        # Predictive ASAP7-class geometry with the supplied CMG model defaults.
        lines += [".model nmos_rvt nmos level=72 version=107",
                  ".model pmos_rvt pmos level=72 version=107"]
        nmos = "nmos_rvt l=20n nfin=3 w=81n"
        pmos = "pmos_rvt l=20n nfin=3 w=81n"
    else:
        lines += [".model nch nmos level=1 vto=0.25 kp=300u lambda=0.02",
                  ".model pch pmos level=1 vto=-0.25 kp=150u lambda=0.02"]
        nmos = "nch l=50n w=800n"
        pmos = "pch l=50n w=1600n"
    return lines, nmos, pmos


def save_outputs(lines, ends):
    probes = [f"v({node})" for node in ends]
    lines += [f".save {probe}" for probe in probes]
    lines += [f".tran {STEP_PS}p {STOP_PS}p 0 4p", ".end", ""]
    return "\n".join(lines).encode("ascii"), probes


def dense_netlist(stages, seed, asap7):
    """Parallel four-inverter chains with one short RC link per output."""
    rng = random.Random(seed)
    lines, nmos, pmos = inverter_header(f"finfet_dense, seed={seed}, stages={stages}", asap7)
    ends = [f"q{i}" for i in range(stages)]
    for i, end in enumerate(ends):
        gate = "in" if i % 4 == 0 else ends[i-1]
        lines += [f"Mn{i} d{i} {gate} 0 0 {nmos}",
                  f"Mp{i} d{i} {gate} vdd vdd {pmos}",
                  f"R{i} d{i} {end} {rng.randint(8, 12)}",
                  f"C{i} {end} 0 1f"]
    return save_outputs(lines, ends)


def netlist(size, ratio, seed, asap7):
    """Stack X-directed wires in four layers, with one vacant corner."""
    stages, nodes = size
    tracks = (stages + 1) // 4
    length, extra = divmod(nodes - 2, stages)
    rng = random.Random(seed)
    title = f"3D RC+CC PEX, seed={seed}, Cc/Cg={ratio}, stages={stages}"
    lines, nmos, pmos = inverter_header(title, asap7)

    lengths = [length + (i < extra) for i in range(stages)]
    ends = [f"w{i}_{n-1}" for i, n in enumerate(lengths)]
    for i, taps in enumerate(lengths):
        # Short chains let the same pulse exercise every stage even at 2k gates.
        gate = "in" if i % 3 == 0 else ends[i-1]
        lines += [f"Mn{i} w{i}_0 {gate} 0 0 {nmos}",
                  f"Mp{i} w{i}_0 {gate} vdd vdd {pmos}"]
        z, y = divmod(i, tracks)
        for x in range(taps):
            node = f"w{i}_{x}"
            if x:
                lines.append(f"Rx{node} {node} w{i}_{x-1} {8 + int(5 * rng.random())}")
            lines.append(f"Cg{node} {node} 0 0.01f")
            # Alternate coupling sites with internal RC taps eligible for TICER.
            if x % 2 == 0:
                if y:
                    lines.append(f"Cy{node} {node} w{i-1}_{x} {0.01 * ratio}f")
                if z:
                    lines.append(f"Cz{node} {node} w{i-tracks}_{x} {0.01 * ratio}f")
    return save_outputs(lines, ends)


def read_wave(path, probes):
    """Zams real RAW is already canonical, point-major little-endian binary64."""
    header, data = path.read_bytes().split(b"\nBinary:\n", 1)
    fields, variables = header.decode("ascii").split("\nVariables:\n")
    meta = dict(line.split(": ", 1) for line in fields.splitlines())
    columns = [["0", "time", "time"]]
    columns.extend([str(i), name, "voltage"] for i, name in enumerate(probes, 1))
    points = 1 + STOP_PS // STEP_PS
    row = struct.Struct(f"<{len(columns)}d")
    if (meta["Flags"] != "real" or int(meta["No. Variables"]) != len(columns)
            or [s.split() for s in variables.splitlines()] != columns
            or int(meta["No. Points"]) != points or len(data) != row.size * points):
        raise ValueError("unexpected RAW probes, format or sample count")
    wave = tuple(zip(*row.iter_unpack(data)))
    if not all(math.isfinite(v) for column in wave for v in column):
        raise ValueError("nonfinite waveform")
    if wave[0] != tuple(i * STEP_PS * 1e-12 for i in range(points)):
        raise ValueError("unexpected print grid")
    # Include every timestamp and preserve signed zeros. Exclude file metadata.
    return sha256(data), wave


def crossings(times, values):
    """Separate rising and falling 50% crossings, ignoring threshold touches."""
    half = VDD / 2
    rising, falling = [], []
    prev = None
    for i, v in enumerate(values):
        if v == half:
            continue
        if prev is not None and (values[prev] < half) != (v < half):
            # A plateau that changes side crosses at its first threshold sample.
            t = times[prev + 1]
            if i == prev + 1:
                a = values[prev]
                t = times[prev] + (t - times[prev]) * ((half - a) / (v - a))
            (rising if v > half else falling).append(t)
        prev = i
    return rising, falling


def errors(reference, reduced):
    """Compare every voltage sample. Pair edges by probe, direction and ordinal."""
    times = reference[0]
    if (times != reduced[0] or len(reference) != len(reduced)
            or any(len(col) != len(times) for wave in (reference, reduced) for col in wave)):
        raise ValueError("Table A and B waveform grids differ")
    peak = 0.0
    squares = []
    skews = []
    missing = extra = 0
    for a, b in zip(reference[1:], reduced[1:]):
        diffs = [abs(x - y) for x, y in zip(a, b)]
        peak = max(peak, max(diffs))
        squares.append(math.fsum(d * d for d in diffs))
        for expected, actual in zip(crossings(times, a), crossings(times, b)):
            missing += max(0, len(expected) - len(actual))
            extra += max(0, len(actual) - len(expected))
            skews.extend(abs(x - y) for x, y in zip(expected, actual))
    return {"max_abs_dv_v": peak, "max_abs_dt50_s": max(skews, default=None),
            "matched_crossings": len(skews), "missing_crossings": missing,
            "extra_crossings": extra,
            "rms_v": math.sqrt(math.fsum(squares) / (len(times) * len(squares)))}


def rcr_failures(args, err):
    """A requested timing bound needs at least one matched crossing."""
    for key, limit in (("max_abs_dv_v", args.rcr_max_dv), ("max_abs_dt50_s", args.rcr_max_dt50)):
        if limit is None:
            continue
        if err[key] is None:
            yield f"{key} unavailable (no matched crossings)"
        elif err[key] > limit:
            yield f"{key}={err[key]} (limit {limit})"
    if args.rcr_forbid_edge_mismatch and (err["missing_crossings"] or err["extra_crossings"]):
        yield f"missing_crossings={err['missing_crossings']}, extra_crossings={err['extra_crossings']}"


def simulate(args, deck, probes, threads, fmax):
    # RAW without explicit --probe protects every node from inline TICER.
    cmd = [args.zams_bin, "sim", "--netlist", deck, "--threads", str(threads),
           "--ordering-policy", args.ordering_policy, "--sparse-lu-mode", args.sparse_lu_mode,
           "--tral", "off", "--probe", ",".join(probes), "--wave-grid", "print",
           "--raw-out", "wave.raw", "--json-out", "-", "--verbose"]
    if args.osdi:
        cmd += ["--osdi", args.osdi]
    if fmax is not None:
        cmd += ["--rc-fmax", str(fmax)]
    with tempfile.TemporaryDirectory(prefix="zams-pex-") as work:
        start = time.perf_counter()
        try:
            proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=args.timeout_s)
        except subprocess.TimeoutExpired as exc:
            raise ValueError(f"{deck.name} {threads}T timed out after {args.timeout_s:g} s") from exc
        elapsed = time.perf_counter() - start
        if proc.returncode:
            raise ValueError(f"{deck.name} {threads}T exited {proc.returncode}: "
                             f"{proc.stderr.strip() or proc.stdout.strip()}")
        report = json.loads(proc.stdout)
        run, = report["runs"]
        if (report["status"] != "COMPLETED" or report["provenance"]["threads"] != threads
                or run.get("ordering_policy", "amd") != args.ordering_policy
                or run.get("sparse_lu_mode", "cross-stage") != args.sparse_lu_mode
                or run["tral_enabled"] or run["t_last"] != run["tstop"]):
            raise ValueError(f"{deck.name} {threads}T unexpected sim report: {run}")
        count = re.search(r"^ticer .*?reduction_count=(\d+)", proc.stderr, re.MULTILINE)
        if bool(count) != (fmax is not None):
            raise ValueError("unexpected TICER status")
        warnings = [line.replace(str(deck), deck.name) for line in proc.stderr.splitlines()
                    if line.startswith("warning:")]
        digest, wave = read_wave(Path(work) / "wave.raw", probes)
        return elapsed, digest, wave, int(count[1]) if count else 0, warnings


def measure(args, deck, probes, fmax=None, *, dense=False):
    """Interleave thread counts and check parity even during untimed warm-ups."""
    label = "MOS-dense" if dense else ("Table A" if fmax is None else "Table B")
    timings = {t: [] for t in args.threads}
    expected = None
    for r in range(args.warmup + args.runs):
        for t, samples in timings.items():
            elapsed, digest, wave, eliminated, warnings = simulate(args, deck, probes, t, fmax)
            if r >= args.warmup:
                samples.append(elapsed)
            if expected is None:
                expected, first, count, notices = digest, wave, eliminated, warnings
                for warning in notices:
                    print(warning, file=sys.stderr)
            if digest != expected or eliminated != count:
                raise ValueError(f"{deck.name} {label} {t}T invocation {r+1} parity failure, "
                                 f"SHA-256 {digest} vs {expected}, removed {eliminated} vs {count}")
    parity = " == ".join(f"{t}T" for t in timings)
    reduction = "" if fmax is None else f", {count} nodes removed"
    print(f"{label} {parity} (0 ULP) waveform SHA-256 {expected}{reduction}", flush=True)
    return {"waveform_sha256": expected, "samples": len(first[0]), "parity_0ulp": True,
            "reduction_count": count, "warnings": notices,
            "timings": [{"threads": t, "wall_s": samples, "median_s": statistics.median(samples)}
                        for t, samples in timings.items()]}, first


def markdown(report):
    threads = report["threads"]
    parity = " == ".join(f"{t}T" for t in threads)
    repeats = "1 run" if report["runs"] == 1 else f"{report['runs']} runs"
    warmups = "1 warm-up" if report["warmup"] == 1 else f"{report['warmup']} warm-ups"
    lines = ["# Zams inverter benchmarks", "",
             f"{report['zams_version']} · {report['model']} · seed {report['seed']} · "
             f"{report['ordering_policy']} · {report['sparse_lu_mode']}", "",
             f"Median CLI wall time in seconds over {repeats} per thread count "
             f"({warmups} excluded). "
             f"All waveforms match at 0 ULP ({parity}) within each row."]
    if report["table_a"]:
        lines += ["", "## 3D RC+CC PEX", ""]
    for row in report["table_a"]:
        lines.append(f"- `{row['netlist']}` · {row['inverters']} inverters · {row['nodes']} nodes "
                     f"· SHA-256 `{row['netlist_sha256']}`")
    for key, title in [("table_a", "Table A — Exact / No-RCR"),
                       ("table_b", "Table B — Conservative RCR")]:
        if not report[key]:
            continue
        headings = ["Deck", "Cc/Cg"] + [f"{t}T" for t in threads] + ["Waveform SHA-256"]
        lines += ["", f"### {title}", "", "| " + " | ".join(headings) + " |",
                  "|---|" + "---:|" * (len(threads) + 1) + "---|"]
        for row in report[key]:
            times = " | ".join(f"{t['median_s']:.6f}" for t in row["timings"])
            lines.append(f"| {row['preset']} | {row['cc_cg']} | {times} | `{row['waveform_sha256']}` |")
    if report["table_b"]:
        lines += ["", f"TICER at {report['table_b'][0]['rc_fmax_hz']:g} Hz against the matching "
                  f"Table A deck. Voltage errors cover all samples at {STEP_PS} ps spacing. "
                  f"Crossings at {VDD/2:g} V use linear interpolation "
                  "and are paired in order by probe and direction (`matched_crossings`).", "",
                  "| Deck | Cc/Cg | Removed | Max abs ΔV (V) | Max abs Δt₅₀ (s) | Matched | Missing | Extra | RMS (V, supplementary) |",
                  "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for row in report["table_b"]:
            err = row["errors"]
            skew = err["max_abs_dt50_s"]
            dt = "n/a" if skew is None else f"{skew:.6g}"
            lines.append(f"| {row['preset']} | {row['cc_cg']} | {row['reduction_count']} | "
                         f"{err['max_abs_dv_v']:.6g} | {dt} | {err['matched_crossings']} | "
                         f"{err['missing_crossings']} | {err['extra_crossings']} | {err['rms_v']:.6g} |")
    if report["mos_dense_results"]:
        lines += ["", "## MOS-dense — finfet_dense (no RCR)", ""]
        for row in report["mos_dense_results"]:
            times = " · ".join(f"{t['threads']}T {t['median_s']:.6f} s" for t in row["timings"])
            lines += [f"`{row['netlist']}` · {row['transistors']} MOSFETs · {row['inverters']} inverters "
                      f"· {row['nodes']} nodes", "", times, "",
                      f"- Netlist SHA-256 `{row['netlist_sha256']}`",
                      f"- Waveform SHA-256 `{row['waveform_sha256']}`"]
    return "\n".join(lines) + "\n"


def publish(out, report, published):
    """Atomically create each report, then replace only our own snapshots."""
    files = {"results.json": json.dumps(report, indent=2, allow_nan=False) + "\n",
             "summary.md": markdown(report)}
    with tempfile.TemporaryDirectory(dir=out, prefix=".bench-") as work:
        for name, content in files.items():
            path = out / name
            staged = Path(work) / name
            staged.write_text(content, encoding="utf-8")
            snapshot = staged.stat()
            if path not in published:
                os.link(staged, path)  # Exclusive even if a file appeared during simulation.
            else:
                before, now = published[path], path.lstat()
                if not os.path.samestat(before, now) or before.st_mtime_ns != now.st_mtime_ns:
                    raise FileExistsError(f"output changed during benchmark: {path}")
                os.replace(staged, path)
            published[path] = snapshot


def band_edge(value):
    """Accept Hz and common SPICE frequency suffixes, including 10G."""
    for suffix, scale in (("meg", 1e6), ("k", 1e3), ("g", 1e9), ("t", 1e12)):
        if value.lower().endswith(suffix):
            return float(value[:-len(suffix)]) * scale
    return float(value)


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                allow_abbrev=False)
    p.add_argument("--zams-bin", default=os.environ.get("ZAMS_BIN", "zams"))
    p.add_argument("--out-dir", type=Path, required=True, help="directory for new decks and reports")
    sizes = p.add_mutually_exclusive_group()
    sizes.add_argument("--preset", choices=[*PRESETS, "finfet_dense", "all"], default="small",
                       help="all includes the separate 2048-MOS finfet_dense array (default small)")
    sizes.add_argument("--smoke", action="store_true",
                       help="300-node PEX and tiny finfet_dense, one timed run each at 1T and 4T")
    p.add_argument("--seed", type=int, default=61, help="wire resistance seed (default 61)")
    p.add_argument("--cc-cg", type=float, choices=(0.5, 2.0), help="per pair (default both, smoke 0.5)")
    p.add_argument("--osdi-dir", type=Path, help="trusted directory with bsimcmg107.osdi or bsimcmg.osdi")
    p.add_argument("--threads", help="compare 1 with other thread counts (default 1,4,8)")
    p.add_argument("--runs", type=int, help="runs per thread count (default 5)")
    p.add_argument("--warmup", type=int, default=1, metavar="N",
                   help="untimed runs per thread count before measuring (default 1, may be 0)")
    p.add_argument("--timeout-s", type=float, default=600, help="seconds per CLI invocation (default 600)")
    p.add_argument("--ordering-policy", choices=("amd", "auto-pex"), default="amd")
    p.add_argument("--sparse-lu-mode", choices=("cross-stage", "stale-lu-gmres"), default="cross-stage")
    p.add_argument("--rc-fmax", type=band_edge, metavar="HZ", help="also run Table B, e.g. 10G")
    p.add_argument("--rcr-max-dv", type=float, metavar="V", help="fail if Table B exceeds this absolute ΔV")
    p.add_argument("--rcr-max-dt50", type=float, metavar="S",
                   help="fail if Table B exceeds this absolute Δt50 or has no matched crossings")
    p.add_argument("--rcr-forbid-edge-mismatch", action="store_true",
                   help="fail for missing or extra Table B crossings")
    p.add_argument("--generate-only", action="store_true", help="only write decks and print their hashes")
    args = p.parse_args(argv)
    if args.rc_fmax is not None and not (math.isfinite(args.rc_fmax) and args.rc_fmax > 0):
        p.error("--rc-fmax must be positive finite Hz")
    if args.preset == "finfet_dense" and (args.cc_cg is not None or args.rc_fmax is not None):
        p.error("--cc-cg and --rc-fmax apply only to 3D RC+CC PEX decks")
    for flag, limit in (("--rcr-max-dv", args.rcr_max_dv), ("--rcr-max-dt50", args.rcr_max_dt50)):
        if limit is not None and not (math.isfinite(limit) and limit >= 0):
            p.error(f"{flag} must be finite and nonnegative")
    if args.rcr_max_dv is not None or args.rcr_max_dt50 is not None or args.rcr_forbid_edge_mismatch:
        if args.rc_fmax is None or args.generate_only:
            p.error("accuracy gates require running Table B with --rc-fmax")
    if args.warmup < 0:
        p.error("--warmup must be nonnegative")
    if not (math.isfinite(args.timeout_s) and args.timeout_s > 0):
        p.error("--timeout-s must be positive and finite")
    if args.runs is None:
        args.runs = 1 if args.smoke else 5
    if args.runs < 1:
        p.error("--runs must be positive")
    try:
        threads = args.threads if args.threads is not None else ("1,4" if args.smoke else "1,4,8")
        args.threads = [int(t) for t in threads.split(",")]
    except ValueError:
        p.error("--threads requires comma-separated integers")
    if (len(args.threads) < 2 or args.threads[0] != 1 or len(args.threads) != len(set(args.threads))
            or not all(1 <= t <= 256 for t in args.threads) or (args.smoke and 4 not in args.threads)):
        p.error("--threads requires 1 then distinct counts in 2..256, including 4 for smoke")
    return args


def benchmark(args):
    sizes = {name: size for name, size in PRESETS.items() if args.preset in (name, "all")}
    if args.smoke:
        sizes = {"smoke": SMOKE}
    ratios = [args.cc_cg] if args.cc_cg else ([0.5] if args.smoke else [0.5, 2.0])
    args.osdi = None
    if args.osdi_dir:
        root = args.osdi_dir.resolve()
        candidates = (base / name for name in ("bsimcmg107.osdi", "bsimcmg.osdi")
                      for base in (root, root / "osdi"))
        args.osdi = next((p for p in candidates if p.is_file()), None)
        if not args.osdi:
            raise ValueError(f"missing bsimcmg107.osdi or bsimcmg.osdi in {root} or its osdi/ subdirectory")
    out = args.out_dir.resolve()
    if out.is_relative_to((Path(__file__).resolve().parents[1] / "docs").resolve()):
        raise ValueError("refusing to write benchmark output in the sealed docs directory")
    out.mkdir(parents=True, exist_ok=True)
    decks = {(name, ratio): out / f"{name}-cc{ratio}.sp" for name in sizes for ratio in ratios}
    if args.smoke or args.preset in ("finfet_dense", "all"):
        decks["finfet_dense", None] = out / ("finfet_dense-smoke.sp" if args.smoke else "finfet_dense.sp")
    outputs = list(decks.values())
    if not args.generate_only:
        outputs += [out / "results.json", out / "summary.md"]
    for path in outputs:
        if os.path.lexists(path):
            raise FileExistsError(f"output already exists: {path}")
    published = {}
    failures = []
    if not args.generate_only:
        binary = shutil.which(args.zams_bin)
        if not binary:
            raise ValueError(f"cannot execute {args.zams_bin}")
        args.zams_bin = Path(binary).resolve()
        version = subprocess.check_output([args.zams_bin, "--version"], text=True, timeout=args.timeout_s)
        report = {"schema": "zams.bench_3d_rc_cc_pex/1", "host": host(),
                  "zams_version": version.strip(),
                  "zams_sha256": sha256(args.zams_bin.read_bytes()),
                  "model": "ASAP7-class BSIM-CMG" if args.osdi else "PDK-free CMOS",
                  "osdi_sha256": sha256(args.osdi.read_bytes()) if args.osdi else None,
                  "ordering_policy": args.ordering_policy, "sparse_lu_mode": args.sparse_lu_mode,
                  "seed": args.seed, "threads": args.threads, "runs": args.runs,
                  "warmup": args.warmup, "timeout_s": args.timeout_s,
                  "waveform": "little-endian binary64, time then far-end voltages in stage order",
                  "vdd_v": VDD, "step_ps": STEP_PS, "table_a": [], "table_b": [],
                  "mos_dense_results": []}
    for (preset, ratio), deck in decks.items():
        dense = preset == "finfet_dense"
        if dense:
            stages = DENSE_SMOKE if args.smoke else DENSE_INVERTERS
            nodes = 2 + 2 * stages  # in, vdd and the two ends of each local wire
            data, probes = dense_netlist(stages, args.seed, args.osdi is not None)
        else:
            stages, nodes = sizes[preset]
            data, probes = netlist(sizes[preset], ratio, args.seed, args.osdi is not None)
        with deck.open("xb") as f:
            f.write(data)
        digest = sha256(data)
        print(f"{deck.name} netlist SHA-256 {digest}", flush=True)
        if args.generate_only:
            continue
        case = {"preset": preset, "inverters": stages, "nodes": nodes,
                "netlist": deck.name, "netlist_sha256": digest}
        a, reference = measure(args, deck, probes, dense=dense)
        if dense:
            report["mos_dense_results"].append({**case, **a, "transistors": 2 * stages})
        else:
            case["cc_cg"] = ratio
            report["table_a"].append({**case, **a})
        publish(out, report, published)
        if not dense and args.rc_fmax is not None:
            b, reduced = measure(args, deck, probes, args.rc_fmax)
            err = errors(reference, reduced)
            report["table_b"].append({**case, **b, "rc_fmax_hz": args.rc_fmax,
                                      "reference_sha256": a["waveform_sha256"], "errors": err})
            publish(out, report, published)
            failures.extend(f"{deck.name}: {reason}" for reason in rcr_failures(args, err))
    if failures:
        raise ValueError("Table B accuracy gate failed\n" + "\n".join(failures))


if __name__ == "__main__":
    try:
        benchmark(parse_args(sys.argv[1:]))
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        sys.exit(f"bench_3d_rc_cc_pex: {error}")
