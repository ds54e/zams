#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: zams contributors
"""Run the workspace's libtest binaries in a bounded pool, then run doctests.

Run from the workspace root. To repeat an unchanged build, pass --skip-build
and redirect its complete Cargo --no-run --message-format=json output to
stdin. Only reuse trusted output from the same workspace and target.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile
import time


CARGO = ["cargo", "test", "--offline", "--locked", "--workspace"]
# Fixed temporary paths or wall-clock assertions. These need a quiet machine.
SERIAL_LANE = {
    "suite_l3_frontend", "workflow", "v0270_fst_surfer",
    "suite_l3_speed", "emir_pdn_scaling", "dwr_transient_cli", "v025_complexity",
    # pelgrom_certificate_build_speedup is sensitive to cache contention
    # even with a thread CPU clock (14.4x against a 15x minimum at 8x3).
    "zams_solve",
}

# Seconds on dot-worker-04, rc/v0.73.0, serial Cargo run (parallel lane only).
DURATION_HINTS = {
    "suite_l5_core": 140.33,
    "suite_l4_solver_core": 124.16,
    "suite_l13_v028_v034": 76.16,
    "characterize_subckt": 69.79,
    "v0490_amg_pcg_checkpoint_turbo": 50.53,
    "v0490_hardening_b": 41.48,
    "suite_l4_cli": 36.08,
    "suite_l10_dogfood": 33.72,
    "suite_l2_rf_adjoint": 33.35,
    "suite_l11_v017_v022": 24.43,
    "char_lvf": 22.90,
    "pdk_char_opensta_signoff": 21.35,
    "suite_l12_v023_v027": 18.38,
    "cosim": 17.98,
    "suite_l1_core": 17.64,
    "v0430_engines_suite": 14.94,
    "stb_eye_adjoint": 14.63,
    "zams_cli": 14.51,
    "suite_l8_v013_v014": 12.72,
    "six_sigma_cli": 12.04,
}

COUNTS = ("passed", "failed", "ignored", "measured", "filtered_out")
SUMMARY = re.compile(
    r"test result: (ok|FAILED)\. (\d+) passed; (\d+) failed; (\d+) ignored; "
    r"(\d+) measured; (\d+) filtered out(?:; finished in \d+(?:\.\d+)?s)?"
)


@dataclass(frozen=True)
class Binary:
    package_id: str
    name: str
    kind: list
    manifest_dir: str
    executable: str

    @property
    def package(self):
        # Cargo path IDs use either .../package#version or ...#package@version.
        suffix = self.package_id.rsplit("#", 1)[-1]
        if "@" in suffix:
            return suffix.split("@", 1)[0]
        if "#" not in self.package_id:
            return self.package_id.split()[0]
        return Path(self.manifest_dir).name


def collect_binaries(skip_build):
    if skip_build:
        lines, code = sys.stdin, 0
    else:
        proc = subprocess.run(CARGO + ["--no-run", "--message-format=json"],
                              stdout=subprocess.PIPE, text=True, errors="replace")
        lines, code = proc.stdout.splitlines(), proc.returncode
    binaries = {}
    finished = False
    for line in lines:
        if finished:
            raise ValueError("unexpected output after Cargo build-finished")
        message = json.loads(line)
        if message["reason"] == "compiler-message" and code:
            print(message["message"]["rendered"], file=sys.stderr)
        if message["reason"] == "build-finished":
            if not message["success"]:
                raise ValueError(f"Cargo build failed (exit {code})")
            finished = True
            continue
        if message["reason"] != "compiler-artifact" or message["profile"]["test"] is not True:
            continue
        if message["executable"] is None:
            continue
        target = message["target"]
        binary = Binary(message["package_id"], target["name"], target["kind"],
                        str(Path(message["manifest_path"]).resolve().parent),
                        str(Path(message["executable"]).absolute()))
        if binaries.setdefault(binary.executable, binary) != binary:
            raise ValueError(f"conflicting artifacts for {binary.executable}")
    if code:
        raise ValueError(f"Cargo build exited with {code}")
    if skip_build and not finished:
        raise ValueError("--skip-build requires complete Cargo JSON on stdin")
    if not binaries:
        raise ValueError("Cargo produced no test binaries")
    return list(binaries.values())


def schedule(binaries, order, seed):
    # Cargo's completion order varies even for the same target and seed.
    ordered = sorted(binaries, key=lambda b: (b.name, b.package_id, b.kind, b.executable))
    parallel = [b for b in ordered if b.name not in SERIAL_LANE]
    serial = [b for b in ordered if b.name in SERIAL_LANE]
    if order == "shuffled":
        random.Random(seed).shuffle(parallel)
    else:
        parallel.sort(key=lambda b: -DURATION_HINTS.get(b.name, 0))
    return parallel, serial


def parse_summaries(stdout, doctests=False):
    """Count the outer binary once, or all of Cargo's doctest harnesses."""
    totals = dict.fromkeys(COUNTS, 0)
    errors = []
    sizes = [int(n) for n in re.findall(r"^running (\d+) tests?$", stdout, re.MULTILINE)]
    children = sizes[1:]
    lines = [line.strip() for line in stdout.splitlines() if line.startswith("test result:")]
    if not lines:
        errors.append("missing test result: summary")
    for i, line in enumerate(lines):
        match = SUMMARY.fullmatch(line)
        if not match:
            errors.append(f"malformed summary {line!r}")
            continue
        counts = dict(zip(COUNTS, map(int, match.groups()[1:])))
        if match[1] != "ok" or counts["failed"]:
            errors.append(f"{match[1]}: {counts['failed']} failed")
        # Some tests re-exec the same harness with --exact and inherit stdout.
        # Only a filtered subset of the advertised suite can be a child.
        filtered = counts["filtered_out"]
        ran = sum(counts.values()) - filtered
        if not doctests and i < len(lines) - 1:
            if ran in children and filtered and ran + filtered == sizes[0]:
                children.remove(ran)
            else:
                errors.append(f"unexpected extra summary {line!r}")
            continue
        if filtered:
            errors.append(f"{filtered} filtered out")
        if not doctests and sizes and ran != sizes[0]:
            errors.append(f"summary does not match advertised {sizes[0]} tests")
        for key, value in counts.items():
            totals[key] += value
    if not doctests and children:
        errors.append("missing nested test summary")
    return totals, errors


def run_tests(label, command, *, doctests=False, **kwargs):
    start = time.monotonic()
    proc = subprocess.run(command, capture_output=True, text=True, errors="replace", **kwargs)
    result, errors = parse_summaries(proc.stdout, doctests)
    result.update(exit_code=proc.returncode, elapsed_s=time.monotonic() - start)
    if proc.returncode:
        errors.append(f"exit {proc.returncode}")
    if errors:
        result["error"] = f"{label}: {', '.join(errors)}"
        print(f"{result['error']}\nstdout:\n{proc.stdout}\nstderr:\n{proc.stderr}", file=sys.stderr)
    return result


def run_binary(binary, target_dir, threads):
    command = [binary.executable]
    if threads is not None:
        command.append(f"--test-threads={threads}")
    result = asdict(binary)
    result["lane"] = "serial" if threads is None else "parallel"
    label = f"{binary.package}/{binary.name}"
    try:
        target_tmp = target_dir / "tmp" / f"{binary.package}-{binary.name}"
        target_tmp.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="t3-") as tmp:
            env = dict(os.environ, TMPDIR=tmp, CARGO_MANIFEST_DIR=binary.manifest_dir,
                       CARGO_TARGET_DIR=str(target_dir), CARGO_TARGET_TMPDIR=str(target_tmp))
            result.update(run_tests(label, command, cwd=binary.manifest_dir, env=env))
    except OSError as exc:
        result["error"] = f"{label}: {exc}"
        print(result["error"], file=sys.stderr)
    return result


def execute(args, report):
    start = time.monotonic()
    try:
        binaries = collect_binaries(args.skip_build)
    finally:
        report["build_s"] = time.monotonic() - start
    parallel, serial = schedule(binaries, args.order, args.seed)
    target_dir = Path(os.environ.get("CARGO_TARGET_DIR", "target")).resolve()
    print(f"Running {len(parallel)} parallel binaries on {args.pool_workers} workers "
          f"with {args.test_threads} threads each", file=sys.stderr)
    start = time.monotonic()
    with ThreadPoolExecutor(max_workers=args.pool_workers) as pool:
        results = list(pool.map(lambda b: run_binary(b, target_dir, args.test_threads), parallel))
    report["pool_exec_s"] = time.monotonic() - start

    # Leave the executor before starting any timing-sensitive harness.
    print(f"Running {len(serial)} serial binaries with default threads", file=sys.stderr)
    start = time.monotonic()
    results.extend(run_binary(b, target_dir, None) for b in serial)
    report["serial_exec_s"] = time.monotonic() - start
    report["binaries"] = results
    report["binary_count"] = len(results)
    for key in COUNTS:
        report["total_" + key] = sum(r.get(key, 0) for r in results)
    errors = report["errors"]
    errors.extend(r["error"] for r in results if "error" in r)
    if args.expect_binaries is not None and len(results) != args.expect_binaries:
        errors.append(f"expected {args.expect_binaries} binaries, got {len(results)}")
    if args.expect_passed_min is not None and report["total_passed"] < args.expect_passed_min:
        errors.append(f"expected at least {args.expect_passed_min} passed, got {report['total_passed']}")

    docs = run_tests("doctests", CARGO + ["--doc"], doctests=True)
    report.update(doctests=docs, doctest_passed=docs["passed"], doctest_s=docs["elapsed_s"])
    if "error" in docs:
        errors.append(docs["error"])


def positive(value):
    count = int(value)
    if count < 1:
        raise argparse.ArgumentTypeError("must be positive")
    return count


def main():
    cpus = os.cpu_count() or 1
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pool-workers", type=positive, default=min(8, max(1, cpus // 3)),
                        help="concurrent test binaries (default: %(default)s)")
    parser.add_argument("--test-threads", type=positive,
                        help="libtest threads per parallel binary (default: max(2, CPUs // workers))")
    parser.add_argument("--order", choices=("lpt", "shuffled"), default="lpt",
                        help="parallel lane order (default: longest processing time first)")
    parser.add_argument("--seed", type=int, default=0, help="shuffle seed (default: 0)")
    parser.add_argument("--skip-build", action="store_true",
                        help="read the original Cargo JSON from stdin instead of building")
    parser.add_argument("--json-report", type=Path, help="save totals and per-binary results")
    parser.add_argument("--expect-binaries", type=positive, help="require exactly this many binaries")
    parser.add_argument("--expect-passed-min", type=int, help="minimum passes excluding doctests")
    args = parser.parse_args()
    if args.skip_build and sys.stdin.isatty():
        parser.error("--skip-build requires complete Cargo JSON on stdin")
    if args.expect_passed_min is not None and args.expect_passed_min < 0:
        parser.error("--expect-passed-min must be nonnegative")
    if args.test_threads is None:
        args.test_threads = max(2, cpus // args.pool_workers)

    start = time.monotonic()
    report = dict(skip_build=args.skip_build, pool_workers=args.pool_workers, test_threads=args.test_threads,
                  order=args.order, seed=args.seed, errors=[])
    try:
        execute(args, report)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        report["errors"].append(str(exc))
    report["total_wall_s"] = time.monotonic() - start
    report["ok"] = not report["errors"]
    for error in report["errors"]:
        print(f"FAIL {error}", file=sys.stderr)
    keys = ("binary_count", "total_passed", "total_failed", "total_ignored", "doctest_passed",
            "build_s", "pool_exec_s", "serial_exec_s", "doctest_s", "total_wall_s")
    print(" ".join(f"{key}={report[key]:.3f}" if key.endswith("_s") else f"{key}={report[key]}"
                   for key in keys if key in report))
    if args.json_report:
        args.json_report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
