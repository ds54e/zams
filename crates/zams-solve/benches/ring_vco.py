#!/usr/bin/env python3
"""Compare two release zams binaries on a generated Open-PDK transient.

From the corpus deck directory run e.g.
    python3 /path/to/ring_vco.py ./before ./after dut.sp cache/pdk/.../bsim4_ecl.osdi
Use the same model, cards, and CPU affinity for both binaries. Timing is an
explicit benchmark, separate from the deterministic unit tests.
"""
import argparse
import re
import statistics
import subprocess
import time
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("deck")
    parser.add_argument("model")
    parser.add_argument("--pairs", type=int, default=9)
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("expected at least one pair")

    def run(exe, threads, profile):
        cmd = [exe.resolve(), "sim", "--netlist", args.deck, "--osdi", args.model,
               "--threads", str(threads), "--probe", "v(out)"]
        if profile:
            cmd.append("--profile")
        start = time.perf_counter()
        result = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        elapsed = time.perf_counter() - start
        return elapsed, result.stdout, result.stderr.decode()

    # Warm up and check every accepted state via the solver's trajectory hash.
    # Compare the round-trippable output bytes separately, including signed zero.
    reference = None
    binaries = [args.before, args.after]
    for exe in binaries:
        for threads in (1, 20):
            _, csv, log = run(exe, threads, True)
            steps = int(re.search(r"accepted=(\d+)", log)[1])
            digest = re.search(r"trajectory_hash=([0-9a-f]+)", log)[1]
            if not steps or not csv:
                raise SystemExit("empty trajectory")
            if reference is None:
                reference = (steps, digest, csv)
            if (steps, digest, csv) != reference:
                raise SystemExit(f"trajectory mismatch for {exe} at {threads} threads")

    # Alternate process order and leave profiling disabled for timing.
    samples = [[], []]
    for pair in range(args.pairs):
        for i in (pair % 2, 1 - pair % 2):
            elapsed, csv, _ = run(binaries[i], 1, False)
            if csv != reference[2]:
                raise SystemExit(f"timed output mismatch for {binaries[i]}")
            samples[i].append(elapsed)
    before, after = map(statistics.median, samples)
    print(f"{steps} steps, hash {digest}, byte-identical at 1 and 20 threads")
    print(f"Median process time {before * 1000:.3f} -> {after * 1000:.3f} ms")
    print(f"End-to-end steps/s {steps / before:.0f} -> {steps / after:.0f} ({before / after:.3f}x)")
    if after >= before:
        raise SystemExit("median throughput did not improve")


if __name__ == "__main__":
    main()
