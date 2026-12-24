#!/usr/bin/env python3
"""Exercise a compiled zams on malformed input. Reproduce by seed, worker and case."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile
import threading
import time


ROOT = Path(__file__).resolve().parents[1]
SEED_DECK = "divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\n.tran 1n 3n\n.end\n"
CARDS = {
    "sp": ("fixture\n", ["R1 out 0 {abs(2k+1)}", "V1 a 0 PWL(0 1 1n 2)",
                         ".param x=1e-300", "B1 x 0 v={sin(time)}"], "\nRbad out\n.end\n"),
    "scs": ("simulator lang=spectre\n", ["R1 (a 0) resistor r=1k",
            "parameters x=(1+2)", "V1 (a 0) vsource dc=1"], "\nRbad (\n"),
    "spef": ('*SPEF "IEEE 1481-1998"\n*D_NET a 0\n*RES\n', ["1 a b 10"], "\n2 a\n*END\n"),
    "dspf": ("*|DSPF 1.0\n.SUBCKT mesh a 0\n", ["C1 a 0 1p", "R1 a b 1k"], "\nRbad a\n.ENDS\n"),
}
FORMATS = (*CARDS, "zwf")


def case(rng, index, wave):
    kind = FORMATS[index % len(FORMATS)]
    name = "case." + kind
    if kind == "zwf":
        data = bytearray(wave)
        mode = rng.randrange(3)
        if mode == 0:
            del data[rng.randrange(len(data)):]
        elif mode == 1:
            offset = rng.choice([8, 12, 16, len(data) - 32, len(data) - 16])
            data[offset:offset+4] = rng.getrandbits(32).to_bytes(4, "little")
        else:
            data[rng.randrange(len(data))] ^= 1 << rng.randrange(8)
        return ["wave", "export", "--format", "csv", name], bytes(data)

    prefix, cards, suffix = CARDS[kind]
    line = rng.choice(cards)
    for _ in range(rng.randint(1, 8)):
        pos = rng.randrange(len(line) + 1)
        token = rng.choice(["µ", "🦀", "λ", "\x00", "\n", "1e9999", "1e-9999",
                            "(" * rng.randint(1, 512), rng.choice(" \t{[(+-,=)]}'\"")])
        line = line[:pos] + token + line[pos+rng.randrange(3):]
    if rng.randrange(3) == 0:
        line = line[:rng.randrange(len(line)+1)]
    args = ["pdk","rc", "--netlist", name] if kind in ("spef", "dspf") else [name, "--json"]
    return args, (prefix + line + suffix).encode()


def failure(code, log):
    if code == 101 or b"panicked at" in log:
        return "panic"
    if code not in range(6):
        return "unexpected exit"
    return None


def invoke(binary, args, directory, timeout):
    try:
        proc = subprocess.run([binary, *args], cwd=directory, capture_output=True, timeout=timeout)
    except subprocess.TimeoutExpired as exc:
        return None, (exc.stdout or b"") + (exc.stderr or b""), "timeout"
    except OSError as exc:
        return None, str(exc).encode(), "launch failed"
    log = proc.stdout + proc.stderr
    return proc.returncode, log, failure(proc.returncode, log)


class Budget:
    """Reserve each execution once across workers, including in-flight cases."""

    def __init__(self, start, duration, max_cases, plateau):
        self.lock = threading.Lock()
        self.deadline = start + duration
        # The release ceiling is strict and includes the seed invocation.
        self.remaining = min(max_cases, 250000 - 2)
        self.plateau = plateau
        self.last_new = start
        self.outcomes = set()
        self.reason = None

    def reserve(self):
        with self.lock:
            if self.reason:
                return False
            now = time.monotonic()
            if not self.remaining:
                self.reason = "max_cases"
            elif now >= self.deadline:
                self.reason = "duration"
            elif self.outcomes and now - self.last_new >= self.plateau:
                self.reason = "plateau"
            else:
                self.remaining -= 1
                return True
            return False

    def observe(self, kind, code, log, problem):
        # Ignore paths, line numbers and the mutated text quoted in diagnostics.
        match = re.search(rb"(?m)^zams: (?:.*?case[.]\w+:\d+: )?([a-zA-Z]+)", log)
        outcome = (kind, code, match[1] if match else b"")
        with self.lock:
            if problem:
                self.reason = "failure"
            elif outcome not in self.outcomes:
                self.outcomes.add(outcome)
                self.last_new = time.monotonic()


def worker(binary, root, number, seed, wave, budget):
    directory = root / str(number)
    directory.mkdir()
    rng = random.Random(seed + number)
    counts = Counter()
    index = 0
    while budget.reserve():
        args, data = case(rng, index, wave)
        kind = FORMATS[index % len(FORMATS)]
        (directory / ("case." + kind)).write_bytes(data)
        counts[kind] += 1
        code, log, problem = invoke(binary, args, directory, timeout=5)
        budget.observe(kind, code, log, problem)
        if problem:
            return counts, dict(worker=number, index=index, args=args, error=problem,
                                exit_code=code, input_hex=data.hex(),
                                output=log[-2048:].decode(errors="replace"))
        index += 1
    return counts, None


def default_binary():
    target = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target"))
    exe = "zams.exe" if os.name == "nt" else "zams"
    for profile in ("debug", "release"):
        binary = target / profile / exe
        if binary.is_file():
            return binary
    return target / "debug" / exe


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--duration-s", type=float, default=720)
    parser.add_argument("--max-cases", type=int, default=250000)
    parser.add_argument("--plateau-s", type=float, default=45)
    parser.add_argument("--seed", type=int, default=250)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--report-json", type=Path)
    parser.add_argument("--zams-bin", type=Path, default=default_binary())
    options = parser.parse_args()
    if (options.workers < 1 or options.max_cases < 1 or
            any(not math.isfinite(t) or t <= 0 for t in (options.duration_s, options.plateau_s))):
        parser.error("duration, plateau, case and worker counts must be positive and finite")
    binary = options.zams_bin.resolve()
    if not binary.is_file():
        parser.error(f"missing {binary}, run cargo build --offline --locked -p zams-cli --bin zams")
    counts = Counter()
    errors = []
    with tempfile.TemporaryDirectory(prefix="zams-soak-") as tmp:
        root = Path(tmp)
        (root / "seed.sp").write_text(SEED_DECK, encoding="utf-8")
        args = ["seed.sp", "-o", "seed.zwf"]
        code, log, problem = invoke(binary, args, root, timeout=10)
        if not problem and code == 0:
            path = root / "seed.zwf"
            wave = path.read_bytes() if path.is_file() else b""
            if not wave.startswith(b"ZAMSWF2\0") or len(wave) < 48:
                problem = "missing or invalid seed waveform"
        if problem or code:
            errors.append(dict(error=problem or "seed failed", args=args, exit_code=code,
                               output=log[-2048:].decode(errors="replace")))
        start = time.monotonic()
        budget = Budget(start, options.duration_s, options.max_cases, options.plateau_s)
        if not errors:
            with ThreadPoolExecutor(max_workers=options.workers) as pool:
                tasks = [pool.submit(worker, binary, root, i, options.seed, wave, budget)
                         for i in range(options.workers)]
                for task in tasks:
                    totals, error = task.result()
                    counts.update(totals)
                    if error:
                        errors.append(error)
    report = dict(seed=options.seed, workers=options.workers, duration_s=options.duration_s,
                  max_cases=options.max_cases, plateau_s=options.plateau_s,
                  stop_reason="failure" if errors else budget.reason, outcomes=len(budget.outcomes),
                  elapsed_s=time.monotonic()-start, binary=str(binary), cases=sum(counts.values()),
                  by_format=counts, panics=sum(e["error"] == "panic" for e in errors),
                  failures=errors)
    text = json.dumps(report, sort_keys=True)
    if options.report_json:
        options.report_json.write_text(text + "\n", encoding="utf-8")
    print(text)
    return int(bool(errors) or not counts)


if __name__ == "__main__":
    raise SystemExit(main())
