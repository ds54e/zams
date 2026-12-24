#!/usr/bin/env python3
"""Compare two Zams .zfr flight-record binary traces.

Each record is 48 bytes, little-endian:
  t_bits:u64  dt_bits:u64  method:u8  rejected:u8  newton_iters:u16
  max_res_row:u32  max_res_bits:u64  lte_bits:u64  state_hash:u64

Exit codes:
  0  both traces are valid and identical
  1  the traces diverge (the first diverging step is printed)
  2  usage error, or an unreadable, empty, truncated or corrupt trace

Run `flight_diff.py --self-test` to check the tool itself.
Pure stdlib, no numpy required.
"""
import math
import os
import struct
import subprocess
import sys
import tempfile

RECORD = struct.Struct("<QQ BB H I QQQ")
assert RECORD.size == 48

FIELDS = (
    "t_bits", "dt_bits", "method", "rejected", "newton_iters",
    "max_res_row", "max_res_bits", "lte_bits", "state_hash",
)
# Discriminants of zams_solve::Method.
METHODS = ("TrBdf2", "BackwardEuler", "Trapezoidal", "SpiceTrap", "Gear2")


class BadTrace(Exception):
    pass


def f64(bits):
    return struct.unpack("<d", struct.pack("<Q", bits))[0]


def hex_f64(bits):
    return f"{f64(bits):.17e} (0x{bits:016x})"


def check_record(path, i, record):
    for key in ("t_bits", "dt_bits", "max_res_bits", "lte_bits"):
        value = f64(record[key])
        if not math.isfinite(value) or value < 0 or (key == "dt_bits" and value == 0):
            raise BadTrace(f"{path}: corrupt record {i}: {key} is {hex_f64(record[key])}")
    if record["method"] >= len(METHODS):
        raise BadTrace(f"{path}: corrupt record {i}: unknown method {record['method']}")


def read_records(path):
    try:
        with open(path, "rb") as f:
            data = f.read()
    except OSError as e:
        raise BadTrace(f"{path}: {e.strerror}") from e
    if not data:
        raise BadTrace(f"{path}: empty trace")
    if len(data) % RECORD.size != 0:
        raise BadTrace(f"{path}: size {len(data)} is not a multiple of {RECORD.size}")
    records = [dict(zip(FIELDS, r)) for r in RECORD.iter_unpack(data)]
    for i, record in enumerate(records):
        check_record(path, i, record)
    return records


def compare(a_path, b_path):
    a, b = read_records(a_path), read_records(b_path)
    # A truncated run can also have diverged earlier. Report that step first.
    for i, (ra, rb) in enumerate(zip(a, b)):
        if ra != rb:
            print(f"DIVERGENCE at step {i}, t={hex_f64(ra['t_bits'])}")
            for k in FIELDS:
                va, vb = ra[k], rb[k]
                if va == vb:
                    continue
                if k.endswith("_bits"):
                    print(f"  {k}: {hex_f64(va)}  vs  {hex_f64(vb)}")
                elif k == "state_hash":
                    print(f"  {k}: 0x{va:016x}  vs  0x{vb:016x}")
                else:
                    print(f"  {k}: {va}  vs  {vb}")
            print(f"  hash_match={ra['state_hash'] == rb['state_hash']}")
            if len(a) != len(b):
                print(f"  record counts also differ: {len(a)} vs {len(b)}")
            return 1
    if len(a) != len(b):
        print(
            f"DIVERGENCE: record counts differ after {min(len(a), len(b))} matching steps: "
            f"{a_path}:{len(a)} vs {b_path}:{len(b)}"
        )
        return 1
    print(f"IDENTICAL: {len(a)} steps match")
    return 0


def self_test():
    def bits(value):
        return struct.unpack("<Q", struct.pack("<d", value))[0]

    def record(i, **changes):
        fields = dict(
            t_bits=bits((i + 1) * 1e-12), dt_bits=bits(1e-12), method=i % len(METHODS),
            rejected=0, newton_iters=3, max_res_row=i, max_res_bits=bits(1e-15),
            lte_bits=bits(0.25), state_hash=0xDEADBEEF + i,
        )
        fields.update(changes)
        return RECORD.pack(*(fields[k] for k in FIELDS))

    good = b"".join(record(i) for i in range(6))
    diverged = b"".join(record(i, state_hash=7) if i == 2 else record(i) for i in range(4))
    # name, first trace, second trace, exit code, required and forbidden output
    cases = [
        ("identical", good, good, 0, "IDENTICAL: 6 steps", "DIVERGENCE"),
        ("both empty", b"", b"", 2, "empty trace", "IDENTICAL"),
        ("one empty", good, b"", 2, "empty trace", "IDENTICAL"),
        ("truncated", good[:47], good[:47], 2, "not a multiple of 48", "IDENTICAL"),
        ("torn tail", good, good[:-1], 2, "not a multiple of 48", "IDENTICAL"),
        ("all zeros", bytes(48), bytes(48), 2, "corrupt record 0: dt_bits", "IDENTICAL"),
        ("all ones", b"\xff" * 48, b"\xff" * 48, 2, "corrupt record 0", "IDENTICAL"),
        ("prefix first", good, diverged, 1, "DIVERGENCE at step 2", "matching steps"),
        ("length only", good, good[:96], 1, "after 2 matching steps", "at step"),
        ("missing", good, None, 2, "No such file", "IDENTICAL"),
    ]
    for key in ("t_bits", "dt_bits", "max_res_bits", "lte_bits"):
        for value in (math.nan, math.inf, -1.0):
            bad = good + record(6, **{key: bits(value)})
            cases.append((f"{key}={value}", bad, bad, 2, "corrupt record 6", "IDENTICAL"))
    bad = record(0, method=len(METHODS))
    cases.append(("method", bad, bad, 2, "unknown method 5", "IDENTICAL"))
    with tempfile.TemporaryDirectory(prefix="zams-flight-diff-") as root:
        for n, (name, a, b, code, expected, forbidden) in enumerate(cases):
            paths = [os.path.join(root, f"{n}.{side}.zfr") for side in "ab"]
            for path, data in zip(paths, (a, b)):
                if data is not None:
                    with open(path, "wb") as f:
                        f.write(data)
            run = subprocess.run(
                [sys.executable, os.path.abspath(__file__), *paths],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False,
            )
            if run.returncode != code or expected not in run.stdout or forbidden in run.stdout:
                print(f"SELF-TEST FAIL {name}: exit {run.returncode}\n{run.stdout}")
                return 1
    print(f"SELF-TEST PASS: {len(cases)} cases")
    return 0


def main():
    if sys.argv[1:] == ["--self-test"]:
        return self_test()
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} A.zfr B.zfr | --self-test", file=sys.stderr)
        return 2
    try:
        return compare(sys.argv[1], sys.argv[2])
    except BadTrace as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
