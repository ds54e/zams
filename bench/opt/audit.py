"""Independently recompute work totals, signed-off intervals and gate scores."""
from collections import defaultdict
import json
from pathlib import Path
import re
from statistics import median
import struct
import sys


root = Path(__file__).resolve().parent
path = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "runs.txt"
weights = {}
for line in (root / "weights.txt").read_text().splitlines():
    name, ns, *prices = line.split()
    weights[name] = list(map(float, prices))

specs = {}
for line in (root / "suite.txt").read_text().splitlines():
    name, mode, probes, *limits = line.split()
    specs[name] = [tuple(map(float, pair.split(":"))) for pair in limits]
    assert len(specs[name]) == len(probes.split(";"))

runs = defaultdict(dict)
for line in path.read_text().splitlines():
    if not line.startswith("run "):
        continue
    head, phases, bits, status = re.fullmatch(
        r"(run [^\[]+)(\[[^\]]+\]) (\[[^\]]*\]) (.+)", line
    ).groups()
    _, name, index, passed, fe, *counts = head.split()
    plain, taped, reverse, stencil, fd, replay, accepted, rejected, trials = map(int, counts)
    assert 0 <= fd <= plain and replay == 0
    p, t, a, s = weights[name]
    assert float(fe) == (plain + replay) * p + taped * t + reverse * a + stencil * s
    phases = json.loads(phases)
    assert len(phases) == 8 and phases[0] == 9
    bits = json.loads(bits)
    assert index not in runs[name]
    if passed == "true":
        assert status.startswith("PASS ") and phases[-1] >= 9
        assert len(bits) == 9 * len(specs[name])
        for raw, (lo, hi) in zip(bits, 9 * specs[name]):
            value, = struct.unpack(">d", struct.pack(">Q", raw))
            assert lo <= value <= hi
    else:
        assert passed == "false" and not bits
        assert status.startswith("NO_FEASIBLE_POINT_FOUND ")
    runs[name][index] = passed == "true", float(fe)


def charged(outcome):
    ok, fe = outcome
    return fe if ok else 360.0


ratios = []
closures = 0
assert runs.keys() == weights.keys() == specs.keys() and len(specs) == 12
print("| Circuit | n | Closed | FE opt | FE CMA-ES | FE FD-SQP | CMA / opt | FD / opt | Best / opt |")
print("|---|---:|:---:|---:|---:|---:|---:|---:|---:|")
for name in specs:
    n = len((root / (name + ".sp")).read_text().splitlines()[2].split()) - 1
    assert 10 <= n <= 40 and len(runs[name]) == 7
    opt, sqp, *seeds = [runs[name][str(i)] for i in range(7)]
    passed, cost = opt
    closures += passed
    cma = median(map(charged, seeds))
    fd = charged(sqp)
    ratios.append([b / cost if passed else 0 for b in (cma, fd, min(cma, fd))])
    label = "yes" if passed else "no"
    print(f"| {name} | {n} | {label} | {cost:.2f} | {cma:.2f} | {fd:.2f} | "
          + " | ".join(f"{r:.3f}" for r in ratios[-1]) + " |")

scores = [median(column) for column in zip(*ratios)]
print(f"\nClosed {closures}/12. Medians {scores}. Ship {closures >= 10 and min(scores) >= 5}.")
