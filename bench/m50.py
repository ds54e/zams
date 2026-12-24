"""Compare paired M50 runs, including HDL preparation and simulation."""
import argparse
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

cases = {
    "one": (1, 1 / 1.02),
    "sampled": (1, 1 / 1.02),
    "sar": (4, 1.8),
    "synthetic": (8, 5),
}
parser = argparse.ArgumentParser(description=__doc__)
for key in ("candidate", "base"):
    parser.add_argument(key, type=Path)
parser.add_argument("bundle", type=Path, nargs="?", help="SG13G2 bundle (event cases)")
parser.add_argument("--rounds", type=int, help="pairs per case (default 30 single, 5 multi)")
parser.add_argument("--case", choices=cases, action="append")
args = parser.parse_args()
selected = args.case or cases
if args.rounds is not None and args.rounds < 1:
    parser.error("--rounds must be positive")
if not args.bundle and set(selected) != {"sampled"}:
    parser.error("event cases require an SG13G2 bundle")
candidate, base = args.candidate.resolve(), args.base.resolve()
tests = Path(__file__).resolve().parents[1] / "crates/zams-cli/tests"
fixtures = tests / "cosim/psp103"
devices = tests / "silicon_corpus/devices.inc"


def setup_sampled(root):
    # The pad and receiver activate recurrence detection at each 1 ps seal.
    deck = "sampled RC bank\nVdd vdd 0 1.2\n"
    for i in range(300):
        deck += f"R{i} pad y{i} {500 + i}\nC{i} y{i} 0 20f\n"
    (root / "die.sp").write_text(deck + ".tran 1p 5n 0 1p\n.end\n")
    pins = dict(islands={"i0": "die.sp"}, sample_ps=1,
                d2a=[dict(port="d", node="i0.pad")],
                a2d=[dict(port="s", node="i0.y0")])
    (root / "pins.json").write_text(json.dumps(dict(schema_version=3, structure=dict(islands=pins["islands"], sample_ps=1, ports=dict(d2a=pins["d2a"], a2d=pins["a2d"])))))
    (root / "top.sv").write_text(
        "`timescale 1ps/1fs\nmodule top(input s, output reg d=0);\n"
        "always #50 d=~d;\nendmodule\n")


def setup_event(root, count, synthetic):
    models = args.bundle.resolve() / "decks/ihp_sg13g2_lv_flat.mod"
    # All lanes do equal work. Name every instance independently so the
    # bridge checks each guard and the SV controller sees every crossing.
    names = [f"i{i}" for i in range(count)]
    pins = dict(islands={name: "die.sp" for name in names}, d2a=[], a2d=[])
    ports = []
    cells = []
    if synthetic:
        # Parallel independent banks, each loading the same analog ramp.
        deck = f"""MOS bank
.include "{models}"
.include "{devices}"
Vdd vdd 0 1.2
Vg g 0 PWL(0 0 1500p 1.2 3000p 0)
"""
        for i in range(24):
            deck += f"X{i} g y{i} vdd inv\nC{i} y{i} 0 10f\n"
        deck += ".tran 1p 3000p 0 1p\n.end\n"
        source = ""
    else:
        deck = ((fixtures / "sar.sp").read_text().replace("@MODELS@", str(models))
                .replace("@DEVICES@", str(devices)))
        source = (fixtures / "sar.sv").read_text()
    for name in names:
        ports.append(f"input s{name}")
        pins["a2d"].append(dict(port="s"+name, node="y0" if synthetic else "cmp",
                                island=name, low_ratio=0.4, high_ratio=0.6))
        if not synthetic:
            ports.append(f"output [2:0] t{name}")
            pins["d2a"].append(dict(port="t"+name, island=name, nodes=["b0", "b1", "b2"]))
            cells.append(f"sar u{name}(s{name},t{name});")
    (root / "die.sp").write_text(deck)
    (root / "pins.json").write_text(json.dumps(dict(schema_version=3, structure=dict(islands=pins["islands"], sample_ps=1, ports=dict(d2a=pins["d2a"], a2d=pins["a2d"])))))
    (root / "top.sv").write_text(source + "\nmodule top(" + ",".join(ports) +
                                 ");\n" + "\n".join(cells) + "\nendmodule\n")


def child_cpu():
    import resource
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def measure(root, exe, workers, options, clock):
    start = clock()
    report = subprocess.check_output(
        [exe, "cosim", "--digital-backend", "icarus", "--sv", "top.sv", "--top", "top",
         "--connect", "pins.json", *options, "--threads", str(workers),
         "--no-wave", "--profile"], cwd=root, text=True)
    elapsed = clock() - start
    metrics = dict(line.split("=", 1) for line in report.splitlines() if "=" in line)
    print(exe.name, workers, round(elapsed, 4), metrics["analog_reserve_ms"],
          metrics["analog_settle_ms"], flush=True)
    return elapsed, {k: v for k, v in metrics.items() if not k.endswith("_ms")}


def gate(root, name, count):
    if name == "sampled":
        setup_sampled(root)
        options = ["--mode", "sampled"]
        clock = child_cpu
    else:
        setup_event(root, count, name == "synthetic")
        options = ["--osdi", args.bundle.resolve() / "osdi/psp103.osdi"]
        clock = time.perf_counter
    runs = [[], []]
    baseline = None
    commands = [(candidate if count > 1 else base, 1), (candidate, count)]
    rounds = args.rounds or (30 if count == 1 else 5)
    for trial in range(rounds):
        for i in (trial % 2, 1 - trial % 2):
            exe, workers = commands[i]
            elapsed, result = measure(root, exe, workers, options, clock)
            if baseline is None:
                baseline = result
            if baseline != result:
                raise ValueError(f"{name} metrics differ: {baseline} vs {result}")
            runs[i].append(elapsed)
    a, b = map(statistics.median, runs)
    units = "CPU seconds" if name == "sampled" else "wall seconds"
    print(name, "median", units, a, b, "speedup", a / b, flush=True)
    return a / b


with tempfile.TemporaryDirectory() as work:
    failed = []
    for case in selected:
        count, minimum = cases[case]
        if gate(Path(work), case, count) < minimum:
            failed.append(case)
    if failed:
        sys.exit("Below the M50 release threshold for " + ", ".join(failed))
