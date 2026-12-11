"""Compare twenty edited SystemVerilog simulations to independent PSP103 cold starts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("binary", type=Path)
bundle = os.environ.get("ZAMS_OSDI_DIR")
parser.add_argument("--bundle", default=bundle, required=not bundle)
parser.add_argument("--xezim-bin")
parser.add_argument("--conversions", type=int, default=64)
cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
parser.add_argument("--jobs", type=int, default=min(10, cpus),
                    help="parallel groups with private recordings (default up to 10 available CPUs)")
parser.add_argument("--shard", default="1/1", metavar="I/N",
                    help="run shard I of N (one-based), e.g. 3/20 for the third edit")
args = parser.parse_args()
n = args.conversions
if n < 2 or not 1 <= args.jobs <= 20:
    parser.error("need at least two conversions and 1 to 20 jobs")
try:
    shard, shards = map(int, args.shard.split("/"))
except ValueError:
    parser.error("--shard must have the form I/N")
if not 1 <= shard <= shards <= 20:
    parser.error("--shard requires 1 <= I <= N <= 20")
base = (HERE / "sar.sv.in").read_text().replace("@COUNT@", str(n))
# Start the four timing cases at the first SAR trial in the final 5%.
stop = n * 106000 + 100
first_conv, first_bit = next(
    (conv, bit) for conv in range(n) for bit in reversed(range(10))
    if 20 * (conv * 106000 + 10500 + (9 - bit) * 9500) >= 19 * stop
)
tail = f"conv > {first_conv} || (conv == {first_conv} && i <= {first_bit})"
edits = [
    ("display", '$display("SAR', '$display("edited SAR'),
    ("extra_display", "clk = 1;", 'clk = 1; $display("trial %d", trial);'),
    ("assert_cmp", "if (cmp)", 'assert (!$isunknown(cmp)) else $fatal; if (cmp)'),
    ("assert_trial", "if (cmp)", "assert (trial[i]) else $fatal; if (cmp)"),
    ("assert_clk", "if (cmp)", "assert (clk && !sample) else $fatal; if (cmp)"),
    ("extra_tick", "#6500 clk", '#5; $display("waiting"); #6495 clk'),
    ("extra_exchange", "#6500 clk", "#5; exchange; #6495 clk"),
    ("duplicate_poll", "#1800;", "#1800; exchange;"),
    ("changed_decision", "if (cmp)", "if (!cmp)"),
    ("shift_clock", "#6500 clk", "#6400 clk"),
    ("short_hold", "#1800;", "#1500;"),
    ("delete_drive", "clk = 1;", "clk = (i != 6);"),
    ("additional_delta", "trial = code |", "trial = ~trial; exchange; trial = code |"),
    ("invert_dac", "trial = code | (1 << i);", "trial = (code | (1 << i)) ^ 10'h001;"),
    ("early_sample", "#10000 sample", "#9990 sample"),
    ("delayed_trial", "#500;\n            for", "#490;\n            for"),
    ("tail_clock", "#1800;", f"if ({tail}) #1600; else #1800;"),
    ("tail_drive", "clk = 1;", f"clk = !({tail});"),
    ("tail_dac", "trial = code | (1 << i);", f"trial = (code | (1 << i)) ^ (({tail}) ? 4 : 0);"),
    ("tail_delta", "clk = 0;\n                exchange;", f"clk = 0;\n                if ({tail}) begin trial = 0; exchange; trial = code; end\n                exchange;"),
]
# Mirror the CLI selection for SVA edits. The child resolves its own environment.
backend = os.environ.get("ZAMS_SV_BACKEND")
if not backend:
    generic_bin = os.environ.get("ZAMS_SV_BIN")
    backend = "xezim" if os.environ.get("XEZIM_BIN") and not generic_bin else "icarus"
if args.xezim_bin or backend == "xezim":
    for index, predicate in enumerate(["!sample", "trial != 0", "!$isunknown(trial)"], start=2):
        edits[index] = (f"property_{index}", "    initial begin",
                        f"    assert property (@(posedge clk) {predicate}) else $fatal;\n    initial begin")

with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    deck = (HERE / "sar.sp.in").read_text().replace("@BUNDLE@", str(Path(args.bundle).resolve())).replace("@STOP@", str(stop))
    (work / "sar.sp").write_text(deck)
    (work / "base.sv").write_text(base)
    files = []
    for name, old, new in edits:
        if base.count(old) != 1:
            raise ValueError(f"{name}: expected exactly one edit site {old!r}")
        path = work / f"{name}.sv"
        path.write_text(base.replace(old, new, 1))
        files.append(str(path))
    cli = [str(args.binary.resolve()), "rerun", "--netlist", str(work / "sar.sp"),
           "--rail", "digital_vdd", "--inputs", "sample,clk," + ",".join(f"b{i}" for i in range(10)),
           "--initial", "000000000001", "--output", "cmp", "--threshold", "0.6", "--verify-cold", str(work / "base.sv")]
    if args.xezim_bin:
        cli[2:2] = ["--xezim-bin", str(Path(args.xezim_bin).resolve())]

    def check_group(indices):
        with tempfile.TemporaryFile(mode="w+") as stdout:
            with subprocess.Popen(cli + [files[i] for i in indices], stdout=stdout,
                                  stderr=subprocess.PIPE, text=True) as proc:
                rows = {}
                for line in proc.stderr:
                    print(line.rstrip(), flush=True)
                    if line.startswith("rerun "):
                        name = line.removeprefix("rerun ").split(" analog_steps=", 1)[0]
                        if name in rows:
                            raise ValueError(f"duplicate result for {name}")
                        rows[name] = line
                if proc.wait() != 0 or set(rows) != {files[i] for i in indices}:
                    raise RuntimeError("rerun did not complete the selected edits")
            stdout.seek(0)
            codes = (line.rstrip() for line in stdout if line.startswith(("SAR ", "edited SAR ")))
            for i in [None, *indices]:
                tag = "edited SAR" if i == 0 else "SAR"
                for conv in range(n):
                    line = next(codes, "")
                    match = re.fullmatch(rf"{tag} {conv} (\d+)", line)
                    if not match or not 0 <= int(match[1]) <= 1023:
                        raise ValueError(f"edit {i}, conversion {conv}: unexpected output {line!r}")
                    if i is None and int(match[1]) in (0, 1023):
                        raise ValueError(f"saturated baseline at conversion {conv}")
            if next(codes, None) is not None:
                raise ValueError("unexpected extra conversions")
        for i in indices:
            row = rows[files[i]]
            if "cold_exact=true" not in row:
                raise ValueError(row)
            if i < 8 and " analog_steps=0 " not in row:
                raise ValueError(row)
            if i >= 16:
                divergence = float(re.search(r"divergence_ps=([\d.]+)", row)[1])
                ratio = float(re.search(r"ratio=([\d.]+)", row)[1])
                if divergence < 0.95 * stop or ratio > 0.1:
                    raise ValueError(row)
    selected = range(shard - 1, len(edits), shards)
    jobs = min(args.jobs, len(selected))
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(check_group, [selected[j::jobs] for j in range(jobs)]))
    print(f"Passed {len(selected)} edits, {n} conversions per edit (shard {shard}/{shards})")
