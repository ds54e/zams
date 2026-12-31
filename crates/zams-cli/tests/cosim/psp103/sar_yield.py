"""Paired raw/trimmed eight-code yield and independent ngspice-47 decision times."""
import csv
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from replay import replay

FIXTURES = Path(__file__).resolve().parent
MAP = FIXTURES / "sar_yield.json"
RUNS = 16
PHASES = (("raw", 0), ("trimmed", 13000))
BITS = range(3)


def deck():
    # Exercise every code bin center on the same die before and after trim.
    steps = [(11200, 0.6)]
    measures = []
    for phase, start in PHASES:
        for code in range(8):
            t = start + 1400 * code
            steps.append((t, (code + 0.5) * 0.15))
            for bit in BITS:
                measures.append(f".meas tran {phase}{code}_{bit} find v(b{bit}) at={t+1350}p")
    steps.sort()
    previous = steps[0][1]
    points = [f"0 {previous}"]
    for t, voltage in steps[1:]:
        points.extend([f"{t}p {previous}", f"{t+1}p {voltage}"])
        previous = voltage
    return (Path("dut.sp").read_text().replace("@INPUT@", " ".join(points))
            .replace("@MEASURES@", "\n".join(measures)))


def run(args, cwd):
    result = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"{args}\n{result.stdout}\n{result.stderr}")
    if ',failed,' in result.stdout:
        raise ValueError(result.stderr)
    return result.stdout


def measured_codes(row, phase):
    result = []
    for code in range(8):
        bits = [float(row[f"{phase}{code}_{bit}"]) for bit in BITS]
        assert all(abs(v) < 0.01 or abs(v-1.2) < 0.01 for v in bits), bits
        result.append(sum(int(v > 0.6) << bit for bit, v in enumerate(bits)))
    return result


def decode(edges, first, width):
    # Read the independent receiver at each SV decision (MSB first).
    code = 0
    for i in range(width):
        t = first + 400*i
        state = next(v for at, v in reversed(edges) if at <= t)
        code = 2*code + int(state)
    return code


def check(zams, bundle, xezim):
    template = deck()
    Path("dut.sp").write_text(template)
    common = ["--netlist", "dut.sp", "--osdi", bundle / "osdi/psp103.osdi",
              "--sv", FIXTURES / "sar_yield.sv", "--connect", MAP, "--top", "sar_yield",
              "--probe", ",".join(f"d(trim[{i}])" for i in range(4))]
    mc = [zams, "mc", "--analysis", "cosim", "--source", "Voffset", "--mean", "0",
          "--sigma", "0.080", "--seed", "137", "--runs", str(RUNS), *common]
    baseline = run([*mc, "--threads", "1", "--digital-backend", "icarus"], ".")
    for backend, binary in [("icarus", "iverilog"), ("xezim", xezim)]:
        for threads in [1, 20]:
            if backend == "icarus" and threads == 1:
                continue
            assert baseline == run([*mc, "--threads", str(threads), "--digital-backend", backend,
                                    "--digital-bin", binary], "."), (backend, threads)
    rows = list(csv.DictReader(StringIO(baseline)))
    assert [int(r["run"]) for r in rows] == list(range(RUNS))
    for row in rows:
        assert row["status"] == "ok", (row["run"], row["status"])

    def oracle(row):
        # Re-elaborate the exact printed draw. Both hashes tie the edge log to
        # the corresponding MC result before the independent analog solve.
        with TemporaryDirectory(dir=".") as tmp:
            work = Path(tmp)
            dut = work / "dut.sp"
            dut.write_text(template.replace("Voffset offset 0 0", "Voffset offset 0 " + row["source_value"]))
            cold = run([zams, "cosim", *common, "--threads", "1", "--digital-backend", "icarus"], work)
            for key in ["committed_trajectory_hash", "event_log_hash"]:
                assert f"{key}={row[key]}" in cold.splitlines(), (row["run"], key, cold)
            try:
                edges, error = replay(bundle, dut, MAP, work / "cosim.events", work)
            except AssertionError as err:
                raise AssertionError(f"ngspice replay for run {row['run']}, offset {row['source_value']} V") from err
            trim = sum(int(row[f"d(trim[{i}])"]) << i for i in range(4))
            assert trim == decode(edges, 11700, 4), row
            passed = []
            for phase, start in PHASES:
                oracle_codes = [decode(edges, start + 1400*c + 500, 3) for c in range(8)]
                codes = measured_codes(row, phase)
                assert oracle_codes == codes, (row["run"], phase, oracle_codes, codes)
                passed.append(oracle_codes == list(range(8)))
            return passed[0], passed[1], trim, len(edges)-1, error

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(oracle, rows))
    raw, trimmed, trims, counts, errors = zip(*results)
    offsets = [float(r["source_value"]) for r in rows]
    print(f"{RUNS} dies, offset range {min(offsets):.6f}..{max(offsets):.6f} V, "
          f"trim range {min(trims)}..{max(trims)}, raw yield {sum(raw)}/{RUNS}, "
          f"trimmed yield {sum(trimmed)}/{RUNS}, {sum(counts)} crossings, "
          f"max_error_ps={max(errors):.6f}", flush=True)
    assert min(offsets) < 0 < max(offsets) and min(trims) < 8 < max(trims)
    assert 0 < sum(raw) < sum(trimmed) and all(trimmed)


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
