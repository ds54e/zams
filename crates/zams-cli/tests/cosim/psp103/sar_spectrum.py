"""Coherent sample-and-hold input on the SG13G2 three-bit comparator and trim DAC."""
import cmath
import csv
import json
import math
import sys
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory

from replay import replay
from sar_yield import FIXTURES, decode, run

N, BIN = 32, 7


def reference(codes):
    # Independent one-sided direct DFT with RMS powers in code units.
    powers = []
    for k in range(1, N // 2 + 1):
        z = sum(x * cmath.exp(-1j * math.tau * k * i / N) for i, x in enumerate(codes)) / N
        powers.append(abs(z) ** 2 * (1 if k == N // 2 else 2))
    signal = powers[BIN - 1]
    powers[BIN - 1] = 0
    harmonics = {min(k, N - k) for h in range(2, 6) for k in [(h * BIN) % N]}
    sinad = 10 * math.log10(signal / sum(powers))
    return dict(adc_enob=(sinad - 1.76) / 6.02, adc_sinad_db=sinad,
                adc_sfdr_dbc=10 * math.log10(signal / max(powers)),
                adc_thd_dbc=10 * math.log10(sum(powers[k - 1] for k in harmonics) / signal))


def vpi_parity(command, xezim, work, expected):
    peers = [("icarus", "iverilog"), ("xezim", xezim)]
    for threads in [1, 20]:
        for i, (backend, binary) in enumerate(peers):
            checkpoint = work / f"{backend}-{threads}.ckp"
            for restore in [False, True]:
                reader, exe = peers[1-i] if restore else (backend, binary)
                cut = (["--restart", checkpoint] if restore else
                       ["--save-state", checkpoint, "--save-at", "22400ps"])
                stem = work / f"{backend}-{threads}-{reader}"
                wave, events = stem.with_suffix(".zwf"), stem.with_suffix(".events")
                report = run([*command, "--sync", "vpi", "--threads", str(threads),
                              "--digital-backend", reader, "--digital-bin", exe, *cut,
                              "--wave-out", wave, "--event-log", events], ".")
                assert checkpoint.read_bytes().startswith(b"ZAMSCOSIMCKP4sync=vpi\n")
                assert signature(report, wave, events) == expected, stem


def signature(report, wave, events):
    metrics = [line for line in report.splitlines()
               if line.startswith(("adc_", "committed_trajectory_hash=", "event_log_hash="))]
    assert len(metrics) == 6, metrics
    return metrics, wave.read_bytes(), events.read_bytes()


def check(zams, bundle, xezim):
    volts = [0.6 + 0.54 * math.sin(math.tau * (BIN*i + 0.31) / N) for i in range(N)]
    points = [f"0 {volts[0]}"]
    for i in range(1, N):
        points.extend([f"{1400*i}p {volts[i-1]}", f"{1400*i+1}p {volts[i]}"])
    dut = Path("dut.sp")
    dut.write_text(dut.read_text().replace("@INPUT@", " ".join(points)).replace("@MEASURES@", "")
                   .replace("24200p", f"{1400*N}p"))
    pin_map = json.loads((FIXTURES / "sar_yield.json").read_text())
    pin_map["structure"]["captures"] = dict(adc=dict(strobe="ready", code="trial"))
    pin_map["report"] = dict(adc_spectrum=dict(samples=N, bin=BIN))
    Path("map.json").write_text(json.dumps(pin_map))
    args = ["--osdi", bundle / "osdi/psp103.osdi",
            "--sv", FIXTURES / "sar_spectrum.sv", "--top", "sar_spectrum", "--connect", "map.json"]
    mc = [zams, "mc", "--analysis", "cosim", "--runs", "2", "--source", "Voffset",
          "--mean", "0.010", "--sigma", "0.024", "--seed", "137", "--netlist", "dut.sp", *args]
    baseline = None
    for backend, binary in [("icarus", "iverilog"), ("xezim", xezim)]:
        for threads in [1, 20]:
            flags = ["--threads", str(threads), "--digital-backend", backend, "--digital-bin", binary]
            table = run([*mc, *flags], ".")
            assert not Path("cosim.events").exists() and not Path("cosim.zwf").exists()
            if baseline is None:
                baseline = table
            assert table == baseline, (backend, threads, table)
            rows = list(csv.DictReader(StringIO(table)))
            assert len(rows) == 2 and rows[0]["source_value"] != rows[1]["source_value"]
            assert all(row["status"] == "ok" for row in rows), rows
            assert rows[0]["adc_enob"] != rows[1]["adc_enob"]

            # Replay each offset die in ngspice once. On every backend/budget
            # compare the standalone trajectory and metrics against the MC row.
            oracle = backend == "icarus" and threads == 1
            for row in rows if oracle else rows[:1]:
                with TemporaryDirectory(dir=".") as tmp:
                    work = Path(tmp)
                    cold = work / "draw.sp"
                    cold.write_text(dut.read_text().replace("Voffset offset 0 0",
                                                            "Voffset offset 0 " + row["source_value"]))
                    events = work / "draw.events"
                    report = run([zams, "cosim", "--netlist", cold, *args, *flags,
                                  "--wave-grid", "uniform", "--wave-out", work / "draw.zwf",
                                  "--event-log", events], ".")
                    scalars = dict(line.split(" = ") for line in report.splitlines() if " = " in line)
                    for key in ("adc_enob", "adc_sinad_db", "adc_sfdr_dbc", "adc_thd_dbc"):
                        assert float(scalars[key]) == float(row[key]), (key, report, row)
                    for key in ("committed_trajectory_hash", "event_log_hash"):
                        assert f"{key}={row[key]}" in report.splitlines(), (key, report, row)
                    if oracle:
                        if row is rows[0]:
                            vpi_parity([zams, "cosim", "--netlist", cold, *args,
                                        "--mode", "event", "--wave-grid", "uniform"],
                                       xezim, work, signature(report, work / "draw.zwf", events))
                        edges, _ = replay(bundle, cold, Path("map.json"), events, work)
                        codes = [decode(edges, 1400*i + 500, 3) for i in range(N)]
                        assert set(codes) == set(range(8)), codes
                        for key, value in reference(codes).items():
                            assert abs(float(row[key]) - value) < 1e-9, (key, codes, row)
            print(f"{backend} {threads}T: ENOB={rows[0]['adc_enob']}, "
                  f"SINAD={rows[0]['adc_sinad_db']} dB", flush=True)


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
