"""Noisy SG13G2 converter check using the existing coherent SAR and direct DFT."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from fixture import CLI, HERE, ROOT, white_model

sys.path.insert(0, str(HERE.parent / "cosim/psp103"))
from sar_spectrum import N, BIN, FIXTURES, reference


def run():
    white_model()
    volts = [.6+.54*math.sin(math.tau*(BIN*i+.31)/N) for i in range(N)]
    points = [f"0 {volts[0]}"]
    for i in range(1, N):
        points.extend([f"{1400*i}p {volts[i-1]}", f"{1400*i+1}p {volts[i]}"])
    deck = (FIXTURES / "sar_yield.sp").read_text()
    deck = deck.replace("@INPUT@", " ".join(points)).replace("@MODELS@", "white.inc")
    deck = deck.replace("@DEVICES@", str(HERE.parent / "silicon_corpus/devices.inc"))
    Path("sar.sp").write_text(deck.replace("@MEASURES@", "").replace("24200p", f"{1400*N}p"))
    pins = json.loads((FIXTURES / "sar_yield.json").read_text())
    pins["adc_spectrum"] = dict(strobe="ready", code="trial", samples=N, bin=BIN)
    Path("map.json").write_text(json.dumps(pins))
    report = subprocess.check_output([
        CLI, "cosim", "--netlist", "sar.sp", "--osdi", ROOT / "osdi/psp103.osdi",
        "--sv", FIXTURES / "sar_spectrum.sv", "--top", "sar_spectrum", "--connect", "map.json",
        "--digital-backend", "icarus", "--noise-fmax", "20g", "--noise-seed", "137",
        "--threads", "1", "--wave-out", "sar.zwf", "--event-log", "events"], text=True)
    stats = dict(line.split(" = ") for line in report.splitlines() if " = " in line)
    print(stats)
    events = [line.split() for line in Path("events").read_text().splitlines()]
    states = [(int(t.split(".")[0]), int(p[6]), int(v))
              for t, d, p, v in events if d == "d2a" and p.startswith("trial[")]
    codes = [sum(next(v for t, bit, v in reversed(states)
                      if bit == j and t <= 1400*i+1350) << j for j in range(3))
             for i in range(N)]
    assert set(codes) == set(range(8))
    for name, value in reference(codes).items():
        assert abs(float(stats[name])-value) < 1e-9


with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    run()
