"""Compare complete slow-time traces with coherent demodulation of ngspice-47 .tran."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from envelope_oracle import accuracy, pa, transient, weight

zams, bundle = map(Path, sys.argv[1:])
ng = bundle / "local/bin/ngspice"
model = bundle / "oracle/models/ihp_sg13g2_lv_flat_tt.mod"
osdi = bundle / "osdi/psp103.osdi"
assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True)


def check(work, name, stage, hb, ref, args, fc, points, probe, orders, samples):
    period = 1 / fc
    spacing = 2 * period
    (work / "env.sp").write_text(stage + hb + "\n.end\n")
    command = [zams, *args, "--netlist", "env.sp", "--dtau", str(spacing), "--threads"]
    serial = subprocess.check_output([*command, "1"], cwd=work)
    assert serial == subprocess.check_output([*command, "20"], cwd=work), name
    rows = list(csv.DictReader(serial.decode().splitlines()))

    # Use ideal physical drive waveforms. No HB results feed the transient run.
    step = period / samples
    stop = spacing * (points - 1) + 2 * period
    init = f"pre_osdi {osdi}" if name == "PSP103" else ""
    data = transient(work, ng, stage + ref, init, probe, step, stop)
    for h in orders:
        trace = [r for r in rows if int(r["harmonic"]) == h]
        assert len(trace) == points
        window = [(weight(j / samples) / samples) * cmath.exp(-1j * math.tau * h * j / samples) *
                  (2 if h else 1) for j in range(-2 * samples, 2 * samples)]
        observed, expected = [], []
        for i, row in enumerate(trace[1:], 1):
            assert abs(float(row["time_s"]) - i * spacing) <= 1e-10 * spacing
            mid = 2 * i * samples
            assert abs(data[mid][0] - i * spacing) < 1e-6 * step
            start = mid - 2 * samples
            expected.append(sum(w * data[start+j][1] for j, w in enumerate(window)))
            observed.append(complex(float(row["real"]), float(row["imag"])))
        accuracy(name, h, observed, expected)
    return rows


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    # Nonlinear common-source stage with source-bypass charge memory.
    fc, points, duration = 100e6, 65, 1e-6
    stage = pa(model)
    peak_v = math.sqrt(8 * 50 * 1e-3 * 10**(-15 / 10))
    rotation = 0.75 * math.tau / duration
    iq = []
    for i in range(points):
        t = i * 2 / fc
        gain = (1-math.cos(math.tau*t/duration))/2 if t <= duration else 0
        z = gain * cmath.exp(1j * rotation*t)
        iq.append(f"{z.real:.17g},{z.imag:.17g}")
    (work / "iq.csv").write_text("\n".join(iq))
    ref = f"""Bdrive drive 0 v=0.65+{peak_v}*(time<{duration})*(1-cos({math.tau/duration}*time))/2*sin({math.tau*fc + rotation}*time)
Rdrive drive gate 50
Rload rail drain 50
"""
    check(work, "PSP103", stage, "P1 gate 0 port=1 dc=0.65\nP2 drain 0 port=2 dc=1.2\n.hb 100meg 13",
          ref, ["rf", "--engine", "envlp", "--osdi", osdi, "--pin-dbm", "-15", "--iq", "@iq.csv"],
          fc, points, "drain", [0, 1, 2], 128)

    # Q=240. The source goes quiet while the series tank continues to ring.
    fc, points, quality = 1e6, 211, 240
    omega = math.tau * fc
    stage = f"""High-Q series RLC
.options reltol=1e-8 abstol=1e-14 vntol=1e-10
L1 drive mid {quality / omega}
C1 mid out {1 / (quality * omega)}
R1 out 0 1
"""
    ref = f"""Venv env 0 PULSE(0 1 10u 60u 80u 110u 1m)
Bdrive drive 0 v=v(env)*sin({omega}*time)
"""
    rows = check(work, "Q240", stage, "Vdrive drive 0 SIN(0 1 1meg)\n.hb 1meg 1", ref,
                 ["hb", "--envelope", "--pulse", "10u,60u,80u,110u,1m", "--points",
                  str(points), "--probe", "v(out)"], fc, points, "out", [1], 512)
    assert any(float(r["drive_i"]) == 0 and float(r["amplitude"]) > 0.3
               for r in rows if r["harmonic"] == "1")
