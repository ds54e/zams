"""Compare adaptive and uniform HB work and the entire PA burst with ngspice."""
from bisect import bisect_right
import cmath
import csv
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from envelope_oracle import accuracy, pa, transient, weight

zams, bundle = map(Path, sys.argv[1:])
ng = bundle / "local/bin/ngspice"
model = bundle / "oracle/models/ihp_sg13g2_lv_flat_tt.mod"
osdi = bundle / "osdi/psp103.osdi"
assert "ngspice-47" in subprocess.check_output([ng, "--version"], text=True)
fc, stop, samples = 100e6, 10e-6, 128
dt = 2 / fc
# All four corners are intentionally off the uniform slow-time mesh.
knots = [(1.11e-6, 0), (3.11e-6, 1), (3.61e-6, 1), (5.61e-6, 0)]


def envelope(work, options):
    args = [zams, "rf", "--engine", "envlp", "--netlist", "pa.sp", "--osdi", osdi,
            "--pin-dbm", "-15", "--pwl", "@gain.csv", "--dtau", str(dt), *options]
    def run(n):
        return subprocess.run([*args, "--threads", str(n)], cwd=work, check=True,
                              capture_output=True)
    serial, parallel = run(1), run(20)
    assert serial.stdout == parallel.stdout and serial.stderr == parallel.stderr
    counts = re.search(rb"outer_steps=(\d+) rejected_steps=(\d+) hb_linear_solves=(\d+)",
                       serial.stderr)
    steps, retries, solves = map(int, counts.groups())
    print(f"{options[0]}: {steps} steps, {retries} rejected, {solves} HB linear solves", flush=True)
    rows = list(csv.DictReader(serial.stdout.decode().splitlines()))
    times = [float(r["time_s"]) for r in rows if r["harmonic"] == "0"]
    assert len(times) == steps + 1 and times[0] == 0 and times[-1] == stop
    assert all(a < b for a, b in zip(times, times[1:]))
    spectra = [[complex(float(r["real"]), float(r["imag"]))
                for r in rows if int(r["harmonic"]) == h] for h in range(3)]
    assert all(len(z) == len(times) for z in spectra)
    return steps, solves, times, spectra


with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    stage = pa(model)
    (work / "pa.sp").write_text(stage + "P1 gate 0 port=1 dc=0.65\nP2 drain 0 port=2 dc=1.2\n.hb 100meg 13\n.end\n")
    (work / "gain.csv").write_text("".join(f"{t},{v}\n" for t, v in knots))
    n = round(stop / dt)
    u, us, uniform, uz = envelope(work, ["--points", str(n + 1)])
    a, ads, times, az = envelope(work, ["--adaptive", "--stop", str(stop), "--max-step", "100n"])
    assert u == n and 2 * a <= u
    assert 0 < 2 * ads <= us, (ads, us)
    assert all(t in times for t, _ in knots)

    # Independent physical voltage drive, series source and shunt load.
    peak_v = math.sqrt(8 * 50 * 1e-3 * 10**(-15 / 10))
    pwl = " ".join(f"{t} {v}" for t, v in [(0, 0), *knots])
    ref = f"""Venv env 0 PWL({pwl})
Bdrive drive 0 v=0.65+{peak_v}*v(env)*sin({math.tau*fc}*time)
Rdrive drive gate 50
Rload rail drain 50
"""
    step = 1 / (fc * samples)
    data = transient(work, ng, stage + ref, f"pre_osdi {osdi}", "drain", step, stop + 3/fc)
    for h in range(3):
        carrier = [cmath.exp(-1j*math.tau*h*j/samples) for j in range(samples)]
        def demod(t):
            # Shift the low-pass window to the actual slow time while keeping
            # the carrier phase fixed at the transient time origin.
            center = t / step
            total = 0j
            for j in range(math.ceil(center-2*samples), math.ceil(center+2*samples)):
                tj, v = data[max(0, j)]  # stationary DC prehistory
                assert abs(tj - max(0, j)*step) < 1e-5*step
                total += weight((j-center)/samples) * carrier[j % samples] * v
            return total * (2 if h else 1) / samples
        reference = [demod(t) for t in uniform]
        accuracy("uniform PSP103", h, uz[h], reference)
        # Also exercise intervals between accepted points, including the idle tail.
        def interpolate(t):
            i = min(bisect_right(times, t) - 1, len(times) - 2)
            f = (t-times[i]) / (times[i+1]-times[i])
            return az[h][i] + f*(az[h][i+1]-az[h][i])
        accuracy("adaptive PSP103", h, az[h] + [interpolate(t) for t in uniform],
                 [demod(t) for t in times] + reference)
