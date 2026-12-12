"""Check the SG13G2 PA adjoint with independently perturbed HB spectra."""
import cmath
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

zams, bundle = map(Path, sys.argv[1:])
drive_peak = 0.1
nominal = {"n1.w": 0.5e-6, "n1.l": 0.13e-6,
           "dload.cjo": 4e-12, "dload.vj": 0.8, "dload.m": 0.45}


def run(path, parameters, workers, *flags):
    path.write_text(f"""SG13G2 TT common-source PA with reverse-biased varactor load
.include "{bundle}/oracle/models/ihp_sg13g2_lv_flat_tt.mod"
pre_osdi {bundle}/osdi/psp103.osdi
.option temp=27 reltol=1e-9 abstol=1e-15 vntol=1e-11
Vdd rail 0 1.2
Vin gate 0 SIN(0.55 {drive_peak} 16meg)
Rd rail out 3k
N1 out gate 0 0 sg13g2_lv_nmos_psp w={parameters["n1.w"]} l={parameters["n1.l"]} nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2
Dload 0 out varactor
.model varactor D(IS=1e-16 CJO={parameters["dload.cjo"]} VJ={parameters["dload.vj"]} M={parameters["dload.m"]})
.hb 16meg 31
.end
""")
    return subprocess.check_output([zams, "hb", "--netlist", path,
                                    "--threads", str(workers), *flags])


def rows(output):
    return csv.DictReader(io.StringIO(output.decode()))


def spectrum(path, parameter, value):
    report = run(path, nominal | {parameter: value}, 1, "--probe", "v(out)", "--spectrum")
    bands = {int(r["harmonic"]): r for r in rows(report)}
    peaks = [float(bands[h]["amplitude"]) for h in (1, 2, 3)]
    phases = [float(bands[h]["phase_deg"]) for h in (1, 2, 3)]
    # Positive-frequency Fourier coefficients are one half of the peak phasor.
    coeffs = [cmath.rect(a / 2, math.radians(p)) for a, p in zip(peaks, phases)]
    levels = [20 * math.log10(a / ref) for a, ref in zip(peaks, [drive_peak, peaks[0], peaks[0]])]
    return coeffs, phases, levels


with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / "pa.sp"
    args = ["--sens", "v(out)", "--sens-harmonics", "1,2,3"]
    report = run(path, nominal, 1, *args)
    assert run(path, nominal, 20, *args) == report
    values = {(r["parameter"], int(r["harmonic"])): r for r in rows(report)}
    for name, value in nominal.items():
        lo, hi = (value * (1 + delta) for delta in (-2e-5, 2e-5))
        lower, upper = spectrum(path, name, lo), spectrum(path, name, hi)
        fundamental_db = float(values[name, 1]["derivative_db"])
        for i, metric in enumerate(("Gain", "HD2", "HD3")):
            row = values[name, i + 1]
            assert float(row["value"]) == value
            derivatives = [
                complex(float(row["derivative_real"]), float(row["derivative_imag"])),
                float(row["derivative_phase_deg"]),
                float(row["derivative_db"]) - (fundamental_db if i else 0),
            ]
            for component, adj, high, low in zip(("complex", "phase", "dB"), derivatives, upper, lower):
                delta = high[i] - low[i]
                if component == "phase":
                    delta = math.remainder(delta, 360)
                fd = delta / (hi - lo)
                relative = abs((adj - fd) / fd)
                assert relative < 1e-6, (name, metric, component, adj, fd, relative)
                if component == "dB":
                    print(f"{name} {metric} relative error {relative:.3e}")
