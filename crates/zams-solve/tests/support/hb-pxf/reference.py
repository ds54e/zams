"""Regenerate the signed-input PSP103 transfer table using ngspice-47."""
import cmath
import math
import os
from pathlib import Path
import subprocess
import tempfile

here = Path(__file__).resolve().parent
bundle = Path(os.environ["ZAMS_OSDI_DIR"]).resolve()
ngspice = bundle / "local/bin/ngspice"
assert "ngspice-47" in subprocess.check_output([ngspice, "--version"], text=True)
deck = (here / "psp103.sp").read_text().replace(".include oracle/", f".include {bundle}/oracle/")
f0, fout = 16e6, 20e6


def coefficient(work, fin, amplitude, samples):
    # A real cosine has coefficient amplitude/2 at either signed input.
    # 2*fout/f0 is nonintegral, so the conjugate input cannot mix to fout.
    dt = 1 / (samples * f0)
    drive = f"SIN(0 {amplitude} {abs(fin)} 0 0 90)"
    circuit = deck.replace("Vprobe gate lo DC 0", f"Vprobe gate lo {drive}")
    path = work / "out.dat"
    path.unlink(missing_ok=True)
    (work / "oracle.sp").write_text(circuit + f"""
.control
pre_osdi {bundle}/osdi/psp103.osdi
set numdgt=17
set wr_singlescale
tran {dt} {12 / f0} 0 {dt}
linearize v(out)
wrdata out.dat v(out)
quit
.endc
.end
""")
    run = subprocess.run([ngspice, "-b", "oracle.sp"], cwd=work, capture_output=True, text=True)
    if run.returncode or not path.exists():
        raise RuntimeError(run.stdout + run.stderr)
    rows = path.read_text().splitlines()[8 * samples:12 * samples]
    assert len(rows) == 4 * samples
    total = 0j
    for i, row in enumerate(rows, start=8 * samples):
        t, v = map(float, row.split())
        assert abs(t - i * dt) < dt * 1e-6
        total += v * cmath.exp(-2j * math.pi * fout * t)
    return total / len(rows)


def transfer(work, fin, amplitude, samples):
    plus, minus = (coefficient(work, fin, a, samples) for a in (amplitude, -amplitude))
    return (plus - minus) / amplitude


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        lines = ["# input_sideband Re(Vout/Vprobe) Im(Vout/Vprobe)"]
        for l in range(-2, 3):
            fin = fout + l * f0
            coarse = transfer(Path(tmp), fin, 2e-4, 2048)
            fine = transfer(Path(tmp), fin, 1e-4, 4096)
            assert abs(coarse / fine - 1) < 0.001, (l, coarse, fine)
            lines.append(f"{l} {fine.real:.16e} {fine.imag:.16e}")
        (here / "ngspice47.tsv").write_text("\n".join(lines) + "\n")
