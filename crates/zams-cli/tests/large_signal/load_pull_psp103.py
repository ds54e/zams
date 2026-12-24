"""Independent SG13G2 transient oracle. The physical series RLC tuner blocks DC."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

zams, bundle = map(Path, sys.argv[1:])
ngspice = bundle / "local/bin/ngspice"
assert "ngspice-47" in subprocess.check_output([ngspice, "--version"], text=True)
model = bundle / "oracle/models/ihp_sg13g2_lv_flat_tt.mod"
osdi = bundle / "osdi/psp103.osdi"
f0, k, samples = 100e6, 11, 512
rs, z0, pavail, vbias = 50, 50, 1e-4, 0.6
peak = math.sqrt(8 * rs * pavail)
stage = f"""SG13G2 TT common-source PA with mismatched input and resistive drain feed
.include "{model}"
.options temp=27 reltol=1e-9 abstol=1e-15 vntol=1e-10
Vdd rail 0 1.2
Rd rail drain 100
Vbias bias 0 {vbias}
Rin gate bias 175
N1 drain gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=350 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2
"""

with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)
    (path / "hb.sp").write_text(stage + f"P1 gate 0 port=1 dc={vbias}\nP2 drain 0 port=2\n.hb {f0} {k}\n.end\n")
    for g in [0, 0.4, -0.4, 0.4j, -0.4j]:
        zl = z0 * (1 + g) / (1 - g)
        xc = abs(zl.imag) + 10
        xl = xc + zl.imag
        loads = []
        for h in range(2, k + 1):
            zh = complex(zl.real, h * xl - xc / h)
            gh = (zh - z0) / (zh + z0)
            loads.append(f"{h}:{gh.real},{gh.imag}")
        args = [zams, "rf", "--engine", "hb", "--netlist", "hb.sp", "--osdi", osdi,
                "--load-pull", f"{g.real},{g.imag}", "--harmonic-loads", ";".join(loads),
                "--pin-dbm", "-10", "--threads"]
        # Discrete reflections alone cannot establish Floquet stability.
        unknown = subprocess.run([*args, "1"], capture_output=True, text=True, cwd=tmp)
        assert unknown.returncode == 5 and not unknown.stdout, unknown
        assert "StabilityUndecidable" in unknown.stderr, unknown

        # Give HB the broadband series reactances explicitly. The remaining
        # load at port 2 is real and constant at every harmonic.
        gamma = (zl.real - z0) / (zl.real + z0)
        flat = ";".join(f"{h}:{gamma},0" for h in range(2, k + 1))
        (path / "tuned.sp").write_text(stage + f"""P1 gate 0 port=1 dc={vbias}
Lt drain a {xl / (math.tau * f0)}
Ct a b {1 / (math.tau * f0 * xc)}
Rb b 0 1e12
P2 b 0 port=2
.hb {f0} {k}
.end
""")
        args = [zams, "rf", "--engine", "hb", "--netlist", "tuned.sp", "--osdi", osdi,
                "--load-pull", f"{gamma},0", "--harmonic-loads", flat,
                "--pin-dbm", "-10", "--threads"]
        serial = subprocess.check_output([*args, "1"], text=True, cwd=tmp)
        assert serial == subprocess.check_output([*args, "20"], text=True, cwd=tmp)
        row, = csv.DictReader(serial.splitlines())
        dt = 1 / (f0 * samples)
        (path / "ref.sp").write_text(stage + f"""Vsrc src 0 SIN({vbias} {peak} {f0})
Rs src gate {rs}
Lt drain a {xl / (math.tau * f0)}
Ct a b {1 / (math.tau * f0 * xc)}
Rt b 0 {zl.real}
.control
pre_osdi {osdi}
set numdgt=17
set wr_singlescale
tran {dt} {20 / f0} 0 {dt}
linearize v(drain) v(b) v(gate) i(vsrc) i(vdd) i(vbias)
wrdata samples.dat v(drain) v(b) v(gate) i(vsrc) i(vdd) i(vbias)
quit
.endc
.end
""")
        subprocess.run([ngspice, "-b", "ref.sp"], cwd=tmp, check=True, stdout=subprocess.DEVNULL)
        records = (path / "samples.dat").read_text().splitlines()[19*samples:20*samples]
        assert len(records) == samples
        t, drain, resistor, gate, isrc, idd, ibias = zip(*(map(float, line.split()) for line in records))
        def fundamental(signal):
            return sum(v * cmath.exp(-1j * math.tau * f0 * time)
                       for time, v in zip(t, signal)) / samples
        pout = 2 * (fundamental(drain) * fundamental(resistor).conjugate()).real / zl.real
        pin = -2 * (fundamental(gate) * fundamental(isrc).conjugate()).real
        pdc = -(1.2 * sum(idd) + vbias * (sum(isrc) + sum(ibias))) / samples
        assert pdc > 0 and pout > pin > 0, (pout, pin, pdc, row)
        error_db = 10 * math.log10(float(row["p_out_w"]) / pout)
        errors_pp = [float(row[key]) - 100 * (pout - reference) / pdc
                     for key, reference in [("pae_delivered", pin), ("pae_available", pavail)]]
        print(f"Gamma={g}: Pout error {error_db:.6f} dB, PAE errors {errors_pp} pp", flush=True)
        assert abs(error_db) <= 0.1 and max(map(abs, errors_pp)) <= 1
        for key, reference in [("p_in_w", pin), ("p_dc_w", pdc), ("p_avail_w", pavail)]:
            assert abs(float(row[key]) / reference - 1) < 0.002, (key, row[key], reference)
