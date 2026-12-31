"""Signed complex mismatch against closed form, AC trials, and re-biased ngspice-47."""
from contextlib import ExitStack
import csv
import io
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report
import tempfile

cli = Path(sys.argv[1]).resolve()
dut = Path("dut.scs")


def run(*args):
    p = run_report(args, text=True, capture_output=True)
    assert p.returncode == 0, (args, p.stdout[-2000:], p.stderr[-2000:])
    return p.stdout


def both(cmd, *args, deck=dut):
    args = (cli, *(("mismatch", cmd[:-5]) if cmd.endswith("match") else (cmd,)), "--netlist", deck, *args)
    one = run(*args, "--threads", "1")
    assert one == run(*args, "--threads", "20"), cmd
    return one


def report(*args, deck=dut):
    data = json.loads(both("acmatch", "--json", *args, deck=deck))
    return [dict(zip(data["columns"], row, strict=True)) for row in data["rows"]]


def near(actual, expected, tol):
    assert math.isclose(actual, expected, rel_tol=tol, abs_tol=1e-15), (actual, expected)


def check(rows, y, slopes, tol, rho=0., phase_abs_tol=0.):
    assert [r["draw"] for r in rows] == sorted(slopes)
    def variance(a):
        return sum(v*v for v in a) + (2*rho*a[0]*a[1] if rho else 0.)
    a, b = [[getattr(v, axis) for v in slopes.values()] for axis in ("real", "imag")]
    xx, yy = variance(a), variance(b)
    xy = sum(x*y for x, y in zip(a, b)) + (rho*(a[0]*b[1]+a[1]*b[0]) if rho else 0.)
    polar = [v/y for v in slopes.values()]
    radial = math.sqrt(variance([s.real for s in polar]))
    tangent = math.sqrt(variance([s.imag for s in polar]))
    for r in rows:
        s = slopes[r["draw"]]
        for field, expected in [
            ("nominal_real", y.real), ("nominal_imag", y.imag),
            ("sensitivity_real", s.real), ("sensitivity_imag", s.imag),
            ("cov_rr", xx), ("cov_ri", xy), ("cov_ir", xy), ("cov_ii", yy),
            ("rms", math.sqrt(xx + yy)), ("sigma_mag", radial*abs(y)),
            ("sigma_db", radial*20/math.log(10)), ("sigma_phase_deg", math.degrees(tangent)),
        ]:
            if field == "sigma_phase_deg" and phase_abs_tol:
                assert abs(r[field] - expected) < phase_abs_tol, (r[field], expected)
            else:
                near(r[field], expected, tol)


def mc(n, row, *args):
    trials = list(csv.DictReader(io.StringIO(both("mc", "--analysis", "ac", "--variation",
        "mismatch", "--probe", "v(out)", "--runs", str(n), "--seed", "8732", *args))))
    assert len(trials) == n and all(t["status"] == "ok" for t in trials)
    sample = [float(t["v(out)"]) for t in trials]
    sigma = row["sigma_mag"]
    assert abs(statistics.mean(sample) - math.hypot(row["nominal_real"], row["nominal_imag"])) < 5*sigma/math.sqrt(n)
    near(statistics.stdev(sample), sigma, 4/math.sqrt(2*(n-1)))
    print(f'{n} AC trials: observed {statistics.stdev(sample):.7g}, predicted {sigma:.7g}')


def analytic(example):
    dut.write_text(example.read_text())
    rows = report()
    assert [r["frequency_hz"] for r in rows] == [100]*2 + [1000]*2 + [10000]*2
    for i in range(0, len(rows), 2):
        w = rows[i]["frequency_hz"] / 1000
        y = 1 / (1+1j*w)
        check(rows[i:i+2], y, {"mismatch.phase": 1j*math.radians(.5)*y,
            "mismatch.r": -.01j*w*y*y}, 1e-9, rho=.5)
    assert rows[2:4] == report("--probe", "v(out)", "--start", "1000", "--param-seed", "57")
    mc(2048, rows[2])
    spread = "spread (out 0) acmatch values=[100 pole 10k]"
    dut.write_text(example.read_text().replace(spread, """corners sweep param=pole values=[1000 2000] {
gain acmatch output=V(out,0) freq=pole
}"""))
    assert [(r["pole"], r["frequency_hz"]) for r in report()] == [(1000,1000)]*2 + [(2000,2000)]*2
    dut.write_text(example.read_text().replace(spread, "gain out acmatch freq=r"))
    bad = subprocess.run([cli, "mismatch", "ac", "--netlist", dut], capture_output=True, text=True)
    assert bad.returncode and not bad.stdout and "draw changes AC frequency grid" in bad.stderr
    # One shared AC magnitude, one independent quadrature draw at a transfer null.
    dut.write_text("""simulator lang=spectre
diff (a b) acmatch freq=1k
simulator lang=spice
.param m=agauss(1,.1,1) q=agauss(0,2,1)
V1 a 0 AC {m} {q}
V2 b 0 AC {m}
.end
""")
    common, quadrature = report()
    assert common["draw"] == "m.[0]" and quadrature["draw"] == "q.[0]"
    assert common["sensitivity_real"] == common["sensitivity_imag"] == 0
    near(quadrature["sensitivity_imag"], math.radians(2), 1e-12)
    for row in (common, quadrature):
        assert row["nominal_real"] == row["nominal_imag"] == row["cov_rr"] == row["cov_ri"] == row["cov_ir"] == 0
        near(row["cov_ii"], math.radians(2)**2, 1e-12)
        near(row["rms"], math.radians(2), 1e-12)
        assert all(row[k] is None for k in ("sigma_mag", "sigma_db", "sigma_phase_deg"))
    for row in csv.DictReader(io.StringIO(both("acmatch"))):
        assert all(row[k] == "" for k in ("sigma_mag", "sigma_db", "sigma_phase_deg"))
    dut.write_text(dut.read_text().replace(" q=agauss(0,2,1)", "").replace("{q}", "0"))
    common, = report()
    assert all(common[k] == 0 for k in ("rms", "cov_rr", "cov_ri", "cov_ir", "cov_ii"))
    # A bare SPICE .ac sweep and CLI current readout. At a fixed voltage,
    # I(Vin) = -j omega C and the same linear law applies to its draw.
    spice = Path("cap.sp")
    spice.write_text("capacitor current\n.param c=agauss(1e-6,1e-8,1)\n"
                     "Vin p 0 AC 1\nC1 p 0 {c}\n.ac lin 2 1000 2000\n.end\n")
    cap_rows = report("--probe", "i(vin)", deck=spice)
    assert [row["frequency_hz"] for row in cap_rows] == [1000, 2000]
    for row in cap_rows:
        omega = math.tau * row["frequency_hz"]
        check([row], -1j*omega*1e-6, {"c.[0]": -1j*omega*1e-8}, 1e-9)


def foundry(bundle, bsim):
    ng = bundle / "local/bin" / ("ngspice.exe" if os.name == "nt" else "ngspice")
    assert "ngspice-47" in run(ng, "--version")
    hz = 2e8
    def ac(body, lib):
        # A fresh process reads the perturbed model and computes its own bias.
        path = Path("ng.dat")
        path.unlink(missing_ok=True)
        preload = f"pre_osdi {lib}\n" if lib else ""
        Path("ng.sp").write_text("frozen common source\n" + body + f"""
.control
{preload}set numdgt=17
ac lin 1 {hz} {hz}
wrdata ng.dat v(out)
quit
.endc
.end
""")
        run(ng, "-b", "ng.sp")
        freq, re, im = map(float, path.read_text().split())
        assert freq == hz
        return complex(re, im)

    def certify(body, lib, oracle, sites, trials=0, phase_abs_tol=0.):
        dut.write_text("simulator lang=spectre\nspread out acmatch freq=200M\n"
                       + "simulator lang=spice\n" + body + ".ac lin 1 200meg 200meg\n.end\n")
        rows = report("--osdi", lib)
        nominal = oracle(None, 0.)
        for h in (.02, .01):
            slopes = {site: (oracle(site, h) - oracle(site, -h))/(2*h) for site in sites}
            assert all(abs(s.real) > 1e-7 and abs(s.imag) > 1e-7 for s in slopes.values()), slopes
            check(rows, nominal, slopes, .003, phase_abs_tol=phase_abs_tol)
        if trials:
            mc(trials, rows[0], "--osdi", lib)
        print(f'{lib.name}: {len(sites)} signed complex slopes, ngspice at +/-0.02 and +/-0.01 sigma')

    amp = """Vdd dd 0 1.2
Vgate gate 0 DC .8 AC 1
Rload dd out 2k
Cload out 0 0.5p
.options temp=27 tnom=27 reltol=1e-10
"""
    models = bundle / "ihp_sg13g2/models"
    psp = bundle / "osdi/psp103.osdi"
    wrapper = "sg13g2_moslv_mod_mismatch.lib"
    sg = f".lib '{models}/cornerMOSlv.lib' mos_tt_mismatch\n" + amp + "Xn out gate 0 0 sg13_lv_nmos w=2u l=.34u mm_ok=1\n"
    shutil.copytree(models, "sg-models")
    original = (models / wrapper).read_text()
    sites = {f"xn.nsg13_lv_nmos.{p}.[0]": p for p in ("w", "l", "delvto", "factuo")}
    def sg_ac(selected, z):
        text = original
        functions = []
        for site, p in sites.items():
            token = f"{p}='agauss("
            assert token in text
            text = text.replace(token, f"{p}='frozen_{p}(")
            functions.append(f".func frozen_{p}(n,d,s) {{n+(s>0 ? d*({z if site == selected else 0})/s : 0)}}")
        Path("sg-models", wrapper).write_text(text)
        return ac("\n".join(functions) + "\n" + sg.replace(str(models), "sg-models"), psp)
    certify(sg, psp, sg_ac, sites, trials=512)

    pdk = bundle / "pdk_models/sky130-models"
    folder = pdk / "cells/nfet_01v8"
    cell = "sky130_fd_pr__nfet_01v8"
    corner, wrapper = (f"{cell}__tt.{suffix}.spice" for suffix in ("corner", "pm3"))
    param = f"{cell}__vth0_slope_spectre"
    sky = f""".options scale=1u
.include "{pdk}/models/parameters/lod.spice"
.include "{folder}/{cell}__mismatch.corner.spice"
.include "{folder}/{corner}"
{amp}Xn out gate 0 0 {cell} l=.15 w=1.26
"""
    shutil.copy(folder / corner, corner)
    original = (folder / wrapper).read_text()
    token = f".param {param} = 0.0"
    assert original.count(token) == 1
    def sky_ac(site, z):
        Path(wrapper).write_text(original.replace(token, f".param {param} = {.1*z}"))
        return ac(sky.replace(str(folder / corner), corner), None)
    binding = f".param z=agauss(0,.1,1) {param}={{z}}\n"
    # At .8 V the slope is nearly radial. Use absolute tolerance for phase.
    certify(sky + binding, bsim, sky_ac, ["z.[0]"], phase_abs_tol=.0004)
    sky = sky.replace("DC .8 AC", "DC 1.2 AC")
    certify(sky + binding, bsim, sky_ac, ["z.[0]"], trials=512)


if len(sys.argv) == 3:
    example = Path(sys.argv[2]).resolve()
    with tempfile.TemporaryDirectory() as work, ExitStack() as cleanup:
        cleanup.callback(os.chdir, Path.cwd())
        os.chdir(work)
        analytic(example)
else:
    foundry(Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve())
