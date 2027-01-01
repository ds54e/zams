"""Correlated harmonic projections, sampled HB, and independent ngspice-47 transients."""
import cmath
import csv
import io
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report
import tempfile

cli, bundle = (Path(arg).resolve() for arg in sys.argv[1:])
example = Path(__file__).resolve().parents[2] / "examples/hbmatch.scs"


def both(deck, *args, command="hbmatch", error=None, code=0):
    def run(n):
        p = run_report([cli, *(("mismatch", command[:-5]) if command.endswith("match") else (command,)), "--netlist", deck, "--threads", str(n), *args],
                           capture_output=True)
        if error:
            assert p.returncode and not p.stdout and error in p.stderr.decode(), p
        else:
            assert p.returncode == code, p.stderr.decode()
        return p.stdout
    one = run(1)
    assert one == run(20), (command, args)
    return one.decode()


def rows(*args, **kwargs):
    data = json.loads(both(*args, "--json", **kwargs))
    return [dict(zip(data["columns"], row, strict=True)) for row in data["rows"]]


def near(x, y, tol=1e-9):
    assert abs(x-y) <= tol * abs(y) + 1e-15, (x, y)


def analytic(tmp):
    dc, _, amp, phase, null, _ = rows(example)
    assert dc["nominal_real"] == 1 and dc["harmonic"] == 0
    assert amp["frequency_hz"] == 1e6 and amp["nominal_real"] == 1
    assert [amp["draw"], phase["draw"]] == ["mismatch.amp", "mismatch.phi"]
    rad = math.radians(1)
    near(amp["sensitivity_real"], .1)
    near(phase["sensitivity_imag"], rad)
    near(amp["cov_rr"], .01)
    near(amp["cov_ii"], rad**2)
    near(amp["cov_ri"], .05*rad)
    assert amp["cov_ir"] == amp["cov_ri"]
    near(amp["rms"], math.hypot(.1, rad))
    near(amp["sigma_mag"], .1)
    near(amp["sigma_phase_deg"], 1)
    near(amp["sigma_db"], 2/math.log(10))
    assert null["harmonic"] == 2 and null["nominal_real"] == null["rms"] == 0
    absent = ["sigma_mag", "sigma_db", "sigma_phase_deg", "hd_dbc", "sigma_dbc"]
    for r in [dc, null]:
        assert all(r[k] is None for k in absent)
    for r in csv.DictReader(io.StringIO(both(example))):
        if r["harmonic"] != "1":
            assert all(r[k] == "" for k in absent)
    args = ("--probe", "i(drive)", "--sens-harmonics", "1")
    current = rows(example, *args)
    near(current[0]["sensitivity_real"], -1e-4)
    deck = tmp / "test.scs"
    base = example.read_text().split("carrier hb")[0]
    card = "spread hbmatch oprobe=drive porti=1 fund=freq harmonics=5"
    deck.write_text(base + card)
    assert rows(deck) == current
    swept = card.replace("fund=freq harmonics=5", "fundfreqs=[freq] maxharms=[5]")
    deck.write_text(base + "corners sweep param=freq values=[1M 2M] {\n" + swept + "\n}\n")
    assert [(r["freq"], r["frequency_hz"]) for r in rows(deck)] == [(1e6, 1e6)]*2 + [(2e6, 2e6)]*2
    deck.write_text(base + card + "\n" + card)
    both(deck, error="single top-level hbmatch")
    deck.write_text(base + card.replace("fund=freq", "fund=amp"))
    both(deck, error="draw changes HB frequency grid")
    both(example, "--harmonic", "6", error="--harmonics 6")
    both(example, "--analysis", "hb", "--runs", "1", "--probe", "v(in)",
         "--harmonic", "1,1", command="mc", error="distinct HB harmonics")
    deck = tmp / "diff.sp"
    body = """Shared offset and drive
.param z=agauss(0,1,1)
V1 a 0 SIN({1+z} {2+z} 1k)
V2 b 0 SIN({2+z} {1+z} 1k)
.end
"""
    deck.write_text(body)
    args = ("--probe", "v(a,b)", "--fund", "1k", "--harmonics", "3")
    a, b, c = rows(deck, *args, "--h", ".125", "--harmonic", "1,0,1")
    assert a == c and a["nominal_imag"] == -.5
    assert b["nominal_real"] == -1 and b["rms"] == 0
    assert a["rms"] == 0
    deck.write_text(body.replace("+z", ""))
    unused, = rows(deck, *args)
    assert unused["nominal_imag"] == -.5 and unused["sigma_db"] == unused["rms"] == 0
    trials = rows(deck, *args, "--analysis", "hb", "--runs", "3", "--harmonic", "1,2", command="mc", code=5)
    assert all(t["status"] == "unresolved" and t["h1_imag"] == -.5 and t["h2_hd_dbc"] is None
               for t in trials)


def foundry(tmp):
    model = bundle / "oracle/models/ihp_sg13g2_lv_flat_tt.mod"
    lib = bundle / "osdi/psp103.osdi"
    if not (lib.is_file() and model.is_file()):
        print("SG13G2 bundle unavailable")
        return
    ng = bundle / "local/bin" / ("ngspice.exe" if os.name == "nt" else "ngspice")
    assert b"ngspice-47" in subprocess.check_output([ng, "--version"])
    body = f"""SG13G2 common source
.include "{model}"
.option temp=27 tnom=27 reltol=1e-9 abstol=1e-15 vntol=1e-11
Vdd rail 0 1.2
Vin gate 0 SIN(0.55 0.1 16meg)
Rd rail out 3k
C1 out 0 0.5p
N1 out gate 0 0 sg13g2_lv_nmos_psp w=WIDTH l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2
"""
    deck = tmp / "amp.sp"
    deck.write_text(body.replace("WIDTH", "{agauss(0.5u,2n,1)}") + ".hb 16meg 31\n.end\n")
    args = ("--probe", "v(out)", "--osdi", lib)
    readout = ("--harmonic", "0,1,2,3")
    predicted = rows(deck, *args, *readout)
    assert [p["harmonic"] for p in predicted] == list(range(4))
    assert rows(deck, *args, "--harmonic", "3") == predicted[3:]
    n = 256
    trials = rows(deck, *args, *readout, "--analysis", "hb", "--runs", str(n),
                  "--seed", "8732", command="mc")
    assert [t["run"] for t in trials if t["status"] == "ok"] == list(range(n))

    def transient(z):
        # Discard three settling periods. DFT the fourth, excluding the repeated endpoint.
        deck.write_text(body.replace("WIDTH", str(0.5e-6 + z*2e-9)) + f"""
.control
pre_osdi {lib}
set numdgt=16
tran 15.2587890625p 250n 187.5n 15.2587890625p
linearize v(out)
wrdata wave.dat v(out)
quit
.endc
.end
""")
        path = tmp / "wave.dat"
        path.unlink(missing_ok=True)
        subprocess.run([ng, "-b", deck], cwd=tmp, check=True, stdout=subprocess.PIPE)
        wave = [float(line.split()[1]) for line in path.read_text().splitlines()]
        assert len(wave) == 4097
        return [sum(v*cmath.exp(-1j*math.tau*h*i/4096) for i, v in enumerate(wave[:-1]))/4096
                for h in range(4)]

    lo, center, hi = map(transient, [-.5, 0., .5])
    for h, r in enumerate(predicted):
        near(complex(r["nominal_real"], r["nominal_imag"]), center[h], 1e-5)
        slope = complex(r["sensitivity_real"], r["sensitivity_imag"])
        near(slope, hi[h]-lo[h], 1e-4)
        if h >= 2:
            def hd(y):
                return 20*math.log10(abs(y[h]/y[1]))
            near(r["hd_dbc"], hd(center), 1e-5)
            near(r["sigma_dbc"], abs(hd(hi)-hd(lo)), 1e-3)
        for key, sigma in [("real", "sigma_re"), ("imag", "sigma_im"),
                           ("mag", "sigma_mag"), ("hd_dbc", "sigma_dbc")]:
            if r[sigma] is not None:
                observed = statistics.stdev(t[f"h{h}_{key}"] for t in trials)
                near(observed, r[sigma], 4/math.sqrt(2*(n-1)))
                print(f"SG13G2 H{h} {key}: {n} trials {observed:.7g}, predicted {r[sigma]:.7g}")


with tempfile.TemporaryDirectory() as work:
    analytic(Path(work))
    foundry(Path(work))
