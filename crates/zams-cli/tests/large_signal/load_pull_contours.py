"""Closed-form power contours at differential DUT ports and harmonic terminations."""
import cmath
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report
import tempfile

zams = sys.argv[1]
z0 = 50


def sweep(path, points, *args):
    values = ";".join(f"{g.real:.17g},{g.imag:.17g}" for g in points)
    cmd = [zams, "rf", "--netlist", path, "--engine", "hb", "--load-pull", values, *args, "--threads"]
    raw = subprocess.check_output([*cmd, "1"], text=True)
    assert raw == subprocess.check_output([*cmd, "20"], text=True)
    rows = list(csv.DictReader(raw.splitlines()))
    assert [complex(float(r["gamma_re"]), float(r["gamma_im"])) for r in rows] == points
    return rows


def close(row, key, expected, scale=1):
    assert abs(float(row[key]) - expected) < 1e-10 * scale, (key, row, expected)


def thevenin(path):
    f0, rs, rin, zs, pavail = 1e6, 50, 125, 80+40j, 1e-3
    path.write_text(f"""Thevenin output with two floating reference planes
P1 inp inn port=1 z0={rs}
Rin inp inn {rin}
RinCM inn 0 15
Ebuf src 0 inp inn 4
Rseries src mid 70
Lseries mid hot {zs.imag / (math.tau * f0)}
Rreturn ret 0 10
P2 hot ret port=2 z0={z0}
.hb {f0} 1
.end
""")
    vin = math.sqrt(8 * rs * pavail) * rin / (rs + rin)
    pmax = (4 * vin)**2 / (8 * zs.real)
    gs = (zs - z0) / (zs + z0)
    t = 1 - abs(gs)**2
    # Constant power circles shrink to a point at the conjugate match.
    points, ratios = [], []
    for ratio in [1, 0.9, 0.5, 0.1]:
        d = t + ratio * abs(gs)**2
        center = gs.conjugate() * ratio / d
        radius = t * math.sqrt(1 - ratio) / d
        for i in range(1 if ratio == 1 else 8):
            points.append(center + radius * cmath.exp(1j * math.tau * i / 8))
            ratios.append(ratio)
    points.extend([1, -1, 1j, -1j])
    ratios.extend([0]*4)
    for row, ratio in zip(sweep(path, points), ratios):
        close(row, "p_out_w", pmax * ratio, pmax)
        close(row, "p_avail_w", pavail, pavail)
        close(row, "p_in_w", vin**2 / (2 * rin), pavail)
        close(row, "p_dc_w", 0)
        assert row["pae_delivered"] == row["pae_available"] == ""


def class_f(path):
    path.write_text("""Polynomial Norton PA, with rail current sensing mean-square output voltage
P1 in 0 port=1 z0=50 dc=0.4
Rin in 0 150
Bdrive u 0 V=v(in)-0.3
Bpa 0 out I=0.05*(v(u)*v(u)+v(u)*v(u)*v(u))
Rout out 0 80
P2 out 0 port=2 z0=50
Vrail rail 0 1.1
Bdraw rail 0 I=0.01+0.015*v(out)*v(out)
Iaux 0 aux dc 2m
Raux aux 0 75
.hb 1meg 7
.end
""")
    pavail = 1e-3
    a = math.sqrt(8 * 50 * pavail) * 150 / 200
    pin = a*a / (2*150)
    dc = 80 * 0.05 * a*a / 2
    ipeak = [0.05 * 3*a**3/4, 0.05 * a*a/2, 0.05 * a**3/4]
    points = [0, 0.4, -0.4, 0.4j, -0.4j, 0.25-0.5j, -1, 1]
    # The second and third harmonics affect rail power through Parseval's
    # identity. Omitting their termination from the solve changes measured PAE.
    for second, third, args in [(0, 0, []), (-1, 1, ["--harmonic-loads", "2:-1;3:1"])]:
        for row, g in zip(sweep(path, points, *args), points):
            mean_square = dc**2
            for h, gh in enumerate([g, second, third]):
                den = (1 + gh) * z0 / 80 + (1 - gh)
                v = ipeak[h] * (1 + gh) * z0 / den
                mean_square += abs(v)**2 / 2
                if h == 0:
                    i = ipeak[h] * (1 - gh) / den
                    pout = (v * i.conjugate()).real / 2
            pdc = 1.1 * (0.01 + 0.015*mean_square) + 0.4**2 / 200 + 0.002**2 * 75
            close(row, "p_out_w", pout, pavail)
            close(row, "p_in_w", pin, pavail)
            close(row, "p_dc_w", pdc, pdc)
            close(row, "pae_delivered", 100 * (pout - pin) / pdc)
            close(row, "pae_available", 100 * (pout - pavail) / pdc)


def zero_current_reference():
    # Vcm sets the floating output reference, with no DC return path.
    path = Path(__file__).parents[1] / "sp" / "cubic.sp"
    for dbm in [20, -60]:
        args = ["--f1", "1meg", "--harmonics", "17", "--pin-dbm", str(dbm)]
        row, = sweep(path, [0], *args)
        available = 1e-3 * 10**(dbm / 10)
        close(row, "p_avail_w", available, available)
        close(row, "p_dc_w", 0, available)
        assert row["pae_delivered"] == row["pae_available"] == "", row

        cmd = [zams, "rf", "--netlist", path, "--engine", "hb", "--load-pull", "0",
               *args, "--json"]
        result = json.loads(run_report(cmd, check=True, stdout=subprocess.PIPE).stdout)
        values, = result["rows"]
        row = dict(zip(result["columns"], values, strict=True))
        assert row["pae_delivered"] is None and row["pae_available"] is None, row


def absent_pae(path):
    # A dependent generator back-drives the independent DC rail.
    path.write_text("""Absorbing bias supply
Vdd rail 0 2
Bback 0 rail I=0.01+0*v(in)
P1 in 0 port=1
Rfeed in out 50
P2 out 0 port=2
.hb 1meg 3
.end
""")
    cmd = [zams, "rf", "--netlist", path, "--engine", "hb", "--load-pull",
           "--gamma", "0;0.4j;-0.1+2e-1j", "--json"]
    result = json.loads(run_report(cmd, check=True, stdout=subprocess.PIPE).stdout)
    assert len(result["rows"]) == 3
    for values in result["rows"]:
        row = dict(zip(result["columns"], values, strict=True))
        close(row, "p_dc_w", -0.02)
        assert row["pae_delivered"] is None and row["pae_available"] is None


with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / "stage.sp"
    thevenin(path)
    class_f(path)
    zero_current_reference()
    absent_pae(path)
