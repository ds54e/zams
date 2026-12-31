"""DC mismatch in draw coordinates. The oracle changes one standardized draw
in the original SPICE equations and solves both operating points in ngspice."""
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

cli, bundle = (Path(arg).resolve() for arg in sys.argv[1:])
ng = bundle / "local/bin" / ("ngspice.exe" if os.name == "nt" else "ngspice")
h = 0.001


def run(*args):
    p = run_report(args, capture_output=True, text=True)
    assert p.returncode == 0, (args, p.stdout, p.stderr)
    return p.stdout


def check(deck, probe, expected, reference, *options, nominal_rtol=1e-7):
    Path("dut.sp").write_text(deck)
    base = ["--netlist", "dut.sp", "--probe", probe, *options]
    def both(cmd, *args):
        one = run(cli, *(("mismatch", cmd[:-5]) if cmd.endswith("match") else (cmd,)), *base, "--threads", "1", *args)
        assert one == run(cli, *(("mismatch", cmd[:-5]) if cmd.endswith("match") else (cmd,)), *base, "--threads", "20", *args)
        return one
    data = json.loads(both("dcmatch", "--json", "--h", str(h)))
    rows = [dict(zip(data["columns"], row)) for row in data["rows"]]
    assert [r["draw"] for r in rows] == sorted(expected), rows
    assert rows == [dict(zip(data["columns"], r)) for r in json.loads(
        run(cli, "mismatch", "dc", *base, "--param-seed", "779", "--json"))["rows"]]
    sigma = rows[0]["sigma"]
    assert math.isclose(sigma ** 2, sum(r["contribution"] for r in rows), rel_tol=1e-12)
    max_error = 0.
    if reference:
        nominal = reference(None, 0.)
        assert math.isclose(rows[0]["nominal"], nominal, rel_tol=nominal_rtol), (rows[0], nominal)
        for row in rows:
            k = row["draw"]
            derivative = (reference(k, h) - reference(k, -h)) / (2*h)
            assert math.isclose(row["sensitivity"], derivative, rel_tol=5e-5), (row, derivative)
            max_error = max(max_error, abs(row["sensitivity"] / derivative - 1))
    mc = both("mc", "--analysis", "dc", "--variation", "mismatch", "--runs", "1024", "--seed", "8732")
    trials = list(csv.DictReader(io.StringIO(mc)))
    assert len(trials) == 1024 and all(t["status"] == "ok" for t in trials)
    samples = [float(t[probe]) for t in trials]
    assert abs(statistics.mean(samples) - rows[0]["nominal"]) < 0.15 * sigma
    empirical = statistics.stdev(samples)
    assert abs(empirical / sigma - 1) < 0.09, (empirical, sigma)
    print(f"{probe}: sigma={sigma:.10g}, MC sigma={empirical:.10g}, "
          f"max oracle relative error={max_error:.3g}, 1/20 threads identical")
    return rows


def op(body, probe, osdi=None):
    setup = f"pre_osdi {osdi}\n" if osdi else ""
    Path("op.dat").unlink(missing_ok=True)
    Path("ng.sp").write_text(f"{body}\n.control\n{setup}set numdgt=17\nop\nwrdata op.dat {probe}\nquit\n.endc\n.end\n")
    run(ng, "-b", "ng.sp")
    return float(Path("op.dat").read_text().split()[-1])


def divider():
    # One shared draw with different gains and two instance-local draws.
    body = """shared and independent mismatch
.param shared=agauss(0,1,1)
.subckt cell p n gain=1
.param local=agauss(0,1,1)
R1 p n {1000 + gain*shared + 8*local}
.ends
V1 in 0 1
Xtop in out cell gain=20
Xbot out 0 cell gain=10
"""
    sites = ["shared.[0]", "xtop.local.[0]", "xbot.local.[0]"]
    def ref(key, z):
        deck = body.replace("shared=agauss(0,1,1)", f"shared={z if key == sites[0] else 0}")
        deck = deck.replace("gain=1\n.param local=agauss(0,1,1)", "gain=1 local=0")
        for site, gain in zip(sites[1:], (20, 10)):
            deck = deck.replace(f"cell gain={gain}\n", f"cell gain={gain} local={z if key == site else 0}\n")
        return op(deck, "v(out)")
    rows = check(body + ".end\n", "v(out)", sites, ref if ng.exists() else None)
    expected = dict(zip(sites, [-.0025, -.002, .002]))
    for row in rows:
        assert math.isclose(row["sensitivity"], expected[row["draw"]], rel_tol=1e-9)


def correlated():
    body = """simulator lang=spectre
statistics { mismatch { vary r dist=gauss std=1 } correlate dev=[top bot] param=[r] cc=.75 }
subckt cell (p n) r=0 gain=1
load (p n) resistor r=1000+gain*r
ends
drive (in 0) vsource dc=1
top (in out) cell gain=10
bot (out 0) cell gain=20
"""
    sites = ["mismatch.top.r", "mismatch.bot.r"]
    def ref(key, z):
        r1, r2 = [1000 + (g*z if k == key else 0) for g, k in zip((10, 20), sites)]
        return op(f"divider\nV1 in 0 1\nR1 in out {r1}\nR2 out 0 {r2}", "v(out)")
    rows = check(body, "v(out)", sites, ref if ng.exists() else None)
    signed = {r["draw"]: r["contribution"] for r in rows}
    assert math.isclose(signed[sites[0]], -.0025 * (-.0025 + .75 * .005), rel_tol=1e-9)


def named_sweep():
    # Sweep the coefficient through both singular endpoints. The process law
    # on the same name must leave no axis in a mismatch report.
    deck = """simulator lang=spectre
parameters rho=0
statistics {
  mismatch { vary dr dist=gauss std=1 }
  process { vary dr dist=gauss std=100 }
  correlate dev=[upper lower] param=[dr] cc=rho
}
subckt leg (p n) dr=0
load (p n) resistor r=1000+4*dr
ends
bias (rail 0) vsource dc=1
upper (rail out) leg
lower (out 0) leg
corners sweep param=rho values=[-1 0 1] {
  match out 0 dcmatch
}
"""
    Path("named.scs").write_text(deck)
    def report(*options):
        args = [cli, "mismatch", "dc", "--netlist", "named.scs", "--json", *options]
        serial = run(*args, "--threads", "1")
        assert serial == run(*args, "--threads", "20")
        data = json.loads(serial)
        return [dict(zip(data["columns"], r)) for r in data["rows"]]
    rows = report()
    assert rows == report("--probe", "v(out)"), rows
    assert [(r["rho"], r["draw"]) for r in rows] == [
        (cc, f"mismatch.{name}.dr") for cc in (-1, 0, 1) for name in ("lower", "upper")]
    for r in rows:
        s = .001 if "lower" in r["draw"] else -.001
        assert math.isclose(r["sensitivity"], s, rel_tol=1e-10)
        assert math.isclose(r["variance"], 2*(1-r["rho"])*s*s, rel_tol=1e-10, abs_tol=1e-26)
    # An arbitrary Spectre source name resolves through the same alias as --probe.
    Path("named.scs").write_text(deck.replace("match out 0 dcmatch", "match dcmatch oprobe=bias porti=1"))
    rows = report()
    assert rows == report("--probe", "i(bias)")
    assert math.isclose(rows[0]["sensitivity"], 1e-6, rel_tol=1e-10)

    # Explicit CLI readout can also select a different physical quantity.
    current = rows
    assert report("--probe", "v(out)") != current
    for spelling in ("match dcmatch output=V(out, 0)", "match (out 0) dcmatch"):
        Path("named.scs").write_text(deck.replace("match out 0 dcmatch", spelling))
        assert report("--probe", "i(bias)") == current
        assert report() == report("--probe", "v(out)")

    # A transistor with a fixed MOS1 model contributes to the nominal DC
    # Jacobian. Moving gate and threshold together cancels the overdrive change.
    mos = """simulator lang=spectre
parameters bias=.8
statistics { mismatch { vary bias dist=gauss std=.01 } }
source (gate 0) vsource dc=bias
supply (rail 0) vsource dc=1
load (rail out) resistor r=2k
model nch nmos vto=.45 kp=.0001
device (out gate 0 0) nch w=2u l=1u
offset out dcmatch
"""
    Path("named.scs").write_text(mos)
    result, = report()
    def frozen(z):
        deck = mos.replace("parameters bias=.8", f"parameters bias={.8+.01*z}")
        Path("frozen.scs").write_text(deck)
        data = run(cli, "dc", "--netlist", "frozen.scs", "--probe", "v(out)")
        return float(data.splitlines()[-1].split(",")[-1])
    assert math.isclose(result["sensitivity"], (frozen(h) - frozen(-h))/(2*h), rel_tol=1e-6)
    Path("named.scs").write_text(mos.replace("vto=.45", "vto=bias-.35"))
    shared, = report()
    assert abs(shared["sensitivity"]) < 1e-10 and shared["sigma"] < 1e-10, shared

    # Crossing a model bin still changes the selected device.
    bins = """model nch.1 nmos vto=.45 wmin=0 wmax=1u lmin=0 lmax=2u
model nch.2 nmos vto=.46 wmin=1u wmax=2u lmin=0 lmax=2u"""
    Path("named.scs").write_text(mos.replace("model nch nmos vto=.45 kp=.0001", bins)
                               .replace("w=2u", "w=bias*1.25u"))
    bad = subprocess.run([cli, "mismatch", "dc", "--netlist", "named.scs"], capture_output=True, text=True)
    assert bad.returncode and not bad.stdout and "auxiliary device" in bad.stderr, bad


def diode_model():
    # N on a scoped diode card maps onto the solver's nominal thermal-voltage
    # axis. Change both Is and N from one local draw and check their signed sum.
    body = """diode model mismatch
.options tnom=32 temp=49 reltol=1e-9
.subckt cell p n
.param z=agauss(0,1,1)
.model junction d(is={1e-14*(1+.005*z)} n={1.02+.0002*z})
D1 p n junction
.ends
V1 dd 0 .75
R1 dd out 1k
X1 out 0 cell
"""
    def ref(key, z):
        return op(body.replace("agauss(0,1,1)", str(z)), "v(out)")
    check(body + ".end\n", "v(out)", ["x1.z.[0]"], ref if ng.exists() else None, nominal_rtol=1e-6)


def rejects_changes():
    for body, message in [
        (".if (z>0)\nR1 in out 1k\n.else\nR1 0 out 1k\n.endif", "topology"),
        (".model n.1 mos4 wmin=0 wmax=1 lmin=0 lmax=2\n"
         ".model n.2 mos4 wmin=1 wmax=2 lmin=0 lmax=2\n"
         "Mdev out in 0 0 n w={1+z} l=1", "model bin"),
        (".step param bias list {1+z} 2\nR1 in out {bias}", "sweep coordinates"),
    ]:
        Path("dut.sp").write_text(f"changing deck\n.param z=agauss(0,1,1)\nV1 in 0 1\n{body}\n.end\n")
        out = subprocess.run([cli, "mismatch", "dc", "--netlist", "dut.sp", "--probe", "v(out)"],
                             capture_output=True, text=True)
        assert out.returncode and not out.stdout and message in out.stderr, out


def sg13():
    models = bundle / "ihp_sg13g2/models"
    corner = "cornerMOSlv.lib"
    wrapper = "sg13g2_moslv_mod_mismatch.lib"
    lib = bundle / "osdi/psp103.osdi"
    body = f"""SG13G2 NMOS mismatch
.lib '{models / corner}' mos_tt_mismatch
Vd d 0 1
Vg g 0 .8
Xn d g 0 0 sg13_lv_nmos w=2u l=0.34u mm_ok=1
"""
    shutil.copytree(models, "models")
    original = (models / wrapper).read_text()
    sites = {f"xn.nsg13_lv_nmos.{p}.[0]": p for p in ("w", "l", "delvto", "factuo")}
    def ref(key, z):
        # Keep the foundry width, geometry scaling and enable expression.
        # Replace only the source of the standardized normal variate.
        frozen = original
        functions = []
        for site, param in sites.items():
            token = f"{param}='agauss("
            assert token in original
            frozen = frozen.replace(token, f"{param}='frozen_{param}(")
            functions.append(f".func frozen_{param}(n,d,s) {{n+(s>0 ? d*( {z if site == key else 0} )/s : 0)}}")
        Path("models", wrapper).write_text(frozen)
        deck = body.replace(str(models / corner), f"models/{corner}")
        return op(deck.replace(".lib", "\n".join(functions) + "\n.lib", 1), "i(vd)", lib)
    check(body + ".end\n", "i(vd)", sites, ref, "--osdi", lib)
    # A later width assignment shadows the draw on the same OSDI slot.
    Path("models", wrapper).write_text(original.replace("ngcon=2", "ngcon=2 w=2u"))
    Path("dut.sp").write_text(body.replace(str(models / corner), f"models/{corner}") + ".end\n")
    data = json.loads(run(cli, "mismatch", "dc", "--netlist", "dut.sp", "--probe", "i(vd)",
                          "--osdi", lib, "--json"))
    slopes = {row[0]: row[data["columns"].index("sensitivity")] for row in data["rows"]}
    assert slopes["xn.nsg13_lv_nmos.w.[0]"] == 0 and slopes["xn.nsg13_lv_nmos.l.[0]"] != 0


with tempfile.TemporaryDirectory() as work, ExitStack() as cleanup:
    cleanup.callback(os.chdir, Path.cwd())
    os.chdir(work)
    if ng.exists():
        assert "ngspice-47" in run(ng, "--version")
    elif os.environ.get("ZAMS_OSDI_DIR") or os.environ.get("XEZIM_AMS_OSDI_DIR"):
        raise RuntimeError(f"missing configured ngspice-47 at {ng}")
    rejects_changes()
    divider()
    correlated()
    named_sweep()
    diode_model()
    if ng.exists():
        sg13()
