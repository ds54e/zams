"""Check source-coordinate derivatives of the SKY130 TT NFET using native ngspice BSIM4."""
from concurrent.futures import ThreadPoolExecutor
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
from tempfile import TemporaryDirectory

cli, bundle, library = (Path(s).resolve() for s in sys.argv[1:])
ng = bundle / "local/bin" / ("ngspice.exe" if os.name == "nt" else "ngspice")
pdk = bundle / "pdk_models/sky130-models"
cell = "sky130_fd_pr__nfet_01v8"
model_dir = pdk / "cells/nfet_01v8"
corner = f"{cell}__tt.corner.spice"
wrapper = f"{cell}__tt.pm3.spice"
params = [f"{cell}__{field}_slope_spectre" for field in ("vth0", "toxe", "voff")]
width = .1

def run(*args, cwd=None):
    env = dict(os.environ, TMPDIR=str(cwd), TMP=str(cwd), TEMP=str(cwd)) if cwd else None
    result = run_report(args, cwd=cwd, env=env, capture_output=True)
    assert result.returncode == 0, (args, result.stderr[-4000:])
    return result.stdout

def both(cmd, *opts):
    args = [cli, *(("mismatch", cmd[:-5]) if cmd.endswith("match") else (cmd,)), "--netlist", "dut.scs", "--osdi", library, *opts]
    with ThreadPoolExecutor(max_workers=2) as pool:
        serial, parallel = pool.map(lambda n: run(*args, "--threads", n), ("1", "20"))
    assert serial == parallel, cmd
    return serial.decode()

def spice(models):
    return f""".options scale=1u temp=27 tnom=27 reltol=1e-9
.include "{pdk}/models/parameters/lod.spice"
.include "{model_dir}/{cell}__mismatch.corner.spice"
.include "{models}/{corner}"
Vdd dd 0 1.8
Vg g 0 .88
Ra dd a {{2000+10*{params[1]}}}
Rb dd b 2k
Xa a g 0 0 {cell} l=.15 w=1.26
Xb b g 0 0 {cell} l=.15 w=1.26
Ediff out 0 a b 1
"""

def label(instance, param):
    return ".".join(part for part in ("mismatch", instance, param) if part)

def write_deck(rho):
    laws = " ".join(f"vary {p} dist=gauss std={width}" for p in params)
    Path("dut.scs").write_text(f"""simulator lang=spectre
statistics {{
  mismatch {{ {laws} correlate param=[{params[0]} {params[1]}] cc=-.4 }}
  correlate dev=[xa xb] param=[{params[2]}] cc={rho}
  truncate tr=-1
}}
offset (a b) dcmatch
simulator lang=spice
{spice(model_dir)}.end
""")

# Give ngspice a separate formal parameter for each instance draw. Keep
# all 180 original geometry bins, their bounds and their mismatch equations.
corner_text = (model_dir / corner).read_text()
original = (model_dir / wrapper).read_text()
source = original
header = f".subckt  {cell} d g s b"
assert source.count(header) == 1
source = source.replace(header, header + " " + " ".join(f"local_{i}=0" for i in range(3)))
for i, p in enumerate(params):
    start = source.index(header)
    assert p in source[start:]
    source = source[:start] + source[start:].replace(p, f"local_{i}")

def oracle(site, z):
    body = spice(".")
    for name in ("xa", "xb"):
        fields = [f"local_{i}={width*z if site == label(name, p) else 0}"
                  for i, p in enumerate(params)]
        row = next(s for s in body.splitlines() if s.lower().startswith(name + " "))
        body = body.replace(row, row + " " + " ".join(fields))
    # The unqualified (top-level) toxe draw also varies the load resistor.
    body += f".param {params[1]}={width*z if site == label('', params[1]) else 0}\n"
    return ng_op(body, "v(out)", source)

def ng_op(body, probe, model):
    deck = "frozen SKY130\n" + body + f"""
.control
set numdgt=17
op
wrdata op.dat {probe}
quit
.endc
.end
"""
    # The corner includes the wrapper by relative path. Isolate both along
    # with the deck and result, including for opposite signs of a single draw.
    with TemporaryDirectory(dir=Path.cwd()) as scratch:
        work = Path(scratch)
        (work / corner).write_text(corner_text)
        (work / wrapper).write_text(model)
        (work / "ng.sp").write_text(deck)
        run(ng, "-b", "ng.sp", cwd=work)
        return float((work / "op.dat").read_text().split()[-1])


def report():
    data = json.loads(both("dcmatch", "--json"))
    rows = [dict(zip(data["columns"], r)) for r in data["rows"]]
    assert [r["draw"] for r in rows] == sorted(label(name, p)
            for name in ("", "xa", "xb") for p in params)
    return {r["draw"]: r for r in rows}

def covariance(rows, rho, slopes):
    for k, r in rows.items():
        rs = slopes[k]
        for name in ("", "xa", "xb"):
            a, b = (label(name, p) for p in params[:2])
            if k in (a, b):
                rs -= .4 * slopes[b if k == a else a]
        a, b = (label(name, params[2]) for name in ("xa", "xb"))
        if k in (a, b):
            rs += rho * slopes[b if k == a else a]
        assert math.isclose(r["contribution"], slopes[k]*rs, rel_tol=.002, abs_tol=1e-17), r
    first = next(iter(rows.values()))
    assert math.isclose(first["sigma"]**2, first["variance"], rel_tol=1e-12)
    assert math.isclose(first["variance"], sum(r["contribution"] for r in rows.values()), rel_tol=1e-12)
    return first["sigma"]

write_deck(.5)
rows = report()
nominal = oracle(None, 0.)
assert abs(next(iter(rows.values()))["nominal"] - nominal) < 1e-9
worst = 0.
steps = (.02, .01)
for half_step in steps:
    with ThreadPoolExecutor(max_workers=12) as pool:
        pairs = {site: (pool.submit(oracle, site, half_step),
                        pool.submit(oracle, site, -half_step)) for site in rows}
        slopes = {site: (plus.result() - minus.result()) / (2*half_step)
                  for site, (plus, minus) in pairs.items()}
    for site, r in rows.items():
        slope = slopes[site]
        if site in (label("", params[0]), label("", params[2])):
            assert abs(slope) < 1e-12 and r["sensitivity"] == 0.
        else:
            assert abs(slope) > 1e-6
            error = abs(r["sensitivity"]/slope - 1)
            assert error <= .001, (half_step, site, slope, r, error)
            worst = max(worst, error)
    sigma = covariance(rows, .5, slopes)

# Correlating the two voff offsets more strongly cancels more of the
# differential voltage. Physical draw sensitivities are independent of rho.
write_deck(-.5)
other = report()
assert all(other[k]["sensitivity"] == r["sensitivity"] for k, r in rows.items())
assert covariance(other, -.5, slopes) > sigma

# One global SPICE draw now drives both model instances and the load through
# the same toxe coefficient. The supply-current readout sees all three paths.
def shared(z):
    return spice(model_dir) + f".param z={z} {params[1]}={{z}}\n"

Path("dut.scs").write_text("simulator lang=spectre\nsupply dcmatch oprobe=Vdd porti=1\n"
                            + "simulator lang=spice\n" + shared("agauss(0,.1,1)") + ".end\n")
data = json.loads(both("dcmatch", "--json"))
assert len(data["rows"]) == 1
row = dict(zip(data["columns"], data["rows"][0]))
assert row["draw"] == "z.[0]"
# Replace the original top-level default exactly once. Both foundry
# instances and the resistor now inherit that one frozen global value.
def shared_current(z):
    binding = f".param {params[1]} = 0.0"
    assert original.count(binding) == 1
    model = original.replace(binding, f".param {params[1]} = {z}")
    return ng_op(spice("."), "i(vdd)", model)

with ThreadPoolExecutor(max_workers=12) as pool:
    nominal_current = pool.submit(shared_current, 0)
    pairs = {step: (pool.submit(shared_current, width*step),
                    pool.submit(shared_current, -width*step)) for step in steps}
    current = nominal_current.result()
assert math.isclose(current, row["nominal"], rel_tol=.001)
for step, (plus, minus) in pairs.items():
    slope = (plus.result() - minus.result()) / (2*step)
    assert math.isclose(row["sensitivity"], slope, rel_tol=.001), (row, slope)
print(f"Shared toxe and load: supply current slope {row['sensitivity']:.9g} A")

write_deck(.5)
n = 8192
fast = os.environ.get("ZAMS_DCMATCH_FAST") == "1"
serial_runs = 512 if fast else n

def mc(threads, runs):
    return run(cli, "mc", "--netlist", "dut.scs", "--osdi", library,
               "--variation", "mismatch", "--analysis", "dc", "--probe", "v(out)",
               "--seed", "8732", "--runs", str(runs), "--threads", str(threads))

with ThreadPoolExecutor(max_workers=2) as pool:
    serial, parallel = pool.map(mc, (1, 20), (serial_runs, n))
if fast:
    # Include the CSV header and preserve line endings for byte equality.
    assert serial == b"".join(parallel.splitlines(keepends=True)[:serial_runs + 1]), "mc"
else:
    assert serial == parallel, "mc"
trials = list(csv.DictReader(io.StringIO(parallel.decode())))
assert len(trials) == n and all(t["status"] == "ok" for t in trials)
samples = [float(t["v(out)"]) for t in trials]
sample_sigma = statistics.stdev(samples)
assert abs(sample_sigma/sigma - 1) < 4/math.sqrt(2*(n-1)), (sample_sigma, sigma)
assert abs(statistics.mean(samples) - nominal) < 4*sigma/math.sqrt(n)
print(f"SKY130: max ngspice-47 slope error {worst:.3g}, sigma={sigma:.9g} V, "
      f"{n}-trial MC={sample_sigma:.9g} V, 1/20 threads byte-identical"
      + (f" over the first {serial_runs} trials" if fast else ""))

