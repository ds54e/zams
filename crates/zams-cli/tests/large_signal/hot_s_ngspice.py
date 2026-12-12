"""Fundamental Hot-S from central differences of ngspice-47 transient power waves."""
import cmath
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

zams, bundle = (Path(p).resolve() for p in sys.argv[1:3])
device = sys.argv[3]
ngspice = bundle / "local/bin/ngspice"
assert "ngspice-47" in subprocess.check_output([ngspice, "--version"], text=True)
f0, k, samples = 100e6, 20, 512
z0 = (40, 65)
gamma = 0.03 + 0.04j

ihp_corner = ".lib bundle/pdk_models/ihp-sg13g2-models/models/cornerHBT.lib hbt_typ"

if device == "psp103":
    # SG13G2 LV NMOS, mos_tt, 0.5 um / 0.13 um fingers.
    bias, output_bias, pin = 0.62, 0.45, -8
    stage = """SG13G2 common-source PA
.include bundle/oracle/models/ihp_sg13g2_lv_flat_tt.mod
Npa out in 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=350 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2
Rd rail out 100
"""
elif device == "vbic_1p3":
    bias, output_bias, pin = 0.82, 0.63, -21
    stage = f"""SG13G2 npn13G2 common-emitter PA
{ihp_corner}
Xpa out in 0 0 npn13G2 Nx=4 selft=0
Rc rail out 220
"""
else:
    raise ValueError(device)
stage += """.options temp=27 reltol=1e-9 abstol=1e-15 vntol=1e-10
Vdd rail 0 1.2
"""
lib = f"bundle/osdi/{device}.osdi"
biases = (bias, output_bias)
pump = -1j * math.sqrt(1e-3 * 10**(pin / 10))
eps = abs(pump) * 1e-3


def close(observed, expected, label):
    assert abs(observed - expected) <= 2e-3 + 0.01 * abs(expected), (
        device, label, observed, expected)


def transient(path, incident):
    # Thevenin source peak is sqrt(8 Z0) |a|. Recover outgoing RMS waves
    # independently from the measured terminal voltage and source current.
    ref = stage.replace(ihp_corner, ".include npn-osdi.lib") if device == "vbic_1p3" else stage
    for j, (node, a) in enumerate(zip(("in", "out"), incident)):
        phi = math.degrees(cmath.phase(a)) + 90
        ref += (f"Vs{j} src{j} 0 SIN({biases[j]} {math.sqrt(8*z0[j])*abs(a)} {f0} 0 0 {phi})\n"
                f"Rs{j} src{j} {node} {z0[j]}\n")
    dt = 1 / (f0 * samples)
    signals = "v(in) i(vs0) v(out) i(vs1)"
    ref += f""".control
pre_osdi {lib}
set numdgt=17
set wr_singlescale
tran {dt} {6/f0} 0 {dt}
linearize {signals}
wrdata waves.dat {signals}
quit
.endc
.end
"""
    (path / "ref.sp").write_text(ref)
    data = path / "waves.dat"
    data.unlink(missing_ok=True)
    proc = subprocess.run([ngspice, "-b", "ref.sp"], cwd=path, capture_output=True, text=True)
    assert proc.returncode == 0 and data.exists(), proc.stdout + proc.stderr
    records = data.read_text().splitlines()[5*samples:6*samples]
    assert len(records) == samples
    t, *columns = zip(*(map(float, line.split()) for line in records))
    v1, i1, v2, i2 = (
        sum(v * cmath.exp(-1j*math.tau*f0*time) for v, time in zip(col, t)) / samples
        for col in columns
    )
    # ngspice reports current into the voltage source, i.e. out of the DUT.
    return [(v + r*i) / math.sqrt(2*r) for v, i, r in [(v1, i1, z0[0]), (v2, i2, z0[1])]]


def differential(path, port, phase):
    delta = eps * cmath.exp(1j*math.radians(phase))
    waves = []
    for sign in (1, -1):
        a = [pump, 0j]
        a[port] += sign * delta
        waves.append(transient(path, a))
    return [(p - m) / (2*delta) for p, m in zip(*waves)]


def phasor(row, key):
    return complex(float(row[key + "_re"]), float(row[key + "_im"]))


def ngspice_vbic(path):
    """Bind the same typical-corner subcircuit to ngspice's explicit OSDI N instance."""
    models = bundle / "pdk_models/ihp-sg13g2-models/models"
    corner = (models / "cornerHBT.lib").read_text(encoding="latin-1")
    typical = corner.split(".LIB hbt_typ\n")[1].split(".include sg13g2_hbt_mod.lib")[0]
    cards = (models / "sg13g2_hbt_mod.lib").read_text(encoding="latin-1")
    subckt = ".subckt npn13G2 " + cards.split(".subckt npn13G2 ")[1].split(".ends npn13G2")[0]
    subckt = subckt.replace("Qnpn13G2 c b e s1 t ", "Npa c b e s1 ")
    subckt = subckt.replace("dtemp=dtemp m=1", "dtemp={dtemp} m=1 sw_et={selft}")
    subckt = subckt.replace(".model npn13G2_NX_vbic npn", ".model npn13G2_NX_vbic vbic13_4t type=1")
    unused = ("+ level =", "+ vbe_max =", "+ vbc_max =", "+ vce_max =", "Rt t ")
    lines = [line for line in subckt.splitlines() if not line.startswith(unused)]
    (path / "npn-osdi.lib").write_text(typical + "\n".join(lines) + "\n.ends npn13G2\n")


with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)
    (path / "bundle").symlink_to(bundle)
    if device == "vbic_1p3":
        ngspice_vbic(path)
    (path / "pa.sp").write_text(stage + f"""P1 in 0 port=1 z0={z0[0]} dc={bias}
P2 out 0 port=2 z0={z0[1]} dc={output_bias}
.hb {f0} {k}
.end
""")
    cmd = [zams, "rf", "--engine", "hb", "--netlist", "pa.sp", "--osdi", lib, "--hot-s",
           "--pin-dbm", str(pin), "--phase-deg", "0,90,37", "--predict-gamma",
           f"{gamma.real},{gamma.imag}", "--threads"]
    serial = subprocess.check_output([*cmd, "1"], cwd=path)
    assert serial == subprocess.check_output([*cmd, "20"], cwd=path)
    rows = list(csv.DictReader(serial.decode().splitlines()))
    assert [float(r["phase_deg"]) for r in rows] == [0, 90, 37]
    row = rows[0]
    for j in range(2):
        x = differential(path, j, 0)
        y = differential(path, j, 90)
        for i in range(2):
            ij = f"{i+1}{j+1}"
            s, t = phasor(row, "s"+ij), phasor(row, "t"+ij)
            close(s, (x[i]+y[i])/2, "S"+ij)
            close(t, (x[i]-y[i])/2, "T"+ij)
            close(s+t, x[i], ij+" at 0 degrees")
            close(s-t, y[i], ij+" at 90 degrees")
        if j == 1:
            # Pump phase is -90: the pump-relative axes are the lab y and x axes.
            close(phasor(rows[0], "hot_s22"), y[1], "Hot-S22(0)")
            close(phasor(rows[1], "hot_s22"), x[1], "Hot-S22(90)")
    assert abs(phasor(row, "t21")) > 0.02, "expected measurable forward mixing"
    held = differential(path, 1, -90 + 37)[1]
    close(phasor(rows[2], "hot_s22"), held, "Hot-S22(37)")
    if device == "psp103":
        assert abs(phasor(row, "s22") - held) > 2e-3 + 0.01*abs(held), "T22 must matter"
    actual = phasor(row, "b2_hb")
    measured = transient(path, [pump, gamma*actual])[1]
    assert abs(actual - measured) < 2e-4*abs(actual), (actual, measured)
    matched = transient(path, [pump, 0j])[1]
    predicted = phasor(row, "b2_pred")
    assert abs(predicted - measured) < 0.06*abs(measured - matched), (predicted, measured, matched)
    if device == "psp103":
        scalar_only = matched / (1 - gamma*phasor(row, "s22"))
        assert abs(scalar_only - measured) > 5*abs(predicted - measured), (
            scalar_only, predicted, measured)
    print(f"{device}: Hot-S22(37 deg)={held}, |T22|={abs(phasor(row, 't22')):.6g}")
