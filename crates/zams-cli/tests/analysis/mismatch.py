"""End-to-end timing, Tian margins and paired XF with identical 1/20-thread output."""
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report
import tempfile

cli, root = sys.argv[1], Path(sys.argv[2]).resolve()


def report(deck, cmd, *args, error=None):
    with tempfile.TemporaryDirectory() as tmp:
        spectre = deck.startswith("simulator")
        path = Path(tmp, "test.scs" if spectre else "test.sp")
        path.write_text(deck if spectre or deck.rstrip().endswith(".end") else deck + ".end\n")
        def run(n):
            p = run_report([cli, *(("mismatch", cmd[:-5]) if cmd.endswith("match") else (cmd,)), "--netlist", path, "--json",
                                "--threads", str(n), *args], capture_output=True)
            if error:
                assert p.returncode and not p.stdout and error in p.stderr.decode(), p
            else:
                assert p.returncode == 0, p.stderr
            return p.stdout
        one = run(1)
        assert one == run(20), (cmd, args)
        if not error:
            data = json.loads(one)
            return [dict(zip(data["columns"], row, strict=True)) for row in data["rows"]]


def near(x, y, tol=1e-5):
    assert abs(x-y) <= tol * abs(y), (x, y)


issues = Path(__file__).resolve().parents[4] / "tests/fixtures/issues"
out = ("--probe", "v(out)")


def check_slope(deck, cmd, slope, *args):
    row, = report(deck, cmd, *out, *args)
    if cmd == "acmatch":
        near(row["sensitivity_real"], slope, 1e-8)
        near(row["sigma_mag"], abs(slope), 1e-8)
    else:
        near(row["sensitivity"], slope, 1e-8)
        near(row["sigma"], abs(slope), 1e-8)


# Issue 904. A unit change in series resistance drops the drive current.
# Exercise both switch states, including the inactive resistance.
diode = (issues / "0904/diode.scs").read_text()
switch = (issues / "0904/switch.scs").read_text()
off = switch.replace("ctrl 0 2", "ctrl 0 0")
inline = switch.replace("ctrl 0 SWMOD", "ctrl 0 RON={10+dx} ROFF=1meg VT=1")
for cmd in ("dcmatch", "acmatch", "tranmatch"):
    check_slope(diode, cmd, .001)
    check_slope(switch, cmd, -100/110**2)
    check_slope(inline, cmd, -100/110**2)
    check_slope(off, cmd, 0)
    check_slope(off.replace("RON={10 + dx} ROFF=1meg", "RON=1 ROFF={10 + dx}"), cmd, -100/110**2)
report(switch.replace("VT=1", "VT={1+dx}"), "dcmatch", *out, error="unsupported model variation vt")


# Issue 906. Controlled gains drive the same load voltage. For the two equal
# windings, H = j*k*X*R / ((R+jX)^2 + (kX)^2), X = omega*L.
gain = (issues / "0906/gain.sp").read_text()
vcvs = gain.replace("G1 0 out in 0 {agauss(2m, 0.1m, 1)}", "E1 out 0 in 0 {agauss(2, 0.1, 1)}")
for deck in (gain, vcvs):
    for cmd in ("dcmatch", "tranmatch"):
        check_slope(deck, cmd, .05)
coupled = (issues / "0906/coupled.sp").read_text()
# Resolve the threshold on a 1 ps mesh for the independent finite difference.
coupled = coupled.replace(".tran 0.1n 5n", ".options reltol=1e-6\n.tran 0.1n 5n 0 1p")
check_slope(coupled, "dcmatch", 0)
row, = report(coupled, "acmatch", *out)
x, k = math.tau*1e8*10e-9, .8
den = (50 + 1j*x)**2 + (k*x)**2
near(row["sigma_mag"], abs(50*x/den) * .05 * (1 - 2*(k*x)**2/den).real, 1e-8)
# Independent ngspice-47 reference with a 0.1 ps maximum step. Allow
# 0.5% for interpolation on the fixture's coarser 100 ps mesh.
for args, expected in [((), -.0950341), (("--threshold", ".05"), 2.91855e-10)]:
    center, lo, hi = [
        report(coupled.replace("0.8,", f"{k + .05*shift},"), "tranmatch", *out, *args)[0]
        for shift in (0., -.01, .01)
    ]
    near(center["nominal"], expected, .005)
    assert center["sensitivity"] < 0 and center["sigma"] > 0
    near(center["sensitivity"], (hi["nominal"] - lo["nominal"])/.02, .001)
mixed = coupled.replace("R1 n1 p1 50", "R1 n1 p1 {agauss(50,1,1)}")
rows = report(mixed, "tranmatch", *out)
assert len(rows) == 2 and all(r["contribution"] > 0 for r in rows)


# Issue 917. A fixed temperature law scales both R and its spread exactly once.
divider = (issues / "0917/divider.scs").read_text()
for cmd in ("dcmatch", "acmatch", "tranmatch"):
    check_slope(divider, cmd, -2000*10/3000**2)
    hot = divider.replace("tc1=0", "tc1=1m") + "opts options temp=125\n"
    check_slope(hot, cmd, -2000*10.98/3098**2)
    scale = 1 + 1e-6 * 98**2
    check_slope(hot.replace("tc1=1m", "tc2=1u"), cmd, -2000*10*scale/(2000+1000*scale)**2)
driven = divider.replace("dc=1", "type=sine sinedc=1 ampl=.1 freq=1M")
row, = report(driven, "hbmatch", *out, "--fund", "1meg", "--harmonics", "1", "--harmonic", "0")
near(row["sensitivity_real"], -2000*10/3000**2)
spice = (issues / "0917/divider.sp").read_text()
for option in ("temp=50", "dtemp=10"):
    check_slope(spice.replace("temp=50", option), "dcmatch", -2000*10/3000**2)
for option in ("RM", "tc1=1m"):
    check_slope(spice.replace("temp=50", option), "dcmatch", -2000*10.98/3098**2, "--temp", "125")
model = spice.replace("{agauss(1k,10,1)} temp=50", "RM").replace(
    "R(tc1=", "R(res={agauss(1k,10,1)} tc1=")
check_slope(model, "dcmatch", -2000*10.98/3098**2, "--temp", "125")
report(divider.replace("tc1=0", "tc1=(rr-1k)/1e6"), "dcmatch", *out, error="unsupported parameter at r1")


# Issue 918. Keep the individual zero rows, including when all loadings vanish.
storage = (issues / "0918/storage.sp").read_text()
only_storage = storage.replace("{agauss(1k,10,1)}", "1k").replace("0.01u,1)}", "0.01u,1)} ic=0")
for deck, sigma in [(storage, 2000*10/3000**2), (only_storage, 0)]:
    rows = report(deck, "dcmatch", *out)
    zeros = [r for r in rows if not r["draw"].startswith("r1.")]
    assert len(zeros) == 3 and all(r["sensitivity"] == r["contribution"] == 0 for r in zeros)
    for row in rows:
        near(row["sigma"], sigma)
check_slope(divider + "C1 (out 0) capacitor c=rr*1f\n", "dcmatch", -2000*10/3000**2)


# Issue 919. Use the selected analysis rows for both the bias and waveform.
sweep = (issues / "0919/sweep.scs").read_text()
pulse = "type=pulse dc=1 val0=0 val1=1 rise=1u"
sine = "type=sine dc=1 sinedc=0 ampl=1 freq=1M"
for cmd, card, args in [
    ("dcmatch", "m (out 0) dcmatch", ()),
    ("acmatch", "m (out 0) acmatch start=1k stop=1k lin=1", ()),
    ("tranmatch", "m tran stop=0.25u", out),
]:
    for wave in ([sine] if cmd == "tranmatch" else [pulse, "type=pwl dc=1 wave=[0 0 1u 1]", sine]):
        deck = sweep.replace(pulse, wave).replace("m (out 0) dcmatch", card)
        rows = report(deck, cmd, *args)
        assert [r["rl"] for r in rows if r["draw"] == "mismatch.x1.r"] == [1000, 2000]
        for row in rows:
            load = row["rl"]
            near(row["nominal_real" if cmd == "acmatch" else "nominal"], load/(1000+load))
            near(row["sigma_mag" if cmd == "acmatch" else "sigma"], 10*load/(1000+load)**2)
# Only the second row has a varying pulse height behind the explicit bias.
report(sweep.replace("val1=1", "val1=1+(rl-1k)*r/1e6"), "dcmatch", error="unsupported parameter at v1")


bridge = """balanced divider
.param r=agauss(1000,10,1)
Vp p 0 DC 0 AC 3
Vn n 0 DC 0 AC 2
Ra p a {r}
Rb a 0 1k
Rc n b 1k
Rd b 0 1k
.ac lin 1 1000 1000
"""
ac = ("acmatch", "--probe", "v(a,b)")
row, = report(bridge, *ac, "--cmrr", "Vp,Vn")
assert row["nominal_real"] == 0 and row["iq_gain_db"] is row["iq_phase_error_deg"] is None
near(row["sensitivity_real"], -.005)
near(row["rejection_floor"], 200)
report(bridge, *ac, "--num-source", "Vp", error="--den-source")
report(bridge, *ac, "--cmrr", "Vp,Vn", "--psrr", "Vp,Vn", error="select")
report(bridge, "acmatch", "--probe", "v(a)", "--num-source", "Vp", "--den-source", "Vn",
       error="zero transfer denominator")

iq = """quadrature RC
Vp p 0 0
Vn n 0 0
R1 p a {agauss(1000,10,1)}
C1 n a 159.15494309189535n
.ac lin 1 1000 1000
"""
row, = report(iq, "acmatch", "--probe", "v(a)", "--num-source", "Vn", "--den-source", "Vp")
near(row["nominal_imag"], 1)
near(row["sensitivity_imag"], .01)
assert abs(row["iq_gain_db"]) < 1e-12 and abs(row["iq_phase_error_deg"]) < 1e-12

# T = 2/(1+s) with fixed feedback and a varying transconductance.
pole = """Tian one-pole loop
Vloop p n 0
G1 p 0 n 0 {agauss(2,.01,1)}
R1 p 0 1
C1 p 0 1
.stb Vloop dec 10 .01 10
"""
ugf, pm, gm = report(pole, "stbmatch")
near(ugf["nominal"], math.sqrt(3)/math.tau)
near(ugf["sigma"], .02/(math.sqrt(3)*math.tau))
near(pm["nominal"], 120.)
assert gm["sigma"] is gm["nominal"] is None
near(ugf["sensitivity"], ugf["sigma"])
near(ugf["contribution"], ugf["sigma"]**2)
assert gm["sensitivity"] is gm["contribution"] is None
multi = pole.replace("R1 p 0 1", "R1 p 0 {agauss(1,.01,1)}")
a, b, *_ = report(multi, "stbmatch")
assert a["draw"] < b["draw"] and a["metric"] == b["metric"] == "unity_gain_hz"
near(a["contribution"] + b["contribution"], a["variance"])
near(a["variance"], b["sigma"]**2)

# Unused draws must not turn a PWL source into a DC sensitivity axis.
fixed = pole.replace("{agauss(2,.01,1)}", "2").replace(
    "Vloop p n 0", ".param z=agauss(0,1,1)\nVloop p n PWL(0 0 1 1)")
u, p, g = report(fixed, "stbmatch")
near(u["nominal"], ugf["nominal"], .01)
near(p["nominal"], pm["nominal"], .01)
for m in (u, p):
    assert m["draw"] == "z.[0]" and m["sigma"] == m["sensitivity"] == m["contribution"] == 0
assert g["nominal"] is g["sigma"] is None
switch = fixed.replace(".stb Vloop dec 10 .01 10", """Vother x y 0
R2 x 0 1
.if (z>0)
.stb Vother dec 10 .01 10
.else
.stb Vloop dec 10 .01 10
.endif""")
report(switch, "stbmatch", error="draw changes STB probe")
report(switch, "stbmatch", "--start", "1", error="draw changes STB probe")
assert report(switch, "stbmatch", "--probe", "Vloop") == [u, p, g]

fixed = iq.replace("{agauss(1000,10,1)}", "1k").replace(
    "Vp p 0 0", ".param z=agauss(0,1,1)\nVp p 0 PWL(0 0 1 1)")
row, = report(fixed, "acmatch", "--probe", "v(a)", "--num-source", "Vn", "--den-source", "Vp")
near(row["nominal_imag"], 1)
near(row["rejection_floor"], 1)
assert abs(row["iq_gain_db"]) < 1e-12 and abs(row["iq_phase_error_deg"]) < 1e-12
assert row["sensitivity_real"] == row["sensitivity_imag"] == row["rms"] == 0
report(fixed, "acmatch", "--probe", "v(n)", "--num-source", "Vn", "--den-source", "Vp",
       error="zero transfer denominator")

ramp = """triangular input
Vin in 0 PWL(0 0 1 1 2 0 3 1)
R1 in out {agauss(1000,10,1)}
R2 out 0 1k
.tran .01 3
"""
row, = report(ramp, "tranmatch", "--probe", "v(out,0)", "--threshold", ".3",
              "--direction", "rising", "--occurrence", "2", "--trigger", "v(in)",
              "--trigger-threshold", ".8", "--trigger-direction", "falling")
near(row["nominal"], 2.6 - 1.2)
near(row["sensitivity"], .003)
near(row["sigma"], .003)

# v(feed) = L di/dt + R i, bounded by 0.2*pi + 0.019 V.
rl = """Sine current through a series RL load
Iin 0 feed SIN(0 1m 100k)
L1 feed out 1m
R1 out 0 {agauss(19,1,1)}
"""
omega = math.tau * 1e5
reactance = omega * 1e-3
for step in ("100n", "50n"):
    inductive = rl + f".tran {step} 10u\n"
    for direction, phase in [("rising", 1.5 * math.pi), ("falling", .5 * math.pi)]:
        report(inductive, "tranmatch", "--probe", "v(feed)", "--threshold", "1",
               "--direction", direction, error="crossing not found")
        # The real zero crossings move with the phase atan(R / (omega L)).
        row, = report(inductive, "tranmatch", "--probe", "v(feed)", "--threshold", "0",
                      "--direction", direction)
        near(row["nominal"], (phase + math.atan(19 / reactance)) / omega)
        near(row["sensitivity"], reactance / (19**2 + reactance**2) / omega, .001)
    report(inductive, "tranmatch", "--probe", "v(out)", "--threshold", ".01",
           "--trigger", "v(feed)", "--trigger-threshold", "1", error="crossing not found")

# The inductor's startup voltage must not freeze an unrelated capacitor's DC bias.
biased = rl.replace("{agauss(19,1,1)}", "19") + """Vbias bias 0 {agauss(.1,.001,1)}
Rbias bias ref 1k
Cref ref 0 1u
Vramp ramp 0 PWL(0 0 10u 1)
.options reltol=1e-6
.tran 100n 10u 0 5n
"""
row, = report(biased, "tranmatch", "--probe", "v(ramp,ref)", "--threshold", ".5")
near(row["nominal"], 6e-6)
near(row["sensitivity"], 1e-8)

# Only the feed crossing needs the outgoing inductor voltage. Swapping the
# crossings negates the delay and its signed sensitivity to the DC bias.
feed_time = (.5 * math.pi + math.atan(19 / reactance)) / omega
for probe, threshold, edge, trigger, level, trigger_edge, sign in [
    ("v(ramp,ref)", ".5", "rising", "v(feed)", "0", "falling", 1),
    ("v(feed)", "0", "falling", "v(ramp,ref)", ".5", "rising", -1),
]:
    delay, = report(biased, "tranmatch", "--probe", probe, "--threshold", threshold,
                    "--direction", edge, "--trigger", trigger, "--trigger-threshold", level,
                    "--trigger-direction", trigger_edge)
    near(delay["nominal"], sign * (row["nominal"] - feed_time))
    near(delay["sensitivity"], sign * row["sensitivity"])
    near(delay["sigma"], 1e-8)

model = root / "oracle/models/ihp_sg13g2_lv_flat_tt.mod"
lib = root / "osdi/psp103.osdi"
if not (lib.is_file() and model.is_file()):
    print("SG13G2 bundle unavailable")
    sys.exit(0)

sg = f"""SG13G2
.include '{model}'
.option temp=27 tnom=27 reltol=1e-10 abstol=1e-16 vntol=1e-13
Vdd dd 0 1.2
.param w1=agauss(WIDTH,10n,1)
"""
inv = sg + """Vin in 0 PWL(0 0 50p 1.2)
Mn1 mid in 0 0 sg13g2_lv_nmos_psp w={w1} l=0.13u delvto=.01
Mp1 mid in dd dd sg13g2_lv_pmos_psp w=1u l=0.13u
C1 mid 0 {agauss(5f,.1f,1)}
Mn2 out mid 0 0 sg13g2_lv_nmos_psp w=.5u l=.13u
Mp2 out mid dd dd sg13g2_lv_pmos_psp w=1u l=.13u
C2 out 0 5f
.tran 2p 180p
"""
ota = sg + """Vp p 0 .7
Mn1 m p tail 0 sg13g2_lv_nmos_psp w={w1} l=.25u
Mn2 out n tail 0 sg13g2_lv_nmos_psp w=2u l=.25u
Mp1 m m dd dd sg13g2_lv_pmos_psp w=4u l=.25u
Mp2 out m dd dd sg13g2_lv_pmos_psp w=4u l=.25u
Cl out 0 2p
"""
loop = ota + """Itail tail 0 25u
R1 out b 1k
C1 b 0 2p
R2 b x 1k
C2 x 0 1p
Vloop x n 0
.stb Vloop dec 8 10k 3g
"""
amp = ota + """Vn n 0 .7
Vb b 0 .55
Mt tail b 0 0 sg13g2_lv_nmos_psp w=2u l=.5u
.ac dec 5 10k 1g
"""


def foundry(deck, *args, z=0., **kwargs):
    width = (5e-7 if deck == inv else 2e-6) + z*1e-8
    return report(deck.replace("WIDTH", str(width)), *args, "--osdi", lib, **kwargs)


def perturb(deck, *args):
    return [foundry(deck, *args, z=z) for z in (0., -.01, .01)]


target = ("tranmatch", "--probe", "v(out)", "--threshold", ".6", "--direction", "rising")
delay = (*target, "--trigger", "v(mid)", "--trigger-direction", "falling")
mid = foundry(inv, "tranmatch", "--probe", "v(mid)", "--threshold", ".6", "--direction", "falling")
end = foundry(inv, *target)
rows, lo, hi = perturb(inv, *delay)
assert len(rows) == 2
for a, b, d in zip(mid, end, rows, strict=True):
    assert d["nominal"] == b["nominal"] - a["nominal"] > 0
    near(d["sensitivity"], b["sensitivity"] - a["sensitivity"])
    near(d["variance"], sum(r["contribution"] for r in rows))
    if d["draw"] == "w1.[0]":
        near(d["sensitivity"], (hi[0]["nominal"] - lo[0]["nominal"])/.02)
assert any(d["draw"] == "w1.[0]" for d in rows)
foundry(inv, *target, "--occurrence", "2", error="crossing not found")
print("SG13G2 crossing and delay", rows)

metrics, lo, hi = perturb(loop, "stbmatch")
assert [m["metric"] for m in metrics] == ["unity_gain_hz", "phase_margin_deg", "gain_margin_db"]
for m, a, b in zip(metrics, lo, hi, strict=True):
    assert m["sigma"] > 0
    near(m["sigma"], abs(a["nominal"]-b["nominal"])/.02)
assert all(m["nominal"] is m["sigma"] is None for m in foundry(loop, "stbmatch", "--start", "100"))
print("SG13G2 Tian", metrics)

for mode in [("--cmrr", "Vp,Vn"), ("--psrr", "Vdd,Vp,Vn"), ("--num-source", "Vp", "--den-source", "Vn")]:
    rows, lo, hi = perturb(amp, "acmatch", "--probe", "v(out)", *mode)
    assert len(rows) >= 20
    def value(r):
        return complex(r["nominal_real"], r["nominal_imag"])
    for row, a, b in zip(rows, lo, hi, strict=True):
        near(complex(row["sensitivity_real"], row["sensitivity_imag"]), (value(b)-value(a))/.02)
        near(row["iq_gain_db"], 20*math.log10(abs(value(row))))
        assert row["rejection_floor"] > 0 and -180 <= row["iq_phase_error_deg"] < 180
    print("SG13G2", mode, len(rows), "frequencies")
