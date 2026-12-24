"""End-to-end timing, Tian margins and paired XF with identical 1/20-thread output."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

cli, root = sys.argv[1], Path(sys.argv[2]).resolve()


def report(deck, cmd, *args, error=None):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "test.sp")
        path.write_text(deck + ".end\n")
        def run(n):
            p = subprocess.run([cli, *(("mismatch", cmd[:-5]) if cmd.endswith("match") else (cmd,)), "--netlist", path, "--format", "json",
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
.tran 100n 10u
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
