"""StrongARM and 1 MHz chopper qualification. Run pdk.py ZAMS with
ZAMS_OSDI_DIR or ROOT at the bundle root, cc and ngspice-47 available.
"""
import cmath
import json
import math
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

from fixture import CLI, HERE, ROOT, white_model

FREQUENCIES = (1000., 10000.)


def run(*args):
    return subprocess.check_output([CLI, *args, "--threads", "1"], text=True)


def setup():
    sky = (HERE / "sky130.inc.in").read_text()
    Path("sky130.inc").write_text(sky.replace("@ROOT@", str(ROOT)).replace(
        "@PDK@", str(ROOT / "pdk_models/sky130-models")))
    for name in ("sky130_ring", "sky130_pump", "sky130_strongarm"):
        Path(name+".sp").write_text((HERE / (name+".sp")).read_text())
    for name, probe in [("ring", "v(out)"), ("pump", "i(vsense)")]:
        data = run("sim", "--netlist", "sky130_"+name+".sp", "--probe", probe)
        values = [float(row.split(",")[1]) for row in data.splitlines()[1:]]
        assert max(values) - min(values) > (1 if name == "ring" else 1e-6)
    white_model()
    kt = (ROOT / "oracle/kt5/kt5_comp_sensitivity.sp").read_text().split(".control")[0]
    kt = re.sub(r"\.include .*", ".include white.inc", kt).replace("0.599500", "0.600000")
    Path("sg13.sp").write_text(kt + ".tran 2p 1.6n 0 2p\n.end\n")


def comparator(deck, source, probe, ref, strobe, tau, *args):
    output = run("noise", "--netlist", deck, "--comparator", "--source", source,
                 "--probe", probe, "--reference-v", ref, "--clock", "Vclk",
                 "--held", "0", "--input", "v(vip)", "--strobe", strobe,
                 "--regen-tau", tau, "--json", *args)
    stats = json.loads(output)["summary"]
    print(deck, stats)
    assert stats["mesh_change"] <= .02 and stats["strobe_change"] <= .02
    assert stats["input_sigma_v"] > 0 and abs(stats["offset_v"]) < 1e-6
    assert abs(stats["kickback_charge_c"]) > 0


def psd(deck, *args):
    data = run("pss", "--pnoise", "--netlist", deck, "--period", "1u",
               "--frequency", "1k,10k", "--probe", "v(out)", "--readout", "average", *args)
    header, *rows = data.splitlines()
    assert header == "frequency_hz,output_psd", header
    bins = [tuple(map(float, row.split(","))) for row in rows]
    assert len(bins) == 2, (deck, bins)
    assert tuple(f for f, _ in bins) == FREQUENCIES, (deck, bins)
    assert all(math.isfinite(p) and p > 0.0 for _, p in bins), (deck, args, bins)
    return [p for _, p in bins]


def fold(mean, modes, exponent):
    # Each source passes baseband through its mean amplitude. Both input
    # sidebands contribute at each positive harmonic of the 1 MHz clock.
    bins = [mean**2 / f**exponent for f in FREQUENCIES]
    for n, weight in modes:
        for i, f in enumerate(FREQUENCIES):
            bins[i] += weight * ((n*1e6 - f)**-exponent + (n*1e6 + f)**-exponent)
    return bins


def frozen(body, phase, sky):
    # Stationary .noise and AC solves at complementary gate biases.
    # Use native BSIM4 in ngspice and the manifest's PSP103 for SG13G2.
    def gate(m):
        v = (1 - phase)*float(m[2]) + phase*float(m[3])
        return f"{m[1]} {v:.17g}"

    body, count = re.subn(r"(?m)^(Vclkb? \w+ 0) pulse\((\S+) (\S+) .*", gate, body)
    assert count == 2
    if sky:
        inc = re.sub(r"(?m)^pre_osdi .*", "", Path("sky130.inc").read_text())
        body = body.replace(".include sky130.inc", inc)
        sources = [f"onoise.m.{x}.xm.msky130_fd_pr__nfet_01v8.1overf" for x in ("xpos", "xneg")]
        load = ""
    else:
        load, = re.findall(r"(?m)^pre_osdi .*", body)
        body = body.replace(load, "")
        sources = [f"onoise_n.{x}.nmos_{s}" for s in ("flicker", "flickeredge")
                   for x in ("xpos", "xneg")]
    out = Path("frozen.dat")
    out.unlink(missing_ok=True)
    Path("frozen.sp").write_text(body.split(".tran")[0] + f"""
.control
{load}
set sqrnoise
set numdgt=17
set wr_singlescale
ac lin 2 1 10k
noise v(out) Iin lin 2 1 10k 1
setplot noise1
wrdata {out} onoise_spectrum onoise_d1_1overf {' '.join(sources)} real(ac1.v(out))
quit
.endc
.end
""")
    ng = ROOT / "bin/ngspice"
    subprocess.run([ng if ng.is_file() else "ngspice", "-n", "-b", "frozen.sp"],
                   check=True, stdout=subprocess.DEVNULL)
    low, high = [list(map(float, row.split())) for row in out.read_text().splitlines()]
    assert (low[0], high[0]) == (1., 1e4)
    for row in (low, high):
        assert len(row) == len(sources) + 4 and row[1] > 0. and math.isfinite(row[-1])
        assert all(math.isfinite(p) and p >= 0. for p in row[1:-1]), row
    # Subtract at 10 kHz to avoid cancellation at 1 Hz.
    white = high[1] - sum(high[2:-1])
    assert white > 0.
    amplitudes = [math.sqrt(p) for p in low[2:-1]]
    # Ep and Bn route the same diode. Its signed transfer comes from Iin AC.
    if low[-1] < 0.:
        amplitudes[0] = -amplitudes[0]
    return [white, *amplitudes]


def switched_flicker(cycle, source, exponent):
    # Integrate each constant-amplitude segment exactly by summing jumps
    # around a unit period. Independent devices add in power after folding.
    mean = t = 0.
    prev = cycle[-1][1][source]
    jumps = []
    for dt, row in cycle:
        mean += dt * row[source]
        jumps.append((t, row[source] - prev))
        prev = row[source]
        t += dt

    def harmonics():
        for n in range(1, 1000):
            z = 2j * math.pi * n
            gain = sum(da * cmath.exp(-z * t) for t, da in jumps) / z
            yield n, gain.real**2 + gain.imag**2

    return fold(mean, harmonics(), exponent)


def reference(name, body):
    ramp = .001  # 1 ns of the 1 us period
    if name == "ideal.sp":
        # The ideal voltage multiplier shorts Rout's noise. The clock ramps
        # occupy 1 ns each and reduce mean square gain by 4 tr / (3 T).
        q, current = 1.602176634e-19, 100e-6
        rd = 1.380649e-23 * 300.15 / (q * (current + 1e-15))
        white = 2 * q * current * rd**2 * (1 - 4*ramp/3)
        a = rd * math.sqrt(1e-12 * current)

        def gain(n):
            x = math.pi * n
            return (2*a/x) * math.sin(x*ramp) / (x*ramp)

        diode = fold(0., ((n, gain(n)**2) for n in range(1, 1000, 2)), 1.)
        return white, diode, [0., 0.]

    sky = name == "sky130.sp"
    # Resolve both complementary ramps as well as the 499 ns plateaus.
    count = 32
    rise = [(ramp/count, frozen(body, (i + .5)/count, sky)) for i in range(count)]
    hi, lo = frozen(body, 1., sky), frozen(body, 0., sky)
    cycle = rise + [(.5 - ramp, hi)] + rise[::-1] + [(.5 - ramp, lo)]
    white = sum(dt * row[0] for dt, row in cycle)
    diode = switched_flicker(cycle, 1, 1.)
    exponent = .84 if sky else 1.  # TT EF and PSP103 EFO/EFEDGEO
    channels = [switched_flicker(cycle, j, exponent) for j in range(2, len(hi))]
    return white, diode, [sum(parts) for parts in zip(*channels)]


def spectra(name, body):
    deck = Path(name)
    deck.write_text(body)
    white = psd(deck)
    total = psd(deck, "--flicker")
    # Removing diode KF leaves the identical orbit, shot and switch noise.
    if name.startswith("ideal"):
        switches = white
    else:
        assert body.count("kf=1e-12") == 1
        deck.write_text(body.replace("kf=1e-12", "kf=0"))
        switches = psd(deck, "--flicker")
    return [(w, p, p - s, s - w) for w, p, s in zip(white, total, switches)]


def chop():
    # Time-average V^2/Hz only. The sampled RC kT/C test integrates a folded
    # spectrum across Nyquist and has no bearing on these two frequency bins.
    for name in ("ideal.sp", "sky130.sp", "sg13.sp.in"):
        body = (HERE / ("chopper_"+name)).read_text().replace("%ROOT%", str(ROOT))
        body = body.replace("%DEVICES%", str(HERE.parent / "silicon_corpus/devices.inc"))
        card = ".tran 1n 2u 0 1n"
        assert body.count(card) == 1
        coarse = spectra(name, body)
        fine = spectra(name + ".fine.sp", body.replace(card, ".tran .5n 2u 0 .5n"))
        white, diode, fet = reference(name, body)
        limit = .1 if name == "ideal.sp" else .5
        kinds = ("white", "total", "diode")
        if name != "ideal.sp":
            kinds += ("FET",)
        for i, f in enumerate(FREQUENCIES):
            expected = (white, white + diode[i] + fet[i], diode[i], fet[i])
            for j, kind in enumerate(kinds):
                p, q, ref = coarse[i][j], fine[i][j], expected[j]
                assert all(math.isfinite(v) and v > 0. for v in (p, q, ref)), (name, f, kind, p, q, ref)
                error, refined, mesh = (10 * math.log10(r) for r in (p/ref, q/ref, p/q))
                print(f"{name} {f:g} Hz {kind} V²/Hz {p:.9e} fine {q:.9e} reference {ref:.9e}"
                      f" error {error:+.6f} dB fine {refined:+.6f} dB mesh {mesh:+.6f} dB")
                assert -limit <= error <= limit and -limit <= refined <= limit, (name, f, kind)
                assert -.1 <= mesh <= .1, (name, f, kind, mesh)


def check_sg13_raw():
    # Check PSP103's signed 1 Hz coefficient against sdint * sfl at both
    # polarities, independently of the typed-law loader and the folded PSD.
    subprocess.run(["cc", "-std=c11", "-O2", HERE / "sg13_raw.c", "-ldl", "-lm",
                    "-o", "sg13_raw"], check=True)
    sys.stdout.flush()
    subprocess.run(["./sg13_raw", ROOT / "osdi/psp103.osdi",
                    ROOT / "decks/ihp_sg13g2_lv_flat.mod"], check=True)


def qualify():
    setup()
    comparator("sky130_strongarm.sp", "Vin", "v(op,on)", ".9", "940p", "100p",
               "--sample-phase", "200p", "--sample-probe", "v(vip)")
    comparator("sg13.sp", "Vvip", "v(outp,outn)", ".6", "850p", "70p",
               "--osdi", ROOT / "osdi/psp103.osdi")
    chop()
    check_sg13_raw()
    print("Chopper PNoise PASS for SKY130 and SG13G2 at 1 and 10 kHz on both meshes")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Qualification requires Python assertions")
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        try:
            qualify()
        except subprocess.CalledProcessError as exc:
            print(f"PDK qualification failed with exit {exc.returncode} from {exc.cmd[0]}",
                  file=sys.stderr)
            raise SystemExit(exc.returncode) from exc
