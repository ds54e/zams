"""End-to-end tests for the one-sided PSD and the clocked current process."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report

zams, case, bundle = sys.argv[1:]
tests = Path(__file__).resolve().parents[1]


def run(deck, *args, error=None):
    if args[0] == "pnoise":
        args = ("pss", "--pnoise", *args[1:])
    Path("bench.sp").write_text(deck)
    p = (subprocess.run if args[0] == "sim" else run_report)([zams, *args, "--netlist", "bench.sp"], capture_output=True, text=True)
    if error:
        assert p.returncode and not p.stdout and error in p.stderr, p
    else:
        assert p.returncode == 0, p.stderr
    return p.stdout


def replay(deck, *args):
    text = run(deck, *args, "--threads", "1")
    assert text == run(deck, *args, "--threads", "20")
    return text


def spectrum(deck, *args):
    data = json.loads(replay(deck, *args, "--json"))
    rows = list(csv.DictReader(run(deck, *args).splitlines()))
    assert len(data["rows"]) == len(rows) > 0
    for row, values in zip(rows, data["rows"]):
        assert list(row) == data["columns"] and len(row) == len(values)
        for name, value in zip(row, values):
            if isinstance(value, str):
                assert row[name] == value
            else:
                assert float(row[name]) == value
                row[name] = value
    return rows


def mixer():
    # The pump is clamped, so its nonlinear load cannot alter the transfer.
    # The amplitude 1 + 0.5 sin(wt) has squared Fourier magnitudes 1, 1/16, 1/16.
    Path("noise.va").write_text("""module load(inout electrical out,ctrl);
analog begin
  I(ctrl) <+ V(ctrl)*V(ctrl);
  I(out) <+ flicker_noise(1e-14*V(ctrl)*V(ctrl),1);
end endmodule""")
    spice = """Pumped flicker
V1 ctrl ref sin(0 .5 1)
Vref ref 0 1
R1 out 0 1k
.tran 0.00390625 1
.hb 1 5
.hbnoise v(out) lin 2 0.1 0.2 flicker=yes
.pnoise v(out) lin 2 0.1 0.2 flicker=yes"""
    spectre = """simulator lang=spectre
V1 (ctrl ref) vsource type=sine ampl=0.5 freq=1
Vref (ref 0) vsource dc=1
R1 (out 0) resistor r=1k
t tran step=0.00390625 stop=1
h hb fund=1 harms=5
hn (out 0) hbnoise start=0.1 stop=0.2 lin=1 flicker=yes
pn (out 0) pnoise start=0.1 stop=0.2 lin=1 flicker=yes"""
    white = 4 * 1.380649e-23 * 300.15 * 1000
    for engine in (["hb"], ["pnoise", "--period", "1"]):
        args = [*engine, "--typed-vams", "noise.va"]
        rows = spectrum(spice, *args)
        assert rows == spectrum(spectre, *args)
        assert [row["frequency_hz"] for row in rows] == [0.1, 0.2]
        for row in rows:
            f = row["frequency_hz"]
            expected = white + 1e-8 * (1/f + (1/(1-f) + 1/(1+f))/16)
            assert math.isclose(row["output_psd"], expected, rel_tol=1e-10)
        run(spice, *args, "--frequency", "0.1,1", "--json", error="singular")
        run(spice, *args, "--top-k", "2", error="totals")
        run(spice.replace("yes", "no"), *args, "--flicker", error="conflicts")
    pnoise = spice.replace(".hbnoise v(out) lin 2 0.1 0.2 flicker=yes", "")
    assert run(pnoise, "pnoise", "--engine", "hb", "--typed-vams", "noise.va") == run(
        spice, "hb", "--typed-vams", "noise.va")
    # An unfiltered resistor has unbounded sampled white noise. Keep its
    # conductance without the thermal source to isolate the flicker aliases.
    sampled = [*args, "--frequency", "0.1", "--readout", "sampled"]
    run(spice, *sampled, error="direct white noise feedthrough")
    noiseless = spice.replace("R1 out 0 1k", "G1 out 0 out 0 1m")
    # Strobing sees unit amplitude at each endpoint and folds all signed aliases.
    row, = spectrum(noiseless, *sampled)
    expected = 1e-8 * sum(1/abs(0.1+k) for k in range(-128, 128))
    assert math.isclose(row["output_psd"], expected, rel_tol=1e-10)


def oscillator():
    deck = (tests / "analysis/leeson_rlc.sp").read_text().replace(
        ".end", "Bquadrature ctrl 0 V=15*i(Vsense)")
    Path("noise.va").write_text("""module load(inout electrical tank,ctrl);
analog I(tank) <+ flicker_noise(1e-18*(2+V(ctrl))*(2+V(ctrl)),1); endmodule""")
    args = ["--typed-vams", "noise.va", "--flicker", "--frequency", "1,10"]
    shoot = spectrum(deck + "\n.pnoise v(tank) lin 2 1 10 flicker=yes", "pnoise",
                     "--autonomous", "--typed-vams", "noise.va")
    hb = "\n".join(line for line in deck.splitlines() if not line.startswith("Ikick"))
    balance = spectrum(hb + "\n.hb auto 50meg 7 v(tank)", "hb", "--pnoise", *args)
    for rows in (shoot, balance):
        a, b = rows
        assert math.isclose(a["flicker_phase_psd"]/b["flicker_phase_psd"], 1000, rel_tol=1e-5)
        assert math.isclose(a["l_dbc_per_hz"], 10*math.log10(a["phase_psd"]/2))
    assert math.isclose(shoot[0]["phase_psd"], balance[0]["phase_psd"], rel_tol=1e-4)


def transient():
    Path("noise.va").write_text("""module load(inout electrical out);
analog I(out) <+ flicker_noise(1e-14,1); endmodule""")
    base = "Flicker\nR1 out 0 1k\n.tran 1u 16.384m"
    spice = base + "\n.trannoise fmax=500k seed=31 flicker=yes"
    spectre = """simulator lang=spectre
R1 (out 0) resistor r=1k
t tran step=1u stop=16.384m noisefmax=500k noiseseed=31 noiseflicker=yes"""
    args = ["sim", "--typed-vams", "noise.va", "--probe", "v(out)"]
    trace = replay(spice, *args, "--save-state", "state", "--save-at", "8ms")
    assert trace == run(spectre, *args)
    assert trace == run(base, *args, "--noise-fmax", "500k", "--noise-seed", "31", "--noise-flicker")
    tail = run(spice, *args, "--threads", "20", "--restart", "state").splitlines()[1:]
    assert tail and tail == trace.splitlines()[-len(tail):]
    report = json.loads(run(spice, *args, "--json"))
    assert report["runs"][0]["trannoise"] == dict(seed=31, scale=1, fmax_hz=500000, flicker=True)
    x = [float(row["v(out)"]) for row in csv.DictReader(trace.splitlines())]

    # For S(f)=A/f the variance of increments grows by 2 A ln(10) per decade.
    def variance(lag):
        return sum((a-b)**2 for a, b in zip(x, x[lag:])) / (len(x)-lag)

    assert math.isclose(variance(128)-variance(2), 2e-8*math.log(64), rel_tol=0.15)
    run(base, *args, "--noise-flicker", error="fmax")
    run(spice.replace("yes", "no"), *args, "--noise-flicker", error="conflicts")


def sg13g2():
    root = Path(bundle).resolve(strict=True)
    fixture = tests.parents[1] / "zams-solve/tests/support/hb-pxf/psp103.sp"
    deck = fixture.read_text().replace("oracle/models/", f"{root}/oracle/models/")
    deck += "\n.hb 16meg 31\n.tran 122.0703125p 62.5n"
    args = ["--probe", "v(out)", "--osdi", root/"osdi/psp103.osdi"]
    hb = spectrum(deck, "hb", "--pnoise", "1k,10k", "--flicker", *args)
    shoot = spectrum(deck, "pnoise", "--period", "62.5n", "--frequency", "1k,10k", "--flicker", *args)
    for a, b in zip(hb, shoot):
        assert math.isclose(a["output_psd"], b["output_psd"], rel_tol=1e-5)
    assert 9.8 < hb[0]["output_psd"]/hb[1]["output_psd"] < 10.1
    noisy = replay(deck, "sim", "--noise-fmax", "256meg", "--noise-flicker", *args)
    assert noisy != run(deck, "sim", *args)


if case == "sg13g2":
    sg13g2()
else:
    diode = (tests / "analysis/pnoise_flicker.sp").read_text()
    point, = spectrum(diode, "pnoise", "--probe", "v(out)", "--period", "1",
                      "--frequency", "0.1", "--flicker")
    q = 1.602176634e-19
    rd = 1.380649e-23 * 300.15 / (q * 1e-3)
    assert math.isclose(point["output_psd"], rd**2 * (2*q*1e-3 + 1e-23/0.1), rel_tol=1e-4)
    mixer()
    oscillator()
    transient()
