"""N=4 SG13G2 reference-noise transfer, closed-loop Icarus/Zams oracle.

Run with ZAMS_OSDI_DIR at the bundle root. Four random-phase input bins
are coherent in 128 reference periods. The device white floor is present
in cosim at 0.1 scale. Use its square for the filter and shooting noise tables.
"""
import cmath
import json
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile

from fixture import CLI, HERE, ROOT, white_model
LIB = ROOT / "osdi/psp103.osdi"
N = 128
FREF = 1 / 1680e-12


def run(*args):
    return subprocess.check_output([CLI, *args], text=True)


def generate():
    white_model()
    deck = (HERE / "sg13_pll.sp.in").read_text().replace(
        "@DEVICES@", str(HERE.parent / "silicon_corpus/devices.inc"))
    Path("pll.sp").write_text(deck)
    rng = random.Random(83)
    phases = [rng.random() * math.tau for _ in range(4)]
    delays = [round(sum(24 * math.sin(math.tau * i * k / N + p)
                        for k, p in enumerate(phases, 1))) for i in range(-48, N)]
    lines = ["initial begin"]
    last = 0
    for i, d in enumerate(delays):
        lines.append(f"#{(840 if not i else 1280)+d-last} refclk = 1; #400 refclk = 0;")
        last = d
    lines.append("end")
    sv = (HERE / "sg13_pll.sv.in").read_text()
    Path("pll.sv").write_text(sv.replace("@REFERENCE@", "\n".join(lines)))
    return deck, delays[-N:]


def ring(deck, bias):
    body = deck[:deck.index("* Matched")] + f"Vctrl ctrl 0 {bias}\n" + deck[deck.index("* Unity-gain"):]
    return body.replace("296000p", "12000p")


def frequency(deck, bias):
    Path("ring.sp").write_text(ring(deck, bias))
    data = run("sim", "--netlist", "ring.sp", "--probe", "v(y)", "--osdi", LIB)
    rows = [list(map(float, s.split(","))) for s in data.splitlines()[1:]]
    t = [a + (b-a)*(.55-u)/(w-u) for (a, u), (b, w) in zip(rows, rows[1:])
         if u < .55 <= w and a > 2e-9]
    return (len(t)-1)/(t[-1]-t[0])


def phase_noise(deck, grid):
    # For autonomous shooting replace the start enable by a narrow kick.
    body = ring(deck, 1.096).replace("PWL(0 0 15p 0 20p 1.2)",
                                     "1.2\nIkick 0 x PWL(0 0 2p 0 3p 100u 15p 100u 16p 0)")
    Path("free.sp").write_text(body)
    rows = run("pss", "--pnoise", "--autonomous", "--netlist", "free.sp",
               "--osdi", LIB, "--probe", "v(y)", "--period", "420p", "--frequency",
               ",".join(map(str, grid)), "--top-k", "0", "--threads", "1")
    return [2 * 10**(float(r.split(",")[1])/10) * .1**2 for r in rows.splitlines()[1:]]


def power(x, k):
    return 2 * abs(sum(v * cmath.exp(-1j*math.tau*i*k/len(x))
                       for i, v in enumerate(x))/len(x))**2


def check():
    deck, delays = generate()
    kv = (frequency(deck, 1.10)-frequency(deck, 1.08))/.02
    run("cosim", "--netlist", "pll.sp", "--sv", "pll.sv", "--top", "pll",
        "--connect", HERE.parent / "cosim/psp103/pll.json", "--osdi", LIB,
        "--threads", "1", "--digital-backend", "icarus", "--wave-out", "wave.zwf",
        "--event-log", "ev", "--noise-fmax", "20g", "--noise-scale", "0.1",
        "--noise-seed", "83")
    edges = [int(t.split('.')[0])+int(t.split('.')[1], 16)*2**-64
             for t, d, p, v in map(str.split, Path("ev").read_text().splitlines())
             if (d, p, v) == ("a2d", "feedback", "1")]
    assert len(edges) >= 4*N
    tie = [x-420*i for i, x in enumerate(edges[-4*N:])]
    assert max(tie)-min(tie) < 420, "not locked"
    # Endpoint zeros give unit trapezoid weight to each interior tone.
    df = FREF/N
    f = [k*df for k in range(1, 21)]
    grid = [df/2, *f]
    sr = [0.] + [power(delays, k)*(math.tau*FREF*1e-12)**2/df
                 for k in range(1, len(f)+1)]
    sr[1] *= 4/3  # left half-bin at the integration boundary
    spec = dict(n=4, fref_hz=FREF, icp_a=120e-6, kvco_hz_per_v=kv,
                offsets_hz=grid, s_ref=sr, s_vco=phase_noise(deck, grid), s_icp=[0.]*len(grid),
                s_vf=[], z_ohm=[])
    for hz in grid:
        z = 2000/(1+1j*math.tau*hz*2000*500e-15)
        spec["s_vf"].append(4 * 1.380649e-23 * 300.15 * z.real * .1**2)
        spec["z_ohm"].append([z.real, z.imag])
    Path("budget.json").write_text(json.dumps(spec))
    budget = json.loads(run("rf", "--pll-noise", "budget.json", "--json"))["summary"]
    predicted = budget["rms_jitter_s"]*1e12
    actual = math.sqrt(sum(power(tie, k) for k in range(1, 21)))
    print("Kvco Hz/V", kv, "unity Hz", budget["unity_gain_hz"],
          "budget ps", predicted, "measured ps", actual)
    assert abs(predicted/actual-1) <= .10


with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    check()
