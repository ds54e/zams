"""SG13G2 QPAC and QPXF against coherent central-difference ngspice-47 transients."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys

zams = sys.argv[1]
here = Path(__file__).resolve().parent
ng = Path("bundle/local/bin/ngspice")
lib = "bundle/osdi/psp103.osdi"
eps = 5e-4


def analysis(cmd, *args):
    argv = [zams, cmd, "--netlist", "dut.sp", "--osdi", lib, *map(str, args)]
    serial = subprocess.check_output([*argv, "--threads", "1"], text=True)
    assert serial == subprocess.check_output([*argv, "--threads", "20"], text=True)
    return list(csv.DictReader(serial.splitlines()))


def response(body, tones, mode, center):
    Path("dut.sp").write_text(body + "\n.end\n")
    rows = analysis("hb", "--tones", ",".join(map(str, tones)), mode, center,
                    "--probe", "v(out)", "--source", "vprobe", "--harmonics", 5)
    frequency = "output_hz" if mode == "--pac" else "input_hz"
    points = {}
    for row in rows:
        a, b = int(row["k1"]), int(row["k2"])
        assert float(row[frequency]) == center + a * tones[0] + b * tones[1]
        points[a, b] = complex(float(row["real"]), float(row["imag"]))
    assert len(rows) == len(points) == 61
    return points


def demod(body, base, fin, outputs):
    # Both copies share ngspice's adaptive timesteps. Interpolation of the
    # large pumps therefore cancels in the central difference at weak sidebands.
    title, *lines = body.splitlines()
    top = [line for line in lines if line.startswith(".")]
    devices = "\n".join(line for line in lines if not line.startswith("."))
    devices = devices.replace("Vprobe src bias 0", f"Vprobe src bias SIN(0 {{delta}} {fin} 0 0 90)")
    samples = 32768
    dt = 1 / (samples * base)
    path = Path("difference.dat")
    path.unlink(missing_ok=True)
    deck = "\n".join([title, *top, ".subckt dut out params: delta=0", devices, ".ends"])
    Path("reference.sp").write_text(deck + f"""
Xplus pos dut delta={eps}
Xminus neg dut delta={-eps}
.option method=gear maxord=2 reltol=1e-7 vntol=1e-11 abstol=1e-15
.control
pre_osdi {lib}
set numdgt=17
set wr_singlescale
tran {dt} {3/base} {2/base} {dt}
let difference = v(pos)-v(neg)
linearize difference
wrdata {path} difference
quit
.endc
.end
""")
    subprocess.run([ng, "-b", "reference.sp"], check=True, stdout=subprocess.DEVNULL)
    rows = [tuple(map(float, line.split())) for line in path.read_text().splitlines()]
    assert samples <= len(rows) <= samples + 1
    rows = rows[:samples]
    for i, (time, _) in enumerate(rows):
        assert abs(time - (2 / base + i * dt)) < 1e-5 * dt
    # The peak phasor's factor of two cancels the central difference's 2 eps.
    return {hz: sum(d * cmath.exp(-1j * math.tau * hz * t) for t, d in rows) / (samples * eps)
            for hz in outputs}


def compare(name, gain, reference):
    assert abs(reference) > 1e-6
    ratio = gain / reference
    db = 20 * math.log10(abs(ratio))
    deg = math.degrees(cmath.phase(ratio))
    print(f"{name} error {db:.5f} dB, {deg:.5f} deg", flush=True)
    assert abs(db) <= 0.1 and abs(deg) <= 1, (name, gain, reference)


mixer = (here.parents[2] / "zams-solve/tests/support/hb-pxf/psp103.sp").read_text()
mixer = mixer.replace("oracle/models", "bundle/oracle/models").replace(
    "Vlo lo 0 SIN(0.55 0.1 16meg)\nVprobe gate lo DC 0",
    "Vlo lo 0 SIN(0.55 0.025 16meg)\nVlo2 bias lo SIN(0 0.019 17meg 0 0 28)"
    "\nVprobe src bias 0").replace("N1 out gate", "N1 out src")

ports = (here / "sg13g2_lna.sp").read_text()
lna = ports.split(".sp lin")[0].replace("P2 out 0 port=2", "Rload out 0 50")
lna = lna.replace("P1 in 0 dc 0.8 port=1",
                  "V1 lo 0 SIN(0.8 AMP1 1g)\nV2 bias lo SIN(0 AMP2 1.025g 0 0 28)"
                  "\nVprobe src bias 0\nRs src in 50")

lna_tones = (1_000_000_000, 1_025_000_000)
lna_center = 981_250_000
for name, body, base, tones, center in [
    ("mixer", mixer, 250_000, (16_000_000, 17_000_000), 8_750_000),
    ("LNA", lna.replace("AMP1", "0.025").replace("AMP2", "0.019"),
     6_250_000, lna_tones, lna_center),
]:
    pac = response(body, tones, "--pac", center)
    bands = [(0, 0), (-1, 0), (1, -1)]
    shifted = [center + a*tones[0] + b*tones[1] for a, b in bands]
    measured = demod(body, base, center, shifted)
    for band, hz in zip(bands, shifted):
        compare(f"{name} QPAC {band}", pac[band], measured[hz])
    # The adjoint's input index reverses the forward conversion's displacement.
    xf = response(body, tones, "--pxf", shifted[-1])
    compare(f"{name} QPXF (-1,1)", xf[-1, 1], measured[shifted[-1]])

# At vanishing first pump, the center-band derivative gives the fixed-wanted
# gain under F2. For equal source and load R, Pav=Vpeak^2/(8R).
Path("dut.sp").write_text(ports)
blocked = analysis("rf", "--engine", "qphb", "--f1", lna_center, "--blocker", lna_tones[1],
                   "--rs", 50, "--rl", 50, "--wanted-dbm", -80, "--start-dbm", -34,
                   "--stop-dbm", -28, "--step-db", 6, "--harmonics", 5)
assert len(blocked) == 2
assert float(blocked[1]["blocker_compression_db"]) > 1e-2
for row in blocked:
    amplitude = math.sqrt(8e-3 * 50) * 10**(float(row["input_dbm"])/20)
    body = lna.replace("AMP1", "1u").replace("AMP2", str(amplitude))
    gain = response(body, lna_tones, "--pac", lna_center)[0, 0]
    delta = 20 * math.log10(2 * abs(gain)) - float(row["blocker_gain_db"])
    print(f'LNA blocker {row["input_dbm"]} dBm, gain error {delta:.6f} dB', flush=True)
    assert abs(delta) <= 1e-4
