"""Independent DFT and shooting oracles for the loaded SG13G2 mixer."""
import cmath
import csv
import math
import re
import subprocess
import sys
from pathlib import Path

zams, bundle = map(Path, sys.argv[1:])
ngspice = bundle / "local/bin/ngspice"
library = bundle / "osdi/psp103.osdi"
assert "ngspice-47" in subprocess.check_output([ngspice, "--version"], text=True)
model = (bundle / "oracle/models/ihp_sg13g2_lv_flat_tt.mod").read_text()
# Disable only flicker on the TT card, retaining the native white-noise laws.
Path("white.mod").write_text(re.sub(r"\b(nf[abc](?:edge)?lw)=\S+", r"\1=0", model))
fixture = Path(__file__).resolve().parents[3] / "zams-solve/tests/support/hb-pxf/psp103.sp"
f0 = 2**24
fout = 1.25 * f0
core = fixture.read_text().replace("oracle/models/ihp_sg13g2_lv_flat_tt.mod", "white.mod")
core = core.replace("16meg", str(f0)) + "\nEbuf tap 0 out 0 1\nRs tap input 50\nRl filtered 0 50\n"
primitive = core + "Rfilter input mid 30\nLfilter mid filtered 0.75u\n"
with Path("filter.s2p").open("w") as data:
    print("# Hz S RI R 50", file=data)
    for hz in [0] + [10**(3 + 0.06*i) for i in range(1, 101)]:
        z = 30 + 1j * math.tau * hz * 0.75e-6
        r, t = z / (100 + z), 100 / (100 + z)
        print(hz, r.real, r.imag, t.real, t.imag, t.real, t.imag, r.real, r.imag, file=data)
Path("hb.sp").write_text(core + f'Yfilter input 0 filtered 0 nport file="filter.s2p"\n.hb {f0} 31\n')
Path("shoot.sp").write_text(primitive + f".tran {1/(512*f0)} {1/f0}\n")


def analysis(cmd, file, *args):
    argv = [zams, cmd, "--netlist", file, "--osdi", library, "--probe", "v(filtered)",
            "--frequency", str(fout), *args]
    return subprocess.check_output(argv, text=True)


def hb(*args):
    serial = analysis("hb", "hb.sp", *args, "--threads", "1")
    assert serial == analysis("hb", "hb.sp", *args, "--threads", "20")
    return list(csv.DictReader(serial.splitlines()))


point, = hb("--pxf", "--source", "vprobe", "--sideband", "-1")
gain = complex(float(point["real"]), float(point["imag"]))
noise = hb("--pnoise", "--top-k", "9999")
total = float(noise[0]["output_psd"])
powers = [float(row["contributor_psd"]) for row in noise]
pairs = {(row["contributor"], int(row["sideband"])) for row in noise}
assert powers == sorted(powers, reverse=True) and len(pairs) == len(noise)
assert {("n1", -1), ("yfilter", 0)} <= pairs and abs(sum(powers)/total - 1) < 2e-12
shoot, = csv.DictReader(analysis("pss", "shoot.sp", "--pnoise", "--period", str(1/f0)).splitlines())
noise_db = 10 * math.log10(total / float(shoot["output_psd"]))

# Central difference of the cosine probe. Four pump periods contain five output cycles.
samples = 2048
dt = 1/(samples*f0)
delta = 0j
for sign in [1, -1]:
    drive = f"Vprobe gate lo SIN(0 {sign*1e-4} {fout-f0} 0 0 90)"
    deck = primitive.replace("Vprobe gate lo DC 0", drive)
    data = Path(f"dft{sign}.dat")
    Path("ng.sp").write_text(deck + f""".control
pre_osdi {library}
set numdgt=17
set wr_singlescale
tran {dt} {12/f0} 0 {dt}
linearize v(filtered)
wrdata {data} v(filtered)
quit
.endc
.end
""")
    subprocess.run([ngspice, "-b", "ng.sp"], stdout=subprocess.DEVNULL, check=True)
    records = data.read_text().splitlines()[8*samples:12*samples]
    assert len(records) == 4*samples
    for line in records:
        time, volts = map(float, line.split())
        delta += sign * volts * cmath.exp(-1j * math.tau * fout * time)
ratio = gain / (delta / (1e-4 * 4*samples))
gain_db = 20 * math.log10(abs(ratio))
print(f"PSP103 + S2P: PXF error {gain_db:.6f} dB, shooting PNoise error {noise_db:.6f} dB")
assert abs(gain_db) <= 0.1 and abs(cmath.phase(ratio)) <= 0.01 and abs(noise_db) <= 0.1
