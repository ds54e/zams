"""Reproduce the StrongARM checks and report each chopper qualification error."""
import json
import math
import os
import re
from pathlib import Path
import subprocess
import tempfile

from fixture import CLI, HERE, ROOT, white_model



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


def chop():
    def psd(body, *args):
        Path("switch.sp").write_text(body)
        data = run("pss", "--pnoise", "--netlist", "switch.sp", "--period", "1u",
                   "--frequency", "1k,10k", "--probe", "v(out)", "--readout", "average", *args)
        return [float(s.split(",")[1]) for s in data.splitlines()[1:]]

    ideal = HERE / "chopper_ideal.sp"
    dc = run("noise", "--netlist", ideal, "--probe", "v(x)", "--source", "Iin", "--start", "1")
    k = float(dc.splitlines()[1].split(",")[1]) - psd(ideal.read_text())[0]
    for name in ("ideal.sp", "sky130.sp", "sg13.sp.in"):
        body = (HERE / ("chopper_"+name)).read_text().replace("%ROOT%", str(ROOT))
        body = body.replace("%DEVICES%", str(HERE.parent / "silicon_corpus/devices.inc"))
        try:
            white = psd(body)
            actual = psd(body, "--flicker")
            fine = psd(body.replace(".tran 1n 2u 0 1n", ".tran .5n 2u 0 .5n"), "--flicker")
        except subprocess.CalledProcessError as e:
            if e.returncode != 5:
                raise
            print(name, "INCONCLUSIVE")
            continue
        error = [10*math.log10(p/(w+.8526*k/1e6)) for p, w in zip(actual, white)]
        mesh = [10*math.log10(p/q) for p, q in zip(actual, fine)]
        print(name, "error dB", error, "mesh dB", mesh)


with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    setup()
    comparator("sky130_strongarm.sp", "Vin", "v(op,on)", ".9", "940p", "100p",
               "--sample-phase", "200p", "--sample-probe", "v(vip)")
    comparator("sg13.sp", "Vvip", "v(outp,outn)", ".6", "850p", "70p",
               "--osdi", ROOT / "osdi/psp103.osdi")
    chop()
