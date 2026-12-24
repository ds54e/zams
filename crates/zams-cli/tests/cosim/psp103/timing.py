"""Independent ngspice-47 replay of the SAR decision at 3.25 ns."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from replay import replay

root = Path(__file__).resolve().parent
bundle = Path(sys.argv[2]).resolve()
pins = root / "sar.json"
deck = (root / "sar.sp").read_text().replace("@MODELS@", str(bundle / "decks/ihp_sg13g2_lv_flat.mod"))
deck = deck.replace("@DEVICES@", str(root.parent.parent / "silicon_corpus/devices.inc"))
deck = deck.replace(".tran", "Vsample sample 0 PWL(0 0 3249.5p 0 3250.5p 1)\n.tran")
source = (root / "sar.sv").read_text().replace("module sar(", "module sar(input wire sample, ")
mapping = json.loads(pins.read_text())
mapping["structure"]["timing_max_step_ps"] = 0.1
mapping["structure"]["ports"]["a2d"].append(dict(port="sample", node="sample",
                                                ref_node="0", vdiff_low=0.4, vdiff_high=0.5))
# Measured loaded arrival in ps, plus 397 fs beyond the available setup interval.
limit = 3250 - 3031.057733 + 0.397
mapping["checks"] = dict(setup_hold=[dict(name="sar", clock="sample", data="cmp", setup_ps=limit)])

for loaded in (False, True):
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        netlist = work / "dut.sp"
        netlist.write_text(deck if loaded else deck.replace("Ccmp cmp 0 5f\n", ""))
        (work / "sar.sv").write_text(source)
        (work / "map.json").write_text(json.dumps(mapping))
        proc = subprocess.run([sys.argv[1], "cosim", "dut.sp", "sar.sv", "--top", "sar",
                               "--connect", "map.json", "--digital-backend", "icarus",
                               "--osdi", bundle / "osdi/psp103.osdi"], cwd=work, text=True,
                              capture_output=True)
        assert proc.returncode == int(loaded), proc
        assert "SAR code 101" in proc.stdout
        results = dict(s.split(" = ", 1) for s in proc.stdout.splitlines() if " = " in s)
        slack = float(results["timing_sar_physical_setup_slack_s"]) * 1e12
        oracle, error = replay(bundle, netlist, pins, work / "cosim.events", work)
        reference = 3250 - max(t for t, _ in oracle if t < 3250) - limit
        print(f"Ccmp={'5f' if loaded else 'absent'} code=101 slack_ps={slack:.6f} ngspice_ps={reference:.6f}")
        assert error <= 0.05 and abs(slack - reference) <= 0.05
        assert (slack < 0) == (reference < 0) == loaded
        if loaded:
            assert abs(slack + 0.397) < 0.0005
