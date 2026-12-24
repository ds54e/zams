"""Probe the largest tracking cell from the tier-3 SKY130 SAR.

Pass the CLI, extended sky130A PDK and fromscratch-va directories.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from fixture import CLI, HERE, ROOT

pdk, sar = (Path(arg).resolve() for arg in sys.argv[2:])
front = (HERE.parent / "cosim/open_pdk/sky130_sar.sp").read_text().split("* Use 0.3")[0]
front = front.replace("@PDK@", str(pdk)).replace("@OSDI@", str(ROOT / "osdi"))
# Keep the original bottom-plate switches and MIM model. The top plate is
# grounded and the track gate remains on for the entire sampling interval.
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp) / "tracking.sp"
    path.write_text(front + f"""
.include "{sar}/schematic/cdac.spice"
.options scale=1e-6 abstol=1e-11
Vdd vdda 0 1.8
Vin in 0 0.9
Xcell 0 in vdda 0 vdda 0 vdda 0 0 vdda bitcell0
.tran 2p 1n 0 2p
.end
""")
    results = []
    for workers in (1, 4, 8, 12, 20):
        data = subprocess.check_output([
            CLI, "noise", "--netlist", path, "--sample-phase", "1n",
            "--probe", "v(xcell.xc.a)", "--threads", str(workers), "--json"])
        sample = json.loads(data)["summary"]
        assert abs(sample["nominal"]-.9) < 1e-6 and sample["sigma_v"] > 0
        assert sample["mesh_change"] <= .02
        results.append(sample)
    assert all(sample == results[0] for sample in results)
    print(results[0])
