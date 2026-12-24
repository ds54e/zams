"""Estimate equivalent input noise from 2,000 independent decisions."""
import json
import os
from pathlib import Path
from statistics import NormalDist
import subprocess
import sys
import tempfile

CLI = Path(sys.argv[1]).resolve()
DECK = """* Differential preamplifier with a 4 mV decision threshold
Vin in 0 {vin}
Voff ref 0 .004
G1 0 out in ref .01
R1 out 0 1k
C1 out 0 100f
.tran 5p 1.2n 0 5p
.end
"""


def run(vin, command, *args):
    Path("pre.sp").write_text(DECK.format(vin=vin))
    return subprocess.check_output([CLI, command, "--netlist", "pre.sp", "--probe",
                                    "v(out)", *args], text=True)


with tempfile.TemporaryDirectory() as tmp:
    os.chdir(tmp)
    result = json.loads(run(.002, "noise", "--comparator", "--source", "Vin",
                            "--strobe", "1.1n", "--regen-tau", "100p", "--json"))["summary"]
    slope = 0.
    for i, x in enumerate([-20e-6, -10e-6, 10e-6, 20e-6]):
        rows = run(.004 + x, "mc", "--analysis", "tran", "--runs", "500",
                   "--threads", "12", "--noise-seed", str(173+i), "--noise-fmax", "50g")
        decisions = [line.split(",") for line in rows.splitlines()[1:]]
        assert len(decisions) == 500 and all(r[1] == "ok" for r in decisions)
        p = sum(float(r[2]) > 0 for r in decisions) / len(decisions)
        slope += x * NormalDist().inv_cdf(p) / (2*(10e-6**2 + 20e-6**2))
    print("probit sigma", 1/slope, "adjoint", result["input_sigma_v"])
    assert abs(result["input_sigma_v"]*slope - 1) <= .078
