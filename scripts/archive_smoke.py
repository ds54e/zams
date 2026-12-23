#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exercise an extracted Zams CLI without an installed PDK or existing profile."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile


CROSSOVER = """CMOS crossover current with an unrelated RC (#811)
.model n nmos level=1 vto=0.5 kp=200u
.model p pmos level=1 vto=-0.5 kp=100u
VDD vdd 0 1.02
VIN in 0 {drive}
MN out in 0 0 n w=100u l=1u
MP out in vdd vdd p w=200u l=1u
VX x 0 1
RX x y 1k
CX y 0 1p
.tran 1u 2u
.assert i(VDD) 500n
.end
"""

INVERTER = """Switching CMOS inverter
.model n nmos level=1 vto=0.4 kp=200u
.model p pmos level=1 vto=-0.4 kp=100u
VDD vdd 0 1.2
VIN in 0 PULSE(0 1.2 1n 100p 100p 2n 5n)
MN out in 0 0 n w=1u l=0.18u
MP out in vdd vdd p w=2u l=0.18u
CL out 0 10f
.tran 10p 10n
.assert v(out) max=5
.end
"""

RC = """RC low-pass filter
Vin in 0 PULSE(0 1 0 10n 10n 5u 10u)
R1 in out 1k
C1 out 0 1n
.tran 100n 5u
.print tran v(out)
.end
"""


def smoke(binary, work, home):
    env = dict(os.environ, HOME=home, USERPROFILE=home)
    env.pop("ZAMS_OSDI_DIR", None)

    def run(*args, code=0):
        result = subprocess.run([binary, *args], cwd=work, env=env, capture_output=True,
                                encoding="utf-8", timeout=60)
        if result.returncode != code:
            raise SystemExit(f"{args}: expected {code}, got {result.returncode}\n"
                             f"{result.stderr}\n{result.stdout[:400]}")
        return result

    version = run("--version").stdout.strip()
    if not re.fullmatch(r"zams \d+\.\d+\.\d+", version):
        raise SystemExit(f"Unexpected version: {version}")
    if json.loads(run("demo", "--json").stdout)["schema"] != "zams.result/1":
        raise SystemExit("Unexpected demo schema")

    for drive, violation in (("PWL(0 -5 1u 6 2u 6)", True), ("0", False)):
        (work / "peak.sp").write_text(CROSSOVER.format(drive=drive), encoding="ascii")
        report = run("sim", "--soa", "--netlist", "peak.sp", code=int(violation))
        if json.loads(report.stdout)["violated"] is not violation:
            raise SystemExit(f"Wrong SOA verdict for {drive}: {report.stdout}")
        direct = run("peak.sp", code=int(violation))
        if violation and ".assert" not in direct.stderr:
            raise SystemExit(f"Missing assertion diagnostic: {direct.stderr}")

    (work / "inverter.sp").write_text(INVERTER, encoding="ascii")
    inverter = json.loads(run("sim", "--soa", "--netlist", "inverter.sp").stdout)
    if inverter["violated"] is not False or abs(inverter["value"] - 1.2) > 0.01:
        raise SystemExit(f"Wrong switching inverter verdict: {inverter}")

    (work / "rc.sp").write_text(RC, encoding="ascii")

    def trace(threads):
        return run("sim", "--netlist", "rc.sp", "--probe", "v(out)", "--threads", threads).stdout

    reference = trace("1")
    if "v(out)" not in reference or len(reference.splitlines()) < 50 or trace("4") != reference:
        raise SystemExit("Missing RC samples or different 1T and 4T traces")
    print(f"{version} archive smoke passed (demo, #811, RC 1T = 4T)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zams", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work, tempfile.TemporaryDirectory() as home:
        smoke(args.zams.resolve(strict=True), Path(work), home)
