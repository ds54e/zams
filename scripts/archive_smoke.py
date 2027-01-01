#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exercise an extracted Zams CLI without an installed PDK or existing profile."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
SCHEMA = "zams.result/3"
TARGETS = ("linux-x86_64", "linux-aarch64", "macos-aarch64", "windows-x86_64")
DIVIDER = ROOT / "crates/zams-cli/examples/divider.sp"
DIVIDER_CSV = "source_value,v(out)\n0,0\n2,1\n2,1\n1,0.5\n0,0\n"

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


def result(output, command):
    try:
        report = json.loads(output)
    except ValueError as exc:
        raise SystemExit(f"{command}: invalid JSON: {exc}") from exc
    if not isinstance(report, dict) or report.get("schema") != SCHEMA:
        raise SystemExit(f"{command}: expected {SCHEMA}")
    return report


def smoke(binary, work, home, expected_sha, digest_target=None):
    if not re.fullmatch(r"[0-9a-fA-F]{40}", expected_sha) or expected_sha == "0" * 40:
        raise SystemExit("Expected a nonzero 40-hex commit SHA")
    env = dict(os.environ, HOME=home, USERPROFILE=home)
    env.pop("ZAMS_OSDI_DIR", None)
    env.pop("ZAMS_CACHE_DIR", None)

    def run(*args, code=0):
        result = subprocess.run([binary, *args], cwd=work, env=env, capture_output=True,
                                encoding="utf-8", timeout=60)
        if result.returncode != code:
            raise SystemExit(f"{args}: expected {code}, got {result.returncode}\n"
                             f"{result.stderr}\n{result.stdout[:400]}")
        return result

    version = run("--version").stdout.rstrip("\n")
    expected = "zams " + (ROOT / "VERSION").read_text(encoding="ascii")
    if version != expected:
        raise SystemExit(f"Unexpected version: {version!r}, expected {expected!r}")
    demo = result(run("demo", "--json").stdout, "demo")
    if demo.get("git_sha") != expected_sha:
        raise SystemExit(f"Unexpected demo git_sha: {demo.get('git_sha')!r}, expected {expected_sha}")
    doctor = result(run("pdk", "doctor", "--json").stdout, "pdk doctor")
    summary = doctor.get("summary")
    if (not isinstance(summary, dict) or summary.get("ok") is not False
            or summary.get("error") != "no OSDI engines installed"):
        raise SystemExit(f"Unexpected empty-home doctor report: {summary!r}")

    # The DC sweep uses only two equal resistors and a voltage source. Hash
    # the CLI's actual CSV, with universal newlines and no host metadata.
    def divider(threads):
        return run("dc", "--netlist", DIVIDER, "--probe", "v(out)", "--threads", threads).stdout

    csv = divider("1")
    if csv != DIVIDER_CSV:
        raise SystemExit(f"Unexpected divider sweep: {csv!r}")
    if digest_target:
        for threads in ("4", "8"):
            if divider(threads) != csv:
                raise SystemExit(f"Different 1T and {threads}T divider sweeps")

    for drive, violation in (("PWL(0 -5 1u 6 2u 6)", True), ("0", False)):
        (work / "peak.sp").write_text(CROSSOVER.format(drive=drive), encoding="ascii")
        report = run("sim", "--soa", "--netlist", "peak.sp", code=int(violation))
        if json.loads(report.stdout)["violated"] is not violation:
            raise SystemExit(f"Wrong SOA verdict for {drive}: {report.stdout}")
        direct = run("peak.sp", code=int(violation))
        if violation and ".assert" not in direct.stderr:
            raise SystemExit(f"Missing assertion diagnostic: {direct.stderr}")

    (work / "inverter.sp").write_text(INVERTER, encoding="ascii")
    erc = result(run("check", "--erc", "inverter.sp", "--json").stdout, "check --erc")
    if erc.get("status") != "PASS" or erc.get("verdict") != "PASS":
        raise SystemExit(f"Inverter ERC did not pass: {erc}")
    inverter = json.loads(run("sim", "--soa", "--netlist", "inverter.sp").stdout)
    if inverter["violated"] is not False or abs(inverter["value"] - 1.2) > 0.01:
        raise SystemExit(f"Wrong switching inverter verdict: {inverter}")

    (work / "rc.sp").write_text(RC, encoding="ascii")

    def trace(threads):
        return run("sim", "--netlist", "rc.sp", "--probe", "v(out)", "--threads", threads).stdout

    reference = trace("1")
    if "v(out)" not in reference or len(reference.splitlines()) < 50 or trace("4") != reference:
        raise SystemExit("Missing RC samples or different 1T and 4T traces")
    if digest_target:
        digest = hashlib.sha256(csv.encode("ascii")).hexdigest()
        Path(f"cross-os-digest-{digest_target}.txt").write_bytes(f"{digest}  {digest_target}\n".encode("ascii"))
        print(f"Divider DC 1T = 4T = 8T: {digest}  {digest_target}")
    print(f"{version} archive smoke passed (demo, doctor, ERC, divider, #811, RC 1T = 4T)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zams", type=Path, required=True)
    parser.add_argument("--expected-sha", required=True, help="exact Git commit used to build the CLI")
    parser.add_argument("--digest-target", choices=TARGETS, help="also emit a cross-OS divider digest")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work, tempfile.TemporaryDirectory() as home:
        smoke(args.zams.resolve(strict=True), Path(work), home, args.expected_sha, args.digest_target)
