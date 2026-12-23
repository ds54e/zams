#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""M32 CMC regression matrix. Live reference files are <case>.csv in CLI units."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile

FAMILIES = [
    ("bsimcmg", "bsimcmg_va", 60), ("asmhemt", "asmhemt", 18),
    ("mvsg", "mvsg_cmc", 17), ("hisimhv", "hisimhv_va", 30), ("bsimimg", "bsimimg", 25),
]
FLOORS = {"dc": 1e-9, "sim": 1e-9, "ac": 1e-12, "noise": 1e-30}


def cases():
    for family, descriptor, count in FAMILIES:
        for i in range(count):
            yield dict(case=f"{family}_{i:02}", family=family, descriptor=descriptor,
                       mode=list(FLOORS)[i % 4], temp=(-40, 27, 125)[i % 3],
                       sign=1 if family in ("asmhemt", "mvsg") or (i//4+i)%2 == 0 else -1,
                       sh=(i//4) % 2, nqs=(i//8+i//4) % 2, tnoi=(i//3) % 2, point=i)


def fixture(c, mock):
    f, sign, i = c["family"], c["sign"], c["point"]
    sh, nqs, tnoi = c["sh"], c["nqs"], c["tnoi"]
    gan = f in ("asmhemt", "mvsg")
    if f == "bsimcmg":
        c["nfin"] = (1, 2, 3, 4, 20)[i // 12]
        if nqs and i >= 24:
            c["nqs"] = nqs = 2
    vd = (1, 25, 100)[i % 3] if gan or f == "hisimhv" else (.1, .4, .7)[i % 3]
    vg = (-8, -4, 0, 2, 1)[i % 5] if gan else 5 if f == "hisimhv" else .7
    model = f"type={sign} shmod={sh} nqsmod={nqs} tnoimod={tnoi}"
    instance = f"nfin={c['nfin']} l=20n" if f == "bsimcmg" else ""
    if not mock:
        if f == "asmhemt":
            model = f"shmod={sh} trapmod={nqs}"
        elif f == "mvsg":
            model = f"rth={25*sh} trapselect={nqs}"
        elif f == "hisimhv":
            model = f"type={sign} conqs={nqs}"
            instance = f"coselfheat={sh}"
    body = (-.2 if i % 2 else .2) if f in ("bsimimg", "bsimcmg") else 0
    gate = sign * vg
    analysis = {"dc": f".dc Vg {gate-.1} {gate+.1} .1", "ac": ".ac lin 3 1e6 3e6",
                "noise": ".noise v(d) Vg lin 3 1e6 3e6", "sim": ".tran 10p 100p"}[c["mode"]]
    drive = f"pulse({gate} {gate+.1} 20p 10p 10p 30p 200p)" if c["mode"] == "sim" else f"{gate} ac 1"
    return f"""* CMC {c['case']}
.model dut {c['descriptor']} {model}
Vdd supply 0 {sign*vd}
Vg g 0 {drive}
Vb b 0 {body}
Rd supply d 100
N1 d g 0 b dut {instance}
{analysis}
.end
"""


def read_table(text, mode):
    reader = csv.reader(io.StringIO(text))
    header = next(reader, [])
    columns = {"dc": ["source_value", "v(d)"], "sim": ["time_s", "v(d)"],
               "ac": ["frequency_hz", "real(v(d))", "imag(v(d))"],
               "noise": ["frequency_hz", "output_psd", "input_psd"]}[mode]
    if header[:len(columns)] != columns:
        raise ValueError(f"expected {columns}, got {header}")
    rows = [[float(x) for x in row[:len(columns)]] for row in reader]
    if not rows or any(len(row) != len(columns) or not all(map(math.isfinite, row)) for row in rows):
        raise ValueError("invalid or empty table")
    if mode == "noise" and any(min(row[1:]) < 0 for row in rows):
        raise ValueError("negative PSD")
    return rows


def compare(actual, reference, mode):
    if len(actual) != len(reference):
        raise ValueError("sample count mismatch")
    for a, b in zip(actual, reference):
        if not math.isclose(a[0], b[0], rel_tol=1e-12, abs_tol=1e-21):
            raise ValueError("reference axis mismatch")
        for value, expected in zip(a[1:], b[1:]):
            if abs(value-expected) > .005*abs(expected) + FLOORS[mode]:
                raise ValueError(f"outside 0.5% at {a[0]}: {value} vs {expected}")


def polarity_check(args, path, lib, sign):
    """Compare routed and direct device currents at identical forced bias."""
    kind = "nmos" if sign > 0 else "pmos"
    key = args.cmg_polarity
    value = 0 if key == "devtype" and sign < 0 else sign
    results = []
    for element, card in (("M", f"{kind} level=72"), ("N", f"bsimcmg_va {key}={value}")):
        path.write_text(f"""* CMG polarity
.model dut {card}
Vd d 0 {sign*.6}
Vg g 0 {sign*.7}
{element}1 d g 0 0 dut nfin=3
.end
""")
        out = subprocess.run([args.zams, "op", "--netlist", path, "--osdi", lib],
                             capture_output=True, text=True, timeout=20)
        if out.returncode:
            raise ValueError(f"polarity check exit {out.returncode} {out.stderr[-400:]}")
        row = next(csv.DictReader(io.StringIO(out.stdout)), {})
        current = float(row.get("id_A") or "nan")
        if not math.isfinite(current) or current*sign <= 0:
            raise ValueError(f"incorrect {kind} current {current}")
        results.append(current)
    if results[0].hex() != results[1].hex():
        raise ValueError("level 72 differs from direct CMG")
    return results[0]


def run(args, c, work):
    mode = c["mode"]
    path = work / "dut.sp"
    deck = fixture(c, args.mock)
    if not args.mock:
        if c["family"] in ("asmhemt", "mvsg"):
            # These releases have dynamic trapping instead of a MOS NQS selector.
            c["trap"] = c.pop("nqs")
            c.pop("tnoi")
            c["unsupported"] = ["nqsmod", "tnoimod"]
        elif c["family"] == "hisimhv":
            c.pop("tnoi")
            c["unsupported"] = ["tnoimod"]
        c["reference_status"] = "inconclusive"
    lib = args.models / (c["family"] + ".osdi")
    c["sha256"] = hashlib.sha256(lib.read_bytes()).hexdigest()
    if c["family"] == "bsimcmg":
        if c["point"] < 2:
            c["polarity_id_A"] = polarity_check(args, path, lib, c["sign"])
        if args.cmg_polarity == "devtype":
            deck = deck.replace(f"type={c['sign']}", f"devtype={int(c['sign'] > 0)}")
    path.write_text(deck)
    c["deck_sha256"] = hashlib.sha256(deck.encode()).hexdigest()
    cmd = [args.zams, mode, "--netlist", path, "--osdi", lib, "--temp", str(c["temp"]), "--threads", "1"]
    if mode != "noise":
        cmd += ["--probe", "v(d)"]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=20)
    if proc.returncode:
        raise ValueError(f"exit {proc.returncode} {proc.stderr[-400:]}")
    actual = read_table(proc.stdout, mode)
    if args.mock:
        # Independent divider calculation. The ideal gate drive forces the
        # input charge, so only the channel and 100 ohm load set the output.
        fins = c.get("nfin", 1)
        g = 1e-4*fins*(1 + .01*fins)
        if mode == "dc":
            supply = float(path.read_text().split("Vdd supply 0 ")[1].split()[0])
            expected = [[v, (supply-100*g*(.1*v+.01*c["sign"]))/(1+100*g)] for v, _ in actual]
            compare(actual, expected, mode)
        elif mode == "ac":
            compare(actual, [[hz, -10*g/(1+100*g), 0.] for hz, *_ in actual], mode)
        elif mode == "noise":
            if min(row[1] for row in actual) <= 0:
                raise ValueError("missing PSD")
        elif max(r[1] for r in actual)-min(r[1] for r in actual) < 1e-6:
            raise ValueError("missing pulse response")
        return "mock_checked"
    ref = args.references and args.references / (c["case"] + ".csv")
    if not ref or not ref.is_file():
        c["diagnostic"] = "missing CMC reference table"
        return "inconclusive"
    c["reference_status"] = "provided"
    c["reference_sha256"] = hashlib.sha256(ref.read_bytes()).hexdigest()
    compare(actual, read_table(ref.read_text(), mode), mode)
    return "pass"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zams", type=Path, default=Path("target/release/zams"))
    parser.add_argument("--models", type=Path, required=True)
    parser.add_argument("--references", type=Path)
    parser.add_argument("--cmg-polarity", choices=("type", "devtype"), default="type")
    parser.add_argument("--mock", action="store_true")
    args = parser.parse_args()
    statuses = set()
    with tempfile.TemporaryDirectory() as tmp:
        for c in cases():
            try:
                c["status"] = run(args, c, Path(tmp))
            except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
                c.update(status="fail", diagnostic=str(exc))
            statuses.add(c["status"])
            print(json.dumps(c, allow_nan=False, sort_keys=True))
    return 1 if "fail" in statuses else 5 if "inconclusive" in statuses else 0


if __name__ == "__main__":
    raise SystemExit(main())
