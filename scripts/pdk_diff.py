#!/usr/bin/env python3
"""Regenerate the primitive matrix, or replay it with --verify via offline Cargo.

ZAMS_TIER3_DIR defaults to ~/zams-tier3 (contains pdks/).
ZAMS_OSDI_DIR defaults to third_party/osdi (contains osdi/).
After intentional reference changes, review and update GOLDEN_SHA256 in
crates/zams-cli/tests/v012_pdk_matrix.rs.
"""

import argparse
import cmath
import hashlib
import itertools
import json
import math
import os
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "crates/zams-cli/tests/v012_pdk_matrix"
NGSPICE = "/usr/local/bin/ngspice"
SKY = "pdks/sky130A-models"
GF = "pdks/gf180mcu-models/models/ngspice/sm141064.ngspice"
IHP = "pdks/ihp-sg13g2-local/models"
PSP = "osdi/psp103.osdi"
BSIM = "osdi/bsim4_ecl.osdi"
# |Vgs| and supply voltage, in volts.
BIASES = {"SKY130": (1.3, 1.8), "GF180MCU": (2.2, 3.3), "SG13G2": (0.9, 1.2)}
MOS = ("nmos", "pmos", "nmos_long", "pmos_long", "nmos_body", "pmos_body")
BENCHES = (*MOS, "inverter_dc", "mirror", "nmos_ac", "inverter_tran")
COLUMNS = {
    "mos": ["Vds_V", "Id_A", "gm_S", "gds_S"],
    "inverter_dc": ["Vin_V", "Vout_V"],
    "mirror": ["Vout_V", "Iout_A"],
    "nmos_ac": ["Hz", "Cgg_F", "Cgg_deg", "gm_S", "gm_deg"],
    "inverter_tran": [
        "tPHL_s", "tPLH_s", "Vhigh_V", "Vlow_V", "Vfinal_V", "swing_V",
        "Vout_200ps_V", "Vout_1800ps_V",
    ],
}


def device(pdk, polarity, corner, inputs, nodes, index=1, long=False, scale=1):
    """Return model cards, device line and ngspice operating-point handle."""
    length = 1.2 if long else {"SKY130": 0.15, "GF180MCU": 0.35, "SG13G2": 0.13}[pdk]
    if pdk == "SKY130":
        # The distribution contains only two cells from sky130.lib.spice.
        cell = f"{polarity}fet_01v8"
        model = f"sky130_fd_pr__{cell}"
        base = f"{SKY}/cells/{cell}/{model}__"
        cards = [
            f"{SKY}/models/parameters/lod.spice",
            base + corner + ".corner.spice",
            base + "mismatch.corner.spice",
        ]
        inputs.update(cards)
        inputs.add(base + corner + ".pm3.spice")
        lines = [f".include {card}" for card in cards]
        return lines, f"X{index} {nodes} {model} w={scale}u l={length}u", f"m.x{index}.m{model}"
    if pdk == "GF180MCU":
        inputs.add(GF)
        section = "typical" if corner == "tt" else corner
        # Use the native binned 3.3 V primitive. Disable statistical draws.
        lines = [
            ".param sw_stat_global=0 sw_stat_mismatch=0 mc_skew=3 fnoicor=0",
            f".lib {GF} {section}",
        ]
        mos = f"M{index} {nodes} {polarity}mos_3p3 w={2 * scale}u l={length}u"
        return lines, mos, f"m{index}"
    for name in ("cornerMOSlv", "sg13g2_moslv_mod", "sg13g2_moslv_parm"):
        inputs.add(f"{IHP}/{name}.lib")
    model = f"sg13_lv_{polarity}mos"
    lines = [f".lib {IHP}/cornerMOSlv.lib mos_{corner}"]
    mos = f"X{index} {nodes} {model} w={scale}u l={length}u ng=1 m=1"
    return lines, mos, f"n.x{index}.n{model}"


def circuit(pdk, bench, corner, temp, inputs):
    name = f"{pdk}/{bench}/{corner}/{temp}"
    vg, vdd = BIASES[pdk]
    polarity = "p" if bench.startswith("pmos") else "n"
    body = bench.endswith("_body")
    cards, mos, instance = device(
        pdk, polarity, corner, inputs, "d g 0 b" if body else "d g 0 0",
        long=bench.endswith("_long"),
    )
    deck = [name, *cards, mos]
    if bench in MOS:
        sign = 1 if polarity == "n" else -1
        lo, hi = sign * 0.05, sign * vdd
        if body:
            deck.append(f"Vb b 0 {-sign * 0.3}")
        deck += [
            f"Vg g 0 {sign * vg}", f"Vd d 0 {lo}", f".temp {temp}",
            f".dc Vd {lo} {hi} {hi - lo:.2f}",
        ]
        # PSP exposes ide (positive for both polarities). BSIM4 reports
        # signed external drain current including junction currents.
        current = f"@{instance}[ide]" if pdk == "SG13G2" else "i(vd)"
        return deck, f"{current} @{instance}[gm] @{instance}[gds]"

    options = [f".temp {temp}", ".option reltol=1e-6"]
    if bench == "nmos_ac":
        deck += [f"Vg g 0 {vg} ac 1", f"Vd d 0 {vdd}", *options, ".ac lin 3 1meg 1g"]
        return deck, "i(vg) i(vd)"
    if bench == "mirror":
        _, diode, _ = device(pdk, "n", corner, inputs, "g g 0 0", index=2)
        deck += [
            diode, "Iref 0 g 50u", f"Vd d 0 {vdd / 2:g}", *options,
            f".dc Vd {vdd / 2:g} {vdd} {vdd / 2:g}",
        ]
        return deck, "i(vd)"

    # Shared 2:1 CMOS inverter. Include each library/parameter file once.
    pcards, pmos, _ = device(pdk, "p", corner, inputs, "d g s s", index=2, scale=2)
    deck = [name, *dict.fromkeys(cards + pcards), mos, pmos, f"Vs s 0 {vdd}", *options]
    if bench == "inverter_dc":
        return deck + ["Vg g 0 0", f".dc Vg 0 {vdd} {vdd / 100:g}"], "v(d)"
    if bench == "inverter_tran":
        deck += [
            f"Vg g 0 pulse(0 {vdd} 100p 50p 50p 1.5n 4n)",
            "CL d 0 30f", ".tran 2p 3.4n 0 2p",
        ]
        return deck, "v(g) v(d)"
    raise ValueError(name)


def reference(work, deck, vectors, psp):
    control = [".control"]
    if psp:
        control.append(f"pre_osdi ./{PSP}")
    control += [
        "set numdgt=17", "set wr_singlescale", f"save {vectors}", "run",
        f"wrdata op.dat {vectors}", "quit", ".endc", ".end",
    ]
    (work / "ref.sp").write_text("\n".join(deck + control) + "\n")
    data = work / "op.dat"
    data.unlink(missing_ok=True)  # ngspice can return success after a failed run
    run = subprocess.run(
        [NGSPICE, "-n", "-b", "ref.sp"], cwd=work,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
    )
    log = run.stdout.lower()
    if run.returncode or not data.is_file() or "error" in log or "aborted" in log:
        raise RuntimeError(f"{deck[0]}\n{run.stdout}")
    rows = [list(map(float, line.split())) for line in data.read_text().splitlines()]
    if not rows or not all(math.isfinite(x) for row in rows for x in row):
        raise ValueError(f"{deck[0]}: missing or non-finite data")
    return rows


def transient(rows, vdd):
    # Interpolate on ngspice's accepted time grid, independent of Zams' print grid.
    def crossing(column, rising):
        level = vdd / 2
        for a, b in itertools.pairwise(rows):
            x, y = a[column], b[column]
            if (rising and x < level <= y) or (not rising and x >= level > y):
                return a[0] + (b[0] - a[0]) * (level - x) / (y - x)
        raise ValueError("missing 50% crossing")

    def sample(t):
        for (t0, _, v0), (t1, _, v1) in itertools.pairwise(rows):
            if t0 <= t <= t1:
                return v0 + (v1 - v0) * (t - t0) / (t1 - t0)
        raise ValueError("short transient")

    if not math.isclose(rows[-1][0], 3.4e-9):
        raise ValueError("incomplete transient")
    high, low, final = sample(100e-12), sample(1.6e-9), rows[-1][2]
    return [[
        crossing(2, False) - crossing(1, True),
        crossing(2, True) - crossing(1, False),
        high, low, final, high - low, sample(200e-12), sample(1.8e-9),
    ]]


def measurements(pdk, bench, rows):
    vdd = BIASES[pdk][1]
    if bench == "inverter_tran":
        return transient(rows, vdd)
    if bench == "nmos_ac":
        points = []
        # Unit gate excitation, zero AC drain voltage. Negate source currents
        # for device currents, then divide the gate admittance by j*omega.
        for hz, gr, gi, dr, di in rows:
            cgg = -complex(gr, gi) / (2j * math.pi * hz)
            gm = -complex(dr, di)
            points.append([hz, abs(cgg), math.degrees(cmath.phase(cgg)),
                           abs(gm), math.degrees(cmath.phase(gm))])
        return points
    if bench == "inverter_dc":
        # Suppress accumulated sweep-axis roundoff in the 101-point curves.
        return [[round(x, 12), y] for x, y in rows]
    sign = -1 if bench.startswith("pmos") else 1
    biases = (vdd / 2, vdd) if bench == "mirror" else (sign * 0.05, sign * vdd)
    for row, bias in zip(rows, biases, strict=True):
        if not math.isclose(row[0], bias, rel_tol=1e-14) or not all(row[1:]):
            raise ValueError(f"{pdk}/{bench}: invalid reference {row}")
    if bench == "mirror" or pdk != "SG13G2":
        for row in rows:
            row[1] = -row[1]
    return rows


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(work):
    version = subprocess.check_output([NGSPICE, "--version"], text=True)
    if "ngspice-47" not in version.split():
        raise RuntimeError(version)
    tier3 = Path(os.environ.get("ZAMS_TIER3_DIR", Path.home() / "zams-tier3"))
    bundle = Path(os.environ.get("ZAMS_OSDI_DIR", ROOT / "third_party/osdi"))
    for name, root in [("pdks", tier3), ("osdi", bundle)]:
        (work / name).symlink_to((root / name).resolve(strict=True), target_is_directory=True)

    cases = []
    inputs = {PSP, BSIM}
    for pdk, bench, corner, temp in itertools.product(
        BIASES, BENCHES, ("tt", "ss", "ff", "sf", "fs"), (-40, 27, 125)
    ):
        deck, vectors = circuit(pdk, bench, corner, temp, inputs)
        rows = reference(work, deck, vectors, pdk == "SG13G2")
        points = measurements(pdk, bench, rows)
        count = {"inverter_dc": 101, "nmos_ac": 3, "inverter_tran": 1}.get(bench, 2)
        columns = COLUMNS["mos" if bench in MOS else bench]
        if len(points) != count or any(len(row) != len(columns) for row in points):
            raise ValueError(f"{deck[0]}: invalid reference shape")
        cases.append(dict(deck=deck, points=points))
    result = {
        "ngspice": NGSPICE,
        "ngspice_sha256": sha256(Path(NGSPICE)),
        "version_lines": version.split("\n"),
        "sha256": {name: sha256(work / name) for name in sorted(inputs)},
        "columns": COLUMNS,
    }
    DEST.mkdir(exist_ok=True)
    golden = DEST / "goldens.json"
    # One case per line for reviewable diffs without pretty-printing the sweeps.
    header = json.dumps(result, indent=2).removesuffix("\n}")
    entries = (json.dumps(case, allow_nan=False, separators=(",", ":")) for case in cases)
    payload = header + ',\n  "cases": [\n    ' + ",\n    ".join(entries) + "\n  ]\n}\n"
    if len(payload.encode()) >= 500_000:
        raise ValueError("matrix exceeds the 500 KB budget")
    golden.write_text(payload)
    (DEST / "SHA256SUMS").write_text(f"{sha256(golden)}  {golden.name}\n")
    print(f"Wrote {len(cases)} cases to {golden}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="run Zams against the pinned matrix")
    if parser.parse_args().verify:
        # Use the same Zams binary, tolerance gate and replay checks as CI.
        command = [
            "cargo", "test", "--quiet", "--offline", "--locked", "-p", "zams-cli",
            "--test", "v012_pdk_matrix", "--", "--nocapture", "--test-threads=1",
        ]
        return subprocess.call(command, cwd=ROOT, env=dict(os.environ, ZAMS_REQUIRE_PDK_BUNDLES="1"))
    with tempfile.TemporaryDirectory(prefix="pdk-diff-") as tmp:
        generate(Path(tmp))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
