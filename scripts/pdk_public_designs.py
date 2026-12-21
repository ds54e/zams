#!/usr/bin/env python3
"""Regenerate the 270-case public circuit matrix with pinned ngspice-47.

Uses the same ZAMS_TIER3_DIR and ZAMS_OSDI_DIR bundles as pdk_diff.py.
Review any change to the fixture before updating GOLDEN_SHA256 in
crates/zams-cli/tests/v012_public_designs.rs.
"""

import hashlib
import itertools
import json
import math
import os
import subprocess
import tempfile
from pathlib import Path

from pdk_diff import BIASES, BSIM, NGSPICE, PSP, ROOT, device, reference, sha256

DEST = ROOT / "crates/zams-cli/tests/v012_public_designs"
ORACLE = "0069c08054d4061a5ab973fa620095b4e059d5c6a3cf6eeaa34a8d2b1e0ae0c8"

# Reuse the public silicon corpus exactly at the device-template level.
# The testbench selects foundry devices, bias, loads and stimulus.
CORPUS = DEST.parent / "silicon_corpus/foundry.sp.in"
BODIES = {}
for block in CORPUS.read_text().strip().split("\n\n"):
    title, body = block.split("\n", 1)
    BODIES[title.split()[-1]] = body

# Additional circuits use the same D G S B template convention. The mirror
# OTA and differential cascode follow tests/pdk_qual/decks, with AC drive.
BODIES.update(
    ota_5t="""Vbias bias 0 0.72
Vref ref 0 1.05
Xtail tail bias 0 0 @N@
Xleft left in tail 0 @N@
Xright out ref tail 0 @N@
Xload left left dd dd @P@
Xcopy out left dd dd @P@
Cload out 0 500f""",
    nand_nor="""Ven en 0 1.8
Vreset reset 0 0
Xpa nand in dd dd @P@
Xpb nand en dd dd @P@
Xna nand in low 0 @N@
Xnb low en 0 0 @N@
Xpc high nand dd dd @P@
Xpd out reset high dd @P@
Xnc out nand 0 0 @N@
Xnd out reset 0 0 @N@
Cmid nand 0 12f
Cload out 0 20f""",
    differential_cascode="""Vref ref 0 1.4
Iref dd cas 40u
Xbias bias bias 0 0 @N@
Xref cas cas bias 0 @N@
Xtail tail bias 0 0 @N2@
Xleft xp in tail 0 @N@
Xright xm ref tail 0 @N@
Xcp out cas xp 0 @N@
Xcm dm cas xm 0 @N@
Rp dd out 15k
Rm dd dm 15k
Cp out 0 50f
Cm dm 0 50f""",
    miller_opamp="""Vref ref 0 1.5
Ibias dd bias 20u
Xbias bias bias 0 0 @N@
Xtail tail bias 0 0 @N2@
Xleft left in tail 0 @N@
Xright gain ref tail 0 @N@
Xload left left dd dd @P@
Xcopy gain left dd dd @P@
Xsecond out gain dd dd @P@
Xsink out bias 0 0 @N@
Cc gain out 300f
Cl out 0 2p""",
    charge_pump="""Iref pb nb 100u
Xpref pb pb dd dd @P@
Xnref nb nb 0 0 @N@
Xsource high pb dd dd @P@
Xup out upb high dd @P@
Xdown out down low 0 @N@
Xsink low nb 0 0 @N@
Vup upb 0 pulse(3.3 0 100p 50p 50p 600p 3n)
Vdown down 0 pulse(0 3.3 1n 50p 50p 400p 3n)
Vbias bias 0 1.65
Rleak bias out 100k
Cripple out 0 200f
Rzero out store 2k
Cstore store 0 1p""",
    tapered_buffer="""Xp1 mid in dd dd @P@
Xn1 mid in 0 0 @N@
Xp2 out mid dd dd @P4@
Xn2 out mid 0 0 @N2@
Cload out 0 80f""",
    biased_follower="""Ibias dd bias 10u
Xref bias bias 0 0 @N@
Xsink out bias 0 0 @N@
Xbuffer dd in out 0 @N2@
Rload out 0 100k""",
    ring_5stage="""Ikick 0 out PWL(0 0 50p 0 60p 200u 90p 200u 100p 0)
Xpa a out dd dd @P@
Xna a out 0 0 @N@
Xpb b a dd dd @P@
Xnb b a 0 0 @N@
Xpc c b dd dd @P@
Xnc c b 0 0 @N@
Xpd d c dd dd @P@
Xnd d c 0 0 @N@
Xpe out d dd dd @P@
Xne out d 0 0 @N@
Ca a 0 6f
Cb b 0 6f
Cc c 0 6f
Cd d 0 6f
Ce out 0 6f""",
)

# Two bias sweeps, two small-signal transfers and two time-domain designs
# per process. The second field is the analysis, the third the bench cards.
DESIGNS = {
    "SKY130": {
        "widlar": ("dc", "Vin in 0 1\n.dc Vin 1 1.8 0.1"),
        "comparator": ("dc", "Vin in 0 0.7\n.dc Vin 0.7 1.1 0.05"),
        "ota_5t": ("ac", "Vin in 0 1.05 ac 1"),
        "shunt_feedback": ("ac", "Vin in 0 0 ac 1"),
        "sample_hold": ("tran", "Vin in 0 pulse(0.15 0.8 50p 100p 100p 600p 3n)"),
        "nand_nor": ("delay", "Vin in 0 pulse(0 1.8 100p 100p 100p 800p 3n)"),
    },
    "GF180MCU": {
        "cascode_mirror": ("dc", "Vin in 0 1.7\n.dc Vin 1.7 3.3 0.2"),
        "ldo": ("dc", ".dc Vdd 2.9 3.3 0.05"),
        "differential_cascode": ("ac", "Vin in 0 1.4 ac 1"),
        "miller_opamp": ("ac", "Vin in 0 1.5 ac 1"),
        "charge_pump": ("tran", ""),
        "tapered_buffer": ("delay", "Vin in 0 pulse(0 3.3 100p 100p 100p 800p 3n)"),
    },
    "SG13G2": {
        "differential": ("dc", "Vin in 0 0.4\n.dc Vin 0.4 0.8 0.05"),
        "biased_follower": ("dc", "Vin in 0 0.8\n.dc Vin 0.8 1.2 0.05"),
        "p_input_ota": ("ac", "Vin in 0 0.6 ac 1"),
        "lna": ("ac", "Vin in 0 0.6 ac 1"),
        "mux": ("delay", "Vin in 0 pulse(0 1.2 100p 100p 100p 800p 3n)\nCload out 0 30f"),
        "ring_5stage": ("ring", ""),
    },
}
VECTORS = {"dc": "v(out) i(vdd)", "delay": "v(out) v(in)"}
COLUMNS = {
    "dc": ["source_V", "Vout_V", "Idd_A"],
    "ac": ["frequency_Hz", "gain_dB", "phase_deg"],
}


def circuit(pdk, design, corner, temp, inputs):
    kind, stimulus = DESIGNS[pdk][design]
    vdd = BIASES[pdk][1]
    bias = vdd if design == "mux" else vdd / 2
    body = BODIES[design].replace("@VDD@", str(vdd)).replace("@BIAS@", str(bias))
    cards, elements = [], []
    for line in body.splitlines():
        if line.startswith("X"):
            tag, nodes = line.split(" ", 1)
            nodes, token = nodes.rsplit(" ", 1)
            polarity, scale = {
                "@N@": ("n", 1), "@N2@": ("n", 2), "@P@": ("p", 2),
                "@P4@": ("p", 4), "@RF@": ("n", 10),
            }[token]
            libraries, line, _ = device(
                pdk, polarity, corner, inputs, nodes, index=tag[1:], scale=scale
            )
            cards.extend(libraries)
        elements.append(line)
    deck = [
        f"{pdk}/{design}/{corner}/{temp}", *dict.fromkeys(cards), f".temp {temp}",
        ".option reltol=1e-6 abstol=1e-14 vntol=1e-9", f"Vdd dd 0 {vdd}",
        *elements, *stimulus.splitlines(),
    ]
    if kind == "ac":
        deck.append(".ac dec 2 10k 10g")
    elif kind != "dc":
        deck.append(".tran 1p 2n 0 1p")
    return deck


def crossings(rows, col, level, rising):
    for a, b in itertools.pairwise(rows):
        x, y = a[col], b[col]
        if (rising and x < level <= y) or (not rising and x >= level > y):
            yield a[0] + (b[0] - a[0]) * (level - x) / (y - x)


def measurements(kind, rows, vdd):
    if kind == "dc":
        if len(rows) != 9:
            raise ValueError("incomplete DC sweep")
        return {"points": [[x, y, -i] for x, y, i in rows]}
    if kind == "ac":
        if len(rows) != 13:
            raise ValueError("incomplete AC sweep")
        return {"points": [
            [f, 20 * math.log10(math.hypot(r, i)), math.degrees(math.atan2(i, r))]
            for f, r, i in rows
        ]}
    if not math.isclose(rows[-1][0], 2e-9):
        raise ValueError("incomplete transient")

    # Interpolate accepted ngspice steps onto a fixed 10 ps voltage grid.
    # Store 100 pV resolution. Extract timing from the unrounded trace.
    samples = []
    pairs = itertools.pairwise(rows)
    a, b = next(pairs)
    for i in range(1, 201):
        t = i * 1e-11
        while b[0] < t:
            a, b = next(pairs)
        samples.append(round(a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0]), 10))
    result = {"vout_V": samples}
    if kind == "ring":
        # One complete free-running cycle after startup.
        edges = (t for t in crossings(rows, 1, vdd / 2, True) if t > 500e-12)
        start, stop = next(edges), next(edges)
        result["frequency_Hz"] = 1 / (stop - start)
    if kind == "delay":
        for rising, key in [(True, "tPLH_s"), (False, "tPHL_s")]:
            out = next(crossings(rows, 1, vdd / 2, rising))
            start = next(crossings(rows, 2, vdd / 2, rising))
            result[key] = out - start
    return result


def generate(work):
    if sha256(Path(NGSPICE)) != ORACLE:
        raise RuntimeError(f"unexpected binary at {NGSPICE}")
    version = subprocess.check_output([NGSPICE, "--version"], text=True)
    if "ngspice-47" not in version.split():
        raise RuntimeError(version)
    tier3 = Path(os.environ.get("ZAMS_TIER3_DIR", Path.home() / "zams-tier3"))
    bundle = Path(os.environ.get("ZAMS_OSDI_DIR", ROOT / "third_party/osdi"))
    for name, root in [("pdks", tier3), ("osdi", bundle)]:
        (work / name).symlink_to((root / name).resolve(strict=True), target_is_directory=True)

    cases = []
    inputs = {PSP, BSIM}
    for pdk, designs in DESIGNS.items():
        for design, corner, temp in itertools.product(
            designs, ("tt", "ss", "ff", "sf", "fs"), (-40, 27, 125)
        ):
            kind = designs[design][0]
            deck = circuit(pdk, design, corner, temp, inputs)
            rows = reference(work, deck, VECTORS.get(kind, "v(out)"), pdk == "SG13G2")
            values = measurements(kind, rows, BIASES[pdk][1])
            cases.append(dict(deck=deck, kind=kind, **values))
    result = {
        "ngspice": NGSPICE, "ngspice_sha256": ORACLE, "version_lines": version.splitlines(),
        "sha256": {name: sha256(work / name) for name in sorted(inputs)},
        "columns": COLUMNS, "first_and_step_s": 1e-11,
    }
    header = json.dumps(result, indent=2).removesuffix("\n}")
    entries = (json.dumps(case, allow_nan=False, separators=(",", ":")) for case in cases)
    payload = header + ',\n  "cases": [\n    ' + ",\n    ".join(entries) + "\n  ]\n}\n"
    digest = f"{hashlib.sha256(payload.encode()).hexdigest()}  goldens.json\n"
    if len(cases) != 270 or len(payload.encode()) + len(digest) >= 600_000:
        raise ValueError(f"{len(cases)} cases, {len(payload)} bytes")
    DEST.mkdir(exist_ok=True)
    golden = DEST / "goldens.json"
    golden.write_text(payload)
    (DEST / "SHA256SUMS").write_text(digest)
    print(f"Wrote {len(cases)} cases to {golden}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="public-designs-") as tmp:
        generate(Path(tmp))
