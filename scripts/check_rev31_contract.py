#!/usr/bin/env python3
"""Exercise all Rev 3.1 option cells in fresh CLI processes, including real solves."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile

BINARY = Path(os.environ["ZAMS_BIN"]).resolve(strict=True)
PRESETS = ("cx", "ax", "mx", "vx")
DECK = """Reference RC
V1 in 0 PULSE(0 1 1n 0.1n 0.1n 2n 5n)
R1 in out 1k
C1 out 0 1p
.tran 0.1n 5n
{}
.end
"""
ENV = {k: v for k, v in os.environ.items() if not k.startswith("ZAMS_")}


def run(args, code=0, settings=()):
    env = ENV | {"ZAMS_" + k: str(Path.cwd()) for k in settings}
    result = subprocess.run([BINARY, *args.split()], env=env, capture_output=True,
                            timeout=60, text=True)
    if result.returncode != code:
        raise AssertionError((args, settings, code, result.returncode, result.stderr, result.stdout[:500]))
    return result.stdout


def sim(args="", options="", code=0):
    Path("rc.sp").write_text(DECK.format(options))
    raw = run("sim rc.sp --probe v(out) --json " + args, code)
    if code:
        return None
    doc = json.loads(raw)
    assert doc["schema"] == "zams.result/3" and doc["exit_code"] == 0
    policy, row = doc["resolved_policy"], doc["runs"][0]
    assert policy["permanent_shunt_siemens"] == 0
    assert policy["solvpol2_sha256"] == row["solvpol2_sha256"]
    assert doc["determinism"]["fp_control_word_ok"]
    for field in ("solvpol2_sha256", "topology_digest", "artifact_digest"):
        assert re.fullmatch("[0-9a-f]{64}", policy[field]), (field, policy)
    return policy, row, doc["determinism"]


def matrix():
    cells = {}
    for preset in ("", *PRESETS):
        mx = preset in ("mx", "vx")
        for budget, tol in [("", 2.5e-4 if mx else 1e-4),
                            ("conservative", 1e-5), ("moderate", 1e-4), ("liberal", 2.5e-4)]:
            args = ("--preset " + preset if preset else "") + (" --errpreset " + budget if budget else "")
            p, row, _ = sim(args)
            assert p["preset"] == (preset or "cx") and not p["customized"], args
            assert row["reltol"] == tol and row["method"] == "SpiceTrap", row
            assert row["errpreset"].lower() == (budget or ("liberal" if mx else "moderate")), row
            assert row["tral_enabled"] == (preset == "mx"), row
            assert row["prune_stubs"] == row["fold"] == (p["preset"] != "cx"), row
            assert row["rc_fmax"] == (1e10 if mx else None), row
            assert row["reduced_newton"] == (p["preset"] != "cx"), row
            cells["preset_budget"] = cells.get("preset_budget", 0) + 1
    for preset in PRESETS:
        for key, values in [("sparse-lu-mode", ("full", "invalid")),
                            ("ordering-policy", ("nd", "invalid")),
                            ("tral", ("off", "on")), ("reduced-newton", ("off", "on"))]:
            for value in values:
                args = f"--preset {preset} --{key} {value}"
                invalid = value == "invalid" or (preset, key, value) == ("vx", "tral", "on")
                observation = sim(args, code=2 if invalid else 0)
                if observation:
                    p, row, _ = observation
                    assert p["customized"] and row["customized"], args
                    assert row["mx_step_policy"] == (preset != "cx"), row
                    if key == "tral":
                        assert row["tral_enabled"] == row["tral_certify"] == (value == "on"), row
                    if key == "reduced-newton":
                        assert row["reduced_newton"] == (value == "on"), row
                    if key in ("ordering-policy", "sparse-lu-mode"):
                        assert row[key.replace("-", "_")] == value, row
                cells["experts"] = cells.get("experts", 0) + 1
    scalar = [
        ("--reltol 9e-6 --errpreset liberal", ".options reltol=3e-6", 9e-6),
        ("--reltol 8e-6 --errpreset conservative", "", 8e-6),
        ("--preset mx --reltol 7e-6", "", 7e-6),
        ("--preset vx --errpreset moderate", ".options reltol=1e-6", 1e-6),
        ("--preset mx", ".options reltol=2e-6", 2e-6),
        ("--preset ax", ".options reltol=3e-6", 3e-6),
        ("--preset mx --errpreset conservative", "", 1e-5),
        ("--preset ax --errpreset liberal", "", 2.5e-4),
        ("--preset vx", "", 2.5e-4), ("", "", 1e-4),
    ]
    for args, card, expected in scalar:
        p, row, _ = sim(args, card)
        assert not p["customized"] and row["reltol"] == expected, row
    cells["scalar"] = len(scalar)
    for args, method, error in [("--preset mx", "Gear2", "Conservative"),
                                ("--method be --errpreset moderate", "BackwardEuler", "Moderate")]:
        _, r, _ = sim(args, ".options method=gear errpreset=conservative vntol=9e-8 trtol=3")
        assert (r["method"], r["errpreset"], r["vntol"], r["trtol"]) == (method, error, 9e-8, 3), r
        cells["scalar"] += 1
    for preset in PRESETS:
        _, row, _ = sim(f"--preset {preset} --errpreset liberal", ".options chgtol=5e-17")
        assert row["chgtol"] == 5e-17, row
        cells["scalar"] += 1
    Path("rc.sp").write_text(DECK.format(""))
    Path("mm.sp").write_text(DECK.format("").replace("out 1k", "out {agauss(1000,1,1)}"))
    Path("dut.sv").write_text("`timescale 1ps/1ps\nmodule dut(output wire p); assign p = 1'b1; endmodule\n")
    Path("pad.sp").write_text("pad\nVdd vdd 0 1.2\nR1 p 0 1k\n.tran 1p 10p\n.end\n")
    Path("pins.json").write_text(json.dumps({"schema_version": 3, "structure": {
        "domains": {"io": {"vdd": "vdd", "r_off": 1000}},
        "ports": {"d2a": [{"port": "p", "node": "p"}]}}}))
    for cmd, full in [
        ("sim rc.sp --probe v(out)", True),
        ("check rc.sp --probe v(out)", False),
        ("cert rc.sp --probe out", False),
        ("study sim --corner TT=rc.sp --probe v(out)", True),
        ("cosim pad.sp dut.sv --top dut --connect pins.json --digital-backend icarus --no-wave", False),
        ("rc.sp --probe v(out)", True),
        ("mc rc.sp --runs 2 --analysis tran --probe v(out)", False),
        ("mismatch tran mm.sp --probe v(out)", False),
        ("sens rc.sp --analysis tran --probe v(out)", False),
    ]:
        for args in ["--preset cx", "--preset ax", "--preset mx", "--preset vx", "--tral off"]:
            run(cmd + " " + args, 0 if full or args in ("--preset cx", "--preset ax") else 2)
        cells["surfaces"] = cells.get("surfaces", 0) + 1
    for keys, code in [
        ("CACHE_DIR DIGITAL_BIN OPENVAF_BIN OSDI_DIR SKY130_MODELS", 0),
        ("BIN BUILD_SHA REQUIRE_PDK_BUNDLES TEST_CLI VPI_SOCK ZIP", 0),
        ("LIB", 0), ("OSDI_BATCH", 2), ("TEST_ISOLATED", 2), ("REQUIRE_UNLISTED", 2),
        ("OSDI_DIR OSDI_DIR_EXTRA", 2),
    ]:
        run("--version", code, keys.split())
        cells["environment"] = cells.get("environment", 0) + 1
    assert sum(cells.values()) == 84
    return cells


def invariance():
    reference = None
    for n in (1, 4, 8):
        for preset in ("", "--preset cx"):
            for save in ("", ".save v(out)"):
                p, row, d = sim(f"{preset} --threads {n} --wave-grid accepted --wave-out trace.zwf", save)
                assert d["thread_count"] == n and p["pruned_floating_stubs"] == 0
                result = (Path("trace.zwf").read_bytes(), d["trajectory_hash"], p["solvpol2_sha256"])
                assert result[0] and (reference is None or result == reference), (n, preset, save)
                reference = result
    return {"threads": [1, 4, 8], "max_ulp": 0, "accepted_zwf_sha256": hashlib.sha256(reference[0]).hexdigest(),
            "trajectory_hash": reference[1], "solvpol2_sha256": reference[2]}


def guards():
    """Additional migration and persistence checks, separate from the 84 cells."""
    retired = (
        "tran", "six-sigma", "rom", "reduce", "zoom rc.sp", "campaign", "wave slice",
        "sim --profile-phase0", "sim --batch-mode", "sim --accuracy", "sim --step-ladder",
        "sim --chord-depth", "sim --condense", "sim --tral-certify", "sim --restore",
        "dc --parallel-dc", "sim --json-out -", "sim --format json", "cosim --checkpoint-in",
        "cosim --checkpoint-out", "cosim --wave", "sim --wave-format", "sim --wave-out wave.xwf2",
    )
    for args in retired:
        result = subprocess.run([BINARY, *args.split()], env=ENV, capture_output=True,
                                timeout=60, text=True)
        assert result.returncode == 2 and not result.stdout, (args, result)
        assert "replaced_by" in result.stderr and len(result.stderr.splitlines()) == 1, result
    assert re.findall(r"^  (--[\w-]+)", run("help expert"), re.M) == [
        "--sparse-lu-mode", "--ordering-policy", "--tral", "--reduced-newton"]
    stub = "Cstub out leaf 2p\n"
    for preset in PRESETS:
        policy, _, _ = sim("--preset " + preset, stub)
        assert policy["pruned_floating_stubs"] == int(preset != "cx")
    for card in (".save v(leaf)", ".save all", ".options cshunt=1p", ".ic v(leaf)=1",
                 ".options trannoise_fmax=1e9 trannoise_seed=7", ".param mc_mm_switch=1"):
        policy, _, _ = sim("--preset ax", stub + card)
        assert policy["pruned_floating_stubs"] == 0, card
    sim("--preset ax --strict-dc-float", stub, code=4)
    why = subprocess.run([BINARY, "why", "rc.sp", "--analysis", "tran", "--preset", "ax"],
                         env=ENV, capture_output=True, timeout=60, check=True, text=True)
    assert "pruned floating stub leaf via cstub to out" in why.stderr.lower(), why
    Path("rc.sp").write_text(DECK.format(""))
    base = "sim rc.sp --probe v(out)"
    run(base + " --save-state state --save-at 2ns")
    run(base + " --preset cx --threads 8 --restart state")
    run(base + " --restart state --reltol 1e-6", 3)
    run(base + " --save-state bad --save-at 2", 2)
    image = Path("state").read_bytes()
    assert b"SOLVPOL2" in image and b"SOLVPOL1" not in image

    def checksum(data):
        value = 0xcbf29ce484222325
        for byte in data:
            value = ((value ^ byte) * 0x100000001b3) & ((1 << 64) - 1)
        return value.to_bytes(8, "little")

    assert checksum(image[:-8]) == image[-8:]
    body = image[:-8].replace(b"SOLVPOL2", b"SOLVPOL1")
    Path("legacy").write_bytes(body + checksum(body))
    run(base + " --restart legacy", 3)
    study = "study mc --netlist rc.sp --analysis tran --probe v(out) --runs 32 --seed 1"
    run(study + " --campaign serial")
    run(study + " --campaign serial --resume")
    for part in (1, 2):
        run(study + f" --campaign part{part} --shard {part}/2")
    run("study mc --campaign both --merge-shards part1 part2")
    assert Path("both/trials.zlg").read_bytes() == Path("serial/trials.zlg").read_bytes()
    manifest = Path("serial/campaign.json")
    text = manifest.read_text()
    assert "SOLVPOL2" in text
    manifest.write_text(text.replace("SOLVPOL2", "SOLVPOL1"))
    run(study + " --campaign serial --resume", 3)
    return {"migration_hints": len(retired), "pruning": True, "legacy_restart_exit": 3,
            "stale_resume_exit": 3, "shard_replay": True}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    with tempfile.TemporaryDirectory(prefix="contract-") as directory:
        os.chdir(directory)
        counts = matrix()
        print(json.dumps({"passed": sum(counts.values()), "cells": counts, "invariance": invariance(),
                          "additional_checks": guards()}))
