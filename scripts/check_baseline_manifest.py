#!/usr/bin/env python3
"""Verify a zams.baseline/1 JSON manifest. See tests/test_baseline_manifest.py for an example.

The tiers object maps T0 through T3 to circuit records. Each circuit has
device_cards, mna_unknowns, binary_sha256, netlist_sha256, a threads array
(including 1, 4 and 8), and records keyed by decimal thread count. Each record
has trajectory_hash, accepted_steps and runs of wall_s, t_step_s and the four
phase times. For T2/T3, right_censored_24h marks full-window e2e as censored.
In that case all records and timings describe the same completed prefix.

shares_8t contains s, e and r (smooth, event and remaining fractions of the
sum of the four phase medians) and the optimizable fractions f and c.
targets contains s_star_smooth, s_star_step and s_star_e2e. For zero step
time, s_star_step is null. The reference object contains classification,
engine_disagreement_ps and digital_code_diff. The absolute disagreement
must be in [0, 0.2] ps or, unless DUAL_EXTERNAL, may be null when fewer
than two full external engines completed.
"""

import argparse
from decimal import Decimal
import json
import math
from pathlib import Path
import re
from statistics import median
import sys


TIERS = ("T0", "T1", "T2", "T3")
PHASES = ("t_setup_s", "t_smooth_step_s", "t_event_proj_s", "t_io_s")
REFERENCES = ("SINGLE_EXTERNAL", "DUAL_EXTERNAL", "LADDER_INCOMPLETE",
              "SELF_CONVERGED_PLUS_CONE_EXTERNAL")
PRIVATE = ("desktop" + "-gpu", "dot" + "-worker", "dot" + "-dev", "." + "farm", "/" + "home/")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def object_field(obj, key):
    value = obj.get(key)
    require(isinstance(value, dict), f"expected object for {key}")
    return value


def positive(value):
    return type(value) is int and value > 0


def number(obj, key):
    value = obj.get(key)
    require(type(value) in (int, float) and 0 <= value < math.inf,
            f"{key} must be finite and nonnegative")
    return value


def verify_value(obj, key, expected):
    if expected is None:
        require(key in obj and obj[key] is None, f"{key} must be null")
    else:
        require(abs(number(obj, key) - expected) <= 1e-9, f"{key} must equal {expected}")


def reconcile(run):
    require(isinstance(run, dict), "expected timing object")
    # Keep a decimal 2% discrepancy on the rejection side of the strict bound.
    wall, step, setup, smooth, event, io = (
        Decimal(str(number(run, key))) for key in ("wall_s", "t_step_s", *PHASES)
    )
    require(wall > 0, "wall_s must be positive")
    require(abs(step - (smooth + event)) <= Decimal("1e-9"), "t_step_s mismatch")
    require(abs(wall - (setup + smooth + event + io)) * 50 < wall,
            "unattributed time must be < 2%")


def timing_medians(runs):
    require(isinstance(runs, list) and len(runs) >= 3, "need at least three timing runs")
    for index, run in enumerate(runs):
        try:
            reconcile(run)
        except ValueError as error:
            raise ValueError(f"run {index + 1}: {error}") from error
    return {key: median(run[key] for run in runs) for key in ("wall_s", "t_step_s", *PHASES)}


def amdahl_targets(s, e, r, f, c):
    smooth = min(1.5, 1.0 / (1.0 - 0.75 * f))
    step_cost = s / smooth + e * (1.0 - 0.75 * c)
    return {
        "s_star_smooth": smooth,
        "s_star_step": min(1.5, (s + e) / step_cost) if s + e > 0 else None,
        "s_star_e2e": min(1.5, 1.0 / (step_cost + r)),
    }


def check_targets(circuit, timings):
    shares = object_field(circuit, "shares_8t")
    s, e, r, f, c = (number(shares, key) for key in "serfc")
    require(max(s, e, r, f, c) <= 1 and abs(s + e + r - 1) <= 1e-9,
            "invalid 8T phase shares")
    total = sum(timings[key] for key in PHASES)
    require(0 < total < math.inf, "invalid 8T phase total")
    verify_value(shares, "s", timings["t_smooth_step_s"] / total)
    verify_value(shares, "e", timings["t_event_proj_s"] / total)
    verify_value(shares, "r", (timings["t_setup_s"] + timings["t_io_s"]) / total)
    targets = object_field(circuit, "targets")
    for key, value in amdahl_targets(s, e, r, f, c).items():
        verify_value(targets, key, value)


def check_reference(reference):
    label = reference.get("classification")
    require(label in REFERENCES, f"invalid reference classification {label!r}")
    require("engine_disagreement_ps" in reference, "missing engine_disagreement_ps")
    if label == "DUAL_EXTERNAL" or reference["engine_disagreement_ps"] is not None:
        require(number(reference, "engine_disagreement_ps") <= 0.2,
                "unresolved engine disagreement exceeds 0.2 ps")
    require(number(reference, "digital_code_diff") == 0, "nonzero digital code difference")


def check_circuit(tier, circuit):
    for key in ("device_cards", "mna_unknowns"):
        require(positive(circuit.get(key)), f"{key} must be a positive integer")
    for key in ("binary_sha256", "netlist_sha256"):
        value = circuit.get(key)
        require(isinstance(value, str) and re.fullmatch("[0-9a-fA-F]{64}", value),
                f"invalid {key}")
    censored = circuit.get("right_censored_24h", False)
    require(type(censored) is bool and (not censored or tier in ("T2", "T3")),
            "right_censored_24h must be boolean and may be true only for T2/T3")
    threads = circuit.get("threads")
    require(isinstance(threads, list) and all(map(positive, threads))
            and len(threads) == len(set(threads)) and {1, 4, 8} <= set(threads),
            "threads must include 1, 4 and 8 and contain unique positive counts")
    records = object_field(circuit, "records")
    require(set(records) == set(map(str, threads)), "records must match threads")
    trajectories = set()
    steps = set()
    measurements = {}
    for count in threads:
        record = object_field(records, str(count))
        digest = record.get("trajectory_hash")
        require(isinstance(digest, str) and len(digest) in (16, 64)
                and re.fullmatch("[0-9a-fA-F]+", digest), f"{count}T: invalid trajectory_hash")
        trajectories.add(digest.lower())
        accepted = record.get("accepted_steps")
        minimum = 100 if censored else 1
        require(positive(accepted) and accepted >= minimum,
                f"{count}T: accepted_steps must be >= {minimum}")
        steps.add(accepted)
        try:
            measurements[count] = timing_medians(record.get("runs"))
        except ValueError as error:
            raise ValueError(f"{count}T: {error}") from error
    require(len(trajectories) == 1, "trajectory_hash mismatch across thread counts")
    require(len(steps) == 1, "accepted_steps mismatch across thread counts")
    check_targets(circuit, measurements[8])
    check_reference(object_field(circuit, "reference"))
    return measurements


def validate_manifest(manifest, tiers=TIERS, public=False):
    """Return per-tier and per-thread medians, or raise ValueError on bad evidence."""
    require(isinstance(manifest, dict) and manifest.get("schema") == "zams.baseline/1",
            "expected zams.baseline/1")
    if public:
        text = json.dumps(manifest, ensure_ascii=False).casefold()
        require(not any(term in text for term in PRIVATE), "private hostname or path in public text")
    circuits = object_field(manifest, "tiers")
    require(tiers and len(tiers) == len(set(tiers)) and set(tiers) <= set(TIERS),
            "expected a nonempty selection of distinct T0..T3 tiers")
    require(set(circuits) == set(tiers), f"expected exactly these tiers: {', '.join(tiers)}")
    medians = {}
    for tier in tiers:
        try:
            medians[tier] = check_circuit(tier, object_field(circuits, tier))
        except ValueError as error:
            raise ValueError(f"{tier}: {error}") from error
    return medians


def unique_object(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--tiers", default=",".join(TIERS), help="comma-separated tier names")
    parser.add_argument("--public", action="store_true", help="reject private hostnames and paths")
    args = parser.parse_args()
    try:
        manifest = json.loads(args.manifest.read_text(encoding="utf-8"), object_pairs_hook=unique_object)
        medians = validate_manifest(manifest, args.tiers.split(","), args.public)
    except (OSError, ValueError, ArithmeticError) as error:
        sys.exit(f"Baseline manifest failed: {error}")
    print("Baseline manifest OK:", ", ".join(medians))


if __name__ == "__main__":
    main()
