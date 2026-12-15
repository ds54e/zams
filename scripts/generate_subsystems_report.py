#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Seal public subsystem results using only Python 3.9+.

From the repository root, run

    python3 scripts/generate_subsystems_report.py [summary.json ...]
    sha256sum -c docs/subsystems.sha256

Supply trusted zams.tier3_summary/1 files from successful, ledger-verified
bundle runs with --summary-json. For paired runs, verify ngspice-47 KLU
beforehand. The summary records the solver but cannot attest its version.
With no arguments, read the sealed public docs/status.json circuit baseline.
You can also specify that file explicitly.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re


SCOPE = "Comparisons against ngspice-47 KLU are simulation-to-simulation, not measured silicon."
# Only public adapter identifiers, measurements and probes may cross this
# boundary. In particular, a ledger-relative deck name is not a public ID.
CASES = {
    "b01_sar": ("SAR ADC", ("b01",)),
    "b02_s1_dac_dc": ("Video DAC sweep", ("dac_dc",)),
    "b02_s1_dac_carry": ("Video DAC carry", ("dac_carry",)),
    "b03_sstl2_eye": ("SSTL-2 eye", ("sstl2_eye",)),
    "dac_dc": ("DAC sweep", ("dac_dc",)),
    "dac_carry": ("DAC carry", ("dac_carry",)),
    "sstl2_eye": ("SSTL-2 interface", ("sstl2_eye", "waveform")),
    "sky130_sar_adc": ("SKY130 SAR ADC", ("sar_fft", "waveform")),
}
PROBES = {f"v(d{i})" for i in range(16)} | {
    "v(dq)", "v(rx)", "v(out)", "v(dv)", "v(clk)", "v(data_valid)", "v(valid)",
    "v(eoc)", "v(vin)", "v(vdd)", "i(vdd)", "i(vin)",
}
METRICS = {
    "b01": "conversions waveform_rows tstop_s min_code max_code",
    "sar_fft": "samples bin sndr_db enob waveform_rows min_code max_code ngspice_enob enob_error_bits",
    "sstl2_eye": "ui_count tstop_s low_max_v high_min_v eye_height_v eye_width_s",
    "dac_dc": "code_count zero_v full_scale_v lsb_v major_carry_v monotonic max_abs_dnl_lsb max_abs_inl_lsb",
    "dac_carry": "from_code to_code tstop_s before_v after_v step_v overshoot_v undershoot_v",
}
COUNTS = {"code_count", "conversions", "ui_count", "waveform_rows", "samples",
          "zams_samples", "ngspice_samples"}
INDICES = {"from_code", "to_code", "bin", "min_code", "max_code",
           "max_inl_error_code", "max_dnl_error_code"}
ERRORS = {
    "b01": "max_edge_error_s max_code_error_lsb",
    "sar_fft": "max_edge_error_s max_code_error_lsb sndr_error_db",
    "sstl2_eye": "max_center_error_v max_crossing_error_s eye_width_error_s max_metric_error_v",
    "dac_dc": "max_code_error_v max_metric_error_v max_inl_error_lsb max_dnl_error_lsb",
    "dac_carry": "max_metric_error_v",
    "waveform": "max_abs_error",
}
ERROR_LIMITS = {
    "max_code_error_lsb": "code_atol_lsb",
    "max_edge_error_s": "time_atol_s",
    "max_crossing_error_s": "time_atol_s",
    "eye_width_error_s": "time_atol_s",
    "sndr_error_db": "sndr_atol_db",
}
LIMITS = ("atol rtol zams_samples ngspice_samples samples time_atol_s code_atol_lsb "
          "sndr_atol_db max_axis_error stop_error_s max_inl_error_code max_dnl_error_code")
PINS = "design_ledger_sha256 pdk_ledger_sha256 manifest_sha256"
DOCS = Path(__file__).resolve().parents[1] / "docs"


def require(condition, message="unexpected or unsafe summary field"):
    if not condition:
        raise ValueError(message)


def unique_object(pairs):
    record = dict(pairs)
    require(len(record) == len(pairs), "duplicate JSON key")
    return record


def fields(record, required, optional=""):
    require(isinstance(record, dict))
    keys = set(required.split())
    require(keys <= record.keys() <= keys.union(optional.split()))


def digest(value):
    require(isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value), "invalid SHA-256")
    return value


def numbers(record, allowed):
    fields(record, "", allowed)
    for key, value in record.items():
        if key == "monotonic":
            require(type(value) is bool)
        elif key in COUNTS:
            require(type(value) is int and value > 0, "expected a positive integer count")
        elif key in INDICES:
            require(type(value) is int, "expected an integer index")
        else:
            require(type(value) in (int, float) and math.isfinite(value), "invalid numeric metric")
    if "min_code" in record and "max_code" in record:
        require(record["min_code"] <= record["max_code"], "invalid code range")
    return record


def check_limits(errors, limits):
    for error, limit in ERROR_LIMITS.items():
        if error in errors and limit in limits:
            require(errors[error] <= limits[limit], "comparison error exceeds tolerance")


def comparison(data, kind, probes):
    errors = ERRORS[kind]
    fields(data, "passed kind", f"zams ngspice per_probe {errors} {LIMITS}")
    require(data["passed"] is True and data["kind"] == kind, "unverified comparison")
    if kind == "sstl2_eye":
        require("v(dq)" in probes, "missing SSTL-2 eye probe")
    scalars = {k: v for k, v in data.items()
               if k not in ("passed", "kind", "zams", "ngspice", "per_probe")}
    require(all(v >= 0 for v in numbers(scalars, f"{errors} {LIMITS}").values()))
    check_limits(scalars, scalars)
    if "per_probe" in data:
        require(kind in ("sstl2_eye", "waveform"))
        by_probe = data["per_probe"]
        require(isinstance(by_probe, dict) and by_probe.keys() == set(probes) and len(probes) > 1)
        require("zams" not in data and "ngspice" not in data)
        for probe, item in by_probe.items():
            comparison(item, kind if probe == "v(dq)" else "waveform", [probe])
            check_limits(item, scalars)
    else:
        require(set(errors.split()) <= data.keys(), "missing comparison errors")
        if kind == "waveform":
            require("zams" not in data and "ngspice" not in data)
        else:
            for engine in ("zams", "ngspice"):
                require(numbers(data.get(engine), METRICS[kind]), "missing solver metrics")
    return data


def public_case(case, bundle):
    fields(case, "case_id analysis measurement input_sha256 probe runs zero_ulp_hash_match status diagnostics",
           "probes tral matched_tolerances eye_metrics dac_metrics sar_metrics "
           "ngspice ngspice_phase_counters electrical_parity")
    name, kind = case["case_id"], case["measurement"]
    require(isinstance(name, str) and name in CASES and kind in CASES[name][1])
    require(case["analysis"] == ("dc" if kind == "dac_dc" else "sim"))
    probes = case.get("probes", [case["probe"]])
    require(isinstance(probes, list) and probes and all(isinstance(p, str) and p in PROBES for p in probes))
    require(case["probe"] == ",".join(probes) and len(set(probes)) == len(probes))
    require(case.get("tral", "off") in ("on", "off") and type(case.get("matched_tolerances", False)) is bool)
    require(case["status"] == "passed" and case["diagnostics"] == [] and case["zero_ulp_hash_match"] is True,
            "expected a passing case with matching outputs")
    runs = case["runs"]
    require(isinstance(runs, list) and len(runs) == 2)
    for run in runs:
        fields(run, "threads exit_code sha256", "phase_counters")
        require(type(run["threads"]) is int and type(run["exit_code"]) is int and run["exit_code"] == 0)
        digest(run["sha256"])
        numbers(run.get("phase_counters", {}), "newton_iterations lu_factorizations lu_refactorizations "
                "structural_nnz factor_nnz fill_in lte_rejections")
    require({r["threads"] for r in runs} == {1, 20} and runs[0]["sha256"] == runs[1]["sha256"],
            "expected identical 1-thread and 20-thread hashes")

    row = {k: case[k] for k in ("case_id", "analysis", "measurement", "tral", "matched_tolerances",
                                "zero_ulp_hash_match") if k in case}
    row.update(bundle=bundle, input_sha256=digest(case["input_sha256"]), output_sha256=runs[0]["sha256"])
    if "ngspice" in case:
        ref = case["ngspice"]
        fields(ref, "solver exit_code sha256")
        require(ref["solver"] == "klu" and type(ref["exit_code"]) is int and ref["exit_code"] == 0)
        numbers(case.get("ngspice_phase_counters", {}), "total_iterations transient_iterations "
                "circuit_original_non_zeroes circuit_fill_in_non_zeroes circuit_total_non_zeroes "
                "accepted_timepoints rejected_timepoints")
        row["ngspice_sha256"] = digest(ref["sha256"])
        row["electrical_parity"] = comparison(case.get("electrical_parity"), kind, probes)
    else:
        require("electrical_parity" not in case and "ngspice_phase_counters" not in case)

    for key, kinds in (("eye_metrics", ("sstl2_eye",)), ("dac_metrics", ("dac_dc", "dac_carry")),
                       ("sar_metrics", ("b01", "sar_fft"))):
        if key in case:
            require(kind in kinds and ("ngspice" not in case or kind == "sar_fft"))
            row["metrics"] = numbers(case[key], METRICS[kind])
    require(kind == "waveform" or row.get("metrics") or "electrical_parity" in row, "missing metrics")
    return row


def verified_cases(summary):
    fields(summary, "schema mode counts cases bundle")
    require(summary["schema"] == "zams.tier3_summary/1" and summary["mode"] == "zams",
            "expected a completed Tier-3 bundle summary")
    cases, counts, bundle = summary["cases"], summary["counts"], summary["bundle"]
    require(isinstance(cases, list) and cases and
            counts == dict(total=len(cases), passed=len(cases), failed=0, unmeasured=0)
            and all(type(n) is int for n in counts.values()), "inconsistent benchmark counts")
    fields(bundle, PINS, "osdi_sha256 zams_osdi_sha256 ngspice_osdi_sha256")
    for key, value in bundle.items():
        if key in PINS.split():
            digest(value)
        else:
            require(isinstance(value, list))
            for pin in value:
                digest(pin)
    return [public_case(case, bundle) for case in cases]


def circuit_baseline(raw, status):
    """Project only selected primitives from the existing sealed public benchmark."""
    pin = hashlib.sha256(raw).hexdigest()
    require(f"{pin}  status.json" in (DOCS / "status.sha256").read_text("ascii").splitlines(),
            "public benchmark seal mismatch")
    source = status["three_way"]
    require(status["passed"] is True and source["engines"][:2] == ["zams", "ngspice-47 KLU"])
    selected = {f"{kit}/{block}" for kit in ("SG13G2", "SKY130")
                for block in ("bandgap", "comparator", "ldo", "ring_vco", "sample_hold")}
    rows = []
    for case in source["cases"]:
        if case["name"] in selected:
            selected.remove(case["name"])
            require(case["state"] == "pass" and type(case["points"]) is int and case["points"] > 0)
            error = case["ngspice_max_error_v"]
            require(type(error) in (int, float) and 0 <= error < math.inf)
            kit, block = case["name"].split("/")
            rows.append(dict(kit=kit, block=block, points=case["points"], ngspice_max_error_v=error,
                             input_sha256=digest(case["input_sha256"])))
    require(not selected, "incomplete circuit baseline")
    return dict(status_sha256=pin, cases=sorted(rows, key=lambda r: (r["block"], r["kit"])))


def measurement_text(row):
    parity = row.get("electrical_parity", {})
    eye = parity.get("per_probe", {}).get("v(dq)", {})
    metrics = row.get("metrics") or parity.get("zams") or eye.get("zams", {})
    highlights = {
        "b01": ("conversions", "min_code", "max_code"),
        "sar_fft": ("sndr_db", "enob"),
        "dac_dc": ("code_count", "lsb_v", "max_abs_inl_lsb", "max_abs_dnl_lsb"),
        "dac_carry": ("step_v", "overshoot_v", "undershoot_v"),
        "sstl2_eye": ("eye_height_v", "eye_width_s"),
        "waveform": (),
    }
    values = [f"`{key}` {metrics[key]:.6g}" for key in highlights[row["measurement"]] if key in metrics]
    return ", ".join(values) or "See JSON"


def markdown(report):
    lines = ["# Zams subsystem benchmarks", "", SCOPE, "", "## Full subsystems", ""]
    if not report["cases"]:
        lines.append("No verified full-subsystem summaries are included in this edition.")
    else:
        lines.extend(["Zams produced identical output hashes with 1 and 20 threads for every case.", "",
                      "| Subsystem | Case | Analysis | Zams results | ngspice-47 comparison |",
                      "| --- | --- | --- | --- | --- |"])
        for row in report["cases"]:
            name = row["case_id"]
            result = "Passed" if "electrical_parity" in row else "Not run"
            analysis = "DC" if row["analysis"] == "dc" else "Transient"
            lines.append(f"| {CASES[name][0]} | `{name}` | {analysis} | {measurement_text(row)} | {result} |")
    if "circuit_baseline" in report:
        lines.extend(["", "## Circuit-block baseline", "",
                      "These individual blocks from the [public benchmark](status.md) provide context. "
                      "They do not establish full-subsystem accuracy.", "",
                      "| Block | Kit | Points | Peak absolute difference vs ngspice-47 (V) |",
                      "| --- | --- | ---: | ---: |"])
        for r in report["circuit_baseline"]["cases"]:
            lines.append(f"| `{r['block']}` | {r['kit']} | {r['points']} | {r['ngspice_max_error_v']:.6g} |")
    lines.extend(["", "## Verification", "",
                  "See the [JSON report](subsystems.json) for numerical results and input hashes. "
                  "Run `sha256sum -c docs/subsystems.sha256` from the repository root to verify both files.", "",
                  "Regenerate with `python3 scripts/generate_subsystems_report.py`" +
                  (" followed by the verified summary filenames." if report["cases"] else
                   " for the baseline. Append verified Tier-3 summary filenames to publish full-subsystem results."),
                  ""])
    return "\n".join(lines)


def generate(paths, destination):
    rows = []
    report = dict(schema="zams.subsystems/1", comparison=SCOPE)
    for path in paths or [DOCS / "status.json"]:
        raw = path.read_bytes()
        summary = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_object)
        if isinstance(summary, dict) and summary.get("schema") == 1:
            require("circuit_baseline" not in report, "duplicate baseline")
            report["circuit_baseline"] = circuit_baseline(raw, summary)
        else:
            rows.extend(verified_cases(summary))
    require(len({row["case_id"] for row in rows}) == len(rows), "duplicate case")
    report["cases"] = sorted(rows, key=lambda row: row["case_id"])
    files = {
        "subsystems.md": markdown(report).encode(),
        "subsystems.json": (json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n").encode(),
    }
    files["subsystems.sha256"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  docs/{name}\n" for name, data in files.items()
    ).encode("ascii")
    destination.mkdir(parents=True, exist_ok=True)
    for name, data in files.items():
        (destination / name).write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("summaries", type=Path, nargs="*")
    parser.add_argument("--out-dir", type=Path, default=Path("docs"),
                        help="destination docs directory (seal names are relative to the repository root)")
    args = parser.parse_args()
    try:
        generate(args.summaries, args.out_dir)
    except (OSError, UnicodeError, json.JSONDecodeError, RecursionError, OverflowError, KeyError, TypeError):
        parser.error("cannot read verified summaries or write report")
    except ValueError as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
