"""Exercise the public executable against the checked-in v1 JSON and CSV contract."""
import csv
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        assert key not in result, f"duplicate JSON key {key!r}"
        result[key] = value
    return result


def invalid_constant(token):
    raise ValueError(f"invalid JSON number {token}")


def parse(data):
    # JSON has one numeric type. Parsing integer tokens as floats preserves -0.
    return json.loads(data.decode("utf-8"), object_pairs_hook=unique_object,
                      parse_int=float, parse_constant=invalid_constant)


def compare(actual, expected, path):
    # Python considers True == 1 and -0.0 == 0.0. Both distinctions matter here.
    assert type(actual) is type(expected), (path, actual, expected)
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys(), (path, actual.keys(), expected.keys())
        tiny_harmonic = (
            not sys.platform.startswith("linux")
            and isinstance(expected.get("amplitude"), float)
            and abs(expected["amplitude"]) < 1e-10
        )
        for key in expected:
            if tiny_harmonic and key == "phase_deg":
                assert isinstance(actual[key], float) and math.isfinite(actual[key]) and -180.0 <= actual[key] <= 180.0, (path, key, actual[key])
            else:
                compare(actual[key], expected[key], f"{path}.{key}")
    elif isinstance(expected, list):
        assert len(actual) == len(expected), (path, len(actual), len(expected))
        tiny_four_row = (
            not sys.platform.startswith("linux")
            and len(expected) == 7
            and isinstance(expected[0], str)
            and isinstance(expected[4], float)
            and abs(expected[4]) < 1e-10
        )
        for i, value in enumerate(expected):
            if tiny_four_row and i == 5:
                assert isinstance(actual[i], float) and math.isfinite(actual[i]) and -180.0 <= actual[i] <= 180.0, (path, i, actual[i])
            else:
                compare(actual[i], value, f"{path}[{i}]")
    elif isinstance(expected, float):
        assert math.isfinite(actual), (path, actual, expected)
        if sys.platform.startswith("linux"):
            assert actual.hex() == expected.hex(), (path, actual, expected)
        elif expected == 0.0:
            assert actual == 0.0 and math.copysign(1.0, actual) == math.copysign(1.0, expected), (path, actual, expected)
        else:
            assert abs(actual - expected) <= 1e-12 * max(1.0, abs(expected)), (path, actual, expected)
    else:
        assert actual == expected, (path, actual, expected)


def check_csv(data, table):
    columns, rows = table["columns"], table["rows"]
    assert columns and len(set(columns)) == len(columns) and rows
    header, *records = csv.reader(io.StringIO(data.decode("utf-8")), strict=True)
    compare(header, columns, "csv.columns")
    assert len(records) == len(rows), (len(records), len(rows))
    for i, (fields, row) in enumerate(zip(records, rows)):
        assert len(fields) == len(row) == len(columns), (i, fields, row)
        for name, text, expected in zip(columns, fields, row):
            actual = float(text) if isinstance(expected, float) else text
            compare(actual, "" if expected is None else expected, f"csv.rows[{i}].{name}")


def run(argv, error=None, *, exit_code=0):
    groups = {
        "dcmatch": ["mismatch", "dc"], "stbmatch": ["mismatch", "stb"],
        "acmatch": ["mismatch", "ac"], "tranmatch": ["mismatch", "tran"],
        "hbmatch": ["mismatch", "hb"], "gm-id": ["dc", "--gm-id"],
        "tf": ["dc", "--tf"], "xf": ["ac", "--xf"], "pz": ["ac", "--pz"],
        "soa": ["sim", "--soa"], "pac": ["pss", "--pac"],
        "pnoise": ["pss", "--pnoise"], "fft": ["wave", "fft"], "four": ["wave", "four"],
    }
    command = [*groups.get(argv[0], [argv[0]]), *argv[1:]]
    result = subprocess.run([sys.argv[1], *command], capture_output=True, timeout=30)
    if error is not None:
        assert result.returncode in (2, 3, 4), result
        if "--json" in argv:
            document = parse(result.stdout)
            assert document["schema"] == "zams.result/3"
            assert document["exit_code"] == result.returncode
            assert document["diagnostics"][-1]["message"] == error
        else:
            assert not result.stdout, result
        assert result.stderr.decode().splitlines()[-1] == f"zams: {error}", result
    else:
        assert result.returncode == exit_code, result
        assert result.stdout.endswith(b"\n"), result
    return result.stdout


def unified(report, code=0):
    document = parse(report)
    assert document["schema"] == "zams.result/3" and document["exit_code"] == code
    assert not document["truncated"]
    workers = document["provenance"].pop("threads")
    assert document["determinism"].pop("thread_count") == (workers or 1)
    return document


def table_fields(document):
    run, = document["runs"]
    table = run["table"]
    assert table["total_rows"] == len(table["rows"]) and not table["truncated"]
    result = {"columns": [c["name"] for c in table["columns"]], "rows": table["rows"]}
    for field in ("measurements", "measurement_runs", "stability", "reason_code"):
        if field in run:
            result[field] = run[field]
    return result


def check(case):
    argv = case["argv"]
    if argv[0] == "soa":
        monitors = case["json"] if isinstance(case["json"], list) else [case["json"]]
        actual = parse(run(argv, exit_code=int(any(m["violated"] for m in monitors))))
        compare(actual, case["json"], "json")
        for monitor in actual if isinstance(actual, list) else [actual]:
            assert monitor["schema_version"] == 1
        return
    transient = argv[0] == "sim"
    budgets = (None,) if argv[0] in ("four", "fft", "sens") else ("1", "20")
    for threads in budgets:
        args = argv if threads is None else [*argv, "--threads", threads]
        expected = case.get("json", {}).copy()
        unresolved = argv[0] == "mc" and any("unresolved" in row for row in expected["rows"])
        code = 5 if unresolved else 0
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp, "report.json")
            preview = parse(run([*args, "--json", "-o", dest], exit_code=code))
            report = unified(dest.read_bytes(), code)
            assert preview["schema"] == "zams.result/3" and preview["exit_code"] == code
            assert preview["total_rows"] == len(report["runs"])
        if expected:
            assert expected.pop("schema_version") == 1
        if transient:
            runs = []
            for item in report["runs"]:
                row = item.copy()
                assert row.pop("analysis") == "tran"
                assert row.pop("index") == len(runs)
                assert row.pop("table") is None
                row.pop("metrics")
                coords = row.pop("coordinates")
                if coords:
                    row["parameters"] = coords
                assert not row["prune_stubs"] and row["pruned_floating_stubs"] == 0
                for field in ("abstol", "chgtol", "chord_depth", "customized", "errpreset", "fold",
                              "method", "mx_step_policy", "ordering_policy", "prune_stubs",
                              "pruned_floating_stubs", "rc_fmax", "reduced_newton", "reltol",
                              "solvpol2_sha256", "sparse_lu_mode", "step_ladder", "tral_certify",
                              "trtol", "vntol"):
                    row.pop(field)
                runs.append(row)
            actual = {"runs": runs} if "runs" in expected else runs[0]
        else:
            actual = table_fields(report)
        if "orbit_samples" in case:
            # Check the complete large waveforms against CSV, plus their
            # independent period, swing and endpoint constraints.
            assert set(actual) == {"columns", "rows"}
            assert actual["columns"] == ["time_s", "v(tank)"]
            assert len(actual["rows"]) == case["orbit_samples"]
            times, volts = zip(*actual["rows"])
            assert all(a < b for a, b in zip(times, times[1:]))
            assert math.isclose(times[-1] - times[0], 2 * math.pi * math.sqrt(50e-9 * 200e-12),
                                rel_tol=1e-3)
            assert math.isclose(max(volts) - min(volts), case["swing_v"], rel_tol=1e-3)
            assert abs(volts[-1] - volts[0]) < 1e-6
        else:
            compare(actual, expected, "json")
        default = run(args, exit_code=code)
        if transient:
            check_csv(default, case["waveform"])
            with tempfile.TemporaryDirectory() as tmp:
                dest = Path(tmp, "report.json")
                run([*args, "--json", "-o", dest])
                compare(unified(dest.read_bytes()), report, "report")
        else:
            check_csv(default, actual)
            if argv[0] != "cosim":
                assert run([*args, "--format", "csv"], exit_code=code) == default
        if threads != "20":
            serial = report, default
        else:
            assert (report, default) == serial, f"stdout changed with --threads 20 for {argv}"


def check_gm_id(library):
    columns = ["source_value", "instance", "gm_S", "gds_S", "vth_V", "vdsat_V",
               "cgg_F", "region", "id_A", "gm_over_id_per_V"]
    for selection, devices in (([], ["mp", "mn"]), (["--instance", "MP"], ["mp"])):
        args = ["gm-id", "--netlist", "gm_id.sp", "--osdi", library, *selection]
        report = run([*args, "--json"])
        table = table_fields(unified(report))
        compare(table["columns"], columns, "columns")
        expected = [[gate, dev] for gate in (1.0, 0.0, 0.75) for dev in devices]
        compare([row[:2] for row in table["rows"]], expected, "biases")
        for row in table["rows"]:
            gate, device, gm, gds, vth, vdsat, cgg, region, current, ratio = row
            assert all(type(v) is float and math.isfinite(v)
                       for v in (gm, gds, vth, vdsat, cgg, current)), row
            assert region is None, row
            if gate == 0:
                assert abs(current) <= 1e-9 and ratio is None, row
            else:
                sign = -1 if device == "mp" else 1
                assert sign * current > 1e-9 and gm > 0, row
                compare(ratio, gm / abs(current), f"{device} at {gate} V")
        default = run(args)
        check_csv(default, table)
        assert run([*args, "--format", "csv"]) == default
        assert run([*args, "--json"]) == report


if sys.argv[2] == "gm-id":
    check_gm_id(sys.argv[3])
    sys.exit(0)


corpus = parse(Path("golden.json").read_bytes())
assert corpus["schema_version"] == 1
family = sys.argv[2]
assert corpus[family]
if sys.argv[3:] == ["glibc234"]:
    # Select complete reference rows before running the executable.
    legacy = parse(Path("rows_glibc234.json").read_bytes())
    for case in corpus[family]:
        key = " ".join(case["argv"])
        if key in legacy:
            case["json"]["rows"] = legacy[key]
for case in corpus[family]:
    print("checking", *case["argv"], file=sys.stderr)
    if family == "errors":
        for threads in ("1", "20"):
            run([*case["argv"], "--threads", threads], case["error"])
    else:
        check(case)
