"""Exercise full and ranked screening tables through the public CLI."""
import csv
import io
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "support"))
from cli_report import run_report
import tempfile

cli = sys.argv[1]
root = Path(__file__).resolve().parents[2]
fixtures = root / "tests/schema_v1"


def report(command, deck, *flags):
    def run(fmt, threads):
        result = run_report([cli, *(("mismatch", command[:-5]) if command.endswith("match") else (command,)), "--netlist", deck, *flags, *(["--json"] if fmt == "json" else []),
                                 "--threads", str(threads)], capture_output=True)
        assert result.returncode == 0, (result.args, result.stderr)
        return result.stdout

    def both(fmt):
        data = run(fmt, 1)
        assert data == run(fmt, 20), (command, flags, fmt)
        return data.decode()

    table = json.loads(both("json"), parse_int=float)
    header, *records = csv.reader(io.StringIO(both("csv")), strict=True)
    assert header == table["columns"] and records
    for row, record in zip(table["rows"], records, strict=True):
        for key, value, field in zip(header, row, record, strict=True):
            if isinstance(value, float):
                assert math.isfinite(value) and value.hex() == float(field).hex(), (key, value, field)
                if value == 0:
                    assert value.hex() == 0.0.hex() and field == "0", (key, value, field)
            else:
                assert field == ("" if value is None else value), (key, value, field)
    return [dict(zip(header, row, strict=True)) for row in table["rows"]]


def check(command, deck, *flags, size, groups):
    rows = report(command, deck, *flags)
    top = report(command, deck, *flags, "--top-k", "1")
    assert len(rows) == groups * size and len(top) == groups, (command, rows, top)

    def score(row):
        if "contribution" in row:
            return abs(row["contribution"] or 0.)
        if "derivative" in row:
            return abs(row["derivative"])
        key = "derivative" if command == "sens" else "sensitivity"
        return math.hypot(row[key + "_real"], row[key + "_imag"])

    for i, winner in enumerate(top):
        group = rows[i * size:(i + 1) * size]
        # Includes the complete, untruncated total and any missing fields.
        assert winner == max(group, key=score), (command, winner, group)
        if winner.get("sigma") is not None:
            assert math.isclose(winner["sigma"] ** 2,
                                math.fsum(r["contribution"] for r in group), rel_tol=1e-14)
        if "rms" in winner:
            assert math.isclose(winner["rms"], math.sqrt(winner["cov_rr"] + winner["cov_ii"]),
                                rel_tol=1e-14)
    return top


probe = ("--probe", "v(out)")
grid = ("--start", "1", "--stop", "10000", "--points", "21")
check("sens", fixtures / "linear.sp", size=3, groups=1)
check("sens", fixtures / "linear.sp", *grid, size=5, groups=21)
check("tranmatch", fixtures / "divider.sp", *probe, "--threshold", "0.125",
      "--direction", "falling", size=2, groups=1)
check("stbmatch", fixtures / "feedback.sp", size=1, groups=3)
check("acmatch", root / "examples/acmatch.scs", *grid, size=2, groups=21)
check("acmatch", fixtures / "bridge.sp", "--probe", "v(a,b)", "--cmrr", "Vp,Vn",
      size=1, groups=1)
check("hbmatch", root / "examples/hbmatch.scs", size=2, groups=3)

with tempfile.TemporaryDirectory() as tmp:
    deck = Path(tmp, "many.sp")
    # Uneven worker batches, an exact tie at the cutoff, and both sweep prefixes.
    draws = "\n".join(f".param z{i}=agauss(0,1,1)" for i in range(21))
    total = "+".join(f"{min(i, 19)}*z{i}" for i in range(21))
    deck.write_text(f"""draw ordering
{draws}
.step param corner list -0 1
Vin in 0 1
R1 in out {{1000+corner+{total}}}
R2 out 0 1000
.dc Vin list -0 1
.end
""")
    winners = check("dcmatch", deck, *probe, size=21, groups=4)
    assert [r["draw"] for r in winners] == ["z0.[0]", "z19.[0]"] * 2, winners

    # Without the outer sweep the full worker budget goes to the 21 draw sites.
    deck.write_text(deck.read_text().replace(".step param corner list -0 1", ".param corner=1"))
    check("dcmatch", deck, *probe, size=21, groups=2)
    deck.write_text((fixtures / "feedback.sp").read_text().replace("R1 p 0 1", "R1 p 0 {agauss(1,.01,1)}"))
    check("stbmatch", deck, size=2, groups=3)
