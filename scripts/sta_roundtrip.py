"""Replay the exact frozen pin sequences in a fresh standalone OpenSTA."""
import hashlib
import json
import pathlib
import shutil
import subprocess
import sys

work = pathlib.Path(sys.argv[1]).resolve()
frozen = (work / "paths.json").read_bytes()
dump = json.loads(frozen)
result = json.loads((work / "result.json").read_text())
paths = dump["paths"]
payload = result["payload"]
rows = payload["paths"]
if (result["schema"] != "zams.sta_paths/1" or result["status"] != "PASS"
        or dump["unannotated"] or len(rows) != len(paths)
        or payload["total"] != len(paths) or payload["passed"] != len(paths)
        or any(row[mode]["status"] != "PASS" for row in rows for mode in ("quiet", "aligned"))
        or len({p["endpoint"] for p in paths}) < 100):
    sys.exit("incomplete freeze or gate")

# The CLI can pick a bundled ngspice. Require the exact executable that
# sta_signoff.sh version-checked, and bind these results to this freeze.
reference = pathlib.Path(shutil.which("ngspice")).read_bytes()
if (payload["hashes"]["ngspice"] != hashlib.sha256(reference).hexdigest()
        or payload["hashes"]["paths"] != hashlib.sha256(frozen).hexdigest()):
    sys.exit("ngspice executable or frozen paths differ from the gated inputs")


def word(s):
    if any(c in s for c in "{}\n\r"):
        raise ValueError(f"unsupported Tcl name {s!r}")
    return "{" + s + "}"


files = dump["files"]
extractor = pathlib.Path(__file__).resolve().with_name("dump_paths.tcl")
commands = ["source " + word(str(extractor)), "m43::load_liberty " + word(files["liberty"]),
            "read_verilog " + word(files["verilog"]),
            "link_design " + word(dump["top"]), "read_sdc " + word(files["sdc"]),
            "read_spef " + word(files["spef"]), "read_sdf measured.sdf"]
for i, path in enumerate(paths):
    points = path["points"]
    args = ["find_timing_paths", "-path_delay", dump["mode"]]
    for j, p in enumerate(points):
        kind = "from" if j == 0 else "to" if j == len(points) - 1 else "through"
        args.extend([f"-{p['edge']}_{kind}", word(p["pin"])])
    commands += ["set end [lindex [" + " ".join(args) + "] 0]",
                 "set seq {}",
                 "foreach pt [get_property $end points] {lappend seq [get_full_name [$pt pin]]}",
                 'puts "ROUNDTRIP %d [$end data_arrival_time] [join $seq |]"' % i]

(work / "replay.tcl").write_text("\n".join(commands) + "\n")
proc = subprocess.run(["sta", "-exit", "replay.tcl"], cwd=work, text=True,
                      stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
(work / "replay.log").write_text(proc.stdout)
lines = [line.split() for line in proc.stdout.splitlines() if line.startswith("ROUNDTRIP ")]
if proc.returncode or "Error" in proc.stdout or "Warning" in proc.stdout or len(lines) != len(paths):
    sys.exit("incomplete SDF annotation, see replay.log")
for i, (line, row, path) in enumerate(zip(lines, rows, paths)):
    expected = row["launch_arrival"] + row["aligned"]["zams_delay"]
    points = path["points"]
    # SWIG "points" starts at Q. The dump prepends the launch CK from
    # OpenSTA's expanded report, which is already constrained by -from.
    if points[0]["cell"] in dump["launch_data"]:
        points = points[1:]
    if (row["status"] != "PASS" or row["endpoint"] != path["endpoint"] or int(line[1]) != i
            or line[3].split("|") != [p["pin"] for p in points]
            or not abs(float(line[2]) - expected) <= 1e-15):
        sys.exit(f"SDF round trip failed for {path['endpoint']}")
print(f"PASS: {len(paths)} gated paths reproduced by OpenSTA")
