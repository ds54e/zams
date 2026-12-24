#!/usr/bin/env bash
# Extract a boundary point from a trusted linked design. SDC executes as Tcl.
set -euo pipefail
if [[ $# != 6 ]]; then
    echo "usage: $0 library.lib design.v constraints.sdc top instance/input instance/output" >&2
    exit 2
fi
sta=${STA_BIN:-$(command -v sta || command -v opensta)} || exit 5
[[ $("$sta" -version) == 3.1.0 ]] || exit 5
stage=$(mktemp -d)
trap 'rm -f -- "$stage/report" "$stage/run.tcl" "$stage/log"; rmdir -- "$stage"' EXIT
export LIBFILE=$1 DESIGNFILE=$2 SDCFILE=$3 TOPCELL=$4 INPIN=$5 OUTPIN=$6 REPORTFILE=$stage/report
cat >"$stage/run.tcl" <<'TCL'
read_liberty $::env(LIBFILE)
read_verilog $::env(DESIGNFILE)
link_design $::env(TOPCELL)
read_sdc $::env(SDCFILE)
report_checks -unconstrained -through [get_pins $::env(INPIN)] -through [get_pins $::env(OUTPIN)] -fields {slew input_pin capacitance} -digits 17 -no_line_splits > $::env(REPORTFILE)
puts CONTEXT_COMPLETE
TCL
HOME="$stage" "$sta" -exit "$stage/run.tcl" >"$stage/log" 2>&1 || { cat "$stage/log" >&2; exit 4; }
if grep -Eiq 'warning|error|fatal' "$stage/log" || ! grep -qx CONTEXT_COMPLETE "$stage/log"; then
    cat "$stage/log" >&2
    exit 4
fi
python3 - "$stage/report" "$5" "$6" <<'PY'
import json, sys
_, path, a, y = sys.argv
point = {}
with open(path) as report:
    for row in report:
        parts = row.split()
        if len(parts) < 6:
            continue
        if parts[-2] == a:
            point["slew_ps"] = float(parts[-6]) * 1000
            point["arrival_ps"] = float(parts[-4]) * 1000
        if parts[-2] == y:
            point["load_ff"] = float(parts[-7]) * 1000
            break
if len(point) != 3:
    sys.exit("missing boundary point")
print(json.dumps(point, allow_nan=False))
PY
