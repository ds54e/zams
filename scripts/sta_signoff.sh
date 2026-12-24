#!/usr/bin/env bash
# Run in the parent of the staged PDK directories. No download or model
# qualification is implicit. Preserve the frozen dump even on a failed gate.
set -euo pipefail
case "${1:-}" in
    SG13G2|SKY130|GF180MCU) ;;
    *) echo "usage: $0 SG13G2|SKY130|GF180MCU" >&2; exit 2 ;;
esac
scripts=$(cd "$(dirname "$0")" && pwd)
binary=$scripts/../target/release/zams
cd "$1"
export LC_ALL=C
work=$(mktemp -d "$PWD/signoff.XXXXXXXX")
echo "Signoff evidence in $work"
export HOME=$work
[[ $(openroad -version) == 26Q1-2938-g0e2d771c5e* && $(sta -version) == 3.1.0 ]] || exit 5
ngspice -v | grep -q 'ngspice-47 ' || exit 5
sha256sum --strict -c upstream.sha256 || exit 5
python3 - "$1" <<'PY' || exit 5
import json, pathlib, sys
kit = pathlib.Path(".")
pinned = {line[66:] for line in pathlib.Path("upstream.sha256").read_text().splitlines()}
required = {"design.odb", "design.sdc", "cells.lib", "cells.sp", "models.lib",
            "rcx.rules", "corner.tcl", "qualification.json"}
required.update(str(p) for p in kit.rglob("*") if p.suffix.lower() in (".lib", ".osdi"))
if missing := required - pinned:
    sys.exit(f"missing upstream hashes for {sorted(missing)}")
q = json.loads(pathlib.Path("qualification.json").read_text())
if (q["pdk"] != sys.argv[1] or q["status"] != "PASS" or not q["required_devices"]
        or set(q["required_devices"]) - set(q["qualified_devices"])):
    sys.exit("qualify every device used by this cell library before signoff")
PY
cat > "$work/extract.tcl" <<'TCL'
read_db design.odb
define_process_corner -ext_model_index 0 typical
extract_parasitics -ext_model_file rcx.rules -coupling_threshold 0
write_spef $::env(HOME)/design.spef
write_verilog $::env(HOME)/design.v
TCL
openroad -exit "$work/extract.tcl" >"$work/openroad.log" 2>&1 || exit 5
cp "$scripts/dump_paths.tcl" "$work/"
cat > "$work/freeze.tcl" <<'TCL'
source $::env(HOME)/dump_paths.tcl
set launch_data {}
source corner.tcl
set dir $::env(HOME)
set files [dict create verilog $dir/design.v spef $dir/design.spef sdc design.sdc liberty cells.lib cells cells.sp models models.lib openroad [auto_execok openroad] upstream upstream.sha256]
set f [open upstream.sha256]
while {[gets $f line] >= 0} {
    set path [string range $line 66 end]
    dict set files input/$path $path
}
close $f
m43::dump $dir/paths.json $top $files $section $mode 100 $launch_data
TCL
sta -exit "$work/freeze.tcl" >"$work/opensta.log" 2>&1 || exit 5
test -s "$work/paths.json" || exit 5
sha256sum "$work/paths.json" >"$work/frozen.sha256"
args=()
shopt -s nullglob
for model in *.osdi; do args+=(--osdi "$PWD/$model"); done
"$binary" check --sta-paths "$work/paths.json" --min-paths 100 "${args[@]}" \
    --sdf "$work/measured.sdf" >"$work/result.json"
sha256sum --strict -c "$work/frozen.sha256" || exit 5
sha256sum --strict -c upstream.sha256 || exit 5
python3 "$scripts/sta_roundtrip.py" "$work" || exit 5
