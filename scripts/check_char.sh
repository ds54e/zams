#!/usr/bin/env bash
# Run from any directory. Select --verify-views, --sky130, --sg13g2 MODELS_DIR PSP103_OSDI,
# or a directory containing cell.toml and pad.toml.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
bin=${1:-"$root/target/release/zams"}
input=${2:-"$root/crates/zams-cli/examples"}
tmp=$(mktemp -d)
trap 'rm -rf -- "${tmp:?}"' EXIT

compare() {
    local mode=$1 spec=$2 name=$3
    mkdir -p "$tmp/cold" "$tmp/warm"
    "$bin" char "$mode" "$spec" --cold --threads 1 --out "$tmp/cold/$name" --strict-external-check
    "$bin" char "$mode" "$spec" --threads 8 --out "$tmp/warm/$name" --strict-external-check
    cmp "$tmp/cold/$name" "$tmp/warm/$name"
}

check_inverter() {
    local supply=$1 name=$2
    cat > "$tmp/inv.toml" <<TOML
cell = "INV"
netlist = "inv.sp"
vdd = $supply
slews_ps = [20, 40]
loads_ff = [5, 15]
settle_ps = 1200
TOML
    compare --liberty "$tmp/inv.toml" "$name"
}

if [[ "$input" == --macro ]]; then
    spec="$root/crates/zams-cli/examples/macro/cell.toml"
    echo '{"slew_ps":30,"load_ff":15,"arrival_ps":0}' >"$tmp/context.json"
    cp "$root/crates/zams-cli/examples/macro/inv.sp" "$tmp/inv.sp"
    sed 's/20,40/40,20/;s/10,20/20,10/' "$spec" >"$tmp/reversed.toml"
    for threads in 1 4 12 20; do
        for mode in warm cold; do
            args=("$spec")
            if [[ "$mode" == cold ]]; then args=("$tmp/reversed.toml" --cold); fi
            stem="$tmp/$mode-$threads"
            "$bin" char --liberty "${args[@]}" --threads "$threads" --out "$stem.lib" \
                --sta-context "$tmp/context.json" --strict-external-check --audit --format json >"$stem.json"
            cmp "$tmp/warm-1.lib" "$stem.lib"
            python3 - "$tmp/warm-1.json" "$stem.json" <<'PYTHON'
import json, struct, sys
def bits(path):
    with open(path) as f:
        report = json.load(f, parse_float=lambda x: struct.pack(">d", float(x)))
    payload = report["payload"]
    return payload["measurements"], payload["sta"]
if bits(sys.argv[1]) != bits(sys.argv[2]):
    sys.exit("raw macro measurements differ")
PYTHON
        done
    done
elif [[ "$input" == --verify-views ]]; then
    cat > "$tmp/inv.sp" <<'SPICE'
* Meyer inverter
.model n nmos level=1 vto=0.32 kp=200u tox=5n
.model p pmos level=1 vto=-0.32 kp=200u tox=5n
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=1u l=0.1u
.end
SPICE
    cat > "$tmp/inv.toml" <<'TOML'
cell = "INV"
netlist = "inv.sp"
slews_ps = [18, 22]
loads_ff = [14, 16]
settle_ps = 180
max_step_ps = 0.25
TOML
    for threads in 1 8; do
        "$bin" char --verify-views "$tmp/inv.toml" --threads "$threads" --tick 10fs \
            --views "$tmp/views-$threads" --out "$tmp/report-$threads.json"
    done
    cmp "$tmp/report-1.json" "$tmp/report-8.json"
    diff -r "$tmp/views-1" "$tmp/views-8"
elif [[ "$input" == --sg13g2 ]]; then
    # Stage links so paths from the command line never enter SPICE syntax.
    ln -s "$(realpath "${3:?expected IHP models directory}")" "$tmp/models"
    ln -s "$(realpath "${4:?expected trusted psp103.osdi}")" "$tmp/psp103.osdi"
    cat > "$tmp/inv.sp" <<'SPICE'
* Nominal IHP low-voltage CMOS inverter
pre_osdi ./psp103.osdi
.lib models/cornerMOSlv.lib mos_tt
Xp y a vdd vdd sg13_lv_pmos w=1u l=0.13u
Xn y a 0 0 sg13_lv_nmos w=0.5u l=0.13u
.end
SPICE
    check_inverter 1.2 sg13g2.lib
elif [[ "$input" == --sky130 ]]; then
    cat > "$tmp/inv.sp" <<'SPICE'
* Nominal 1.8 V inverter. Resolve cards through the installed model bundle.
.lib sky130 tt
.options scale=1u
Xn y a 0 0 sky130_fd_pr__nfet_01v8 w=1 l=0.15
Xp y a vdd vdd sky130_fd_pr__pfet_01v8 w=2 l=0.15
.end
SPICE
    check_inverter 1.8 sky130.lib
else
    compare --liberty "$input/cell.toml" cell.lib
    compare --ibis "$input/pad.toml" pad.ibs
fi
