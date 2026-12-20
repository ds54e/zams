#!/usr/bin/env bash
# Exercise the unmodified command backend with an external runner.
set -euo pipefail
bin="${CARGO_TARGET_DIR:-target}/debug"
host="$(realpath "${1:-$bin/zams}")"
runner="$(realpath "${2:?"supply the external runner path as argument 2"}")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cp "$(dirname "$0")"/{sar.veryl,pins.json,plant.sp} "$work/"
cd "$work"
PATH="" "$runner" --top Sar11 --emit-ports sar.veryl > sar.ports

run_sar() {
    local name="$1"
    shift
    PATH="" "$host" cosim --netlist plant.sp --connect pins.json --top Sar11 \
        --sv sar.ports --digital-backend cmd --digital-bin "$runner" --wave-grid uniform \
        --wave "$name.xwf2" --event-log "$name.events" "$@" > "$name.log"
    grep -E '^(event_log_hash|committed_trajectory_hash)=' "$name.log" > "$name.hash"
}
run_sar cold --mode event
run_sar saved --mode event --save-at 62 sar.ckpt
run_sar resumed --mode event --restore sar.ckpt
run_sar sampled --mode sampled
for run in saved resumed sampled; do
    for suffix in events xwf2 hash; do
        cmp "cold.$suffix" "$run.$suffix"
    done
done
# 0.714111328125 V corresponds to 1462.5 LSB. A valid conversion starts at
# 12 ps, makes eleven decisions, then asserts done for one 10 ps clock.
awk -F '\t' '
    $2 == "d2a" && $3 ~ /^dac\[/ { bits[substr($3, 5) + 0] = $4 }
    $3 == "busy" && $4 == 1 { start = $1 + 0 }
    $3 == "done" && $4 == 1 { done = $1 + 0 }
    $3 == "done" && $4 == 0 { idle = $1 + 0 }
    END {
        for (i = 0; i < 11; i++) code += bits[i] * 2^i
        print "Final DAC code", code
        exit !(start == 12 && done == 122 && idle == 132 && code == 1462)
    }
' cold.events
