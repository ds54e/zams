#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# Resolve a caller-supplied relative path before changing directories.
KT5B_TARGET_DIR="${KT5B_TARGET_DIR:-$ROOT/solver_bridge/target}"
if [[ "$KT5B_TARGET_DIR" != /* ]]; then
  KT5B_TARGET_DIR="$PWD/$KT5B_TARGET_DIR"
fi
cd "$ROOT"

echo "=== [1/4] Building KT-5b C VPI module (kt5b_vpi_oracle.vpi) ==="
iverilog-vpi --name=kt5b_vpi_oracle kt5b_vpi_oracle.c -ldl

echo "=== [2/4] Building KT-5b Rust solver bridge (libkt5b_solver.so, offline) ==="
(cd solver_bridge && CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-4}" cargo build --release --offline --locked --target-dir "$KT5B_TARGET_DIR")
cp "$KT5B_TARGET_DIR/release/libkt5b_solver.so" "$ROOT/libkt5b_solver.so"

echo "=== [3/4] Compiling SystemVerilog testbenches (iverilog -g2012) ==="
for tb in tb_sched_oracle tb_round5p2 tb_sync tb_sar tb_pll; do
  iverilog -g2012 -o "${tb}.vvp" "${tb}.sv"
done

check_contains() {
  local label="$1"
  local haystack="$2"
  local needle="$3"
  if ! grep -Fq "$needle" <<<"$haystack"; then
    echo "FAIL [$label]: missing expected substring: $needle" >&2
    echo "$haystack" >&2
    exit 1
  fi
}

echo "=== [4/4] Running KT-5b Icarus vvp Oracle & Closed-Loop Parity Suite ==="

echo "--- (a1) Post-NBA cbReadWriteSynch & cbAfterDelay cancel/reschedule ---"
out="$(vvp -M . -m kt5b_vpi_oracle tb_sched_oracle.vvp +kt5b_mode=sched +kt5b_case=cancel +kt5b_verbose)"
echo "$out"
check_contains "cancel" "$out" "SV_CANCEL_PASS"
check_contains "cancel" "$out" "cb_cancel=1 emits=1 errors=0"

echo "--- (a2) Half-up PhysTime::tick_rn rounding (3.5->4, 4.5->5, 6.2->6, 7.8->8, 10->10) ---"
out="$(vvp -M . -m kt5b_vpi_oracle tb_round5p2.vvp +kt5b_mode=sched +kt5b_case=round5p2 +kt5b_verbose)"
echo "$out"
check_contains "round5p2" "$out" "SV_ROUND_PASS"
check_contains "round5p2" "$out" "ticks=4,5,6,8,10"
check_contains "round5p2" "$out" "cb_delay=5 cb_cancel=0 emits=5 errors=0"

echo "--- (a3) Pure-C Sync Microbench (20,000 trips) ---"
out="$(vvp -M . -m kt5b_vpi_oracle tb_sync.vvp +kt5b_mode=sched +kt5b_case=sync_c +kt5b_end=20000)"
echo "$out"
check_contains "sync_c" "$out" "SV_SYNC trips=20000 received=20000 req=0 ack=0 complete=1"
check_contains "sync_c" "$out" "errors=0"

# The release baselines and the original Xezim measurements are documented in RESULTS.md.
echo "--- (b1) Live Closed-Loop KT-3 Sync Microbench (20,000 trips) ---"
out="$(vvp -M . -m kt5b_vpi_oracle tb_sync.vvp +kt5b_mode=bridge +kt5b_case=sync +kt5b_depth=1 +kt5b_end=20000 +kt5b_driver_net=0)"
echo "$out"
check_contains "sync" "$out" "SV_SYNC trips=20000 received=20000 req=0 ack=0 complete=1"
check_contains "sync" "$out" "traj_hash=acbb6ba1cbe64758 event_hash=dec20208449f1e25 boundary_events=40001"
check_contains "sync" "$out" "error=0"

echo "--- (b2) Live Closed-Loop KT-3 1,024-SAR ADC (depths {1, 8, 64}) ---"
for d in 1 8 64; do
  out="$(vvp -M . -m kt5b_vpi_oracle tb_sar.vvp +kt5b_mode=bridge +kt5b_case=sar +kt5b_depth=$d +kt5b_samples=1024 +kt5b_driver_net=0)"
  echo "$out"
  check_contains "sar-d$d" "$out" "SV_SAR samples=1024 conversions=1024 first=538 last=485 complete=1"
  check_contains "sar-d$d" "$out" "traj_hash=6427a017815cca31 event_hash=e7c9aa03d74babe4 boundary_events=32263"
  check_contains "sar-d$d" "$out" "error=0"
done

echo "--- (b3) Live Closed-Loop KT-3 2.4 GHz CP-PLL (10 us, depths {1, 8, 64}) ---"
for d in 1 8 64; do
  out="$(vvp -M . -m kt5b_vpi_oracle tb_pll.vvp +kt5b_mode=bridge +kt5b_case=pll +kt5b_depth=$d +kt5b_end=10000000 +kt5b_driver_net=8)"
  echo "$out"
  check_contains "pll-d$d" "$out" "SV_PLL end_ps=10000000 rising=24000 divider=0 complete=1"
  check_contains "pll-d$d" "$out" "traj_hash=affa7e871757af4c event_hash=d0f8f25970d33cb4 boundary_events=48338 f_locked_hz=2399999838.105866909"
  check_contains "pll-d$d" "$out" "error=0"
done

echo "=== KT-5b ALL CHECKS PASSED (BIT-EXACT MATCH TO ZAMS 0.79.0 REFERENCE HASHES) ==="
