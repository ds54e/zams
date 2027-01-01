# KT-5b: Icarus Verilog (`iverilog`/`vvp`) Thin VPI Scheduler Oracle Results

> **Historical note:** These VPI parity measurements document Zams Icarus Verilog 12.0 synchronization verification. See [`CONTRIBUTING.md`](../CONTRIBUTING.md) for current reproduction commands.

## 1. Objective & Architecture
Independent third-party IEEE 1800-2023 §38.36 VPI validation of Xezim's VPI mode ③ scheduling/cancellation protocol (`cbValueChange` → coalesced `cbReadWriteSynch` → `cbAfterDelay` + `vpi_remove_cb` cancel/reschedule → `vpi_put_value(..., vpiNoDelay)`) using **Icarus Verilog 12.0** (`/usr/bin/iverilog -g2012`, `/usr/bin/vvp`, `/usr/bin/iverilog-vpi`).

- **`kt5b_vpi_oracle.c` → `kt5b_vpi_oracle.vpi`**: Standard C VPI module implementing the scheduler callbacks for the KT-5b oracle.
- **`solver_bridge/` → `libkt5b_solver.so`**: Standalone Rust `cdylib` with path dependencies on `crates/zams-api` and `crates/zams-solve`, exposing the KT-3 adapter and analog solver to VPI.
- **Reproduce**: `./run_kt5b.sh` (offline, `CARGO_BUILD_JOBS` defaults to 4).

---

## 2. Suite (a): Pure-C Deterministic IEEE 1800 VPI Scheduler Oracle

| Test Case | Testbench | Checked Semantics | Result | Trace Hash | Callbacks (`vc / rw / delay / cancel / emit`) |
| :--- | :--- | :--- | :---: | :---: | :---: |
| **`cancel`** | `tb_sched_oracle.sv` | Time-0 `cbReadWriteSynch` quiescence; post-NBA `din <= 8'hA5` observed at `t=2` in `cbReadWriteSynch` (not pre-NBA); `din <= 8'h5A` at `t=4` cancels pending `t=10` `cbAfterDelay` via `vpi_remove_cb` and reschedules `t=7` (`t=10` never fires, `t=7` emits `dout=1`) | **PASS** (`0` errs) | `c81456f0bbe28679` | `3 / 3 / 1 / 1 / 1` |
| **`round5p2`** | `tb_round5p2.sv` | Sub-tick `PhysTime::tick_rn` round-half-up (Verilog-AMS §7.3.6) on `1 ns` grid: `3500 ps → 4`, **`4500 ps → 5`**, `6200 ps → 6`, `7800 ps → 8`, `10000 ps → 10` | **PASS** (`0` errs) | `96cf82a3f79de52e` | `1 / 1 / 5 / 0 / 5` |
| **`sync_c`** | `tb_sync.sv` | Pure-C closed-loop `req ↔ ack` memoryless handshake (`20,000` trips) | **PASS** (`received=20000`, `0` errs) | `e86bd6091a4a3a04` | `20000 / 20001 / 1 / 0 / 20001` |

---

## 3. Live closed-loop KT-3 benchmarks

### Zams 0.79.0 release baselines

`run_kt5b.sh` checks these Icarus 12.0 results at every listed queue depth. The reference run used Rust 1.100.0 on Linux x86_64.

| Fixture | Depths | Trajectory hash | Event hash | Boundary events |
| --- | --- | --- | --- | ---: |
| Sync | 1 | `acbb6ba1cbe64758` | `dec20208449f1e25` | 40,001 |
| SAR | 1, 8, 64 | `6427a017815cca31` | `e7c9aa03d74babe4` | 32,263 |
| PLL | 1, 8, 64 | `affa7e871757af4c` | `d0f8f25970d33cb4` | 48,338 |

The shared math kernels in `v0.79.0` changed the SAR trajectory and event hashes. All 1,024 conversion codes matched the previous baseline at each depth (first code 538, last code 485). The boundary count stayed at 32,263.

At every PLL depth, the locked frequency was 2,399,999,838.105866909 Hz. Enforcing the binary64 realized `max_step` bound in `v0.5.1` updated the trajectory and event hashes while preserving all boundary counts, SAR conversion codes, and bit-exact depth `{1, 8, 64}` parity.

Earlier checks also exercised the solver without the Icarus scheduler. For sync, `replay_recorded_da` drove the request low at tick 0 and toggled it every nanosecond through tick 20,000. For the PLL, `run_cp_pll_standalone` with VCO driver net 8 reproduced the trajectory hash and locked frequency. Replaying its trace with the two initial low drives from the SV harness also reproduced the boundary count.

### Historical Icarus 12.0 and Xezim comparison

The following measurements record the original cross-simulator comparison. The sync trajectory, SAR hashes and PLL results have since changed. Cross-simulator parity for those new hashes remains unverified.

All three KT-3 benchmarks were compiled from the SystemVerilog testbenches in this directory via `iverilog -g2012` and driven live in closed loop under Icarus `vvp` against `zams-solve` (`AnalogSolverBridge` + `VpiSolverAdapter`).

| Benchmark | Depths | Icarus `vvp` `traj_hash` | Xezim Published `traj_hash` | Icarus `vvp` `event_hash` | Xezim Published `event_hash` | `boundary_events` | Physical / Digital Output | Wall (`vvp`) | Parity |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :---: |
| **Sync Microbench** (`20,000` trips) | `1` | `fbe8b0e67987fa87` | `fbe8b0e67987fa87` | `dec20208449f1e25` | `dec20208449f1e25` | `40,001 == 40,001` | `received = 20,000 / 20,000`, `complete = 1` | `0.15 s` | **100% BIT-EXACT** |
| **1,024-SAR ADC** (`1,024` samples, `20 ns/bit`) | `{1, 8, 64}` | `ca1a3cd593154e3f` | `ca1a3cd593154e3f` | `5082db04b466433d` | `5082db04b466433d` | `32,263 == 32,263` | `conversions = 1,024`, `first = 538`, `last = 485` (all 3 depths identical) | `3.19–3.85 s` | **100% BIT-EXACT** |
| **2.4 GHz CP-PLL** (`10 µs`, `40 MHz` ref, `N=60`) | `{1, 8, 64}` | `be7a7e11a232125c` | `be7a7e11a232125c` | `925d9c22f13e42dc` | `925d9c22f13e42dc` | `48,338 == 48,338` | `rising = 24,000`, `f_locked = 2,399,999,838.105675697 Hz` (all 3 depths identical) | `0.05 s` | **100% BIT-EXACT** |

Callback telemetry on Icarus 12.0 `vvp`:
- **Sync (`20,000` trips)**: `cb_vc=20,000`, `cb_rw=20,001`, `cb_delay=20,000`, `cb_cancel=0`, `emits=20,000`.
- **1,024-SAR (`depth 1/8/64`)**: `cb_vc=10,752`, `cb_rw=10,771`, `cb_delay=57,827`, `cb_cancel=8,697`, `emits=12,804`.
- **2.4 GHz CP-PLL (`depth 1/8/64`)**: `cb_vc=1,600`, `cb_rw=20,185`, `cb_delay=67,617`, `cb_cancel=21`, `emits=48,000`.

---

## 4. Documented IEEE 1800 Scheduler Observations (Icarus 12.0 `vvp` vs Xezim)
1. **End-of-simulation region (`#0; $finish;` vs `final` / `max_time`)**:
   - Calling `$finish` in `#0` (Inactive region) at `t = end` terminates Icarus `vvp` *before* `cbReadWriteSynch` fires at `t = end` (dropping the final tick's `ack` toggle on `tb_sync.sv`: `received = 19,999` instead of `20,000`).
   - Matching Xezim's `max_time = end` by omitting `$finish` (letting `vvp` naturally drain Active → Inactive → NBA → `cbReadWriteSynch` → Postponed at `t = end`, and reporting in a `final` block) produces 100% bit-exact parity (`received = 20,000`, `40,001` boundary events).
2. **`vpi_remove_cb` handle lifecycle**:
   - Per IEEE 1800 §38.36, `vpi_remove_cb(timer)` both cancels and releases the callback handle in Icarus `vvp`; `kt5b_vpi_oracle.c` never double-frees a removed handle, and clears `timer = NULL` cleanly inside `wake()` (verified across `8,697` SAR cancellations and `21` PLL cancellations with `0` errors).
3. **`event_hash` `AmsDriverHandle.net` ID**:
   - `committed_trajectory_hash` is completely independent of simulator signal numbering and matches Xezim bit-for-bit across all 3 benchmarks (`fbe8b0e67987fa87`, `ca1a3cd593154e3f`, `be7a7e11a232125c`).
   - `event_hash` includes `AmsDriverHandle.net` (Xezim's alphabetically sorted signal ID: `0` for `ack` in Sync and `cmp` in SAR; `8` for `vco_clk` in PLL). Passing `+kt5b_driver_net=8` for PLL matches Xezim's published `925d9c22f13e42dc` bit-for-bit as well (with `+kt5b_driver_net=0`, `event_hash = a6b4890bd6434bcc` with the identical `be7a7e11a232125c` trajectory and `48,338` events).
4. **No IEEE 1800 semantic divergences observed**:
   - `cbAfterDelay` → `vpi_put_value(..., vpiNoDelay)` wakes `#0` Inactive sampling (`tb_sar.sv`), `always @(posedge vco_clk)` (`tb_pll.sv`), and `always @(ack)` (`tb_sync.sv`) in identical delta-cycle order to Xezim, and `cbReadWriteSynch` observes post-NBA settled values identically in both simulators.
