# Zams public benchmark

Benchmark **PASS** · 68 passed · 0 failed · 0 skipped

**Promotion passed.** The benchmark verdict excludes foundry speed. Promotion also requires complete coverage and no VACASK skips.

Run `./scripts/zams-bench.sh --verify` from the repository root to check the SHA-256 hashes of this report, the [case results and input hashes](status.json) and the [host-dependent timings](timings.json). Verification requires no model downloads. To repeat the simulations, follow the [reproduction steps](provenance.md#published-evidence).

## Promotion gates

| Check | Required | Measured | Result |
| --- | --- | --- | --- |
| Tier-A convergence | 60/60 | 60/60 | Pass |
| SG13G2 vs ngspice-47 KLU | 20/20 above 1.00× | 20/20, minimum 1.162641× on `ring_vco` | Pass |
| SKY130 vs ngspice-47 KLU | 20/20 at least 1.20× | 20/20, minimum 1.306230× on `ring_vco` | Pass |
| Peak error vs ngspice-47 KLU | ≤ 2.0 mV | 0.018234435804752314 mV on `SKY130/buffer` | Pass |
| 1 vs 20 threads | 0 ULP | 60/60 byte-identical successful outputs | Pass |
| VACASK 0.3.4 | No skips | 41/41 passed, 0 skipped | Pass |
| `*match` vs naive Monte Carlo | 5/5 at least 100× | 5/5, minimum 330.678310× | Pass |
| Deliberate faults | 6/6 detected | 6/6 detected | Pass |

## Measurement procedure

Run `./scripts/zams-bench.sh --warmup 1 --repeats 3` with the two-kit bundle. Each run covers the full corpus and uses the same mismatch seed. The runner checks that case results and input hashes agree across runs. It excludes warm-up timings from the medians.

Each `runs_ns` entry in [timings.json](timings.json) pairs the one-thread Zams and reference process times in run order, including startup and output. Speedup divides the median reference time by the median Zams time. Gates use unrounded values.

## DC divider

The DC sweep checks 1,001 divider voltages at a gain of 0.5.

| Engine | Result |
| --- | --- |
| zams | pass |
| ngspice-47 KLU | pass |
| VACASK | pass |

## 3-way comparison of Zams, ngspice-47 KLU and VACASK 0.3.4

VACASK comparisons · 41 passed · 0 failed · 0 skipped

The table shows peak absolute voltage differences from Zams on the same grid (2 mV limit). The [one-thread timings](timings.json) include process startup and output. VACASK reads a native deck generated before timing and uses the same OSDI file as Zams. ngspice uses native BSIM4 for SKY130.

On the foundry decks, Zams and ngspice use `reltol=1e-6`, `abstol=1e-14` and `vntol=1e-9`. VACASK uses the same settings for SG13G2. For SKY130, VACASK uses `abstol=1e-12` to accommodate roundoff in the access resistances, DC `reltol=1e-6` and transient `reltol=5e-5` to prevent time step collapse. The voltage tolerance and transient step limits are unchanged.

Only an absent VACASK executable skips comparisons. A failed probe or simulation fails the benchmark. These comparisons leave the Tier-A count unchanged. Peak error vs VACASK was 0.03082926273169362 mV on `SKY130/transmission_gate`.

| Circuit | Model | Points | ngspice (V) | VACASK (V) | VACASK result |
| --- | --- | ---: | ---: | ---: | --- |
| `DC divider` | divider | 1001 | 4.440892e-16 | 5.551115e-17 | pass |
| `SG13G2/transfer` | psp103.osdi | 9 | 2.855239e-8 | 2.325871e-10 | pass |
| `SG13G2/n_mirror` | psp103.osdi | 9 | 5.871523e-9 | 5.871521e-9 | pass |
| `SG13G2/p_mirror` | psp103.osdi | 9 | 2.343958e-8 | 3.168570e-8 | pass |
| `SG13G2/widlar` | psp103.osdi | 9 | 1.612186e-8 | 1.612186e-8 | pass |
| `SG13G2/cascode_mirror` | psp103.osdi | 9 | 1.989275e-9 | 1.555434e-10 | pass |
| `SG13G2/source_follower` | psp103.osdi | 9 | 4.548314e-8 | 4.548314e-8 | pass |
| `SG13G2/diode_load` | psp103.osdi | 9 | 5.584244e-8 | 3.267174e-8 | pass |
| `SG13G2/comparator` | psp103.osdi | 9 | 2.194254e-9 | 2.236409e-9 | pass |
| `SG13G2/bandgap` | psp103.osdi | 9 | 2.362187e-9 | 2.901197e-9 | pass |
| `SG13G2/ldo` | psp103.osdi | 9 | 4.857631e-8 | 3.050666e-8 | pass |
| `SG13G2/buffer` | psp103.osdi | 200 | 1.186899e-5 | 1.000988e-5 | pass |
| `SG13G2/nand` | psp103.osdi | 200 | 4.111938e-6 | 1.082933e-5 | pass |
| `SG13G2/nor` | psp103.osdi | 200 | 2.396896e-6 | 1.735842e-6 | pass |
| `SG13G2/sample_hold` | psp103.osdi | 200 | 1.208453e-6 | 5.477304e-6 | pass |
| `SG13G2/transmission_gate` | psp103.osdi | 200 | 4.576574e-6 | 1.873297e-5 | pass |
| `SG13G2/mux` | psp103.osdi | 200 | 7.460284e-6 | 1.042202e-5 | pass |
| `SG13G2/tristate` | psp103.osdi | 200 | 1.998876e-6 | 5.758823e-6 | pass |
| `SG13G2/current_starved` | psp103.osdi | 200 | 1.220639e-6 | 1.289171e-6 | pass |
| `SG13G2/differential_switch` | psp103.osdi | 200 | 1.080603e-6 | 1.698455e-6 | pass |
| `SG13G2/ring_vco` | psp103.osdi | 200 | 2.434502e-6 | 1.085514e-5 | pass |
| `SKY130/transfer` | bsim4_ecl.osdi | 9 | 4.472793e-8 | 1.664761e-8 | pass |
| `SKY130/n_mirror` | bsim4_ecl.osdi | 9 | 8.095332e-8 | 1.488107e-8 | pass |
| `SKY130/p_mirror` | bsim4_ecl.osdi | 9 | 9.316798e-8 | 2.423196e-9 | pass |
| `SKY130/widlar` | bsim4_ecl.osdi | 9 | 4.194700e-8 | 6.699177e-8 | pass |
| `SKY130/cascode_mirror` | bsim4_ecl.osdi | 9 | 1.006915e-8 | 1.474320e-9 | pass |
| `SKY130/source_follower` | bsim4_ecl.osdi | 9 | 3.591953e-8 | 8.059639e-8 | pass |
| `SKY130/diode_load` | bsim4_ecl.osdi | 9 | 4.614554e-7 | 8.179709e-7 | pass |
| `SKY130/comparator` | bsim4_ecl.osdi | 9 | 1.049864e-7 | 1.458513e-10 | pass |
| `SKY130/bandgap` | bsim4_ecl.osdi | 9 | 9.436561e-9 | 6.219525e-8 | pass |
| `SKY130/ldo` | bsim4_ecl.osdi | 9 | 2.996131e-8 | 7.667814e-9 | pass |
| `SKY130/buffer` | bsim4_ecl.osdi | 200 | 1.823444e-5 | 1.899857e-5 | pass |
| `SKY130/nand` | bsim4_ecl.osdi | 200 | 5.905011e-6 | 1.325319e-5 | pass |
| `SKY130/nor` | bsim4_ecl.osdi | 200 | 3.529673e-6 | 6.042125e-6 | pass |
| `SKY130/sample_hold` | bsim4_ecl.osdi | 200 | 1.863999e-6 | 8.484559e-6 | pass |
| `SKY130/transmission_gate` | bsim4_ecl.osdi | 200 | 6.332157e-6 | 3.082926e-5 | pass |
| `SKY130/mux` | bsim4_ecl.osdi | 200 | 8.174771e-6 | 2.640910e-5 | pass |
| `SKY130/tristate` | bsim4_ecl.osdi | 200 | 3.007625e-6 | 8.721035e-6 | pass |
| `SKY130/current_starved` | bsim4_ecl.osdi | 200 | 1.365388e-6 | 1.056206e-5 | pass |
| `SKY130/differential_switch` | bsim4_ecl.osdi | 200 | 1.349175e-6 | 7.113947e-6 | pass |
| `SKY130/ring_vco` | bsim4_ecl.osdi | 200 | 1.327463e-5 | 2.631314e-5 | pass |

## Mismatch speed and accuracy

Each `*match` command must reach at least 100× speedup over naive Monte Carlo (seed 8732, one thread). The sample standard deviation must fall within 5% of the projected σ.

| Command | Trials | Projected σ | MC σ | Speedup | Gate |
| --- | ---: | ---: | ---: | ---: | --- |
| `dcmatch` | 65536 | 2.500000e-3 | 2.488944e-3 | 330.678310× | pass |
| `acmatch` | 65536 | 3.535534e-3 | 3.519354e-3 | 602.260341× | pass |
| `tranmatch` | 16384 | 3.000000e-3 | 2.992620e-3 | 409.320549× | pass |
| `stbmatch` | 8192 | 1.837763e-3 | 1.875774e-3 | 973.236096× | pass |
| `hbmatch` | 4096 | 2.500000e-3 | 2.518184e-3 | 779.892301× | pass |

## Tier-A foundry results

Both kits use TT at 27 °C. At least 57 of 60 circuits must converge. Only solver nonconvergence is allowed within that margin. Results at 1 and 20 threads must agree exactly (0 ULP).

| Open PDK | Pass | Fail | Skip |
| --- | ---: | ---: | ---: |
| SG13G2 | 30 | 0 | 0 |
| SKY130 | 30 | 0 | 0 |

60/60 passed. 40/40 DC and transient circuits passed against ngspice-47 KLU across 4180 samples (2 mV absolute limit). Peak absolute error was 1.823444e-5 V.
AC and noise use five-point gain and power spectral density checks.

SHA-256 of `status.json` is `4667dd64b07f7b466e00ca4b6ba8b5d47c86576fa9269835886a55879864fc04`.

<!-- sha256: dc05dfaa36ac98ca0a1065987102f0fee376a4a9b7435b693aec24124662942d -->
