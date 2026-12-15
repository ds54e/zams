# Zams public benchmark

Benchmark **PASS** · 68 passed · 0 failed · 0 skipped

**Promotion passed.** The benchmark verdict excludes foundry speed. Promotion also requires complete coverage and no VACASK skips.

Run `./scripts/zams-bench.sh --verify` from the workspace root to check the SHA-256 hashes of this report, the [case results and input hashes](status.json) and the [host-dependent timings](timings.json). Verification requires no model downloads. To repeat the simulations, follow the [reproduction steps](provenance.md#published-evidence).

## Promotion gates

| Check | Required | Measured | Result |
| --- | --- | --- | --- |
| Tier-A convergence | 60/60 | 60/60 | Pass |
| SG13G2 vs ngspice-47 KLU | 20/20 above 1.00× | 20/20, minimum 1.538047× on `ring_vco` | Pass |
| SKY130 vs ngspice-47 KLU | 20/20 at least 1.20× | 20/20, minimum 1.395373× on `ring_vco` | Pass |
| Peak error vs ngspice-47 KLU | ≤ 2.0 mV | 0.018117069176870615 mV on `SKY130/buffer` | Pass |
| 1 vs 20 threads | 0 ULP | 60/60 byte-identical successful outputs | Pass |
| VACASK 0.3.4 | No skips | 41/41 passed, 0 skipped | Pass |
| `*match` vs naive Monte Carlo | 5/5 at least 100× | 5/5, minimum 542.474832× | Pass |
| Deliberate faults | 6/6 detected | 6/6 detected | Pass |

## Provenance

| Field | Value |
| --- | --- |
| `zams_version` | 0.5.0 |
| `captured_date` (UTC) | 2026-12-15 |
| `host_cpu` | 12th Gen Intel(R) Core(TM) i7-12700 |
| `os` | Linux 6.18.58.1-microsoft-standard-WSL2 |
| `rustc` | rustc 1.100.0 (0ef1bc386 2026-11-09) |
| `warmup` | 1 |
| `repeats` | 3 |

## Measurement procedure

Run `./scripts/zams-bench.sh --warmup 1 --repeats 3` with the two-kit bundle. Each run covers the full corpus and uses the same mismatch seed. The runner checks that case results and input hashes agree across runs. It excludes warm-up timings from the medians.

Each `runs_ns` entry in [timings.json](timings.json) pairs the one-thread Zams and reference process times in run order, including startup and output. Speedup divides the median reference time by the median Zams time. Gates use unrounded values.

## DC divider

The DC sweep checks 1,001 divider voltages at a gain of 0.5.

| Engine | Result |
| --- | --- |
| Zams | pass |
| ngspice-47 KLU | pass |
| VACASK | pass |

## 3-way comparison of Zams, ngspice-47 KLU and VACASK 0.3.4

VACASK comparisons · 41 passed · 0 failed · 0 skipped

The table shows peak absolute voltage differences from Zams on the same grid (2 mV limit). The [one-thread timings](timings.json) include process startup and output. VACASK reads a native deck generated before timing and uses the same OSDI file as Zams. ngspice uses native BSIM4 for SKY130.

On the foundry decks, Zams and ngspice use `reltol=1e-6`, `abstol=1e-14` and `vntol=1e-9`. VACASK uses the same settings for SG13G2. For SKY130, VACASK uses `abstol=1e-12` to accommodate roundoff in the access resistances, DC `reltol=1e-6` and transient `reltol=5e-5` to prevent time step collapse. The voltage tolerance and transient step limits are unchanged.

Only an absent VACASK executable skips comparisons. A failed probe or simulation fails the benchmark. These comparisons leave the Tier-A count unchanged. Peak error vs VACASK was 0.030881959760122035 mV on `SKY130/transmission_gate`.

| Circuit | Model | Points | ngspice (V) | VACASK (V) | VACASK result |
| --- | --- | ---: | ---: | ---: | --- |
| `DC divider` | divider | 1001 | 4.440892e-16 | 5.551115e-17 | pass |
| `SG13G2/transfer` | psp103.osdi | 9 | 2.855239e-8 | 2.325851e-10 | pass |
| `SG13G2/n_mirror` | psp103.osdi | 9 | 5.871523e-9 | 5.871521e-9 | pass |
| `SG13G2/p_mirror` | psp103.osdi | 9 | 2.343958e-8 | 3.168570e-8 | pass |
| `SG13G2/widlar` | psp103.osdi | 9 | 1.612186e-8 | 1.612186e-8 | pass |
| `SG13G2/cascode_mirror` | psp103.osdi | 9 | 1.989275e-9 | 1.555431e-10 | pass |
| `SG13G2/source_follower` | psp103.osdi | 9 | 4.548314e-8 | 4.548314e-8 | pass |
| `SG13G2/diode_load` | psp103.osdi | 9 | 5.584244e-8 | 3.267174e-8 | pass |
| `SG13G2/comparator` | psp103.osdi | 9 | 2.194254e-9 | 2.236412e-9 | pass |
| `SG13G2/bandgap` | psp103.osdi | 9 | 2.362187e-9 | 2.901192e-9 | pass |
| `SG13G2/ldo` | psp103.osdi | 9 | 4.857631e-8 | 3.050666e-8 | pass |
| `SG13G2/buffer` | psp103.osdi | 200 | 1.187220e-5 | 1.001190e-5 | pass |
| `SG13G2/nand` | psp103.osdi | 200 | 3.863241e-6 | 1.011172e-5 | pass |
| `SG13G2/nor` | psp103.osdi | 200 | 2.455643e-6 | 1.731452e-6 | pass |
| `SG13G2/sample_hold` | psp103.osdi | 200 | 1.208455e-6 | 5.477305e-6 | pass |
| `SG13G2/transmission_gate` | psp103.osdi | 200 | 4.574096e-6 | 1.873049e-5 | pass |
| `SG13G2/mux` | psp103.osdi | 200 | 7.316948e-6 | 1.048281e-5 | pass |
| `SG13G2/tristate` | psp103.osdi | 200 | 1.431054e-6 | 5.103274e-6 | pass |
| `SG13G2/current_starved` | psp103.osdi | 200 | 1.031343e-6 | 1.509088e-6 | pass |
| `SG13G2/differential_switch` | psp103.osdi | 200 | 1.075032e-6 | 1.662382e-6 | pass |
| `SG13G2/ring_vco` | psp103.osdi | 200 | 2.422647e-6 | 1.146434e-5 | pass |
| `SKY130/transfer` | bsim4_ecl.osdi | 9 | 4.472793e-8 | 1.664761e-8 | pass |
| `SKY130/n_mirror` | bsim4_ecl.osdi | 9 | 8.095332e-8 | 1.488107e-8 | pass |
| `SKY130/p_mirror` | bsim4_ecl.osdi | 9 | 9.316798e-8 | 2.423196e-9 | pass |
| `SKY130/widlar` | bsim4_ecl.osdi | 9 | 4.194700e-8 | 6.699177e-8 | pass |
| `SKY130/cascode_mirror` | bsim4_ecl.osdi | 9 | 1.006915e-8 | 1.474320e-9 | pass |
| `SKY130/source_follower` | bsim4_ecl.osdi | 9 | 3.591953e-8 | 8.059639e-8 | pass |
| `SKY130/diode_load` | bsim4_ecl.osdi | 9 | 4.614554e-7 | 8.179709e-7 | pass |
| `SKY130/comparator` | bsim4_ecl.osdi | 9 | 1.049864e-7 | 1.458513e-10 | pass |
| `SKY130/bandgap` | bsim4_ecl.osdi | 9 | 9.436561e-9 | 6.219526e-8 | pass |
| `SKY130/ldo` | bsim4_ecl.osdi | 9 | 2.996131e-8 | 7.667814e-9 | pass |
| `SKY130/buffer` | bsim4_ecl.osdi | 200 | 1.811707e-5 | 1.904264e-5 | pass |
| `SKY130/nand` | bsim4_ecl.osdi | 200 | 5.916301e-6 | 1.326451e-5 | pass |
| `SKY130/nor` | bsim4_ecl.osdi | 200 | 3.390649e-6 | 5.938976e-6 | pass |
| `SKY130/sample_hold` | bsim4_ecl.osdi | 200 | 1.872299e-6 | 8.492859e-6 | pass |
| `SKY130/transmission_gate` | bsim4_ecl.osdi | 200 | 6.312909e-6 | 3.088196e-5 | pass |
| `SKY130/mux` | bsim4_ecl.osdi | 200 | 8.064392e-6 | 2.645310e-5 | pass |
| `SKY130/tristate` | bsim4_ecl.osdi | 200 | 2.940211e-6 | 8.721313e-6 | pass |
| `SKY130/current_starved` | bsim4_ecl.osdi | 200 | 1.656627e-6 | 1.042562e-5 | pass |
| `SKY130/differential_switch` | bsim4_ecl.osdi | 200 | 1.347706e-6 | 7.112479e-6 | pass |
| `SKY130/ring_vco` | bsim4_ecl.osdi | 200 | 1.326496e-5 | 2.630342e-5 | pass |

## Mismatch speed and accuracy

Each `*match` command must reach at least 100× speedup over naive Monte Carlo (seed 8732, one thread). The sample standard deviation must fall within 5% of the projected σ.

| Command | Trials | Projected σ | MC σ | Speedup | Gate |
| --- | ---: | ---: | ---: | ---: | --- |
| `dcmatch` | 65536 | 2.500000e-3 | 2.488944e-3 | 543.294616× | pass |
| `acmatch` | 65536 | 3.535534e-3 | 3.519354e-3 | 777.122881× | pass |
| `tranmatch` | 16384 | 3.000000e-3 | 2.992620e-3 | 542.474832× | pass |
| `stbmatch` | 8192 | 1.837763e-3 | 1.875774e-3 | 1308.318410× | pass |
| `hbmatch` | 4096 | 2.500000e-3 | 2.518184e-3 | 708.363674× | pass |

## Tier-A foundry results

Both kits use TT at 27 °C. At least 57 of 60 circuits must converge. Only solver nonconvergence is allowed within that margin. Results at 1 and 20 threads must agree exactly (0 ULP).

| Open PDK | Pass | Fail | Skip |
| --- | ---: | ---: | ---: |
| SG13G2 | 30 | 0 | 0 |
| SKY130 | 30 | 0 | 0 |

60/60 passed. 40/40 DC and transient circuits passed against ngspice-47 KLU across 4180 samples (2 mV absolute limit). Peak absolute error was 1.811707e-5 V.
AC and noise use five-point gain and power spectral density checks.

SHA-256 of `status.json` is `785de5d371695b9bee4143ec7e926bd65122e8957614233f0ffb7b473d75a432`.

<!-- sha256: f5948049d920dfb9b68d3fe4d25f7a864f369a7aa619d0678260bf04d602e138 -->
