# zams public benchmark

**PASS** · 67 passed · 0 failed · 1 skipped

detected deliberate faults: 6 of 6

Run `./scripts/zams-bench.sh --verify` from the repository root to check the SHA-256 hashes of this report, the [case results and input hashes](status.json) and the [host-dependent timings](timings.json). Verification requires no model downloads. To repeat the simulations, follow the [reproduction steps](provenance.md#published-evidence).

## Simulator comparison

The DC sweep checks 1,001 divider voltages at a gain of 0.5.

| Engine | Result |
| --- | --- |
| zams | pass |
| ngspice-47 KLU | pass |
| VACASK | skipped (unavailable) |

## Mismatch speed and accuracy

Each `*match` command must reach at least 100× speedup over naive Monte Carlo (seed 8732, one thread, median of three). The sample standard deviation must fall within 5% of the projected σ.

| Command | Trials | Projected σ | MC σ | Gate |
| --- | ---: | ---: | ---: | --- |
| `dcmatch` | 65536 | 2.500000e-3 | 2.488944e-3 | pass |
| `acmatch` | 65536 | 3.535534e-3 | 3.519354e-3 | pass |
| `tranmatch` | 16384 | 3.000000e-3 | 2.992620e-3 | pass |
| `stbmatch` | 8192 | 1.837763e-3 | 1.875774e-3 | pass |
| `hbmatch` | 4096 | 2.500000e-3 | 2.518184e-3 | pass |

## Tier-A foundry results

Both kits use TT at 27 °C. At least 57 of 60 circuits must converge. Only solver nonconvergence is allowed within that margin. Results at 1 and 20 threads must agree exactly (0 ULP).

| Open PDK | Pass | Fail | Skip |
| --- | ---: | ---: | ---: |
| SG13G2 | 30 | 0 | 0 |
| SKY130 | 30 | 0 | 0 |

60/60 passed. 40/40 DC and transient circuits passed against ngspice-47 KLU across 4180 samples (2 mV absolute limit). Peak absolute error was 1.821410e-5 V.
AC and noise use five-point gain and power spectral density checks.

SHA-256 of `status.json` is `6ccf266463618a154ac732c1742f7667b97b48838c7bb35a737eec50d5c6339b`.

<!-- sha256: 5f5194dd045d83b6fe90cdab590ed90758f719848b2e8ff2c6dbbfe8545fb0a4 -->
