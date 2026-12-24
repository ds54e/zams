# Wave M58 small-deck measurements

All eight process medians beat ngspice-47 KLU. The largest print-grid errors are 0.278405 mV against ngspice and 0.020767 mV against tighter Zams. Every worker count reproduced the same CSV bytes, trajectory digest and step counts. The previous binary matched at each of the eight common settings. This qualifies the small-deck speed floor. Separate M56 and M57 receipts are outside this run.

Each row uses 15 interleaved rounds at one thread after one warm-up per engine on CPU 4 of a Core i5-13500. The harness rotates and reverses the order. The [measurement record](m58-small-decks.json) includes raw nanoseconds, binary and model hashes, separate profiles and the release test. Ratios use unrounded medians.

| Deck | Before ms | After ms | ngspice-47 KLU ms | ng / after | Before / after | Peak vs ng mV | Peak vs tighter mV | Accepted / rejected |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| chain1 | 21.154 | 20.186 | 23.677 | 1.1729× | 1.0479× | 0.102644 | 0.020767 | 323 / 11 |
| chain1-fast | 13.835 | 13.036 | 23.565 | 1.8077× | 1.0613× | 0.074880 | 0.003503 | 217 / 6 |
| chain10 | 21.257 | 20.313 | 23.705 | 1.1670× | 1.0465× | 0.001500 | 0.000213 | 320 / 10 |
| ladder | 44.289 | 42.349 | 49.381 | 1.1661× | 1.0458× | 0.009849 | 0.001649 | 323 / 11 |
| inverter | 3.665 | 2.558 | 2.831 | 1.1066× | 1.4328× | 0.118663 | 0.003144 | 524 / 0 |
| ring | 4.842 | 3.062 | 3.211 | 1.0487× | 1.5816× | 0.278405 | 0.000142 | 525 / 1 |
| sky130-cold | 20.775 | 20.504 | 60.055 | 2.9289× | 1.0132× | 0.214604 | 0.000401 | 524 / 0 |
| sky130-warm | 11.700 | 11.557 | 59.868 | 5.1804× | 1.0124× | 0.214604 | 0.000401 | 524 / 0 |

## Where the MOS1 time went

The earlier pass missed by 871 µs on the inverter and 1,609 µs on the ring. In the new paired run, optimization saved 1,107.219 µs and 1,780.677 µs respectively. This put the inverter 272.610 µs ahead of ngspice and the ring 149.043 µs ahead.

The rebuilt baseline measured 3,648 and 4,807 µs wall medians in a separate diagnostic series. Both matrices have five unknowns. The accepted step counts stayed at 524 and 525, close to the 520 timepoints reported by ngspice. Zams made 279 more transient Newton corrections on the inverter and 499 more on the ring than ngspice reported as transient iterations. Each correction required a dense condition estimate, which took nearly half the numeric LU time. The ring also evaluated six MOS devices per correction and repeated that work at each unlimited balance check.

The table gives medians in microseconds on CPU 4 over 31 runs after one warm-up. The first three rows use a separate build with temporary timers and no CLI profiling. Outside main includes launch, loader, teardown and harness overhead. The remaining Zams timing rows use that build with `--profile`. DC iteration counts come from the baseline profile logs. Temporary counters in the Newton loop, dense factorization and inverse-norm estimator recorded the calls directly. The ngspice controls included `rusage all` before linearization in these diagnostic runs only.

| Phase or count | Inverter | Ring |
| --- | ---: | ---: |
| Outside main | 788.031 | 806.912 |
| Simulation argument handling and option validation | 68.303 | 68.855 |
| CSV sample formatting and buffered writes | 127.236 | 128.329 |
| Deck parse | 278.974 | 300.193 |
| Qualification | 22.706 | 26.042 |
| Circuit build | 42.427 | 49.782 |
| Initialization including DC OP | 72.217 | 82.918 |
| DC OP iterations | 10 | 7 |
| Transient including sampling | 3048.948 | 4212.860 |
| Transient Newton stages | 1911.450 | 3060.409 |
| Assembly including unlimited checks | 581.418 | 1336.564 |
| Newton correction stamps before final checks | 440.593 | 1027.542 |
| MOS1 bank evaluation within assembly | 275.818 | 802.205 |
| Numeric LU including condition estimate | 469.982 | 561.514 |
| Inverse-norm estimate within LU | 228.314 | 269.350 |
| Checked linear solves | 262.820 | 352.314 |
| Zams transient corrections and condition estimates, each | 1317 | 1537 |
| Zams MOS bank evaluations | 1843 | 2065 |
| ngspice accepted / rejected timepoints | 520 / 0 | 520 / 0 |
| ngspice transient iterations | 1038 | 1038 |
| ngspice transient load | 243.023 | 457.868 |
| ngspice transient factor | 72.493 | 97.120 |
| ngspice transient solve | 50.563 | 66.745 |

These scopes overlap. Timer overhead and different boundaries between engines prevent an exact attribution of the historical wall difference to individual functions. The uninstrumented comparisons above measure the net effect.

The next table compares the two release executables with the same built-in `--profile` instrumentation, in microseconds over 31 runs. Factorization now includes forward elimination of the right-hand side on eligible steps, so the combined linear cost is the useful comparison. The last row includes sampling and step control. These separate diagnostics have higher overhead than the unprofiled wall measurements.

| Transient phase | Inverter before | Inverter after | Ring before | Ring after |
| --- | ---: | ---: | ---: | ---: |
| Assembly | 535.666 | 233.477 | 1298.189 | 533.993 |
| Factor | 501.493 | 106.007 | 598.585 | 134.226 |
| Solve | 263.399 | 121.993 | 362.408 | 156.098 |
| LTE | 111.971 | 109.812 | 124.774 | 124.888 |
| Total | 2832.242 | 1789.336 | 3984.835 | 2288.925 |

## Implementation and safeguards

* For small transient systems whose only nonlinear devices are memoryless MOS1 channels, reuse the fixed linear stamp and stage sources. Evaluate the same current and derivative law in terminal order. Keep the final unlimited restamp, per-row balance, physical flow, charge history and LTE checks.
* For up to eight unknowns, require each row's largest entry to own a distinct column and pass a 4-to-1 floating-point dominance test against the sum of the others. The proof uses a 3-to-1 bound to allow for rounding. After power-of-two row scaling, the infinity norm is below 3 and the inverse infinity norm is at most 1.5 with rounding margin. This bounds the 1-norm condition number by 5 n². Check the original-unit pivot winner, scaled multiplier and original-system residual. If any check fails, a pivot ties, damping is needed or convergence takes too long, restart ordinary Newton from the original predictor with full condition estimation and sparse retry available. DC uses the existing solver.
* A diagonal linear charge matrix can use contiguous products for grounded storage. Preserve the negative zero of an empty row. Coupled storage and floating plates retain the row product. The first cycle of a pulse uses its delay directly and skips division by the period.
* CSV conversion uses exact integer scaling and nearest-even rounding where 128 bits suffice. Other magnitudes use the Rust formatter. The output precision remains 17 digits after the decimal point.

## SKY130 card cache

Five independent cold and warm profile pairs per build used private cache directories. Warm runs preserved file sizes, modification times and CSV bytes. The following medians are in milliseconds. Parse includes validation.

| Build | Cache | Parse | OSDI load | Qualify | Build | Solve |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| before | cold | 14.155 | 3.441 | 0.835 | 0.091 | 5.209 |
| before | warm | 3.202 | 3.051 | 0.265 | 0.076 | 5.246 |
| after | cold | 14.195 | 3.554 | 0.848 | 0.086 | 5.110 |
| after | warm | 3.233 | 3.103 | 0.263 | 0.076 | 5.062 |

## Reproduction

The baseline is the pass-one branch tip `f054e4a53b6b47c13f3f7335b2b2eb1f4af02527`. Its executable hash matches the earlier published candidate. The measured source is `81b60febb2fef0417f451d2182d2a29b51bea20a`. Both builds report version 0.21.0.

Build the baseline and candidate separately with Rust 1.100.0 and the workspace release profile. Retain the baseline executable as `$BEFORE`. Set `ZAMS_OSDI_DIR` to an absolute staged bundle path and put ngspice-47 KLU and Python 3.12 on PATH. Use a fresh directory for each run.

```sh
cargo build --offline --locked --release -p zams-cli --bin zams --bin zams-bench
python3 scripts/m58.py --zams "${CARGO_TARGET_DIR:-target}/release/zams" \
  --baseline "$BEFORE" --cpu 4 --repeats 15 --out /tmp/paired
taskset -c 4 cargo test --offline --locked --release -p zams-cli --test v026_speed_gate -- --ignored --nocapture
```

The standalone `zams-bench --small-decks --out DIR` gate runs the candidate and ngspice in `DIR/small`. It defaults to five pairs. `scripts/verify_v6_baseline.sh --static` also verifies the existing seal. For inherited checks, run `scripts/verify_v6_baseline.sh --bench --out DIR --baseline "$BEFORE" --m56-receipt FILE --m57-receipt FILE`. Both JSON receipts need `source` equal to the full candidate commit. M56 needs `preset` set to `ax`, `threads` set to 1 and a `macros` array with per-row `name`, `mos`, `klu_log`, `ng_ns` and `zams_ns`. M57 needs `ns_6t` and `ns_16t`. Durations are positive integer nanoseconds. A failed gate returns 1, missing inputs or stale receipts return 5 and usage errors return 2.

## Work and accuracy

* The chains start at 0 V and use 1,024 sections of 20 Ω and 1 or 10 fF. The 2,000-section ladder uses 1 fF and a 1 MΩ termination. A 100 ps ramp drives each input. Sample the quarter-length tap every 10 ps for 2 ns. The fast row is a separately labeled diagnostic.
* The 1.8 V MOS1 inverter and three-stage ring have 20 fF loads. A current pulse starts the ring. The SKY130 inverter uses a 30 fF load. Sample each output every 2 ps for 1 ns. These decks contain no ADC.
* Use identical body text and print intervals. Zams emits one probe to CSV. ngspice runs in batch with KLU, saves the same probe and uses linearize and wrdata at 17 digits. Timing includes process launch, deck loading, simulation and output. File reads by the comparison harness are outside the timer. Verify KLU in every ngspice log.
* Compare voltage samples on the same print grid, excluding ngspice's extra initial point. Check each trace against ngspice and a separate Zams run with reltol reduced from 1e-4 to 1e-5. The design limit is 2 mV. Collect profiles separately from the wall-clock series. Compare exact CSV bytes, trajectory digest and accepted and rejected counts between builds at 1, 2, 4, 6, 8, 12, 16 and 20 threads.
* The installed SKY130 bundle contains only two 1.8 V MOS cells. The generator stages a shared TT .lib section with their real TT and mismatch cards, LOD parameters, scale and nominal adjustments. Zams loads Berkeley BSIM4 through OSDI. ngspice uses its built-in model. A cold run starts with an empty private card cache. A warm run starts a new process against a populated cache. The OS page cache is uncontrolled. ngspice has no corresponding card cache and runs afresh for each comparison.

## Release test and verification

The independent release test used five pairs on CPU 4 and passed all eight rows.

| Deck | Candidate ms | ngspice ms | ng / candidate |
| --- | ---: | ---: | ---: |
| chain1 | 20.231 | 23.826 | 1.1777× |
| chain1-fast | 13.074 | 23.695 | 1.8124× |
| chain10 | 20.366 | 23.681 | 1.1628× |
| ladder | 42.282 | 49.321 | 1.1665× |
| inverter | 2.612 | 2.828 | 1.0826× |
| ring | 3.093 | 3.247 | 1.0495× |
| sky130-cold | 20.546 | 59.776 | 2.9093× |
| sky130-warm | 11.592 | 59.765 | 5.1557× |

All four M58 solver tests, the three active CLI gate tests, eight benchmark tests and three focused CSV tests passed. The solver trace test covers each worker count from 1 through 20. An additional candidate-only run used the same accuracy harness with `THREADS = tuple(range(1, 21))` to check every integer thread count on all eight rows. The regular accuracy run and the 15-round comparison verified zero ULP difference at 1, 2, 4, 6, 8, 12, 16 and 20 threads. The paired run also matched the previous executable at all eight settings. The warmed allocation tests, singular and nearly singular fallback cases, and direct comparisons with full Newton passed.

With the default model configuration, the solver library passed 1,764 tests with 5 ignored. On Python 3.12.16, `suite_l4_cli` passed 184 tests with 4 ignored. With the optional external model bundle, two additional checks failed on both the candidate and the unmodified baseline. The BSIM4 snapshot test failed its shared-pool pointer assertion at `osdi.rs:15604`. The SG13G2 harmonic-balance sensitivity test required order 32 with a limit of 31. Both PSP103 oscillator comparisons passed after pointing the temporary bundle's broken ngspice symlink at the installed ngspice-47.

Formatting, workspace Clippy with warnings denied, documentation checks and static seal verification passed. The lockfile retains 65 lines and three external crates. No test was removed or renamed.
