# Benchmark evidence

[benchmarks.json](benchmarks.json) stores the current AWS measurements under `aws_sar_adc` and previous releases under versioned keys such as `aws_sar_adc_v0410`. The top-level `version` and `baseline` identify the older [release comparisons](#release-comparisons). When quoting a speedup, include the circuit, versions, preset, thread counts and run counts.

## v0.42.0 SKY130 11-bit SAR ADC

Zams v0.42.0 (`--release`, thin LTO) and ngspice-47 KLU each used 8 threads on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, 8 vCPUs, CPU only). Each Zams time is the median of 3 unprofiled runs. The cached ngspice baselines use 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](benchmarks-034-037.md#v0370-sky130-11-bit-sar-adc) and [v0.35.0](benchmarks-034-037.md#v0350-sky130-11-bit-sar-adc), respectively.

Both decks cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.383 s | 55.628 s | **9.80×** | 5/5 exact | 6.52 ps | 2.425 mV |
| Full-RC PEX | `mx` | 545.383 s | 16.494 s | **33.06×** | 5/5 exact | 247.72 ps | 45.481 mV |
| C-only PEX | `ax` | 359.525 s | 39.084 s | **9.20×** | 5/5 exact | 10.34 ps | 2.385 mV |
| C-only PEX | `mx` | 359.525 s | 16.242 s | **22.13×** | 5/5 exact | 258.83 ps | 46.058 mV |

Both presets reproduced all five ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`. For timing signoff, `ax` and ngspice use `reltol=1e-4`. For functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. On Full-RC, the maximum edge error rises from 6.52 ps to 247.72 ps with `mx` even though the codes agree.

### Wall time and accuracy since v0.41.0

All four Zams trajectories match [v0.41.0](benchmarks-038-041.md#v0410-sky130-11-bit-sar-adc) at 0 ULP. The edge errors and RMSE above compare Zams with ngspice. The previous `ax` and `mx` speedups over ngspice were 9.58× and 32.77× on Full-RC, 8.98× and 21.80× on C-only. Changes and speedups use unrounded Zams medians.

| Extraction | Preset | v0.41.0 | v0.42.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 56.924 s | 55.628 s | −2.3% |
| Full-RC PEX | `mx` | 16.645 s | 16.494 s | −0.9% |
| C-only PEX | `ax` | 40.036 s | 39.084 s | −2.4% |
| C-only PEX | `mx` | 16.493 s | 16.242 s | −1.5% |

### Individual runs and provenance

AWS run `zams-20261226T051835Z-1cb6f2` (`v0420-rc`, `ap-northeast-1a`) used a release candidate that reported `zams 0.41.0` before the version bump. The AWS summaries do not record the CLI source commit or binary SHA-256 for this run. Both decks are external.

The portable `bsim4_ecl_v40_bt_simd.osdi` adapter (`--march x86-64`, SHA-256 `ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358`) selects AVX2 or AVX-512 at runtime. See [built-in BSIM4](pdk.md#built-in-bsim4) for the separate native path.

Separate `--profile` runs recorded `reduced_newton_active=true` and `condense_fallbacks=0`. Only Full-RC `ax` needed interior refinement. The wall-time comparisons exclude these profiles.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 59.37 s | 994/994 | `8764d74aacee06dc` |
| Full-RC PEX | `mx` | 15.57 s | 0/0 | `d11d173ea0ed933d` |
| C-only PEX | `ax` | 39.87 s | 0/0 | `e23c731d4d355a15` |
| C-only PEX | `mx` | 14.78 s | 0/0 | `9c987f79afae4ba0` |

<details>
<summary>Individual wall times, profiles and waveform edges at recorded precision</summary>

The cached ngspice records have empty `wall_runs_s` arrays. Their `timing_source` fields point to the original runs in [benchmarks.json](benchmarks.json).

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | Cached from v0.37.0 | 545.3832747959998 | Reference |
| Full-RC | ax | 56.526638725, 55.473893535, 55.628318589 | 55.628318589 | 9.804058232021495× |
| Full-RC | mx | 16.494280634999996, 16.393668143000014, 16.69597966599997 | 16.494280634999996 | 33.06499306424587× |
| C-only | ngspice | Cached from v0.35.0 | 359.5252913505 | Reference |
| C-only | ax | 39.78477405199999, 39.084149749000005, 39.03213306400005 | 39.084149749000005 | 9.198749202922055× |
| C-only | mx | 16.242421724999986, 16.595111174999943, 15.994497453999998 | 16.242421724999986 | 22.134956069828334× |

| Extraction | Preset | Profiled wall (s) | Profiled transient (s) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 61.184583361999984 | 59.368292918 | 2.424536531661018 |
| Full-RC | mx | 17.395547375999968 | 15.566998423 | 45.481289369337176 |
| C-only | ax | 41.435926560999974 | 39.865573153 | 2.38471064655744 |
| C-only | mx | 16.89619166800003 | 14.777585127 | 46.05835387702551 |

Stage times are in seconds and account for part of the profiled transient.

| Extraction | Preset | Evaluation | Assembly | Refactor | Solve | LTE | Other |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 22.909705719 | 5.067290903 | 3.863168513 | 5.413152564 | 3.598406056 | 17.195209308 |
| Full-RC | mx | 7.86118751 | 1.073103032 | 1.247640127 | 1.737907375 | 0.659103926 | 2.445904194 |
| C-only | ax | 19.223436767 | 1.952649957 | 3.719144072 | 4.942515005 | 2.254446235 | 6.581498431 |
| C-only | mx | 7.695515712 | 0.835528166 | 1.196888223 | 1.65376676 | 0.829265146 | 2.040340077 |

| Extraction | Preset | Accepted | Rejected | Newton iterations | OSDI residual passes | Chord solves | Sparse refactors |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 41497 | 4563 | 176632 | 171057 | 119126 | 57565 |
| Full-RC | mx | 15892 | 1860 | 81412 | 71000 | 46826 | 34349 |
| C-only | ax | 41424 | 4458 | 173187 | 168414 | 115203 | 58037 |
| C-only | mx | 15371 | 1892 | 80336 | 69747 | 45918 | 34196 |

| Extraction | Preset | Bypass hits | Residual | Jacobian | Cutoff hits | Table hits |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 157032630 | 126935248 | 30097382 | 5433022 | 0 |
| Full-RC | mx | 115212888 | 80603866 | 34609022 | 298 | 42062239 |
| C-only | ax | 152197503 | 123195458 | 29002045 | 5465727 | 0 |
| C-only | mx | 112017499 | 77979774 | 34037725 | 311 | 43245240 |

Each signed error is the Zams edge time minus the ngspice edge time. A negative value means Zams crossed earlier. The C-only maxima are the largest absolute values of the five recorded deltas for each preset.

| Extraction | Code | ngspice edge (ns) | ax edge (ns) | ax error (ps) | mx edge (ns) | mx error (ps) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | 947 | 186.40199974795226 | 186.39840174029544 | −3.598007656835857 | 186.1826360159621 | −219.36373199017984 |
| Full-RC | 1097 | 381.8852165034915 | 381.879116232733 | −6.100270758527489 | 381.70786643384355 | −177.3500696479868 |
| Full-RC | 1243 | 576.9780677166353 | 576.9741819990764 | −3.8857175588899593 | 576.7344168532194 | −243.65086341590086 |
| Full-RC | 1383 | 772.2007164958337 | 772.194193568389 | −6.522927444797023 | 771.9530001343509 | −247.7163614828432 |
| Full-RC | 1512 | 967.6172036351609 | 967.6148647384327 | −2.3388967281692623 | 967.3727405193642 | −244.46311579665405 |
| C-only | 951 | 186.33667240573294 | 186.32633262335048 | −10.339782382466321 | 186.14706955161512 | −189.60285411783778 |
| C-only | 1093 | 381.9246839870423 | 381.9280639764042 | 3.379989361933348 | 381.71903960151803 | −205.64438552424113 |
| C-only | 1231 | 576.8878830881554 | 576.8780694982191 | −9.81358993623436 | 576.7200368647268 | −167.84622342860627 |
| C-only | 1364 | 772.3347846331791 | 772.3344856101828 | −0.2990229963350727 | 772.0759559697356 | −258.82866344359905 |
| C-only | 1487 | 967.4504676719426 | 967.4427903818956 | −7.6772900469530905 | 967.2650197545079 | −185.44791743478373 |

</details>

## Historical results

The linked archives preserve the original measurements and precision. Through v0.36.0, Full-RC covers one conversion and C-only uses the original label of 4 conversions despite five sampled codes. From v0.37.0 onward both cover 5 conversions.

| Release and evidence | Full-RC conversions | Full-RC `ax` | Full-RC `mx` | C-only `ax` | C-only `mx` |
| --- | ---: | ---: | ---: | ---: | ---: |
| <a id="v0410-sky130-11-bit-sar-adc"></a>[v0.41.0](benchmarks-038-041.md#v0410-sky130-11-bit-sar-adc) | 5 | 56.924 s | 16.645 s | 40.036 s | 16.493 s |
| <a id="v0400-sky130-11-bit-sar-adc"></a>[v0.40.0](benchmarks-038-041.md#v0400-sky130-11-bit-sar-adc) | 5 | 63.692 s | 26.768 s | 44.898 s | 18.146 s |
| <a id="v0390-sky130-11-bit-sar-adc"></a>[v0.39.0](benchmarks-038-041.md#v0390-sky130-11-bit-sar-adc) | 5 | 65.850 s | 28.023 s | 44.946 s | 18.347 s |
| <a id="v0380-sky130-11-bit-sar-adc"></a>[v0.38.0](benchmarks-038-041.md#v0380-sky130-11-bit-sar-adc) | 5 | 65.243 s | 30.022 s | 45.795 s | 19.600 s |
| <a id="v0370-sky130-11-bit-sar-adc"></a>[v0.37.0](benchmarks-034-037.md#v0370-sky130-11-bit-sar-adc) | 5 | 69.851 s | 32.479 s | 50.404 s | 22.006 s |
| <a id="v0360-sky130-11-bit-sar-adc"></a>[v0.36.0](benchmarks-034-037.md#v0360-sky130-11-bit-sar-adc) | 1 | 19.753 s | 9.583 s | 62.533 s | 25.012 s |
| <a id="v0350-sky130-11-bit-sar-adc"></a>[v0.35.0](benchmarks-034-037.md#v0350-sky130-11-bit-sar-adc) | 1 | 20.457 s | 9.532 s | 65.192 s | 25.463 s |
| <a id="v0340-sky130-11-bit-sar-adc"></a>[v0.34.0](benchmarks-034-037.md#v0340-sky130-11-bit-sar-adc) | 1 | 24.614 s | 11.036 s | 70.907 s | 27.117 s |

### v0.32.0 post-layout transients

Zams v0.32.0 `--release` build with thin LTO, Intel Core i5-13500, CPU only. Zams used 20 threads and ngspice-47 KLU used 8. These are not equal-thread ratios. RMSE and edge error use the ngspice waveform as the reference. Both input decks are external.

The 2D RC-mesh PEX deck has 35,344 nodes, 64 MOSFETs, 70,312 resistors and 70,500 capacitors. It runs for 20 ns at `reltol=1e-4`.

| Simulator | Wall time | Transient time | Wall speedup | Transient speedup | `v(inv_16)` RMSE |
| --- | ---: | ---: | ---: | ---: | ---: |
| ngspice-47 KLU, 8T | 139.88 s | 139.53 s | 1.00× | 1.00× | Reference |
| Zams `ax`, 20T | 20.08 s | 16.33 s | **6.97×** | **8.54×** | 0.002 mV |
| Zams `mx`, 20T | 11.08 s | 7.53 s | **12.62×** | **18.53×** | 0.013 mV |

The full-RC extracted SKY130 11-bit SAR ADC has 23,742 nodes and 606 BSIM4 OSDI devices. It runs for 200 ns with `--preset ax --step-ladder on`. This is a different deck from B01 below.

| `reltol` | ngspice-47 KLU, 8T | Zams wall, 20T | Zams transient, 20T | Wall speedup | Transient speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| `1e-4` | 145.30 s | 68.45 s | 66.80 s | **2.12×** | **2.18×** |
| `1e-3` | 76.11 s | 48.09 s | 46.05 s | **1.58×** | **1.65×** |

Each ADC row has one ngspice time, which is the baseline for both ratios. All runs return code 947. At `reltol=1e-4`, the `v(dv)` edge differs by −4.82 ps and the RMSE is 1.154 mV.

### B01 four-conversion SAR ADC

Zams v0.15.2, external SKY130 11-bit SAR ADC PEX `b01_4conv.sp`, idle Intel Core i5-13500, production `bsim4_ecl.osdi` built for x86-64-v3 with `ZAMS_OSDI_MX_HOT_V1`. No profiling. The 6T placement used performance cores. The [ngspice-47 KLU + OpenMP baselines](../CHANGELOG.md#0100---2026-12-21) are 1T 591.49 s, 6T 432.36 s and 12T 493 s.

| Preset | Workers | Wall time | vs ngspice 1T | vs equal threads |
| --- | ---: | ---: | ---: | ---: |
| ax | 1T | 296.24 s | 2.00× | 2.00× |
| ax | 6T | 114.05 s | 5.19× | 3.79× |
| ax | 12T | 105.68 s | 5.60× | 4.67× |
| ax | 20T | — | — | — |
| mx | 1T | 101.37 s | 5.84× | 5.84× |
| mx | 6T | 41.54 s | 14.24× | 10.41× |
| mx | 12T | 42.54 s | 13.90× | 11.59× |
| mx | 20T | 43.58 s | 13.57× | — |

Ratios against 1T preserve the reported rounding. Recomputing from displayed seconds can differ by 0.01×. The unprofiled log has no ax 20T result and no ngspice 20T reference. A dash means unavailable. The five sampled codes `[951, 1093, 1231, 1364, 1487]` match at 0.0 LSB. Across measured threads within each preset, waveforms agree at 0 ULP. CSV SHA-256 prefixes are `619a1700d05edf6b` for ax and `153b5ccee83e6fdc` for mx. Check the metric of interest before relying on relaxed stepping.

To repeat with your own copy of the external deck and matching model, run on an idle host with the same affinity. Vary the thread count and preset, save separate CSVs and compare within each preset.

```sh
time zams sim --netlist b01_4conv.sp --osdi "$ZAMS_OSDI_DIR/osdi/bsim4_ecl.osdi" \
  --preset mx --threads 6 > mx-6.csv
sha256sum mx-6.csv
```

### Release comparisons

Release LTO binaries on idle Ubuntu 24.04 x86_64. Each value is the median of the listed timed CLI runs. One warm-up preceded each repeated series. Single-run old baselines had no warm-up. Fast means cx with `--accuracy fast`. Each fast comparison has its own cx measurement. The final column gives ngspice-47 time and speedup over that baseline where available (three runs, threads unpinned).

| Workload | v0.15.1 | v0.15.2 | vs v0.15.1 | Runs old/new | ngspice time and speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Multiplier DCOP, 11,228 MOS, 1T | 52.156 s | 354.94 ms | 146.94× | 1/5 | 7.028 s · 19.80× |
| RC+MOS chain DCOP, 204,800 nodes, 1T | 70.073 s | 3.638 s | 19.26× | 1/3 | — |
| TICER MaxTau grid, 10,240 nodes, 4T | 10.218 s | 19.29 ms | 529.68× | 1/3 | — |
| VBIC 5 GHz, 1T | 614.46 ms | 25.77 ms | 23.84× | 5/5 | — |
| IHP PSP103 PEX 512, cx → cx, 1T | 278.37 ms | 221.74 ms | 1.26× | 5/5 | — |
| IHP PSP103 PEX 512, cx → fast, 1T | 274.09 ms | 149.39 ms | 1.83× | 5/5 | — |
| IHP PSP103 PEX 512, mx → mx, 1T | 98.69 ms | 91.94 ms | 1.07× | 5/5 | — |
| BSIM4 ECL PEX 1,024, cx → cx, 1T | 232.11 ms | 169.89 ms | 1.37× | 5/5 | — |
| BSIM4 ECL PEX 1,024, cx → fast, 1T | 232.66 ms | 93.83 ms | 2.48× | 5/5 | — |
| RC chain 1,024, 1 fF, cx → cx, 1T | 173.77 ms | 158.57 ms | 1.10× | 5/5 | 49.69 ms · 0.31× |
| RC chain 1,024, 1 fF, cx → fast, 1T | 168.24 ms | 151.88 ms | 1.11× | 5/5 | 49.77 ms · 0.33× |
| RC chain 1,024, 10 fF, cx → cx, 1T | 126.59 ms | 78.97 ms | 1.60× | 5/5 | 54.32 ms · 0.69× |
| RC ladder 2,000, 0 V start, 1T | 64.46 ms | 63.67 ms | 1.01× | 5/5 | 34.39 ms · 0.54× |
| IHP PSP103 200 MOS, mx → mx, 4T | 272.45 ms | 261.47 ms | 1.04× | 5/5 | — |
| IHP PSP103 200 MOS, cx → cx, 4T | 393.14 ms | 385.83 ms | 1.02× | 5/5 | — |
| RC+MOS chain DCOP, 51,200 nodes, 1T | 3.516 s | 817.15 ms | 4.30× | 5/5 | — |

The multiplier used `zams op --netlist mult_16_0.op.sp --threads 1` and `ngspice -b mult_16_0.op.sp`. For the grid use `zams pdk rc --netlist grid.dspf --reduce reduced.dspf --fmax 1e10 --rtol 0.01 --threads 4`. The comparison uses the successful reduction run. The PEX chains have 16 inverter stages with 32 (IHP) or 64 (BSIM4) RC segments per stage. Measure `v(n16)` with `.tran 5p 2n`. These generated benchmark inputs are external. The [changelog](../CHANGELOG.md#0152---2026-12-22) records the accuracy checks.

## Qualification

The v0.12.0 SKY130, GF180MCU and SG13G2 regression passed 720/720 (450 primitive + 270 design cases), zero skips and 0 ULP between 1T and 4T. See [qualification scope and replay](pdk.md#qualification). Simulator agreement does not establish silicon performance.

## Published evidence

- [M58 small decks](m58-small-decks.md)
- [v0.6.0 sealed report](status.md), [case results and hashes](status.json), [host timings](timings.json) and [seal](status.sha256). The 60 open-PDK circuits use typical corners and 27 °C. The sampled DC/transient voltage bound is 2 mV. AC and noise use separate frequency metrics.
- [v0.5.2 sealed subsystems](subsystems.md), [machine results](subsystems.json) and [seal](subsystems.sha256).

From the checkout, run `(cd docs && sha256sum -c status.sha256)` and `sha256sum -c docs/subsystems.sha256`. This verifies file integrity offline. With a populated Cargo cache, `./scripts/zams-bench.sh --verify` also checks the public report.

For a new run use an absolute `ZAMS_OSDI_DIR` with `pdk_manifest.json`, SG13G2 and SKY130 cards under `pdk_models/`, PSP103, Berkeley BSIM4 and ngspice-47 with KLU. Check the [corpus specification](../crates/zams-cli/tests/silicon_corpus/README.md). Keep results separate from the sealed reports.

```sh
./scripts/zams-bench.sh --warmup 1 --repeats 3 --out target/bench --format json
./scripts/zams-bench.sh --out target/bench --verify
```
