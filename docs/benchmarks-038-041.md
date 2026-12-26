# SKY130 SAR ADC measurements, v0.38.0–v0.41.0

See the [current measurements](benchmarks.md), [release history](benchmarks.md#historical-results) and [machine-readable data](benchmarks.json).

## v0.41.0 SKY130 11-bit SAR ADC

Zams v0.41.0 (`--release`, thin LTO) and ngspice-47 KLU each used 8 threads on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, 8 vCPUs, CPU only). Each Zams time is the median of 3 unprofiled runs. The ngspice baselines reuse 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](benchmarks-034-037.md#v0370-sky130-11-bit-sar-adc) and [v0.35.0](benchmarks-034-037.md#v0350-sky130-11-bit-sar-adc), respectively.

Both decks cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.38 s | 56.924 s | **9.58×** | 5/5 exact | 6.52 ps | 2.425 mV |
| Full-RC PEX | `mx` | 545.38 s | 16.645 s | **32.77×** | 5/5 exact | 247.7 ps | 45.48 mV |
| C-only PEX | `ax` | 359.53 s | 40.036 s | **8.98×** | 5/5 exact | 10.34 ps | 2.385 mV |
| C-only PEX | `mx` | 359.53 s | 16.493 s | **21.80×** | 5/5 exact | 258.8 ps | 46.06 mV |

Both presets matched all ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`. For timing signoff, `ax` and ngspice use `reltol=1e-4`. For functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER.

### Wall time and accuracy since v0.40.0

Full-RC `mx` finished just 0.152 s behind C-only `mx`. The speedup over ngspice rose from 20.37× to 32.77×. The new Full-RC `mx` trajectory traded some timing accuracy for speed. Its maximum edge error rose from 237.7 to 247.7 ps and its waveform RMSE from 41.37 to 45.48 mV. Full-RC `ax` and both C-only trajectories matched [v0.40.0](#v0400-sky130-11-bit-sar-adc) at 0 ULP.

Changes and speedups use the unrounded Zams medians available for each release. The v0.40.0 record has millisecond precision.

| Extraction | Preset | v0.40.0 | v0.41.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 63.692 s | 56.924 s | −10.6% |
| Full-RC PEX | `mx` | 26.768 s | 16.645 s | −37.8% |
| C-only PEX | `ax` | 44.898 s | 40.036 s | −10.8% |
| C-only PEX | `mx` | 18.146 s | 16.493 s | −9.1% |

### Individual runs and provenance

AWS run `zams-20261225T234533Z-07200d` (`v0410_clean_5conv_official`, `ap-northeast-1a`) used an uninstrumented release candidate. It reported `zams 0.40.0` before the version bump. The AWS summaries do not record the CLI source commit. The candidate binary SHA-256 is `1976b985be41ae5238c7be1b7bc6496eb4e1d487dcecbc731c40646a0cbb8230`. Both decks are external.

These measurements used the portable `bsim4_ecl_v40_bt_simd.osdi` adapter (`--march x86-64`, SHA-256 `ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358`). It selects AVX2 or AVX-512 at runtime and used AVX-512 on this host. The [built-in BSIM4](pdk.md#built-in-bsim4) results are separate.

Separate `--profile` runs recorded `reduced_newton_active=true` and `condense_fallbacks=0`. Only Full-RC `ax` needed interior refinement. The wall-time comparisons exclude these profiles.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 60.31 s | 994/994 | `8764d74aacee06dc` |
| Full-RC PEX | `mx` | 15.92 s | 0/0 | `d11d173ea0ed933d` |
| C-only PEX | `ax` | 40.20 s | 0/0 | `e23c731d4d355a15` |
| C-only PEX | `mx` | 14.99 s | 0/0 | `9c987f79afae4ba0` |

<details>
<summary>Individual wall times, profiles and five waveform edges at recorded precision</summary>

The cached ngspice records have empty `wall_runs_s` arrays. Their `timing_source` fields point to the original runs in [benchmarks.json](benchmarks.json).

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | Cached from v0.37.0 | 545.3832747959998 | Reference |
| Full-RC | ax | 56.924093966000015, 56.372029759000014, 57.02521851999998 | 56.924093966000015 | 9.580886348788438× |
| Full-RC | mx | 16.644847475000006, 16.544030355000018, 17.446024834000013 | 16.644847475000006 | 32.76589200442641× |
| C-only | ngspice | Cached from v0.35.0 | 359.5252913505 | Reference |
| C-only | ax | 40.03600194799998, 40.43501089900002, 39.98467513100002 | 40.03600194799998 | 8.98004980161263× |
| C-only | mx | 16.493055081999955, 16.542496190000065, 16.44137373000001 | 16.493055081999955 | 21.798586711983734× |

| Extraction | Preset | Profiled wall (s) | Profiled transient (s) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 62.184355984999996 | 60.305040096 | 2.424536531661018 |
| Full-RC | mx | 17.846854199999996 | 15.921822242 | 45.481289369337176 |
| C-only | ax | 41.839587671000004 | 40.196622078 | 2.38471064655744 |
| C-only | mx | 17.19413810200001 | 14.992956102 | 46.05835387702551 |

Stage times are in seconds and account for part of the profiled transient.

| Extraction | Preset | Evaluation | Assembly | Refactor | Solve | LTE | Other |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 23.05652724 | 5.411639905 | 4.02294527 | 5.560002083 | 3.973700716 | 17.0446659 |
| Full-RC | mx | 8.081717882 | 1.061052846 | 1.220155203 | 1.738724078 | 0.808598408 | 2.475803103 |
| C-only | ax | 19.619478823 | 2.258190144 | 3.571222968 | 4.691797893 | 2.412015026 | 6.508642972 |
| C-only | mx | 7.815365421 | 0.857250207 | 1.220001251 | 1.691641262 | 0.809116642 | 2.090568101 |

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

## v0.40.0 SKY130 11-bit SAR ADC

Zams v0.40.0 (`--release`, thin LTO) and ngspice-47 KLU each used 8 threads on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only). Each Zams time is the median of 3 unprofiled runs. The ngspice baselines reuse 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](benchmarks-034-037.md#v0370-sky130-11-bit-sar-adc) and [v0.35.0](benchmarks-034-037.md#v0350-sky130-11-bit-sar-adc), respectively.

Both decks cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.38 s | 63.69 s | **8.56×** | 5/5 exact | 6.52 ps | 2.42 mV |
| Full-RC PEX | `mx` | 545.38 s | 26.77 s | **20.37×** | 5/5 exact | 237.7 ps | 41.37 mV |
| C-only PEX | `ax` | 359.53 s | 44.90 s | **8.01×** | 5/5 exact | 10.34 ps | 2.38 mV |
| C-only PEX | `mx` | 359.53 s | 18.15 s | **19.81×** | 5/5 exact | 258.8 ps | 46.06 mV |

Both presets matched all ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`. For timing signoff, `ax` shares `reltol=1e-4` with ngspice. For faster functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. Its larger edge errors matter even when the codes match.

### Wall time since v0.39.0

All four Zams trajectories match [v0.39.0](#v0390-sky130-11-bit-sar-adc) at 0 ULP. The edge errors and RMSE above compare each run with ngspice. Wall-time changes use the displayed two-decimal medians. Speedups divide the original ngspice medians by the Zams medians recorded to 0.001 s.

| Extraction | Preset | v0.39.0 | v0.40.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 65.85 s | 63.69 s | −3.3% |
| Full-RC PEX | `mx` | 28.02 s | 26.77 s | −4.5% |
| C-only PEX | `ax` | 44.95 s | 44.90 s | −0.1% |
| C-only PEX | `mx` | 18.35 s | 18.15 s | −1.1% |

### Individual runs and provenance

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup | Trajectory hash |
| --- | --- | --- | ---: | ---: | --- |
| Full-RC | ngspice | Cached from v0.37.0 | 545.3832747959998 | Reference | — |
| Full-RC | ax | 63.692, 64.294, 63.042 | 63.692 | 8.56× | `8764d74aacee06dc` |
| Full-RC | mx | 26.768, 27.120, 26.268 | 26.768 | 20.37× | `c128a2ccc69cbea1` |
| C-only | ngspice | Cached from v0.35.0 | 359.5252913505 | Reference | — |
| C-only | ax | 45.046, 44.898, 43.746 | 44.898 | 8.01× | `e23c731d4d355a15` |
| C-only | mx | 18.146, 18.046, 18.348 | 18.146 | 19.81× | `9c987f79afae4ba0` |

AWS run `zams-20261225T200754Z-2392d7` used availability zone `ap-northeast-1a`. The portable `bsim4_ecl_v40_bt_simd.osdi` build (`--march x86-64`) selects AVX2 or AVX-512 at runtime. Its SHA-256 is `ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358`.

Both decks are external. The run summary omits the CLI source commit, binary version string, individual Zams edge times and profiler data. Those fields remain `null` in [benchmarks.json](benchmarks.json). Each cached ngspice record identifies the original measurements through `timing_source`.

## v0.39.0 SKY130 11-bit SAR ADC

Zams v0.39.0 (`--release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. The 8-thread ngspice-47 KLU baselines reuse 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](benchmarks-034-037.md#v0370-sky130-11-bit-sar-adc) and [v0.35.0](benchmarks-034-037.md#v0350-sky130-11-bit-sar-adc), respectively.

Both decks cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`. Both presets matched all five ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.38 s | 65.85 s | **8.28×** | 5/5 exact | 6.52 ps | 2.42 mV |
| Full-RC PEX | `mx` | 545.38 s | 28.02 s | **19.46×** | 5/5 exact | 237.7 ps | 41.37 mV |
| C-only PEX | `ax` | 359.53 s | 44.95 s | **8.00×** | 5/5 exact | 10.34 ps | 2.38 mV |
| C-only PEX | `mx` | 359.53 s | 18.35 s | **19.60×** | 5/5 exact | 258.8 ps | 46.06 mV |

Use `ax` for signoff. It shares `reltol=1e-4` with ngspice. For faster functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. Both presets reproduce the codes, but `mx` has larger timing and waveform errors.

### Wall time and accuracy since v0.38.0

Wall-time changes use the displayed two-decimal medians. Speedups divide the original ngspice medians by the Zams medians recorded to 0.001 s.

| Extraction | Preset | v0.38.0 | v0.39.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 65.24 s | 65.85 s | +0.9% |
| Full-RC PEX | `mx` | 30.02 s | 28.02 s | −6.7% |
| C-only PEX | `ax` | 45.79 s | 44.95 s | −1.8% |
| C-only PEX | `mx` | 19.60 s | 18.35 s | −6.4% |

Both `ax` trajectories match [v0.38.0](#v0380-sky130-11-bit-sar-adc) at 0 ULP. Full-RC `ax` took 0.9% longer. The updated ringing check changed both `mx` trajectories. Full-RC maximum absolute edge error fell from 259.4 ps to 237.7 ps and C-only from 305.2 ps to 258.8 ps. Waveform RMSE fell from 46.52 mV to 41.37 mV (11%) on Full-RC and from 54.94 mV to 46.06 mV (16%) on C-only.

### Individual runs and provenance

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup | Trajectory hash |
| --- | --- | --- | ---: | ---: | --- |
| Full-RC | ngspice | Cached from v0.37.0 | 545.3832747959998 | Reference | — |
| Full-RC | ax | 65.850, 64.694, 65.897 | 65.850 | 8.28× | `8764d74aacee06dc` |
| Full-RC | mx | 28.221, 27.519, 28.023 | 28.023 | 19.46× | `c128a2ccc69cbea1` |
| C-only | ngspice | Cached from v0.35.0 | 359.5252913505 | Reference | — |
| C-only | ax | 44.497, 45.548, 44.946 | 44.946 | 8.00× | `e23c731d4d355a15` |
| C-only | mx | 18.297, 18.453, 18.347 | 18.347 | 19.60× | `9c987f79afae4ba0` |

AWS run `zams-20261225T175610Z-ee16bb` used availability zone `ap-northeast-1a`. The SHA-256 of `bsim4_ecl_v37_compact.osdi` is `b6c8034fdcd9a804f6cdee922160ab7d254ab577c93d84fe3899c44c06482846`.

Both decks are external. The run summary provides maximum absolute edge errors and RMSE. The CLI source commit, binary version string, individual Zams edges and profile counters were unavailable and remain `null` in [benchmarks.json](benchmarks.json). Each cached ngspice record points to its original measurements via `timing_source`.

## v0.38.0 SKY130 11-bit SAR ADC

Zams v0.38.0 (`--release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. Both 8-thread ngspice-47 KLU baselines are cached from the same instance type. The original measurements cover 3 Full-RC runs and 2 C-only runs, archived with [v0.37.0](benchmarks-034-037.md#v0370-sky130-11-bit-sar-adc) and [v0.35.0](benchmarks-034-037.md#v0350-sky130-11-bit-sar-adc), respectively. Speedups use unrounded medians.

Both extractions cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`. Both presets matched all five ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.38 s | 65.24 s | **8.36×** | 5/5 exact | 6.52 ps | 2.425 mV |
| Full-RC PEX | `mx` | 545.38 s | 30.02 s | **18.17×** | 5/5 exact | 259.36 ps | 46.52 mV |
| C-only PEX | `ax` | 359.53 s | 45.79 s | **7.85×** | 5/5 exact | 10.34 ps | 2.385 mV |
| C-only PEX | `mx` | 359.53 s | 19.60 s | **18.34×** | 5/5 exact | 305.22 ps | 54.94 mV |

For signoff, `ax` and ngspice use `reltol=1e-4`. For faster functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. Both presets reproduce the codes, but `mx` edges can arrive more than 250 ps early. Negative deltas below indicate early edges.

The official candidate summary `v0380_clean_5conv_official` reports `zams 0.37.0` before the version bump. The AWS summaries do not record the CLI source commit. Both decks are external. The SHA-256 of `bsim4_ecl_v37_compact.osdi` is `b6c8034fdcd9a804f6cdee922160ab7d254ab577c93d84fe3899c44c06482846`.

### Wall time since v0.37.0

Both extractions retained the same five-conversion window. Changes use the unrounded Zams medians. All four trajectory hashes match v0.37.0. The measured edge times, signed deltas and RMSE agree at 0 ULP.

| Extraction | Preset | v0.37.0 | v0.38.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 69.85 s | 65.24 s | −6.6% |
| Full-RC PEX | `mx` | 32.48 s | 30.02 s | −7.6% |
| C-only PEX | `ax` | 50.40 s | 45.79 s | −9.1% |
| C-only PEX | `mx` | 22.01 s | 19.60 s | −10.9% |

### PassiveSchur recovery

All four separate `--profile` runs recorded `reduced_newton_active=true` and `condense_fallbacks=0`. Full-RC recovered every attempted interior refinement. C-only needed none. Profiled runs are excluded from speedups.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 69.28 s | 994/994 | `8764d74aacee06dc` |
| Full-RC PEX | `mx` | 31.39 s | 319/319 | `270be32f9f2458b5` |
| C-only PEX | `ax` | 45.28 s | 0/0 | `e23c731d4d355a15` |
| C-only PEX | `mx` | 18.71 s | 0/0 | `e6cb295cda27310c` |

<details>
<summary>Individual wall times, profiles and all five waveform edges at recorded precision</summary>

Both ngspice records have `cached_timing=true` and empty `wall_runs_s`. The `timing_source` field points to the original runs under `aws_sar_adc_v0370` for Full-RC and `aws_sar_adc_v0350` for C-only. Each Zams record retains the five signed `edge_deltas_ps` and their maximum absolute value. The single-edge field `edge_error_ps` is null.

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | Cached from v0.37.0 | 545.3832747959998 | Reference |
| Full-RC | ax | 63.18691033500001, 65.29433631499998, 65.243266065 | 65.243266065 | 8.3592270542166× |
| Full-RC | mx | 29.824005013000033, 30.023279720000005, 30.02205369799998 | 30.02205369799998 | 18.16608817911522× |
| C-only | ngspice | Cached from v0.35.0 | 359.5252913505 | Reference |
| C-only | ax | 46.29731437800001, 45.794522443000005, 45.34513688699997 | 45.794522443000005 | 7.850836129975973× |
| C-only | mx | 19.549381595, 19.698750503000042, 19.600108101999922 | 19.600108101999922 | 18.343025940444452× |

| Extraction | Preset | Profiled wall (s) | Profiled transient (s) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 71.20735143799999 | 69.280039444 | 2.424536531661018 |
| Full-RC | mx | 33.28195073899997 | 31.391455846 | 46.52434984650865 |
| C-only | ax | 46.94632749799996 | 45.277532077 | 2.38471064655744 |
| C-only | mx | 21.051791541000057 | 18.713292846 | 54.9356949259361 |

Stage times are in seconds and account for part of the profiled transient.

| Extraction | Preset | Evaluation | Assembly | Refactor | Solve | LTE | Other |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 25.924788322 | 6.157291106 | 4.907425957 | 5.979593367 | 4.085949944 | 20.957281951 |
| Full-RC | mx | 10.986102047 | 5.5339954 | 1.732570355 | 2.340651588 | 1.477142966 | 8.674386933 |
| C-only | ax | 21.230876756 | 2.453614413 | 4.320794698 | 5.185951212 | 2.600804539 | 8.329114837 |
| C-only | mx | 9.253593309 | 1.2512209 | 1.578850307 | 2.095158704 | 0.890436359 | 3.0543839 |

| Extraction | Preset | Accepted | Rejected | Newton iterations | OSDI residual passes | Chord solves | Sparse refactors |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 41497 | 4563 | 176632 | 171057 | 119126 | 57565 |
| Full-RC | mx | 16579 | 2676 | 87945 | 76823 | 50826 | 36883 |
| C-only | ax | 41424 | 4458 | 173187 | 168414 | 115203 | 58037 |
| C-only | mx | 15597 | 2737 | 85915 | 74347 | 48992 | 36671 |

The BSIM4 total `in_c_bypass_hits` combines residual and Jacobian bypasses.

| Extraction | Preset | Bypass hits | Residual | Jacobian | Cutoff hits | Table hits |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 157032630 | 126935248 | 30097382 | 5433022 | 0 |
| Full-RC | mx | 125442387 | 88247955 | 37194432 | 310 | 44434197 |
| C-only | ax | 152197503 | 123195458 | 29002045 | 5465727 | 0 |
| C-only | mx | 119140966 | 83187211 | 35953755 | 328 | 46704894 |

| Extraction | Code | ngspice edge (ns) | ax edge (ns) | ax error (ps) | mx edge (ns) | mx error (ps) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | 947 | 186.40199974795226 | 186.39840174029544 | −3.598007656835857 | 186.19279501899842 | −209.2047289538521 |
| Full-RC | 1097 | 381.8852165034915 | 381.879116232733 | −6.100270758527489 | 381.65041824235055 | −234.7982611409825 |
| Full-RC | 1243 | 576.9780677166353 | 576.9741819990764 | −3.8857175588899593 | 576.731824583876 | −246.24313275933417 |
| Full-RC | 1383 | 772.2007164958337 | 772.194193568389 | −6.522927444797023 | 771.9413543363223 | −259.36215951143686 |
| Full-RC | 1512 | 967.6172036351609 | 967.6148647384327 | −2.3388967281692623 | 967.405135799308 | −212.06783585280755 |
| C-only | 951 | 186.33667240573294 | 186.32633262335048 | −10.339782382466321 | 186.03145385996916 | −305.2185457637875 |
| C-only | 1093 | 381.9246839870423 | 381.9280639764042 | 3.379989361933348 | 381.6698933957156 | −254.79059132670096 |
| C-only | 1231 | 576.8878830881554 | 576.8780694982191 | −9.81358993623436 | 576.699637830868 | −188.24525728735964 |
| C-only | 1364 | 772.3347846331791 | 772.3344856101828 | −0.2990229963350727 | 772.1231199197839 | −211.66471339526308 |
| C-only | 1487 | 967.4504676719426 | 967.4427903818956 | −7.6772900469530905 | 967.1628441019803 | −287.6235699622411 |

</details>
