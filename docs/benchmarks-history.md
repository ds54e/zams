# Benchmark history

See the [current measurements and methodology](benchmarks.md) and
[machine-readable results](benchmarks.json). For earlier workloads, see
[post-layout transients](#v0320-post-layout-transients), [B01](#b01-four-conversion-sar-adc),
[release comparisons](#release-comparisons) and [qualification](#qualification).

## SKY130 SAR ADC wall times

Each release links to the recorded runs and waveform errors. Through v0.36.0, Full-RC covers one conversion and C-only uses the original label of 4 conversions despite five sampled codes. From v0.37.0 onward both cover 5 conversions.

| Release and evidence | Full-RC conversions | Full-RC `ax` | Full-RC `mx` | C-only `ax` | C-only `mx` |
| --- | ---: | ---: | ---: | ---: | ---: |
| [v0.42.0](#v0420-sky130-11-bit-sar-adc) | 5 | 55.628 s | 16.494 s | 39.084 s | 16.242 s |
| [v0.41.0](#v0410-sky130-11-bit-sar-adc) | 5 | 56.924 s | 16.645 s | 40.036 s | 16.493 s |
| [v0.40.0](#v0400-sky130-11-bit-sar-adc) | 5 | 63.692 s | 26.768 s | 44.898 s | 18.146 s |
| [v0.39.0](#v0390-sky130-11-bit-sar-adc) | 5 | 65.850 s | 28.023 s | 44.946 s | 18.347 s |
| [v0.38.0](#v0380-sky130-11-bit-sar-adc) | 5 | 65.243 s | 30.022 s | 45.795 s | 19.600 s |
| [v0.37.0](#v0370-sky130-11-bit-sar-adc) | 5 | 69.851 s | 32.479 s | 50.404 s | 22.006 s |
| [v0.36.0](#v0360-sky130-11-bit-sar-adc) | 1 | 19.753 s | 9.583 s | 62.533 s | 25.012 s |
| [v0.35.0](#v0350-sky130-11-bit-sar-adc) | 1 | 20.457 s | 9.532 s | 65.192 s | 25.463 s |
| [v0.34.0](#v0340-sky130-11-bit-sar-adc) | 1 | 24.614 s | 11.036 s | 70.907 s | 27.117 s |

## v0.42.0 SKY130 11-bit SAR ADC

Zams v0.42.0 (`cargo build --release`, thin LTO) and ngspice-47 KLU each used 8 threads on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, 8 vCPUs, CPU only). Each Zams time is the median of 3 unprofiled runs. The cached ngspice baselines use 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](#v0370-sky130-11-bit-sar-adc) and [v0.35.0](#v0350-sky130-11-bit-sar-adc), respectively.

Both decks cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.383 s | 55.628 s | **9.80×** | 5/5 exact | 6.52 ps | 2.425 mV |
| Full-RC PEX | `mx` | 545.383 s | 16.494 s | **33.06×** | 5/5 exact | 247.72 ps | 45.481 mV |
| C-only PEX | `ax` | 359.525 s | 39.084 s | **9.20×** | 5/5 exact | 10.34 ps | 2.385 mV |
| C-only PEX | `mx` | 359.525 s | 16.242 s | **22.13×** | 5/5 exact | 258.83 ps | 46.058 mV |

Both presets reproduced all five ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`. For timing signoff, `ax` and ngspice use `reltol=1e-4`. For functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. On Full-RC, the maximum edge error rises from 6.52 ps to 247.72 ps with `mx` even though the codes agree.

### Wall time and accuracy since v0.41.0

All four Zams trajectories match [v0.41.0](#v0410-sky130-11-bit-sar-adc) at 0 ULP. The edge errors and RMSE above compare Zams with ngspice. The previous `ax` and `mx` speedups over ngspice were 9.58× and 32.77× on Full-RC, 8.98× and 21.80× on C-only. Changes and speedups use unrounded Zams medians.

| Extraction | Preset | v0.41.0 | v0.42.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 56.924 s | 55.628 s | −2.3% |
| Full-RC PEX | `mx` | 16.645 s | 16.494 s | −0.9% |
| C-only PEX | `ax` | 40.036 s | 39.084 s | −2.4% |
| C-only PEX | `mx` | 16.493 s | 16.242 s | −1.5% |

### Individual runs and provenance

AWS run `zams-20261226T051835Z-1cb6f2` (`v0420-rc`, `ap-northeast-1a`) used a release candidate that reported `zams 0.41.0` before the version bump. The AWS summaries do not record the CLI source commit or binary SHA-256 for this run. Both decks are external.

The portable `bsim4_ecl_v40_bt_simd.osdi` adapter (`prepare_bsim4_ecl.py --march x86-64`, SHA-256 `ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358`) selects AVX2 or AVX-512 at runtime. See [built-in BSIM4](pdk.md#built-in-bsim4) for the separate native path.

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

## v0.41.0 SKY130 11-bit SAR ADC

Zams v0.41.0 (`cargo build --release`, thin LTO) and ngspice-47 KLU each used 8 threads on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, 8 vCPUs, CPU only). Each Zams time is the median of 3 unprofiled runs. The ngspice baselines reuse 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](#v0370-sky130-11-bit-sar-adc) and [v0.35.0](#v0350-sky130-11-bit-sar-adc), respectively.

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

These measurements used the portable `bsim4_ecl_v40_bt_simd.osdi` adapter (`prepare_bsim4_ecl.py --march x86-64`, SHA-256 `ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358`). It selects AVX2 or AVX-512 at runtime and used AVX-512 on this host. The [built-in BSIM4](pdk.md#built-in-bsim4) results are separate.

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

Zams v0.40.0 (`cargo build --release`, thin LTO) and ngspice-47 KLU each used 8 threads on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only). Each Zams time is the median of 3 unprofiled runs. The ngspice baselines reuse 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](#v0370-sky130-11-bit-sar-adc) and [v0.35.0](#v0350-sky130-11-bit-sar-adc), respectively.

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

AWS run `zams-20261225T200754Z-2392d7` used availability zone `ap-northeast-1a`. The portable `bsim4_ecl_v40_bt_simd.osdi` build (`prepare_bsim4_ecl.py --march x86-64`) selects AVX2 or AVX-512 at runtime. Its SHA-256 is `ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358`.

Both decks are external. The run summary omits the CLI source commit, binary version string, individual Zams edge times and profiler data. Those fields remain `null` in [benchmarks.json](benchmarks.json). Each cached ngspice record identifies the original measurements through `timing_source`.

## v0.39.0 SKY130 11-bit SAR ADC

Zams v0.39.0 (`cargo build --release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. The 8-thread ngspice-47 KLU baselines reuse 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](#v0370-sky130-11-bit-sar-adc) and [v0.35.0](#v0350-sky130-11-bit-sar-adc), respectively.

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

Zams v0.38.0 (`cargo build --release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. Both 8-thread ngspice-47 KLU baselines are cached from the same instance type. The original measurements cover 3 Full-RC runs and 2 C-only runs, archived with [v0.37.0](#v0370-sky130-11-bit-sar-adc) and [v0.35.0](#v0350-sky130-11-bit-sar-adc), respectively. Speedups use unrounded medians.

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

## v0.37.0 SKY130 11-bit SAR ADC

Zams v0.37.0 (`cargo build --release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. The 8-thread ngspice-47 KLU references comprise 3 Full-RC runs and 2 C-only runs: Full-RC was freshly measured for 5 conversions on the same instance type; C-only is cached from v0.35.0. Speedups divide the unrounded ngspice median by the unrounded Zams median.

Both extractions cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`. Both presets match all five ngspice codes: `[947, 1097, 1243, 1383, 1512]` for Full-RC and `[951, 1093, 1231, 1364, 1487]` for C-only.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.38 s | 69.85 s | **7.81×** | 5/5 exact | 6.52 ps | 2.425 mV |
| Full-RC PEX | `mx` | 545.38 s | 32.48 s | **16.79×** | 5/5 exact | 259.36 ps | 46.52 mV |
| C-only PEX | `ax` | 359.53 s | 50.40 s | **7.13×** | 5/5 exact | 10.34 ps | 2.385 mV |
| C-only PEX | `mx` | 359.53 s | 22.01 s | **16.34×** | 5/5 exact | 305.22 ps | 54.94 mV |

The `ax` signoff preset and ngspice use `reltol=1e-4`. For faster functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. Code agreement does not imply identical waveforms. Full-RC `mx` has a maximum absolute edge error of 259.36 ps; C-only reaches 305.22 ps. Signed errors for all five edges appear below; negative means early.

The official candidate summary is `v0370_rc1_5conv_official`; its binary reported `zams 0.36.0` before the version bump. The summaries do not record the CLI source commit. Both decks are external. BSIM4 OSDI SHA-256: `b6c8034fdcd9a804f6cdee922160ab7d254ab577c93d84fe3899c44c06482846`.

### Wall time since v0.36.0

Full-RC changed from 200 ns (1 conversion) to 976.5625 ns (5 conversions) to match C-only. Its wall time is therefore compared against fresh 5-conversion ngspice-47 (545.38 s), without a direct release-to-release percentage. C-only retained its duration; the changes below use displayed Zams medians.

| Extraction | Preset | v0.36.0 | v0.37.0 | Change |
| --- | --- | ---: | ---: | ---: |
| C-only PEX | `ax` | 62.53 s | 50.40 s | −19.4% |
| C-only PEX | `mx` | 25.01 s | 22.01 s | −12.0% |

### PassiveSchur recovery

All four separate `--profile` runs recorded `reduced_newton_active=true` and `condense_fallbacks=0`. Per-net voltage offsets cut Full-RC refinement attempts to 994 for `ax` and 319 for `mx`; all recovered. The earlier unified 5-conversion run (`v0370_5conv_unified_ngw1`) recorded 77,757 and 29,107 attempts, respectively. C-only needed none. Profiled runs are excluded from speedups.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 74.11 s | 994/994 | `8764d74aacee06dc` |
| Full-RC PEX | `mx` | 33.44 s | 319/319 | `270be32f9f2458b5` |
| C-only PEX | `ax` | 49.72 s | 0/0 | `e23c731d4d355a15` |
| C-only PEX | `mx` | 20.24 s | 0/0 | `e6cb295cda27310c` |

<details>
<summary>Individual wall times, profiles and all five waveform edges at recorded precision</summary>

Full-RC ngspice retains the actual three `wall_runs_s` from `v0370_5conv_unified_ngw1` and `cached_timing=false`. C-only uses `cached_timing=true`, an empty `wall_runs_s` and `timing_source=aws_sar_adc_v0350`; its original two runs remain in that archive. Zams retains the harness fields `speedup_vs_ng8t`, `dv_rmse_mv` and `edge_deltas_ps`, with schema v1 aliases. Scalar `edge_error_ps` is null for these five-edge records; `max_abs_edge_ps` summarizes the array.

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | 531.803545135, 557.2886134299999, 545.3832747959998 | 545.3832747959998 | Reference |
| Full-RC | ax | 69.85127079, 70.200656885, 68.498263829 | 69.85127079 | 7.807778851091104× |
| Full-RC | mx | 32.47971653600001, 32.47904807200001, 32.027267030000075 | 32.47904807200001 | 16.791849120300153× |
| C-only | ngspice | Cached from v0.35.0 | 359.5252913505 | Reference |
| C-only | ax | 50.70435334700005, 50.355993356, 50.403756480000084 | 50.403756480000084 | 7.1329066811351165× |
| C-only | mx | 22.005687609000006, 22.10416455799998, 21.753734914999995 | 22.005687609000006 | 16.33783491516345× |

| Extraction | Preset | Profiled wall (s) | Profiled transient (s) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 76.31439021099999 | 74.108399007 | 2.424536531661018 |
| Full-RC | mx | 35.63402921900001 | 33.440217913 | 46.52434984650865 |
| C-only | ax | 51.555414713999994 | 49.715660104 | 2.38471064655744 |
| C-only | mx | 22.708045286000015 | 20.236636416 | 54.9356949259361 |

Stage times are in seconds and account for part of the profiled transient.

| Extraction | Preset | Evaluation | Assembly | Refactor | Solve | LTE | Other |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 28.113655198 | 6.319054238 | 4.964639358 | 6.847075773 | 4.075138915 | 21.804335091 |
| Full-RC | mx | 12.079784921 | 5.463150435 | 1.672765819 | 2.641782375 | 1.469054039 | 9.103180177 |
| C-only | ax | 23.856722262 | 2.515213206 | 4.29029265 | 5.664529848 | 2.638214431 | 8.96909544 |
| C-only | mx | 10.208690719 | 1.253350738 | 1.494678312 | 2.233027461 | 0.90765109 | 3.274620817 |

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

## v0.36.0 SKY130 11-bit SAR ADC

Zams v0.36.0 (`cargo build --release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. The benchmark reused the [v0.35.0 ngspice-47 KLU timings](#v0350-sky130-11-bit-sar-adc) on the same instance type with 8 threads (3 Full-RC runs and 2 C-only runs). Speedups divide the cached ngspice median by the unrounded Zams median.

- **Full-RC PEX** has 23,742 nodes and 606 BSIM4 OSDI devices. Both presets ran for 200 ns with `--step-ladder on` and matched code 947.
- **C-only PEX** covers 4 conversions over 976.6 ns. Both presets matched all five sampled codes `[951, 1093, 1231, 1364, 1487]`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 118.62 s | 19.75 s | **6.01×** | 947 (exact) | −3.60 ps | 0.837 mV |
| Full-RC PEX | `mx` | 118.62 s | 9.58 s | **12.38×** | 947 (exact) | −209.20 ps | 43.01 mV |
| C-only PEX | `ax` | 359.53 s | 62.53 s | **5.75×** | 5/5 exact | — | 2.385 mV |
| C-only PEX | `mx` | 359.53 s | 25.01 s | **14.37×** | 5/5 exact | — | 54.94 mV |

The `ax` signoff preset and ngspice use `reltol=1e-4`. For faster functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. Negative errors mean the Zams `v(dv)` edge arrived early. The five C-only errors appear individually below.

The release candidate at `dd5dabfc` reported `zams 0.35.0` before the version bump. Both decks are external. The BSIM4 OSDI binary had SHA-256 `e988a08826614e2bcd8d6a9f9ab96c20e93dbd96afc6ffba880c87f197e99535`.

### Wall time since v0.35.0

Changes use the displayed Zams medians. The `ax` signoff edge times and RMSE match v0.35.0 at 0 ULP. All four trajectory hashes are unchanged.

| Extraction | Preset | v0.35.0 | v0.36.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 20.46 s | 19.75 s | −3.5% |
| Full-RC PEX | `mx` | 9.53 s | 9.58 s | +0.5% |
| C-only PEX | `ax` | 65.19 s | 62.53 s | −4.1% |
| C-only PEX | `mx` | 25.46 s | 25.01 s | −1.8% |

### PassiveSchur recovery

All four separate `--profile` runs recorded `reduced_newton_active=true` and `condense_fallbacks=0`. Both Full-RC runs recovered every interior solve that needed refinement. The C-only runs needed none. Speedups exclude the profiled runs.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 18.37 s | 16015/16015 | `a125a4d80041080d` |
| Full-RC PEX | `mx` | 7.73 s | 5482/5482 | `a51e0874d26b9c74` |
| C-only PEX | `ax` | 62.64 s | 0/0 | `a3a546fbb04d2464` |
| C-only PEX | `mx` | 23.14 s | 0/0 | `8adea95463aa51b6` |

<details>
<summary>Individual wall times, profiles and waveform measurements at recorded precision</summary>

The JSON record marks each cached reference with `cached_timing=true` and an empty `wall_runs_s` array. The original ngspice runs are under `aws_sar_adc_v0350`. Zams records retain the harness fields `speedup_vs_ng8t`, `dv_rmse_mv` and `edge_delta_ps` (`edge_deltas_ps` for C-only) alongside the corresponding schema v1 fields.

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | Cached from v0.35.0 | 118.62200019 | Reference |
| Full-RC | ax | 19.75289383399999, 19.854076471000013, 19.55369324 | 19.75289383399999 | 6.005297309188183× |
| Full-RC | mx | 9.533059861000027, 9.582523141000024, 9.583172088000026 | 9.582523141000024 | 12.378994388488447× |
| C-only | ngspice | Cached from v0.35.0 | 359.5252913505 | Reference |
| C-only | ax | 62.03275520699992, 62.68648423100001, 62.532713134000005 | 62.532713134000005 | 5.749395369749607× |
| C-only | mx | 25.01177017900011, 24.860234901000013, 25.214746645999867 | 25.01177017900011 | 14.374244156951258× |

| Extraction | Preset | Profiled wall (s) | Profiled transient (s) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 20.706203095000006 | 18.373296687 | 0.8368520004770922 |
| Full-RC | mx | 9.98425264499997 | 7.727952721 | 43.009087125512266 |
| C-only | ax | 64.58854466000003 | 62.6427855 | 2.3847106469162975 |
| C-only | mx | 25.71267350900007 | 23.144286834 | 54.93569403307666 |

Stage times are in seconds and account for part of the profiled transient.

| Extraction | Preset | Evaluation | Assembly | Refactor | Solve | LTE | Other |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 7.29658245 | 1.422137381 | 1.054077891 | 1.573480938 | 0.880697067 | 5.665994981 |
| Full-RC | mx | 2.763765431 | 1.192558988 | 0.352753314 | 0.594330572 | 0.307651847 | 2.284015679 |
| C-only | ax | 32.032705681 | 2.656132613 | 4.58373276 | 6.572913486 | 2.712283519 | 11.885504045 |
| C-only | mx | 11.677584034 | 1.32297761 | 1.527011256 | 2.497319052 | 0.913403023 | 4.188888543 |

| Extraction | Preset | Accepted | Rejected | Newton iterations | OSDI residual passes | Chord solves | Sparse refactors |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 8441 | 930 | 35774 | 34697 | 24093 | 11693 |
| Full-RC | mx | 3348 | 528 | 17676 | 15425 | 10204 | 7411 |
| C-only | ax | 41424 | 4458 | 173187 | 168414 | 115194 | 58046 |
| C-only | mx | 15597 | 2737 | 85916 | 74348 | 48992 | 36672 |

The BSIM4 total `in_c_bypass_hits` combines residual and Jacobian bypasses.

| Extraction | Preset | Bypass hits | Residual | Jacobian | Cutoff hits | Table hits |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 32371350 | 25853865 | 6517485 | 1089825 | 0 |
| Full-RC | mx | 25159037 | 17684180 | 7474857 | 67 | 8950141 |
| C-only | ax | 152227453 | 123206000 | 29021453 | 5465153 | 0 |
| C-only | mx | 119157718 | 83188745 | 35968973 | 328 | 46705131 |

| Extraction | Code | ngspice edge (ns) | ax edge (ns) | ax error (ps) | mx edge (ns) | mx error (ps) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | 947 | 186.40199974795226 | 186.39840173940127 | −3.598008551011482 | 186.19279498855192 | −209.20475940034552 |
| C-only | 951 | 186.33667240573294 | 186.3263326233468 | −10.33978238617209 | 186.0314538562743 | −305.21854945862464 |
| C-only | 1093 | 381.9246839870423 | 381.92806397640663 | 3.3799893643685675 | 381.66989339571523 | −254.7905913270186 |
| C-only | 1231 | 576.8878830881554 | 576.8780694982221 | −9.813589933269744 | 576.6996378308681 | −188.24525728725376 |
| C-only | 1364 | 772.3347846331791 | 772.3344856101826 | −0.2990229965468309 | 772.1231199621146 | −211.6646710644739 |
| C-only | 1487 | 967.4504676719426 | 967.4427903818988 | −7.677290043776717 | 967.1628441019661 | −287.62356997642894 |

</details>


## v0.35.0 SKY130 11-bit SAR ADC

Zams v0.35.0 (`cargo build --release`, thin LTO) and ngspice-47 KLU ran on the same AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only). Each simulator used 8 threads at `reltol=1e-4`. Wall times are medians of 3 unprofiled runs per case (2 for C-only ngspice). Speedup is the ngspice median divided by the Zams median for the same extraction.

- **Full-RC PEX** has 23,742 nodes and 606 BSIM4 OSDI devices. Both presets ran for 200 ns with `--step-ladder on` and matched code 947.
- **C-only PEX** covers 4 conversions over 976.6 ns. Both presets matched all five sampled codes `[951, 1093, 1231, 1364, 1487]`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 118.62 s | 20.46 s | **5.80×** | 947 (exact) | −3.60 ps | 0.837 mV |
| Full-RC PEX | `mx` | 118.62 s | 9.53 s | **12.44×** | 947 (exact) | −209.20 ps | 43.01 mV |
| C-only PEX | `ax` | 359.53 s | 65.19 s | **5.51×** | 5/5 exact | — | 2.385 mV |
| C-only PEX | `mx` | 359.53 s | 25.46 s | **14.12×** | 5/5 exact | — | 54.94 mV |

The measured v0.35.0 release candidate was commit `7ab0633d`. Its binary still reported `zams 0.34.0` before the release version change. Both input decks are external.

A negative error means the Zams `v(dv)` edge arrived before the ngspice edge. The C-only run has five edges, listed individually below. The `mx` preset relaxes time stepping for speed. Matching ADC codes can hide differences in edge timing and waveform RMSE.

### Wall time since v0.34.0

The percentage changes use the displayed two-decimal Zams medians. The speedups above use the unrounded medians from the same run as the ngspice reference.

| Extraction | Preset | v0.34.0 | v0.35.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 24.61 s | 20.46 s | −16.9% |
| Full-RC PEX | `mx` | 11.04 s | 9.53 s | −13.7% |
| C-only PEX | `ax` | 70.91 s | 65.19 s | −8.1% |
| C-only PEX | `mx` | 27.12 s | 25.46 s | −6.1% |

### PassiveSchur recovery

All four separate `--profile` runs recorded `reduced_newton_active=true` and `condense_fallbacks=0`. On Full-RC, both presets recovered every interior solve that needed refinement. The C-only runs needed none. Profiled times include instrumentation overhead and are excluded from the speedups.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 19.91 s | 16015/16015 | `a125a4d80041080d` |
| Full-RC PEX | `mx` | 7.89 s | 5482/5482 | `a51e0874d26b9c74` |
| C-only PEX | `ax` | 66.63 s | 0/0 | `a3a546fbb04d2464` |
| C-only PEX | `mx` | 23.48 s | 0/0 | `8adea95463aa51b6` |

<details>
<summary>Individual wall times, profiles and waveform measurements at recorded precision</summary>

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | 117.764227215, 118.62200019, 121.03170307299996 | 118.62200019 | Reference |
| Full-RC | ax | 20.65815129500004, 20.455697163999957, 20.457399789999954 | 20.457399789999954 | 5.798488635294948× |
| Full-RC | mx | 9.483994478, 9.58399813899996, 9.53227630299989 | 9.53227630299989 | 12.444246937394023× |
| C-only | ngspice | 362.094405122, 356.95617757900004 | 359.5252913505 | Reference |
| C-only | ax | 65.19217620699987, 65.13951426199992, 65.58734663600012 | 65.19217620699987 | 5.514853350023569× |
| C-only | mx | 25.462941726999816, 25.764714671999627, 24.911594328999854 | 25.462941726999816 | 14.119550490479062× |

| Extraction | Preset | Profiled wall (s) | Profiled transient (s) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 22.16036107299999 | 19.910030094 | 0.8368520004770922 |
| Full-RC | mx | 10.083614847000035 | 7.892654935 | 43.009087125512266 |
| C-only | ax | 68.54887810199989 | 66.626381868 | 2.3847106469162975 |
| C-only | mx | 26.014808705999712 | 23.484785333 | 54.93569403307666 |

The following stage times are in seconds and account for part of the profiled transient.

| Extraction | Preset | Evaluation | Assembly | Refactor | Solve | LTE | Other |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 8.380996 | 1.395014078 | 1.10368681 | 1.678139097 | 0.863498107 | 5.949834342 |
| Full-RC | mx | 2.957474505 | 1.146071819 | 0.342753698 | 0.587960021 | 0.302183639 | 2.309867427 |
| C-only | ax | 34.891938402 | 2.764461186 | 4.763512661 | 6.769762269 | 2.581585004 | 12.4677263 |
| C-only | mx | 12.004843432 | 1.311019007 | 1.515385734 | 2.555875872 | 0.890027719 | 4.242146556 |

| Extraction | Code | ngspice edge (ns) | ax edge (ns) | ax error (ps) | mx edge (ns) | mx error (ps) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | 947 | 186.40199974795226 | 186.39840173940127 | −3.598008551011482 | 186.19279498855192 | −209.20475940034552 |
| C-only | 951 | 186.33667240573294 | 186.3263326233468 | −10.33978238617209 | 186.0314538562743 | −305.21854945862464 |
| C-only | 1093 | 381.9246839870423 | 381.92806397640663 | 3.3799893643685675 | 381.66989339571523 | −254.7905913270186 |
| C-only | 1231 | 576.8878830881554 | 576.8780694982221 | −9.813589933269744 | 576.6996378308681 | −188.24525728725376 |
| C-only | 1364 | 772.3347846331791 | 772.3344856101826 | −0.2990229965468309 | 772.1231199621146 | −211.6646710644739 |
| C-only | 1487 | 967.4504676719426 | 967.4427903818988 | −7.677290043776717 | 967.1628441019661 | −287.62356997642894 |

</details>

## v0.34.0 SKY130 11-bit SAR ADC

Zams v0.34.0 (`cargo build --release`, thin LTO) and ngspice-47 KLU ran on the same AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only). Each simulator used 8 threads at `reltol=1e-4`. Wall times are medians of 3 unprofiled runs per case (2 for C-only ngspice). Speedup is the ngspice median divided by the Zams median for the same extraction.

- **Full-RC PEX** has 23,742 nodes and 606 BSIM4 OSDI devices. Both presets ran for 200 ns with `--step-ladder on` and matched code 947.
- **C-only PEX** covers 4 conversions over 976.6 ns. Both presets matched all five sampled codes `[951, 1093, 1231, 1364, 1487]`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 117.82 s | 24.61 s | **4.79×** | 947 (exact) | −4.24 ps | 0.988 mV |
| Full-RC PEX | `mx` | 117.82 s | 11.04 s | **10.68×** | 947 (exact) | −209.20 ps | 43.01 mV |
| C-only PEX | `ax` | 355.06 s | 70.91 s | **5.01×** | 5/5 exact | — | 2.254 mV |
| C-only PEX | `mx` | 355.06 s | 27.12 s | **13.09×** | 5/5 exact | — | 54.94 mV |

Waveform errors use ngspice as the reference. A negative edge error means the Zams edge arrived earlier. No edge measurement was reported for C-only. The `mx` preset relaxes time stepping for speed. Even when codes agree, check edge timing and RMSE against your circuit's limits.

### PassiveSchur recovery

On Full-RC, PassiveSchur recovered 100% of the interior solves that needed refinement with both presets. The `ax` profile also recorded `reduced_newton_active=true` and `condense_fallbacks=0`. The `PBORDER4` policy allows up to two compensated FP64 refinement steps and retries a failed frozen endpoint with the live tangent.

The following transient times come from separate `--profile` runs. Profiling adds work, so a transient time can exceed the unprofiled wall median. Only the wall medians enter the speedups.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 23.49 s | 15825/15825 | `e8e445f34c2bb1f2` |
| Full-RC PEX | `mx` | 9.41 s | 5459/5459 | `340715e344ebe3d8` |
| C-only PEX | `ax` | 73.99 s | — | `7f1c8d1a439f81c1` |
| C-only PEX | `mx` | 26.66 s | — | `8adea95463aa51b6` |

<details>
<summary>Individual wall times and measurements at recorded precision</summary>

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | 117.820800325, 117.974646594, 117.720423574 | 117.820800325 | Reference |
| Full-RC | ax | 24.613663342, 25.064652584, 24.513977948 | 24.613663342 | 4.786804739× |
| Full-RC | mx | 11.036148961, 10.986821594, 11.185626836 | 11.036148961 | 10.675897973× |
| C-only | ngspice | 360.767919411, 349.346408433 | 355.057163922 | Reference |
| C-only | ax | 70.907187733, 70.953338514, 70.102914405 | 70.907187733 | 5.007350810× |
| C-only | mx | 27.116760783, 27.517294013, 27.116693875 | 27.116760783 | 13.093642222× |

| Extraction | Preset | Profiled transient (s) | Edge error (ps) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 23.494470722 | −4.235559507 | 0.987716450 |
| Full-RC | mx | 9.409940715 | −209.204759048 | 43.009087064 |
| C-only | ax | 73.99 | — | 2.253818888 |
| C-only | mx | 26.66 | — | 54.935694033 |

</details>

## Earlier workloads

### v0.32.0 post-layout transients

Zams v0.32.0 `cargo build --release` build with thin LTO, Intel Core i5-13500, CPU only. Zams used 20 threads and ngspice-47 KLU used 8. These are not equal-thread ratios. RMSE and edge error use the ngspice waveform as the reference. Both input decks are external.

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
