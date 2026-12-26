# SKY130 SAR ADC measurements, v0.34.0–v0.37.0

See the [current measurements](benchmarks.md), [release history](benchmarks.md#historical-results) and [machine-readable data](benchmarks.json).

The v0.34.0–v0.36.0 C-only records retain their original conversion labels. Both extractions cover five conversions from v0.37.0 onward.

## v0.37.0 SKY130 11-bit SAR ADC

Zams v0.37.0 (`--release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. The 8-thread ngspice-47 KLU references comprise 3 Full-RC runs and 2 C-only runs: Full-RC was freshly measured for 5 conversions on the same instance type; C-only is cached from v0.35.0. Speedups divide the unrounded ngspice median by the unrounded Zams median.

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

Zams v0.36.0 (`--release`, thin LTO) ran on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only) with 8 threads. Each Zams wall time is the median of 3 unprofiled runs. The benchmark reused the [v0.35.0 ngspice-47 KLU timings](#v0350-sky130-11-bit-sar-adc) on the same instance type with 8 threads (3 Full-RC runs and 2 C-only runs). Speedups divide the cached ngspice median by the unrounded Zams median.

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

Zams v0.35.0 (`--release`, thin LTO) and ngspice-47 KLU ran on the same AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only). Each simulator used 8 threads at `reltol=1e-4`. Wall times are medians of 3 unprofiled runs per case (2 for C-only ngspice). Speedup is the ngspice median divided by the Zams median for the same extraction.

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

Zams v0.34.0 (`--release`, thin LTO) and ngspice-47 KLU ran on the same AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, CPU only). Each simulator used 8 threads at `reltol=1e-4`. Wall times are medians of 3 unprofiled runs per case (2 for C-only ngspice). Speedup is the ngspice median divided by the Zams median for the same extraction.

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
