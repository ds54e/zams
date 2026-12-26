# Benchmark evidence

[benchmarks.json](benchmarks.json) stores the current AWS measurements under `aws_sar_adc` and previous releases under versioned keys such as `aws_sar_adc_v0410`. The top-level `version` and `baseline` identify the older [release comparisons](benchmarks-history.md#release-comparisons). See [benchmark history](benchmarks-history.md) for earlier runs.

## v0.42.0 SKY130 11-bit SAR ADC

Zams v0.42.0 (`cargo build --release`, thin LTO) and ngspice-47 KLU each used 8 threads on AWS EC2 `c8a.2xlarge` (AMD EPYC 9R45, Zen 5, 8 vCPUs, CPU only). Each Zams time is the median of 3 unprofiled runs. The cached ngspice baselines use 3 Full-RC runs and 2 C-only runs on the same instance type, archived with [v0.37.0](benchmarks-history.md#v0370-sky130-11-bit-sar-adc) and [v0.35.0](benchmarks-history.md#v0350-sky130-11-bit-sar-adc), respectively.

Both decks cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 545.383 s | 55.628 s | **9.80×** | 5/5 exact | 6.52 ps | 2.425 mV |
| Full-RC PEX | `mx` | 545.383 s | 16.494 s | **33.06×** | 5/5 exact | 247.72 ps | 45.481 mV |
| C-only PEX | `ax` | 359.525 s | 39.084 s | **9.20×** | 5/5 exact | 10.34 ps | 2.385 mV |
| C-only PEX | `mx` | 359.525 s | 16.242 s | **22.13×** | 5/5 exact | 258.83 ps | 46.058 mV |

Both presets reproduced all five ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`. For timing signoff, `ax` and ngspice use `reltol=1e-4`. For functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. On Full-RC, the maximum edge error rises from 6.52 ps to 247.72 ps with `mx` even though the codes agree.

### Wall time and accuracy since v0.41.0

All four Zams trajectories match [v0.41.0](benchmarks-history.md#v0410-sky130-11-bit-sar-adc) at 0 ULP. The edge errors and RMSE above compare Zams with ngspice. The previous `ax` and `mx` speedups over ngspice were 9.58× and 32.77× on Full-RC, 8.98× and 21.80× on C-only. Changes and speedups use unrounded Zams medians.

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

## Methodology

Report the circuit, extraction, conversion window, simulator versions,
preset, thread counts and run counts alongside a speedup. Divide the
unrounded ngspice median by the unrounded Zams median. Keep profiled
runs separate. Use the same input deck and host configuration when
comparing releases. Check code agreement, maximum absolute edge error
and waveform RMSE together before drawing conclusions about timing.

## Published evidence

- [Current results](#v0420-sky130-11-bit-sar-adc), [earlier measurements](benchmarks-history.md) and [model qualification](benchmarks-history.md#qualification).
- [v0.6.0 sealed report](status.md), [case results and hashes](status.json), [host timings](timings.json) and [seal](status.sha256). The 60 open-PDK circuits use typical corners and 27 °C. The sampled DC/transient voltage bound is 2 mV. AC and noise use separate frequency metrics.
- [v0.5.2 sealed subsystems](subsystems.md), [machine results](subsystems.json) and [seal](subsystems.sha256).

From the checkout, run `(cd docs && sha256sum -c status.sha256)` and `sha256sum -c docs/subsystems.sha256`. This verifies file integrity offline. With a populated Cargo cache, `./scripts/zams-bench.sh --verify` also checks the public report.

For a new run use an absolute `ZAMS_OSDI_DIR` with `pdk_manifest.json`, SG13G2 and SKY130 cards under `pdk_models/`, PSP103, Berkeley BSIM4 and ngspice-47 with KLU. Check the [corpus specification](../crates/zams-cli/tests/silicon_corpus/README.md). Keep results separate from the sealed reports.

```sh
./scripts/zams-bench.sh --warmup 1 --repeats 3 --out target/bench --format json
./scripts/zams-bench.sh --out target/bench --verify
```
