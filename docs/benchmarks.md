# Benchmark evidence

## Scope

From v0.77.0 onward, Zams maintains only local internal benchmarks. Public cross-simulator comparative benchmarks live in [`oss-spice-bench`](https://github.com/ds54e/oss-spice-bench).

[benchmarks.json](benchmarks.json) stores the frozen v0.67.0 snapshot under `aws_sar_adc` and earlier runs under versioned keys such as `aws_sar_adc_v0420`. The top-level `version` and `baseline` identify the older [release comparisons](benchmarks-history.md#release-comparisons).

## v0.67.0 SKY130 11-bit SAR ADC
> Historical AWS archive — describes v0.67.0 only, not current performance.

The published Zams v0.67.0 Linux binary (`cargo build --release`, thin LTO) and ngspice-47 KLU each ran with 8 threads on the same AWS EC2 `c8a.2xlarge` host (AMD EPYC 9R45, Zen 5, 8 vCPUs, CPU only, `0.001%` host steal). Every Zams and ngspice wall time is the median of 3 fresh unprofiled runs on this instance.

Both decks cover **5 conversions over 976.6 ns** (exactly `976.5625 ns`, `.tran 50p 976.5625n 0 50p`). Full-RC PEX has 23,742 nodes and 606 BSIM4 OSDI devices and uses `--step-ladder on`.

| Extraction | Preset | ngspice-47 KLU (8T) | Zams (8T) | Speedup | Codes | Max absolute `v(dv)` edge error | RMSE |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 559.577 s | 57.378 s | **9.75×** | 5/5 exact | 6.52 ps | 2.425 mV |
| Full-RC PEX | `mx` | 559.577 s | 16.945 s | **33.02×** | 5/5 exact | 247.72 ps | 45.481 mV |
| C-only PEX | `ax` | 358.651 s | 40.388 s | **8.88×** | 5/5 exact | 10.34 ps | 2.385 mV |
| C-only PEX | `mx` | 358.651 s | 15.540 s | **23.08×** | 5/5 exact | 258.83 ps | 46.058 mV |

Both presets reproduced all five ngspice codes on Full-RC `[947, 1097, 1243, 1383, 1512]` and C-only `[951, 1093, 1231, 1364, 1487]`. For timing verification, `ax` and ngspice use `reltol=1e-4`. For functional checks, `mx` uses `reltol >= 2.5e-4`, liberal LTE and 10 GHz TICER. On Full-RC, the maximum edge error rises from 6.52 ps to 247.72 ps with `mx` even though the codes agree. All four configurations matched at **0 ULP between 1 thread and 8 threads** on this host.

### Wall time and accuracy since v0.42.0

The fresh paired ngspice-47 KLU medians on this instance are 559.577 s (Full-RC, +2.6% vs the archived v0.37.0 cache) and 358.651 s (C-only, −0.2% vs the archived v0.35.0 cache). Compared with [v0.42.0](benchmarks-history.md#v0420-sky130-11-bit-sar-adc), the published v0.67.0 binary matches all ADC codes, maximum edge errors and waveform RMSE to displayed precision while running 4.3% faster on C-only `mx` and 2.7% to 3.3% slower on the other three configurations. Trajectory hashes changed due to post-v0.42.0 solver updates; within v0.67.0, 1T and 8T trajectories agree at 0 ULP across all four cases. Changes and speedups use unrounded Zams medians.

| Extraction | Preset | v0.42.0 | v0.67.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Full-RC PEX | `ax` | 55.628 s | 57.378 s | +3.1% |
| Full-RC PEX | `mx` | 16.494 s | 16.945 s | +2.7% |
| C-only PEX | `ax` | 39.084 s | 40.388 s | +3.3% |
| C-only PEX | `mx` | 16.242 s | 15.540 s | −4.3% |

### Individual runs and provenance

AWS run `zams-20261230T124612Z-2de993` (`v0670-w1-official`, `ap-northeast-1a`) measured the published release binary (`zams 0.67.0`, source commit `d969deeba08050024b82b86a6102bcc373b3834a`, binary SHA-256 `0fd18a801358113bd31ad398702795cf8ff59e92c7468bb3aaf6bad1fc6c6cf4`, tarball SHA-256 `e76f43c29b4a63b481146c23315b3070a3120cb2fe899113c5adc11a38c70277`). Both decks are external.

The portable `bsim4_ecl_v40_bt_simd.osdi` adapter (`prepare_bsim4_ecl.py --march x86-64`, SHA-256 `ae382aaf5303f9a047fec1c38b3c5deb83d6f8b38c9d94ea7920690a37b64358`) selects AVX2 or AVX-512 at runtime. See [built-in BSIM4](pdk.md#built-in-bsim4) for the separate native path.

Separate `--profile` runs recorded `reduced_newton_active=true` and `condense_fallbacks=0`. Only Full-RC `ax` needed interior refinement. The wall-time comparisons exclude these profiles.

| Extraction | Preset | Profiled transient | Interior solves recovered / attempted | Trajectory hash |
| --- | --- | ---: | ---: | --- |
| Full-RC PEX | `ax` | 60.59 s | 1040/1040 | `382c763ea54714b4` |
| Full-RC PEX | `mx` | 16.10 s | 0/0 | `033228f734e5dd45` |
| C-only PEX | `ax` | 41.50 s | 0/0 | `55aa0f0fecb1b14d` |
| C-only PEX | `mx` | 15.45 s | 0/0 | `cfd3121316fd9c73` |

<details>
<summary>Individual wall times, profiles and waveform edges at recorded precision</summary>

Both ngspice references were freshly measured (3 runs each, `cached_timing=false`) on the same `c8a.2xlarge` host. Every Zams configuration also verified 1T vs 8T bit-exact parity (`0 ULP`, matching the trajectory hashes above).

| Extraction | Simulator | Wall times (s) | Median (s) | Speedup |
| --- | --- | --- | ---: | ---: |
| Full-RC | ngspice | 558.58915725, 559.577120356, 563.2460475530002 | 559.577120356 | Reference |
| Full-RC | ax | 57.37787123199996, 57.82719994099989, 57.17823537999993 | 57.37787123199996 | 9.75249008617665× |
| Full-RC | mx | 16.746138673000132, 16.94523265099997, 16.944795408000118 | 16.944795408000118 | 33.023539492947066× |
| C-only | ngspice | 368.23926783700017, 358.65130485200007, 352.43220851499973 | 358.65130485200007 | Reference |
| C-only | ax | 40.58584394299942, 40.38791825499993, 39.63439186300002 | 40.38791825499993 | 8.880163186118162× |
| C-only | mx | 15.441320622999228, 15.540255365000121, 15.590510601999995 | 15.540255365000121 | 23.078855297304653× |

| Extraction | Preset | Profiled wall (s) | Profiled transient (s) | RMSE (mV) |
| --- | --- | ---: | ---: | ---: |
| Full-RC | ax | 61.787616249000166 | 60.592461524 | 2.42453653570827 |
| Full-RC | mx | 17.34671921900008 | 16.097162226 | 45.481289368631195 |
| C-only | ax | 42.24000626399993 | 41.499442028 | 2.384710214251972 |
| C-only | mx | 16.141889651000383 | 15.45270064 | 46.05835379462708 |

Stage times are in seconds and account for part of the profiled transient.

| Extraction | Preset | Evaluation | Assembly | Refactor | Solve | LTE | Other |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 22.294059476 | 5.366201677 | 4.396593926 | 5.958798935 | 4.685162977 | 16.617950119 |
| Full-RC | mx | 7.896018489 | 1.180509875 | 1.294617829 | 1.872111375 | 0.891536015 | 2.415279258 |
| C-only | ax | 19.185887759 | 2.059378315 | 3.941503606 | 5.328737051 | 2.956117698 | 6.799822818 |
| C-only | mx | 7.754828354 | 0.974565978 | 1.295129091 | 1.841773769 | 0.939090503 | 2.101770476 |

| Extraction | Preset | Accepted | Rejected | Newton iterations | OSDI residual passes | Chord solves | Sparse refactors |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 41497 | 4563 | 176633 | 171058 | 119132 | 57560 |
| Full-RC | mx | 15892 | 1860 | 81410 | 70998 | 46824 | 34349 |
| C-only | ax | 41424 | 4458 | 173185 | 168412 | 115206 | 58032 |
| C-only | mx | 15371 | 1892 | 80336 | 69747 | 45919 | 34195 |

| Extraction | Preset | Bypass hits | Residual | Jacobian | Cutoff hits | Table hits |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Full-RC | ax | 156994747 | 126915449 | 30079298 | 5433978 | 0 |
| Full-RC | mx | 115212875 | 80601398 | 34611477 | 298 | 42062184 |
| C-only | ax | 152222943 | 123198745 | 29024198 | 5465443 | 0 |
| C-only | mx | 112011290 | 77980399 | 34030891 | 311 | 43244370 |

Each signed error is the Zams edge time minus the ngspice edge time. A negative value means Zams crossed earlier. The C-only maxima are the largest absolute values of the five recorded deltas for each preset.

| Extraction | Code | ngspice edge (ns) | ax edge (ns) | ax error (ps) | mx edge (ns) | mx error (ps) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Full-RC | 947 | 186.40199974795226 | 186.3984017403096 | −3.598007642674525 | 186.18263601596004 | −219.363731992218 |
| Full-RC | 1097 | 381.8852165034915 | 381.87911623251955 | −6.100270971979792 | 381.707866433841 | −177.3500696505279 |
| Full-RC | 1243 | 576.9780677166353 | 576.9741819992279 | −3.8857174073769407 | 576.7344168532056 | −243.65086342966512 |
| Full-RC | 1383 | 772.2007164958337 | 772.194193568355 | −6.52292747878422 | 771.9530001343505 | −247.71636148326675 |
| Full-RC | 1512 | 967.6172036351609 | 967.6148647384357 | −2.338896725204647 | 967.3727405194129 | −244.46311574794964 |
| C-only | 951 | 186.33667240573294 | 186.32633262589962 | −10.339779833320666 | 186.1470695516149 | −189.60285411804952 |
| C-only | 1093 | 381.9246839870423 | 381.9280639764524 | 3.3799894101083465 | 381.71903960153134 | −205.6443855109533 |
| C-only | 1231 | 576.8878830881554 | 576.8780694992464 | −9.813588908995152 | 576.7200368647268 | −167.84622342860627 |
| C-only | 1364 | 772.3347846331791 | 772.334485610184 | −0.2990229951704024 | 772.0759559697353 | −258.8286634438108 |
| C-only | 1487 | 967.4504676719426 | 967.4427903818934 | −7.677290049282432 | 967.2650197559238 | −185.4479160187564 |

</details>

## Methodology

Report the circuit, extraction, conversion window, simulator versions,
preset, thread counts and run counts alongside a speedup. Divide the
unrounded ngspice median by the unrounded Zams median. Keep profiled
runs separate. Use the same input deck and host configuration when
comparing releases. Check code agreement, maximum absolute edge error
and waveform RMSE together before drawing conclusions about timing.

## Published evidence

- [Archived v0.67.0 results](#v0670-sky130-11-bit-sar-adc), [earlier measurements](benchmarks-history.md) and [model qualification](benchmarks-history.md#qualification).
- [v0.6.0 sealed report](status.md), [case results and hashes](status.json), [host timings](timings.json) and [seal](status.sha256). The 60 open-PDK circuits use typical corners and 27 °C. The sampled DC/transient voltage bound is 2 mV. AC and noise use separate frequency metrics.
- [v0.5.2 sealed subsystems](subsystems.md), [machine results](subsystems.json) and [seal](subsystems.sha256).

From the checkout, run `(cd docs && sha256sum -c status.sha256)` and `sha256sum -c docs/subsystems.sha256`. This verifies file integrity offline. With a populated Cargo cache, `./scripts/zams-bench.sh --verify` also checks the public report.

For a new run use an absolute `ZAMS_OSDI_DIR` with `pdk_manifest.json`, SG13G2 and SKY130 cards under `pdk_models/`, PSP103, Berkeley BSIM4 and ngspice-47 with KLU. Check the [corpus specification](../crates/zams-cli/tests/silicon_corpus/README.md). Keep results separate from the sealed reports.

```sh
./scripts/zams-bench.sh --warmup 1 --repeats 3 --out target/bench --format json
./scripts/zams-bench.sh --out target/bench --verify
```
