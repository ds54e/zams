# Benchmark evidence

## Do this first

Use [benchmarks.json](benchmarks.json) for unrounded comparison times in seconds. Divide baseline time by candidate time. Identify the workload, versions, preset, worker counts and measurement count whenever quoting a ratio.

## v0.32.0 post-layout transients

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

## B01 four-conversion SAR ADC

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

## Release comparisons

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
