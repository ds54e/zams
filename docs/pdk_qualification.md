# Open-PDK qualification

## Installed models

With a trusted archive and its published SHA-256 digest, run
`zams pdk install --from-archive "$archive" --sha256 "$digest"`, then
`zams pdk doctor`. The installer, doctor and simulation use `ZamsPaths`
and `ModelStore` to select the same engines. With default path settings,
each run reads the `current` pointer under `$XDG_DATA_HOME/zams/osdi` (default
`$HOME/.local/share/zams/osdi`) and keeps that generation for the run.
Repeating the install repairs an empty or invalid pointer.

The default PDK cache is `$XDG_CACHE_HOME/zams/osdi/pdk`. Relative XDG
homes fall back to `$HOME/.local/share`, `$HOME/.cache` and `$HOME/.config`
for data, cache and configuration respectively. Explicit `ZAMS_OSDI_DIR`,
`ZAMS_CACHE_DIR` and `ZAMS_OPENVAF_BIN` overrides must be absolute.

A model archive supplies engines. Foundry model cards and the inputs for
live qualification are separate. Packaging and certification check that
`bsim4_ecl.osdi` exports `ZAMS_OSDI_EVAL_BATCH_V1` for batched MX evaluation.
Rebuild stale libraries before packaging.

## Foundry primitive results

The [`v012_pdk_matrix` test](../crates/zams-cli/tests/v012_pdk_matrix.rs)
passed **450/450** cases against pinned `ngspice-47` references with **zero
skips**. Each PDK uses ten benches at 15 PVT points. These combine five
process corners (`tt`, `ss`, `ff`, `sf`, `fs`) with three temperatures
(−40, 27 and 125 °C) at one supply voltage per kit. GF180MCU uses its
native binned 3.3 V MOS models.

| PDK | Supply | Passed | Max DC relative error | Max AC magnitude error | Max AC phase error |
| --- | ---: | ---: | ---: | ---: | ---: |
| SKY130 | 1.8 V | 150/150 | 0.000261% | 0.00000733 dB | 0.000000580 deg |
| GF180MCU | 3.3 V | 150/150 | 0.0463% | 0.000409 dB | 0.0000445 deg |
| IHP SG13G2 | 1.2 V | 150/150 | 1.05e-10% | 6.61e-12 dB | 9.43e-9 deg |

DC percentages cover drain current, transconductance, output conductance
and mirror current. The harness checks voltages and derived quantities
such as gain and propagation delay separately. Zams produced byte-identical
CSV output at 1T and 4T (`0 ULP`) in every case.

For a full replay, set `ZAMS_TIER3_DIR` to the root containing `pdks/`
and `ZAMS_OSDI_DIR` to the bundle containing `osdi/bsim4_ecl.osdi` and
`osdi/psp103.osdi`. Use the input hashes in the
[pinned references](../crates/zams-cli/tests/v012_pdk_matrix/goldens.json).
Run from the repository root with a populated Cargo cache.

```sh
python3 scripts/pdk_diff.py --verify
```

This [verification script](../scripts/pdk_diff.py) requires all model
inputs. The ordinary offline Cargo test checks reference integrity and
can skip the live comparison when bundles are missing. Running the script
without `--verify` regenerates the references.

The [`silicon_corpus` circuit tests](../crates/zams-cli/tests/silicon_corpus/README.md)
provide separate design coverage. The [v0.12.0 gate](roadmap.md) adds
270/270 public design cases with zero skips to the primitive requirement.
These comparisons measure simulator agreement, with no physical silicon
validation or foundry sign-off.

## Run the offline built-in-device smoke pack

The 18 decks in `tests/pdk_qual/` exercise the CLI and regression workflow
offline. They use built-in devices only and provide no foundry PDK coverage.

Run the [Tier-A manifest](../tests/pdk_qual/tier_a_manifest.json) from the repository
root with the current `zams` binary on `PATH`, or use the Cargo test to build
and run that binary. Neither path requires a PDK, OSDI library or ngspice.

```sh
zams check --manifest tests/pdk_qual/tier_a_manifest.json \
  --determinism-threads 1,4 --json
cargo test --offline --locked -p zams-cli --test pdk_qual_manifest
```

On success the JSON v1 summary has `"passed": true`, `"total": 18`,
`"failed": 0` and 18 `PASS` entries in `cases`.
Each case has two independent checks.

- **Voltage accuracy.** The first run must match the [golden CSV](../tests/pdk_qual/golden)
  within **1 µV** at every saved voltage sample. Probe names select columns.
  Sweep coordinates must match exactly, and `time_s` allows only timestamp
  roundoff. No interpolation occurs. The largest difference is `max_abs_error`.
- **Repeatability (0 ULP).** The SHA-256 of the complete CSV must be identical at
  one and four threads. The report gives the first digest in `csv_sha256`
  and the comparison in `determinism_0_ulp`. This checks the same binary
  and platform across worker counts. It makes no cross-platform guarantee.

A tolerance or digest mismatch gives `FAIL`. A simulation error or incompatible
reference grid gives `INCONCLUSIVE`. Both increment `failed` and produce
exit code 1. A null measurement means that gate was unavailable or omitted.
Invalid manifest inputs can stop the command before it writes a report.
Keep stderr for diagnostics.

## Smoke pack circuit coverage

The [decks](../tests/pdk_qual/decks) use the `cx` preset. The differential pair
and RLC tank use Spectre syntax. The other 16 use SPICE.

| Case | Observable behavior |
| --- | --- |
| `cmos_inverter` | Finite-slew input and loaded output on both transitions |
| `ring_oscillator` | Two phases of a three-stage ring after a single startup pulse |
| `differential_pair` | Complementary drain voltages as a fixed tail current steers between branches |
| `mirror_ota` | Mirror bias and output slew of a five-transistor OTA |
| `diode_reference` | Diode drops at an 8:1 density ratio and filtered bandgap-style sum at 0, 27 and 70 °C |
| `charge_pump` | Flying node and reservoir voltage during clocked voltage doubling |
| `switched_cap` | Sample and hold voltages during nonoverlapping sampling and charge sharing |
| `rlc_tank` | Damped parallel resonance after a current pulse |
| `coupled_inductor` | Primary and secondary voltages at coupling coefficient 0.85 |
| `adc_comparator` | Rising and falling decisions around a 0.9 V threshold |
| `rc_ladder` | Near and far taps for 0.5, 1 and 2 pF loads |
| `noise_filter` | Single-pole response with seeded transient noise, plus AC and noise sweeps |
| `pll_charge_pump` | Control ripple and stored voltage in a second-order loop filter driven by unequal UP and DOWN pulses |
| `sar_cdac` | Three-bit CDAC trials at 0.8, 1.2 and 1.0 V give clocked decisions of 1, 0 and 1 for a 1.1 V input |
| `ldo_load_step` | PMOS gate drive and regulated output as the load steps from 0.5 to 4.5 mA and back |
| `sample_hold` | Acquisition through a switch with a 1 ns RC time constant and droop while the input changes |
| `colpitts_startup` | Growing oscillation at the LC tank and capacitive divider tap after a single startup pulse |
| `differential_cascode` | Cascode bias and complementary drain voltages as the mirror reference steps from 50 to 75 µA |

The v1 smoke manifest runs transients only. [Manifest v2](../crates/zams-cli/tests/v012_check_v2.rs)
also supports DC, AC and noise, optional grid interpolation and `.meas`
bounds for transient, DC and AC analyses.
The [smoke integration test](../crates/zams-cli/tests/pdk_qual_manifest.rs)
also checks five frequencies from 10 kHz to 1 MHz against the RC gain
`|H| = 1 / sqrt(1 + (2πfRC)²)` and output noise density `4kTR |H|²`
in V²/Hz at 300.15 K. Inspect these sweeps directly with

```sh
zams ac --netlist tests/pdk_qual/decks/noise_filter.sp --probe 'v(out)'
zams noise --netlist tests/pdk_qual/decks/noise_filter.sp --probe 'v(out)'
```

## Review a reference change

The 1,306 data rows are regression baselines from one-thread `zams sim` runs.
Paths in the manifest are relative to its directory. Generate a candidate
outside the golden directory with the case's exact preset and probe order.
For example, to cross-check the inverter against ngspice-47 as well, run

```sh
zams sim --netlist tests/pdk_qual/decks/cmos_inverter.sp \
  --preset cx --threads 1 --probe 'v(in),v(out)' \
  --verify-ngspice --atol 0.002 --rtol 0 > candidate.csv
diff -u tests/pdk_qual/golden/cmos_inverter.csv candidate.csv
```

The 2 mV limit applies to the independent simulator comparison. The emitted
CSV still contains Zams samples. During preparation, this comparison covered
all 15 deterministic SPICE decks. The two Spectre cases used equivalent
SPICE circuits for that check. The noise case uses a fixed seed of 1234
for replay and the analytic spectral check above. Review stimulus, settling,
oscillation and sweep coordinates before replacing any baseline. Record the
reason for a change and rerun both thread counts.

## Check a design with external process models

For your own designs, pin the model cards, native libraries and design
revisions separately. See [model limits](limits.md) for the scope of
the published comparisons.

### Install and inspect the models

Use trusted offline inputs. OSDI libraries execute native code. Set
`ZAMS_OSDI_DIR` to the bundle containing the engines and SKY130 and SG13G2
cards. Set `GF180_CARDS` to the GF180MCU model tree. Prebuilt libraries
require a matching `pdk_manifest.json` or `.osdi.sha256` sidecar. Use a
cache outside the checkout (`ZAMS_CACHE_DIR`).

```sh
bsim=$(zams pdk install bsim4-ecl --from "$ZAMS_OSDI_DIR")
zams pdk install sky130 --from "$ZAMS_OSDI_DIR"
zams pdk install gf180mcu --from "$GF180_CARDS"
psp=$(zams pdk install sg13g2 --from "$ZAMS_OSDI_DIR")
zams pdk doctor --format json
zams pdk inspect --osdi "$bsim" --osdi "$psp" --format json
```

Check each kit's `installed`, `library`, `path` and `sha256` fields in the
doctor output. An engine alone does not supply the model cards. Confirm
that the index contains each requested section before scheduling a run.

| Process | Typical section for a SPICE testbench | Card index | OSDI engine |
| --- | --- | --- | --- |
| SKY130 | `.lib sky130 tt` | `models/sky130.lib.spice` | `bsim4_ecl.osdi` |
| GF180MCU | `.lib gf180mcu typical` | `sm141064.ngspice` | `bsim4_ecl.osdi` |
| IHP SG13G2 | `.lib sg13g2 mos_tt` | `cornerMOSlv.lib` | `psp103.osdi` |

The staged SKY130 index covers the 1.8 V NFET and PFET families. Check
the device terminal order, geometry units, supply and temperature for each
kit. Preserve the original public design and its include tree.

### Run a process manifest

1. Freeze the design revision, PDK revision, engine digests, simulator
   versions, PVT mappings, probes, print grid and absolute voltage
   limits before collecting results. Use the actual section names in each
   kit. Record unsupported devices and missing corners explicitly.
2. Obtain independent ngspice-47 samples on the agreed grid. Export one
   CSV per case with any sweep axes first, then `time_s` and the named
   voltage probes. Match the first print time and final sample. Keep the
   raw reference data and extraction settings.
3. Create a JSON v1 manifest per kit using the offline manifest as a
   template. Give each design and corner a unique name, with its own
   `netlist`, `probe`, `preset`, `golden_csv` and `max_abs_v`. For example,
   with the manifests under `$QUAL`, run

```sh
zams check --manifest "$QUAL/sky130.json" --osdi "$bsim" --determinism-threads 1,4 --json
zams check --manifest "$QUAL/gf180mcu.json" --osdi "$bsim" --determinism-threads 1,4 --json
zams check --manifest "$QUAL/sg13g2.json" --osdi "$psp" --determinism-threads 1,4 --json
```

Explicit `--osdi` paths apply to every case in that invocation. Archive the
reports, diagnostics and input hashes together. Report missing evidence as
inconclusive and investigate any failed gate before claiming process coverage.
