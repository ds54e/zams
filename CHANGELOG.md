# Changelog

## [0.4.3] - 2026-12-15

### Added
- **OSDI 0.5 Compatibility Loader**: Added fail-closed OSDI 0.5 descriptor loading (360B/368B/400B byte-strided traversal), official 352B OSDI 0.4 descriptor support, and `MODULEFLAG_ABSTIME` purity enforcement in `zams-osdi`.
- **SPICE and PDK Compatibility**: Added `.options maxord=1|2`, `.option savecurrents`, SPICE3 Level-3 geometric diode parameters (`js`, `jsw`, `cj`, `cjsw`, `mj`, `mjsw`, `pb`, `php`, `tlev`, `tlevc`), bare quoted `include "..."` in SPICE libraries, and zero-valued/shorted parasitic capacitor handling (`c == 0.0`, `p == n`).
- **Verilog-AMS**: Added built-in `thermal` discipline, named `branch` preservation in OpenVAF `.va` emission, and hardened `generate for` / `slew()` / analog-event diagnostics.

### Performance
- **Front-End & Solver Acceleration**: Added subcircuit `.include` caching, post-evaluation model-card deduplication, shared immutable binned-model storage, sparse LU cross-stage pivot reuse, BTF-block AMD ordering, counting-sort CSC assembly, and zero-allocation DC/transient/AC scratch reuse preserving exact `{1, 20}`-thread bit-identical (`0 ULP`) determinism.

### Fixed
- **Correctness & Robustness**: Fixed transient `UIC` charge conservation across capacitive dividers, nonlinear/OSDI capacitors, series `0 V` ammeters, and ungrounded supernodes; scoped `.func` expansion under `.if`/`.else`/`.subckt`/`.alter`/`.step`; fixed STB mismatch resistance sensitivity scaling and RFC 8259 JSON serialization for non-finite sensitivity nominals.

## [0.4.2] - 2026-12-14

### Performance
- **Open-PDK Transient Acceleration**: Added compact serial LU elimination for small blocks, direct transient delta stamping, and mapped OSDI state swaps in `zams-solve`, reducing SKY130 `ring_vco` transient runtime to 213.2 ms while preserving bit-identical 1T == 20T (0 ULP) determinism.

### Fixed
- **Solver & Device Accuracy**: Resolved 35 verified issues across BJT and current-source `m=` multiplier scaling, `.options gmin` handling on intrinsic junctions and switches (including `.options gmin=0` fallback), Spectre `mos1` body-bias gate charge and AC drain sensitivity, `WeakTie` residual-coupling and quiescent island checks, `hb --pnoise` ideal multiplier pruning, and cosim D2A release-ramp LTE control.
- **CLI, Spectre, SPICE & Verilog-AMS Front-End**: Hardened `stb` high-Q and gm-C phase-margin refinement, `.four` with `.ic`, SPEF private `*D_NET` and exact RC reduction, `pdk install`/`doctor` receipt verification, Spectre structural `if` and Monte Carlo branch-specific statistics rebinding, `dcmatch` swept current-source multiplier sensitivity, explicit `pacmag` scaling, nested tied conditional behavioral derivatives, and flat Verilog-AMS `ground` handling.

## Unreleased

### v0.3.0 (draft)

The workspace and CLI still report 0.2.0. These highlights describe the release in preparation.

- **Circuit analysis.** Use `zams pz` to extract poles and zeros and `hbmatch` to estimate the spread of a selected harmonic. Periodic and transient noise analyses can include flicker noise. Spectre input supports conditional model selection.
- **Compact models.** Install SG13G2 and SKY130 from a trusted local bundle with `zams pdk install`. Check the installation with `zams pdk doctor`. SKY130 uses Berkeley BSIM4 4.8.3 with an offline build from pinned ECL-2.0 sources.
- **Automation and compatibility.** CLI JSON reports carry `schema_version` 1. [Compatibility tests](crates/zams-cli/tests/compat_v020.rs) replay earlier analysis outputs and the three-bit SAR with both legacy and versioned pin maps.
- **Accuracy and performance.** The [public benchmark](docs/status.md) covers 60 open-PDK circuits, checks repeatability at 1 and 20 threads and compares five mismatch projections with seeded Monte Carlo. Run `./scripts/zams-bench.sh --verify` to check the published files offline.
- **Distribution.** The [release workflow](.github/workflows/release.yml) packages the Linux x86_64 and aarch64 CLI with `SHA256SUMS`. The [setup-zams action](.github/actions/setup-zams/action.yml) verifies the requested release before installation.

**Release freeze.** Once the first release candidate freezes the feature set, only fixes, verification, documentation and packaging changes belong in the final release. New features wait for the next release.

## 0.2.0

The six Zams crates and the CLI shipped as 0.2.0. The standalone Icarus solver bridge stayed at 0.1.0 and used the 0.2.0 solver. See the [release scope](README.md#release-scope) for maturity levels.

- **RF and periodic analysis.** Added two-tone and autonomous harmonic balance, two-tone PAC and PXF, phase noise and jitter readouts, load-pull and large-signal scattering sweeps, and modulated carrier envelopes with adaptive stepping.
- **Models and networks.** Added lossy modal transmission lines, typed Verilog-A Laplace filters, transient white noise, and solver APIs for flicker noise and finite pole-zero extraction.
- **Variation.** Added correlated corner sweeps and Monte Carlo for transient, AC, stability and co-simulation runs. Added DC, AC, transient and stability mismatch projections, including paired AC outputs.
- **Mixed-signal simulation.** Added event-driven exchange, adaptive sampling, save and restore, independent analog islands, bidirectional pads, supply domains, real-number ports and EEnet arrays. Added rail-relative and floating drivers, VPI synchronization down to 1 fs, VCD export and live and offline FST export.
- **Measurements.** Added ADC spectra and energy metrics, clock jitter, power rail measurements and setup and hold checks.

See the [analysis examples](crates/zams-cli/examples/spice-front.md) and the [co-simulation guide](crates/zams-cli/examples/cosim.md) for inputs, commands and limits.
