# Changelog

## [0.4.3] - 2026-12-15

### Added
- **OSDI 0.5 Compatibility Loader**: Added fail-closed OSDI 0.5 descriptor loading (360B/368B/400B byte-strided traversal), official 352B OSDI 0.4 descriptor support, and `MODULEFLAG_ABSTIME` purity enforcement in `zams-osdi`.
- **SPICE and PDK Compatibility**: Added `.options maxord=1|2`, `.option savecurrents`, SPICE3 Level-3 geometric diode parameters (`js`, `jsw`, `cj`, `cjsw`, `mj`, `mjsw`, `pb`, `php`, `tlev`, `tlevc`), bare quoted `include "..."` in SPICE libraries, and zero-valued/shorted parasitic capacitor handling (`c == 0.0`, `p == n`).
- **Verilog-AMS**: Added built-in `thermal` discipline, named `branch` preservation in OpenVAF `.va` emission, and hardened `generate for` / `slew()` / analog-event diagnostics.

### Performance
- **Front-End & Solver Acceleration**: Added subcircuit `.include` caching, post-evaluation model-card deduplication, shared immutable binned-model storage, sparse LU cross-stage pivot reuse, BTF-block AMD ordering, counting-sort CSC assembly, and zero-allocation DC/transient/AC scratch reuse preserving exact `{1, 20}`-thread bit-identical (`0 ULP`) determinism.

### Fixed
- **Correctness & Robustness**: Fixed transient `UIC` charge conservation in `zams-solve` across capacitive dividers, nonlinear/OSDI capacitors, series `0 V` ammeters, and ungrounded supernodes (the `v0.4.3` CLI still requires DC initialization; CLI `.tran ... UIC` wire-up is scheduled for `v0.4.4`); scoped `.func` expansion under `.if`/`.else`/`.subckt`/`.alter`/`.step`; fixed STB mismatch resistance sensitivity scaling, RFC 8259 JSON serialization for non-finite sensitivity nominals, probe-name unit normalization (`V(3V)` / `V (3V)`), and `TrialCircuit` current-source multiplier scaling on Monte Carlo DC sweeps.

## [0.4.2] - 2026-12-14

### Performance
- **Open-PDK Transient Acceleration**: Added compact serial LU elimination for small blocks, direct transient delta stamping, and mapped OSDI state swaps in `zams-solve`, reducing SKY130 `ring_vco` transient runtime to 213.2 ms in standalone benchmark runs (`crates/zams-solve/benches/ring_vco.md`; compare the sealed `v0.4.0` `docs/timings.json` 241.8 ms baseline) while preserving bit-identical `1T == 20T` (`0 ULP`) determinism.

### Fixed
- **Solver & Device Accuracy**: Resolved 35 verified issues across BJT and current-source `m=` multiplier scaling, `.options gmin` handling on intrinsic junctions and switches (including `.options gmin=0` fallback), Spectre `mos1` body-bias gate charge and AC drain sensitivity, `WeakTie` residual-coupling and quiescent island checks, `hb --pnoise` ideal multiplier pruning, and cosim D2A release-ramp LTE control.
- **CLI, Spectre, SPICE & Verilog-AMS Front-End**: Hardened `stb` high-Q and gm-C phase-margin refinement, `.four` with `.ic`, SPEF private `*D_NET` and exact RC reduction, `pdk install`/`doctor` receipt verification, Spectre structural `if` and Monte Carlo branch-specific statistics rebinding, `dcmatch` swept current-source multiplier sensitivity, explicit `pacmag` scaling, nested tied conditional behavioral derivatives, and flat Verilog-AMS `ground` handling.

## [0.4.1] - 2026-12-14

### Fixed
- **Solver accuracy & linear algebra**: Hardened dense, sparse, and Schur/grounded-block rank verification; stabilized passive n-port transient discretization; improved floating-capacitor compensated KCL summation, startup LTE control, Q-table knee landing, Floquet Arnoldi breakdown restarts, QPHB DC-blocking invariance, and adjoint startup derivatives.
- **Transient, device & periodic fidelity**: Fixed built-in MOS1/BJT/diode temperature and channel-length modulation edge cases, `.ic` post-release interpolation, transmission-line (W/LTRA/T-line) transient parity, and `.options abstol` DC convergence.
- **CLI, SPICE/Spectre & Verilog-AMS**: Added full `.dc list` (uniform and reversing) sweep and `.meas` support, isolated `.step` source vs `.param` namespaces under deferred `.if`/`.include`, fixed IEEE 1481 SPEF `*DIVIDER` and dotted-pin extraction, hardened high-Q LTI phase unwrapping, fixed public Icarus `forall` post-transient check validation, improved Verilog-AMS `connectrules`/`connectmodule` elaboration, and unified human-facing `Zams` branding.
- **Test & release pipeline**: Added `[profile.dev]` `opt-level = 1`, parallelized `autonomous_pss` and `pdk_certification`, and split Public CI into parallel `lint`, `test`, and `release` jobs.

## [0.4.0] - 2026-12-13

The six Zams crates and the CLI shipped as `0.4.0`.

- **Open-PDK throughput and 3-way verification.** All 20 SG13G2 circuits (`> 1.16×`) and all 20 SKY130 circuits (`≥ 1.30×`, including `ring_vco` and `ldo`) outperformed `ngspice-47` KLU at 1 thread while preserving `≤ 0.0183 mV` peak voltage accuracy and `60/60` bit-exact `1T`/`20T` determinism (`0 ULP`). Added live 3-way comparison against `VACASK 0.3.4` (`41/41` passed, `0` skipped, `≤ 0.0309 mV` peak difference).
- **Reproducible multi-run benchmark sealing.** `zams-bench` natively supports `--warmup` and `--repeats`, serializing per-run timings (`runs_ns`), median speedups, promotion gates, and tolerance disclosures directly into `docs/status.md`, `docs/status.json`, `docs/timings.json`, and `docs/status.sha256` with zero manual editing.
- **Linear solver soundness.** Hardened dense, sparse, star, and bordered factorizations with per-block two-sided MC64-equilibrated condition estimates, exhaustive rank-deficiency propagation, and accurate off-state MOSFET DC convergence.
- **Parser, Verilog-AMS, measurements, and co-simulation.** Resolved over a hundred reported edge cases across SPICE/Spectre netlist parsing, combined independent sources, `.meas` discontinuity handling, harmonic balance noise/load-pull, Verilog-AMS elaboration and connectmodule parameter typing, and multi-island co-simulation.
- **Branding.** Unified human-facing documentation, benchmark reports, GitHub Action metadata, and release titles to `Zams` while keeping CLI commands, crate names, JSON keys, and binary headers lowercase `zams`.

## [0.3.0] - 2026-12-12

The six Zams crates and the CLI shipped as `0.3.0`.

- **Circuit analysis.** Added `zams pz` pole-zero extraction, `hbmatch` harmonic mismatch projection, periodic and transient flicker noise, and conditional Spectre model selection.
- **Compact models.** Added `zams pdk install` and `zams pdk doctor` for SG13G2 and SKY130, migrating SKY130 BSIM4 4.8.3 to pure ECL-2.0 Berkeley sources with zero non-commercial dependencies.
- **Automation and compatibility.** Standardized `schema_version: 1` across CLI JSON outputs and added `v0.2.0` compatibility replay tests.
- **Accuracy and performance.** Added the 60-circuit unmodified Open-PDK certification corpus and SHA-256-sealed `zams-bench` public benchmark runner.
- **Distribution.** Added automated Linux `x86_64` and `aarch64` release packaging (`SHA256SUMS`), `setup-zams` GitHub Action, REUSE licensing metadata, and trust documentation.

## [0.2.0] - 2026-12-11

The six Zams crates and the CLI shipped as `0.2.0`. The standalone Icarus solver bridge stayed at `0.1.0` and used the `0.2.0` solver. See the [release scope](README.md#release-scope) for maturity levels.

- **RF and periodic analysis.** Added two-tone and autonomous harmonic balance, two-tone PAC and PXF, phase noise and jitter readouts, load-pull and large-signal scattering sweeps, and modulated carrier envelopes with adaptive stepping.
- **Models and networks.** Added lossy modal transmission lines, typed Verilog-A Laplace filters, transient white noise, and solver APIs for flicker noise and finite pole-zero extraction.
- **Variation.** Added correlated corner sweeps and Monte Carlo for transient, AC, stability and co-simulation runs. Added DC, AC, transient and stability mismatch projections, including paired AC outputs.
- **Mixed-signal simulation.** Added event-driven exchange, adaptive sampling, save and restore, independent analog islands, bidirectional pads, supply domains, real-number ports and EEnet arrays. Added rail-relative and floating drivers, VPI synchronization down to 1 fs, VCD export and live and offline FST export.
- **Measurements.** Added ADC spectra and energy metrics, clock jitter, power rail measurements and setup and hold checks.

See the [analysis examples](crates/zams-cli/examples/spice-front.md) and the [co-simulation guide](crates/zams-cli/examples/cosim.md) for inputs, commands and limits.
