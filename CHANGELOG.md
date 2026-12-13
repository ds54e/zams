# Changelog

## 0.4.0

The six Zams crates and the CLI ship as 0.4.0.

- **Open-PDK throughput and 3-way verification.** All 20 SG13G2 circuits (> 1.16×) and all 20 SKY130 circuits (≥ 1.30×, including `ring_vco` and `ldo`) now outperform `ngspice-47` KLU at 1 thread while preserving `≤ 0.0182 mV` peak voltage accuracy and `60/60` bit-exact `1T`/`20T` determinism (`0 ULP`). Added live 3-way comparison against `VACASK 0.3.4` (`41/41` passed, `0` skipped, `≤ 0.0308 mV` peak difference).
- **Reproducible multi-run benchmark sealing.** `zams-bench` now natively supports `--warmup` and `--repeats`, serializing per-run timings (`runs_ns`), median speedups, promotion gates, and tolerance disclosures directly into `docs/status.md`, `docs/status.json`, `docs/timings.json`, and `docs/status.sha256` with zero manual editing.
- **Linear solver soundness.** Hardened dense, sparse, star, and bordered factorizations with per-block two-sided MC64-equilibrated condition estimates, exhaustive rank-deficiency propagation, and accurate off-state MOSFET DC convergence.
- **Parser, Verilog-AMS, measurements, and co-simulation.** Resolved over a hundred reported edge cases across SPICE/Spectre netlist parsing, combined independent sources, `.meas` discontinuity handling, harmonic balance noise/load-pull, Verilog-AMS elaboration and connectmodule parameter typing, and multi-island co-simulation.
- **Branding.** Unified human-facing documentation, benchmark reports, GitHub Action metadata, and release titles to `Zams` while keeping CLI commands, crate names, JSON keys, and binary headers lowercase `zams`.

## 0.3.0

The six Zams crates and the CLI shipped as 0.3.0.

- **Circuit analysis.** Added `zams pz` pole-zero extraction, `hbmatch` harmonic mismatch projection, periodic and transient flicker noise, and conditional Spectre model selection.
- **Compact models.** Added `zams pdk install` and `zams pdk doctor` for SG13G2 and SKY130, migrating SKY130 BSIM4 4.8.3 to pure ECL-2.0 Berkeley sources with zero non-commercial dependencies.
- **Automation and compatibility.** Standardized `schema_version: 1` across CLI JSON outputs and added `v0.2.0` compatibility replay tests.
- **Accuracy and performance.** Added the 60-circuit unmodified Open-PDK certification corpus and SHA-256-sealed `zams-bench` public benchmark runner.
- **Distribution.** Added automated Linux `x86_64` and `aarch64` release packaging (`SHA256SUMS`), `setup-zams` GitHub Action, REUSE licensing metadata, and trust documentation.

## 0.2.0

The six Zams crates and the CLI shipped as 0.2.0. The standalone Icarus solver bridge stayed at 0.1.0 and used the 0.2.0 solver. See the [release scope](README.md#release-scope) for maturity levels.

- **RF and periodic analysis.** Added two-tone and autonomous harmonic balance, two-tone PAC and PXF, phase noise and jitter readouts, load-pull and large-signal scattering sweeps, and modulated carrier envelopes with adaptive stepping.
- **Models and networks.** Added lossy modal transmission lines, typed Verilog-A Laplace filters, transient white noise, and solver APIs for flicker noise and finite pole-zero extraction.
- **Variation.** Added correlated corner sweeps and Monte Carlo for transient, AC, stability and co-simulation runs. Added DC, AC, transient and stability mismatch projections, including paired AC outputs.
- **Mixed-signal simulation.** Added event-driven exchange, adaptive sampling, save and restore, independent analog islands, bidirectional pads, supply domains, real-number ports and EEnet arrays. Added rail-relative and floating drivers, VPI synchronization down to 1 fs, VCD export and live and offline FST export.
- **Measurements.** Added ADC spectra and energy metrics, clock jitter, power rail measurements and setup and hold checks.

See the [analysis examples](crates/zams-cli/examples/spice-front.md) and the [co-simulation guide](crates/zams-cli/examples/cosim.md) for inputs, commands and limits.
