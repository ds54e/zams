# Changelog

## 0.3.0 (2026-12-13)

All six zams crates and the CLI ship as 0.3.0.

- **Circuit analysis.** Use `zams pz` to extract poles and zeros and `hbmatch` to estimate the spread of a selected harmonic. Periodic and transient noise analyses can include flicker noise. Spectre input supports conditional model selection.
- **Compact models.** Install SG13G2 and SKY130 from a trusted local bundle with `zams pdk install`. Check the installation with `zams pdk doctor`. SKY130 uses Berkeley BSIM4 4.8.3 with an offline build from pinned ECL-2.0 sources.
- **Automation and compatibility.** CLI JSON reports carry `schema_version` 1. [Compatibility tests](crates/zams-cli/tests/compat_v020.rs) replay earlier analysis outputs and the three-bit SAR with both legacy and versioned pin maps.
- **Accuracy and performance.** The [public benchmark](docs/status.md) covers 60 open-PDK circuits, checks repeatability at 1 and 20 threads and compares five mismatch projections with seeded Monte Carlo. Run `./scripts/zams-bench.sh --verify` to check the published files offline.
- **Distribution.** The [release workflow](.github/workflows/release.yml) packages the Linux x86_64 and aarch64 CLI with `SHA256SUMS`. The [setup-zams action](.github/actions/setup-zams/action.yml) verifies the requested release before installation.

**Release freeze.** Once the first release candidate freezes the feature set, only fixes, verification, documentation and packaging changes belong in the final release. New features wait for the next release.

## 0.2.0

The six zams crates and the CLI shipped as 0.2.0. The standalone Icarus solver bridge stayed at 0.1.0 and used the 0.2.0 solver. See the [release scope](README.md#release-scope) for maturity levels.

- **RF and periodic analysis.** Added two-tone and autonomous harmonic balance, two-tone PAC and PXF, phase noise and jitter readouts, load-pull and large-signal scattering sweeps, and modulated carrier envelopes with adaptive stepping.
- **Models and networks.** Added lossy modal transmission lines, typed Verilog-A Laplace filters, transient white noise, and solver APIs for flicker noise and finite pole-zero extraction.
- **Variation.** Added correlated corner sweeps and Monte Carlo for transient, AC, stability and co-simulation runs. Added DC, AC, transient and stability mismatch projections, including paired AC outputs.
- **Mixed-signal simulation.** Added event-driven exchange, adaptive sampling, save and restore, independent analog islands, bidirectional pads, supply domains, real-number ports and EEnet arrays. Added rail-relative and floating drivers, VPI synchronization down to 1 fs, VCD export and live and offline FST export.
- **Measurements.** Added ADC spectra and energy metrics, clock jitter, power rail measurements and setup and hold checks.

See the [analysis examples](crates/zams-cli/examples/spice-front.md) and the [co-simulation guide](crates/zams-cli/examples/cosim.md) for inputs, commands and limits.
