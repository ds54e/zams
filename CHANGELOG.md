# Changelog

## 0.2.0

The six zams crates and the CLI report 0.2.0. The standalone Icarus solver bridge stays at 0.1.0 and uses the 0.2.0 solver. See the [release scope](README.md#release-scope) for stable-candidate and experimental workflows.

**Zero-feature-after-RC rule.** Once a release candidate freezes the feature set, only fixes, verification, documentation and packaging changes belong in the GA release. New features wait for the next release. This freeze changes no simulation algorithms.

### Cycles #12–#25

| Cycle | Highlights |
| --- | --- |
| #12 | Added two-tone harmonic balance, lossy modal transmission lines and event-driven co-simulation. |
| #13 | Added autonomous harmonic balance for oscillators, phase-noise and jitter readouts, and correlated corner sweeps. |
| #14 | Added two-tone PAC and PXF, RF load-pull sweeps and typed Verilog-A Laplace filters. |
| #15 | Added bidirectional pads, supply domains, real-number ports and VCD export. |
| #16 | Added co-simulation save and restore, large-signal S-parameters and modulated carrier envelopes. |
| #17 | Made adaptive waveform sampling the co-simulation default and added 100 fs and 10 fs exchange ticks. |
| #18 | Extended Monte Carlo to transient, AC and stability analyses. Added transient white noise and adaptive envelope stepping. |
| #19 | Added independent analog islands with separate time steps and shared digital exchanges. |
| #20 | Added co-simulation Monte Carlo, rail-relative Norton drivers and real-number electrical connections. |
| #21 | Added ADC spectra, clock jitter measurements, floating drivers and co-simulation corner sweeps. |
| #22 | Added DC mismatch projections, power rail measurements and harmonic-balance scattering sweeps. |
| #23 | Added AC mismatch projections, setup and hold checks, ADC energy metrics and Verilog-AMS models on named islands. |
| #24 | Added sampled and event-driven VPI synchronization, 1 fs ticks, offline FST export and transient and stability mismatch projections. |
| #25 | Added live FST export, EEnet arrays and paired AC mismatch readouts. The solver gained flicker-noise models and finite pole-zero extraction. |

See the [analysis examples](crates/zams-cli/examples/spice-front.md) and the [co-simulation guide](crates/zams-cli/examples/cosim.md) for inputs, commands and limits.

### Release checks

Run `./scripts/check_release.sh` with a populated Cargo cache and the pinned OSDI bundle. Public CI also runs the KT-5b Icarus scheduler checks and exercises the release binary on the Floquet ring, three-bit SAR and 1 fs clock-recovery fixtures. The clock-recovery check compares live and offline FST recordings.
