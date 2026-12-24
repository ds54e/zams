# Zams roadmap

<a id="v0150-b01-profiler-decision"></a>

Releases ship when their checks pass. Plans can change and carry no dates.
About 30% of capacity is reserved for fixes. Multi-rate acceleration is
not scheduled. Pre-1.0 CLI, schemas and runner protocols may evolve freely
to improve design clarity; no v1.0 freeze is scheduled yet.

## Release v0.20.0

[Large-scale LPTV analysis](../bench/m39.md) reaches 50,000 nodes.
[Two-tone RF](../bench/m40.md) adds QPHB and QPNOISE, with a stability
guard for driven HB and QPHB. [Event-driven Poincaré shooting](../bench/m41.md)
supports per-instance power and cycle energy. See the [release notes](../.github/release-notes/v0.20.0.md)
for the 16 corrections after v0.19.0.

## Release v0.21.0

Mixed-signal timing signoff (`M42`/`M43`), all 13 post-release corrections
from `v0.20.0` (`#847`–`#859`), and five release-wide numerical trust gates
(fail-closed `INCONCLUSIVE` reporting, independent stability and spectral
witnesses, interval-based limit checks, preflight backend capability gates,
and adversarial regression controls).

## Release v0.22.0

See the [release notes](../.github/release-notes/v0.22.0.md) for the CLI migration, study workflows and model interoperability.

## Release v0.23.0

[Oscillator analyses](oscillators.md) cover high-Q resonators, trim, phase noise, switched circuits and pulling.

## Release v0.24.0

See the [release notes](../.github/release-notes/v0.24.0.md) for co-simulation, Verilog-AMS events and transient step control.

## Release v0.26.0

See the [hybrid release notes](../.github/release-notes/v0.26.0.md) for the combined v0.25.0 and v0.26.0 features.

## Release v0.28.0

See the [hybrid release notes](../.github/release-notes/v0.28.0.md) for the combined v0.27.0, v0.27.1 and v0.28.0 features.

## Release v0.30.0

See the [hybrid release notes](../.github/release-notes/v0.30.0.md) for v0.29.0 variation and yield tools and v0.30.0 converter and noise analyses.

## Release v0.31.1

See the [release notes](../.github/release-notes/v0.31.1.md) for [PMIC studies and switching stability](pmic.md) and deterministic BSIM4 math.

## Release v0.32.0

See the [release notes](../.github/release-notes/v0.32.0.md) for waveform equivalence (`study equiv`), the [flight recorder](verification.md#numerical-flight-recorder), post-layout solver work and reliability corrections.

## Current release candidate v0.33.0

See the [release notes](../.github/release-notes/v0.33.0.md). Every library core that shipped with v0.32.0 now has a command.

- `zams sim --error-bars` grades transient measurements with numerical error bars.
- [`zams check si`](cli.md#check-signal-integrity-masks) grades measured signal-integrity intervals.
- `zams study center` steps a linearized centering plan, and [`zams study power-fsm`](limits.md#sampled-power-domains) replays sampled supply rails.
- [MAP v4](cosim-checks.md#map-v4) adds voltage snapshots and named supply rails to `zams cosim`.
- [Touchstone n-ports](netlists.md) fit up to 64 ports, and `zams sp step` writes their time responses.
- `zams rf --engine envlp` and `zams hb --envelope` report EVM, ACPR, AM/AM and AM/PM.

It also corrects delayed-wave accuracy in transient n-ports and bounds include and subcircuit fanout, named pipes and oversized inputs.

## v0.34.0 through v0.37.0 themes

- Extend the new commands: masks graded directly from fitted channels, centering driven by deck simulations, and isolation, hysteresis and four-state supplies in co-simulation.
- Further variation work includes statistical scope checks, 6T SRAM yield, discrete trim and scalar `from_test` chaining.
- Physical modeling includes SG13G2 RFIC/PA studies, spatial electro-thermal coupling and calibrated BTI/HCI aging.
- **Cross-domain signoff**: frozen-state transient `ac`/`stb` (`tran --actimes` and co-simulation snapshots), PVT sweeps for `study equiv`, and two-tier power-domain, brownout and reset verification (portable host monitor across all 5 backends, canary-gated SKY130 gate-level power pins and demand-gated `study faults`).
