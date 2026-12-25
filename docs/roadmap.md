# Zams roadmap

<a id="v0150-b01-profiler-decision"></a>

Releases ship when their checks pass. Plans can change and carry no dates.
About 30% of capacity is reserved for fixes. Uncertified general multi-rate
integration is not scheduled. `--preset ax` remains strictly monolithic and
True-SPICE certified. Only `mx` and `vx` are candidates for the [multi-rate,
FastSPICE, dormancy and parallel time window evaluations](#under-evaluation).
Pre-1.0 CLI, schemas and runner protocols may evolve freely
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

## Release v0.33.0

See the [release notes](../.github/release-notes/v0.33.0.md). Every library core that shipped with v0.32.0 now has a command.

- `zams sim --error-bars` grades transient measurements with numerical error bars.
- [`zams check si`](cli.md#check-signal-integrity-masks) grades measured signal-integrity intervals.
- `zams study center` steps a linearized centering plan, and [`zams study power-fsm`](limits.md#sampled-power-domains) replays sampled supply rails.
- [MAP v4](cosim-checks.md#map-v4) adds voltage snapshots and named supply rails to `zams cosim`.
- [Touchstone n-ports](netlists.md) fit up to 64 ports, and `zams sp step` writes their time responses.
- `zams rf --engine envlp` and `zams hb --envelope` report EVM, ACPR, AM/AM and AM/PM.

It also corrects delayed-wave accuracy in transient n-ports and bounds include and subcircuit fanout, named pipes and oversized inputs.

## Release v0.34.0

See the [release notes](../.github/release-notes/v0.34.0.md) and [equal-thread SAR ADC measurements](benchmarks.md#v0340-sky130-11-bit-sar-adc).

- `zams check si` grades masks directly from fitted Touchstone channels.
- `zams study equiv --pvt` compares waveforms across process, voltage and temperature corners.
- Scalar `from_test` parameters chain the tests of a study manifest.
- `zams check scope` checks the scope of process and mismatch draws.
- `zams study trim` searches discrete trim codes at each corner.
- `zams study sram` measures 6T hold, read and write margins with Monte Carlo yield.
- `zams study faults` injects analog faults and reports diagnostic coverage.
- Aging accepts multi-zone thermal networks for spatial electro-thermal coupling.
- `zams sim --actimes` runs AC sweeps at settled transient states with a KCL-scaled current roundoff floor.
- Aging adds calibrated BTI recovery and lucky-electron HCI models.
- Trim, SRAM, fault studies and AC snapshots enforce deck `.assert` and `.biaschk` checks.
- PassiveSchur reuses cached interior coefficients and factors for up to two
  steps of compensated FP64 iterative refinement. A recovered solve keeps
  reduced Newton active. If a frozen endpoint fails to expand, the solver
  restores the previous iterate and retries with a fresh tangent. The profile
  reports recoveries and the first failure that disables reduced Newton.
  `RESIDUAL_TAU = 256 * eps` and `REDUCED_FAILURE_LIMIT = 2` stay unchanged.

## Release v0.35.0

The [equal-thread SAR ADC measurements](benchmarks.md#v0350-sky130-11-bit-sar-adc)
compare Full-RC and C-only transients with ngspice-47 on AWS EC2 `c8a.2xlarge`.
Both `ax` and `mx` matched all sampled ADC codes. The guide reports edge errors
and waveform RMSE separately for each preset.

- OSDI uses the available workers for large device banks and retains valid tangents across rollback.
- Passive Schur blocks compile in parallel. The solver reduces work in refinement, sparse LU, rail-less LDL, charge accumulation and time-step control.
- The [release notes](../.github/release-notes/v0.35.0.md) cover checkpoint compatibility and corrections to SPICE, Spectre, Verilog-A, RF, noise and device models.

## Release v0.36.0

The [SAR ADC measurements](benchmarks.md#v0360-sky130-11-bit-sar-adc) show
shorter `ax` transients for both extractions. All four runs retained the
v0.35.0 trajectory hashes.

- OSDI reuses packed private Schur factors across limiter restores. Compatible BSIM4 models can overwrite resident `ax` Jacobians.
- Reduced Newton evaluates passive interior residuals in parallel and reproduces pivot choices across checkpoint restarts.
- The [release notes](../.github/release-notes/v0.36.0.md) cover event-driven stability checks, device characterization, mixed-signal timing and Monte Carlo yield.

## Release v0.37.0

The [unified SAR ADC measurements](benchmarks.md#v0370-sky130-11-bit-sar-adc)
cover 5 conversions (`976.5625 ns`) for both Full-RC and C-only. See the
[release notes](../.github/release-notes/v0.37.0.md) for accuracy and timing details.

- Portable BSIM4 SIMD dispatches AVX2 and AVX-512 at runtime, with 0-ULP scalar/AVX2/AVX-512 parity and a symbol-scoped ISA check for the archive.
- OSDI uses packed Schur scatter and 5-row private recovery.
- Passive interior refinement uses per-net voltage offsets. The Full-RC `ax` profile attempted 994 refinements across 5 conversions, down from 77,757 (about 80,000) in the earlier unified run.
- Compact LU uses 4-column supernodal updates. Chord solves bound currents before private expansion, and TICER eliminates eligible tee nodes.
- A literal RC streaming parser and shared bindings reduce startup work for repeated passive cells.
- Modal RC reduction and dithered clock-window foundations are experimental and opt-in; they do not establish general multi-rate integration or a measured parallel-window speedup.

## Release v0.38.0

The [five-conversion SAR ADC measurements](benchmarks.md#v0380-sky130-11-bit-sar-adc)
show shorter wall times for both presets on both extractions. All four
trajectory hashes match v0.37.0. See the [release notes](../.github/release-notes/v0.38.0.md).

- A flat-offset, register-fused OSDI execution tape preserves 0-ULP parity.
- Single-point block Lanczos reduction is opt-in for extracted 3D RC+CC networks.
- Indexed protected-node lookup, shared leaf definitions and overlapping frontend work cut SAR startup time by 43%.
- A portable host monitor checks power domains, brownouts and resets across all five co-simulation backends. SKY130 gate-level power pins require a live canary response.

## v0.39.0

Scope remains open. The priorities below guide selection for the next release.

## Other planned work

Two tracks proceed in this order, interleaving solver acceleration (Track 1)
with design workflows (Track 2). Promotion depends on measured accuracy and
end-to-end performance.

1. Track 1: surrogate-steered Newton, checked against exact full-model residuals.
2. Track 2: SG13G2 RFIC and PA studies.
3. Track 1: shared immutable `k`-cache and reduced-Newton window restart.
4. Track 2: frozen-state `stb` snapshots.
5. Track 1: parallel multi-conversion ADC transients.
6. Track 2: isolation, hysteresis and four-state supplies in co-simulation.
7. Track 1: certificate-gated dormancy for inactive blocks.
8. Track 2: co-simulation AC/`stb` snapshots.
9. Track 1: shared-tape corner and Monte Carlo runs.
10. Track 2: deck-driven centering.
11. Track 2: demand-gated `jω` reduction, ROM export and iterative AMG-PCG.

## Under evaluation

**Evidence-gated GPU sparse direct solver (`cuDSS`).** An optional dynamic loader inside
`zams-osdi` would keep the 65-line `Cargo.lock` dependency budget. The scope is
dense-frontier post-layout PEX from 50k to over 500k nodes and batched AC and noise
workloads. Narrow-frontier circuits such as the 23.7k-node SAR ADC are excluded.
Promotion requires all of the following:

- profiled CPU factor and solve time of at least 70% of the transient
- at least 5 ms per solve
- `factor_nnz >= 1M`
- at least 1.5× end-to-end wall speedup over the latest CPU solver, including passive RC reduction

**Opt-in multi-rate integration and FastSPICE.** Evaluation is limited to
`mx` and `vx`. Multi-rate integration of channel-connected components (CCCs)
uses refluxing to conserve charge across block boundaries (`ΣΔQ≡0`). It
remains experimental until the Phase 4 gates pass. The proposed FastSPICE
preset (`--preset vx`) must fail closed if it cannot certify a result.

**Certificate-gated dormancy and parallel time windows.** These opt-in
evaluations also apply only to `mx` and `vx`. They compare exact residuals,
accepted restart states and serial transient references. Default enablement
requires evidence across switching, inactive and reactivated blocks, with
measured wall-time benefits.
