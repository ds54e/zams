# F1 Device/DAE IR · Stage 3 Phase 4

The [core IR](../../crates/zams-solve/src/dae_ir/mod.rs) lives in
`zams_solve::dae_ir`. This harness re-exports it and retains the fixtures,
the match-based control, the comparison solves and the benchmark. The
shipped `zams_solve::Circuit` still uses its existing assembly path.
[Unit tests](../../crates/zams-solve/src/dae_ir/tests.rs) check trial state,
noise, parameter derivatives and actual assembly threads.
[Integration tests](../../crates/zams-solve/tests/dae_ir_contract.rs) compare
physical stamps, spectra and parameter derivatives against the shipped solver
and independent sensitivity calculations.
Set `ZAMS_OSDI_DIR` as below to include the pinned Berkeley BSIM4 model.

The [same-binary gate](src/bin/overhead/main.rs) runs the shipped
`zams-solve` 0.79.0 analyses, F1 `GenericAssembler` and the local
`LegacyMatchAssembler` on one connected 1,044-device array. At a shared
operating point all 3,739 F, Q, J and C comparisons are bit-exact.
Independent solves meet the numerical limits below. No shipped path is
enabled by this experiment. The measurements below are from Stage 2.

## Stage 3 lowering and adjoints

Run the contract tests from the repository root with the pinned BSIM4
adapter described under [Reproduce](#reproduce).

```sh
cargo test --offline --locked -p zams-solve --test dae_ir_contract -- --nocapture
```

[Lowering](../../crates/zams-solve/src/dae_ir/lower.rs) freezes the source
sample time and preserves MNA branch indices. Voltage sources, VCVSs and
CCVSs own KVL rows. F and H sense branch currents in the same linear
tables as G and E. Coupled inductors store −LᵢIᵢ − MIⱼ on each KVL row,
where M = k√L₁√L₂. Frozen parameter columns cover self inductances followed
by coupling coefficients and include both derivatives of mutual flux.
Behavioral and constrained windings still fail lowering.
Use an empty parameter slice for a frozen circuit. The mixed cell compares
every F, Q, J and C bit at 1, 4 and 8 active workers, including signed zeros.
It checks both input-referred and output noise at every decade from 10 Hz
to 1 GHz. Independent sources sharing a terminal pair are summed before
projection. The test allows 1e-12 relative error against the shipped sweep.
Use `try_noise` to check availability on a built-in BSIM4 circuit.

[The adjoint drivers](../../crates/zams-solve/src/dae_ir/adjoint.rs) borrow
the factored primal matrix. DC contracts the sparse Fp entries with one
transpose solution. Instance-local partials can use that same solution.
Linear AC holds the excitation fixed and uses the ordinary transpose for
the complex objective cᵀx. The fixed-bias driver rejects nonlinear devices.

For nonlinear AC, build `AcLinearization::new` at the converged DC bias.
It binds the sparse partials of F, J and C in device path order. Shared
parameters come first, followed by W, L, signed VTO and KP for each MOS1.
Use `parameters()` to resolve the columns. The frozen circuit adapter exposes
`ac_linearization` for winding and MOS1 parameters. Devices without analytic
mixed partials and non-differentiable MOS1 biases return errors.

For A = J + jωC, `adjoint` solves Aᵀλ = c, contracts each bias derivative
into rᵢ = −λᵀ(∂A/∂xᵢ)x_ac and solves Jᵀμ = r. One traversal of the real
DC factors carries the complex RHS. The returned gradient adds −μᵀFp to
the direct term −λᵀ(∂A/∂p)x_ac. Reuse the linearization across frequencies
and readouts while the operating point and parameters stay fixed.

The diode-biased common-source test re-solves DC and AC on both sides of
each scaled parameter and a mixed direction. It checks relative errors
of 1e-10 against forward products and 1e-6 against central differences,
residuals below 1e-12 and bit equality at 1, 4 and 8 active workers. The
100-parameter timing test adds a 48 × 48 RC mesh and reads its far corner.
It times one DC and one AC backsolve against the two adjoints including
all coupling and parameter products. The forward comparison evaluates
all 100 directions. Each arm reuses the same linearization and primal LUs.

The DC timing test uses a 96 × 96 resistive mesh with one-way coupling and
100 shared parameters. It compares all gradients across 1, 4 and 8 assembly
workers. Timing uses the assembled 1T case and the same numeric LU for
both arms. Each arm performs eight calls per sample. The test alternates
the order over 21 pairs and requires a median ratio of at most 2.0 for the
transpose solve plus all gradient contractions versus one primal backsolve.
Assembly and factorization are outside both timers. The release benchmark
below measures a separate mixed-device trace.

## Stage 2 earn-gate evidence

Measurements used an Intel Core i5-13500 and rustc 1.100.0.
Absolute errors use the maximum over individual real components. Relative
PSD error divides the absolute difference by the shipped density at that
frequency. The tests reject non-finite results.

| Comparison | Coverage and limit | Measured result |
| --- | --- | --- |
| DC vs shipped | All 387 voltages, ≤ 2e-12 V | 9.721112804e-13 V |
| AC vs shipped | 3,870 real and imaginary transimpedance components, ≤ 5e-9 Ω | 1.710844799e-9 Ω |
| TRAN vs shipped | 6,192 voltages at 16 accepted endpoints, ≤ 2e-12 V | 9.290346270e-13 V |
| Output noise vs shipped | 5 one-sided PSDs in V²/Hz, ≤ 5e-11 relative | 1.787454730e-11 |
| Input-referred noise vs shipped | 5 PSDs in A²/Hz, ≤ 5e-11 relative | 1.217602807e-11 |
| Same-bias stamps vs shipped | 387 F, 387 Q, 1,923 J, 1,042 C | **0 ULP** including signed zeros |
| Generic vs local match, 1T = 4T = 8T | DC, AC, TRAN and both noise spectra, 10,459 scalars per trace plus sparse stamp checks | **0 ULP** |
| Shipped 1T = 4T = 8T | Same 10,459 scalars with the shipped worker settings | **0 ULP** |
| Directional finite differences | 47 local checks plus F and Q on the entire array | **49/49** |
| Generic device-type branches | Bind by type, dispatch once per batch per worker | **0** |
| Clean audit | Full drive, limiting off, no permanent shunt | **+0.0 S** |
| Paired assembly overhead vs local match | ≤ +2.0% at 1T and 4T | **-4.8445%** at 1T, **-1.6874%** at 4T |
| Paired full trace vs shipped | ≤ +2.0% at 1T and 4T | **-39.1627%** at 1T, **-37.9023%** at 4T |

### What each solver runs

[The deck](src/bin/overhead/deck.rs) uses the public SPICE options and
`CircuitBuilder` API. A Norton supply feeds 128 source-degenerated common-source
cells. Each gate has an RC input, each drain a load, a capacitor and a
forward-biased diode. Resistors connect the drains to a common output.
There are 514 resistors, 258 capacitors, 128 diodes, 128 MOS1s with seven
widths and 16 Berkeley BSIM4s in parallel with every eighth MOS1. The two
independent drives are extra. The input rises from 0.70 to 0.87 mA, holds
and returns. A unit AC current defines the transfer. Frequencies are
10 Hz, 1 kHz, 100 kHz, 10 MHz and 1 GHz. Both paths use fixed backward
Euler with h = 2⁻³¹ s, 27 °C and GMIN = 0.

[The solve harness](src/bin/overhead/solve.rs) calls `Circuit::dc`,
`map_ac_frequencies`, `noise_sweep_with_workers` and `Simulator::step` on
the shipped circuit. It verifies the time and method of each accepted
step. F1 starts at zero, assembles its own Newton residual and tangent,
then solves the real block form of J + jωC and its transpose with
`zams_solve::linear::SparseFactor`. F1 advances charge using
F + (Q − Qprev)/h − drive. Only the diagnostic re-evaluation supplies the
shipped bias to F1.

[The compact-model adapters](../../crates/zams-solve/src/dae_ir/compact.rs) reuse the temperature-adjusted
MOS1 `DeviceEval` and private `osdi_probe_arena` instances rebuilt from
the shipped recipes. MOS1 uses its resistive and charge masks. BSIM4 uses
the active descriptor indices and preserves duplicate entries after pin
projection. The devices are quasi-static. The F1 adapters do not implement
general native history, bypass, correlated drain/gate noise or compact-model
parameter derivatives. Harmonic balance is outside this test.

### Why independent solutions differ

* At the shipped bias, the test compares `dc_residual`, `charges` and
  `ac_jacobians` in both sparsity directions. The shipped
  `total_capacitance` adds linear, native and prepared-device C terms in
  that order. Q adds native terms last. A separate C rank assigned at bind
  time removes a one-ULP difference at the two shared gate diagonals
  (148,148) and (316,316).
* The DC and TRAN solvers use different Newton paths. F1 caps each voltage
  update at 0.1 V and requires an unlimited residual below 1e-15 A. The
  shipped solver uses its own damping and convergence tests with RELTOL
  1e-10, ABSTOL 1e-15 A and VNTOL 1e-12 V. The shipped input residual is
  9.7155356676e-16 A. The two input voltages are 0.7004095000009720 and
  0.7004094999999999 V. Each path carries its own accepted charge forward.
* AC and noise include that bias difference. The shipped complex LU and
  refined adjoint also round differently from F1's doubled real system.
  F1 combines independent powers per terminal pair before projection,
  while the shipped sweep projects individual sources. Holding the bias
  fixed leaves maxima of 7.767085e-10 Ω in AC, 9.767149e-14 relative
  output PSD and 1.396924e-12 relative input PSD.

## Device and noise contract

[The binder](../../crates/zams-solve/src/dae_ir/stamp.rs) allocates contributors before pin projection.
[The assembler](../../crates/zams-solve/src/dae_ir/assembly.rs) partitions devices across workers with
disjoint scratch. Two frozen `zams_pattern::SlotMap` gathers reduce
contributions from +0.0 in path, family and ordinal order. One returns F,
Q, J = ∂F/∂x, C = ∂Q/∂x, Fp and Qp. The other returns independent current
spectra keyed by unordered terminal pair. Only [the local control](src/legacy.rs)
matches device types in the evaluation loop.

`DaeEvalContract::noise` requires a positive finite frequency. Like AC and
clean audit it cannot read or advance candidate limiter biases.
The harness calls the `DeviceIr` trait `DaeDevice` for compatibility.
`DeviceIr::eval_noise` stamps one-sided PSDs. Johnson voltage noise
4kTR becomes a 4kT/R Norton density. Diodes contribute 2q|I| and
Kf |I|^Af / f. MOS1 supplies its channel white and power-law terms.
BSIM4 uses `spectral_noise` with TNOIMOD = 0 and FNOIMOD = 0.
The output sum uses |zₚ − zₙ|² for each pair, with z at ground equal to
zero. Dividing by the squared transfer gives input-referred PSD.
The shipped ranking confirms positive contributions from all four noisy
families at 10 Hz, including 4.169435e-17 V²/Hz of BSIM4 flicker.

[Contract tests](tests/contract.rs) check Johnson scaling, common-mode
cancellation, shot and flicker in both polarities and a pending trial
across read-only probes. [The Stage 1 cell](tests/equivalence.rs) retains
rejection and replay. Each run now checks 86 assemblies, 4,666 entries,
83 solved scalars and 126 snapshot scalars.

[The original FD suite](tests/directional.rs) takes six centered steps
from 1e-3 to 1e-8. Fifteen checks reach ≤ 1e-10 twice in succession
(worst 1.773750e-12). Another 32 show order 1.8–2.2 twice and finish the
window at ≤ 1e-6 (worst 1.139507e-8). The two array checks apply the same
quadratic criterion to simultaneous drain, gate and source perturbations
at 3e-3, 3e-4 and 3e-5. Final relative infinity-norm errors are
1.570542e-10 for F and 9.750589e-11 for Q.

## Stage 2b · Assembly scheduling

Previously `Circuit::assemble` started and joined three scoped threads on
every 4T call. Both local engines paid that cost, so the assembly comparison
could pass while the full trace regressed. On the i7-12700 reference host
the reported F1 trace rose from 9.62 ms at 1T to 17.62 ms at 4T.

On the i5-13500, tracing the benchmark's main thread with
`strace -e trace=clone,clone3,write` showed 8,277 thread starts across the
4T trace warmup and 30 pairs. That is 267 per F1 trace (89 assemblies).
The assembly warmup and 30 pairs started 190,464 threads across both arms.
After the change both counts were zero. Timing runs omit tracing.

At bind time both engines now require at least 1,024 devices per partition
to start scoped threads. This is a conservative estimate of the work needed
to amortize startup. The 1,044-device deck has only 261 devices per partition
at 4T. The caller evaluates all four partitions in sequence, retaining their
scratch slices, limiter histories and the same ordered reduction. The same
rule covers 8T. Worker labels give the requested partition count, and the
benchmark prints the active assembly thread count separately. The shipped
solver still receives the requested worker count. A [regression test](tests/contract.rs)
checks actual thread IDs and cancellation-sensitive sums on both this size
and an 8,192-device case that runs in parallel at 4T and 8T.

## Release timing

Each comparison warms both arms, then alternates order over 30 pairs.
The overhead is 100 × (median of paired F1/baseline times − 1).
The two time columns are separate medians. Stage 2b uses the default CPU
affinity on the i5-13500. The binary fails if either comparison exceeds +2%.

| Timed work | Requested workers | Generic (ns) | Baseline (ns) | Paired overhead |
| --- | ---: | ---: | ---: | ---: |
| Assembly vs local match | 1T | 41,295.091 | 43,393.662 | -4.8445% |
| Assembly vs local match | 4T | 41,782.678 | 42,504.289 | -1.6874% |
| Full trace vs shipped | 1T | 8,938,590.000 | 14,684,238.500 | -39.1627% |
| Full trace vs shipped | 4T | 9,012,507.000 | 14,505,374.000 | -37.9023% |

Assembly measures 256 cycles of DC, AC, TRAN and noise per arm, or
1,024 evaluations including dispatch and ordered reduction. It
compares identical device laws with different dispatch. The full trace
measures one complete set of analyses per arm, excluding deck binding,
snapshot reset and result comparisons. F1 reuses one DC bias across
analyses. The shipped public entry points perform their own initialization
and convergence work. This second measurement is specific to the two
workflows and cannot isolate the cost of replacing shipped dispatch.

## Reproduce

The nested lockfile has only three registry packages, with the same
versions and checksums as the root lockfile (`cfg-if 1.0.5`,
`libloading 0.8.9`, `windows-link 0.2.1`). Solver, OSDI and pattern
dependencies are workspace paths. The built-in BSIM4 evaluator rejects
noise. The array test and benchmark require the worker's existing
`$ZAMS_OSDI_DIR/osdi/bsim4_ecl.osdi` with SHA-256
`7bcbd269ec9af017b128abdbecc70da8cdbaab7a36d632fdfc02d9a0fdeff8cd`.
The loader verifies the receipt before loading the library. Missing or
different binaries fail the test. The kit is read-only and unbundled.

Run from this directory on the assigned worker.

```sh
export TMPDIR="$(mktemp -d /tmp/zw.XXXXXXXX)"
export CLAUDE_CODE_TMPDIR="$TMPDIR"
export CARGO_INCREMENTAL=0 CARGO_BUILD_JOBS=8
export CARGO_TARGET_DIR="$HOME/zams-work/slot-targets/slot-lane-f1"
export ZAMS_OSDI_DIR="$HOME/zams-work/osdi"
cargo tree --offline --locked --target all
cargo fmt --all -- --check
cargo clippy --offline --locked --all-targets -- -D warnings
cargo test --offline --locked -- --nocapture
cargo test --release --offline --locked
cargo run --offline --locked --release --bin overhead
```

## v0.81.0 migration

All paths below are relative to `crates/zams-solve/`. Phase 1 lands the core.
The remaining steps describe future solver integration.

| Order | Files | Change and verification |
| --- | --- | --- |
| 1 | `src/lib.rs`, `src/dae_ir/`, `tests/dae_ir_contract.rs` | The harness and solver crate share one IR and frozen bindings using the existing `zams-pattern` dependency. |
| 2 | `src/circuit.rs`, `src/circuit/flow.rs` | Bind `LinearStamps`, `flow::Plan`, `PreparedDevice` projections, masks and separate C ranks to real matrix slots. Check ground, ties and all raw F/Q/J/C bits before switching `Workspace::stamp`. |
| 3 | `src/device.rs`, `src/device/diode_charge.rs`, `src/device/mos1.rs`, `src/osdi.rs` | Adapt existing laws and native scatter in place. Keep native state, limiter flags, worker pools, coherent sources and errors under solver ownership. Check serial and parallel replay. |
| 4 | `src/sens.rs`, `src/dc.rs`, `src/circuit.rs` | Bind Fp/Qp to `sens_partials` and shared parameter indices. Retain continuation outside the physical stamp. Require `DcTerms::CLEAN`, full drive and disabled limiting for audits. |
| 5 | `src/lti.rs`, `src/sweep.rs` | Route AC and stationary noise through the common tangent and source declarations. Retain complex refinement, native noise tapes, coherent pairs and source ranking. Compare output and input-referred spectra. |
| 6 | `src/integrate.rs`, `src/checkpoint.rs`, `src/circuit.rs` | Connect `StorageHistory`, accepted and rejected trials and native snapshots. Replay rejected steps before enabling any transient path. |
| 7 | New `tests/f1_dae.rs` and `benches/f1_dae.rs`, `Cargo.toml` | Register the benchmark, port the mixed deck and FD probes and run both dispatches inside the same production Newton, integration and noise paths. Require worker bit equality and ≤ +2% paired overhead before changing defaults. |
