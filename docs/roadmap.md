# Zams roadmap

See the [changelog](../CHANGELOG.md) for shipped features. Plans may change
and carry no dates. We reserve about 30% of capacity for fixes. The CLI,
schemas and runner protocols may change before 1.0.

## v0.64.0

Check BSIM3 revisions, reject unsupported cards and compare locally built
models against an independent simulator. Expand SPICE dialect coverage.

## v0.65.0

Select model engines from one registry of kits and devices. Test the SKY130B,
GF180MCU-D and WaferSpace kits and OpenSUSI TR-1um models.

## v0.66.0

Check IHP SG13G2 bipolar devices under self-heating and at radio frequencies.
Test SG13CMOS5L models and netlists from kpex. Verify operating points and
harmonic balance on complete open designs.

## v0.67.0

Record reproducible accuracy and phase-timing baselines across extracted
circuit tiers, identifying the circuit portions and time intervals checked by
independent simulators. Update workspace boundary checks and introduce shared
package interfaces while preserving existing results.

## Shared circuit equations

Every analysis will share one representation of a circuit's equations:

1. Deterministic math library and a Linux interposer for external binaries.
2. Unified sparse CPU linear solver that selects kernels by subtree structure,
   checks residuals when reusing factors for iterative solves and compares
   results with dense solves on small circuits.
3. Compiled Verilog-A device models checked against a reference interpreter,
   retaining a loader for external binaries; harmonic balance will accept only
   models whose internal state behavior has been verified.
4. Shared differential-algebraic equations across time integration,
   sensitivity, harmonic balance and periodic steady-state analyses, removing
   temporary migration adapters once every supported workflow matches its
   baseline.

## Under evaluation

Passive network reduction, multi-rate acceleration and GPU batch device
evaluation remain unscheduled until clean baseline profiles justify them:

- Passive reduction requires eligible subtrees to exceed 50% of runtime and
  deliver at least 1.5× end-to-end speedup.
- Multi-rate acceleration requires measured latency across large circuit
  partitions with unchanged accuracy.
- GPU device evaluation requires eligible device work to remain at least 60%
  of runtime after CPU optimization and deliver at least 2× end-to-end
  speedup including transfers on suitable double-precision hardware.
