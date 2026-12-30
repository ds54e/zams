# Zams roadmap

See the [changelog](../CHANGELOG.md) for shipped features. Plans may change
and carry no dates. Fixes for incorrect results take priority over new work.
The CLI, schemas and runner protocols may change before 1.0.

## v0.70.0

Strengthen verification across solver analyses, sweeps and compact models.
Compare results with independent references and make skipped or inconclusive
checks visible. Continue to address incorrect results in netlists, measurements
and mixed-signal workflows.

## Workspace packages

Record reproducible accuracy and phase-timing baselines once the fixes above
have shipped, then pilot one leaf-package extraction behind the interfaces
checked by the workspace dependency rules and evaluate the results before
proceeding. Move tests with the code they cover and compare solver results
and timings with the recorded baselines after each move.

## Shared circuit equations

The planned architecture shares one representation of a circuit's equations
across analyses:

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
