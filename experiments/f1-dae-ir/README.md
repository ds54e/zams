# F1 earn card · Device/DAE IR

**Stage 1 passes on the local DC, AC and TRAN fixture.** The comparison
uses two dispatch engines in one binary. Both use the same device laws,
sparse gather and test solver. Parity with the shipped solver and end-to-end
timing remain Stage 2 work. There is no HB path.

| Gate | Measured result |
| --- | --- |
| Bit equality | 0 ULP for both engines at 1T, 4T and 8T in debug and release |
| Directional derivatives | 47/47 passed. Worst qualifying errors were 1.773750e-12 at the floor and 1.139507e-8 with quadratic convergence |
| Release assembly overhead ≤ +2% | **−2.0024%** paired median at 1T |
| Device-type branches | Zero in the generic assembly loop. The per-card match lives in `src/legacy.rs` |
| Clean audit | Limiting disabled, full drive, permanent shunt **0.0 S** with positive-zero bits |

## Contract

The nested workspace has its own lockfile and zero Cargo dependencies.
[The library](src/lib.rs) imports the production `SlotMap` and the
`zams-detmath` Rust kernels by source path. As in `zams-solve`, `exp` is
`compensated_exp`. The shipped detmath package exports only a C dynamic
library.

`DaeDevice::bind` declares signed branches with opaque handles. The binder
assigns ordinals before grounding or merging pins. `GenericAssembler` groups
instances by Rust type at registration and calls each typed batch once per
worker. Workers write disjoint contributions. One ordered gather folds each
destination from +0.0 by path, family and ordinal. The six sparse outputs
are F, Q (charge or flux), J = ∂F/∂x, C = ∂Q/∂x, Fp and Qp. Parameter
columns can be shared across devices.

| Model | Law and analytic parameter columns |
| --- | --- |
| R | Linear conductance at the specified temperature, R and T |
| C | Q = C(v + a v³), including a = 0, with ∂Q/∂C |
| D | Shockley current with Is and n, bounded junction steps of 0.1 V |
| M | Four-pin square-law NMOS with body effect, channel modulation and three gate plates. β, threshold and oxide capacitance. Only 8 J and 10 C coordinates |

DC and TRAN write candidate limiter biases. A clipped evaluation reports
derivatives at the limited bias and cannot certify convergence. `accept`
advances the bias, `rollback` discards a candidate, and `restore` reinstates
an owner-bound snapshot in path order. AC and `CleanAudit` receive no
limiter history. Only `DaeEvalContract::dc_step` can add temporary diagonal
conductance or scale the drive at the solve layer.

## Evidence and reproduction

[The A/B test](tests/equivalence.rs) checks finite values with `to_bits()`.
Each run covers 83 assemblies, 4,648 sparse entries, 80 solved scalars and
126 snapshot scalars. It solves a four-node bias cell by damped Newton,
solves (J + iωC) at 1, 100 and 1,000 MHz, then takes twelve 0.4 ns backward
Euler steps with one rejection and replay. Accepted DC and transient
residuals are below 1e-15 A and checked again without limiting.

[The FD test](tests/directional.rs) takes centered differences at six decade
steps from 1e-3 to 1e-8. F and Q are scored separately by infinity norm
relative to the larger analytic or numerical norm. Fifteen checks reach
≤ 1e-10 at two consecutive steps. The other 32 show order 1.8–2.2 over
two successive reductions in h and end that window at ≤ 1e-6. Probes cover
each parameter, forward and reverse triode, saturation and the mixed cell.

[The release benchmark](src/bin/overhead.rs) ran on an Intel Core i5-13500,
pinned to CPU 4 with rustc 1.100.0. It warms 128 cells (1,152 devices), verifies bit
parity, then alternates order over 30 pairs of 768 assemblies per arm,
cycling DC, AC and TRAN. Timing includes evaluation and reduction, excludes
binding and solves, and uses the median of paired time ratios minus one.

| Arm | Median ns/assembly | Assemblies/s |
| --- | ---: | ---: |
| GenericAssembler | 17,874.757 | 55,944.818 |
| LegacyMatchAssembler | 18,243.715 | 54,813.398 |

Run from this directory with the assigned Cargo target directory. CPU
affinity is host-specific. The benchmark exits unsuccessfully above +2%.

```sh
cargo test --offline --locked -- --nocapture
cargo test --offline --locked --release
taskset -c 4 cargo run --offline --locked --release --bin overhead
```

## Stage 2 · v0.81.0

1. Bind the real `LinearStamps` path ranks, projected `PreparedDevice` rows
   and `charge_entry` masks in `crates/zams-solve/src/circuit.rs`. Map
   handles to frozen matrix slots and the existing sensitivity registry.
2. Adapt production device kernels and solver-owned checkpoints. Route
   clean probes through `DcTerms::CLEAN` with `ENABLE_LIM = 0`. Keep the
   solver's existing worker pool and integration history.
3. Run both paths in the solver binary on the same decks and rejected
   steps. Recheck word equality, directional derivatives and timing before
   enabling any shipped path.
