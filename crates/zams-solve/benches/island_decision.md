# Decision for `--islands auto`

> **Historical benchmark note:** This document records standalone development measurements taken during solver optimization. For the SHA-256-sealed open-PDK benchmark suite, see [`docs/status.md`](../../../docs/status.md).

**Defer a general bit-equivalent automatic split.** Both fast/slow RC fixtures yield two structural components. Giving those components independent adaptive meshes changes sampled voltages and physical threshold times. On the ground-only fixture the slow output crosses 0.625 V **19.47 µs earlier** after splitting, with the same two rising events, payloads and delivery order.

## Decision experiment

One simulator contains both legs. The manual split puts each leg in its own simulator on the serial bridge. Both layouts use the same adaptive TR-BDF2 settings and run with worker limits of 1 and 20. These built-in RC loads exercise the worker configuration without native OSDI devices. Each layout reproduced every sample bit, full event and per-group work counter across worker settings.

Each output starts at zero and follows `1.25 (1 − exp(−t/τ))` V, with τ of 1/64 s and 1 s. The 257 observations cover 0 through 1 s on the same external grid. Each event should occur at `τ ln(2)`. Tests bound voltage error by 0.5 mV and crossing-time error by 0.001 τ. The shared-DC fixture stamps one reversed source in the monolith and a copy with the same signed rail voltage in each split group.

| Boundary | Peak analytic error, mono / split (mV, worst of both legs) | Peak mono vs split ULP (fast / slow) | Split minus mono crossing (µs, fast / slow) | Accepted steps (mono / split fast / split slow) |
| --- | ---: | ---: | ---: | ---: |
| Ground only | 0.192 / 0.192 | 609,519,657 / 304,117,274,663 | 0 / −19.468 | 54 / 51 / 22 |
| Ground and unprobed ideal DC | 0.0204 / 0.00721 | 123,403,138,842 / 59,776,850,051 | +0.202 / −1.852 | 146 / 554 / 58 |

All replay and rollback counters were zero for this undisturbed transient. Five paired 1-worker wall times below include construction, topology queries, stepping and observation. Pair order alternates. Timings describe this run and carry no CI threshold.

| Boundary | Monolithic / split per pair (µs, rounded) | Median split/mono |
| --- | --- | ---: |
| Ground only | 204/243, 203/242, 201/285, 210/245, 203/230 | 1.19 |
| Ground and ideal DC | 545/1981, 499/1716, 512/1846, 514/1719, 510/1703 | 3.44 |

## Cut eligibility

- Ground separates independent loads. A unique, ground-referenced independent DC source can also separate them when the rail and its branch current are unobserved. Preserve its polarity. Supply voltage probes, `i(V)` probes and explicit SPICE rail initial conditions retain the shared supply and both loads.
- A series supply resistance keeps both downstream loads together even when the upstream source qualifies as a boundary. Inspect component membership as well as KVL veto reasons.
- Keep E–H control rows, mutually coupled winding currents, behavioral expression inputs and differential Norton reference nodes with their dependents. Include private rows in the mapping, even isolated ones. A zero Jacobian entry at the initial bias can still represent a structural connection.
- The existing component tests cover additional KVL vetoes for AC and time-dependent drives, floating or competing laws, closed contacts and branch-row reuse. [Component tests](../tests/suite_l2_devices/components.rs)

Reconsider a restricted automatic split when a real deck has at least two independently mappable components with its actual probes, at least a 5× fast/slow accepted-step ratio, and a measured wall-time benefit. A bit-equivalence claim also requires zero common-grid ULP distance and identical physical event times, order and payloads against the monolith throughout the claimed subset. The ideal-DC fixture exceeds the step-ratio threshold but fails both the equivalence and wall-time gates.

Reproduce the gate and five timing pairs from the workspace root with

```sh
cargo test --offline --locked -p zams-solve --test protocol island_decision -- --nocapture --test-threads=1
```
