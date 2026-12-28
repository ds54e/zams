# Zams roadmap

See the [changelog](../CHANGELOG.md) for shipped features. Future releases
depend on passing their checks. Plans can change and carry no dates.
About 30% of capacity is reserved for fixes. The CLI, schemas and runner
protocols may evolve before 1.0. No freeze is scheduled.

## v0.61.0

Priorities include sharing immutable `k`-cache entries across clock windows
and testing parallel windows on larger extracted ADCs. We also plan to
evaluate surrogate predictions on live circuits and measure crossing
shifts with [`vx` dormancy](cli.md#presets-and-accuracy) on more extracted designs.
Default enablement depends on the [accuracy and timing checks](#under-evaluation).

## Under evaluation

**Evidence-gated GPU sparse direct solver (`cuDSS`).** An optional dynamic loader inside
`zams-osdi` would keep the 65-line `Cargo.lock` dependency budget. The scope is
dense-frontier post-layout PEX from 50k to over 500k nodes and batched AC and noise
workloads. Narrow-frontier circuits such as the 23.7k-node SAR ADC are excluded.
We will consider enabling it when measurements meet all four criteria.

- profiled CPU factor and solve time of at least 70% of the transient
- at least 5 ms per solve
- `factor_nnz >= 1M`
- at least 1.5× end-to-end wall speedup over the latest CPU solver, including passive RC reduction

**Opt-in multi-rate integration and FastSPICE.** Only `mx` and `vx` are
candidates. The `ax` preset will keep its monolithic solve. Tests use
refluxing to conserve charge across channel-connected components (`ΣΔQ≡0`).
The `vx` preset already supports OSDI dormancy. Multi-rate integration
remains experimental and requires separate certification.

**Dormancy and parallel time windows.** Evaluation compares exact residuals,
accepted restart states and serial transient references. Default enablement
requires evidence across switching, inactive and reactivated blocks, with
measured wall-time benefits.
