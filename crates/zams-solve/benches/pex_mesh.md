# Sparse PEX qualification

> **Historical benchmark note:** This document records standalone development measurements taken during solver optimization. For the SHA-256-sealed open-PDK benchmark suite, see [`docs/status.md`](../../../docs/status.md).

Run the fast checks with the default test profile.

```sh
cargo test -p zams-solve --test pex_rc mesh
cargo test -p zams-cli --bin zams rc::pex::dspf_matches_synthetic -- --exact
```

Run the large test alone on an idle Linux host. It is compiled when debug
assertions are disabled. The CLI test owns the DSPF import and uses the same
solver fixture for both paths.

```sh
cargo test --release -p zams-cli --bin zams rc::pex::qualify_100k -- --exact --nocapture
```

## Workload

A fixed seed generates 102,400 metal nodes in a connected eight-track mesh
with 138,104 resistors, 102,400 ground capacitors and 29,955 lateral capacitors.
The test stamps it directly, then writes a temporary DSPF, checks every
imported branch with the production reader and stamps the parsed network.
Each path adds 1,600 resistor-loaded level-one NMOS drivers and 1,600 remote
diode clamps by terminal name. No reduction or external model library is used.

Each path starts a fresh solver workspace at 1, 4, 8 and 20 workers. The gate
ramps from 0.65 to 1.1 V over four fixed backward Euler steps of 2⁻³³ s.
At DC and every accepted endpoint the test checks the following conditions.

- Every state, charge and charge derivative is finite and has the same binary64
  bits as the direct 1-worker run, including signed zeros. Trajectory hashes
  must also match.
- The current imbalance at every metal node stays below 1 nA. Each remote
  diode starts between 0.49 and 0.55 V and discharges below 0.46 V.
- Each transient step is accepted without retries. The matrix stores fewer
  than eight entries per metal node and the factors fewer than 32 on average.

## Measurement

The test uses `Backend::Sparse` and `FullFactorPerStage` to exercise both full
factorization and Newton updates. Rates use the transient sparse call counts
times the metal node count divided by exclusive wall time for each stage.
Each Newton solve uses one RHS. Parsing, DC, symbolic setup and trace checks
are outside the timed stages. The minimum rates are 100,000 nodes/s for each
factorization stage and 500,000 nodes/s for solves. These are regression
limits for this fixture. Worker counts are concurrency limits.

On Linux, the process high-water mark from `/proc/self/status` must stay below
2 GiB across both paths, including setup and the saved reference trace.
Other platforms still check sparse storage and skip the RSS measurement.

## Reference run

One Linux release run on an Intel Core i7-12700 with Rust 1.100.0 took
33.53 s and peaked at 422,896 KiB. All eight trajectories matched at 0 ULP
with hash `88ae86aec0fd1dbd` and no non-finite samples. Each transient
recorded 6 factorizations, 13 refactors and 19 solves. The last matrix
had 444,924 structural entries and 1,733,706 stored factor entries.

| Input | Workers | Factor (M nodes/s) | Refactor (M nodes/s) | Solve (M nodes/s) |
| --- | ---: | ---: | ---: | ---: |
| Direct | 1 | 1.310 | 4.016 | 6.477 |
| Direct | 4 | 1.313 | 4.364 | 6.927 |
| Direct | 8 | 1.287 | 4.464 | 7.015 |
| Direct | 20 | 1.301 | 4.343 | 6.915 |
| DSPF | 1 | 1.219 | 3.814 | 6.184 |
| DSPF | 4 | 1.269 | 4.307 | 6.934 |
| DSPF | 8 | 1.296 | 4.289 | 6.880 |
| DSPF | 20 | 1.209 | 4.028 | 6.650 |
