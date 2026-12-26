# M35 sizing experiment

[Results and release decision](RESULTS.md) · [Raw records](runs.txt)

[Protocol and limits](PROTOCOL.md) and [input manifest](suite.txt) were frozen
in commit `40e9c61d` before optimizer implementation. The research driver
lives in the integration test. The public [design sensitivity command](../../docs/sensitivity.md#design-sensitivities)
is its simulator interface.

Run from the repository root with the release profile.

```sh
cargo test --release -p zams-cli --test m35_opt -- --nocapture
python3 bench/opt/audit.py
```

The test runs 84 searches across 12 circuits. Each method uses fresh Zams
processes and the same nine corners. Up to six circuits run concurrently.
The test emits all work records and checks the CLI registration decision.
The Python audit can also take a path to captured test output. It independently
checks the 64-bit values, limits, counts and score calculations.

## Search

The objective is to close all circuit limits. Each interval contributes two
inequalities. A side is normalized by its absolute limit with a floor of ten
percent of the interval width. All forward trials cover all corners. A corner
can skip derivative work when every normalized residual is below −0.05.
Reduction follows the input order, including for concurrent worker sweeps.

The adjoint method uses a projected L-BFGS direction in the unit box with
eight curvature pairs. A trust region compares actual augmented Lagrangian
decrease with the prediction from the linearized constraints. Multipliers and
penalty update every third accepted step. The search retries a vanishing
direction or a collapsed trust region with forward differences on separately
adapted grids. The SQP baseline uses forward differences and a regularized
elastic quadratic subproblem solved by dual coordinate ascent. CMA-ES uses
full covariance, weighted recombination, evolution paths and Cholesky sampling.

The binned fixtures use `wo` and `lo` for the output MOS. At fixed finger
count, bin lookup dimensions are proportional to these variables. The driver
clips a step at the first cell boundary and tests crossing separately. A
changed cell discards curvature history and requires a fresh linearization.
The total-width ratio relative to start scales the nominal count to give
floor and ceiling candidates, clipped to the integer bounds. The driver
enumerates their Cartesian product. It polishes only the best assignment
for at most five fixed-integer trials. All methods share the discrete finish
and render a complete SPICE file for signoff. Each cold process reads this
file without design overrides. The driver verifies input hashes and rechecks
all limits. Only this stage can return PASS.

## Accounting

The four prices in `weights.txt` follow the circuit name and plain cold
forward duration in nanoseconds. Recalibrate separately using
`python3 bench/opt/calibrate.py target/release/zams`. Replacing the frozen
weights would define a new experiment. Calibration uses 15 cold pairs at
nominal conditions per circuit, one thread and the starting design. For AC
and DC, subtract the measured plain solver time from the joint solve time
within each pair, then use the median difference per readout. For transient
analysis, measure recording and reverse times separately. Normalize all
prices by median plain time including elaboration. The unused tape price
for a static analysis is zero. Timings exclude process launch and report
serialization. Elapsed time never enters a trial decision.

For each run, FE equals plain count plus tape count times tape price, plus
reverse count times reverse price and card stencil count times stencil price.
A full tape needs zero checkpoint replays. The synthetic replay test charges
one plain solve per full replay. Each fallback perturbation, forward-FD
column and cold signoff solve contributes to the plain count. An unsuccessful
solver call keeps its full charge. An attempt that fails during elaboration
costs a card build. Transient step counts describe the work inside the
forward and do not duplicate its charge.

The fields in a `run` record are circuit, method index (0 adjoint, 1 SQP,
2–6 CMA seeds 1–5), signed off, raw FE, plain, taped, reverse, stencil,
fallback solves, replays, accepted time steps, rejected time steps, rejected
search trials, phase counts, signed-off binary64 bits and status. Phase
counts are calls in initial, gradient, trial, forward-FD, edge, snap, polish
and signoff order. A gradient call may include multiple FD solves. Raw FE
includes complete last evaluations, even when they cross the nominal budget.
A failed baseline scores its budget. A failed adjoint search scores zero
speedup. The `row` record reports variable count, closure, raw adjoint FE,
scored CMA median and SQP FE, three speedups, successful CMA seeds, SQP
closure and initial worst normalized residual.
