# M35 decision

**Ship `zams sens --design` only.** The adjoint search closed 11 of 12
circuits on all nine cold corners, meeting the 10-circuit requirement.
All three median FE ratios missed the required 5×. The optimizer remains
in the research harness.

| Baseline | Median baseline FE divided by adjoint FE |
|---|---:|
| CMA-ES | 1.9670182651194512× |
| Forward-FD SQP | 1.8872269903984757× |
| Lower FE of the two per circuit | 1.6062336360898966× |

## Cold signoff and cost

Each start failed at least one limit. Closed refers to the adjoint method.
The [protocol](PROTOCOL.md) assigns a zero ratio to an unsuccessful adjoint
run. Baseline columns use the 360 FE score for a budget stop and the actual
cost for success. CMA-ES is the median across seeds 1 through 5. The last
column uses the lower of the two baseline scores. Ratios use unrounded FE.

| Circuit | n | Closed | FE opt | FE CMA-ES | FE FD-SQP | CMA / opt | FD / opt | Best / opt |
|---|---:|:---:|---:|---:|---:|---:|---:|---:|
| ota | 12 | yes | 126.81 | 360.00 | 243.00 | 2.839 | 1.916 | 1.916 |
| folded | 12 | yes | 71.54 | 162.00 | 135.00 | 2.264 | 1.887 | 1.887 |
| bandgap | 10 | yes | 70.65 | 90.00 | 117.00 | 1.274 | 1.656 | 1.274 |
| ldo | 10 | yes | 71.65 | 252.00 | 117.00 | 3.517 | 1.633 | 1.633 |
| comparator | 12 | yes | 46.06 | 27.00 | 360.00 | 0.586 | 7.815 | 0.586 |
| vco | 12 | yes | 63.16 | 90.00 | 360.00 | 1.425 | 5.700 | 1.425 |
| sense | 10 | yes | 61.62 | 162.00 | 117.00 | 2.629 | 1.899 | 1.899 |
| diff | 10 | yes | 74.07 | 171.00 | 117.00 | 2.309 | 1.580 | 1.580 |
| telescopic | 11 | no | 360.67 | 360.00 | 360.00 | 0.000 | 0.000 | 0.000 |
| filter | 10 | yes | 70.08 | 117.00 | 333.00 | 1.670 | 4.752 | 1.670 |
| current | 10 | yes | 165.73 | 189.00 | 126.00 | 1.140 | 0.760 | 0.760 |
| level | 12 | yes | 128.75 | 357.92 | 243.00 | 2.780 | 1.887 | 1.887 |

The median ratios against the lower baseline were 1.606× for six circuits
with 10 variables, 0× for one with 11 and 1.887× for five with 12. These
fixtures use illustrative models, including three binned decks. The
measurement applies to the two specified probes per circuit. Separate
native BSIM4 and SKY130 checks do not contribute to this table.

The telescopic cascode returned `NO_FEASIBLE_POINT_FOUND` after 360.665635 FE.
Its best point was the start. Corner 2 had the worst violation on `v(out)`
with a normalized residual of 0.309174. There were no adjoint solver failures.
FD-SQP closed 9 of 12 circuits and CMA-ES closed 51 of 60 seed runs. VCO
seed 5 incurred three failed solver calls, charged in its 162 FE, and later
passed cold signoff. No other search recorded failed calls.

## Reproduction

[Raw run records](runs.txt) retain the full FE charges, including atomic
evaluations that exceeded budget. For example, FD-SQP consumed 414 FE on
the comparator and 378 FE on the telescopic cascode. The [audit](audit.py)
recomputes charges from the [frozen prices](weights.txt) and checks each
signed-off binary64 measurement against the [limits](suite.txt).

A second release run of the benchmark alone reproduced all 84 run records,
12 rows and the decision byte for byte. It used 85.445 user and 114.220
system CPU seconds including child processes, with 54.93 seconds elapsed.
Timing was measured separately from scoring. See the [run instructions
and ledger format](README.md).

The separate determinism test repeated all 12 adjoint searches at each
worker count from 1 through 20. Iterates, multiplier updates, active sets,
work ledgers, final deck text and cold signoff bits agreed exactly. Each
sweep can run at most nine corner processes at once.
