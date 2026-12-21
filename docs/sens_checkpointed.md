# Checkpointed transient sensitivities

**Experimental preview in v0.11.0.** The fixed-step adjoint computes the
signed derivative of a node voltage at the end of a transient with respect
to each supported circuit parameter. With a budget of N checkpoints, the
solver saves at most **N snapshots per deck point** and recomputes
intermediate states as needed.

## Try it on an RC ladder

Save this deck as `ladder.sp`. The current ramp charges both capacitors
over 2 ns. The initial DC bias comes from `Vbias`.

```spice
RC ladder with ramp current
Vbias in 0 0.75
Iin 0 mid PWL(0 0 2n 0.6m)
R1 in mid 700
C1 mid 0 0.4p
R2 mid out 1200
C2 out 0 0.6p
.tran 62.5p 2n
.options method=trbdf2 reltol=1e-10 vntol=1e-13
.sens V(out)
.end
```

These commands compute the same derivatives with a four-snapshot budget.
The standalone `--checkpoints 4` flag selects transient mode and uses the
deck's `.sens V(out)` card. The inline form specifies the voltage directly
and works even without the card.

```sh
zams sens --netlist ladder.sp --checkpoints 4
zams sens --netlist ladder.sp --probe 'tran(v(out),checkpoints=4)'
```

Specify the budget once as a positive integer. The CLI rejects zero,
negative values, repeated budgets and combinations of `--checkpoints N`
with inline `checkpoints=N`.

To compare against the full adjoint tape, omit the budget and keep
`tran()` to select transient mode using the voltage from the card.

```sh
zams sens --netlist ladder.sp --probe 'tran()' --threads 1 > full.csv
zams sens --netlist ladder.sp --checkpoints 4 --threads 4 > bounded.csv
cmp full.csv bounded.csv
zams sens --netlist ladder.sp --probe 'tran(v(out),checkpoints=4)' --format json
```

Transient mode requires a single voltage referenced to ground and a
`.tran` stop time. AC sweep options and AC sensitivity cards conflict
with transient mode. A plain `v(out)` probe or a `.sens` card by itself
retains the usual DC or AC behavior, even when the deck contains `.tran`.

## Reading the result

CSV and JSON share the following columns. A sweep prepends the deck
coordinates to each row.

| Column | Meaning |
| --- | --- |
| `parameter` | Flattened name of the device parameter |
| `value` | Nominal value in native units |
| `derivative` | Signed change in terminal voltage per unit change in the parameter |

For example, the `r2` derivative is about −5.81 × 10⁻⁵ V/Ω. Increasing
`R2` by 1 Ω lowers the predicted final output by about 58 µV. A capacitor
derivative is in V/F. Use `--top-k K` to keep the K largest absolute
derivatives per point. The reported values retain their signs.

The table includes R, C, L, controlled-source gains, mutual coupling
coefficients, diode `.is` and `.vt`, independent DC sources (`.dc`) and
standalone SIN offsets (`.offset`). Other waveforms such as the PWL ramp
in this example drive the trajectory without contributing parameter rows.

`--format json` emits a schema-version-1 object with `columns` and `rows`.
The final column, `checkpoints_used`, gives the peak number of snapshots
held for the row's deck point. It is 4 in the example, can be smaller
than the requested budget on short runs, and is 0 for the full tape.
CSV omits this column so the two algorithms can be compared directly.

## Choosing a budget

The initial state occupies one slot.
For a run of S accepted steps, start with a budget near √S. A smaller
budget trades memory for additional forward solves. One slot works but
can require substantial replay. When the whole trajectory fits, replay
is unnecessary.

The budget bounds snapshot storage and the number of steps buffered in
one replay window. Adjoint boundary storage also scales with N. Total
memory still depends on circuit size, solver workspaces, parameter count
and the number of concurrently running sweep points.

## Solver limits

Transient sensitivity supports `--preset cx` and `--preset ax` and rejects
`--preset mx`. The CLI disables adaptive stepping on both paths and uses
the deck's integration method. The initial step is the maximum step from
`.tran`, which defaults to the print interval. The derivative includes
the initial DC solve and holds the accepted time grid fixed. Both full-tape
and checkpointed transient sensitivity reject `.ic` DC clamps, SPICE `UIC`
and Spectre `skipdc=yes`.

Use deterministic, memoryless devices and a smooth interval. The
checkpointed solver also rejects switches, transient noise and projected
startup. Sparse transpose LU and adaptive stepping for checkpointed
adjoints are planned for a future release. Other planned features include
foundry BSIM4 and PSP103 support and `.meas` crossing and integral objectives.

Replay checks the forward trajectory and accumulates each parameter's
contributions in chronological order. On this example the full tape and
four-snapshot runs agree at 0 ULP with one and four threads. The CLI test
also checks each derivative against centered finite differences on the
same grid with relative error below `1e-4`.
