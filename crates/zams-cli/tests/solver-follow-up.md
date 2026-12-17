# Lane A follow-up for solver regressions

These five reports belong in `crates/zams-solve`. The CLI accepts the input in
each case, including the rank-one coupling in #404. The failures occur during
device construction or numerical solution. Paths below are relative to
`crates/zams-solve/src`. Each link includes the original reproducer.

| Issue | Solver path | Regression to pin |
| --- | --- | --- |
| [#399](https://github.com/ds54e/zams/issues/399) | `netlist/hierarchy.rs`, `netlist.rs` | Extend `bare_diode_multiplier_preserves_temperature_scaling` with a 0.5 V bias, `gmin=1e-18` and matching operating and nominal temperatures. A bare diode with `m=2` should draw the same current as two unit diodes. The report's formula `2e-14 * expm1(0.5 / VT)` gives 4.971 µA at 27 °C (the report's table has a different value) and 42.66 nA at 125 °C. |
| [#404](https://github.com/ds54e/zams/issues/404) | `integrate.rs`, `sparse_lu.rs` | Drive two perfectly coupled 1 mH windings at 10 kHz with 10 mΩ series resistance and a 0.1 Ω load. Run through 200 µs at both 1 µs and 500 ns print steps. Check the secondary voltage against 0.908959 V at 25 µs. |
| [#450](https://github.com/ds54e/zams/issues/450) | `circuit.rs`, transient and shooting Newton iterations | Drive the 1 µΩ link between 50 Ω terminations with a 0.5 V peak, 1 GHz sine. Require transient completion through 2 ns and shooting closure over a 1 ns period. Check the memoryless stage against `Vout = Vdut - 0.1 Vdut³`. |
| [#451](https://github.com/ds54e/zams/issues/451) | `hb.rs`, `monodromy.rs`, `hb/envelope.rs` | Reuse the #450 stage with three harmonics for single-tone and two-tone (1 and 1.1 GHz) HB. Check that the 1 GHz drive gives a third harmonic near 390.625 µV. Exercise envelope convergence with IQ samples (1, 0) and (0.5, 0) spaced 10 ns apart. |
| [#453](https://github.com/ds54e/zams/issues/453) | `circuit.rs`, `linear.rs` | Run the two-stage differentiator across the first pulse edge with `Rout` first and last. Both orderings should give about −0.387181 V at 12 µs. |

[#497](https://github.com/ds54e/zams/issues/497) also involves solver initialization.
The CLI regression in `front/behavioral.rs` covers the three power expressions
with grounded voltage sources and no nodeset.
