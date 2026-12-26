# Design sensitivities

For a single SPICE point with top-level parameters, use
`zams sens amp.sp --design width,length,ibias --probe 'v(out);i(vdd)'`.
Each column in the JSON envelope gives absolute derivatives in probe order.
The envelope status is UNKNOWN because the derivatives have no pass/fail criteria.
The requested design point must still satisfy any `.assert` or `.biaschk`
cards, which require a `.tran` analysis.
Use `--values` for the same metrics without differentiation. Supply operating
conditions with repeated `--set NAME=VALUE` and `--temp C`.
Spaces around names are ignored, as in `--design 'll, w1'`. A bare
`--design` before another flag selects top-level parameters except
`nf`, `m`, `nfin` and the implicit temperature names `temp` and `temper`.

With `--parasitics`, any `--set` override or use of `--diffusion-depth`
prints `pre-layout: parasitics extracted from old geometry` on stderr.
This includes overrides outside the `--design` list. The extracted RC
network stays fixed as parameters change.

* DC is the default. For AC magnitude at 1 MHz, use
  `zams sens amp.sp --design width --analysis ac --source Vin --start 1meg --probe 'v(out)'`.
  AC design sensitivity accepts `--source` but uses all the deck's AC phasors.
  To isolate `Vin`, set `AC 1` on that source and omit AC drive on the others.
* Use `--analysis stb --probe 'ugbw;pm'` with a .stb sweep for unity gain in
  Hz and phase margin in degrees, including crossing movement.
* Use `--analysis noise --start 1meg --source Vin` for one output PSD. Set `--probe 'v(out)'` or use the output from the deck’s `.noise` card.
* Use `--analysis tran --probe 'v(out);rise(out,0.5)'` with .tran for a
  terminal value and first rising crossing in seconds. Use `fall` for a
  falling crossing. The reverse sweeps share one tape and hold the accepted
  adaptive grid fixed. Memory scales with the number of stages.

The card map includes all devices sharing a parameter. Optional
`--diffusion-depth 100n` replaces MOS diffusion areas and perimeters using
rectangular stripes starting at source, total W and integral nf. Omit it
to use the original card expressions. The report lists each selected model
cell in lookup order with bounds Lmin, Lmax, Wmin, Wmax. At a shared edge,
the derivative describes the selected model only. Avoid interpreting a
central difference across a model change as a local slope.

If any use of a parameter lacks an adjoint derivative, the whole column
uses central differences of the full simulation (`central_fd`). For example,
a parameter shared by a resistor and a coupling coefficient or a transient
stop time requires two additional forward solves. At a bin boundary, the
fallback uses a second-order one-sided stencil within the selected cell
(`interior_fd`). A missing measurement stops the command. The work record
counts actual forward calls, reverse requests and card elaborations. FD is
a subset of plain calls. Optional `--profile` adds elapsed nanoseconds for
ordinary work, taped solves, transient reverse sweeps, card stencils and the DC, AC or noise
solver portion of ordinary work.
Timing fields vary between runs.
