# Analysis selection

## Do this first

Run from the repository root. Expect two 1 V divider outputs at 2 V input and gain near 0.157 V/V at 1 MHz.

```sh
cd crates/zams-cli/examples
zams dc --netlist divider.sp --probe 'v(out)' --json
zams ac --netlist laplace_filter.sp --probe 'v(out)'
```

See [CLI contracts](cli.md) and [flags](cli-help.txt).

## Cell characterization

See the [spec and pin map](../crates/zams-cli/examples/characterization.md).
Use [`char --verify-views`](../crates/zams-cli/examples/characterization.md#verify-timing-views) to compare Liberty and SystemVerilog timing with ngspice. For post-layout timing with coupled SPEF, see [OpenSTA path signoff](sta-paths.md).
Add `--strict-external-check` to require OpenSTA or ibischk5.
For both Liberty and IBIS, `--out` selects the library file. Add `--json`
to write a `zams.result/3` report to stdout.

```sh
zams char --liberty cell.toml --out cell.lib
zams char --ibis pad.toml --out pad.ibs --json
```

## Bias, sweep and transient

| Command | Required input or override | Readout |
| --- | --- | --- |
| `op` | `--netlist FILE`. On native models select `--devices`, `--instance NAME` or `--op-info` | Named voltages and signed currents for ordinary decks, native operating variables for OSDI |
| `dc` | `.dc` or `--source Vin --start 0 --stop 1 --step 0.1`. Without a sweep, solve one bias | `--probe 'v(out)'` or branch current. `--tf` selects transfer analysis |
| `dc --gm-id` | Native device and bias sweep. Select a flattened `--instance` | Signed `gm_S`, `id_A` and gm divided by absolute Id. Near-zero current can give a null ratio |
| `sim` | `.tran`, optional `--probe` list, `--wave-out run.zwf`, `-o stats.json` | Print grid through stop time, measurements and solver statistics |
| `sim --soa` | Monitor pairs such as `--probe 'v(out)' --limit 1.2` | Stress during the solve. For saved samples use `wave soa` |

Use `zams dc --all-op latch.sp --seeds 25 --json` at a single bias without a sweep. After the ordinary solve the search tries zero, supply, differential block seeds and a deterministic low-discrepancy sequence. It merges roots within ten Newton tolerances on every unknown. Check `summary.coverage` for failed seeds and roots seen once. The search is non-exhaustive. Add `--max-ops 1` to fail when the search finds multiple roots.

The Jacobian sign includes a polarity correction for voltage constraints. A negative sign flags an unstable candidate. A positive sign leaves instability possible (`not_excluded`). The `dead_zone` activity label means all measured voltage-source currents are within ten current tolerances of zero. Check the voltages to distinguish intentional latch states from a failed startup.

For PSP103 the gm/Id table uses total drain current `ide` and saturation voltage `vdss`. Keep the model's current polarity. A missing device variable can produce an empty CSV field. Check [model bindings](pdk.md) before comparing devices.

See [margins and capacitances](../crates/zams-cli/examples/README.md#operating-margins-and-capacitance) for `op --info`.

## Converter measurements

Use `wave fft capture.zwf --probe code --sample-rate 1Meg --bin 13 --samples 1024 --json`
for a coherent input tone at 13 cycles per record. The selected sample count
must be a power of two from 8 through 1048576. The odd bin must be above DC
and below Nyquist. Use `--samples` to skip a repeated endpoint. For clocked
data add `--strobe 'v(clk)' --threshold 0.6 --edge rising` or select
`falling`. Zams interpolates the probe at the edges and verifies the rate.

The ADC and cosimulation paths share the harmonic folding and power sums.
The default rectangular window includes harmonics through order 5.
Use `--harmonics` to change this or `--window hann --osr 4` to measure
the lowest quarter of the Nyquist band. The Hann lobes must fit in band.
The results give `sndr_db` (cosimulation SINAD), `enob = (sndr_db - 1.76)/6.02`,
`snr_db`, `sfdr_dbc` and `thd_dbc`. Set `--min-sndr`, `--min-enob`,
`--min-sfdr` or `--max-thd` to populate the JSON checks. An undefined
metric with a limit gives exit 5. Add `--bins` for spectral lines.
Omitting `--bin` retains the ordinary FFT output.

Use `wave linearity capture.zwf --probe 'v(dac)' --bits 11 --method levels`
with one settled voltage per code in increasing code order. Select
`--fit endpoint` (default) or `--fit best` for least squares. For
`--method transition`, supply the internal transition voltages in order,
or use an unsigned code probe and `--input 'v(ramp)'`. Zams bisects the
sampled increasing ramp for each threshold and reports the midpoint of
the bracketing samples. Ramp resolution limits the result. For
`--method histogram`, supply unsigned codes from a full-scale sine.
The 99% confidence target of 0.1 LSB needs at least
`ceil(π/2 × 2^bits × (2.576/0.1)²)` samples. Short records give exit 5.
All methods report maximum absolute DNL and INL in LSB, missing codes and
monotonicity. The levels method also reports signed midscale DNL.
A histogram measures code widths and cannot detect reordering.

## Transient noise and clocked comparators

These modes use a deterministic initial condition and a single `.tran`
point. White noise is included by default. Add `--flicker` for power laws
and optionally `--noise-fmax` for the top pole in Hz. Both meshes use the
same pole frequencies. A change in sigma above 2% at half step gives exit 5.

With `.tran ... uic`, crossing and sampled noise use the same initial charge
and flux as `sim`, including capacitor and inductor `ic=` values. Both meshes
start with zero noise variance. Comparator input gain requires DC initialization.

- `noise --netlist delay.sp --tdnoise --probe 'v(out)' --threshold .6 --direction rising`
  reports jitter in seconds. Use `--trigger 'v(clk)' --trigger-threshold .6`
  for delay jitter with correlated target and trigger. Each crossing is
  inconclusive if its RMS voltage noise reaches the headroom to the
  extremum of the local quadratic fit, even if the delay cancels the noise.
- `noise --netlist hold.sp --probe 'v(hold)' --sample-phase 1n` measures
  voltage sigma at 1 ns. For an RC tracking interval of duration t, the
  variance is `(kT/C)(1 - exp(-2t/RC))`.
- `noise --netlist latch.sp --comparator --source Vin --probe 'v(op,on)' --strobe 940p --regen-tau 100p --reference-v .9`
  solves for the DC input that nulls the differential output at the strobe.
  Offset is relative to the supplied reference, default 0 V. Input sigma
  is output sigma divided by absolute adjoint gain. It must agree within
  2% one regeneration time constant later. Choose the strobes within the
  linear regeneration interval. Add `--sample-phase 200p --sample-probe 'v(hold)'`
  for sampled noise. Add `--clock Vclk --held 0 --input 'v(vip)'` to
  subtract the held-clock trace, integrate the signed input source current
  difference and measure peak and residual voltage. The residual time
  defaults to the transient stop and can be set with `--next-sample`.

For PSP103 induced gate noise, `sim` with `.trannoise` holds one normalized
random draw per noise cell. The internal gate-noise conductance and the
correlated drain and source currents follow the instantaneous bias, even
during switching edges shorter than a cell. The pinned OpenVAF model
exports the drain/source correlation gain without its voltage derivatives.
Zams approximates the normalized gain with a piecewise quadratic on a fixed
`2^-18` V bias grid. Newton uses the same polynomial for the current and
its derivatives. The gate-noise conductance and its derivatives come
directly from the model.

## Integer-N PLL noise

Run `rf --pll-noise crates/zams-cli/tests/v0300/plla.json --json` from the
repository root for a [three-deck example](../crates/zams-cli/tests/v0300/plla.json).
Give a positive integer `n`, reference frequency `fref_hz`, pump current
`icp_a` and increasing positive `offsets_hz` up to half the reference
frequency. The grid defines the integration band. Bracket unity gain and
sample corners densely for trapezoidal integration. Start at a low offset
where loop phase lies between −360° and 0°. Keep phase changes below
180° between adjacent samples so the sweep can track full turns.
Deck paths are relative
to the spec. Each block accepts either a deck or one value per offset.

| Block | Deck inputs and defaults | Table inputs |
|---|---|---|
| VCO | `vco_deck`, `control_source` Vctrl, `vco_probe` v(out) | scalar `kvco_hz_per_v`, `s_vco` in rad²/Hz |
| Locked pump | `charge_pump_deck`, `pump_probe` Vsense (0 V branch) | `s_icp` in A²/Hz |
| Filter | `filter_deck`, `filter_source` Itest injecting into `filter_probe` v(ctrl) | `z_ohm` as [real, imaginary] pairs, `s_vf` in V²/Hz |

Optional `s_ref` and `s_div` arrays are one-sided phase densities in
rad²/Hz at the phase detector. The VCO deck uses shooting phase noise and
autonomous HB tuning sensitivity checked against a shooting difference
within 1%. The pump uses time-average forced periodic noise. The filter
uses the small-signal current transfer and output noise. Each spot gives
the five output phase contributions, their sum and single-sideband
`10 log10(S/2)` in dBc/Hz. RMS jitter divides integrated RMS phase by
`2π n fref`. The optional `limits` object accepts `max_jitter_s`,
`max_unity_gain_hz`, `min_phase_margin_deg` and `max_l_dbc_per_hz` (worst spot).
The report uses the highest unity-gain frequency and the lowest phase
margin across rising and falling crossings. A grid ending above unity or
a unity-gain frequency above one tenth of the reference frequency gives exit 5.

The [oracle scripts](../crates/zams-cli/tests/v0300/) take the Zams
executable as their first argument. Set `ZAMS_OSDI_DIR` to the PDK bundle
root. `bsim.py` requires NumPy, SciPy and ngspice-47. `probit.py` fits
2,000 preamplifier decisions. `pdk.py` checks the StrongARM fixtures and
reports the chopping errors. `sar.py` compares the noisy SG13G2 converter
with a direct DFT of the recorded decisions. `pll.py` uses Icarus for an N=4 SG13G2 loop
with a linear pump, coherent reference modulation and white device noise
at 0.1 amplitude. The ring uses a transient tuning sweep and a shooting
phase-noise table. The separate LC example exercises the HB cross-check.

## Linear analyses

| Command | Setup | Interpretation |
| --- | --- | --- |
| `ac` | Deck phasors and `.ac` or unit excitation `--source Vin`. Choose `--start HZ` alone or add `--stop HZ --points N --scale log` | Complex voltage or current. `--xf` selects transfer functions and `--pz` poles and zeros |
| `noise` | `.noise V(out) Vin dec 10 1 1meg` or override `--probe 'v(out)' --source Vin` and frequency grid | Output PSD in V²/Hz. Input PSD in V²/Hz or A²/Hz according to source |
| `stb` | Insert zero-volt series source Vprobe and `.stb Vprobe DEC 20 1 1meg` | Directed double injection. Missing crossing leaves the corresponding margin empty |
| [`sim --stbtimes`](schemas.md#frozen-state-loop-stability) | Add a single-probe `.stb` sweep to a transient deck and choose settled times | Tian loop gain, margins and closed-loop right-half-plane pole count at each state |
| [`cosim --actimes` and `--stbtimes`](cosim-checks.md#frozen-ac-and-loop-stability) | Choose settled digital exchange times and include `.ac` or `.stb` in the analog deck | Gain and loop margins with the actual digital drives held at each boundary |
| `stb --periodic --period T` | Forced TR-BDF2 orbit. For smooth circuits, full spectrum through 64 MNA unknowns, then eight leading roots with Arnoldi residuals. Dense fallback through 512 | Check Tian sideband-zero margins and closed-loop Floquet multipliers. For smooth loops, apparent decay must also pass the forced PSS stability check. Reduce the maximum step if stability is unresolved. Marginal or growing modes coupled to the grounded probe invalidate it |

Use `zams stb --loops amp.sp --json` to place Tian probes at E/G controls, MOS and JFET gates, OSDI M and N controls and BJT bases. The search follows switch resistances at the operating point, transmission lines, mutually coupled inductors and n-ports. Switch controls stay frozen. Tian measures the actual transmission. See [probe placement and coverage](limits.md#automatic-feedback-search) for shared gates and `--parasitics`. Skipped probes appear under `not_analyzed` and give exit 5. `--max-loops` defaults to 32.

The grid comes from CLI overrides, `.stb`, `.ac` or 1 Hz to 1 THz with 100 intervals per decade. Across rising and falling crossings, `stb --loops` reports the lowest signed phase margin and its unity-gain frequency. It independently reports the lowest gain margin and its phase-crossing frequency. Null margins indicate missing crossings. `mismatch stb` uses the same selection on its own sweep and evaluates sigma and sensitivities at the selected crossings.

Linear `stb` uses adaptive samples between requested frequencies to bracket crossings. The printed grid stays unchanged. Each row reports the lowest signed phase and gain margins in the interval ending at that row, each with its own crossing frequency. Samples below the sweep start establish the phase branch only. Use a denser sweep around narrow resonances to check convergence.

Each probe leaves companion loops closed. Individual margins cannot establish overall stability. For a manual comparison use `stb --tian --probe Vtest` with a zero-volt series source in either orientation and the same sweep. Both use (Y12 + Y21) / (Y11 + Y22).

`.meas ac` uses continuous phase for `vp()` and `ip()`. Direct runs and `zams ac` use degrees. Batch runs (`-b` or `--batch`) default to radians. The unit applies to `FIND` and extrema as well as `WHEN` and `TRIG`/`TARG` thresholds. For example, a threshold of −45° is `vp(out)=-45` in a direct run and `vp(out)=-0.7853981633974483` in batch mode.

Inside `.control`, put `set units=degrees` or `set units=radians` before `ac` and `meas ac` to use the same unit in both modes. Phase starts at the principal angle, follows shortest arcs and restarts after zero phasors. Keep adjacent phase changes below 180° (π radians).

The `.noise` card and the `noise` command in `.control` accept an optional nonnegative integer after the stop frequency. Zams ignores this ngspice summary interval and computes the same spectra.

Resistor `.noise` adds `KF * |I|^AF / f^EF` A²/Hz to Johnson noise per copy, divided by effective area in m² when length is given. AF and EF default to 1. Zero bias gives zero flicker. R3_CMC signs body flicker by direction, so Zams uses its magnitude.

For directed `stb`, put the positive terminal of `Vprobe` on the return side and the negative terminal on the drive side. Positive DC loop gain denotes negative feedback. If the real part of the low-frequency gain is negative, check the probe orientation and feedback sign before using the reported margins.

Run `zams stb crates/zams-cli/examples/stb_feedback.sp --sens C1,C3 --json` on the [three-stage amplifier](../crates/zams-cli/examples/stb_feedback.sp). Add `--tian` for bidirectional gain. The adjoint refines the unity and −180° crossings and includes their motion and the change in DC bias. The log sweep must resolve one falling crossing of each kind. Unstable or marginal loops, ambiguous crossings and nonpositive margins fail the analysis.

Both `stb --sens` and `eye --sens` take flattened card parameters. Each row gives the metric's `value`, the parameter's `nominal` value, its signed derivative `sensitivity` and their product `normalized`. For example, increasing a capacitor by 1% changes the metric by approximately `0.01 * normalized`. Each metric ranks parameters by absolute impact, retaining input order for ties. Use `--json` for the full table or omit it for CSV.

Point both `--diff-probes Vp,Vn` from return to drive. Each mode is measured with the other closed.

### Level-1 BJT transit time and excess phase

For forward bias, the diffusion charge is `TF_eff * If / qb`, where
`TF_eff = TF * (1 + XTF * exp(Vbc / (1.44 * VTF)) * (If / (If + ITF))^2)`.
Voltages use the intrinsic junctions and the device polarity. `ITF` scales with area.
Zero `VTF` or `ITF` makes the corresponding factor one. Reverse bias uses nominal
`TF`. The charge Jacobian includes both voltage derivatives, including the
effect of collector voltage on base-emitter charge.
Both `XTF` and `PTF` must be finite and nonnegative.

`PTF` specifies degrees at `1 / (2 * pi * TF)` Hz. The delay
`td = TF * PTF * pi / 180` uses nominal `TF`. It leaves DC, depletion
charge, reverse transport, and base current unchanged.

- AC and noise multiply the intrinsic forward gain `gm + go` by
  `exp(-j * omega * td)`. Driven HB applies that phase to each signed
  harmonic of the forward transport current.
- Transient uses the Weil–McNamee filter `1 / (1 + s*td + (s*td)^2/3)`.
  For a step of length `h`, set `r = h / td`. The filtered current satisfies
  `(1 + 3*r + 3*r^2) * y = (1 + 3*r) * y_old + r * z_old + 3*r^2 * If/qb`,
  with `z = (y - y_old) / r`. The two private states start at `If/qb` and
  zero at the operating point. Each trial starts from the accepted states,
  which are included in checkpoints. Use a maximum step well below `td`
  to resolve the response. Zero delay adds no states.
- Pole-zero analysis and its transfer check use the same second-order
  rational filter on the forward gain. Its high-frequency magnitude and
  phase differ from the pure delay in an AC sweep.

For a reference check, clamp the collector at 1.2 V and drive the base of
a grounded-emitter NPN (`IS=1e-16 BF=100 TF=100p PTF=20`) at 0.7 V.
At 30 °C, ngspice 44.2 gave 12.56637° of collector current lag at 1 GHz
and 125.66371° at 10 GHz, consistent with the pure delay. For a 10 mV
pulse with 20 ps edges and a 0.25 ps maximum step, the accepted transient
samples followed the variable-step recurrence above to within 10 fA
using the initial operating point to infer the reference thermal voltage.

PSS, PAC, PNoise (including HB noise), autonomous HB and transient noise
reject nonzero BJT `PTF`, even when `TF=0`. The transient noise model
uses the instantaneous collector current for shot noise. AC sensitivity
and `mismatch stb` also reject nonzero BJT `PTF`.
`noise --sens` does not support any BJT, including plain BJTs with
`PTF=0` or no `PTF` specified. `compat --analysis noise-sens` rejects
the same devices.
For `mismatch ac` (including `--cmrr` and `--psrr`), JFETs and nonzero
BJT `PTF` require paired AC sweeps for all active draws. A built-in BSIM4
device selects paired sweeps for the entire circuit.

## RF

See [RF analysis](rf.md#rf) for harmonic balance, S-parameters, compression,
intermodulation, periodic steady state and phase noise.

<a id="event-shooting-and-cycle-energy"></a>
Use [event shooting and cycle energy](rf.md#event-shooting-and-cycle-energy)
to check a switched circuit over one period.

## Sensitivity

See [DC and AC sensitivities](sensitivity.md) for voltage and branch current objectives.

Use [`sens --design`](sensitivity.md#design-sensitivities) for shared SPICE parameters and adaptive transient metrics.

### Rank extracted wires

[Rank SPEF or DSPF segments](sensitivity.md#rank-extracted-wires) by their impact on a specification.

### Checkpointed transient sensitivity

[Set a checkpoint budget](sensitivity.md#checkpointed-transient-sensitivity) to trade replay time for memory.

### Rust solver adjoints

[Choose an objective and verify its gradient](sensitivity.md#rust-solver-adjoints) on the accepted grid.

## Variation and yield

See [Yield and aging](reliability.md) for high-sigma sampling, `.assert` limits and BTI/HCI stress.

```sh
zams mismatch dc --netlist divider.scs
zams mc --analysis dc --netlist divider.scs --probe 'v(out)' --runs 8 --seed 42 \
  --spec 'v(out) > 0.4' --min-yield 95
```

- `mismatch` projects statistical draws around nominal conditions. Choose `dc` for bias, `ac` for phasors, `tran` for terminal voltage or timing, `stb` for margins or `hb` for harmonics. DC sweeps carry the operating point forward to follow hysteresis. Capacitor, inductor, mutual coupling and diode charge draws contribute zero at DC. Transients start from the waveform value at time zero, even with an explicit DC bias. Set `--threshold` for a crossing time and add `--trigger` for a delay. Timing sensitivities are in seconds and variance contributions in s².
  DC, AC and transient mismatch use paired solves for built-in MOS threshold, gain and geometry draws (including MOS1 `VTO` and `KP`, BSIM4 `VTH0`, and instance `W` and `L`) and BJT `BF`. AC mismatch uses paired solves for every draw in a circuit with built-in BSIM4. Paired solves also cover draws that vary the copy count of a supported BJT, JFET, bare diode, switch or transmission line. HB and stability mismatch reject these changes.
- `mc` samples trials. Choose op (default), dc, tran, ac, stb, hb or cosim. `--variation all|process|mismatch` controls Spectre statistics. In mixed decks, `process` holds SPICE `gauss` and `agauss` expressions at their means. Both `mismatch` and `all` sample them. `--seed` fixes trial draws. `--param-seed` overrides the deck seed. Use `--jobs` within the thread budget.
  For a Spectre `dc param=...` scan, `mc --analysis dc` reports one row per bias per trial when the deck has no `.meas dc` card. Any `.meas dc` card changes the output to one row per curve per trial, even with only `--probe` on the command line. Probes then report the final bias.
  With `.trannoise`, `mc`, `study run` and `.tran ... sweep monte=N` use the deck's noise seed for trial zero and derive a new seed for each later trial. Captures in one trial replay the same noise.
- Spectre `dist=gauss` has no implicit cutoff. Use `truncate tr=4` to restrict the distribution to four standard deviations. Summary moments and quantiles use finite observations only.
- Repeat `--spec` for limits with `<`, `<=`, `>` or `>=`. Summary yields are fractions of all requested trials, including failures and unresolved measurements in the denominator. `--min-yield` requires specs and takes a percentage from 0 through 100. Exit 1 if any corner misses joint yield, 2 for an invalid target.
- `study sim --corner TT=tt.sp --corner SS=ss.sp --temp -40,27,125 --set vdd=1.6,1.8` sweeps named decks. Use `{corner}` in output paths to avoid collisions. Full JSON reports (`-o FILE.json`) preserve corner order in the flat `runs` array. `--json` takes no value. When stdout is truncated, the preview shows failed runs first, then unresolved runs. Group runs by `runs[].corner`. For failed corners, check `diagnostics[].corner`. For oscillator tuning use `study pss` with a probe and monotone `--vctrl` voltages. The default tuning source is Vctrl and signed gain is in Hz/V.
- For compatible `study sim` grids and seeded draws, workers share the execution tape and symbolic LU plan. Each point starts cold. Changes to circuit structure trigger a rebuild.
- [`study center plan.json --json`](schemas.md#deck-driven-centering) adjusts bounded deck parameters and verifies each candidate against corner limits.

### Worst operating point on a PVT grid

Use `study sim --analysis op` on static SPICE decks and choose `--worst min`
or `--worst max`. Add `--prune` to skip interior points whose voltage bounds
exclude them from the worst case. The [27-point example](cli.md#worst-operating-point-on-a-pvt-grid)
shows which points require cold solves and how to read the certified bound.

## Eye measurements and clock recovery

For the [terminated link](../crates/zams-cli/examples/eye_link.sp), measure a six-bit word at a fixed clock with

```sh
zams eye crates/zams-cli/examples/eye_link.sp --probe 'v(rx)' --ui 500p --bits 011010 --threshold 0.39 --sens Rdrv,Cload --json
```

Omit `--sens` to print just the four measurements. The word starts at zero and the DC-started TR-BDF2 transient must cover every UI. At `--sample-phase` (default half a UI), height is the lowest labeled one minus the highest labeled zero. The solver interpolates the strobe between accepted endpoints and finds crossings using the intermediate stage too. Crossing phases start at the strobe. Their range gives peak-to-peak jitter, width is one UI minus that range, and duty-cycle distortion is mean rising phase minus mean falling phase.

The adjoint holds the clock, bit labels, threshold and accepted time grid fixed. When several samples limit a metric, each active pair has its own row and the largest absolute impact sets the rank. The zero-based indices refer to the one and zero UIs for height or the latest and earliest crossing phases for timing. The crossing indices count events in time order, including ringing.

For the [inverting CMOS driver and RLC link](../crates/zams-cli/examples/eye_cmos.sp), the bit labels describe the receiver after inversion. Run `zams eye crates/zams-cli/examples/eye_cmos.sp --probe rx --ui 128p --bits 011010 --threshold 0.39 --sample-phase 106p --sens Mn.w,Mn.vto` to compare NMOS width and threshold. Use the DC bias without UIC, voltage clamps or forced inductor currents.

Run `zams wave eye link.zwf --probe 'v(rx)' --ui 1e-9 --cdr pll` for a 1 ns unit interval (UI). See [waveform commands](cli.md#waveforms) for related measurements.

`--phase` sets the time origin for folding crossing phases and defaults to zero seconds. For a pair of columns, the reader subtracts the negative terminal at each recorded timestamp before interpolating. The default threshold is zero volts for a pair and the midpoint of the observed finite extrema for a single column.

The JSON report gives `eye_width` in seconds for the threshold-free interval containing the UI center. A dwell at threshold occupies its entire interval. At the UI center, `eye_height` is the lowest upper-rail voltage minus the highest lower-rail voltage, in volts. Both measurements use linear interpolation between adjacent finite samples. In fixed-clock mode, the circular mean of the crossing phases sets the edge position within the supplied UI. The decision center lies half a UI later. Statistical mode uses the same edge position to align symbol histories. Its JSON `phase` gives the recovered edge time modulo the UI. `jitter_pp` is the range of the unwrapped crossing offsets and `jitter_rms` is their population standard deviation, both in seconds.

Between transitions the clock advances by an integer number of recovered UIs. An ambiguous count under ±1000 ppm holdover uncertainty or a phase wrap relative to the midpoint of the locked phase errors starts a new acquisition. Runs and nonfinite samples also start a fresh track. Only confirmed locked intervals contribute to recovered eye measurements. The report includes the mean recovered period `ui_hat` in seconds, `locked_transitions`, `lock_segments`, and `lock_losses`. Each locked transition contributes its TIE **before** phase and frequency correction.

Both clocks use the first crossing at each bit edge for the fit. The PLL ignores repeat crossings when updating its phase and frequency. The `repeat_crossings` field counts later crossings at the same edge, which still contribute to the raw eye measurements. The report estimates transition density `rho_t` from the number of complete inter-edge intervals divided by their total bit count. With F the fitted CDF, the solver finds the two crossings of `rho_t * (1 − F(x) + F(x − ui_hat)) = target_ber`. Their separation is `eye_width_at_ber`, and `tj_at_ber` is the remaining part of one UI, both in seconds. Zero random jitter uses the limiting step boundaries. Recovery and BER analysis require at least 64 qualifying transitions. A target below the modeled BER floor produces a closed-eye diagnostic. The reported opening is bounded by the measured eye width and total jitter is at least the observed peak-to-peak jitter, even when the model predicts a full UI of opening.

## Statistical eyes

Use `zams wave eye link.zwf --probe out --ui 40p --mode statistical --target-ber 0.001`
for an NRZ recording. Add `--modulation pam4` for three adjacent eyes.
Select a single run and set `--phase` to the symbol boundary in seconds.
Statistical mode recovers phase at mid-swing or zero for differential data.
Use `--threshold` to change the middle decision level independently.
PAM4 assumes equally spaced rails. Check that centers half a UI after
each boundary decode correctly before interpreting the result.

At 128 phases per UI, the analyzer groups each symbol with its previous
and next neighbors. Within each group it combines voltage shifts from
the two earlier symbols with the measured residuals. Add equal-weight
peak-to-peak jitter with `--dj` and Gaussian RMS jitter with `--rj` in
seconds. Both add to recorded jitter.

JSON `eyes` gives `eye_height` (V) between conditional tails at center
and `eye_width` (s) around center at the threshold. Default tail
probability is 0.001. The `peak_distortion_height` and
`peak_distortion_width` bounds combine extreme shifts and residuals.
Include transitions and long runs.

## EM and IR drop

Use [`zams emir`](emir.md) for wire currents, pad drop and ground bounce. Add `--thermal-audit` for DC device power balance.

## Noise ownership

[Rank or group noise sources](rf.md#noise-ownership) by device, instance,
subcircuit or extracted net.

## Diagnose an extracted limit

Run `zams why pex path.sp --parasitics path.dspf --spec 'td < 50p' --top-nets 5 --json -o blame.json` with a deck that defines `.meas tran td`. Use a named AC measurement or a stability metric (`ugbw`, `pm`, `gm`) with the corresponding sweep. For `settling`, supply `--probe 'v(out)'` and optionally `--initial`, `--target`, `--bits` and `--start`. Defaults are 0 to 1 V, 8 bits and time zero. For `f_0`, use an oscillator startup transient and `--probe 'v(tank)'`, or select `--engine hb` with a frequency estimate.

Each solve evaluates the entire metric. The schematic and full extraction cost two solves. A passing extraction ends there. Otherwise the screen uses RC magnitude including coupling, or an adjoint from the full solve for DC voltage and single-signal AC measurements. For a net with only capacitance, the RC screen estimates resistance from the median positive net resistance in the extraction. If all nets are capacitive, it ranks by capacitance. Repeat `--pair A,B` to keep differential nets together. Each selected net or pair costs two more solves. The final solve removes all selected nets together.

- `loo` is the full metric minus the metric without that group. `aoi` is the metric with just that group minus the schematic metric. Their difference measures interaction. Opposite signs or a contribution near zero on only one side indicate masking.
- `EXPLAINED` means the joint removal leaves at most 30% of the absolute shift. A larger residual gives `PARTIAL` and exit 5. Unresolved measurements and an indistinguishable shift give `INCONCLUSIVE` and exit 5.
- The spec check is informational. Inspect `summary.schematic_fails` and the spec check separately. A successful diagnosis can describe a failed circuit.

### Rank RC segments by loop gain

For a deck with a `.stb` card, run
`zams why pex loop.sp --budget --parasitics loop.dspf --lyrdb loop.lyrdb --json`.
Connect each DSPF or SPEF net to a schematic port or instance pin. Zams
uses the probe and first frequency from `.stb`. Override them with
`--probe Vprobe --start 1meg`.

Read `summary.pex_budget.payload` for the schematic and extracted gain
magnitudes. At the extracted DC bias, Zams ranks each resistance or
capacitance `p` by `|p dT/dp|`, where `T` is the Tian return ratio.
Net scores sum the segment magnitudes. Open `loop.lyrdb` in KLayout to
locate the segments. Coordinates are in micrometres. Segments without
coordinates have text-only markers.

In budget mode, `--spec 'gain >= 1'` checks the extracted magnitude and
exits 1 if it falls below 1. The log ratio `k_log` is informational.
