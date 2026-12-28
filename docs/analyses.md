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

```sh
zams char --liberty cell.toml --out cell.lib
zams char --ibis pad.toml --out pad.ibs --format json
```

## Bias, sweep and transient

| Command | Required input or override | Readout |
| --- | --- | --- |
| `op` | `--netlist FILE`. On native models select `--devices`, `--instance NAME` or `--op-info` | Named voltages and signed currents for ordinary decks, native operating variables for OSDI |
| `dc` | `.dc` or `--source Vin --start 0 --stop 1 --step 0.1`. Without a sweep, solve one bias | `--probe 'v(out)'` or branch current. `--tf` selects transfer analysis |
| `dc --gm-id` | Native device and bias sweep. Select a flattened `--instance` | Signed `gm_S`, `id_A` and gm divided by absolute Id. Near-zero current can give a null ratio |
| `sim` | `.tran`, optional `--probe` list, `--wave-out run.zwf`, `--json-out stats.json` | Print grid through stop time, measurements and solver statistics |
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
same pole frequencies. The second run bisects every accepted time step,
including steps shortened by adaptive error control. A change in sigma
above 2% or insufficient time resolution to bisect a step gives exit 5.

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

## Integer-N PLL noise

Run `rf --pll-noise crates/zams-cli/tests/v0300/plla.json --json` from the
repository root for a [three-deck example](../crates/zams-cli/tests/v0300/plla.json).
Give a positive integer `n`, reference frequency `fref_hz`, pump current
`icp_a` and increasing positive `offsets_hz` up to half the reference
frequency. The grid defines the integration band. Bracket unity gain and
sample corners densely for trapezoidal integration. Deck paths are relative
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
| `stb --periodic --period T` | Forced TR-BDF2 orbit. For smooth circuits, full spectrum through 64 MNA unknowns, then eight leading roots with Arnoldi residuals. Dense fallback through 512 | Check Tian sideband-zero margins and closed-loop Floquet multipliers. Marginal or growing modes coupled to the grounded probe invalidate it |

Use `zams stb --loops amp.sp --json` to place Tian probes at E/G controls, MOS and JFET gates, OSDI M and N controls and BJT bases. The search follows switch resistances at the operating point, transmission lines, mutually coupled inductors and n-ports. Switch controls stay frozen. Tian measures the actual transmission. See [probe placement and coverage](limits.md#automatic-feedback-search) for shared gates and `--parasitics`. Skipped probes appear under `not_analyzed` and give exit 5. `--max-loops` defaults to 32.

The grid comes from CLI overrides, `.stb`, `.ac` or 1 Hz to 1 THz with 100 intervals per decade. Across rising and falling crossings, `stb --loops` reports the lowest signed phase margin and its unity-gain frequency. It independently reports the lowest gain margin and its phase-crossing frequency. Null margins indicate missing crossings. `mismatch stb` uses the same selection on its own sweep and evaluates sigma and sensitivities at the selected crossings.

Each probe leaves companion loops closed. Individual margins cannot establish overall stability. For a manual comparison use `stb --tian --probe Vtest` with a zero-volt series source in either orientation and the same sweep. Both use (Y12 + Y21) / (Y11 + Y22).

`.meas ac` uses continuous phase for `vp()` and `ip()`. Direct runs and `zams ac` use degrees. Batch runs (`-b` or `--batch`) default to radians. The unit applies to `FIND` and extrema as well as `WHEN` and `TRIG`/`TARG` thresholds. For example, a threshold of −45° is `vp(out)=-45` in a direct run and `vp(out)=-0.7853981633974483` in batch mode.

Inside `.control`, put `set units=degrees` or `set units=radians` before `ac` and `meas ac` to use the same unit in both modes. Phase starts at the principal angle, follows shortest arcs and restarts after zero phasors. Keep adjacent phase changes below 180° (π radians).

The `.noise` card and the `noise` command in `.control` accept an optional nonnegative integer after the stop frequency. Zams ignores this ngspice summary interval and computes the same spectra.

Resistor `.noise` adds `KF * |I|^AF / f^EF` A²/Hz to Johnson noise per copy, divided by effective area in m² when length is given. AF and EF default to 1. Zero bias gives zero flicker. R3_CMC signs body flicker by direction, so Zams uses its magnitude.

For directed `stb`, put the positive terminal of `Vprobe` on the return side and the negative terminal on the drive side. Positive DC loop gain denotes negative feedback. If the real part of the low-frequency gain is negative, check the probe orientation and feedback sign before using the reported margins.

Run `zams stb crates/zams-cli/examples/stb_feedback.sp --sens C1,C3 --format json` on the [three-stage amplifier](../crates/zams-cli/examples/stb_feedback.sp). Add `--tian` for bidirectional gain. The adjoint refines the unity and −180° crossings and includes their motion and the change in DC bias. The log sweep must resolve one falling crossing of each kind. Unstable or marginal loops, ambiguous crossings and nonpositive margins fail the analysis.

Both `stb --sens` and `eye --sens` take flattened card parameters. Each row gives the metric's `value`, the parameter's `nominal` value, its signed derivative `sensitivity` and their product `normalized`. For example, increasing a capacitor by 1% changes the metric by approximately `0.01 * normalized`. Each metric ranks parameters by absolute impact, retaining input order for ties. Use `--format json` for the full table or omit it for CSV.

AC and noise multiply intrinsic BJT forward transport gain by `exp(-j * omega * TF * PTF * pi / 180)`. DC is unchanged. Transient and HB reject nonzero delay. AC and noise sensitivity, `mismatch ac` (including `--cmrr` and `--psrr`) and `mismatch stb` reject nonzero BJT `PTF`.

Point both `--diff-probes Vp,Vn` from return to drive. Each mode is measured with the other closed.

## RF

With a 1 MHz LO, `zams hb --netlist rf_mixer.sp --probe 'v(out)' --pac 100k` gives 0.5 V/V at −900 kHz and 1.1 MHz in the [mixer example](../crates/zams-cli/examples/rf_mixer.sp). See `zams hb --help` for advanced analyses.

| Task | Invocation pattern and interpretation |
| --- | --- |
| RFIC studies | [`study rfic PLAN.json`](schemas.md#rfic-study-plans) grades two-port gain, noise, stability, linearity and power amplifier efficiency across corners |
| HB | Set `.hb FUND K` or `--fund HZ --harmonics K`. Increase K to check convergence. For shooting double `--samples` from 64 |
| HB power sweep | Use `--drive-amplitudes` with increasing positive peak voltages and `--drive-source` to select the SIN source. The [diode amplifier example](../.github/release-notes/v0.43.0.md#rf-power-sweeps) reports gain, HD2, HD3, THD and input P1dB in peak volts |
| P1dB | `rf --netlist amp.sp --f1 1e9 --rs 50 --rl 50 --p1db`. Bracket port 2 compression with `--start-dbm`, `--stop-dbm` and `--step-db`. Add `--engine qphb --fund2 1.01e9` to compare single-tone and equal-power two-tone drive |
| IP3 | Use `--ip3 1.01e9` with the same ports. Shooting (default) and HB report F1. QPHB checks both IM3 sides to 0.1 dB at K+2 and double grid density, then extrapolates IIP3 to zero drive. IP3 alone supports `--report summary` |
| Two-tone IMD3 | Run `zams hb rf_imd3.sp --tones 1g,1.001g --probe 'v(out)' --imd3 --rs 50 --rl 100 --format json` on the [diode mixer](../crates/zams-cli/examples/rf_imd3.sp). Each row pairs a carrier with its adjacent IM3 product. Add half their dB separation to available input power or carrier output power for finite-drive IIP3 or OIP3. Repeat with `--set vpk=707.945784u` for a 3 dB input drop and check for a 9 dB drop at both products. |
| QPNOISE | `hb --tones 1e6,1.1e6 --probe 'v(out)' --pnoise 1003,2003` reports total output PSD. Requires a stable common period within the mesh budget. Avoid DC translations with `--flicker` |
| Load-pull | For a linear amplifier use `rf --engine hb --fund 1meg --harmonics 1 --load-pull '0;0.4;-0.4' --pin-dbm 0`. Supply a DC bias path because the tuner is open at DC. Distinguish accepted and available power |
| SP | `zams sp --netlist ports.sp` with `P1 in 0 port=1 z0=50 dc=0` and `.sp DEC 10 1meg 1gig`. For pumped ports use `rf --engine hb --hot-s --pin-dbm P` |
| Touchstone step response | `zams sp step link.s2p --entry 2,1 --stop 1n` fits the two-port network and writes a CSV of the forward response through 1 ns. Check the [measured bandwidth](limits.md#measured-channels-and-statistical-eyes) before interpreting the edge |
| PSS | `pss --netlist osc.sp --autonomous --probe 'v(out)' --period 1e-9` guesses the period. Omit `--autonomous` for a known period |
| PAC | `pss --pac --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --sideband 1` |
| PNOISE | `pss --pnoise --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --readout average` or `sampled`. Driven totals default to white noise. Add `--flicker` or set `flicker=yes` on `.pnoise` or `.hbnoise` |
| Envelope | `rf --engine envlp` with one carrier and `--am`, `--pulse`, `--pwl` or `--iq`. Use `--dtau` ≥ two periods or `--adaptive --stop SEC` |
| Crystal | `hb --autonomous --fund-band 9meg,11meg --resonator Lm,Rm,Cm --probe 'v(x)'` checks startup and full-circuit stability |

On a voltage source, `portnum` or `z0` identifies an RF port. For example,
`V1 in 0 DC 0 AC 1 portnum 1 z0 50` specifies both. The two options accept
spaces or `=` in either order. The default is 50 Ω. Port noise options on a
plain voltage source are an error. SP excites each selected port in turn.
DC and AC drive the port through its impedance. Without
`.ac` or a grid override, `zams ac` uses the `.sp` grid for these ports.

In `.noise`, every RF port contributes independent Johnson noise, even when
the input reference is another source. Native runs default to `noise=on`
and `noisetemp_k=290`. The ngspice batch interface and `--ngspice-compat`
default to `noise=off`. Set `.options portnoise=on` or `.options portnoise=off`
to change the deck default. An explicit setting on a port takes precedence.
`noise=1` and `noisy=1` enable noise. `noise=0` and `noisy=0` silence it.

For example, `P1 in 0 z0=50 noise=on noisetemp_k=77` has an open-circuit
voltage PSD of `4 k · 77 K · 50 Ω`. The temperature must be finite and at
least 0 K. It stays fixed across `.temp` sweeps. Bare `noisetemp` is rejected
because Celsius and Kelvin differ by 273.15 degrees. Silencing a port leaves
its impedance, DC bias and signal gain unchanged.

For a matched two-port, the linear noise factor is
`F = 1 + N_DUT,out / (k · 290 K · B · G_T)`. Here `B` is the bandwidth,
`G_T = |S21|²` and `N_DUT,out` is the output noise power generated inside
the device under test. The reported noise figure is `10 log10(F)` in dB.
SP excludes the selected source and load from DUT noise. Unselected ports
remain inside the measured circuit and contribute noise when enabled.

For `noise --sens`, an RF input uses its open-circuit drive and reference
impedance at 290 K. The noise figure excludes that port and the first other
port across the output nodes, in either polarity. All enabled ports contribute
to the total output PSD. An ordinary voltage or current input keeps the
50 Ω default at circuit temperature even with an RF load. With an explicit
source resistor, `--rs Rs` tracks its resistance and temperature when computing
the noise figure and its derivatives.

Driven single-tone and two-tone HB check omitted harmonics on independent
phase grids. The relative limit is `reltol / 10`, bounded between `1e-6`
and `1e-4` (default `1e-5`). Each AC equation uses its own retained signal
scale. The check adds one tenth of `abstol` for current or `vntol` for
voltage, using at most the default of 1 pA or 1 µV respectively. The
combined limit stays within `reltol` bounded to the same range. A large
DC bias cannot mask missing AC harmonics. Increase the harmonic order
first. For a stage crossing threshold, try `--harmonics 31` and compare
the result with `pss` over one period.

Driven HB, QPHB, forced PSS and PAC reject growing Floquet modes. Proven unstable orbits exit 4 (`DRIVEN_ORBIT_UNSTABLE`) and unresolved stability exits 5. JSON tables contain `stability`, `reason_code` and no result rows. Event shooting refines steps to resolve rapid continuous growth before accepting a stable return.

With load-pull, a shunt capacitor or other energy storage can require a broadband conductance for the Floquet check. Higher harmonics default to matched loads (Gamma = 0). A nonzero fundamental with matched harmonics, complex Gamma, a short (Gamma = −1) or different reflections across harmonics can leave stability unknown. One unresolved point stops the sweep with exit 5 and no rows.

For a broadband resistive load, run each real Gamma (−1 < Gamma ≤ 1) separately and repeat it at every retained harmonic. For example, use `rf --engine hb --fund 1meg --harmonics 3 --load-pull 0.4 --harmonic-loads '2:0.4;3:0.4' --pin-dbm 0`. This changes the harmonic terminations, which can affect nonlinear amplifiers.

`rf --nf --engine hb` reports white noise only. If a device declares model flicker, omit `--top-k` to get the total noise figure. The reference sideband still selects the signal gain.

For single-tone `hb --pnoise` and `rf --nf --engine hb`, matching full and half-band powers can miss a conversion harmonic above K. An independent oversampled grid checks the fraction of each flow and charge derivative's mean square outside ±K. `--noise-truncation-tol` limits both this fraction and the relative difference between the two PSD folds (default 0.01). Increase `--harmonics` if either check reports truncation. Both checks precede sideband filtering and ranking.

Two-tone noise defaults to white noise, including at the beat frequency. Use `--flicker` to include flicker away from DC translations. An independent oversampled grid checks for omitted conversion energy. Increase the harmonic order if the check reports truncation.

For `rf --engine hb` IP3 choose at least two harmonics and avoid overlapping sidebands. For shooting avoid integral 2 F2 / F1.

For `hb --imd3`, select a voltage with `--probe` and run the two-tone analysis separately from other readouts and drive sweeps. Match the two frequencies to equal-peak SIN voltage sources in the deck. The higher frequency must be less than twice the lower one so the lower IM3 product stays positive. Use diamond order 3 or higher, or at least 2 on each box axis. The power references `--rs` and `--rl` must be positive and finite. Each defaults to 50 Ω. Include the actual source and load networks in the deck.

Run the [MOS1 amplifier](../crates/zams-cli/examples/rf_imd3_mos.sp) with `--tones 2.4g,2.424g --probe 'v(out)' --imd3 --rs 50 --rl 75`. Both the two-tone orbit and the blocker reference with the higher tone muted must pass stability checks before either intercept is reported. To exercise the common-period Floquet limit, change the `Vhi` frequency in a copy of the deck to `2.401g` and use `--tones 2.4g,2.401g`. The longer beat period exceeds the mesh budget. Expect exit 5, `UNKNOWN` stability and no intercept rows.

### Event shooting and cycle energy

See [event shooting and cycle energy](oscillators.md#event-shooting-and-cycle-energy) for `pss --poincare` and `--power-breakdown`. The [oscillator guide](oscillators.md) covers HB trim, phase noise, Allan deviation, yield, threshold jitter, EM tanks and pulling.

Run `zams pss --poincare --netlist buck.sp --period 10u --probe 'v(out)'`
on a fixed BE or TR-BDF2 mesh. For autonomous operation use `--section 0,high`
for switch zero turning on or `0,low` for off. Land within four estimated
periods. Both grids must pass Floquet stability.

Use `--power-breakdown` for signed energy CSV or JSON (positive into devices).
Both grids must balance to 0.1% of delivered energy. Rows must agree to
0.1% of their largest component plus one millionth of delivered energy.
Reduce the maximum step on failure. Zero on-resistance is unsupported.

See [Switching converters and PMIC checks](pmic.md) for stepped-sine FRA, event PAC and PSTB, and PMIC manifests.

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
  DC, AC and transient mismatch use paired solves for draws that vary the copy count of a supported BJT, JFET, bare diode, switch or transmission line. HB and stability mismatch reject these changes.
- `mc` samples trials. Choose op (default), dc, tran, ac, stb, hb or cosim. `--variation all|process|mismatch` controls Spectre statistics. `--seed` fixes trial draws. `--param-seed` overrides the deck seed. Use `--jobs` within the thread budget.
  With `.trannoise`, `mc`, `study run` and `.tran ... sweep monte=N` use the deck's noise seed for trial zero and derive a new seed for each later trial. Captures in one trial replay the same noise.
- Spectre `dist=gauss` has no implicit cutoff. Use `truncate tr=4` to restrict the distribution to four standard deviations. Summary moments and quantiles use finite observations only.
- Repeat `--spec` for limits with `<`, `<=`, `>` or `>=`. Summary yields are fractions of all requested trials, including failures and unresolved measurements in the denominator. `--min-yield` requires specs and takes a percentage from 0 through 100. Exit 1 if any corner misses joint yield, 2 for an invalid target.
- `study sim --corner TT=tt.sp --corner SS=ss.sp --temp -40,27,125 --set vdd=1.6,1.8` sweeps named decks. Use `{corner}` in output paths to avoid collisions. `--json-out -` returns ordered `corners` with `name` and `runs`. For oscillator tuning use `study pss` with a probe and monotone `--vctrl` voltages. The default tuning source is Vctrl and signed gain is in Hz/V.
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
zams eye crates/zams-cli/examples/eye_link.sp --probe 'v(rx)' --ui 500p --bits 011010 --threshold 0.39 --sens Rdrv,Cload --format json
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

At 128 phases per UI, the analyzer combines four-symbol histories, older
voltage shifts and residuals for each ordered pair. Add equal-weight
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

`noise --top-k` and `hb --autonomous --pnoise --top-k` show the OSDI device path, source and index, for example `x1.n1.flicker[9]`. The latter also gives the sideband.

Use `zams noise amp.sp --group-by subckt --json -o all.csv` with a `.noise` sweep. Choose `instance` for the enclosing instance path (top-level devices keep their names), `subckt` for the original master or `(top)`, or `net` for the extracted resistor owner. Device noise stays in `(devices)` in net mode.
For stitched DSPF cells, `net` includes the instance path. For example, `x1.b` and `x2.b` report separate contributions even when both instances use the same DSPF file. Flat extractions keep their net names.

For typed Verilog-AMS, `--top-k` combines equal labels within each instance
and names the rows by path and label, such as `r1.thermal`. Anonymous sources
use the instance path. Top-level labels stand alone. `--group-by instance`
combines all sources per instance. The filename identifies the top module.

The solver retains the original total. `residual_psd` gives the difference between that total and the sum of all groups. JSON `summary.groups` ranks up to 20 groups by trapezoidal integration over frequency. A single frequency uses its PSD directly. For multiple parameter points, `summary.groups` contains one entry per point in sweep order. Each entry has a zero-based `index` and its own ranked `groups` array. CSV stdout and the output file contain every frequency and group. Omit `--top-k` when grouping.

The same grouping applies to forced single-tone HB white noise and autonomous shooting white phase noise. Shooting reports linear single-sideband PSD alongside the carrier and level in dBc/Hz. Grouping rejects flicker, forced shooting, two-tone HB and autonomous HB.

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
