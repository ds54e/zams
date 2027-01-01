# Oscillators and event shooting

## Oscillator frequency sensitivities

Run the nonlinear LC example from the repository root.

```sh
zams osc crates/zams-cli/tests/analysis/leeson_rlc.sp --probe 'v(tank)' --sens C1,L1,Rloss --frequency 10k,100k --json
```

Without `--sens`, `osc` runs `pss --autonomous` and prints one period.
Use a `.tran` step that resolves the oscillation. A startup pulse must
settle to a constant before shooting. With `--sens`, you can also use
`.ic` and `.tran` with `uic` to seed a charged tank. Use `--start` to skip
early crossings and `--period` to supply a period estimate in seconds.

For autonomous PSS, allow enough startup time for the amplitude and mode
to settle. Before ending startup early, shooting compares the period,
both extrema and the circuit state at the rising crossing with the
preceding 16 cycles. This catches changes in another tank while the
probe amplitude appears steady. When less than one cycle remains, shooting
can use the last consistent pair. The solver checks transverse Floquet
stability before reporting the waveform. If several stable modes coexist,
use `--start` to select a later part of the transient.

The refined shooting mesh starts at 256 intervals per cycle and doubles
until the estimated step fits the `.tran` maximum step. This defaults to
the first `.tran` argument. Reduce the maximum step to check frequency
convergence. A tuning sweep uses the finest required mesh across its
voltage points so a mesh change cannot appear as a tuning shift.

Bare `--sens` selects resistors, inductors, capacitors, DC sources and MOS1
widths and lengths. To select individual device parameters, pass flattened
names such as `--sens Vdd,Cload,Mn1.w,Mn1.l,Mn1.kp`. The adjoint holds the
rising voltage section fixed. In `summary.sensitivities`, `df0_dp` gives
Hz per native parameter unit and `normalized` gives the signed fractional
frequency change per fractional parameter change. Rows are ranked by its
absolute value. For a nearly ideal LC tank, both L and C score near −0.5.

For white-only models, the perturbation projection vector (PPV) gives timing
diffusion in `diffusion_s` and one-period RMS jitter in `sigma_dT_s`.
With non-white noise declarations, `--sens` still reports deterministic
sensitivities and returns null for both noise fields in JSON.
Use `--frequency` with white-only models for nominal single-sideband phase
noise at offsets in Hz. Zero noise yields a null dBc/Hz level in JSON.
Only frequency and period are differentiated.

The certificate reports mesh agreement, orbit closure,
the neutral Floquet multiplier, its left eigenvector residual and the PPV
normalization error. The solver compares grids with N and 2N phase
intervals. It doubles N from 128 up to 8192 on Newton failures, unresolved
modes or disagreement between grids on frequency, waveform, sensitivities
or available diffusion. The isolated phase multiplier must be within 10⁻⁶
of one. Use `--intervals N` to fix the grids and reject a disagreement
immediately. The orbit solve uses one worker. `--threads` controls
independent parameter derivatives.

## Crystal and MEMS resonators

For a 10 MHz crystal with a series motional arm across node x and ground, run
`zams hb --netlist crystal.sp --autonomous --probe 'v(x)' --fund-band 9meg,11meg --harmonics 7 --resonator Lm,Rm,Cm`.
Replace the three element names with the inductor, resistor and capacitor in your deck.
Keep the internal nodes of that series arm free of other connections.

Read `sf` as the ratio of startup negative resistance magnitude to series loss.
The startup times `t_start_s` and `t_90_s` measure time from the thermal seed
to 10% and 90% of peak arm current. Check `one_minus_mu2` for the transverse
stability margin. The search stops at 64 times the first crossing current.
Closely spaced crossings or crossings above that limit can go undetected.

## Autonomous harmonic balance

Use an autonomous HB card such as `.hb auto 50meg 7 v(tank)` or supply the probe, nominal frequency and harmonic order on the command line. Each trim point and Monte Carlo trial starts from its own DC operating point.

The accepted oscillation frequency defaults to 0.9 through 1.1 times
`--fund`. Set `--band LO,HI` to override that interval. For free-running
HB, a small-signal resonance can seed an orbit even when the resonance is
outside the interval. The extended search spans one quarter of the lower
limit through four times the upper limit. The converged frequency must
still be in the requested interval. If a single-ended probe sees a passive
port, HB can try a differential peer while keeping the requested voltage
as the amplitude and phase reference. Use an explicit `v(p,n)` probe to
select the pair directly. If a higher harmonic order reveals an orbit
after a single-ended startup search failed, Monte Carlo counts a solver
failure at the requested order.

When an autonomous Monte Carlo trial finds an unstable HB orbit and the
deck supplies a `.tran` startup, it retries from a stable shooting orbit.
The retry keeps the original nominal frequency and must pass HB at the
requested order and the transverse stability check. If its refined frequency
is farther from the nominal frequency than the unstable orbit's frequency,
the trial reports `wrong_mode` (state 2), even when both lie in the accepted
band. An unresolved retry counts as a solver failure.

Free-running HB accepts the same omitted spectrum as driven HB, `reltol`/10
within 1e-6 to 1e-4. It first tries to meet 1e-6 and warns about each
retained harmonic above that. At the public limit of 31 harmonics, a
spectrum that needs the deck tolerance can use a private 63-harmonic
solve to resolve the timing adjoint. An excessive probe voltage tail
still fails verification. The Floquet phase multiplier and pointwise PPV
normalization must each stay within 1e-6 of unity for any `reltol`.

Free-running HB rejects a detected unstable transverse mode. A plain
spectrum can carry a `stability unverified` warning when the additional
adjoint residual or timing normalization check is inconclusive. Increase
the harmonic order or use `--cross-check` for an independent shooting check
before relying on that spectrum.

| Analysis | Options and interpretation |
| --- | --- |
| Temperature compensation | `study pss --corner TT=osc.sp --engine hb --trim tcxo --temp -40,0,25,85,125 --fit-order 3` fits ppm relative to `--ref-temp 25`. The reference is solved separately when absent. Use at least two more temperatures than the order. |
| Voltage tuning | `--trim vcxo --source Vtune --vctrl 0.03,0.04,0.05` checks the signed adjoint gain against the local finite difference within 1%. Use closer spacing for strongly curved responses. |
| Digital tuning | `--trim dco --code-param code --bits 10 --band 40meg,60meg` gives a signed endpoint LSB, DNL for the step ending at each code and endpoint INL. A zero or reversed step sets `nonmonotonic`. With `--major-carry-only`, global monotonicity is unknown. |
| Variation | `mc --autonomous --runs 100 --seed 42 --max-swing 1.5 --report summary` counts each oscillator state. Frequency ppm uses the nominal HB frequency. Swing is half peak-to-peak in volts. Yield counts only state 0 and divides by all requested trials. |
| AM and PM | `hb --autonomous --pxf 100k,10k,1k --source Vtune` combines the two normalized carrier sidebands. At low offset, compare `fm_pm_hz` with the magnitude of `--sens Vtune`. |
| Timing adjoint | `--ppv-out FILE` writes uniform phase samples in radians and zero-based MNA row indices. The PPV and its angular-frequency multiple use s/C and rad/C on KCL rows, 1/V and rad/(V s) on KVL rows. |

The frequency uncertainty estimate projects the independent residual onto the timing adjoint and includes a floating-point floor. Trim requires at most one part per billion and one thousandth of the effective linewidth. Each DCO step also requires combined uncertainty at most 1% of the absolute endpoint LSB. Increase harmonic order to check convergence. The shooting cross-check uses both Richardson frequency and mesh error with a limit of `min(0.001, 0.1/Q_eff)`, where `Q_eff = pi / -ln(rho)` and rho is the largest transverse multiplier magnitude.

For autonomous HB phase noise, `--top-k K` adds source and signed sideband ranks. Add the displayed parts and one copy of `others_psd` per offset. With `--flicker`, request `--jitter-band LO,HI` explicitly with positive LO. The near-carrier model retains each baseband power law and treats translated power as white. Integrated flicker phase variance above 0.1 rad² is rejected. Use `--allan TAU,...` for dimensionless fractional-frequency Allan deviation over averaging times in seconds spanning at least ten cycles. RAW contains one point per offset.

For white phase noise, smooth autonomous shooting compares device timing
diffusion on N and 2N intervals. A change above 1% triggers refinement
up to N = 8192. If the check still fails, reduce the maximum step on
`.tran` to resolve short noise pulses.

Autonomous HB and smooth shooting evaluate the timing sensitivity at each
offset, including with `--flicker`. The white noise and jitter reported by
`osc --sens` use the same smooth shooting response. With built-in MOS1,
`osc --sens` warns and uses its native zero-offset PPV projection. The near-carrier approximation follows
the mean charges and fluxes of the bias network while treating the carrier
harmonics as quasi-static. A tuning capacitor can suppress the contribution
of a bias resistor above its pole. A coupling capacitor can admit noise
from a path that has no DC response. Smooth shooting uses up to 31
harmonics of the verified orbit for this correction when the slowest
transverse decay rate is below half the carrier frequency. Otherwise
it retains the full shooting adjoint to preserve fast edges.

`diffusion_s` describes long-term white noise. The white `sigma_dT_s`
estimate integrates the fractional-frequency spectrum up to half the
oscillation frequency. Shooting ranks devices by their shares of this
one-period variance. HB integrates the phase spectrum over the requested
jitter band. Both integrals refine frequency intervals adaptively to resolve
peaks in the bias response. The Allan model uses the low-offset coefficients.

Use offsets well below the carrier. Both engines warn above the slowest
transverse decay rate, `-f0 ln(rho)/(2 pi)` in Hz, where other modes can
also affect the carrier sidebands. Check individual bias paths with
`hb --autonomous --pxf` and a zero-valued test source. A source with
one-sided density S contributes `S * pm_mag² / 2` to the linear
single-sideband level.

## Event shooting and cycle energy

Run `zams pss --poincare --netlist buck.sp --period 10u --probe 'v(out)'`
on a fixed BE or TR-BDF2 mesh. For autonomous operation use `--section 0,high`
for switch zero turning on or `0,low` for off. Land within four estimated
periods. Both grids must pass Floquet stability.

Use `--power-breakdown` for signed energy CSV (positive into devices).
Both grids must balance to 0.1% of delivered energy. Rows must agree to
0.1% of their largest component plus one millionth of delivered energy.
Reduce the maximum step on failure. Zero on-resistance is unsupported.

## Relaxation oscillators and switched rings

Use `pss --autonomous --poincare --netlist ring.sp --period 1u` with a
transient startup and a period estimate. The default section is `0,high`.
Use `--start` to skip startup and `--section` to select another switch edge.
Without a probe the table shows signed period sensitivity in seconds per volt
and the timing normalization on both sides of each landing. With a voltage
probe it shows one waveform starting between landings.

For timing diffusion use `pss --pnoise --autonomous --poincare --netlist ring.sp --period 1u --frequency 1k,10k`.
Add `--threshold-noise 'S1=10u@100meg,S2=5u@200meg'` for independent threshold
samples in RMS volts at the specified bandwidths in Hz. Each bandwidth times
the shortest interval between samples of that guard must reach three.
Flicker and direct white noise feedthrough to a sampled guard are unsupported.
`sigma_dT_s` reports RMS jitter between successive returns to the selected
section. The threshold samples at the start and end are independent. An
interior crossing contributes the same sample to both adjoining intervals.
The solver follows the effect of earlier samples through the section map
and reports an error if the sensitivity fails to decay within 1024 cycles.
When a transverse mode decays below half the carrier frequency, the
phase spectrum uses the section map at each positive offset. This includes
filtering of device and threshold noise across successive returns.
The device contribution to `sigma_dT_s` still uses the zero-offset
diffusion projection. It can overestimate or underestimate jitter in
the presence of slow bias networks.

`diffusion_s` includes the long-term threshold contribution
`threshold_diffusion_s`. For many periods N, the accumulated RMS timing
error approaches √(N × diffusion_s × period_s). With threshold noise,
using N = 1 in that expression can overestimate single-period jitter.
Reduce the transient maximum step if the two grids disagree or the timing
normalization fails. Grazing and changes in event order invalidate the result.

## Autonomous HB with a measured tank

Connect a measured network with terminal pairs in file order, for example
`Ytank out 0 return 0 nport file="tank.s2p"`. Give the oscillator a nonlinear
amplitude limiter and a DC bias path. Use `pss --autonomous --engine hb --netlist vco.sp --fund 1g --harmonics 7 --probe 'v(out)'`
or add `--pnoise` and `--frequency 10k,100k`. The passive fit must
have zero delay, meet the relative RMS limit of −60 dB (−50 dB with
`passivity=clip`) and fit in 64 added dynamic states across the circuit.
The fundamental must be at or above the first measured frequency. Include
low-frequency data to constrain the fit near the carrier. The highest HB
harmonic and its upper noise sideband must fit below or at the last sample.
Timing noise includes correlated thermal emission from the network.
The thermal modes follow the timing adjoint's frequency convention.
The bias response uses the offset at baseband and the unshifted carrier
harmonics for the other bands.
HB rankings group each network's thermal modes by signed sideband.
Labels such as `nport[0]` use zero-based network order.

Autonomous shooting supports these networks with total noise reporting.
White diffusion, including `--poincare`, requires measurements through
harmonic floor((M − 1) / 2) for M intervals on the refined mesh. For
shooting with `--flicker`, the maximum order at each offset is the smaller
of the mesh order and floor((fmax − offset) / f₀). At least the first pair
of sidebands must fit.

Two additional PSS tables use the same autonomous HB options.

- `--vswr 2 --load-port P1 --points 12` replaces the named RF termination
  with a series RLC load and a 1 GΩ resistor across the port pins. This gives
  an AC-coupled port a DC return. The port must have zero DC drive. Tuning
  and power include the resistor, so the target load conductance must exceed
  1 nS. The sweep reports the realized reflection at the oscillation
  frequency, shift from the matched load and total load power in watts.
  Each point must pass the
  transverse Floquet test and reach a reflection error of at most 1e-9.
- `--inject out,0 --inject-amps 1u --inject-hz 999meg` uses peak current
  and fundamental injection. The table gives the lock half-width in Hz and
  normalized spectral line amplitudes and powers. Outside lock the lines
  extend from the injected tone toward the free-running carrier. Reduce the
  injection if the timing perturbation exceeds the weak-injection limit of 0.01.
