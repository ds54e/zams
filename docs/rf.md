# RF and noise analysis

Run the mixer and amplifier examples from `crates/zams-cli/examples`.
For small-signal AC and noise sweeps, see [linear analyses](analyses.md#linear-analyses).
For loop noise from a charge pump, filter and oscillator, see
[integer-N PLL noise](analyses.md#integer-n-pll-noise).

## RF

With a 1 MHz LO, `zams hb --netlist rf_mixer.sp --probe 'v(out)' --pac 100k` gives 0.5 V/V at −900 kHz and 1.1 MHz in the [mixer example](../crates/zams-cli/examples/rf_mixer.sp). See `zams hb --help` for advanced analyses.

| Task | Invocation pattern and interpretation |
| --- | --- |
| RFIC studies | [`study rfic PLAN.json`](schemas.md#rfic-study-plans) grades two-port gain, noise, stability, linearity and power amplifier efficiency across corners |
| HB | Set `.hb FUND K` or `--fund HZ --harmonics K`. Increase K to check convergence. For shooting double `--samples` from 64 |
| HB power sweep | Use `--drive-amplitudes` with increasing positive peak voltages and `--drive-source` to select the SIN source. The [diode amplifier example](../.github/release-notes/v0.43.0.md#rf-power-sweeps) reports gain, HD2, HD3, THD and input P1dB in peak volts |
| P1dB | `rf --netlist amp.sp --f1 1e9 --rs 50 --rl 50 --p1db`. Bracket port 2 compression with `--start-dbm`, `--stop-dbm` and `--step-db`. Add `--engine qphb --fund2 1.01e9` to compare single-tone and equal-power two-tone drive |
| IP3 | Use `--ip3 1.01e9` with the same ports. Shooting (default) and HB report F1. QPHB checks both IM3 sides to 0.1 dB at K+2 and double grid density, then extrapolates IIP3 to zero drive. IP3 alone supports `--report summary` |
| Two-tone IMD3 | Run `zams hb rf_imd3.sp --tones 1g,1.001g --probe 'v(out)' --imd3 --rs 50 --rl 100 --json` on the [diode mixer](../crates/zams-cli/examples/rf_imd3.sp). Each row pairs a carrier with its adjacent IM3 product. Add half their dB separation to available input power or carrier output power for finite-drive IIP3 or OIP3. Repeat with `--set vpk=707.945784u` for a 3 dB input drop and check for a 9 dB drop at both products. |
| QPNOISE | `hb --tones 1e6,1.1e6 --probe 'v(out)' --pnoise 1003,2003` reports total output PSD. Requires a stable common period within the mesh budget. Avoid DC translations with `--flicker` |
| Load-pull | For a linear amplifier use `rf --engine hb --fund 1meg --harmonics 1 --load-pull '0;0.4;-0.4' --pin-dbm 0`. Supply a DC bias path because the tuner is open at DC. Distinguish accepted and available power |
| SP | `zams sp --netlist ports.sp` with `P1 in 0 port=1 z0=50 dc=0` and `.sp DEC 10 1meg 1gig`. For pumped ports use `rf --engine hb --hot-s --pin-dbm P` |
| Touchstone step response | `zams sp step link.s2p --entry 2,1 --stop 1n` fits the two-port network and writes a CSV of the forward response through 1 ns. Check the [measured bandwidth](limits.md#measured-channels-and-statistical-eyes) before interpreting the edge |
| PSS | `pss --netlist osc.sp --autonomous --probe 'v(out)' --period 1e-9` guesses the period. Omit `--autonomous` for a known period |
| PAC | `pss --pac --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --sideband 1` |
| PNOISE | `pss --pnoise --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --readout average` or `sampled`. Driven totals default to white noise. Add `--flicker` or set `flicker=yes` on `.pnoise` or `.hbnoise` |
| Envelope | `rf --engine envlp` with one carrier and `--am`, `--pulse`, `--pwl` or `--iq`. Use `--dtau` ≥ two periods or `--adaptive --stop SEC` |
| Crystal | `hb --autonomous --fund-band 9meg,11meg --resonator Lm,Rm,Cm --probe 'v(x)'` checks startup and full-circuit stability |

Driven HB rejects `.option method=...` and `.trannoise fmax=...` (including
`.option trannoise_fmax=...`) when the deck has no `.tran`. In a mixed deck
these settings apply to the transient analysis. Use `--harmonics` to adjust
HB resolution and `--pnoise` for periodic noise.

For single-tone HB, a PULSE or repeating PWL voltage source connected directly to a nonlinear device must retain enough harmonics to keep the omitted RMS voltage within 1% of the source’s AC RMS voltage. A narrow gate pulse can otherwise disappear below the switching threshold. Increase `--harmonics` or use `pss` if HB reports harmonic truncation.

For the sweeps of `zams rf`, the default Newton tolerances are
`reltol=1e-9`, `abstol=1e-13` A and `vntol=1e-10` V. Set any of these in
`.options` to override it. With shooting, check convergence by doubling
`--samples`.

HB also limits the spectrum beyond the retained harmonics. The relative limit
is `reltol`/10 within 1e-6 to 1e-4, for driven, two-tone, envelope and
free-running HB. Single-tone and two-tone P1dB, load-pull and hot-S
use 1e-4 unless the deck sets `reltol`. HB and QPHB IP3 use 1e-6 even
with a loose Newton tolerance. When hot-S falls back to finite differences,
it checks the port derivatives at two probe amplitudes and two harmonic
orders. At K=31 the comparison uses K=23. It also checks the incremental
current balance above K on oversampled grids, since both orders can miss
the same mixing products. If HB reports harmonic truncation, increase `--harmonics`.
Raise `reltol` only if its error is acceptable. `rf --engine qphb --ip3
--report summary` stops once both intercepts are resolved.

### Port impedance and noise figure

On a voltage source, `portnum` or `z0` identifies an RF port. For example,
`V1 in 0 DC 0 AC 1 portnum 1 z0 50` specifies both. The two options accept
spaces or `=` in either order. The default is 50 Ω. Port noise options on a
plain voltage source are an error. SP excites each selected port in turn.
A SPICE subcircuit instance with `m` parallel copies divides each port's
reference impedance by `m` and preserves its open-circuit drive.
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
least 0 K. It stays fixed across `.temp` sweeps. SPICE requires the Kelvin
suffix. Spectre `port` also accepts `noisetemp` in Celsius, so
`noisetemp=16.85` sets 290 K. Specify only one temperature per port.
Single-tone Spectre `hbnoise` includes port noise in both the one-sided
output PSD and its half-band check. Set `noisy=0` for DUT-only noise.
Silencing a port leaves its impedance, DC bias and signal gain unchanged.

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
the noise figure and its derivatives. Noise sensitivity rejects passive
`nport` elements and transmission lines. Use ordinary `noise` for their
total PSD and repeat the sweep at perturbed parameter values to estimate slopes.

### Floquet stability and load-pull

Driven HB, QPHB, forced PSS and PAC reject growing Floquet modes. Proven unstable orbits exit 4 (`DRIVEN_ORBIT_UNSTABLE`) and unresolved stability exits 5. JSON tables contain `stability`, `reason_code` and no result rows. Event shooting refines steps to resolve rapid continuous growth before accepting a stable return.

With load-pull, a shunt capacitor or other energy storage can require a broadband conductance for the Floquet check. Higher harmonics default to matched loads (Gamma = 0). A nonzero fundamental with matched harmonics, complex Gamma, a short (Gamma = −1) or different reflections across harmonics can leave stability unknown. One unresolved point stops the sweep with exit 5 and no rows.

For a broadband resistive load, run each real Gamma (−1 < Gamma ≤ 1) separately and repeat it at every retained harmonic. For example, use `rf --engine hb --fund 1meg --harmonics 3 --load-pull 0.4 --harmonic-loads '2:0.4;3:0.4' --pin-dbm 0`. This changes the harmonic terminations, which can affect nonlinear amplifiers.

### Harmonic balance noise

`rf --nf --engine hb` reports white noise only. If a device declares model flicker, omit `--top-k` to get the total noise figure. The reference sideband still selects the signal gain.

Driven `hb --pac` and `hb --pxf` check the conversion derivatives before
reporting gains. More than 1% of the mean square of any conductance or
charge derivative outside the retained harmonics or two-tone lattice
requires a higher harmonic order. Check gain convergence separately.

For single-tone `hb --pnoise` and `rf --nf --engine hb`, matching full and half-band powers can miss a conversion harmonic above K. An independent oversampled grid checks the fraction of each flow and charge derivative's mean square outside ±K. `--noise-truncation-tol` limits both this fraction and the relative difference between the two PSD folds (default 0.01). Increase `--harmonics` if either check reports truncation. Both checks precede sideband filtering and ranking.

Two-tone noise defaults to white noise, including at the beat frequency. Use `--flicker` to include flicker away from DC translations. An independent oversampled grid checks for omitted conversion energy. Increase the harmonic order if the check reports truncation.

### Two-tone intercepts

For `rf --engine hb` IP3 choose at least two harmonics and avoid overlapping sidebands. For shooting avoid integral 2 F2 / F1.

For `hb --imd3`, select a voltage with `--probe` and run the two-tone analysis separately from other readouts and drive sweeps. Match the two frequencies to equal-peak SIN voltage sources in the deck. The higher frequency must be less than twice the lower one so the lower IM3 product stays positive. Use diamond order 3 or higher, or at least 2 on each box axis. The power references `--rs` and `--rl` must be positive and finite. Each defaults to 50 Ω. Include the actual source and load networks in the deck.

Run the [MOS1 amplifier](../crates/zams-cli/examples/rf_imd3_mos.sp) with `--tones 2.4g,2.424g --probe 'v(out)' --imd3 --rs 50 --rl 75`. Both the two-tone orbit and the blocker reference with the higher tone muted must pass stability checks before either intercept is reported. To exercise the common-period Floquet limit, change the `Vhi` frequency in a copy of the deck to `2.401g` and use `--tones 2.4g,2.401g`. The longer beat period exceeds the mesh budget. Expect exit 5, `UNKNOWN` stability and no intercept rows.

### Driven PNoise with a clocked switch

Driven `pss --pnoise` does not support voltage-controlled `S` or current-controlled
`W` switches. Event PNoise (`--autonomous --poincare`) is limited to autonomous
oscillators. For driven PSS alone, `pss --poincare` supports discrete switches.

If a continuous conductance is an appropriate approximation, a clock that
swings from 0 to 1 V can drive a behavioral resistor such as
`R1 in out r='1/(1e-9+1e-3*v(ck))'`. This gives 1 GΩ off and about 1 kΩ on.
Conductance follows the clock during each edge, without switch hysteresis.
Choose a `.tran` step that resolves the shortest RC time constant and the
clock edges. Reduce the step and check that the noise result converges.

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
