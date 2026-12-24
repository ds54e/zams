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

For PSP103 the gm/Id table uses total drain current `ide` and saturation voltage `vdss`. Keep the model's current polarity. A missing device variable can produce an empty CSV field. Check [model bindings](pdk.md) before comparing devices.

See [margins and capacitances](../crates/zams-cli/examples/README.md#operating-margins-and-capacitance) for `op --info`.

## Linear analyses

| Command | Setup | Interpretation |
| --- | --- | --- |
| `ac` | Deck phasors and `.ac` or unit excitation `--source Vin`. Choose `--start HZ` alone or add `--stop HZ --points N --scale log` | Complex voltage or current. `--xf` selects transfer functions and `--pz` poles and zeros |
| `noise` | `.noise V(out) Vin dec 10 1 1meg` or override `--probe 'v(out)' --source Vin` and frequency grid | Output PSD in V²/Hz. Input PSD in V²/Hz or A²/Hz according to source |
| `stb` | Insert zero-volt series source Vprobe and `.stb Vprobe DEC 20 1 1meg` | Directed double injection. Missing crossing leaves the corresponding margin empty |
| `stb --periodic --period T` | Forced TR-BDF2 orbit. Full spectrum through 64 MNA unknowns, then eight leading roots with Arnoldi residuals. Dense fallback through 512 | Check Tian sideband-zero margins and closed-loop Floquet multipliers. Marginal or growing modes coupled to the grounded probe invalidate it |

All `.meas ac` operations use continuous `vp()` and `ip()` in degrees, including `FIND`, extrema and `WHEN` or `TRIG`/`TARG` thresholds. Phase starts at the principal angle, follows shortest arcs and restarts after zero phasors. Keep adjacent phase changes below 180°.

Resistor `.noise` adds `KF * |I|^AF / f^EF` A²/Hz to Johnson noise per copy, divided by effective area in m² when length is given. AF and EF default to 1. Zero bias gives zero flicker. R3_CMC signs body flicker by direction, so Zams uses its magnitude.

For directed `stb`, put the positive terminal of `Vprobe` on the return side and the negative terminal on the drive side. Positive DC loop gain denotes negative feedback. If the real part of the low-frequency gain is negative, check the probe orientation and feedback sign before using the reported margins.

AC and noise multiply intrinsic BJT forward transport gain by `exp(-j * omega * TF * PTF * pi / 180)`. DC is unchanged. Transient and HB reject nonzero delay. AC and noise sensitivity, `mismatch ac` (including `--cmrr` and `--psrr`) and `mismatch stb` reject nonzero BJT `PTF`.

Point both `--diff-probes Vp,Vn` from return to drive. Each mode is measured with the other closed.

## RF

With a 1 MHz LO, `zams hb --netlist rf_mixer.sp --probe 'v(out)' --pac 100k` gives 0.5 V/V at −900 kHz and 1.1 MHz in the [mixer example](../crates/zams-cli/examples/rf_mixer.sp). See `zams hb --help` for advanced analyses.

| Task | Invocation pattern and interpretation |
| --- | --- |
| HB | Set `.hb FUND K` or `--fund HZ --harmonics K`. Increase K to check convergence. For shooting double `--samples` from 64 |
| P1dB | `rf --netlist amp.sp --f1 1e9 --rs 50 --rl 50 --p1db`. Bracket port 2 compression with `--start-dbm`, `--stop-dbm` and `--step-db`. Add `--engine qphb --fund2 1.01e9` to compare single-tone and equal-power two-tone drive |
| IP3 | Use `--ip3 1.01e9` with the same ports. Shooting (default) and HB report F1. QPHB checks both IM3 sides to 0.1 dB at K+2 and double grid density, then extrapolates IIP3 to zero drive. IP3 alone supports `--report summary` |
| QPNOISE | `hb --tones 1e6,1.1e6 --probe 'v(out)' --pnoise 1003,2003` reports total output PSD. Requires a stable common period within the mesh budget. Avoid DC translations with `--flicker` |
| Load-pull | `rf --engine hb --load-pull '0;0.4;-0.4' --pin-dbm 0` needs a DC bias path (tuner open at DC). Distinguish accepted and available power |
| SP | `zams sp --netlist ports.sp` with `P1 in 0 port=1 z0=50 dc=0` and `.sp DEC 10 1meg 1gig`. For pumped ports use `rf --engine hb --hot-s --pin-dbm P` |
| PSS | `pss --netlist osc.sp --autonomous --probe 'v(out)' --period 1e-9` guesses the period. Omit `--autonomous` for a known period |
| PAC | `pac --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --sideband 1` |
| PNOISE | `pnoise --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --readout average` or `sampled`. Driven totals default to white noise. Add `--flicker` or set `flicker=yes` on `.pnoise` or `.hbnoise` |
| Envelope | `rf --engine envlp` with one carrier and `--am`, `--pulse`, `--pwl` or `--iq`. Use `--dtau` ≥ two periods or `--adaptive --stop SEC` |

Driven HB, QPHB, forced PSS and PAC reject growing Floquet modes. Proven unstable orbits exit 4 (`DRIVEN_ORBIT_UNSTABLE`) and unresolved stability exits 5. JSON tables contain `stability`, `reason_code` and no result rows. Event shooting refines steps to resolve rapid continuous growth before accepting a stable return.

Two-tone noise defaults to white noise, including at the beat frequency. Use `--flicker` to include flicker away from DC translations. An independent oversampled grid checks for omitted conversion energy. Increase the harmonic order if the check reports truncation.

For HB IP3 choose at least two harmonics and avoid overlapping sidebands. For shooting avoid integral 2 F2 / F1.

### Event shooting and cycle energy

Run `zams pss --poincare --netlist buck.sp --period 10u --probe 'v(out)'`
on a fixed BE or TR-BDF2 mesh. For autonomous operation use `--section 0,high`
for switch zero turning on or `0,low` for off. Land within four estimated
periods. Both grids must pass Floquet stability.

Use `--power-breakdown` for signed energy CSV (positive into devices).
Both grids must balance to 0.1% of delivered energy. Rows must agree to
0.1% of their largest component plus one millionth of delivered energy.
Reduce the maximum step on failure. Zero on-resistance is unsupported.

## Sensitivity

See [DC and AC sensitivities](sensitivity.md) for voltage and branch current objectives.

Use [`sens --design`](design-sensitivity.md) for shared SPICE parameters and adaptive transient metrics.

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

- `mismatch` projects statistical draws around nominal conditions. Choose `dc` for bias, `ac` for phasors, `tran` for crossing time or delay, `stb` for margins or `hb` for harmonics. Use the mode's help. In transient mode set `--threshold` and optional `--trigger`. Signed sensitivities are in seconds and variance contributions in s².
- `mc` samples trials. Choose op (default), dc, tran, ac, stb, hb or cosim. `--variation all|process|mismatch` controls Spectre statistics. `--seed` fixes trial draws. `--param-seed` overrides the deck seed. Use `--jobs` within the thread budget.
- Repeat `--spec` for limits with `<`, `<=`, `>` or `>=`. Summary yields are fractions of all requested trials, including failures and unresolved measurements in the denominator. `--min-yield` requires specs and takes a percentage from 0 through 100. Exit 1 if any corner misses joint yield, 2 for an invalid target.
- `study sim --corner TT=tt.sp --corner SS=ss.sp --temp -40,27,125 --set vdd=1.6,1.8` sweeps named decks. Use `{corner}` in output paths to avoid collisions. `--json-out -` returns ordered `corners` with `name` and `runs`. For oscillator tuning use `pvt pss` with a probe and monotone `--vctrl` voltages. The default tuning source is Vctrl and signed gain is in Hz/V.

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
