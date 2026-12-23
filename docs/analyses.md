# Analysis selection

## Do this first

Run from the repository root. Expect two 1 V divider outputs at 2 V input and gain near 0.157 V/V at 1 MHz.

```sh
cd crates/zams-cli/examples
zams dc --netlist divider.sp --probe 'v(out)' --format json
zams ac --netlist laplace_filter.sp --probe 'v(out)'
```

Run examples here. See [CLI contracts](cli.md) and [flags](cli-help.txt).

## Cell characterization

See the [spec and pin map](../crates/zams-cli/examples/characterization.md).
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

## Linear analyses

| Command | Setup | Interpretation |
| --- | --- | --- |
| `ac` | Deck phasors and `.ac` or unit excitation `--source Vin`. Choose `--start HZ` alone or add `--stop HZ --points N --scale log` | Complex voltage or current. `--xf` selects transfer functions and `--pz` poles and zeros |
| `noise` | `.noise V(out) Vin dec 10 1 1meg` or override `--probe 'v(out)' --source Vin` and frequency grid | Output PSD in V²/Hz. Input PSD in V²/Hz or A²/Hz according to source |
| `stb` | Insert zero-volt series source Vprobe and `.stb Vprobe DEC 20 1 1meg` | Directed double injection. Missing crossing leaves the corresponding margin empty |
| `stb --periodic --period T` | Forced transient orbit, TR-BDF2, at most 64 MNA unknowns | Read both Tian sideband-zero margins and closed-loop Floquet multipliers |

All `.meas ac` operations use continuous `vp()` and `ip()` in degrees, including `FIND`, extrema and `WHEN` or `TRIG`/`TARG` thresholds. Phase starts at the principal angle, follows shortest arcs and restarts after zero phasors. Keep adjacent phase changes below 180°.

Resistor `.noise` adds `KF * |I|^AF / f^EF` A²/Hz to Johnson noise per copy, divided by effective area in m² when length is given. AF and EF default to 1. Zero bias gives zero flicker. R3_CMC signs body flicker by direction, so Zams uses its magnitude.

AC and noise multiply intrinsic BJT forward transport gain by `exp(-j * omega * TF * PTF * pi / 180)`. DC is unchanged. Transient and HB reject nonzero delay. AC and noise sensitivity, `mismatch ac` (including `--cmrr` and `--psrr`) and `mismatch stb` reject nonzero BJT `PTF`.

For differential stability use `--diff-probes Vp,Vn` with both probes pointing from return toward drive. Compare common and differential mode with the other mode closed.

## RF

For an HB mixer with a 1 MHz LO, run the advanced analysis `zams hb --netlist rf_mixer.sp --probe 'v(out)' --pac 100k`. In the [example](../crates/zams-cli/examples/rf_mixer.sp), sidebands −1 and +1 have magnitude 0.5 V/V at signed frequencies −900 kHz and 1.1 MHz. Use `zams hb --help` for this interface. The primary `rf` command handles two-port power tests and envelopes.

| Task | Invocation pattern and interpretation |
| --- | --- |
| HB | Set `.hb FUND K` or `--fund HZ --harmonics K`. Increase K to check convergence. For a shooting run double `--samples` from 64 |
| P1dB | `rf --netlist amp.sp --f1 1e9 --rs 50 --rl 50 --p1db`. Drive port 1, measure port 2. Specify `--start-dbm`, `--stop-dbm` and `--step-db` to bracket compression |
| IP3 | Use `--ip3 1.01e9` with the same port settings. Input is available dBm per tone. Shooting (default) and `--engine hb` report the F1 side. `--engine qphb` reports both sides. `--report summary` with IP3 alone includes IIP3 and OIP3 |
| Load-pull | `rf --engine hb --load-pull '0;0.4;-0.4' --pin-dbm 0` with a two-port netlist and HB grid. Specify a DC bias path because the tuner is open at DC. Distinguish accepted and available power for efficiency |
| SP | Advanced `zams sp --netlist ports.sp` for small-signal power waves. Use ports like `P1 in 0 port=1 z0=50 dc=0` and `.sp DEC 10 1meg 1gig`. For pumped ports use `rf --engine hb --hot-s --pin-dbm P` |
| PSS | `zams pss --netlist osc.sp --autonomous --probe 'v(out)' --period 1e-9` uses a period guess. Omit `--autonomous` for a known driven period |
| PAC | `zams pac --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --sideband 1` selects a translated response |
| PNOISE | `zams pnoise --netlist mixer.sp --period 1e-6 --probe 'v(out)' --frequency 1e5 --readout average`. Use `sampled` for sampled readout. Driven totals default to white noise and warn when omitting model flicker. Include it with `--flicker` or `flicker=yes` on `.pnoise` or `.hbnoise` |
| Envelope | `rf --engine envlp` with a carrier grid and one of `--am`, `--pulse`, `--pwl` or `--iq`. Use `--dtau` of at least two periods for uniform samples, or `--adaptive --stop SEC`. Rows contain slow time, DC and peak cosine phasors |

For each advanced entry point consult its own `--help`. For HB IP3 choose at least two harmonics and avoid overlapping sidebands. For shooting avoid integral 2 F2 / F1. Unresolved intercepts should stay missing.

## Sensitivity

Use `sens` to differentiate a voltage or branch current. See the [sensitivity guide](sensitivity.md) for DC and AC objectives and parameter selection.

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
- `pvt sim --corner TT=tt.sp --corner SS=ss.sp --temp -40,27,125 --set vdd=1.6,1.8` sweeps named decks. Use `{corner}` in output paths to avoid collisions. `--json-out -` returns ordered `corners` with `name` and `runs`. For oscillator tuning use `pvt pss` with a probe and monotone `--vctrl` voltages. The default tuning source is Vctrl and signed gain is in Hz/V.

## Statistical eyes

Use `zams wave eye link.zwf --probe out --ui 40p --mode statistical --target-ber 0.001`
for an NRZ recording. Add `--modulation pam4` for three adjacent eyes.
Select a single run and set `--phase` to the symbol boundary in seconds.
Statistical mode recovers phase at mid-swing or zero for differential data.
Use `--threshold` to change the middle decision level independently.
PAM4 assumes equally spaced rails. Check that centers half a UI after
each boundary decode correctly before interpreting the result.

The analyzer samples 128 phases per UI and learns separate transitions
for each four-symbol history. It combines the older symbols' voltage
shifts with the residual distribution for each ordered pair. Optional
`--dj` gives the peak-to-peak separation of two equally weighted jitter
components and `--rj` their Gaussian RMS spread, both in seconds.
These add jitter to what the recording already contains.

The JSON `eyes` array reports `eye_height` in volts between the two
conditional tail quantiles at the center and `eye_width` in seconds
around that center at the decision threshold. The tail probability
defaults to 0.001. The `peak_distortion_height` and
`peak_distortion_width` bounds combine extreme history shifts and
residuals. Use a long pattern containing both transitions and long runs.

## EM and IR drop

Use [`zams emir`](emir.md) for wire currents, pad drop and ground bounce. Add `--thermal-audit` for DC device power balance.
