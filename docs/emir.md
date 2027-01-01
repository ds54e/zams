# EM and IR drop

A 1 mA load on a 10 Ω wire should produce 10 mV of drop. With a 2 Ω return, expect another 2 mV of ground bounce. Use the following three files in one directory.

Set up `supply.sp`.

```spice
Supply and return
Vpad vdd 0 1
Iload load vss 1m
Rreturn vss 0 2
.tran 1n 10n
.end
```

Set up `supply.spef`.

```text
*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 FF
*D_NET vdd 0
*RES
1 vdd load 10 W=2u L=40u layer=M1
*END
```

A DSPF card such as `R1 vdd load 10 W=2u L=40u layer=M1` works too. Dimensions use SPICE scaling in metres. Length is optional. Give each layer a section in `metal.toml`. The supported TOML subset accepts one quoted positive current per unit width for each axis, in `A/m`, `A/um` or `mA/um`.

```toml
[M1]
avg = "1 mA/um"
rms = "2 mA/um"
peak = "5 mA/um"
```

Run an unreduced extraction with a source pad and a return probe.

```sh
zams emir --netlist supply.sp --parasitics supply.spef --pad vdd --ground vss \
  --limits metal.toml --rth-wire 120 --tile-k 4 --reduction none --json
```

Expect `PASS`. The 2 µm width permits a 2 mA average. The wire dissipates 10 µW, so 120 K/W adds 0.0012 K to the 4 K tile rise.

The `--tile-k` option takes a nonnegative rise above ambient in kelvin.
Every wire option requires an extraction file, even alongside `--thermal-audit`. Omitting it gives `UNKNOWN` and a nonzero exit. The command accepts `--spef FILE` and `--dspf FILE` as aliases for `--parasitics FILE`.

## Reading the report

Bare `emir` uses `zams.emir/1`. With `--json`, read `summary.segments` in `zams.result/3` and inspect `checks` for the verdict. The report identifies each original resistor by file, line, net and segment ID. Over the full transient, `i_avg_a` is signed from the first node to the second. Limits apply to its magnitude, `i_rms_a` and absolute `i_peak_a`. The solver lands on sine drive extrema and integrates current and squared current on each accepted quadratic and tests interior extrema. `v_drop_v` is the maximum absolute difference from the pad to either endpoint. Ground bounce is the maximum absolute voltage of the selected return relative to node 0. With a wire thermal resistance in K/W, `delta_t_k` is the tile rise plus RMS current squared times wire resistance times thermal resistance. The optional `--tc1` in 1/K scales resistance for this estimate by `1 + tc1 * tile_rise`.

For time-resolved linear drives, Zams bisects each accepted time interval, including short steps near source edges. Linear RLC networks with constant mutual coupling (`K` cards) use this same refinement. It estimates uncertainty from changes in average, RMS and peak current between successive solutions. With `--self-heating`, the refinement also checks changes in steady and peak transient temperature rise. Thermal feedback convergence alone does not establish time resolution. A wire passes when every upper bound meets its limit. A lower bound above a limit gives `FAIL`. After up to seven refinements, a remaining overlap gives `INCONCLUSIVE` and exit 5 unless a violation already determines the verdict.

On nonlinear decks a private replay bisects steps near MOS cutoff and during large voltage changes. OSDI and circuits whose only nonlinear devices are switches use voltage changes alone. The report uses the largest current and ground bounce seen on either mesh. Voltage drop comes from the complete replay, or the largest observed drop if the replay is capped. By default average and RMS stay on the original mesh. Compare `refined_steps` with `accepted_steps` and inspect `refinement` for the method.

For every nonlinear transient, the report sets `time_resolved` to `false`. A voltage-controlled switch can turn on and off between samples. Even with only DC sources, a capacitor charging from its initial voltage can drive a narrow current spike between samples. A measured excess still gives `FAIL`. Otherwise the wire verdict is `UNKNOWN` and the machine verdict is `INCONCLUSIVE` (exit 5).

With complete limits, `--peak-basis refined` grades average and RMS integrated on the complete replay and uses the largest peaks seen on either mesh. The report retains `time_resolved: false` and records the choice in machine provenance. The replay allows up to 32 bisections at each start time and 32,768 trial steps in total. If `refinement_capped` is true, average and RMS come from the original mesh and an otherwise passing segment stays `UNKNOWN` even with the flag.

## Transient wire heating

`--solver auto` is the default. Choose `--solver amg` for grounded linear RC grids with independent current sources. Connect pads through resistors to ground in rail-relative coordinates. Transients use TR-BDF2 from DC and require continuous drives. Use `--solver direct` for the voltage source in the opening example.

Add `--self-heating` to `--solver amg` to model resistance feedback from the wire current history. Set `--tcr` in 1/K and `--rth-ambient` in K/W. The default `--max-delta-t 10` limits both steady and peak transient temperature rise to 10 K. With `--json`, inspect `summary.self_heating` for both maxima and the zero-based indices of violating segments. Run `--thermal-audit` separately with `auto` or `direct`.

The wire starts at DC equilibrium with the tile as its thermal reference.
The resistance correction `1 + tcr * delta_t_k` and the limit both use the
total rise above ambient, including `--tile-k`. The segment's `delta_t_k`
gives the steady rise with feedback. If you also supply `--rth-wire`,
`one_way_delta_t_k` reports the separate estimate using `--tc1`. Only the
feedback calculation determines the thermal verdict.

With independent wire links to ambient, feedback has no finite equilibrium
when `I² × R0 × rth_ambient × tcr` reaches one at the initial DC or
full-window RMS current. A transient step of length `h` also flags runaway
on that mesh if the interval mean square current times `R0 × tcr` reaches
`1/rth_ambient + C/h`, with `C = 1 nJ/K`. If the last two meshes disagree
on runaway, the thermal verdict is `INCONCLUSIVE`. Confirmed runaway gives
`FAIL` with a reason naming the wire. In both cases the affected rise and
both summary maxima are null, `converged` is false and the temperature
ranking is omitted. Current checks and unaffected wire temperatures remain
available.

## Rank wires by hotspot sensitivity

Use the opening example without the one-way heating options.

```sh
zams emir supply.sp --spef supply.spef --pad vdd --limits metal.toml --sens
zams emir supply.sp --spef supply.spef --pad vdd --limits metal.toml --self-heating --sens --json
```

`--sens` prints up to ten wires per objective. With `--json`, read all wires under `summary.sensitivities`. The `ir_drop` objective measures the largest absolute voltage difference from the pad to a wire terminal, including changes in pad voltage. The `em` objective measures the largest absolute segment current. Its `d_i_seg_a_per_ohm` retains the orientation of the original segment at the peak. The existing limit checks still determine the exit code, including exit 5 for unresolved DC checks.

Each list ranks wires by decreasing magnitude of `fractional_impact`, the signed derivative times the wire resistance. A positive value means lowering resistance helps. For a small 1% resistance reduction, multiply the impact by −0.01 to estimate the change. Width derivatives per metre assume resistance varies inversely with width and are null when width is unavailable. At ties the report uses the first active segment in extraction order, then terminal and time. Its gradient describes that active choice.

`--thermal-sens` is short for `--self-heating --sens`. Both direct and AMG grids can use this combination. The `temperature` objective selects the hotter of the steady and transient rises. Its electrical derivatives include current redistribution and resistance feedback. The shared `--rth-ambient` derivative is `d_t_max_d_rth_w` in K/(K/W). Only the active wire's independent shunt contributes. For the opening example, the drop derivative is 0.001 V/Ω and the rise is about 0.001 K at the default 100 K/W.

Use unreduced linear RC grids with independent sources, starting at DC without jumps or initial conditions. The adjoint holds accepted times fixed. For trap and Gear2, a wire current peak set by the midpoint limiter includes the dependence on the preceding step. Use `.option method=trbdf2` for other peaks inside a step. Each solve uses one worker and `--threads` schedules independent adjoint outputs. Run native device audits and one-way heating estimates separately.

## DC thermal audit

```sh
zams emir --netlist hbt.sp --osdi model.osdi --thermal-audit
```

Use a trusted library. The audit polishes the DC solution with a 1e-12 W thermal floor. It compares terminal electrical power with generated heat at the same junction temperature. The absolute mismatch must be at most `max(1e-9 * abs(P_elec), 1e-11 W)`. The audit can run alone or alongside wire checks.

If a device draws nonzero electrical power and generates exactly zero heat, the audit reports `disabled` with `delta_t_k: null`. A zero-power operating point alone does not establish that heating is disabled.

In Rust, connect OSDI temperature ports to `CircuitBuilder::thermal_node` and connect tiles using `rth` in K/W and `cth` in J/K. Ground represents ambient. Positive current from ground into a tile injects heat in watts. For DC and checkpointed transient sensitivities, use `rth[i]` with the returned resistance index or `p_inj[j]` with the thermal node's numeric index. The latter differentiates added power at fixed ambient temperature. Native positive thermal resistances appear as `instance.rth` in the DC table.

## EM and thermal signoff

- `zams emir` exits zero only for `PASS`. A measured excess gives `FAIL` even with other unknowns. Missing limits, layer or width, ideal shorts, unavailable RMS or peak currents, and unresolved time dependence prevent a pass. A DC-only deck can establish an average-current violation. Invalid limits files produce `UNKNOWN` with a reason. Duplicate or unrecognized keys, missing units and nonpositive or nonfinite values are invalid.
- Use original SPEF or DSPF records. Only `--reduction none` is supported. Voltage drop and ground bounce are measurements. The limits file grades wire currents. `--rth-wire` gives a one-way heating estimate. Without it or `--self-heating`, the wire temperature estimate is null. Nonzero wire `tc1` disables the coupled adjoint.
- The builder accepts up to 512 die tiles to leave room for electrical hubs in the automatic LU border. At 100,000 or more unknowns, check `gamma_dim` for the actual border size. A zero value indicates no partition border. Dense connectivity or excessive hubs can still prevent partitioning.
- The power audit applies only at DC. A `modeled` instance can fail energy balance even when its collector current agrees with an independent reference. HICUM `flsh=1` provides partial dissipation and reports `partial`. Disabled heating and idle ports report `disabled`. A device without a thermal node reports `not modeled`. The latter two have null temperature rise. Only a balanced, fully modeled device can pass the audit.
