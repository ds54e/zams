# OpenSTA path signoff

OpenSTA selects paths and supplies the required times. Zams measures the selected paths in a coupled SPICE transient. Only the independent ngspice comparison determines numerical agreement. Keep all input files and native models trusted and immutable during a run.

## Small reproducible run

Build the release binary. From the repository root with OpenSTA 3.1.0, ngspice 47 and sha256sum on PATH, run the following in a fresh directory with the checkout path saved in `root`.

```sh
cp "$root"/crates/zams-cli/tests/m43/* .
cat > freeze.tcl <<EOF2
source {$root/scripts/dump_paths.tcl}
m43::dump paths.json top {liberty cells.lib verilog top.v sdc top.sdc cells cells.sp models models.lib spef top.spef} tt max 100
EOF2
sta -exit freeze.tcl
"$root"/target/release/zams check --sta-paths paths.json --min-paths 1 --sdf measured.sdf
```

This one-endpoint fixture exercises coupling with a linear buffer. Use `min` for hold or `max` for setup. The final count limits the number of distinct endpoints requested from OpenSTA. Omit `--min-paths` for the 100-endpoint floor. Pass `--stop SEC` to extend the simulation if a transition falls outside its time span. Launch occurs at one quarter of the stop time.

## Inputs and coverage

The [extractor](../scripts/dump_paths.tcl) writes `opensta.paths/1`. Its arguments are output, top module, file dictionary, model section, timing mode, endpoint count and optional dictionary mapping launch flop types to data pins. For example, append `{DFF D}` for a positive-Q flop whose data input is D. Supply a flat gate-level design, fully annotated distributed SPEF, one Liberty corner with explicit thresholds, nominal voltage and temperature, and a SPICE library of corresponding named subcircuits. Pin identity is case-insensitive in SPICE. Use unique names under case folding. A launch clock gets a priming cycle before the measured edge.

The dump contains SI-valued path points and separate driver timing windows, the frozen window origin, input hashes, model section and Liberty attributes in their original units (temperature in °C and thresholds in percent). The reader rechecks hashes and attributes. Changing an arrival for a reporting experiment leaves the stimulus unchanged. Repeat extraction to change the timing windows.

Side inputs use static rails. More than 12 side inputs on one arc, more than 4096 valid combinations, side inputs reconverging from a path net, ambiguous crossings and missing evidence produce INCONCLUSIVE. Off-path sinks use their Liberty capacitances. The quiet deck grounds omitted coupling endpoints.

In the aligned deck, directly coupled drivers use STA slew and a bounded offset when available. For a driver coupled to several path nets, Zams tries both edge polarities using each victim's quiet transition as a starting point. Without STA bounds it searches a finite interval around each transition. It keeps the latest endpoint arrival for setup and the earliest for hold. The search refines one driver at a time and does not certify a global optimum for multiple aggressors.

## Reading the result

The envelope records one deterministic path coordinator. The requested thread count goes to the solver. Each quiet and aligned result records the common deck hash, Zams and standalone ngspice delays, the second ngspice delay at half maximum step, and the gate tolerance. A shift above half the tolerance is inconclusive. The tolerance is the larger of 5 ps and 2% of the reference delay.

The signed STA gap uses the quiet measurement. The report lists nearest-rank percentiles and every path at or above the 95th percentile of absolute gap. Each stage replaces the STA cell at its reported slew and load, then the wire network, input waveform and coupled switching. The four signed differences sum to the aligned gap. Setup slack equals the OpenSTA required time minus the launch arrival and measured delay. Hold reverses the sign. Each path reports `timing_met` for nonnegative aligned slack, or `null` without an aligned measurement. A passing simulator comparison can still have negative slack. SDF contains passing aligned arcs only. Shared arcs retain the maximum for setup and minimum for hold. Conflicts can prevent one SDF from reproducing every path.

## PDK release loop

Run [sta_signoff.sh](../scripts/sta_signoff.sh) with the kit name from a directory containing a staged subdirectory of that name. The script checks OpenROAD 26Q1-2938-g0e2d771c5e, OpenSTA 3.1.0 and ngspice 47. Stage the following files with independent upstream SHA-256 values in `upstream.sha256` using sha256sum format and relative names without a leading `./`.

- Supply `design.odb` after routing, `rcx.rules`, `design.sdc`, `cells.lib`, `cells.sp`, `models.lib`, all transitive model inputs and any required top-level `*.osdi`.
- Use `corner.tcl` to set `top`, `section`, `mode` and optionally `launch_data`. Match extraction corner 0 to the chosen Liberty and model sections.
- Supply a reviewed `qualification.json` with `pdk`, `status` equal to `PASS`, and lists `required_devices` and `qualified_devices` from device qualification. Verify the inventory against the cell library before use. The script checks coverage of the supplied list.

Start with SG13G2 LV MOS. Before SKY130, qualify any additional devices such as high-threshold PMOS. Before GF180MCU, check for 5 V or 6 V devices outside the [qualified 3.3 V set](pdk.md). No named kit is qualified by the linear fixture.

The script keeps the frozen inputs, logs, envelope and SDF in a fresh signoff directory. It requires zero missing annotations, all paths passing and [OpenSTA replay](../scripts/sta_roundtrip.py) of the frozen sequences within 1 fs. Inspect replay.log on a mismatch.
