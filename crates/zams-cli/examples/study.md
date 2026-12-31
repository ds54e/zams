# Multi-test studies and waveform exchange

Run these commands from the examples directory. The [manifest](study.json) uses the same [divider](study.sp) for DC bias and AC gain. Each of four operating points gets 32 draws.

```sh
zams study run study.json --out results --threads 4
zams study report results
zams study replay results --test gain --point 0 --run 7
```

The report goes to stdout and `results/report.json`. The point summary also goes to `results/report.csv`. Exit 0 means every requested trial passed with complete results. A limit or assertion violation gives exit 1. Unresolved results give exit 5 unless a higher-priority verdict applies. See the [exit codes](../../../docs/contract.md) for input and execution errors. Replay exits successfully when status and every stored bit match, including for a reproduced solver failure. Point and run numbers start at zero.

## Editing a study

Use one `zams.study/1` manifest. Resolve input paths relative to its directory. Set `variation` to `all`, `process` or `mismatch`. Give each corner as `"TT=tt.sp"` or `{"name":"TT","file":"tt.sp"}`. Each file is included before the first deck card. Empty corners use the base deck. Temperatures are degrees Celsius and the values in each set axis form a Cartesian product. Use distinct test names made of letters, digits, underscores and hyphens. Keep the same DUT instance path and all draw sites across benches, including the names of global random parameters. The solver uses one seed and run number across analyses. High-sigma proposals are unsupported.

To drive a SPICE parameter from another test, add a named calculator such as `"calc":[{"name":"v_bias","op":"value","input":"v(out)"}]` to the bias test. Add this field to a downstream test whose deck declares `.param vref=1`.

```json
"params": {"vref": {"from_test": "bias", "calc": "v_bias"}}
```

Tests run in dependency order. Each parameter takes the calculator result for the same corner, temperature, set values and run. A failed trial or nonfinite result blocks the dependent trial. The deck is first validated at its own default for the parameter, or 1 without a default. Add a finite `"nominal"` to the binding to validate at another value. Trials always use the calculator result. The value cannot move a sweep axis or capture grid. Such a trial fails with `from_test changed capture grid`. Parameter names are case-insensitive SPICE identifiers of up to 128 characters and cannot also appear in `sets`. Use `run --resume` after changing a binding or a calculator used by another test. The report lists bindings under `dependencies`.

Change limits or calculator settings in the manifest and run `zams study report results`. To score another set of limits use `--specs FILE` with a JSON array of specs, an object containing `specs`, or a complete revised manifest. Each spec needs at least one inclusive limit. A scalar capture can be referenced directly in `calc`. Report verifies the locked paths, content hashes and coordinates before opening read-only ledgers. It can also use the stored manifest when the original is absent.

Use `zams study run study.json --out results --resume` after changing inputs or adding captures. The campaign in each `tests/NAME` directory stores raw words, up to 65,535 per trial and 2^26 per study including padding to 16 trials. Each test has a fixed capture grid. A capture change rebuilds that test. Keep `study.lock.json` with the campaigns.

Joint yield counts a trial once, at its corner, temperature, set values and run. It must solve and pass every limit and mandatory assertion. Solver failures and unresolved limits stay in the denominator. An unresolved diagnostic capture or calculator without a limit can count in both `unresolved` and `passed`. The report uses population sigma for summaries and sample standard deviation for Cpk. Cpk uses the nearer limit divided by three sample standard deviations. Missing trials, fewer than two observations or zero variance give a null capability with a reason. The worst point has the lowest joint yield. Per-spec ties use the smallest signed margin, then the earliest point.

For `.dc temp`, `study run` joins tests at the first sweep temperature in `coordinate.temp`. Scalar DC probes read the final sample. Their per-point metrics and specs give its temperature in `sample_temp`, and the corresponding spec matrix rows use it for `temp_c`. For example, `.dc temp -40 125 55` joins a bias test at −40 °C and reports the swept probe at 125 °C. In `study mc`, the point's `temperature` is the final sweep temperature.

## Captures and calculations

A capture string selects a scalar by probe name. Objects accept `name`, `kind` and `probe`. The name defaults to the probe. The calculator takes `name`, `op` and `input` naming a capture. Omit the input for a single capture. Use SI units or SPICE suffixes. The following choices extend the example.

| Analysis | Captures and calculator fields |
| --- | --- |
| dc | Use `v(out)` or `v(out,ref)` for the final bias or `kind` of `levels` for the whole single-axis source sweep. For nested sweeps, move the outer source to `.step` to capture a separate curve at each operating point. |
| tran | Use `samples` with `n`, optional `start` and `step` in seconds. Strobes start at zero and use the print interval by default. For `settling`, set `t0`, `bits`, `initial` and `final`. The capture returns the last band entry relative to t0, interpolated between accepted steps. The half-width is the step magnitude divided by 2^(bits+1). The final tenth must stay inside. |
| ac | Use `complex` for real and imaginary pairs. Select `cmrr` with `drives` of `"Vp,Vn"`, or `psrr` with `"Vdd,Vp,Vn"` or `"Vdd,Vin"`. The same-named calculator returns the lowest rejection in dB across frequencies. A zero numerator is unresolved. |
| stb | Use a column such as `phase_margin_deg` or `magnitude` with a .stb card. |
| noise | Select `output_psd` or `input_psd` with a .noise card. For a mask use `kind` of `psd` and set `unit` in both capture and calculator to `V^2/Hz`, `V/√Hz` or `dBc/Hz`. For the last supply positive `carrier` power in V². |
| pss | Use `"analysis":{"kind":"pss","period":"1n"}` with a voltage probe for the final forced-orbit sample. |
| cosim | Use an analysis object with `kind` of `cosim`, `top`, `connect` and `sv`, `filelist` or `veryl`. Options include `digital_backend`, `digital_bin`, `mode`, `tick`, `max_step` and `config`. |

Use `device` for a sampled primitive value such as `xdut.ra`. Use `measure` for a named .meas in DC, AC, transient or co-simulation. Frequency captures accept a positive increasing `grid` in Hz. A mask calculator takes `"mask":[[100,-150],[1000,-140]]` and returns the minimum headroom in dB, interpolating the upper limit on log frequency. The endpoints must cover the sweep. The run solves the capture grid plus the mask breakpoints. Each mask uses the capture grid and its own breakpoints. Other calculations, including indexed values and means, use only the capture grid. Rescoring requires those frequencies to be present. Removing a breakpoint leaves the solved grid intact on subsequent resumes.

For a sampled waveform choose `sndr`, `enob`, `sfdr` or `thd`, a coherent odd `bin` below Nyquist and `window` of `rect`, `hann` or `bh4`. Use a power of two from 64 through 16384. Set `harmonics` to the highest harmonic, default 5. Folded lobes must be disjoint. SNDR, SFDR and THD are in dB.

For a ladder choose `inl` or `dnl`, `bits` and `fit` of `endpoint` or `best-fit`. Supply 2^bits DAC levels. For `"mode":"adc"` sweep all codes monotonically at steps no larger than 1/64 of the supplied `lsb`. The result is peak absolute error in LSB. Use a zero-based `index` for a signed value. ADC DNL uses only codes 1 through 2^bits − 2. The two saturation codes each have only one transition, so the calculator excludes them from the peak and rejects their indices.

`value` selects a zero-based word. For a complex capture, words 0 and 1 are the real and imaginary parts at the first frequency. `magnitude` and `db` select a zero-based sample, so `"index":1` uses both parts at the second frequency. On real captures these operations use the absolute value. Omit `index` to select the last word or sample. Operations such as `last`, `min`, `max` and `mean` reject `index`.

## Exchange recorded data

```sh
zams wave import plot.raw --out data.zwf --plot 0
zams wave export data.zwf --format psfascii --out data.psf
zams wave import data.psf --out copy.zwf
```

Select a zero-based plot from SPICE3 real or complex ASCII or little-endian all-double RAW, or swept PSF-ASCII. Import maps time to `time_s` and splits complex traces into `real()` and `imag()`. PSF-ASCII supports FLOAT DOUBLE, COMPLEX DOUBLE and GROUP. Its exporter recombines adjacent `real()` and `imag()` trace pairs and writes every NaN as `NaN`, losing its sign and payload. The RAW exporter requires a time axis and writes real columns only. Use newline-terminated text. Files and decoded payloads are limited to 256 MiB. Binary PSF, PSF-XL, STRUCT and unknown RAW flags are rejected. RAW noise amplitudes retain their original units.
