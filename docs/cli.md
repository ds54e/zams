# CLI reference

## Install

Linux binaries for `x86_64` and `aarch64` require `glibc 2.28+` (Ubuntu 20.04+, Debian 10+, RHEL 8+, or AlmaLinux 8+). The commands below download the archive, verify its SHA-256 checksum in a temporary directory, and install Zams. `ZAMS_INSTALL_DIR` defaults to `$HOME/.local/bin`.

```bash
(
  set -euo pipefail
  tmp=$(mktemp -d)
  trap 'rm -rf -- "$tmp"' EXIT
  bin_dir="${ZAMS_INSTALL_DIR:-$HOME/.local/bin}"
  tag=v0.19.0
  asset="zams-$tag-linux-$(uname -m).tar.gz"
  url="https://github.com/ds54e/zams/releases/download/$tag"
  (
    cd -- "$tmp"
    curl -fsSLO "$url/SHA256SUMS"
    curl -fsSLO "$url/$asset"
    awk -v file="$asset" '$2 == file {print $1 "  " file}' SHA256SUMS | sha256sum --check --strict -
    tar -xzf "$asset" zams
  )
  install -Dm755 "$tmp/zams" "$bin_dir/zams"
)
```

If `zams` is not found afterwards, run `export PATH="${ZAMS_INSTALL_DIR:-$HOME/.local/bin}:$PATH"` or invoke the full binary path. Windows (`x86_64`): download `zams-v0.19.0-windows-x86_64.zip` and `SHA256SUMS` from [GitHub Releases](https://github.com/ds54e/zams/releases/tag/v0.19.0), verify with `Get-FileHash`, extract `zams.exe`, and add its folder to `PATH`.

On Apple silicon, look for `zams-<tag>-macos-aarch64.tar.gz` in the release assets. Compare the output of `shasum -a 256` for the archive with its entry in `SHA256SUMS` before extracting `zams`. The native macOS release includes the CLI only.

To build from source, run `git clone https://github.com/ds54e/zams && cd zams && cargo install --locked --path crates/zams-cli`. GitHub Actions: [`.github/actions/setup-zams/action.yml`](../.github/actions/setup-zams/action.yml) with `version: v0.19.0`.

## Do this first

```sh
zams --version
zams demo --json
zams my_circuit.sp
zams my_circuit.sp -o out.zwf   # .tran deck, no --probe needed
zams sim --help
```

Expect `zams 0.19.0` and a 1 V divider from `demo`. Pass `--json` to `zams my_circuit.sp` for machine-readable output. For `zams sim --netlist my_circuit.sp --wave-out out.zwf` (or `--plot-out` / `--verify-ngspice`), pass `--probe 'v(out)'` unless the deck selects signals via `.print`, `.save`, or `.probe` (`.meas` alone selects no signals). Check the [release help transcript](cli-help.txt) for primary flags and use mode-specific help such as `zams mismatch dc --help` before extending a command. Some nested usage banners still print legacy names.

For `sim`, `--threads` sets the solver worker budget from 1 through 256. The default is 1. Use `--threads auto` for up to 8 available CPUs. With `--profile`, each run reports the selected budget as `sim threads=N`.

For adaptive transients, `zams sim --step-ladder sqrt2` uses two step sizes per octave. It promotes one level after three consecutive accepted steps with normalized error at most 0.28. The solver still checks each trial against the same error limit and lands on breakpoints. On a fixed linear circuit, including RLC networks and controlled or floating voltage sources, the solver can reuse a cached sparse LU when the realized integration coefficient matches exactly. Select the same policy when restarting a checkpoint. The default follows `--reduced-newton`, and `--step-ladder on` retains eight levels per octave.

## 20 primary commands

| Task | Commands and selectors | Contract |
| --- | --- | --- |
| Verify installation | `demo` | In-memory divider and RC |
| Bias and time | `op`, `dc` (`--tf`, `--gm-id`), `sim` (`--soa`) | [Deck syntax and outputs](netlists.md) |
| Linearize and drive | `ac` (`--xf`, `--pz`), `noise`, `stb`, `rf` | [Analyses](analyses.md) |
| Characterize cells | `char` | [Liberty and IBIS](analyses.md#cell-characterization) |
| Check PDN wires | `emir` | [EM and IR drop](analyses.md#em-and-ir-drop) |
| Vary parameters | `sens`, `mc`, `mismatch dc/ac/tran/stb/hb`, `pvt` | [Variation and yield](analyses.md#variation-and-yield) |
| Couple domains | `cosim` | [HDL and pins](cosim.md) |
| Diagnose and compare | `compat`, `why`, `check` | [Dialect compatibility](netlists.md#deck-compatibility), static inspection, live solve, reference comparison |
| Process recordings | `wave` | [Offline queries](#waveforms) |
| Manage models and RC | `pdk install/rollback/doctor/inspect/compile/check-bin/rc` | [Model inputs](pdk.md) |

Select one slash-separated mode. Most analyses accept `--netlist FILE`. Quote probes such as `'v(out),i(Vin)'` to protect parentheses. Direct `zams circuit.sp` runs the deck analyses in order. Use `zams -b -r plots.raw circuit.sp` for batch output.

See the [v1.0 compatibility contract](contract-v1.md) and [agent JSON contracts](schemas.md) for `zams wave summary FILE.zwf --json` and `zams why DECK --live --json`.

## Presets and accuracy

| Transient preset | Defaults | Use |
| --- | --- | --- |
| `--preset cx` | Reference settings, default | Establish a baseline |
| `--preset ax` | Parallel device folding, floating capacitor pruning, reduced Newton, TRAL off | Compare with cx at identical inputs |
| `--preset mx` | Also SpiceTrap, liberal error control, reltol floor 2.5e-4, TICER reduction at 10 GHz | Recheck crossings and peaks against cx |

With adaptive reduced Newton and no noise, mx scales the step ceiling by six. It enables transient device latency where supported with chord depth 1, except native `bsim4_ecl` uses latency off and depth 2. Explicit flags take precedence. For exploratory cx/ax runs `--accuracy fast` supplies `chgtol=1e-14` and `trtol=7` where the deck omits them. See [charge tolerance](limits.md#transient-charge-tolerance).

`--reduced-newton` defaults to off with cx and on with ax and mx. The solver keeps passive components with more than 256 boundary terminals in the sparse system. For each remaining component, it estimates the cost of the dense boundary correction and three passes over the interior per boundary column. If any estimate exceeds 32 MiB, the solver skips reduced Newton and uses the full system. Reduced-Newton checkpoints and prefix-cache entries include this policy in their keys. Regenerate older reduced-Newton checkpoints before restarting with this version.

## Output schemas and exits

| Invocation | JSON contract | Exit codes |
| --- | --- | --- |
| `zams demo --json`, `zams circuit.sp --json` | `"schema": "zams.result/1"` with `zams_version`, `command`, `inputs`, `effective.batch`, `runs`, `diagnostics` | Direct deck returns 0 success, 2 usage, 3 deck, 4 solve, 5 output write |
| `zams op --netlist bias.sp --format json` and analysis tables | `"schema_version": 1` with ordered `columns` and `rows` | Generally 0 success or 1 failure. Check the selected mode |
| `zams sim --netlist rc.sp --json-out -` | Version 1 report, stepped output wraps `runs`. A file destination retains CSV on stdout | Check status even if results exist |
| `zams check --manifest cases.json --json` | Version 1 summary with `passed`, `total`, `failed`, `cases`. Unmeasured gates are null | 0 PASS or COMPLETED, 1 FAIL, 2 usage/input, 5 INCONCLUSIVE |
| `mc --min-yield` | Summary with `min_yield_pct` | 1 below target, 2 invalid target |

Direct runs contain `analysis`, `points`, `measurements` and `coordinates`. Missing measurements can leave nulls and a nonzero exit after output. Match table columns by name and unit. Never interpret null as zero. See the [report fixtures](../crates/zams-cli/tests/schema_v1/README.md).

If `compat --json` cannot read the root deck or `check --json` cannot read the manifest, the command exits 2 and writes a `zams.result/1` report with the file error in `diagnostics`.

## Check manifest v2

Save this as `cases.json` beside the [divider](../crates/zams-cli/examples/divider.sp) (without a checkout, fetch https://raw.githubusercontent.com/ds54e/zams/main/crates/zams-cli/examples/divider.sp). Run `zams check --manifest cases.json --determinism-threads 1,4 --json`.

```json
{
  "schema_version": 2,
  "cases": [{
    "name": "divider", "netlist": "divider.sp", "analysis": "tran",
    "probe": "v(out)", "preset": "cx",
    "meas": [
      {"name": "last_edge", "min": 3.4e-9, "max": 3.6e-9},
      {"name": "sample", "target": 0.5, "abs_tol": 1e-6}
    ]
  }]
}
```

| Level | Fields and constraints |
| --- | --- |
| Root | Required integer `schema_version` 2 and nonempty `cases` array. Optional `grid_mode` and `prefix_time` defaults. Missing version or v1 exits 2 |
| Case | Unique `name` and `netlist` required. Paths relative to manifest. Optional `analysis` (tran default, dc, ac, noise), `probe` string, `preset`, `golden_csv`, `grid_mode`, `meas`, applicable limits and `prefix_time` in seconds |
| Measurement | For tran, dc or ac give `name` and one or both inclusive `min`/`max`, or `target` with `abs_tol` and/or `rel_tol`. Error bound = absolute tolerance + relative tolerance × absolute target. Apply at every matching point |
| Grid | `strict` by default. `interpolate` or `pwl` uses both sets of breakpoints. The reference must cover the candidate |
| Limits | Only tighten defaults. `max_abs_v` 0.002 V, current tolerance max(1 nA, 1% of reference) capped by optional `max_abs_a`, `max_abs_db` 0.1 dB, `max_abs_deg` 1° wrapped, `max_noise_pct` 1% |

Use corresponding analysis CSV columns for references. For AC use full CSV or a probe with magnitude or magnitude_db and/or phase_deg. Noise uses PSD columns. For worker comparisons, `--determinism-threads 1,4` requires identical CSV hashes. A smoke run without assertions is COMPLETED. A violated assertion or an unresolved measurement with a manifest bound is FAIL. An undecidable assertion or missing comparison evidence can produce INCONCLUSIVE. In JSON, each FAIL or INCONCLUSIVE case includes a `diagnostics` array. For a measurement violation, `failed_measurement` gives the name, value and applicable bounds or target and tolerance. For simulation errors inspect `zams why --netlist circuit.sp --live`. Static `why` alone can report findings and still exit 0.

## Waveforms

Start with [the RC example](netlists.md#standalone-rc-example). Windows are inclusive. `--run N` is zero-based.

| After `zams wave` | Result |
| --- | --- |
| `query out.zwf --probe 'v(out)' --start 1u --end 1u` | Sample rows, error on empty selection. `--format json` gives columns and rows |
| `slice out.zwf --out rows.csv` | Selected rows, optional probe list |
| `zoom --wave-in out.zwf --probe 'v(out)' --start 0 --end 1u` | `samples,min,max`. An empty interval returns `0,,` |
| `find out.zwf --probe 'v(out)' --cross 0.5` | Crossings linearly interpolated between stored samples. For timing, prefer deck `.meas tran` (accepted solver steps) or record with `sim --wave-grid accepted` |
| `diff out.zwf ref.zwf --atol 1e-6 --rtol 0` | Equal grids required. Default tolerances zero. Explicit `--format json` adds crossing and spectral metrics |
| `export out.zwf --format raw --out out.raw` | Binary RAW per run. CSV also supported. FST needs a file and one run. Merge co-sim VCD/FST with `--events cosim.events` |
| `meas out.zwf --meas '.meas tran peak MAX v(out)'` | Evaluate on stored samples |
| `four tone.zwf --probe 'v(out)' --fundamental 1e6` | Last complete period |
| `fft tone.zwf --probe 'v(out)' --sample-rate 1e9` | Power-of-two block of uniform samples |
| `soa out.zwf --probe 'v(out)' --limit 1` | Absolute peak monitor JSON |
| `eye link.zwf --probe 'v(rx)' --ui 1e-9 --cdr pll` | NRZ eye and jitter JSON. Clock recovery needs at least 64 qualifying transitions |

Slice, query and find default to run 0. Diff and CSV/RAW export default to all runs. Specify a run for multi-run meas, four, fft or soa. For diagnostics see [limits](limits.md).

`wave fft` checks each selected timestamp interval against the supplied positive sample rate in Hz. It rejects nonuniform spacing and mismatched rates before emitting bins. For adaptive traces, use `wave four` or record on a uniform print grid. Select a power of two between 2 and 2²⁴ samples. A flat trace or a nonfinite sample produces a diagnostic. The JSON `bins` array runs from signed DC through Nyquist with peak amplitudes and cosine-reference phases in degrees.

`--phase` sets the time origin for folding crossing phases and defaults to zero seconds. For a pair of columns, the reader subtracts the negative terminal at each recorded timestamp before interpolating. The default threshold is zero volts for a pair and the midpoint of the observed finite extrema for a single column.

The JSON report gives `eye_width` in seconds for the threshold-free interval containing the UI center. A dwell at threshold occupies its entire interval. At the UI center, `eye_height` is the lowest upper-rail voltage minus the highest lower-rail voltage, in volts. Both measurements use linear interpolation between adjacent finite samples. In fixed-clock mode, the circular mean of the crossing phases sets the edge position within the supplied UI. The decision center lies half a UI later. Statistical mode uses the same edge position to align symbol histories. Its JSON `phase` gives the recovered edge time modulo the UI. `jitter_pp` is the range of the unwrapped crossing offsets and `jitter_rms` is their population standard deviation, both in seconds.

Between transitions the clock advances by an integer number of recovered UIs. An ambiguous count under ±1000 ppm holdover uncertainty or a phase wrap relative to the midpoint of the locked phase errors starts a new acquisition. Runs and nonfinite samples also start a fresh track. Only confirmed locked intervals contribute to recovered eye measurements. The report includes the mean recovered period `ui_hat` in seconds, `locked_transitions`, `lock_segments`, and `lock_losses`. Each locked transition contributes its TIE **before** phase and frequency correction.

Both clocks use the first crossing at each bit edge for the fit. The PLL ignores repeat crossings when updating its phase and frequency. The `repeat_crossings` field counts later crossings at the same edge, which still contribute to the raw eye measurements. The report estimates transition density `rho_t` from the number of complete inter-edge intervals divided by their total bit count. With F the fitted CDF, the solver finds the two crossings of `rho_t * (1 − F(x) + F(x − ui_hat)) = target_ber`. Their separation is `eye_width_at_ber`, and `tj_at_ber` is the remaining part of one UI, both in seconds. Zero random jitter uses the limiting step boundaries. Recovery and BER analysis require at least 64 qualifying transitions. A target below the modeled BER floor produces a closed-eye diagnostic. The reported opening is bounded by the measured eye width and total jitter is at least the observed peak-to-peak jitter, even when the model predicts a full UI of opening.

## Legacy alias migration

| Old spelling | Use |
| --- | --- |
| `zams four`, `zams fft` | `zams wave four`, `zams wave fft` |
| `zams soa` | `zams sim --soa` for a deck or `zams wave soa` for a recording |
| `zams compile`, `zams rc`, `zams check-bin` | `zams pdk compile`, `zams pdk rc`, `zams pdk check-bin` |
| `zams dcmatch`, `zams gm-id` | `zams mismatch dc`, `zams dc --gm-id` |
