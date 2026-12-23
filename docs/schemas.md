# Agent CLI JSON contracts

Each report is one UTF-8 JSON object followed by a newline on stdout. Read
stderr separately for human diagnostics. Verify the command and its numeric
`schema_version` or exact `schema` string before reading fields. A change to a
field's meaning or type requires a new schema version. Consumers should ignore
additional fields. See the [v1 contract](contract-v1.md) for other commands.

## Deck compatibility

```sh
zams compat amplifier.scs --json
```

Use trusted decks. Checking sweep points can load native OSDI libraries.
The report uses `schema_version: 1`. Its `dialect` is `spectre`, `hspice`,
`ltspice` or `spice`. A `status` of `supported` (exit 0) means validation
succeeded without solving. An `unsupported` report exits 1. An unreadable
root deck exits 2 with a `zams.result/1` error report containing an empty
`runs` array and a diagnostic naming the file.

`supported_idioms` lists recognized features. `unsupported_count` counts
unsupported entries in `cards`, including any unclassified input counted by
`silent_ignores`. Each entry gives the source `file`, one-based opening
`line`, logical `card` text, `status` (`supported` or `unsupported`),
`diagnostic` and `suggestion`. A nonpassive network can also include
`code` (`NPORT_NON_PASSIVE`), `data_file`, `frequency_hz` and `sigma_max`.

## zams.wave_summary/1

```sh
zams wave summary out.zwf --json
zams wave summary out.zwf --signals 'v(in),v(out)' --from 1u --to 4u --max-signals 2 --json
```

The report includes `schema_version: 1` and `status` (`PASS` on success or `ERROR` on failure).
The input is an indexed Zams recording (`.zwf` or `.xwf2`). RAW is an export
format. Summary emits JSON by default. Use `--json` to receive JSON on errors
too. Exit 1 returns `error` and `schema` for invalid files, unknown signals,
invalid options or empty windows. Exit 0 returns the following fields.

| Field | Meaning |
| --- | --- |
| `analysis` | Inferred from the axis label. `time_s` means `tran`, `frequency_hz`, `freq_hz`, `frequency` or `freq` means `ac`. Otherwise the first column is a `dc` sweep. |
| `t_start`, `t_end` | First and last recorded coordinates in the inclusive window, in seconds, Hz or DC sweep units. |
| `points` | Number of selected rows in one run. `--run N` defaults to 0. |
| `signals` | Array of statistics for columns after the axis. |
| `truncated`, `omitted_signals` | Whether eligible signals were dropped and how many. |

Each entry contains the recorded `name`, `min`, `max`, last sample `final`,
`rms`, `swing` (maximum minus minimum), `transitions` and `clipped_or_nan`.

On both print and accepted transient grids, `rms` uses the same time integral as
`wave meas`. Each finite segment with endpoint values `a` and `b` contributes
`dt * (a² + a*b + b²) / 3`. Divide the sum by the total segment duration
and take the square root. Sweeps and windows with no finite
segments retain the root mean square of the finite samples.

Transitions count mid-swing crossings with hysteresis at 47.5% and 52.5%
of the swing. A trace that begins at the midpoint counts its first departure.
A swing of 1e-9 or less gives zero transitions. The flag marks nonfinite
samples or overflow in the swing. The recording has no
analog clipping thresholds. Nonfinite samples are excluded from aggregates
and break adjacency. Unavailable or nonfinite numbers are JSON `null`.
Signal values are rounded to six significant digits for compactness. Use
`wave query --format json` for full transient sample precision.

Without `--signals`, changing or flagged signals come first, then voltages
within each group, then recording order. An explicit list preserves its
order and restricts the omission count to that list. A bare node name like
`out` resolves to `v(out)` if there is no exact label. By default the command
keeps up to eight signals and drops trailing entries as needed to stay below
1,200 bytes including the newline. An explicit positive `--max-signals`
overrides both defaults. Token counts depend on the tokenizer and the data.

## zams.why/1

```sh
zams why deck.sp --live --json
zams why --netlist deck.sp --analysis tran --time 2u --live --format json
```

Both JSON flags emit `schema_version: 1` alongside `schema: zams.why/1`.
By default a live run executes every
active `.op`, `.dc`, `.tran`, `.ac` and `.noise` analysis. With none of these
cards, it solves the DC operating point. Use `--analysis` to select one
solve or `--time` to inspect a specific time. Live checks validate output
references and initial voltage constraints. Decks without circuit elements
return `refusal`. Static text inspection alone cannot establish a pass.

| `status` | Exit | Meaning |
| --- | --- | --- |
| `pass` | 0 | All requested solves completed. `causes` is empty. |
| `fail` | 1 | The deck failed to elaborate, violated a constraint or failed a solve. |
| `refusal` | 1 | Input, usage, unsupported analysis or resource limits blocked the requested check. |

On failure or refusal, `causes` contains one to three entries, in rank order.
Each entry has an integer `rank` starting at 1, a `category`, a numeric
`confidence` between 0 and 1, a `location` object with `file` and one-based
`line`, a `node_or_device`, a `summary` and a `suggested_fix`. Unknown lines
use 0 and unknown names use the empty string. A directive such as `.ic` can
appear in place of a device. Confidence describes the strength of the
diagnostic evidence. It is an ordering aid without statistical calibration.
Several drivers can contribute to one conflict.

Categories include `voltage_conflict`, `initial_condition`, `floating_node`,
`singular_matrix`, `model`, `invalid_passive`, `nonfinite`, `convergence`,
`undefined_parameter`, `missing_subcircuit`, `missing_source`, `include`,
`output`, `syntax` and `input`. Use the status and category for automation. Diagnostic
text and paths can vary across platforms.
