# Schema v1 CLI compatibility corpus

Run `cargo test -p zams-cli --test suite_l5_core schema_v1::` from the repository root. The tests
use Python 3's standard library and Icarus Verilog (`iverilog` and `vvp`).
The flicker cases include a typed Verilog-AMS noise source. No OSDI bundle is needed.

[golden.json](golden.json) records version 1 and the expected CLI payloads.
On Linux x86-64, a runtime math probe selects [v0.18.0 rows for glibc 2.34](rows_glibc234.json)
for the two PZ decks and the Fourier deck. Pass `glibc234` after the family
when running `contract.py` manually on that platform. Both sets of rows
require exact binary64 agreement.
The fixture version stays at 1. Machine reports use `zams.result/3`.
The harness reads the complete report from a file and checks the stdout preview separately.
Each `argv` starts with the subcommand and uses paths relative to this directory.
To replay a case, run `zams` with those arguments and append `--threads 1` or
`--threads 20` and the output option below. Omit the thread flag for
`sens`, `wave four`, `wave fft` and `sim --soa`.

| Analysis | JSON option | Default stdout |
| --- | --- | --- |
| DC, AC, TF, XF, STB, SP, sensitivity, noise, SPICE and Spectre PZ | `--json -o report.json` | CSV table |
| Fourier, FFT, HB, RF, both envelope modes, all five mismatch commands and Monte Carlo | `--json -o report.json` | CSV table |
| PSS, PAC and PNoise including autonomous and driven HB | `--json -o report.json` | CSV table |
| Co-simulation with `--sweep` | `--json -o report.json` | CSV table with two hexadecimal hash strings |
| Transient `sim` | `--json -o report.json` | CSV waveform |
| SOA | Default | One versioned monitor object or an ordered array of versioned objects |

* Each run table has column descriptors, rows, a total row count and a truncation flag. Column order, labels, units embedded
  in names, row width, row order, and cell types are part of the contract.
  Successful driven HB, forced PSS and PAC tables include `"stability": "STABLE"`
  and `"reason_code": null`.
  JSON nulls in the result rows correspond to empty CSV fields. Explicit CSV must match the default.
* Transient results are in `runs`. The fixture field `waveform` describes
  CSV samples from a separate invocation of the same simulation.
* JSON object order and whitespace are immaterial. Duplicate keys, nonfinite
  numbers and extra fields fail. Numbers must match the golden binary64 values
  exactly, including signed zero. The default output and complete report must match between worker counts
  after accounting for the two worker-count fields. Large autonomous PSS waveforms use a full CSV
  comparison plus sample count, period, swing and closure checks.
* Error cases check the usage, input or solver exit code and the recorded
  final diagnostic on stderr. Machine output must agree with the exit code
  and diagnostic. Plain output must leave stdout empty.

Review changes to the golden values alongside their deck or CLI changes. Check
the affected quantity independently before accepting a numerical change.
Keep incompatible output formats in a separately versioned corpus.


For additional reports, run `cargo test -p zams-cli --test suite_l5_core wave::` for
postprocessing and `cargo test -p zams-cli --test suite_l6_pdk pdk_certification::offline_pdk_install_and_doctor`
for PDK diagnostics.

Run `cargo test -p zams-cli --lib analysis::op::tests` without a model bundle
to check the `gm-id` header, signed values, escaping and missing cells for NaN
and both infinities. With the OSDI bundle, run
`cargo test -p zams-cli --test suite_l6_pdk pdk_certification::gm_id_bsim4_schema` to check
[gm_id.sp](gm_id.sp) against the CLI in both formats. The test checks signed
NMOS and PMOS currents, recomputes `gm / |Id|` and checks the below-tolerance
point in sweep order. The separate
`cargo test -p zams-cli --test k12_core psp103_tables_match_ngspice47 -- --ignored`
test compares the PSP103 `op` and `gm-id` tables with ngspice.
