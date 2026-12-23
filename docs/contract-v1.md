# Zams v1.0 compatibility contract

Before 1.0, CLI options, JSON schemas and runner protocols may change between releases. Pin the Zams version for automation.

This document defines the public interfaces for the 1.x line. Use
`zams --version` to identify a build. Select a decoder by the command and
the format version in its output. The package version, JSON schema, waveform
format, runner protocol and model ABI evolve independently.

Before 1.0, public interfaces may change between releases. Pin the Zams version for reproducible integrations.

Within 1.x, existing documented invocations retain their meaning. New commands
and options can be added. Incompatible changes to field types, units, ordering
of table columns, or wire layouts require a new format version. Human summaries,
help wording, diagnostic prose, timings, private `__` commands, solver caches
and checkpoint internals are outside this contract.

## CLI commands

```text
zams -h | --help
zams -V | --version
zams COMMAND [OPTIONS]
zams DECK [--json] [-o FILE]
zams -b [-r FILE.raw] DECK
```

Use `zams COMMAND --help` for the flags accepted by that command. Bare decks
use the extensions `.sp`, `.spice`, `.cir`, `.ckt`, `.scs` or `.net`. Single-analysis
commands such as `dc` accept either a positional filename or `--netlist FILE`.
Quote probes and expressions in the shell. Results go to stdout unless directed
to a file. Keep stderr separate for diagnostics.

| Command | Operation |
| --- | --- |
| `demo [--json]` | Run an internal divider and RC transient without a model installation. |
| `DECK` | Execute deck analyses and control statements in order. Print summaries and measurements. Select raw, CSV, JSON, ZWF, FST or VCD by the extension of `-o` / `--out`. |
| `-b` / `--batch` | Batch RAW output defaults to the deck stem plus `.raw`. An explicit `-r` overrides deck writes. |
| `sim`, `op`, `dc`, `ac` | Run a transient, operating point, DC sweep or frequency sweep. Use `sim --soa`, `dc --tf`, `dc --gm-id`, `ac --xf` or `ac --pz` for the corresponding specialized analysis. |
| `noise`, `stb`, `sens`, `sp` | Compute noise spectra, stability margins, sensitivities or S-parameters. |
| `rf`, `hb`, `pss`, `pac`, `pnoise` | Run RF characterization, harmonic balance or periodic steady-state, AC and noise analyses. |
| `cosim` | Couple a deck to a digital design. Supply the connection map with `--connect`. See `zams cosim --help map`. |
| `mc`, `mismatch dc\|ac\|tran\|stb\|hb` | Run seeded Monte Carlo trials or estimate mismatch. A yield gate takes `--spec` and `--min-yield PERCENT` in the range 0–100. |
| `pvt [sim]`, `pvt pss`, `pvt mc` | Run ordered corners, oscillator tuning or a persistent campaign. Use `--campaign DIR` and add `--resume` to reuse verified trials. |
| `check` | Compare golden data, measurements or determinism with `check --manifest FILE` or `check --netlist FILE`. |
| `compat DECK [--json]` | Detect SPICE, Spectre, HSPICE or LTspice syntax and check sweep points without solving. Use trusted decks because validation can load native model libraries. |
| `why DECK` | Inspect conflicting drivers and singularities. Add `--live` to run the selected solves and `--live --json` for ranked diagnostics. |
| `wave summary FILE.zwf [--json]` | Summarize one run as JSON. Use `--signals`, `--max-signals`, `--run`, `--from` and `--to` to select signals and samples. Add `--json` for JSON errors. |
| `wave` | Other operations include `slice`, `query`, `zoom`, `diff`, `find`, `eye`, `meas`, `four`, `fft`, `soa` and `export`. Export supports CSV, RAW, VCD and FST. VCD export requires `--events`. |
| `pdk` | Use `install`, `rollback`, `doctor` and `inspect` for model management, or `compile`, `check-bin` and `rc` for compilation, bin checks and parasitics. |

Standalone `op`, `dc`, `sim`, `ac`, `noise`, `stb`, `sp`, `hb` and non-cosim
`mc` support `--raw-out FILE.raw` for SPICE3 plots. The default encoding is
binary. Add `--raw-ascii` for a text Values section.

## Exit codes

Read the process status even when a report was written. Interpret the code in
the context of the invocation.

| Code | Deck or batch invocation | Other commands |
| ---: | --- | --- |
| 0 | All runs finished without reported errors | Success, including help, version and a completed smoke check |
| 1 | Results published with diagnostics, for example an unresolved measurement | General failure, unknown command, failed assertion, missed MC yield target or failed bundle verification by doctor |
| 2 | Invalid deck invocation or missing operand | Invalid check configuration, invalid MC yield gate, archive install error or invalid PVT output paths |
| 3 | Input, deck loading, override or planning error | No general meaning assigned |
| 4 | Execution or solve failure | No general meaning assigned |
| 5 | Output publication failure | `check` was inconclusive because required evidence was unavailable |

For `check`, any `FAIL` takes precedence over `INCONCLUSIVE`. A case run without
a qualification assertion can be `COMPLETED`. If every case is `COMPLETED`,
`check` reports `passed: false` and exits with code 0. Require `PASS` when
evidence of qualification is needed. Ordinary subcommand argument errors can
return 1. Do not treat every nonzero code as a solver error.

## Versioned JSON schemas

JSON is UTF-8. Match keys by name and preserve array order. A missing optional
field, a JSON `null` and numeric zero are distinct. Reject unsupported schema
versions before interpreting data. For extensible reports, tolerate extra
fields. For tables, check column names, units and row width against the
requested analysis. The [schema v1 corpus](../crates/zams-cli/tests/schema_v1/README.md)
contains per-analysis fixtures.

The shared JSON writer uses `schema_version: "zams.envelope/1"` and a separate
command `schema` ID. It records `zams_version`, `status` (`PASS`, `FAIL`, `UNKNOWN`,
`INCONCLUSIVE` or `ERROR`), SI `units`, `provenance` (command, input name and
SHA-256 when available, threads and deterministic mode) and a `payload` object.
The existing commands below retain their flat layouts and status vocabularies.

### Deck and demo results

`zams DECK --json`, `-o report.json` and `zams demo --json` use
`"schema":"zams.result/1"`. The following example illustrates a successful
operating point.

```json
{
  "schema": "zams.result/1",
  "zams_version": "1.0.0",
  "command": "batch",
  "inputs": ["divider.sp"],
  "effective": {"batch": false},
  "runs": [{"analysis": "op", "points": 1, "measurements": {}, "coordinates": {}}],
  "diagnostics": []
}
```

`command` is `batch` for a deck, including a bare deck, or `demo` for the
built-in example. `effective.batch` records batch mode. Each run has an
analysis name, point count, measurement map and sweep coordinates. An optional
`results` map holds named scalars. Unresolved measurements are null. On deck
errors, `--json` can still return this envelope with diagnostic strings and
an empty or partial `runs` array.

### Command reports

See the [CLI JSON contracts](schemas.md) for field definitions, selection
rules and failure responses for compatibility checks, summaries and live solves.

| Producer | Version and content |
| --- | --- |
| Analysis `--format json`, `cosim --sweep --format json`, `wave query --format json` | `schema_version: 1` with ordered `columns` and `rows`. Each row is an array in column order. Missing numeric cells use null and appear blank in CSV. |
| `sim --json-out -` | `schema_version: 1` with a transient summary including `tstop`, `t_last` and analysis statistics, or a `runs` array for steps. With `--json-out FILE`, stdout retains the waveform. PVT groups runs by named `corners`. |
| `sim --soa` | One monitor object with `schema_version: 1` or an ordered array of such objects. |
| `check --json` | `schema_version: 1`, boolean `passed`, counts `total`, `failed`, `completed` and ordered `cases`. Each case carries `name`, `status`, `max_abs_error`, `determinism_0_ulp`, `csv_sha256` and `wall_s`. FAIL and INCONCLUSIVE cases include `diagnostics`. Unavailable evidence can be null. An unreadable manifest returns `zams.result/1` and exits 2. |
| `compat DECK --json` | `schema_version: 1` with dialect and per-card diagnostics. A `supported` report exits 0 and an `unsupported` report exits 1. An unreadable root deck returns `zams.result/1` and exits 2. |
| `wave summary FILE.zwf --json` | `schema: zams.wave_summary/1` and `schema_version: 1` with `status: PASS`, axis bounds, point count and signal statistics on success or `status: ERROR` and `error` on failure (exit 1). |
| `why DECK --live --json` | `schema: zams.why/1` and `schema_version: 1` with `status` and ranked `causes`. Only `pass` exits 0. Both `fail` and `refusal` exit 1. |
| `pdk doctor --format json` | `schema: zams.pdk_doctor/1` and `schema_version: 1`. Read `ok`, `status` (`pass` or `fail`), `tools` and `pdks`. A full inventory includes `models`, `osdi_dir` and `cache_dir`. Failures include `error` and `hint`. Early failures can omit the inventory. Legacy discovery can return exit 0 with `ok: false`. |
| `pvt mc --campaign DIR` | `report.json` has `schema: zams.campaign/1` and `schema_version: 1`, with `analysis`, `seed`, `variation`, `runs`, `specs`, ordered `points`, `overall` and `worst_point`. |

Campaign points identify the zero-based index, corner, temperature and
overrides. Points and totals report trials, solver failures, passes, joint
yield as a fraction, per-spec counts and yields, and metrics with count, mean,
population sigma, min, max and p05/p50/p95. Undefined statistics are null.
The first point with the lowest joint yield is the worst point. The campaign
manifest and trial ledger are resume state. Use the report for interchange.

### Input documents

* A `check` manifest uses `schema_version: 2` for extended comparison and
  measurement rules. Each ordered case needs a unique `name` and a `netlist`.
  Resolve paths relative to the manifest. `check` rejects `schema_version: 1`
  manifests with exit code 2 and the message `migrate to schema_version 2`.
  The output report stays at v1.
* A cosim connection map can use v1 for explicit ports or v2 for features such
  as `auto_connect` and domains. Its version is independent of the runner.
* An archive's root `manifest.json` has `schema: zams.osdi-bundle/1`, a
  `target` and `entries`. Each entry supplies a name or relative path and a
  64-hex-digit `sha256`. Required engines are `bsim4_ecl.osdi`, `psp103.osdi`
  and `bsim3v3.osdi`. `vbic_1p3.osdi` is optional.

## .zwf waveform format (XWF2)

`.zwf` and `.xwf2` recordings share the same binary representation. All
multibyte fields are **little-endian**. Samples are IEEE 754 binary64. A time
trace places sweep coordinates before `time_s` and probes after it. Use the
last `time_s` as the time axis. CLI time windows include both endpoints and
`--run N` is zero-based.

| Section in file order | Current encoding |
| --- | --- |
| Header | Eight bytes `ZAMSWF2\0` (final NUL), u32 column count, u32 row capacity per group. Each column has a u32 byte length followed by that many UTF-8 bytes. |
| Data | One independently encoded block per column in each row group. Only the last group can be short. Each block ends with a u64 checksum of its encoded bytes, including the mode. |
| Index | One min/max tree per column. For G nonempty groups, store 2G − 1 entries in node order, numbered from 1, with leaves starting at G in recording order. An empty recording has no entries. |
| Run directory | One u64 first-row index per run, beginning at zero. The next start or the total row count is the exclusive end. |
| Metadata checksum | One u64 over the header including labels, run directory and three numeric footer fields, concatenated in that order. |
| Footer | Three u64 values giving the index offset from file start, total rows and run count, then the eight ASCII bytes `XWF2MET!`. The footer occupies the last 32 bytes. |

A tree entry stores a u64 absolute block offset, a u32 block size including
its checksum, binary64 minimum and maximum, then a u64 checksum of the preceding
28 bytes. Internal nodes have zero offset and zero size except that size 1
at an internal root certifies a finite column. Bounds skip NaNs. An empty
bound is (+∞, −∞).

The first byte of a block selects its encoding.

* `0` carries one binary64 per sample. `1` repeats a single binary64.
* `2` carries XOR differences between consecutive sample bit patterns.
* `3` adds a one-byte decimal exponent from 0 to 9, then signed integer
  differences. Reconstruct by wrapping addition modulo 2⁶⁴, interpreting the
  sum as i64 and dividing its binary64 value by ten to the exponent. The
  writer uses this mode only when every sample round-trips bit for bit.

Both difference modes start from zero for each block. Decode the raw LZ4
block into eight byte planes, least significant plane first. Byte i of each
plane supplies the corresponding byte of difference i.

Checksums use 64-bit FNV-1a. Validate metadata on open and blocks and entries
on access. Bound dimensions before allocating (1–1,048,576 columns, 1–8,192
rows per group, at most 16 MiB of label bytes). Reject invalid lengths,
offsets, encodings and checksum mismatches. Readers also accept `XWF2FNV!`
without the metadata checksum and `XWF2END!` without any checksums.

## RUNNER_V3 wire protocol

External cmd, Veryl and Celox runners must answer `--protocol` with exactly
`ZAMS_COSIM_RUNNER_V3`, LF and exit status zero. The host invokes `--stdio`
with `--quantum-fs N` and ordered bindings. Keep logs on stderr and flush
each line. All peers use the following canonical ASCII layout offer.

```text
ZAMS_COSIM_RUNNER_V3 07 1000 0 pad:I:R:64:0000000000000000 up,dn,g,j,c:O:N:320:3d719799812dea11
```

Separate fields with one space. The capability mask 07 includes four-state
logic (01), binary64 (02) and electrical contributions (04). Next come
the decimal tick size in femtoseconds and split flag (0 or 1). Each input,
then each output, contributes `name:direction:kind:width:C` in binding order.
C is the fixed capacitance in farads as 16 lowercase binary64 hex digits,
zero for other ports. A group of carrier names uses commas.

The host checks the whole line and replies with the lowercase SHA-256 hex
digest of the offer excluding LF. The runner verifies and echoes the digest.
SV and DPI harnesses and the VPI shim prefix the echo with
`ZAMS_COSIM_RUNNER_V3 ` to separate it from DUT output. The VPI socket also
starts with the version on its own line. Every message ends with LF.
Any disagreement aborts before Sense. Old checkpoint images are incompatible.

Stdio data lines start with `ZAMS_COSIM_RUNNER_V3 `, followed by two
lowercase hex digits per payload byte and LF. The host limits incoming
data lines to 64 MiB before LF. Multibyte fields are **big-endian**.
Tags are single ASCII bytes before hex encoding.

1. The host sends Sense (`S`), u64 tick, u32 input count and typed values.
   The runner replies with Drive (`D`), the same tick, u32 output count
   and values. Counts include one per vector or electrical contribution.
   Split mode appends two additional groups of output logic snapshots.
2. Start at tick zero. Advance to the next event deadline or sample period,
   capped at the stop tick. After the last Drive the host closes stdin
   and expects EOF on stdout and a successful process exit.

| Value tag | Payload after tag |
| --- | --- |
| `L` | Positive u32 width W, then ceil(W/64) u64 words of the A plane followed by as many B words. Low words come first within a plane. Unused high bits are zero. Bit pairs (A,B) 00, 10, 01, 11 represent 0, 1, Z, X respectively. |
| `R` | One finite IEEE 754 binary64, preserving signed zero. |
| `N` | Five finite binary64 words in order Gup, Gdn, G (siemens), J (amperes), C (farads). Only J may be negative. Plain Norton pairs have zero rail legs and zero C. |

An electrical pad senses the solved voltage as `R`. The analog solver stamps
all three conductances together, injects J and keeps C connected in Hi-Z.

Reject malformed hex, missing LF, premature EOF, unexpected tags, incorrect
ticks, counts, types or widths, nonzero padding, trailing bytes and output
after the last Drive. See the [wire fixtures](../crates/zams-cli/tests/v013_runner_v2_host.rs)
for complete exchanges including a 129-bit port.

### Paired RNM accuracy

The [paired-view gate](../crates/zams-cli/tests/v033_eenet_svrnm.rs)
executes the same closed-loop PLL, SAR, LDO and pad with each view.
Droop errors use transistor droop depth. Settling uses the final 2% band.
Both errors and PLL frequency error must be within 1.5%, and SAR codes
must match exactly. Voltage deadband may consume at most a tenth of the
droop budget. Run `scripts/check_m33_release.sh` with the PSP103 bundle
and Xezim for the additional release checks.

## OSDI 0.4 and 0.5 support policy

OSDI 0.4 is the compatibility baseline. OSDI 0.5 support depends on the
descriptor layout, requested extensions and analysis. Use only trusted
host-native libraries. Inspect them with `zams pdk inspect --osdi FILE`
and check the selected descriptor with `zams op DECK --op-info`.

* Recognized 0.5 descriptor sizes include 360, 368 and 400 bytes. The
  376-byte layout requires support for `accept`. Unsupported ABI versions,
  layouts, missing symbols and invalid descriptors are errors.
* Extension diagnostics on stderr use `schema_version: 1` and code
  `osdi_unsupported_extension`. Inspect `osdi_version`, `descriptor`,
  `extension` and `action`. An `ignored` hook has no effect in that analysis.
  A `rejected` extension prevents loading. Valid 400-byte descriptors support
  `transition`. Only malformed `transition` descriptors are rejected.
* Where supported, `sim` and `mc --analysis tran` call `accept` after accepted
  steps. Inspection, operating-point and DC commands can report it as
  ignored. A transient model using `absdelay` can run in transient analysis
  while AC and noise reject that delay without emitting a partial sweep.

## v0.25.0 robustness gate

Run both stages from the repository root with the CLI and test targets built.
The time budgets exclude compilation.

```sh
cargo test --offline --locked -p zams-cli --test v025_contract_and_robustness
python3 scripts/soak_parsers.py --duration-s 720 --max-cases 250000 --plateau-s 45 --report-json soak.json
```

**Deterministic torture suite (under 60 seconds).** About 2,000 targeted
cases complement the seeded parser tests. They check bitwise round trips,
every proper byte prefix and tiny files claiming enormous dimensions. XWF2
mutations repair FNV-1a checksums on metadata, index entries and blocks.
Ledger mutations recompute each changed record's SHA-256. A truncated
waveform or ledger header must fail cleanly. After a torn ledger append,
resume must preserve every complete record and remove only the partial tail.
On Linux the corruption tests run with a 256 MiB address-space limit.

Time the CLI on 1,000, 10,000, 100,000 and 200,000 nested definitions,
continuation lines and cyclic parameter dependencies. Use the median of
three runs per size. A tenfold increase may cost at most 15× as much time.
Spectre must accept 64 nested definitions and reject the 65th in under
200 ms even in a 200,000-level deck. SPICE nesting, continuations and
parameter cycles must each fail with the expected diagnostic in under 1 s.

**Plateau-stopped soak (at most 15 minutes, fewer than 250,000 executions).**
The flags above are the defaults. All workers share a 12-minute deadline
and a case budget. The strict execution limit allows at most 249,998 mutated
cases plus one seed invocation. Stop earlier after 45 seconds without a new
combination of format, exit code and first diagnostic word, ignoring source
locations. This is a proxy for parser behavior. Allow for
seed generation and in-flight calls to finish. Require a successful exit,
nonzero cases, zero panics and no failures. Keep the JSON report for the
stop reason, counts and any failure's seed, worker, case index and input.

## Release matrix

The four release targets pair each CLI with libraries of the same OS and
architecture. The Linux glibc floor depends on the release build environment.
Builds in the `manylinux_2_28` container require **glibc 2.28+**. Native
`ubuntu-24.04` builds require the build host's glibc version or newer.

| OS | CPU | Release suffix | Bundle target |
| --- | --- | --- | --- |
| Linux | x86-64 | `linux-x86_64.tar.gz` | `linux-x86_64` |
| Linux | ARM64 | `linux-aarch64.tar.gz` | `linux-aarch64` |
| Windows | x86-64 | `windows-x86_64.zip` | `windows-x86_64` |
| macOS | Apple silicon | `macos-aarch64.tar.gz` | `macos-aarch64` or `aarch64-apple-darwin` |

Verify the CLI archive against the release's `SHA256SUMS`. For an engine
archive, supply its trusted digest to `zams pdk install --from-archive FILE
--sha256 HEX`. Use `--offline --sha256 HEX` to reuse a cached archive.
Run `zams pdk doctor --format json` after installing. Use `zams pdk rollback`
to switch back to a previous installation. Digital tools, model cards and
native engines have their own availability requirements.

## Migration from v0.15.x

1. Record `zams --version` and run `zams demo --json`. Keep existing
   positional or `--netlist` scripts. For grouped spellings, `tran` maps to
   `sim`, `tf` to `dc --tf`, `pz` to `ac --pz`, `dcmatch` to `mismatch dc`
   and `rc` to `pdk rc`. The original spellings remain accepted.
2. Keep table readers on `--format json` and transient summary readers on
   `--json-out`. When switching to bare decks use `--json` and iterate
   `runs`. Allow the additional named schema on doctor and campaign reports.
   Distinguish missing evidence from failed comparisons in CI.
3. Recheck nested includes, library sections and PWL data using paths
   relative to the containing file. Quote paths containing spaces. Keep old
   XWF2 files and read their footer markers before assuming checksum coverage.
4. Verify the host target and reinstall matching engines when moving
   platforms. Qualify 0.5 extensions per analysis. For external runners,
   start with `auto`, verify the typed exchange and pin `v2` when required.
5. Keep baseline results and compare a representative deck with
   `zams check --manifest checks.json --json`. Start a new campaign directory
   if the binary or inputs changed. Resume checks fingerprints and replays
   a stored chunk per point.
