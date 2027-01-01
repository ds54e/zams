# Current CLI and JSON reference

Pin the package version for automation. The result schema, input formats,
waveforms, runner protocol and model ABI have separate version identifiers.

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

Golden CSV, stitched DSPF, RAW waveform imports, Liberty characterization
specifications and EM limit files accept a leading UTF-8 byte order mark.

| Command | Operation |
| --- | --- |
| `demo [--json]` | Run an internal divider and RC transient without a model installation. |
| `DECK` | Execute deck analyses and control statements in order. Print summaries and measurements. Select RAW, CSV, JSON, ZWF, FST, VCD or NPY by the extension of `-o` / `--out`. |
| `-b` / `--batch` | Batch RAW output defaults to the deck stem plus `.raw`. An explicit `-r` overrides deck writes. |
| `sim`, `op`, `dc`, `ac` | Run a transient, operating point, DC sweep or frequency sweep. Use `sim --soa`, `dc --tf`, `dc --gm-id`, `ac --xf` or `ac --pz` for the corresponding specialized analysis. |
| `delta BASE EDITED` | Re-simulate a transient edit with verified partition reuse or a full solve. |
| `opt DECK --objective EXPR --param NAME=LO:HI` | Size parameters with adjoint gradients. Check `summary.evaluations`, `summary.circuit_evaluations` and `summary.converged`. |
| `rpc --stdio` | Serve [line-delimited JSON-RPC 2.0 requests](cli.md#sizing-edits-and-rpc) until EOF. |
| `noise`, `stb`, `sens`, `sp` | Compute noise spectra, stability margins, sensitivities or S-parameters. |
| `eye` | Measure a [fixed-clock NRZ eye](analyses.md#eye-measurements-and-clock-recovery) on a transient deck. Both `eye` and `stb` accept `--sens NAME[,NAME...]` for ranked card derivatives. |
| `sp step` | Fit Touchstone data and sample the response of one scattering entry to a step, ramp or pulse. |
| `char` | Generate Liberty or IBIS models with `--liberty` or `--ibis`. Use `--verify-views` to check timing views. |
| `emir` | Check extracted wire currents, IR drop and self-heating against limits, or run `--thermal-audit` for DC power balance. |
| `rf`, `hb`, `pss`, `pss --pac`, `pss --pnoise` | Run RF characterization, harmonic balance or periodic steady-state, AC and noise analyses. |
| `cosim` | Couple a deck to a digital design. Supply the connection map with `--connect`. See `zams cosim --help map`. |
| `mc`, `mismatch dc\|ac\|tran\|stb\|hb` | Run seeded Monte Carlo trials or estimate mismatch. A yield gate takes `--spec` and `--min-yield PERCENT` in the range 0–100. |
| `study sim`, `study pss`, `study mc` | Run ordered corners, oscillator tuning or a persistent campaign. Use `--campaign DIR` and add `--resume` to reuse verified trials. |
| `study run`, `study report`, `study replay`, `study branches` | Execute a shared-draw study, review captures, repeat a trial or branch from a checkpoint. |
| `study corner`, `study center`, `study equiv` | Extract or replay a worst case, optimize parameters or compare waveforms. Use `study equiv --pvt MANIFEST.json` for corner pairs. |
| `study pmic`, `study rfic`, `study power-fsm`, `study trim`, `study sram`, `study faults` | Grade power or RF plans, replay power states, choose trim codes, estimate SRAM yield or check fault coverage. See [study schemas](schemas.md). |
| `check --manifest FILE`, `check --netlist FILE` | Compare golden data, measurements or determinism. |
| `check scope`, `check --erc`, `check --sta-paths`, `check si` | Audit variation, check electrical rules, verify timing paths or grade signal integrity. |
| `compat DECK [--json]` | Detect SPICE, Spectre, HSPICE or LTspice syntax and check sweep points without solving. Use trusted decks because validation can load native model libraries. |
| `why DECK` | Inspect conflicting drivers and singularities. Add `--live` to run the selected solves and `--live --json` for ranked diagnostics. |
| `why convergence`, `why pex` | Trace [solver recovery](checks.md#diagnose-convergence-and-check-electrical-rules) or [diagnose an extracted limit](analyses.md#diagnose-an-extracted-limit). |
| `wave summary FILE.zwf [--json]` | Summarize one run as JSON. Use `--signals`, `--max-signals`, `--run`, `--from` and `--to` to select signals and samples. Add `--json` for JSON errors. |
| `wave` | Use `query`, `zoom`, `diff`, `find`, `eye`, `meas`, `four`, `fft`, `linearity` or `soa`. |
| `wave import`, `wave export` | Import RAW or PSF-ASCII. Export CSV, RAW, NPY (`--format npy`), PSF-ASCII (`--format psfascii`), FST or VCD. VCD export requires `--events`. |
| `pdk` | Use `install`, `rollback`, `doctor` and `inspect` for model management, or `compile`, `check-bin` and `rc` for compilation, bin checks and parasitics. |

Standalone `op`, `dc`, `sim`, `ac`, `noise`, `stb`, `sp`, `hb` and non-cosim
`mc` support `--raw-out FILE.raw` for SPICE3 plots. The default encoding is
binary. Add `--raw-ascii` for a text Values section.

## Exit codes

| Code | Status | Meaning |
| --- | --- | --- |
| 0 | COMPLETED or PASS | Completed without binding checks or all binding checks passed |
| 1 | FAIL | A declared limit failed, including negative timing slack or OPTIMISTIC |
| 2 | ERROR | Usage or command configuration error |
| 3 | ERROR | Invalid or missing input, including an unsupported contract |
| 4 | ERROR | Solve or execution failure, including a proven unstable driven HB orbit |
| 5 | INCONCLUSIVE | Unresolved measurement, untriggered check, UNKNOWN stability, OUT_OF_TABLE, UNEXERCISED or PARTIAL |
| 6 | ERROR | Could not write or publish output |

The first error outranks all verdicts. A failure outranks an inconclusive
result. Informational metrics and report-only checks do not change the exit.
Inspect the individual checks even after a failure.

## Versioned JSON schemas

Pass `--json` for one UTF-8 `zams.result/3` document on
stdout, including on errors. Keep stderr separate. A closed output pipe
returns 6 and cannot receive the document.

For `rpc --stdio`, `--json` applies only to CLI errors before startup.
Once the server starts, stdout carries only JSON-RPC replies. Protocol
errors are returned in the stream and EOF ends it without a summary.
If `session.load_deck` reports an invalid deck (`-32003`), the previous
deck stays loaded. The process exits 3 at EOF unless a subsequent load in
the same session succeeds. Closing the session preserves an outstanding
input error.

| Field | How to read it |
| --- | --- |
| `schema`, `command`, `status`, `exit_code` | Check the schema and compare the integer code with the process exit. |
| `git_sha`, `zams_version`, `verdict` | Build identity and verification verdict. A completed run without binding checks is vacuous. |
| `resolved_policy` | Preset, expert customization, policy and circuit digests, pruned stub count and permanent shunt conductance in siemens. Null when no single policy describes the runs. |
| `determinism` | Thread count, trajectory hash and floating-point checks. A failed floating-point check precludes PASS. |
| `rules_lock` | Causal rule evidence when supplied. |
| `provenance` | Package version and solver worker count. MC uses one solver worker per independent trial and `hb --imd3` uses one per independent grid. DWR audits set `threads` to null so the full report can be compared byte for byte across worker counts. For other modes exclude the worker counts in provenance and determinism when comparing runs. |
| `summary` | Command-specific counts, observations and details, such as `cases` for check. |
| `runs` | Analysis, zero-based index, coordinates, metrics and optional table. |
| `checks` | Individual verdicts with a binding flag. An unavailable value or margin is null. |
| `diagnostics` | Code, severity, file, line, object, time in seconds (`t_s`), message and hint. Unknown details are null. |
| `artifacts` | Path, format, bytes, SHA-256 and completeness of published files. A report excludes its own digest. |

For a clean checkout, `zams --version` and `-V` print only the program
name and package version.
Staged or unstaged changes to tracked files anywhere in the checkout
add a space and `<full-commit-sha>-dirty`. Untracked files are ignored.
In CLI JSON (including `demo` and `pdk doctor`), `git_sha` keeps the full
commit ID without a suffix. Check `provenance.git_dirty` for `false` (clean),
`true` (modified) or `null` (unknown). Require an explicit `false` and the
expected commit for a verified clean build.

Without Git metadata, a source archive keeps the package-only version
line and reports `null` for tree state. A valid nonzero 40-hex
`ZAMS_BUILD_SHA` supplies the fallback commit ID, otherwise `git_sha`
is null. Setting `RELEASE_REQUIRE_GIT_SHA=1` still requires a commit ID.
A failed Git status check also leaves the tree state unknown.
The build script sets `ZAMS_GIT_DIRTY` to `true`, `false` or `unknown`.
Setting it at runtime cannot change the embedded result.

The command `status` reports binding check outcomes. The verification
`verdict` requires additional evidence for `PASS` including a nonzero Git
identity, a SOLVPOL2 digest, worker count and trajectory hash. Absent
evidence is null. A successful static check or a group of different
trajectories can therefore have `status` of `PASS` with an `INCOMPLETE`
verification verdict. For thread sets the count is the largest solver
budget used. Only evidence shared by all runs is reported for the policy
and trajectory. Use `ResultV3::from_json` to read the verification fields
from a full CLI document or a standalone manifest.

For `study mc --analysis tran`, choose `--preset cx` (default) or
`--preset ax`. The campaign stores a digest of the resolved SOLVPOL2
settings at each nominal point. Changing the preset blocks `--resume`.
Deck and library inputs, temperature and parameter overrides belong to
the point fingerprint. With unchanged solver settings, `--resume` solves
changed points again and reuses matching chunks.

### Deck and demo results

```sh
zams demo --json
zams circuit.sp --json -o all.csv -o all.json
```

Read `runs[i].table.columns` as ordered name and unit pairs. The unit
`degC` denotes Celsius, `1` denotes dimensionless and null means unknown.
Keep null measurements distinct from zero. Stdout shows up to 20 runs and 20 rows per table, with failed points first when truncated. Read `total_rows` and
`truncated` at the document and table levels before using a preview. Checks cover every point.
In nested DC sweeps, `outer_value` (second source) precedes `inner_value`
(first source) in both JSON and CSV.

Unredirected `.control` `print` and `echo` output appears in `summary.console`
in execution order, including line breaks. With CSV output and no JSON report,
the same text goes to stderr. Missing console vectors produce a warning in
`diagnostics` and on stderr.

For `.assert` and `.soa`, `checks[].value` keeps the sign of the peak.
An absolute limit sets `min` to the negative limit and `max` to the positive
limit. Its margin is the limit minus the magnitude of the peak. Signed bounds
use `value - min` or `max - value`. A negative margin indicates a violation.

For a direct deck run, `-o all.json` includes the full `.tran` print grid.
Each transient table starts with `time_s` and uses the same signal selection as CSV.
Sweep coordinates stay in `runs[i].coordinates`.

### Command reports

`sim --dwr-audit` and `check --dwr` audit one voltage at the end of a transient.
In `summary`, add `eta_dwr` to `refined_goal` for the corrected estimate in volts.
The audit sums absolute step indicators so cancellation cannot pass the check.
It applies a roundoff floor to this estimate. Outside roundoff, the correction
must point toward `reference_goal` and leave a discrepancy no larger than the
estimate. `certified_bound` is the larger of that estimate and the absolute
difference between `reference_goal` and `refined_goal`. It must be within
`tolerance`. This checks time discretization under converged nonlinear solves.
It gives no rigorous bound on the true error.

`effectivity_index` divides the signed correction by `reference_goal - refined_goal`.
`bound_ratio` divides the bound by the absolute difference. Both are null when
the bound is at the roundoff floor. The finer forward replay uses
`reference_steps` additional steps outside `total_steps_all_rounds`. Exit 5
withholds the certificate.

A violated `.assert` fails its Monte Carlo trial. The trial stays in the
yield denominator, including on campaign resume. Both `study run` and
`study report` count assertion violations against joint yield. A `study mc`
point with specified limits and zero joint yield fails the campaign.
Any solver failure in `study mc` gives exit 4, even if other trials pass.
An invalid sampled device value or expression after nominal validation counts
as a failed trial. The campaign publishes reports for the requested runs,
including on resume. An unresolved measurement in ordinary `study mc` gives
exit 5 unless a higher-priority verdict applies. In both `study mc` and
`study run`, a missing diagnostic alone does not lower joint yield.

Use `-o results.json` for a named JSON report with the full result, including errors.

With `--json`, `wave find`, `wave zoom` and `wave four DECK` return
`runs[0].table`. An empty zoom window has zero samples and null bounds.
`wave four FILE.zwf` reports harmonics in `summary`. For `wave export --json`,
use `--out FILE` for the converted data. The report lists the file in `artifacts`.

With `op --info`, the stdout report lists the saved inspection JSON in
`artifacts`. The saved report excludes its own digest. For `sim`, each saved
checkpoint and each sweep point's flight record has its own artifact entry.

Use distinct paths when repeating `-o` or `--out`. Deck output formats
include RAW, CSV, ZWF, FST, VCD, NPY and JSON. Plain CSV stdout and file tables
retain all rows. Completed plots and committed samples from an interrupted
run can have `complete: false`. See [co-simulation checks](cosim-checks.md)
and [command-specific fields](schemas.md).

### Input documents

* A `check` manifest uses `schema_version: 2` for extended comparison and
  measurement rules. Each ordered case needs a unique `name` and a `netlist`.
  Resolve paths relative to the manifest. `check` rejects `schema_version: 1`
  manifests with exit code 3 and the message `migrate to schema_version 2`.
  The output report uses `zams.result/3`.
* Co-simulation accepts MAP v3 and v4 only. Set `schema_version` to integer
  `3` for nested ports and settings, or `4` for [snapshots and power domains](cosim-checks.md#map-v4).
  Earlier versions fail with `MAP-SCHEMA-V3`. The runner protocol has its own version.
* The [portable kit packer](../crates/zams-cli/pdk/stage.py) writes
  `zams.osdi-bundle/2`. The [installer](../crates/zams-cli/src/pdk_install.rs)
  accepts `zams.osdi-bundle/1` and `zams.osdi-bundle/2`. Both use a root
  `manifest.json` with `target` and `entries`, each with a name or relative
  path and a 64-digit hexadecimal `sha256`. Legacy host archives use a fixed
  engine set. Version 2 declares `engines` and supports both host libraries
  and [portable card kits](pdk.md#installed-models) (`target: any`).

## .zwf waveform format (XWF2)

Use `.zwf` for waveform recordings. All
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

## Independent analog islands

Give each island a deck path or a deck with its own extraction. Both paths
resolve relative to the connection map. This example applies extra wiring
only to the core.

```json
{
  "schema_version": 3,
  "structure": {"islands": {
    "core": {"deck": "core.sp", "parasitics": "core.spef"},
    "io": "io.sp"
  },
  "ports": {"d2a": [{"port": "enable", "node": "core.en"}],
            "a2d": [{"port": "ready", "node": "io.out"}]}}
}
```

All decks must have the same transient stop. An extracted net must bind in
its own deck. Use global `--parasitics` or `--dspf` only with one deck and no
extraction in the map. For DSPF device replacement across islands, put
`.dspf_include` in each affected deck. Include the same extraction files when
restoring a checkpoint.

In a `study run` co-simulation test, an unqualified `device` capture such as
`xdut.r1` uses the test’s `netlist`. Use `core.xdut.r1` to select the `core`
island explicitly. Include the island name when multiple islands use the
test’s netlist.

For `mc --analysis cosim`, the island name distinguishes local SPICE draws
and Spectre mismatch draws, even when two islands use the same deck.
Spectre process variation is shared across islands within each trial.
Keep the island names, seed and trial number unchanged to replay a draw.

The host distributes `--threads N` across independent islands first, then
assigns each solver an equal share of the remaining capacity. For example,
four islands at eight threads each get two solver workers. At one thread
the islands advance serially. The bridge always retires the earliest
unfinished island first and uses map name order to break ties. Digital
feedback can discard private steps without publishing their events.
Keep the same thread budget across save and restore.

A sustained exact recurrence of up to 16 exchanges can indicate feedback.
The host reports `COSIM-OSC` for repeated causal pad feedback. Ordinary
ports can also repeat under an external clock, so they produce one warning.
The recurrence history starts empty after restore.

On a delta limit, the generated SV and VPI harnesses report the last four
logic drive samples. The second diagnostic line lists up to 16 changing pins
in name order, their recent values and the time. `x_toggle` records a
transition to or from X, so a constant X does not count. Peers that send
only `UNSETTLED` supply no pin history. For feedback detected across
settled exchanges, `delta_iterations=0` means no delta limit was reached.

## RUNNER_V4 wire protocol

Celox and external `cmd` runners must answer `--protocol` with exactly
`ZAMS_COSIM_RUNNER_V4`, LF and exit status zero. The host invokes `--stdio`
with `--quantum-fs N` and ordered bindings. Keep logs on stderr and flush
each handshake line and data frame. All peers use the following canonical ASCII layout offer.

```text
ZAMS_COSIM_RUNNER_V4 07 1000 0 pad:I:R:64:0000000000000000 up,dn,g,j,c:O:N:320:3d719799812dea11
```

Separate fields with one space. The capability mask 07 includes four-state
logic (01), binary64 (02) and electrical contributions (04). A host with
multiple analog decks requests `--multi-island` from the external runner.
The corresponding offer uses `17` (0x07 plus 0x10). Add 0x20 for
observation and 0x40 for snapshot support. Reject all other bits.
The digest includes the exact mask. Next come
the decimal tick size in femtoseconds and split flag (0 or 1). Each input,
then each output, contributes `name:direction:kind:width:C` in binding order.
C is the fixed capacitance in farads as 16 lowercase binary64 hex digits,
zero for other ports. A group of carrier names uses commas.

With observation enabled, append one `#index:hexpath` field per UTF-8
path in zero-based order. The host checks the whole line and replies
with the lowercase SHA-256 hex digest of the offer excluding LF.
The runner verifies and echoes the digest.
The SV harness, `sv-cmd` DPI functions and the VPI shim prefix the echo with
`ZAMS_COSIM_RUNNER_V4 ` to separate it from DUT output. The VPI socket also
starts with the version on its own line. Each handshake message ends with LF.
Any disagreement aborts before Sense. Island scheduling keeps the sealed bridge image format unchanged.

Both peers must select the same transport for data after the handshake.
Use [binary batches](#binary-batches) or the default `--wire-format hex`.
Hex data lines start with `ZAMS_COSIM_RUNNER_V4 `, followed by two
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

With observation, the runner first sends `P`, a u32 count and entries of
u32 index, u8 status, L or R and u32 width. A failed resolution aborts
before Sense. Each Drive ends with `O`, u8 flags (bit zero for overflow),
u32 count and records of u64 absolute fs, u32 index and a typed value.
The first frame includes the baseline. Later frames cover the interval
after the previous tick through the current tick, ordered by time and index.

At a sealed tick, snapshot request `W` carries a u64 tick. Reply `w` and
restore request `X` carry the tick, u8 kind (1 native Celox, 2 journal replay),
32-byte engine identity, u32 part, u32 parts, u32 byte count, payload and
its SHA-256 digest. Restore reply `x` carries the tick and a u8 status.
The host checkpoint command continues to use its sealed journal.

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

### Binary batches

With `--wire-format binary-batch`, V4 stdio peers exchange raw bytes after
the ASCII handshake. Each [frame](../tools/zams-cosim-runner-core/src/wire_v4_batch.rs)
has a 10-byte header, a payload and a 4-byte checksum, with no trailing LF.
All multibyte fields, including the checksum, are **big-endian**.

| Byte offset | Size in bytes | Field |
| --- | --- | --- |
| 0 | 4 | ASCII magic `ZCV4` |
| 4 | 1 | Format version `0x01` |
| 5 | 1 | Frame kind |
| 6 | 4 | u32 payload length N in bytes, excluding header and checksum (maximum 33,554,421) |
| 10 | N | Payload for the specified kind |
| 10 + N | 4 | IEEE CRC-32 over the header and payload, stored as a u32 (reflected polynomial `0xedb88320`, initial value and final XOR `0xffffffff`) |

| Kind | Payload |
| --- | --- |
| `0x01` Sense, `0x02` Drive | One u64 tick followed by one value list |
| `0x03` Sense batch, `0x04` Drive batch | A u8 count (1–128), then one u64 tick and one value list per entry. Ticks must increase strictly. |
| `0x05` Checkpoint | Version byte `0x03`, u64 tick, Sense list, then Drive list |
| `0x80` Extension | One negotiated observation or snapshot frame in its original V4 bytes, including the tag |

Each list starts with a one-byte value count for 0–254 values. For 255 or
more, write `0xff` followed by the full unsigned 24-bit count. Use the same
`L`, `R` and `N` tags and value encodings as above. Each tick must also fit
the hex transport's size limit.

The CLI sends a one-tick Sense batch per grant. Reply with a one-tick Drive
batch for the same tick, or an observed Drive in an extension frame when
observation is enabled. The CLI validates the entire reply, including the
CRC-32, before granting the next tick.

### Paired RNM accuracy

The [paired-view gate](../crates/zams-cli/tests/suite_l13_v028_v034/v033_eenet_svrnm.rs)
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
  ignored. For `absdelay`, transient solves interpolate accepted samples.
  DC uses the steady-state value. AC and noise apply the exact `exp(-jωτ)`
  phase for each delay evaluated at the operating point. See [model limits](limits.md).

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
Run `zams pdk doctor --json` after installing. Use `zams pdk rollback`
to switch back to a previous installation. Digital tools, model cards and
native engines have their own availability requirements.
