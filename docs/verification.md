# Verification

Compare solver traces to check reproducibility on the same platform.
For release artifacts, check [Linux compatibility](#linux-release-verification)
and [OSDI archive signatures](#verify-the-result).

## Numerical flight recorder

Pass `--flight-record FILE` to any `zams sim` invocation to write a binary
trace of every accepted integration step. Each 48-byte record contains the
time, step size, method tag, rejected trial count, Newton iteration count of
the final stage, worst residual row and magnitude, local truncation error
estimate and a state hash. The residual is the largest defect of the final
stage equation at the accepted solution, in amperes on a node and volts on a
branch current row.

A sweep writes one trace per point and inserts the point index before the
extension: `run.zfr` becomes `run.p0.zfr`, `run.p1.zfr` and so on. A run
resumed from a checkpoint or the incremental cache records only the steps it
computes. If the file cannot be written during a run, Zams prints a warning,
stops recording and completes the simulation unchanged. The JSON report
marks that trace with `"complete":false` and includes a
`FLIGHT_RECORD_INCOMPLETE` warning with the affected path.

Compare two recordings with `scripts/flight_diff.py`:

```sh
python3 scripts/flight_diff.py baseline.zfr candidate.zfr
```

Exit 0 means the two runs are bit-identical. Exit 1 prints the first
divergent record, or the number of matching steps if one trace just ends
earlier. Exit 2 means a usage error or an unreadable, empty, truncated or
corrupt trace. Use this to confirm that refactors, compiler upgrades and
platform changes preserve the integration trajectory. Run
`python3 scripts/flight_diff.py --self-test` to check the tool itself.

## Deterministic math

The solver uses the binary64 kernels in `zams-detmath` for native device
equations and adaptive step control. Rounding can affect the next step
size, so compare worker counts with the same build and circuit before
comparing recordings from different releases.

On Linux with glibc, set `ZAMS_OSDI_DIR` to an absolute bundle path containing
`osdi/psp103.osdi` and `osdi/bsim4_ecl.osdi`. In `crates/zams-detmath`, run
`ZAMS_AUDIT_PRELOAD=1 sh tests/preload.sh` to enable the strict
[preload test](../crates/zams-detmath/tests/preload.sh). It checks PSP103 bindings and compares
the math imports of each model with the symbols exported by the preload
library. The Linux CLI removes `LD_PRELOAD` from the environment of child
tools, including the Verilog-A compiler.

## Offline cold-start replay

Run the [sandbox harness](../scripts/check_cold_start_sandbox.py) from a
checkout matching the release. Supply the full Git commit and the SHA-256
of the executable from a trusted clean build.

```sh
python3 scripts/check_cold_start_sandbox.py ./zams --expected-sha "$COMMIT" \
  --expected-binary-sha256 "$BINARY_SHA256" --receipt replay.json
```

The default Linux mode uses bubblewrap to block network access and hide
the checkout. It starts with an empty home, checks the shipped help and
build identity, and compares circuit results against analytic references
and across worker counts. On hosts without namespaces, use
`check_cold_start_sandbox.py --isolation env` with the same arguments.
This mode leaves network and host file access available and records
that limitation in the receipt.

## Solver policy constants

The `zams-solve` crate centralizes convergence thresholds in
`src/policy.rs`. Each constant carries a prefixed name that identifies its
subsystem (HB, LU, LDL, partition, linear). Changing a value is a
deliberate numerical decision and shows up clearly in diffs.

## Exit codes

| Code | Name | Meaning |
| --- | --- | --- |
| 0 | `Ok` | Run completed and every check passed |
| 1 | `Fail` | A check or comparison failed |
| 2 | `Usage` | Invalid command line |
| 3 | `Input` | Bad netlist, options or file |
| 4 | `Exec` | Solver, runtime or internal error |
| 5 | `Inconclusive` | A check could not reach a verdict |
| 6 | `Output` | Output write or format error |

The `Exit::code()` method in `zams-cli` maps each variant to its
`ExitCode`, keeping the mapping in one place.

## Static checks

Run `./scripts/check_docs.sh` with Bash, Git and Python 3.9 or newer.
It checks the guide index, local links and fragments, sealed report hashes,
CLI flags and modes, schema identifiers, dependency versions and benchmark
tables. The changelog, release notes and sealed reports may mention retired
schemas, map versions and options. Their links and fragments are still checked.

Stage new pages before checking. Keep `docs/README.md` within 80 lines and 8,192
bytes. Keep each active guide at or below 28 KiB. The check fails above
32 KiB. Sealed reports, generated files and changelogs are exempt from the
guide limit. The [benchmark archive](benchmarks-history.md) retains its
64 KiB limit.

Set `ZAMS_BIN` to the matching release executable to compare every section
of the [help transcript](cli-help.txt) and run the documented examples.
The transcript is exempt from the prose limits. See the [contribution
guide](../CONTRIBUTING.md#run-a-focused-check) for the development commands.

## Linux release verification

The [tag workflow](../.github/workflows/release.yml) builds on native x86_64
and AArch64 runners. The [Linux build script](../scripts/build_linux_release.sh)
runs inside the matching AlmaLinux 8 manylinux_2_28 container. It uses GNU
Rust 1.100.0 for the CLI, Veryl and Xezim and 1.100.1 for Celox.

The [ELF check](../scripts/check_glibc_max.py) reads GNU `readelf` output
without executing the files. Pass every binary and shared object explicitly.
Executables need the architecture's glibc interpreter and versioned libc.
An OpenVAF shared object can resolve symbols from its host without any version
requirements. Both kinds must be dynamic and require at most GLIBC_2.28.

```sh
scripts/check_glibc_max.py target/release/zams staged/*.osdi
python3 -m unittest scripts/tests/test_check_glibc_max.py scripts/tests/test_sign_osdi_manifest.py
```

Publication requires the archived CLI to report the release version, run
the demo and load an OSDI resistor with `pdk inspect` on Ubuntu 22.04,
Debian 12 and AlmaLinux 8 and 9 for each architecture. Only the smoke jobs receive
the separately built test library.

### Build OSDI review archives

[OSDI packaging](../.github/workflows/osdi-archive.yml) takes a trusted
same-repository run ID and the checkout version prefixed with `v`.
Supply one `osdi-inputs-TARGET` artifact for each [target](pdk.md).
Each needs the pinned ngspice-47 tarball, PSP103 tree, reviewed BSIM3v3
source with includes, native OpenVAF-R, LICENSE and NOTICE. The workflow
supplies the ABI header. See [input paths](../scripts/osdi_release.py).
For [OpenVAF v24.0.2mob](https://github.com/OpenVAF/OpenVAF-Reloaded/releases/tag/v24.0.2mob)
keep the macOS ARM64 `bin/` and `lib/` layout. Place the Windows UCRT
executable and its DLLs together under `bin/`. The Linux ARM64 compiler,
BSIM3v3 tree, LICENSE and NOTICE still need approved pins.

Release preparation is incomplete. Review source revisions, model terms
and redistribution rights. Compare `python3 scripts/osdi_release.py review
inputs TARGET` with independently obtained hashes and add approved values
to [the release pins](../scripts/osdi-release-inputs.sha256). Builders reject any
unlisted file. Two fresh machines compile each target. A separate job
compares normalized libraries and notices byte for byte by SHA-256 before
packaging. Review artifacts end in `-unsigned`.

### Verify the result

The checked-in [fingerprint](../scripts/osdi-release.fingerprint) and
[public keyring](../scripts/osdi-release.gpg.hex) are verification fixtures.
No prebuilt OSDI bundles accompany this release. The archive workflow
produces unsigned review artifacts only. Before distributing signed models,
replace the fixture pins with the approved fingerprint and public keyring,
update the signature fixtures and rebuild the CLI.

CLI and runner checksums are unsigned for this release. Once
`keys/zams-release.asc` is tracked, publication requires a matching
`RELEASE_GPG_FINGERPRINT` and `RELEASE_GPG_PRIVATE_KEY`, plus
`RELEASE_GPG_PASSPHRASE` for an encrypted key.
