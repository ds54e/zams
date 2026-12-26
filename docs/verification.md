# Verification

Zams ships a deterministic solver: identical inputs on the same platform
produce identical outputs, bit for bit. This page summarizes the checks
that guard that property across releases.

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
stops recording and completes the simulation unchanged.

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

Run `./scripts/check_docs.sh` with Bash, Python 3 and Git to verify links,
anchors, sealed document hashes and CLI help consistency. Set `ZAMS_BIN`
to the matching release executable to compare the complete help transcript
and run the examples.
