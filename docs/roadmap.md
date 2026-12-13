# Zams roadmap

## v0.3.0 release goals

| Priority | How to evaluate it |
| --- | --- |
| Preserve the v0.2.0 Quick Start | Replay the [compatibility fixtures](../crates/zams-cli/tests/compat_v020.rs) and verify the 16 decaying RC modes and SAR code `101`. |
| Make compact models reproducible | Build PSP103 and Berkeley BSIM4 from [pinned inputs](provenance.md). Check the local installation with `zams pdk doctor`. |
| Make accuracy claims traceable | Publish the circuit inventory, tolerances, skips, input hashes and host-dependent timings alongside [benchmark results](status.md). |
| Keep public checks independent of model downloads | Exercise the solver, Icarus bridge and FST replay on the [public runner](../.github/workflows/public-ci.yml). Run live model comparisons separately. |

The [changelog](../CHANGELOG.md) records shipped changes. These goals describe
the release under preparation. Use `zams --version` to identify a local build.

## Beyond v0.3.0

Candidate work includes covering more process corners and temperatures,
comparing more AC and noise results with independent references, and adding
replay cases for experimental co-simulation modes. A useful proposal names
a circuit, a reference and a measurable acceptance criterion. See
[limits](limits.md) and [contributing](../CONTRIBUTING.md).
