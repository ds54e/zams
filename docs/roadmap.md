# Zams roadmap

<a id="v0150-b01-profiler-decision"></a>

## Ongoing qualification

Check TRAL charge targets at source jumps and [OSDI startup](limits.md#transient-startup-and-thermal-limits) with node `.ic` and `uic`. Keep reproducers under `tests/user_issues/` and compare against independent references. Reserve about 30% of capacity for feedback and prioritize critical fixes.

Verify Xschem back-annotation, CACE checks and `.raw` and `.zwf` viewing from a clean install. Require live SKY130, GF180MCU and SG13G2 circuits to match references with zero skips.

## v0.18.0 Real-silicon parasitic extraction

Validate real parasitic extracts with 50,000–250,000 nodes. Limit memory
spent on rejected pivots and reduce full DC factorizations on `c6288`
from 98 to at most 20. Publish errors, runtime and peak RSS. Restore
OSDI 0.5 DC operating-point reuse and other fast paths only for models
proven pure.

Give `assemble_five` and compiled `PassiveSchur` independent one-day
trials. Set a 1.15–1.20× speedup threshold per target deck before each
trial and drop changes that miss it. Dormant-device folding remains
permanently retired.

## v0.19.0 Autonomous RF qualification

Require agreement between harmonic balance and shooting, independent
checks of real VCO frequency and phase noise, and LNA IIP3 results within
predefined tolerances.

**v0.19.1 Reset II** preserves public contracts and deterministic results
across the PEX and RF corpus.

## v0.20.0 PVT and Monte Carlo at scale

Require 0 ULP agreement between resumed and uninterrupted runs and
between cross-sweep reuse and cold solves. Verify identical seeded yield
and publish end-to-end measurements against the 20× speedup target.

## v0.21.0 Full-macro mixed-signal co-simulation and OSDI 0.5

Demonstrate cold and replay equivalence on a real mixed-signal macro.
Compare actual OpenVAF-generated OSDI 0.5 models with independent
references, including lifecycle behavior.

**v0.21.1 Reset III** audits compatibility and the full regression corpus.

## v1.0.0 Graduation criteria

January 2027 is the earliest possible release. All four conditions must
hold before graduation.

1. Three consecutive minor releases preserve compatibility across the CLI,
   exit codes, `zams.result/1`, `.zwf` and `RUNNER_V2`.
2. The full real-circuit corpus passes with zero skips.
3. There are zero open P0 or P1 bugs.
4. Independent external users have adopted Zams in their own workflows.

Internal Rust APIs, on-disk checkpoints and experimental RF features
can continue to evolve after v1.0.0.
