# HELIX uncached updates on the 50k PSP103 fixture

> **Historical benchmark note:** This document records standalone development measurements taken during solver optimization. For the SHA-256-sealed open-PDK benchmark suite, see [`docs/status.md`](../../../docs/status.md).

The baseline used a release build with 20 workers. The fixture is the 50,000-MOS deck and DSPF from `rc_mismatch_scaling::rc_mismatch_50k`. The run used the following command in the fixture directory.

```sh
zams sim --netlist clock.sp --parasitics clock.dspf \
  --osdi "$ZAMS_OSDI_DIR/osdi/psp103.osdi" --tral off --profile \
  --threads 20 --probe 'v(clk),v(gate0),v(out0),v(out1)'
```

Temporary instrumentation in `Panel::numeric` counted each recomputed column with `c.scatter == NONE` after the dirty skip and timed its predecessor loop. Counts and nanoseconds were summed across workers. Per-call snapshots in `HelixLu::numeric` isolated transient refactors from factorization and initialization.

| Transient measurement | Result |
| --- | ---: |
| Refactor calls | 313 |
| Columns recomputed | 59,024,737 |
| Recomputed NONE columns | 0 |
| Time in NONE predecessor loops | 0 ns |
| Refactor stage wall time | 1.721475955 s |
| NONE share of Refactor | 0% |
| Trajectory hash (80 output rows) | `bbf21cd423a6e446` |

Every refactor used the static HELIX factors. With zero entries into the uncached path, its wall-time contribution was exactly zero even with concurrent workers. This is below the 20% threshold for the slot map and index packing. The five-pair 200k timing remains deferred.
