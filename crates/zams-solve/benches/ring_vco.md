# Open-PDK transient throughput

> **Historical benchmark note:** This document records standalone development measurements taken during solver optimization. For the SHA-256-sealed open-PDK benchmark suite, see [`docs/status.md`](../../../docs/status.md).

Use two offline release builds of `zams`, with the same OSDI library and model cards.
The benchmark checks the accepted-state hash, step count and round-trippable CSV
for both binaries at 1 and 20 threads. It then times alternating unprofiled
one-thread pairs, including deck loading and output. Run on an idle host because
the timing comparison is sensitive to contention.

From the repository root, set `BEFORE` and `AFTER` to the absolute binary paths
and `ZAMS_OSDI_DIR` to the offline bundle. The following Bash commands generate
the SKY130 TT case from the corpus template.

```bash
root=$PWD
cd "$(mktemp -d)"
export ZAMS_CACHE_DIR="$PWD/cache" OMP_NUM_THREADS=1 LC_ALL=C
"$AFTER" pdk install sky130 --from "$ZAMS_OSDI_DIR"
read -r engine cards < cache/pdk/sky130
model="cache/pdk/$engine/bsim4_ecl.osdi"
cat > dut.sp <<DECK
SKY130 ring_vco
.lib cache/pdk/$cards/models/sky130.lib.spice tt
.options scale=1u
.options temp=27 tnom=27 method=trap reltol=1e-6 abstol=1e-14 vntol=1e-9
Vdd dd 0 1.8
DECK
sed -n '/^\* ring ring_vco$/,$ {
  /^\* ring ring_vco$/d
  /^$/q
  s/@N@/sky130_fd_pr__nfet_01v8 l=0.15 w=1 as=0.3 ad=0.3 ps=2.6 pd=2.6/
  s/@P@/sky130_fd_pr__pfet_01v8 l=0.15 w=3 as=0.9 ad=0.9 ps=6.6 pd=6.6/
  p
}' "$root/crates/zams-cli/tests/silicon_corpus/foundry.sp.in" >> dut.sp
printf 'Cload out 0 20f\n.tran 5p 1n 0 0.1p\n.end\n' >> dut.sp
taskset -c 2 python3 "$root/crates/zams-solve/benches/ring_vco.py" \
    "$BEFORE" "$AFTER" dut.sp "$model" --pairs 11
"$AFTER" __bench-vacask dut.sp "$model" > dut.sim
taskset -c 2 vacask -n 1 -b 1 -se -sp dut.sim
```

## Measurements

On an i7-12700 with Rust 1.100.0, 11 pairs against `development build between v0.4.1 and v0.4.2` took
241.190 ms before and 211.835 ms after at the median, or 41,519 and 47,273
accepted steps/s. Both runs accepted 10,014 steps, rejected none, and produced
trajectory hash `6fc915440ad5a92e`. Peak errors at the 200 output times
were 13.275 µV against ngspice-47 KLU and 26.313 µV against VACASK 0.3.4.

In a separate 21-round comparison with rotating process order on CPU 2,
medians were 250.526 ms before, 213.162 ms after and 223.036 ms for VACASK.
The candidate beat VACASK in 14 rounds. The median within-round ratio of
VACASK time to candidate time was 1.012×. The separate medians exaggerate
this small lead because host speed changed during the run.

Nine additional alternating pairs used `--profile` to isolate the transient.
Each column gives independent stage medians in milliseconds. Both builds
performed 10,583 Newton iterations, 10,120 unlimited residual passes, 9,195
chord solves, 75 sparse factors and 10,508 refactors.

| Stage | Before | After |
| --- | ---: | ---: |
| OSDI evaluation | 121.133 | 119.039 |
| Scatter | 11.521 | 9.705 |
| Assembly | 4.830 | 3.934 |
| Factor | 0.117 | 0.074 |
| Refactor | 15.607 | 10.603 |
| Solve and residual checks | 41.225 | 24.007 |
| LTE | 11.309 | 11.396 |
| Other | 31.057 | 28.372 |
| **Transient wall time** | **237.181** | **206.600** |

The compact schedule covers up to 64 unknowns when scales are normal and
the cached elimination products fit within four times the input nonzero
count. Other matrices use the original panel schedule. Both paths keep
the same pivot guards and numerical fallback. Only the matrix warning
survives a change of RHS. Every correction gets a fresh residual check.
