# MOS+RC stage profile and one-tone HB timing

> **Historical benchmark note:** This document records standalone development measurements taken during solver optimization. For the SHA-256-sealed open-PDK benchmark suite, see [`docs/status.md`](../../../docs/status.md).

The baseline ran on Linux with an i7-12700 with 20 logical CPUs, Rust 1.100.0, Cargo release profile and `RUSTFLAGS="-C debuginfo=0"`.

## MOS+RC transient

The input decks use [the RC mismatch fixture](../../zams-cli/tests/rc_mismatch_scaling.rs) with `Fixture::new` at 50,000, 100,000 and 200,000 MOS. Each inverter has two PSP103 instances with seeded threshold shifts, two gate resistors and four capacitors. Each fresh process ran to 160 ps and emitted 80 transient samples. From each fixture directory, the profiling command was

```sh
zams sim --netlist clock.sp --parasitics clock.dspf \
  --osdi "$ZAMS_OSDI_DIR/osdi/psp103.osdi" --tral off --profile --threads 20 \
  --probe 'v(clk),v(gate0),v(out0),v(out1)'
```

Times are exclusive wall seconds on the driving thread. Eval includes time waiting for parallel device work. Scatter measures scopes on the driving thread.

| Stage | 50k transient | 100k transient | 200k transient | 50k initialization | 100k initialization | 200k initialization |
|---|---:|---:|---:|---:|---:|---:|
| Eval | 9.6413 | 18.9620 | 38.4386 | 0.0804 | 0.1596 | 0.2931 |
| Scatter | 0.2896 | 0.5639 | 1.2091 | 0.0021 | 0.0045 | 0.0079 |
| Assembly | 1.3198 | 2.7453 | 6.0302 | 0.0139 | 0.0293 | 0.0541 |
| Factor | 0.0000 | 0.0000 | 0.0000 | 0.1980 | 0.3771 | 0.8574 |
| Refactor | 1.7491 | 3.9152 | 8.3091 | 0.0000 | 0.0000 | 0.0000 |
| Solve | 1.5037 | 2.9647 | 6.2570 | 0.0029 | 0.0058 | 0.0121 |
| Lte | 0.3098 | 0.6445 | 1.3358 | 0.0000 | 0.0000 | 0.0000 |
| Other | 1.4772 | 3.0264 | 6.6060 | 0.0118 | 0.0226 | 0.0418 |
| Wall | 16.2906 | 32.8219 | 68.1858 | 0.3090 | 0.5989 | 1.2665 |

Assembly plus Lte took 10.00%, 10.33%, 10.80% of transient wall time, respectively. Eval was the largest stage at each size. All three shares fell below the 15% selection threshold, so the implementation parallelizes device evaluation over the phase grid of one-tone harmonic balance (HB).

The accepted-state trajectory hashes in increasing size order were `bbf21cd423a6e446`, `6d8cef098d57c8d6`, `a96edfb9ee49cb0d`. The largest difference between the sum of stages and transient wall time was below 1 µs.

## One-tone HB

The [timing example](../examples/hb_timing.rs) uses the PSP103 common-source mixer at 16 MHz, K=31, with 128 collocation phases and 2,048 verification phases. Timing starts after deck and circuit construction. It includes bias, worker setup, continuation, line searches, transforms and final verification. Each worker owns its mutable circuit workspace. Frequency transforms and Jacobian averages consume samples in phase order. The scale calculation reads each sparse row in its original order for each harmonic.

To reproduce, copy the example into an unmodified baseline checkout and build it in both checkouts with the same release flags.

```sh
cargo build --offline --locked --release -p zams-solve --example hb_timing
"$CARGO_TARGET_DIR/release/examples/hb_timing" 20 > coefficients.bin
```

The example writes elapsed seconds to stderr. For each thread count, both binaries got one warmup. Five paired rounds alternated baseline-first and candidate-first. Each table entry is the mean solve time in milliseconds from ten fresh processes, run sequentially to reduce variability on these short solves. Speedup uses the ratio of the two column medians.

| Round | 1T HEAD | 1T candidate | 20T HEAD | 20T candidate |
|---|---:|---:|---:|---:|
| 1 | 31.221 | 29.514 | 34.739 | 18.041 |
| 2 | 31.171 | 28.681 | 34.433 | 17.878 |
| 3 | 31.196 | 28.484 | 34.317 | 18.307 |
| 4 | 30.883 | 28.701 | 35.718 | 17.735 |
| 5 | 31.152 | 28.478 | 34.342 | 18.802 |
| Median | 31.171 | 28.681 | 34.433 | 18.041 |

The candidate was 1.087× faster at 1T and 1.909× faster at 20T. Every run produced the same 5,120 bytes as the baseline at 1T, including the signed-zero bits. The 640 f64 components cover every unknown at all 32 retained harmonics. The SHA-256 of the common byte stream was `b819b1b42685cc3b829401967bdc996265c7197fb76ca50de2e76bfe4ea9eca6`.
