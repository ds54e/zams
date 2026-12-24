# Veryl co-simulation runner

This independent workspace builds `veryl-cosim`, the executable that
`zams cosim --veryl` looks for. Run these commands from this directory
with the locked dependencies cached locally.

```sh
cargo build --offline --locked
cargo test --offline --locked
runner="${CARGO_TARGET_DIR:-target}/debug/veryl-cosim"
"$runner" --protocol
"$runner" --lang veryl --emit-ports --top Sar3 tests/rtl/sar.veryl
printf 'step\nstep rst_n=1 osc=1\nsave_state\nquit\n' |
  "$runner" --standalone -s PllDivider tests/rtl/divider.veryl
```

Pass the executable to Zams with `--digital-bin` if it is outside the
executable search path. The [runner core](../zams-cosim-runner-core/README.md)
defines the V4 stream.

Use [V4 transport](../../docs/cosim.md#runner-protocol-and-backend-parity) for four-state ports, real values and Norton pairs. Wide logic vectors preserve both planes across word boundaries.
For target support see [execution engines](../../docs/cosim.md#choose-an-execution-engine).

Scalar clocks and asynchronous resets use four-state edge detection. Two-state inputs require known values.
