# Veryl and Celox co-simulation

Zams v0.9.0 can run a digital controller in a separate process while the
analog solver advances the SPICE deck. Choose a runner for your RTL.

| Controller | Options for `zams cosim` | Executable |
| --- | --- | --- |
| Veryl | `--veryl controller.veryl` | [veryl-cosim](../tools/zams-cosim-veryl/README.md) |
| Veryl on Celox | `--veryl controller.veryl --digital-backend celox` | [celox-cosim](../tools/zams-cosim-celox/README.md) |
| SystemVerilog on Celox | `--sv controller.sv --digital-backend celox` | [celox-cosim](../tools/zams-cosim-celox/README.md) |

SystemVerilog defaults to Icarus. For Veryl, you can also pass a local
project directory or `Veryl.toml`. See the [controller limits](limits.md#external-digital-controllers)
before choosing a backend.

## Build from source

The release archives contain the CLI. Build the optional runners from the
source checkout. Each tool has its own Cargo workspace and lockfile. The
[runner core](../tools/zams-cosim-runner-core/README.md) builds automatically
as a dependency of either runner.

From the repository root on Linux, use rustup and a C toolchain. Fetch once
while online, then build offline. The commands below use a shared output
directory so Zams finds both runners beside its executable.

```sh
rustup toolchain install 1.100.0 1.100.1 --profile minimal
export CARGO_TARGET_DIR="$PWD/target"
cargo +1.100.0 fetch --locked
cargo +1.100.0 fetch --locked --manifest-path tools/zams-cosim-veryl/Cargo.toml
cargo +1.100.1 fetch --locked --manifest-path tools/zams-cosim-celox/Cargo.toml

cargo +1.100.0 build --offline --locked -p zams-cli --bin zams
cargo +1.100.0 build --offline --locked --manifest-path tools/zams-cosim-veryl/Cargo.toml
cargo +1.100.1 build --offline --locked --manifest-path tools/zams-cosim-celox/Cargo.toml
```

Celox pins Rust 1.100.1. When building from the repository root, specify
`+1.100.1` because rustup selects the toolchain before Cargo reads
`--manifest-path`. If you install the binaries separately, put the runners
on `PATH` or select one with `--digital-bin PATH`.

## Check a closed-loop SAR conversion

Install Icarus Verilog (`iverilog` and `vvp`) for the reference run. From
the same shell, enable both runners in the [SAR integration test](../crates/zams-cli/tests/cosim.rs).

```sh
ZAMS_REQUIRE_VERYL=1 ZAMS_REQUIRE_CELOX=1 \
  cargo +1.100.0 test --offline --locked -p zams-cli --test cosim \
  real_runner_sar_parity_and_cross_backend_restore -- --exact
```

The comparator feeds each decision back to the controller. The final
three-bit code must be `101`. In both event and sampled modes the test
compares event logs, XWF2 waveforms and checkpoints byte for byte. Each
controller also resumes the other controllers' checkpoints at 20 ps.

## Connect your own controller

```sh
target/debug/zams cosim --netlist plant.sp --top Controller \
  --veryl controller.veryl --connect pins.json \
  --wave-out plant.xwf2 --event-log plant.events
```

Bind each digital input, including clock and reset, to an analog node with
`a2d`. Use `d2a` for driven outputs. List bus nodes least significant bit
first. See the [pin map](../crates/zams-cli/examples/cosim.md#pin-map)
for examples and automatic direction inference.

For [checkpoint restore](../crates/zams-cli/examples/cosim.md#save-and-restore-a-co-sim-run),
keep the deck, map, view configuration, tick, mode and recording grid fixed.
With `--sync sv`, the new runner replays the saved exchanges. A drive
mismatch during replay stops the run with `COSIM-RESTORE-DIVERGED`.
