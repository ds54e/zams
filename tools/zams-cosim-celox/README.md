# Celox co-simulation runner

`celox-cosim` runs zero-delay SystemVerilog and Veryl controllers with the
Celox 0.17.0 native JIT or interpreter. The default, `--engine auto`, tries
native execution on supported targets and reports a build failure on stderr
before retrying with the interpreter. See the
[engine options](../../docs/cosim.md#choose-an-execution-engine) for target
support and `--engine interp|jit|auto`. This directory is an independent Rust workspace.
Run the following commands here so rustup selects the pinned toolchain.

```sh
cargo build --offline --locked
cargo test --offline --locked
cargo run --offline --locked -- --protocol
cargo run --offline --locked -- --emit-ports --lang sv --top Sar tests/hdl/sar.sv
cargo run --offline --locked -- --emit-ports --lang mixed --top VerylTop \
  --sv-source tests/hdl/child.sv tests/hdl/mixed.veryl
printf 'step\nstep rst_n=1 clk=1\nsave_state\n' |
  cargo run --offline --locked -- --protocol-version 1 --stdio --lang veryl -s Sar tests/hdl/sar.veryl
```

From the repository root, select Rust 1.100.1 explicitly. Rustup chooses
the toolchain before Cargo reads the manifest path.

```sh
RUSTUP_TOOLCHAIN=1.100.1 cargo test --manifest-path tools/zams-cosim-celox/Cargo.toml --offline --locked
```

Use `zams cosim --digital-backend celox --digital-bin PATH` with the built
`celox-cosim` executable. Pass source files in compilation order. A single
Veryl project directory or `Veryl.toml` loads local `.veryl` files from
`[build] sources` (the project root by default). A nonempty `source` takes
precedence. Files are sorted by path and deduplicated, skipping symlinks,
hidden directories and nested projects. Projects declaring dependencies
are rejected.

For SV and mixed designs, pass `-I DIR` or `--include-dir DIR` and
`-D NAME[=VALUE]` or `--define NAME[=VALUE]` as needed. A bare definition
expands to `1`. An ordered `-f FILE` may supply SV sources, `+incdir+` and
`+define+`. The runner reads each distinct SV source path once per compilation
unit, in order of first appearance. It expands each `` `include `` at its point
of use. See [SV preprocessing](../../docs/cosim.md#preprocess-systemverilog-with-celox)
for search order and checkpoint identity.

For a [mixed hierarchy](../../docs/cosim.md#combine-spice-veryl-and-systemverilog),
pass each SV file with `--sv-source` and the Veryl files or project as
positional arguments. Either language can define the top.

## Default V2 transport

`--protocol` and `--protocol-v2` print `ZAMS_COSIM_RUNNER_V2`.
The typed stream starts by default for SV, Veryl and mixed designs.
`--v2` and `--protocol-version 2` remain available for explicit selection.

```sh
cargo run --offline --locked -- -s Boundary tests/hdl/boundary.sv \
  --a2d data:8 --a2d sample:real --a2d g_in,i_in:norton_net \
  --d2a mirror:8 --d2a copy_sample:real --d2a g_out,i_out:norton_net
```

Connect with runner-core's [`BridgeV2::connect`](../zams-cosim-runner-core/src/bridge.rs).
The runner offers `four_state`, `real_ports` and `norton_net` (flags `0x07`).
Request the features you use. A Norton pair requires only `norton_net`.
V2 checkpoints are unavailable. The host sends one
[`FrameV2::Sense`](../zams-cosim-runner-core/src/wire_v2.rs) per delivery,
with strictly increasing ticks. The runner settles, commits coincident edges
and settles again, then replies with one `Drive` at the same tick. Close stdin
between frames to finish. The host schedules all deliveries, including when
passing `--stdio` or `--event`. V1 OPEN, ACK and journal commands do not apply.

Without bindings, each direction uses declaration order. SV `real` ports
default to `Real` and packed ports to `Logic`. To override a direction, repeat
`--a2d` for every input or `--d2a` for the desired outputs in wire order.
Use each physical pin at most once.

| Binding | One V2 value |
| --- | --- |
| `PORT:WIDTH` | Packed logic with matching width, including multiword vectors. Celox uses the wire's aval and bval polarity for both frontends. Only four-state data inputs accept X/Z. Clock and reset triggers must be known. |
| `PORT:real` | One finite binary64 value. Use this binding for Veryl `f64` (Celox reports the type as `Other`) or a packed 64-bit carrier. |
| `G,I:norton_net` | One pair of binary64 ports in conductance (S), injected current (A) order. Conductance must be nonnegative. This transports a Norton contribution through two unidirectional ports. Celox does not resolve SV inout nettypes. |

Binary64 transfer preserves all finite bit patterns, including subnormals and
signed zeros. The runner rejects masked binary64 outputs, unnegotiated values
and malformed frames before sending a drive.

## V1 compatibility

Select `--protocol-version 1` for standalone commands and the V1 event
stream. `--protocol-version 1 --protocol` prints `ZAMS_COSIM_RUNNER_V1`.

The [runner core](../zams-cosim-runner-core/README.md) defines the event
bridge, split samples and standalone command format. Bind packed digital
inputs and outputs of 1–64 bits. Use scalar top-level triggers. Celox also
supports [derived clocks](../../docs/cosim.md#derived-clocks-and-restore)
reachable from those triggers. A data-only change to an internal clock
aborts the session before DRIVE. Each delivery settles input
levels, applies coincident Celox edges together, then settles the outputs.
An asserted asynchronous reset fires on the first delivery even if the clock
stays low.
Initialize or reset state before sampling. Any X or Z bit in a sampled
output terminates the session, including a pre-delivery sample with `--split`.
An HDL `$finish` or `$stop` event aborts the session before the next DRIVE.

Standalone restore recompiles a fresh instance and replays the input levels,
checking every recorded DRIVE. The checkpoint identifies the backend,
ordered source contents, optional manifest, language, top and port layout.
Use deterministic RTL with all inputs supplied through the ports.
