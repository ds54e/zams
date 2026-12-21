# Veryl and Celox co-simulation

Zams v0.10.0 can run a digital controller in a separate process while the
analog solver advances the SPICE deck. Choose a runner for your RTL.

| Controller | Options for `zams cosim` | Executable |
| --- | --- | --- |
| Veryl | `--veryl controller.veryl` | [veryl-cosim](../tools/zams-cosim-veryl/README.md) |
| Veryl on Celox | `--veryl controller.veryl --digital-backend celox` | [celox-cosim](../tools/zams-cosim-celox/README.md) |
| SystemVerilog on Celox | `--sv controller.sv --digital-backend celox` | [celox-cosim](../tools/zams-cosim-celox/README.md) |
| SystemVerilog on Verilator | `--sv controller.sv --digital-backend verilator` | `verilator` |
| Veryl and SystemVerilog | `--veryl core.veryl --sv wrapper.sv` | [celox-cosim](../tools/zams-cosim-celox/README.md) |

SystemVerilog defaults to Icarus. For Veryl, you can also pass a local
project directory or `Veryl.toml`. See the [controller limits](limits.md#external-digital-controllers)
before choosing a backend.

`--digital-backend verilator` is an alias for `--sv-backend verilator`.
Both build the same [native DPI peer](../crates/zams-cli/examples/cosim.md#sv-tops-and-verilator-dpi)
with Verilator, Make and a C++ compiler. Use `--sv` or `-f` with the default
`--sync sv`. The alias rejects `--veryl` and `--sync vpi`. To select a
compiler, pair the new spelling with `--digital-bin PATH`.

## SystemVerilog electrical nets with Xezim

With `--digital-backend xezim`, native `io_udn` ports support struct-valued
`?:` drivers starting in Xezim 0.11.8. The CLI checks the selected binary
with `-V`. Older or unrecognized versions and portable lowering
(`"portable_udn": true` or Icarus) report `COSIM-UDN-TERNARY`. Pass the
enable to `ee_thv` or `ee_isrc` directly for compatibility. See the
[EEnet examples](../crates/zams-cli/examples/cosim.md#scalar-eenet-drivers).

Xezim 0.11.8 still has two limitations. VPI can leave native UDNs at
zero, so `--sync auto` uses SV for these ports unless the tick is 1 fs.
Unpacked EEnet inout arrays can return NaNs in the child module, so
Zams resolves them locally and passes in the host voltage bits.

## Choose an execution engine

Use `--digital-engine interp|jit|auto` with Veryl, Celox or a compatible
`cmd` wrapper. Veryl and Celox default to `--engine auto`. Zams forwards
`--engine E` only when you specify `--digital-engine E`, including during
port discovery. Icarus, Xezim and Verilator reject the option.

| Runner | Linux x86_64 | Linux aarch64 | Windows x86_64 |
| --- | --- | --- | --- |
| Celox | Native JIT | Native JIT | Native JIT |
| Veryl | JIT | Interpreter only | JIT |

`interp` forces interpretation. `jit` requires compilation and fails if
unavailable. `auto` selects JIT on the supported targets above and
interpretation elsewhere.
If Celox cannot build the native simulator in `auto` mode, it reports the
error on stderr and retries with the interpreter. You can switch engines
when restoring a checkpoint. The design identity, wire format and replay
checks stay the same.

## Combine SPICE, Veryl and SystemVerilog

Use `--veryl` with `--sv`, `-f` or both. Zams selects Celox automatically and
elaborates one digital hierarchy. The top can be in either language. For
example, an SV wrapper can instantiate a Veryl core and connect its outputs
to the SPICE deck through the pin map.

```sh
zams cosim --netlist plant.sp --top Controller --connect pins.json \
  --veryl core.veryl --sv wrapper.sv --digital-engine auto

zams mc --analysis cosim --runs 10 --netlist plant.sp --top Controller \
  --connect pins.json --veryl core.veryl -f rtl.f --probe 'v(out)'
```

In a Veryl top, instantiate an SV module with `inst child: $sv::Child(...);`.
In an SV top, use the bare module name for a loose `.veryl` file. For a
Veryl project, use its emitted module name, usually `project_Module`.
Celox honors the manifest's prefix settings and rejects external dependencies.
Only top-level ports appear in the inferred pin map.

Both commands accept `-f` for SV-only and mixed designs. Paths are relative
to the filelist that contains them. Zams expands nested lists in place,
then appends the explicit `--sv` file. For a custom mixed runner use
`--digital-backend cmd --digital-bin PATH` with a source-only filelist. It
receives `--lang mixed`, one `--sv-source PATH` per SV file, then the Veryl
path. Mixed mode rejects legacy runner flags such as `--veryl-runner`.

## Preprocess SystemVerilog with Celox

For SV-only and mixed designs, Celox expands the SV files as one ordered
compilation unit. A `` `define `` in a header or an earlier source remains
visible to later files until it is undefined. The same options apply during
port discovery and simulation.

```sh
zams cosim --netlist plant.sp --top Controller --connect pins.json \
  --digital-backend celox -f rtl.f -I shared -D WIDTH=8 --define ENABLE
```

Both `zams cosim` and `celox-cosim` accept repeated `-I DIR` (`--include-dir`)
and `-D NAME[=VALUE]` (`--define`). A bare name expands to `1`. For example,
`rtl.f` can contain the following lines.

```text
+incdir+inc+vendor/include
+define+SYNTHESIS+DEPTH=16
types.sv
controller.sv
```

Celox searches beside the including file first, then in filelist directories
and finally in command-line directories, in order. Filelist definitions
precede direct definitions. For `zams mc --analysis cosim`, put these
options in the filelist. Veryl-only designs reject SV options.

The standalone runner binds the expanded SV, observed header contents,
ordered definitions and include paths to the checkpoint. Paths can affect
`` `__FILE__ `` and line directives. Keep them stable when restoring a
preprocessed design. Designs without directives, macro uses or preprocessing
options retain their original checkpoint identities.

## Derived clocks and restore

Celox delivers coincident top-level edges together. It can also run internal
clocks that its event plans derive from these edges, such as a register
divider. Drive asynchronous resets through scalar top-level inputs. An
internal clock outside those plans fails at load time. If changing data
alone moves a derived clock, the runner stops before the next DRIVE. For
example, change the enable of `clk & enable` while `clk` is low. Changing
it while `clk` is high can produce an edge that a data write cannot deliver.

To exercise a Veryl top, SV middle and Veryl leaf from the repository root,
run the following with `celox-cosim` on your path.

```sh
cd tools/zams-cosim-celox/tests/hdl
printf 'step\nstep tick=1 clear_n=1\nsave_state\n' | \
  celox-cosim --lang mixed -s Outer -f hierarchy.f -D INVERT=0 \
  hierarchy.veryl pll/rtl/divider.veryl
```

Send `restore_state HEX` with the returned image to a fresh invocation
using the same design. Replay restores the divider phase and held clock
level. The next rising edge toggles `divided`.

## Install prebuilt companion runners

Choose the CLI and companion archive for the same tag and platform from
[Zams releases](https://github.com/ds54e/zams/releases). Replace `$tag`
with the full tag, including the leading `v`.

| Platform | Companion archive |
| --- | --- |
| Linux x86_64 | `zams-cosim-runners-$tag-linux-x86_64.tar.gz` |
| Linux aarch64 | `zams-cosim-runners-$tag-linux-aarch64.tar.gz` |
| Windows x86_64 | `zams-cosim-runners-$tag-windows-x86_64.zip` |

Verify both downloads against the release's `SHA256SUMS` before extracting
them. Place `zams-veryl-cosim` and `zams-celox-cosim` beside `zams` (all
three have the `.exe` suffix on Windows). Zams discovers them there
automatically. The companion archive includes licenses and third-party
notices. Install external simulators such as Verilator separately.

In GitHub Actions, opt in to install both runners with the CLI.

```yaml
- uses: ds54e/zams/.github/actions/setup-zams@v0.10.0
  with:
    version: v0.10.0
    cosim-runners: 'true'
```

The action defaults to `cosim-runners: 'false'` for CLI-only installs.
With the option enabled, it checks both SHA-256 digests, extracts the
executables and checks each runner's `--protocol` before updating `PATH`.
The optional `sha256` input pins the CLI archive. If a tag has no companion
archive, leave the option off and build the runners from source.

The [release workflow](../.github/workflows/release.yml) builds Veryl with
Rust 1.100.0 and Celox with Rust 1.100.1. Release maintainers can set the
repository variable `RELEASE_COSIM_RUNNERS` to `false` for a CLI-only release.

## Build from source

Each tool has its own Cargo workspace and lockfile. The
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

## Compare event-loop throughput

On Linux or Windows x86_64, run both benchmarks from the repository root
after fetching the dependencies. Each runner drives the same Veryl counter
under `interp` and `jit`. Set `ZAMS_COSIM_BENCH_N` to change the default
20,000 deliveries per engine.

```sh
(cd tools/zams-cosim-veryl && cargo +1.100.0 test --offline --locked --test runner bench_event_loop -- --ignored --nocapture)
(cd tools/zams-cosim-celox && cargo +1.100.1 test --offline --locked --test engine bench_event_loop -- --ignored --nocapture)
```

Timing starts at the first OPEN and includes the pipe round trips through
the final ACK. Compare `per_s` across the four `ZAMS_COSIM_BENCH` lines
for the same delivery count and build profile. All four `fnv` values should
match because they cover the exact OPEN and DRIVE bytes.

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
