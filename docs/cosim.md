# Mixed-signal co-simulation

## 60-second quickstart

Use `zams cosim` to connect a SystemVerilog driver to three SPICE loads.
On Linux, put bundled `zams-xezim` from the
[companion archive](#install-prebuilt-companion-runners) beside `zams`.
Icarus Verilog (`iverilog` and `vvp` on `PATH`) also runs this example.

> On Windows, **WSL2 Ubuntu 24.04** is recommended for Xschem + bundled `zams-xezim` (matching open-PDK workshops and `IIC-OSIC-TOOLS`).<br>
> Native Windows runs `zams.exe` + `zams-celox-cosim.exe` + user-installed Icarus Verilog (optional).

For this SystemVerilog example on native Windows, install Icarus.
Paste the block into a POSIX shell in an empty directory. It needs no PDK.

```sh
cat > load.sp <<'SPICE'
Pad loads
Vdd vdd 0 1.2
R1 vdd p 1k
R2 vdd q 1k
R3 pad 0 1k
.tran 1p 10p
.end
SPICE

cat > dut.sv <<'SV'
`timescale 1ps/1fs
import zams_norton_pkg::*;
module dut(output wire p, q, inout norton_net pad);
  assign p = 1'bz;
  assign q = 1'bz;
  assign pad = norton_thv(1, 1.2, 200.0);
endmodule
SV

cat > pins.json <<'JSON'
{
  "schema_version": 2,
  "auto_connect": true,
  "domains": {"io": {"vdd": "vdd", "r_off": 1000}},
  "d2a": [{"port": "p", "node": "p", "rz": "inf"}],
  "io_udn": [{"port": "pad", "node": "pad"}]
}
JSON

zams cosim load.sp dut.sv --top dut --connect pins.json \
  --probe 'v(p),v(q),v(pad)' --no-wave
```

Check the last three lines of output.

| Probe | Expected voltage | Why |
| --- | ---: | --- |
| `v(p)` | 1.2 V | `"rz": "inf"` opens the logic driver in state Z. Only the pull-up remains. |
| `v(q)` | 0.6 V | The domain's 1 kΩ `r_off` forms a divider with the 1 kΩ pull-up. |
| `v(pad)` | 1.0 V | The enabled `norton_net` driver supplies 1.2 V through 200 Ω to a 1 kΩ load. |

In a version 2 map, use a positive finite `r_off` in ohms for the domain
and override `rz` on pins that must float. For a Norton driver, set the
first argument of `norton_thv` to zero to release it. Remove `--no-wave`
to record waveforms and the event log.

### Optional auto-connect

Pass the map with `--connect pins.json`. With `"auto_connect": true`,
individual bindings are optional for matching names in a single deck.
Explicit bindings take priority. Here Zams connects `q` automatically and
uses the explicit bindings for `p` and `pad`. Preview the connections
without running a simulation.

```sh
zams cosim load.sp dut.sv --top dut --connect pins.json --ie-report
```

Expect `auto_connected=1 explicit=2`. Matching ignores case and accepts
`data[0]` or `data_0` for a bus bit. Map ambiguous names explicitly.
For a fully manual map, remove `auto_connect` and add
`{"port":"q","node":"q"}` to `d2a`.

## Choose a digital backend

For SystemVerilog, the default `--digital-backend auto` search order is
`xezim -> icarus`. Zams checks `zams-xezim` beside the CLI, then `xezim`
on `PATH` (version 0.11.8 or later), then Icarus. A compilation or
simulation error stops the run. Use `--digital-backend icarus` to pin
Icarus. For native Norton ports at `--tick 1fs` on Unix, auto-selection
uses Icarus. See the [Xezim guide](../tools/zams-cosim-xezim/README.md)
for portable mode.

| Controller | Options for `zams cosim` | Executable |
| --- | --- | --- |
| SystemVerilog | `--sv controller.sv` | `zams-xezim`, `xezim` or Icarus |
| Veryl | `--veryl controller.veryl` | [veryl-cosim](../tools/zams-cosim-veryl/README.md) |
| Veryl on Celox | `--veryl controller.veryl --digital-backend celox` | [celox-cosim](../tools/zams-cosim-celox/README.md) |
| SystemVerilog on Celox | `--sv controller.sv --digital-backend celox` | [celox-cosim](../tools/zams-cosim-celox/README.md) |
| SystemVerilog on Verilator | `--sv controller.sv --digital-backend verilator` | `verilator` |
| Veryl and SystemVerilog | `--veryl core.veryl --sv wrapper.sv` | [celox-cosim](../tools/zams-cosim-celox/README.md) |

For Veryl, you can also pass a local project directory or `Veryl.toml`.
See the [controller limits](limits.md#external-digital-controllers)
before choosing a backend.

`--digital-backend verilator` is an alias for `--sv-backend verilator`.
Both build the same [native DPI peer](../crates/zams-cli/examples/cosim.md#sv-tops-and-verilator-dpi)
with Verilator, Make and a C++ compiler. Use `--sv` or `-f` with the default
`--sync sv`. The alias rejects `--veryl` and `--sync vpi`. To select a
compiler, pair the new spelling with `--digital-bin PATH`.

## Runner protocol and backend parity

In v0.13.0, `ZAMS_COSIM_RUNNER_V2` is the default protocol for Celox and
Veryl. The runner advertises its capabilities and Zams requests the ones
needed by the pin map. At each tick Zams sends a Sense frame and the runner
returns a Drive frame for that tick. Xezim and Icarus use their own simulator
interfaces to exchange the same boundary values.

| Backend | Four-state logic (`0/1/X/Z`) | `wreal`/real | Norton UDN (`norton_net`) |
| --- | --- | --- | --- |
| Xezim | SV logic | SV real or packed binary64 | Native nettype with SV sync, portable lowering with VPI |
| Icarus VPI | VPI logic vectors | Binary64 words | Portable lowering |
| Celox | V2 logic vectors | SV real or packed binary64 | V2 conductance and current pair |
| Veryl | V2 logic vectors up to 64 bits | Packed 64-bit carriers | V2 pair of packed 64-bit carriers |

The [cross-backend parity matrix](../crates/zams-cli/tests/v013_cross_backend_parity.rs)
drives one sampled circuit through each available backend and compares event
logs, XWF2 waveforms and scoped FST traces byte for byte against the
runner-core reference. The circuit exercises X and Z drive behavior, real
sampling thresholds and the voltage produced by a resolved Norton load.

For a runner, bind a real port with `sample:real` or `sample:wreal` and a
resolved contribution with `g,i:norton_net`. For example,
`--runner-d2a "bus:4 echo:real g,i:norton_net"` groups the output pins in
wire order. The pair carries conductance in siemens followed by injected
current in amperes. The host supplies the sensed voltage separately.

Use `--digital-protocol auto` to try `--protocol-v2` first and then
`--protocol`. A V1-only runner keeps its original event arguments.
Use `--digital-protocol v2` to require V2 or `--digital-protocol v1` to
force V1. Split captures and ADC samples use V1. A failed V2 handshake
stops the run. For custom `cmd` controllers, specify `--digital-protocol auto`
to enable negotiation.

Both companion runners print `ZAMS_COSIM_RUNNER_V2` for `--protocol` and
`--protocol-v2`. To use the standalone text commands or the original event
stream directly, pass `--protocol-version 1`. Check the selection with
`--protocol-version 1 --protocol`, which prints `ZAMS_COSIM_RUNNER_V1`.

## SystemVerilog electrical nets with Xezim

The six-field `zams_norton_pkg::norton_net` is incompatible with Cadence
`EE_pkg` because it uses one analog voltage host and requires `R > 0` for
each enabled Thevenin driver.

Import `zams_norton_pkg::*` and declare each electrical
pad as `inout norton_net`. Keep the existing `io_udn` or `acmi` mapping.
The IE report labels each Norton-to-electrical crossing `N2E`.

With `--digital-backend xezim`, native `io_udn` ports support struct-valued
`?:` drivers starting in Xezim 0.11.8. The CLI checks the selected binary
with `-V`. Older or unrecognized versions and portable lowering
(`"portable_udn": true` or Icarus) report `COSIM-UDN-TERNARY`. Pass the
enable to `norton_thv` or `norton_isrc` directly for compatibility. See the
[`norton_net` examples](../crates/zams-cli/examples/cosim.md#scalar-norton_net-drivers).

Xezim 0.11.8 still has two limitations. VPI can leave native UDNs at
zero, so `--sync auto` uses SV for these ports unless the tick is 1 fs.
Unpacked `norton_net` inout arrays can return NaNs in the child module, so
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

Celox and Veryl start digital input history at `X`. Under the IEEE 1800
four-state edge rules, the first drive to `0` is a falling edge and the
first drive to `1` is a rising edge. A transition from `Z` to a known
level follows the same rule. A change from `0` to `X` or `Z` is rising,
and from `1` to `X` or `Z` is falling. Moving between `X` and `Z` or holding
a level produces neither edge. This applies to clocks and asynchronous
resets on the first sample.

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
  celox-cosim --protocol-version 1 --lang mixed -s Outer -f hierarchy.f -D INVERT=0 \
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
automatically. On Linux, place the bundled `zams-xezim` there too and
check its version with `zams-xezim -V`. The companion archive includes
licenses and third-party notices. Install external simulators such as
Verilator separately.

In GitHub Actions, opt in to install companion runners with the CLI.

```yaml
- uses: ds54e/zams/.github/actions/setup-zams@v0.15.1
  with:
    version: v0.15.1
    cosim-runners: 'true'
```

The action defaults to `cosim-runners: 'false'` for CLI-only installs.
With the option enabled, it checks both SHA-256 digests, extracts the
executables and checks the Veryl and Celox protocols. On Linux it also
checks `zams-xezim -V` when the archive includes Xezim.
The optional `sha256` input pins the CLI archive. If a tag has no companion
archive, leave the option off and build the runners from source.

The [release workflow](../.github/workflows/release.yml) builds the Veryl runner with
Rust 1.100.0 and `zams-celox-cosim` with Celox `0.17.0` and Rust 1.100.1.
For a CLI-only release, maintainers can set the repository variable
`RELEASE_COSIM_RUNNERS` to `false`.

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
