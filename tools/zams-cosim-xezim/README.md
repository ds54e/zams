# Xezim companion for Linux

The Linux x86_64 and aarch64 runner archives ship Xezim 0.11.8 as
`zams-xezim` beside `zams`. The archive includes the upstream Apache-2.0
license at `LICENSES/xezim/LICENSE`. Windows archives continue to ship
Veryl and Celox while Xezim's native build and stdin handling need fixes
for `-fPIC` and `$fscanf`.

[PIN.json](PIN.json) records the Xezim source commit and the shared
xezim-core revision for both Rust dependencies. To build on Linux with
Git, jq, Python 3.11+, rustup, binutils and a C toolchain, run from the
Zams checkout with the following commands.

```sh
rustup toolchain install 1.100.0 --profile minimal
export RUNNER_TEMP="$(mktemp -d)"
tools/zams-cosim-xezim/build.sh
"$RUNNER_TEMP/zams-xezim" -V
```

The script verifies the checkout and core pins, points `XEZIM_UVM_DIR`
at an empty directory to skip downloading UVM, and builds in
`$RUNNER_TEMP/xezim-src`. Upstream generates its own Cargo.lock there.
The Zams workspace and its dependency lock stay independent.

Public CI caches the executable by runner OS, architecture, Xezim
commit and a digest of the pin and build script. On a fresh runner,
`cache.sh` checks the latest Zams Linux companion archive against
`SHA256SUMS` and reuses its binary only if the embedded cache key matches.
Until a matching release exists, fresh runners build from source. Release
jobs always build from source.

## Choosing a simulator

The default `--digital-backend auto` looks for `zams-xezim` beside the CLI
and then `xezim` on PATH for SystemVerilog (`--sv` or `-f`). Both must
report 0.11.8 or later with `-V`. If neither qualifies, install Icarus
Verilog with both `iverilog` and `vvp` on PATH. Zams reports the choice
on stderr. With `cosim --profile`, the choice appears as `auto_backend`
in the profile on stdout so checkpoint messages stay comparable across
backends. Zams stops on compilation or simulation failure. Select
`--digital-backend icarus` to pin Icarus or `--digital-backend xezim
--digital-bin PATH` to use a particular Xezim build.

On Unix at `--tick 1fs`, native Norton ports require Icarus for automatic
selection because Xezim 0.11.8 can read zero over VPI. Set
`"portable_udn": true` in the connect map to use Xezim with portable
lowering. With ACMI, macros and includes can hide a Norton declaration,
so automatic selection conservatively prefers Icarus in that case.

Pure Veryl uses the Veryl runner. Mixed Veryl and SV use Celox. For SV
alone, Celox and Verilator require explicit selection. See the
[runner guide](../../docs/cosim.md) for controller options.
