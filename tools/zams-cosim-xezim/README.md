# Xezim companion for Linux

The Linux x86_64 and aarch64 runner archives ship Xezim 0.12.0 as
`zams-xezim` beside `zams`. The archive includes the upstream Apache-2.0
license at `LICENSES/xezim/LICENSE`. Windows runner archives ship only
Celox. Xezim's native build and stdin handling on Windows still need
fixes for `-fPIC` and `$fscanf`.

[PIN.json](PIN.json) records the Xezim source commit and the shared
xezim-core revision for both Rust dependencies. The build applies
[xezim.patch](xezim.patch) to the simulator. It preserves the context
width of procedural shifts, resolves array queries in function scope,
keeps the dimensions of packed members and respects lane widths on
nonblocking assignments. The patched build uses its own cache identity.
See the [0.12.0 audit](AUDIT_0120.md) for reproduction steps
and results with stock Xezim. The local changes account for the
`-dirty` suffix in `zams-xezim -V`.

The Linux build requires Git, jq, Python 3.11+, rustup, binutils and
a C toolchain. Run these commands from the Zams checkout.

```sh
rustup toolchain install 1.100.0 --profile minimal
export RUNNER_TEMP="$(mktemp -d)"
tools/zams-cosim-xezim/build.sh
"$RUNNER_TEMP/zams-xezim" -V
```

The script checks both pins and builds in `$RUNNER_TEMP/xezim-src`
using the upstream manifest. It runs the [four RTL checks](check-rtl.sh)
on the stripped binary and checks `$readmemh` on flat and multidimensional
arrays. Run the boundary regressions with
`XEZIM_BIN="$RUNNER_TEMP/zams-xezim" cargo test --locked -p zams-cli --test cosim xezim_rtl::`.
The CLI runs the same [RTL probe](../../crates/zams-cli/src/digital/xezim_probe.sv)
before using Xezim. It caches the four observed bytes by executable SHA-256
under `$XEZIM_CACHE_DIR/zams-rtl` or `$XDG_CACHE_HOME/xezim/zams-rtl`
(default `~/.cache/xezim/zams-rtl`). If the cache is unavailable the CLI
runs the probe again. A fixed upstream binary passes the same checks.

Select `--digital-backend xezim --digital-bin PATH` to pin a build.
See [backend selection](../../docs/cosim.md#choose-a-digital-backend) and [Norton limits](../../docs/cosim.md#systemverilog-electrical-nets-with-xezim) for VPI and portable lowering.
