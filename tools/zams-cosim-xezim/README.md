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

The script checks source pins and builds in `$RUNNER_TEMP/xezim-src`. Select `--digital-backend xezim --digital-bin PATH` to pin a build.
See [backend selection](../../docs/cosim.md#choose-a-digital-backend) and [Norton limits](../../docs/cosim.md#systemverilog-electrical-nets-with-xezim) for VPI and portable lowering.
