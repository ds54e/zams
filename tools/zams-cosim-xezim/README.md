# Xezim companion for Linux

The Linux x86_64 and aarch64 runner archives ship Xezim 0.11.8 as
`zams-xezim` beside `zams`. The archive includes the upstream Apache-2.0
license at `LICENSES/xezim/LICENSE`. Windows archives continue to ship
Veryl and Celox while Xezim's native build and stdin handling need fixes
for `-fPIC` and `$fscanf`.

[PIN.json](PIN.json) records the Xezim source commit and the shared
xezim-core revision for both Rust dependencies. The build applies three
local patches to those checkouts. [xezim-core.patch](xezim-core.patch)
preserves driver strengths through bidirectional switches (#2088).
[xezim.patch](xezim.patch) preserves signed array elements, loop index
widths and the full expression width around shifts (#2101–#2103). It also
keeps unsigned conversions after signed bitwise operations (#2028).
Array queries use the function's own arguments and locals (#1858).
Expressions retain the widths of indexed fields and whole array words (#1857).
Packed ranges count elements in struct members and function variables (#1856).
Nonblocking writes to unpacked struct arrays use the selected member's packed dimensions (#1855).
Overlapping nonblocking writes keep their execution order across loop
iterations and task calls (#1847).
The [memory comment patch](readmem-comments.patch) handles comments in both
memory readers. All three patches contribute to the runner cache key.
The modified checkout accounts for the `-dirty` suffix on the Git revision
in `zams-xezim -V`.
A stock 0.11.8 binary lacks these corrections.

The Linux build requires Git, jq, Python 3.11+, rustup, binutils and
a C toolchain. Run these commands from the Zams checkout.

```sh
rustup toolchain install 1.100.0 --profile minimal
export RUNNER_TEMP="$(mktemp -d)"
tools/zams-cosim-xezim/build.sh
"$RUNNER_TEMP/zams-xezim" -V
```

The script checks both pins and builds in `$RUNNER_TEMP/xezim-src`
against `$RUNNER_TEMP/xezim-core`. It checks `$readmemh` on flat and
multidimensional arrays. Run the boundary regressions with
`XEZIM_BIN="$RUNNER_TEMP/zams-xezim" cargo test --locked -p zams-cli --test cosim xezim_rtl::`.
Select `--digital-backend xezim --digital-bin PATH` to pin a build.
See [backend selection](../../docs/cosim.md#choose-a-digital-backend) and [Norton limits](../../docs/cosim.md#systemverilog-electrical-nets-with-xezim) for VPI and portable lowering.
