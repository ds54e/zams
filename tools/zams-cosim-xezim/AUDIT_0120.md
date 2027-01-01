# Xezim 0.12.0 RTL audit

The supplied stock Xezim 0.12.0 (`aeb82d3`, tag `0.12.0`) passed 8 of 12
RTL tests and failed four. All four wrong bytes also occur in standalone
SystemVerilog simulations. Verilator 5.020 agrees with the existing Zams
expectations in every case. The RTL tests and their expected values are
unchanged.

## Reproduce the boundary failures

These boundary results were recorded before Zams added the capability
probe. To reproduce them, use Zams commit `587d1db26` and set `XEZIM_BIN`
to the absolute path of the stock executable. Current Zams rejects this
binary before compiling the design. Run
`tools/zams-cosim-xezim/check-rtl.sh "$XEZIM_BIN"` from the repository
root to reproduce the four wrong bytes directly.

```sh
"$XEZIM_BIN" -V
XEZIM_BIN="$XEZIM_BIN" ZAMS_REQUIRE_XEZIM=1 \
  cargo test --offline --locked -p zams-cli --test cosim xezim_rtl::
```

In [xezim_rtl.rs](../../crates/zams-cli/tests/cosim/xezim_rtl.rs#L106),
`check_byte` first compares the output, events and waveform from runs with
one and four threads. These comparisons passed. Line 106 checks each
`d(q[i])` against bit `i` of the expected byte, starting with bit zero.
Each row gives the first failing DUT in that test. Bytes are hexadecimal.

| Test | Stock | Expected | First mismatch, observed → expected |
| --- | --- | --- | --- |
| `logical_shift_uses_full_signed_expression_width_before_truncation` | `7c` | `fc` | `q[7]` 0 → 1 |
| `function_array_queries_use_the_innermost_declaration` | `04` | `08` | `q[2]` 1 → 0 |
| `packed_slices_select_elements_of_members_formals_and_locals` | `10` | `04` | `q[2]` 0 → 1 |
| `nonblocking_writes_select_packed_lanes_of_unpacked_structs` | `10` | `f0` | `q[5]` 0 → 1 |

## Standalone isolation

For each DUT body in the test, use the same `sar` declaration with a
1 ps time unit and precision. Append this testbench to `test.sv`.

```systemverilog
module tb;
  logic clk = 0;
  wire [7:0] q;
  sar dut(clk, q);
  initial begin
    #11 clk = 1;
    #10 clk = 0;
    #10 clk = 1;
    #14 $display("q=%b", q);
    $finish;
  end
endmodule
```

```sh
"$XEZIM_BIN" --no-cache -s tb test.sv
"$XEZIM_BIN" --no-cache --compile -o test.xezbc -s tb test.sv
"$XEZIM_BIN" test.xezbc
```

Both paths produced the stock column without an analog circuit, VPI,
the Zams harness or a cache hit. I also ran the affected DUTs together
with Verilator `--binary --timing -Wno-fatal`. Icarus 12.0 agreed on the
shift and function tests. Its struct support was insufficient for the
other two comparisons.

### Procedural shift width

In `q <= c + (e >> 1)`, signed 16-bit `c = 0` widens signed 6-bit
`e = -7` to `fff9`. The logical shift produces `7ffc` before the
8-bit store. The procedural bytecode used the 8-bit destination width
too early, giving `f9 >> 1 = 7c`. The procedural OR variant also gave
`7c`. The equivalent continuous addition gave `fc`, and the standalone
shift with no wider operand correctly gave `7c`.

### Shadowed declarations in array queries

The formal `n[7:0]` shadows a module signal `n[3:0]`. Resolving
`$size(n)` to four cuts the population count of `ff` in half in both
continuous and initial assignments. A separate function with a six-bit
local `y` returned `34` instead of `d6` for the combined `$left(n)`,
`$high(y)` and `$size(y)` expression. Those results match the outer
four-bit declarations.

### Packed dimensions of a struct member

The part-selects `ch[1].tap[2:1]` and `ch[1].tap[1 +: 2]` both returned
`a5`. The failing expression was `$size(ch[1].tap)`. For
`logic [3:0][3:0] tap`, the first dimension has four elements.
The query returned the flattened width of 16 for both packed and
unpacked arrays of the packed struct.

### Nonblocking writes to a packed lane

The unpacked struct has a zero-initialized `logic [1:0][3:0] code`.
`ch[1].code[1] <= 4'hf` selects a four-bit lane. Sizing the queued
value as a single bit leaves only bit 4 set. A bit-select write gave
the correct `80`. Writing `4'ha` to the upper lane and setting bit 2
gave `04` instead of `a4`, consistent with truncating the upper lane's
value to its low bit before the store.

## Companion scope

The previous Zams companion carried local corrections for these cases.
The stock 0.12.0 results regress relative to that expected behavior.
This comparison does not date the introduction of the defects in
upstream Xezim. The [companion patch](xezim.patch)
targets the assignment context, local lookup, member metadata and queued
write width. It also separates the patched design cache from stock.
The CLI used for this audit accepted any valid Xezim 0.12.0 or later
banner. That check alone could not guarantee these four RTL behaviors.

I built the companion separately from an archive of `aeb82d3` with
the patch applied and both upstream Rust dependencies pinned to
`337e0900`. The offline build used release optimization level 1,
16 code generation units and LTO disabled. Running the same RTL test
executable with only `XEZIM_BIN` changed gave **12 passed, 0 failed**.
Both source and compiled image runs matched Verilator in all 11 shift,
scope, member and write probes described above. The companion also
passed the flat and multidimensional `$readmemh` comment smoke test
with `05 07` in each array.

## Input default control

The supplied 15-case spike matrix covers a separate set of features. Its
port inventory could not observe the default on `rst` through VPI. I
repeated the connection probe on stock 0.12.0 with a one-bit
`input logic rst = 1'b1` wired straight to an output. Source and image
runs both reported `1` when the port was omitted, `z` for `.rst()` and
`0` for `.rst(1'b0)`. This difference is why Zams requires an explicit
mapping for each defaulted top-level input.

I ran the CLI with both ANSI and non-ANSI declarations on Xezim 0.12.0,
Icarus 12.0 and Verilator 5.020. All three produced `d(q) = 0` for the
mapped low input and rejected the unmapped default with exit 3 and
`COSIM-INPUT-DEFAULT-UNMAPPED`. The latter diagnostic also preceded peer
launch for `cmd`, `sv-cmd` and `celox`.

## Final CLI verification

The stock runs used `ZAMS_REQUIRE_XEZIM=1` and the supplied executable.
All commands below use `cargo test --offline --locked -p zams-cli`.

| Target and filter | Passed | Failed | Ignored |
| --- | ---: | ---: | ---: |
| `--lib cosim::` | 254 | 0 | 0 |
| `--test cosim xezim_rtl::` | 8 | 4 | 0 |
| `--test cosim` | 397 | 4 | 19 |
| `--test v0380_cosim_power` | 29 | 0 | 0 |
| `--test v0420_cosim_isolation` | 17 | 0 | 0 |

The four failures in the full suite are the same four in the focused
run. Repeating the full integration test executable with the patched
companion gave **401 passed, 0 failed, 19 ignored**. The automatic
backend smoke test with the stripped companion next to the CLI reported
`auto-selected xezim 0.12.0` and `SAR code 101`.
