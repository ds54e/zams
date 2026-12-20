# Rerunning an edited SystemVerilog controller

`rerun` keeps the analog circuit and its checkpoints in one process. Supply a
transient SPICE deck with a supply rail, logic-driven nodes and a comparator
output. Each SV source defines a top-level module named `top`. Instantiate the
provided module `ams_pins` and call its `exchange` task when driving pins or
sampling the comparator. With `--inputs sample,clk`, bit zero drives `sample`.

```systemverilog
`timescale 1ps/1ps
module top;
    ams_pins pins();
    logic sample = 1, clk = 0, cmp;
    initial begin
        pins.exchange({clk, sample}, cmp);
        #10000 sample = 0;
        pins.exchange({clk, sample}, cmp);
        #6500 clk = 1;
        pins.exchange({clk, sample}, cmp);
        #1800 pins.exchange({clk, sample}, cmp);
        $display("decision %b", cmp);
    end
endmodule
```

```sh
zams rerun --netlist afe.sp --rail vdd --inputs sample,clk \
  --initial 01 --output cmp_out --threshold 0.6 --verify-cold base.sv edited.sv
```

List several edited files to compare each one against the same recording. For
interactive use, replace `edited.sv` with `-`, wait for the recording report,
then enter the path to the current SV file after each edit. EOF ends the session.
Changes to the analog deck, timebase or bindings require a new recording.

Icarus is the default. It compiles with `iverilog` and runs the image with
`vvp -n`. Select `--digital-backend xezim` for Xezim, including concurrent SVA.
`--digital-bin PATH` overrides the compiler or Xezim executable. The legacy
`--xezim-bin PATH` and `XEZIM_BIN` also select Xezim.

For another simulator, pass `--digital-backend cmd --digital-bin PATH`. The CLI launches
the wrapper directly for each fresh simulation with these arguments in order:

```text
-s top -s ams_deadline -DAMS_WIDTH=N -DAMS_STOP_PS=T HARNESS.sv SOURCE.sv
```

The wrapper must run the design, forward stdin and stdout, and return the
simulator's exit status. The supplied harness emits `ZAMS_PINS` and reads
comparator replies from stdin. A wrapper can define `AMS_STDIN_FOPEN` for a
simulator that requires opening `/dev/stdin`. Both `rerun` and `forall` accept
`ZAMS_DIGITAL_BIN` as the executable default. Legacy invocations still accept
`ZAMS_SV_BACKEND` and `ZAMS_SV_BIN`.

The bridge matches the time and ordered bytes of each physical drive batch,
including four-state values, strengths and force masks.
During a match it serves the recorded comparator publications with the edited
run's generation and sequence numbers. An inserted, deleted, retimed or changed
batch resumes the analog integrator from the last eligible checkpoint in the
matching prefix. Comparator crossings land on the integration mesh so that an
immediate feedback drive sees the accepted comparator state.
The report counts accepted analog steps executed during the run, including
recomputation. With `--verify-cold`, the comparison covers SV output, input
batches, timed publications, the trajectory digest and every final solution word.

To verify all twenty edits against independent cold starts on the 61-MOS PSP103
SAR, set `ZAMS_OSDI_DIR` to the archived OSDI bundle. This command runs two
conversions per edit with Xezim's clocked `assert property` coverage and a
ten-minute time limit.

```sh
cargo build --release --offline -p zams-cli
timeout -k 5s 595s python3 crates/zams-cli/tests/rerun/sar_gate.py \
  "${CARGO_TARGET_DIR:-target}/release/zams" --xezim-bin /path/to/xezim \
  --conversions 2 --jobs 4
```

The longer release gate uses 64 conversions per edit (the script default) and
the same pass criteria. Each worker records one baseline for its group of edits.
Set `--jobs N` to select the number of workers or `--shard I/N` to distribute
the edits across CI jobs. Shards are numbered from 1 through N. The Icarus
runner checks three immediate assertions when Xezim is omitted.
