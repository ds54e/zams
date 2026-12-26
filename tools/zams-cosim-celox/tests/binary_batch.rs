#[path = "../../zams-cosim-runner-core/tests/support/wire_stdio.rs"]
mod wire_stdio;

use wire_stdio::{logic, register};
use zams_cosim_runner_core::{CheckpointV4, Result};

#[test]
fn binary_batch_preserves_sv_masks_and_native_rollback() -> Result<()> {
    register(
        env!("CARGO_BIN_EXE_celox-cosim"),
        "-s Register tests/hdl/boundary.sv",
        &["clk:1", "data:8"],
        "q:8",
        |tick, clk, d, q| CheckpointV4 {
            tick,
            sense: vec![logic(1, clk, 0), logic(8, d | 0x80, 0xc0)],
            drive: vec![logic(8, q | 0x80, 0xc0)],
        },
    )
}

#[test]
fn binary_sv_boundary_carries_analog_words_and_observations() -> Result<()> {
    wire_stdio::boundary(
        env!("CARGO_BIN_EXE_celox-cosim"),
        "tests/hdl/boundary.sv",
        "g_in,i_in",
        "copy_sample",
        "g_out,i_out",
    )
}
