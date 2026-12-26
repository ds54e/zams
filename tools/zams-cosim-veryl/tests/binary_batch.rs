#[path = "../../zams-cosim-runner-core/tests/support/wire_stdio.rs"]
mod wire_stdio;

use wire_stdio::{logic, register};
use zams_cosim_runner_core::{CheckpointV4, Result};

#[test]
fn binary_batch_preserves_veryl_falling_edges_and_replay_rollback() -> Result<()> {
    register(
        env!("CARGO_BIN_EXE_veryl-cosim"),
        "-s Falling tests/rtl/edges.veryl",
        &["clk:1", "rst:1", "d:4", "valid:1"],
        "q:4",
        |tick, clk, d, q| CheckpointV4 {
            tick,
            sense: vec![
                logic(1, 1 - clk, 0),
                logic(1, 0, 0),
                logic(4, d, 0),
                logic(1, 1, 0),
            ],
            drive: vec![logic(4, q, 0)],
        },
    )
}

#[test]
fn binary_veryl_boundary_carries_analog_words_and_observations() -> Result<()> {
    wire_stdio::boundary(
        env!("CARGO_BIN_EXE_veryl-cosim"),
        "tests/rtl/boundary.veryl",
        "g,i",
        "echo",
        "go,io",
    )
}
