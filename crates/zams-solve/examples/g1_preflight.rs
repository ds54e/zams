//! Run before a multirate benchmark with `cargo run --offline -p zams-solve --example g1_preflight`.
//! Reads the checked-in verdict by default. Set `G1_S0_VERDICT` to check a fresh measurement.
#[path = "../tests/support/g1_s0/decision.rs"]
mod decision;
#[path = "../tests/support/g1_s0/verdict_path.rs"]
mod verdict_path;

fn main() -> Result<(), String> {
    let path = verdict_path::verdict_path(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/reference/g1_s0_verdict.json"
    ));
    let contents =
        std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    if !decision::permits_g1(&contents) {
        return Err(format!("{} does not record a G1-S0 pass", path.display()));
    }
    Ok(())
}
