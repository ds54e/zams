//! CLI hardening tests for cli-0. Keep process-wide state out of this harness.
#![expect(
    clippy::duplicate_mod,
    reason = "The standalone fixtures include their own test_dir and JSON helpers"
)]

#[expect(dead_code, reason = "This group does not use Bench::error")]
#[path = "../support/cold_cli.rs"]
mod cold_cli;
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../support/wave_a.rs"]
mod wave_a;

use wave_a::json;

mod v0490_analysis_hardening;
mod v0490_analysis_hb_probe_core;
mod v0490_batch_plan_hardening;
mod v0490_cards_disk_views;
mod v0490_cards_hardening;
mod v0490_check_hardening;
mod v0490_cli_periodic_compat;
mod v0490_compat_pvt_soa_hardening;
mod v0490_control_vm_study_hardening;
mod v0490_cosim_failclosed;
mod v0490_cosim_ie_checkpoint;
mod v0490_cosim_map_ports;
mod v0490_dcmatch_mc_hardening;
mod v0490_deck_hardening;
mod v0490_devices_hardening;
mod v0490_expr_hardening;
mod v0490_front_subckt_bins;
