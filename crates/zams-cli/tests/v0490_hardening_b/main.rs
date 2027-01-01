//! CLI hardening tests for cli-1. Keep process-wide state out of this harness.
#![expect(
    clippy::duplicate_mod,
    reason = "The standalone fixtures include their own test_dir and JSON helpers"
)]

#[path = "../support/cold_cli.rs"]
mod cold_cli;
#[path = "../support/test_dir.rs"]
mod test_dir;
#[path = "../support/wave_a.rs"]
mod wave_a;

use wave_a::json;

mod control_deriv;
mod control_foreach;
mod control_settings;
mod dc_projection;
mod spectre_ahdl;
mod v0430_cli_wave1_engines;
mod v0430_cli_wave2_engines;
mod v0490_inventory_doctor_hardening;
mod v0490_liberty_touchstone_parse;
mod v0490_machine_outcome_support;
mod v0490_measure_hardening;
mod v0490_probe_digital_hardening;
mod v0490_rc_pins_initial;
mod v0490_rc_rom_hardening;
mod v0490_rf_emir_errorbars_hardening;
mod v0490_sim_hardening;
mod v0490_spectre_compat;
mod v0490_spectre_front_hardening;
mod v0490_spectre_input_struct;
mod v0490_spectre_stats_alter;
mod v0490_touchstone_xwf_hardening;
mod v0490_vams_fst_four_hardening;
mod v0490_wave_raw_vcd_hardening;
mod v0490_why_source_text_hardening;
