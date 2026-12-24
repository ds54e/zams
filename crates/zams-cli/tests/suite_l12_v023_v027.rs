#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l12_v023_v027` (CI Overhaul).

#[path = "support/oracle.rs"]
mod oracle;

#[path = "suite_l12_v023_v027/v023_agent_cli.rs"]
mod v023_agent_cli;

#[path = "suite_l12_v023_v027/v023_agent_cli_json.rs"]
mod v023_agent_cli_json;

#[path = "suite_l12_v023_v027/v0240_map_v3.rs"]
mod v0240_map_v3;

#[path = "suite_l12_v023_v027/v0240_multi_island.rs"]
mod v0240_multi_island;

#[path = "suite_l12_v023_v027/v0240_observe.rs"]
mod v0240_observe;

#[path = "suite_l12_v023_v027/v0240_timing.rs"]
mod v0240_timing;

#[path = "suite_l12_v023_v027/v0240_vams_events.rs"]
mod v0240_vams_events;

#[path = "suite_l12_v023_v027/v0240_wave_events.rs"]
mod v0240_wave_events;

#[path = "suite_l12_v023_v027/v024_rf_periodic_qual.rs"]
mod v024_rf_periodic_qual;

#[path = "suite_l12_v023_v027/v0250_dspf_stitch.rs"]
mod v0250_dspf_stitch;

#[path = "suite_l12_v023_v027/v0250_noise_groupby.rs"]
mod v0250_noise_groupby;

#[path = "suite_l12_v023_v027/v0250_why_pex.rs"]
mod v0250_why_pex;

#[path = "suite_l12_v023_v027/v025_complexity.rs"]
mod v025_complexity;

#[path = "suite_l12_v023_v027/v025_contract_and_robustness.rs"]
mod v025_contract_and_robustness;

#[path = "suite_l12_v023_v027/v025_contract_fuzz.rs"]
mod v025_contract_fuzz;

#[path = "suite_l12_v023_v027/v0260_all_op.rs"]
mod v0260_all_op;

#[path = "suite_l12_v023_v027/v0260_check_erc.rs"]
mod v0260_check_erc;

#[path = "suite_l12_v023_v027/v0260_convergence_doctor.rs"]
mod v0260_convergence_doctor;

#[path = "suite_l12_v023_v027/v0260_nonlinear_emir.rs"]
mod v0260_nonlinear_emir;

#[path = "suite_l12_v023_v027/v0260_stb_loops.rs"]
mod v0260_stb_loops;

#[path = "suite_l12_v023_v027/v026_speed_gate.rs"]
mod v026_speed_gate;

#[path = "suite_l12_v023_v027/v0270_ckp4.rs"]
mod v0270_ckp4;

#[path = "suite_l12_v023_v027/v0270_held_drive.rs"]
mod v0270_held_drive;

#[path = "suite_l12_v023_v027/v0270_rnm_drift.rs"]
mod v0270_rnm_drift;

#[path = "suite_l12_v023_v027/v0271_dtl.rs"]
mod v0271_dtl;

#[path = "suite_l12_v023_v027/v0271_dtl_adversarial.rs"]
mod v0271_dtl_adversarial;

#[path = "suite_l12_v023_v027/v0271_study_branches.rs"]
mod v0271_study_branches;

#[path = "suite_l12_v023_v027/v027_spef_blame.rs"]
mod v027_spef_blame;
