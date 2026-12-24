#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l9_v015_v016` (CI Overhaul).

#[path = "suite_l9_v015_v016/v0151_cli_ideal.rs"]
mod v0151_cli_ideal;

#[path = "suite_l9_v015_v016/v0151_cold_home_e2e.rs"]
mod v0151_cold_home_e2e;

#[path = "suite_l9_v015_v016/v0151_cosim_hardening.rs"]
mod v0151_cosim_hardening;

#[path = "suite_l9_v015_v016/v0151_ideal_oracles_and_teeth.rs"]
mod v0151_ideal_oracles_and_teeth;

#[path = "suite_l9_v015_v016/v0152_speed_b3.rs"]
mod v0152_speed_b3;

#[path = "suite_l9_v015_v016/v015_cace_templates.rs"]
mod v015_cace_templates;

#[path = "suite_l9_v015_v016/v015_characterization_and_teeth.rs"]
mod v015_characterization_and_teeth;

#[path = "suite_l9_v015_v016/v015_coupled_incremental.rs"]
mod v015_coupled_incremental;

#[path = "suite_l9_v015_v016/v015_dcop_batch_reuse.rs"]
mod v015_dcop_batch_reuse;

#[path = "suite_l9_v015_v016/v0160_bipolar_cli.rs"]
mod v0160_bipolar_cli;

#[path = "suite_l9_v015_v016/v0160_publish_guards.rs"]
mod v0160_publish_guards;

#[path = "suite_l9_v015_v016/v016_c6288.rs"]
mod v016_c6288;

#[path = "suite_l9_v015_v016/v016_hbt_cert.rs"]
mod v016_hbt_cert;
