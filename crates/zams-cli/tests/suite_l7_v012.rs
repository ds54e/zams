#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l7_v012` (CI Overhaul).

#[path = "support/result.rs"]
mod result;
#[path = "suite_l7_v012/v012_check_v2.rs"]
mod v012_check_v2;

#[path = "suite_l7_v012/v012_cosim_autoconnect.rs"]
mod v012_cosim_autoconnect;

#[path = "suite_l7_v012/v012_cosim_dc_evidence.rs"]
mod v012_cosim_dc_evidence;

#[path = "suite_l7_v012/v012_cosim_norton_examples.rs"]
mod v012_cosim_norton_examples;

#[path = "suite_l7_v012/v012_cosim_released_dc.rs"]
mod v012_cosim_released_dc;

#[path = "suite_l7_v012/v012_cosim_rerun.rs"]
mod v012_cosim_rerun;

#[path = "suite_l7_v012/v012_cosim_scoped_export.rs"]
mod v012_cosim_scoped_export;

#[path = "suite_l7_v012/v012_diff_fuzz_smoke.rs"]
mod v012_diff_fuzz_smoke;

#[path = "suite_l7_v012/v012_gui_raw_load.rs"]
mod v012_gui_raw_load;

#[path = "suite_l7_v012/v012_gui_xschem_launcher.rs"]
mod v012_gui_xschem_launcher;

#[path = "suite_l7_v012/v012_m3_cli_frontdoor.rs"]
mod v012_m3_cli_frontdoor;

#[path = "suite_l7_v012/v012_pdk_matrix.rs"]
mod v012_pdk_matrix;

#[path = "suite_l7_v012/v012_public_designs.rs"]
mod v012_public_designs;

#[path = "suite_l7_v012/v012_ux_check_v2.rs"]
mod v012_ux_check_v2;

#[path = "suite_l7_v012/v012_ux_clean_errors.rs"]
mod v012_ux_clean_errors;

#[path = "suite_l7_v012/v012_ux_magic_zwf.rs"]
mod v012_ux_magic_zwf;

#[path = "suite_l7_v012/v012_ux_mc_spec.rs"]
mod v012_ux_mc_spec;

#[path = "suite_l7_v012/v012_ux_op.rs"]
mod v012_ux_op;

#[path = "suite_l7_v012/v012_ux_pvt.rs"]
mod v012_ux_pvt;

#[path = "suite_l7_v012/v012_ux_sim_cards.rs"]
mod v012_ux_sim_cards;

#[path = "suite_l7_v012/v012_xezim_backend_auto.rs"]
mod v012_xezim_backend_auto;
