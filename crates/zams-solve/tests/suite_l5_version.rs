#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l5_version` (CI Overhaul).

#[path = "support/isolated.rs"]
mod isolated;

#[path = "suite_l5_version/v011_issues_403_525.rs"]
mod v011_issues_403_525;

#[path = "suite_l5_version/v012_mos1_ward_dutton.rs"]
mod v012_mos1_ward_dutton;

#[path = "suite_l5_version/v012_osdi05_qual.rs"]
mod v012_osdi05_qual;

#[path = "suite_l5_version/v013_incremental_bench.rs"]
mod v013_incremental_bench;

#[path = "suite_l5_version/v013_incremental_cache.rs"]
mod v013_incremental_cache;

#[path = "suite_l5_version/v013_mx_disk_checkpoint.rs"]
mod v013_mx_disk_checkpoint;

#[path = "suite_l5_version/v014_checkpoint_sens.rs"]
mod v014_checkpoint_sens;

#[path = "suite_l5_version/v0151_solver_physics.rs"]
mod v0151_solver_physics;

#[path = "suite_l5_version/v015_ccc_activity.rs"]
mod v015_ccc_activity;

#[path = "suite_l5_version/v015_dcop_homotopy.rs"]
mod v015_dcop_homotopy;

#[path = "suite_l5_version/v015_mx_limiter_restore.rs"]
mod v015_mx_limiter_restore;

#[path = "suite_l5_version/v015_osdi_simparam.rs"]
mod v015_osdi_simparam;

#[path = "suite_l5_version/v0160_bipolar_traps.rs"]
mod v0160_bipolar_traps;

#[path = "suite_l5_version/v0160_ic_osdi_jump.rs"]
mod v0160_ic_osdi_jump;

#[path = "suite_l5_version/v0161_tral_corner_uic.rs"]
mod v0161_tral_corner_uic;

#[path = "suite_l5_version/v0170_ticer_sparse.rs"]
mod v0170_ticer_sparse;

#[path = "suite_l5_version/v0180_dogfood_solve11.rs"]
mod v0180_dogfood_solve11;

#[path = "suite_l5_version/v018_clique_cap.rs"]
mod v018_clique_cap;

#[path = "suite_l5_version/v018_passive_schur_mem.rs"]
mod v018_passive_schur_mem;

#[path = "suite_l5_version/v018_pex_t9.rs"]
mod v018_pex_t9;

#[path = "suite_l5_version/v019_solver_slot1_lu_reuse.rs"]
mod v019_solver_slot1_lu_reuse;

#[path = "suite_l5_version/v0221_reset3_10k_mutations.rs"]
mod v0221_reset3_10k_mutations;

#[path = "suite_l5_version/v022_osdi05_transient.rs"]
mod v022_osdi05_transient;

#[path = "suite_l5_version/v026_small_deck_floor.rs"]
mod v026_small_deck_floor;

#[path = "suite_l5_version/v0270_branch_port.rs"]
mod v0270_branch_port;

#[path = "suite_l5_version/v0310_m60_m75_m76_switching.rs"]
mod v0310_m60_m75_m76_switching;

#[path = "suite_l5_version/v0320_envelope_metrics.rs"]
mod v0320_envelope_metrics;

#[path = "suite_l5_version/v0340_passive_step.rs"]
mod v0340_passive_step;

#[path = "suite_l5_version/v0340_touchstone64.rs"]
mod v0340_touchstone64;

#[path = "suite_l5_version/v0360_power_fsm_kernel.rs"]
mod v0360_power_fsm_kernel;
