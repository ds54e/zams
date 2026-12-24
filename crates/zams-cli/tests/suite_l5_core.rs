#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l5_core` (CI Overhaul).

#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

#[path = "suite_l5_core/benchmark.rs"]
mod benchmark;

#[path = "suite_l5_core/check_cmd.rs"]
mod check_cmd;

#[path = "suite_l5_core/eye_statistical.rs"]
mod eye_statistical;

#[path = "suite_l5_core/front.rs"]
mod front;

#[path = "suite_l5_core/k12_core.rs"]
mod k12_core;

#[path = "suite_l5_core/k1_lti.rs"]
mod k1_lti;

#[path = "suite_l5_core/m26_partitioned.rs"]
mod m26_partitioned;

#[path = "suite_l5_core/m35_opt.rs"]
mod m35_opt;

#[path = "suite_l5_core/m38_matrix_osdi.rs"]
mod m38_matrix_osdi;

#[path = "suite_l5_core/m42_opensta_views.rs"]
mod m42_opensta_views;

#[path = "suite_l5_core/m43_openroad_paths.rs"]
mod m43_openroad_paths;

#[path = "suite_l5_core/m44_front_door.rs"]
mod m44_front_door;

#[path = "suite_l5_core/m45_info_captab.rs"]
mod m45_info_captab;

#[path = "suite_l5_core/m46_study.rs"]
mod m46_study;

#[path = "suite_l5_core/m47_crystal_resonator.rs"]
mod m47_crystal_resonator;

#[path = "suite_l5_core/nport_noncausal.rs"]
mod nport_noncausal;

#[path = "suite_l5_core/schema_v1.rs"]
mod schema_v1;

#[path = "suite_l5_core/sp.rs"]
mod sp;

#[path = "suite_l5_core/wave.rs"]
mod wave;

#[path = "suite_l5_core/xwf2.rs"]
mod xwf2;
