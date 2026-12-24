#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l3_speed` (CI Overhaul).

#[path = "suite_l3_speed/nport_million_steps.rs"]
mod nport_million_steps;

#[path = "suite_l3_speed/v0152_speed_b5.rs"]
mod v0152_speed_b5;

#[path = "suite_l3_speed/v0152_speed_maxtau.rs"]
mod v0152_speed_maxtau;

#[path = "suite_l3_speed/v0152_speed_pex_t2.rs"]
mod v0152_speed_pex_t2;

#[path = "suite_l3_speed/v0152_speed_t1_b1.rs"]
mod v0152_speed_t1_b1;
