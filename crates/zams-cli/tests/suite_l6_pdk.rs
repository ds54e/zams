#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l6_pdk` (CI Overhaul).

#[path = "suite_l6_pdk/pdk_certification.rs"]
mod pdk_certification;

#[path = "suite_l6_pdk/pdk_qual_manifest.rs"]
mod pdk_qual_manifest;

#[path = "suite_l6_pdk/rc_mismatch_scaling.rs"]
mod rc_mismatch_scaling;

#[path = "suite_l6_pdk/silicon_corpus.rs"]
mod silicon_corpus;

#[path = "suite_l6_pdk/v011_cli_issues.rs"]
mod v011_cli_issues;

#[path = "suite_l6_pdk/v011_hb_issues.rs"]
mod v011_hb_issues;

#[path = "suite_l6_pdk/v011_issue_448.rs"]
mod v011_issue_448;

#[path = "suite_l6_pdk/v011_noise_attribution.rs"]
mod v011_noise_attribution;

#[path = "suite_l6_pdk/v011_periodic_rf.rs"]
mod v011_periodic_rf;

#[path = "suite_l6_pdk/osdi_transients.rs"]
mod osdi_transients;
