#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l8_v013_v014` (CI Overhaul).

#[path = "suite_l8_v013_v014/v013_cosim_incremental.rs"]
mod v013_cosim_incremental;

#[path = "suite_l8_v013_v014/v013_cosim_v2_backends.rs"]
mod v013_cosim_v2_backends;

#[path = "suite_l8_v013_v014/v013_sim_incremental.rs"]
mod v013_sim_incremental;

#[path = "suite_l8_v013_v014/v014_raw_cli_end_to_end.rs"]
mod v014_raw_cli_end_to_end;

#[path = "suite_l8_v013_v014/v014_real_corpus.rs"]
mod v014_real_corpus;

#[path = "suite_l8_v013_v014/v014_real_corpus_parity.rs"]
mod v014_real_corpus_parity;

#[path = "suite_l8_v013_v014/v014_sens_cli.rs"]
mod v014_sens_cli;

#[path = "suite_l8_v013_v014/v014_sens_osdi.rs"]
mod v014_sens_osdi;
