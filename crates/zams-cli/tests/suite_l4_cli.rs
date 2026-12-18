//! Consolidated integration test suite `suite_l4_cli` (CI Stage 2).

#[cfg(unix)]
#[allow(dead_code)]
#[path = "support/executable.rs"]
mod executable;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[allow(dead_code)]
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[allow(dead_code)]
#[path = "support/test_dir.rs"]
mod test_dir;

#[path = "suite_l4_cli/analyses.rs"]
mod analyses;
#[path = "suite_l4_cli/autonomous_pnoise.rs"]
mod autonomous_pnoise;
#[path = "suite_l4_cli/autonomous_pss.rs"]
mod autonomous_pss;
#[path = "suite_l4_cli/comparator.rs"]
mod comparator;
#[path = "suite_l4_cli/compat_v020.rs"]
mod compat_v020;
#[path = "suite_l4_cli/examples.rs"]
mod examples;
#[path = "suite_l4_cli/forall.rs"]
mod forall;
#[path = "suite_l4_cli/four.rs"]
mod four;
#[path = "suite_l4_cli/help.rs"]
mod help;
#[path = "suite_l4_cli/k14_sens.rs"]
mod k14_sens;
#[path = "suite_l4_cli/large_signal.rs"]
mod large_signal;
#[path = "suite_l4_cli/ledger.rs"]
mod ledger;
#[path = "suite_l4_cli/margin.rs"]
mod margin;
#[path = "suite_l4_cli/mc_noise.rs"]
mod mc_noise;
#[path = "suite_l4_cli/measure.rs"]
mod measure;
#[path = "suite_l4_cli/multiverse.rs"]
mod multiverse;
#[path = "suite_l4_cli/periodic.rs"]
mod periodic;
#[path = "suite_l4_cli/prove.rs"]
mod prove;
#[path = "suite_l4_cli/replay.rs"]
mod replay;
#[path = "suite_l4_cli/rescue.rs"]
mod rescue;
#[path = "suite_l4_cli/rf_periodic.rs"]
mod rf_periodic;
#[path = "suite_l4_cli/upset.rs"]
mod upset;
#[path = "suite_l4_cli/v041_smoke.rs"]
mod v041_smoke;
#[path = "suite_l4_cli/why.rs"]
mod why;
