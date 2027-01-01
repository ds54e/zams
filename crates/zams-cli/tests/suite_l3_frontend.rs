//! Consolidated integration test suite `suite_l3_frontend` (CI Stage 2).

#[path = "support/result.rs"]
mod result;
#[allow(dead_code)]
#[path = "support/test_dir.rs"]
mod test_dir;
#[allow(dead_code)]
#[path = "support/xezim.rs"]
mod xezim;

#[path = "suite_l3_frontend/connectmodule.rs"]
mod connectmodule;
#[path = "suite_l3_frontend/overrides_and_expressions.rs"]
mod overrides_and_expressions;
#[path = "suite_l3_frontend/spectre_par.rs"]
mod spectre_par;
#[path = "suite_l3_frontend/spice_top_views.rs"]
mod spice_top_views;
