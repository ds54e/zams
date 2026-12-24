//! Consolidated integration test suite `suite_l2_rf_adjoint` (CI Stage 2).

#[allow(dead_code)]
#[path = "support/archived_deck.rs"]
mod archived_deck;
#[allow(dead_code)]
#[path = "support/auto_hb.rs"]
mod auto_hb;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/bsim4_ecl.rs"]
mod bsim4;
#[allow(dead_code)]
#[path = "support/geometry_probe.rs"]
mod geometry_probe;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

#[path = "suite_l2_rf_adjoint/ac_mismatch.rs"]
mod ac_mismatch;
#[path = "suite_l2_rf_adjoint/adjoint_invariance.rs"]
mod adjoint_invariance;
#[path = "suite_l2_rf_adjoint/autonomous_osdi.rs"]
mod autonomous_osdi;
#[path = "suite_l2_rf_adjoint/h2_beta_ascent.rs"]
mod h2_beta_ascent;
#[path = "suite_l2_rf_adjoint/h2_strongarm.rs"]
mod h2_strongarm;
#[path = "suite_l2_rf_adjoint/h3_floquet.rs"]
mod h3_floquet;
#[path = "suite_l2_rf_adjoint/harmonic_balance.rs"]
mod harmonic_balance;
#[path = "suite_l2_rf_adjoint/hb_envelope.rs"]
mod hb_envelope;
#[path = "suite_l2_rf_adjoint/hb_hot_port.rs"]
mod hb_hot_port;
#[path = "suite_l2_rf_adjoint/hb_load_pull.rs"]
mod hb_load_pull;
#[path = "suite_l2_rf_adjoint/hb_mismatch.rs"]
mod hb_mismatch;
#[path = "suite_l2_rf_adjoint/hb_pac.rs"]
mod hb_pac;
#[path = "suite_l2_rf_adjoint/hb_pxf.rs"]
mod hb_pxf;
#[path = "suite_l2_rf_adjoint/hb_sensitivity.rs"]
mod hb_sensitivity;
#[path = "suite_l2_rf_adjoint/k14_sens.rs"]
mod k14_sens;
#[path = "suite_l2_rf_adjoint/kt8_adjoint.rs"]
mod kt8_adjoint;
#[path = "suite_l2_rf_adjoint/m49.rs"]
mod m49;
#[path = "suite_l2_rf_adjoint/oscillator_matrix.rs"]
mod oscillator_matrix;
#[path = "suite_l2_rf_adjoint/periodic_osdi.rs"]
mod periodic_osdi;
#[path = "suite_l2_rf_adjoint/pole_zero.rs"]
mod pole_zero;
#[path = "suite_l2_rf_adjoint/ppv_vs_trannoise.rs"]
mod ppv_vs_trannoise;
#[path = "suite_l2_rf_adjoint/scoped_adjoint.rs"]
mod scoped_adjoint;
#[path = "suite_l2_rf_adjoint/shooting_pstb.rs"]
mod shooting_pstb;
#[path = "suite_l2_rf_adjoint/stb_mismatch.rs"]
mod stb_mismatch;
#[path = "suite_l2_rf_adjoint/x1_param_gradient.rs"]
mod x1_param_gradient;
#[path = "suite_l2_rf_adjoint/xf_sweep.rs"]
mod xf_sweep;
