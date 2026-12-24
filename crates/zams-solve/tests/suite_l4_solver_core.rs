#![allow(clippy::duplicate_mod, clippy::duplicated_attributes, dead_code)]
//! Consolidated integration test suite `suite_l4_solver_core` (CI Overhaul).

#[path = "support/isolated.rs"]
mod isolated;

#[allow(dead_code)]
#[path = "support/archived_deck.rs"]
mod archived_deck;
#[allow(dead_code)]
#[path = "support/mock_mos.rs"]
mod mock_mos;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

#[path = "suite_l4_solver_core/bridge_checkpoint.rs"]
mod bridge_checkpoint;

#[path = "suite_l4_solver_core/bsim4_ecl.rs"]
mod bsim4_ecl;

#[path = "suite_l4_solver_core/g1_s0.rs"]
mod g1_s0;

#[path = "suite_l4_solver_core/hamiltonian_large.rs"]
mod hamiltonian_large;

#[path = "suite_l4_solver_core/helix_psp.rs"]
mod helix_psp;

#[path = "suite_l4_solver_core/k12_core.rs"]
mod k12_core;

#[path = "suite_l4_solver_core/kt4a_kt4_osdi.rs"]
mod kt4a_kt4_osdi;

#[path = "suite_l4_solver_core/kt6_tral_exact.rs"]
mod kt6_tral_exact;

#[path = "suite_l4_solver_core/m26_partitioned.rs"]
mod m26_partitioned;

#[path = "suite_l4_solver_core/m27_adjoint.rs"]
mod m27_adjoint;

#[path = "suite_l4_solver_core/m36_pex_ldlt.rs"]
mod m36_pex_ldlt;

#[path = "suite_l4_solver_core/m37_eval_tral.rs"]
mod m37_eval_tral;

#[path = "suite_l4_solver_core/m39_lptv_50k.rs"]
mod m39_lptv_50k;

#[path = "suite_l4_solver_core/m40_qphb_qpnoise.rs"]
mod m40_qphb_qpnoise;

#[path = "suite_l4_solver_core/m41_poincare_power.rs"]
mod m41_poincare_power;

#[path = "suite_l4_solver_core/norton_port.rs"]
mod norton_port;

#[path = "suite_l4_solver_core/nport_vf32.rs"]
mod nport_vf32;

#[path = "suite_l4_solver_core/pex_p0_ldl_properties.rs"]
mod pex_p0_ldl_properties;

#[path = "suite_l4_solver_core/pex_p1_complex_ldl.rs"]
mod pex_p1_complex_ldl;

#[path = "suite_l4_solver_core/pex_p1_lti_wired.rs"]
mod pex_p1_lti_wired;

#[path = "suite_l4_solver_core/pex_p1_noise_stream.rs"]
mod pex_p1_noise_stream;

#[path = "suite_l4_solver_core/pex_rc.rs"]
mod pex_rc;

#[path = "suite_l4_solver_core/protocol.rs"]
mod protocol;

#[path = "suite_l4_solver_core/stateful_pdk.rs"]
mod stateful_pdk;

#[path = "suite_l4_solver_core/wline_nonmodal.rs"]
mod wline_nonmodal;

#[path = "suite_l4_solver_core/x3_cell_tape.rs"]
mod x3_cell_tape;

#[path = "suite_l4_solver_core/x5_branch_pool.rs"]
mod x5_branch_pool;
