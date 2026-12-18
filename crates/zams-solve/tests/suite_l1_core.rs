//! Consolidated integration test suite `suite_l1_core` (CI Stage 2).

#[allow(dead_code)]
#[path = "support/archived_deck.rs"]
mod archived_deck;
#[allow(dead_code)]
#[path = "support/control_probe.rs"]
mod control_probe;
#[allow(dead_code)]
#[path = "support/g1_s0/decision.rs"]
mod g1_decision;
#[allow(dead_code)]
#[path = "support/geometry_probe.rs"]
mod geometry_probe;
#[allow(dead_code)]
#[path = "support/json.rs"]
mod json;
#[allow(dead_code)]
#[path = "support/mock_mos.rs"]
mod mock_mos;
#[allow(dead_code)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[allow(dead_code)]
#[path = "support/psp103t.rs"]
mod psp103t;

#[path = "suite_l1_core/analog_disk.rs"]
mod analog_disk;
#[path = "suite_l1_core/convergence_stress.rs"]
mod convergence_stress;
#[path = "suite_l1_core/dc_ac_sweeps.rs"]
mod dc_ac_sweeps;
#[path = "suite_l1_core/dc_cold_start.rs"]
mod dc_cold_start;
#[path = "suite_l1_core/dc_mismatch.rs"]
mod dc_mismatch;
#[path = "suite_l1_core/dc_star.rs"]
mod dc_star;
#[path = "suite_l1_core/f3_integrator.rs"]
mod f3_integrator;
#[path = "suite_l1_core/g1.rs"]
mod g1;
#[path = "suite_l1_core/h1_ledger.rs"]
mod h1_ledger;
#[path = "suite_l1_core/k13_core.rs"]
mod k13_core;
#[path = "suite_l1_core/k8_heap.rs"]
mod k8_heap;
#[path = "suite_l1_core/k9_scs.rs"]
mod k9_scs;
#[path = "suite_l1_core/kt2.rs"]
mod kt2;
#[path = "suite_l1_core/kt3_bench.rs"]
mod kt3_bench;
#[path = "suite_l1_core/kt5_hier_comp_dac.rs"]
mod kt5_hier_comp_dac;
#[path = "suite_l1_core/kt7_sar_zoom.rs"]
mod kt7_sar_zoom;
#[path = "suite_l1_core/large_cap_pex.rs"]
mod large_cap_pex;
#[path = "suite_l1_core/mutual_transient.rs"]
mod mutual_transient;
#[path = "suite_l1_core/n1_sync_invariance.rs"]
mod n1_sync_invariance;
#[path = "suite_l1_core/n4_diagnosis.rs"]
mod n4_diagnosis;
#[path = "suite_l1_core/passive_core.rs"]
mod passive_core;
#[path = "suite_l1_core/phase1_nonlinear.rs"]
mod phase1_nonlinear;
#[path = "suite_l1_core/pwm_dac_rc.rs"]
mod pwm_dac_rc;
#[path = "suite_l1_core/robust_mna.rs"]
mod robust_mna;
#[path = "suite_l1_core/soa_batch.rs"]
mod soa_batch;
#[path = "suite_l1_core/solver_regressions.rs"]
mod solver_regressions;
#[path = "suite_l1_core/spice_file.rs"]
mod spice_file;
#[path = "suite_l1_core/thermal_dae.rs"]
mod thermal_dae;
#[path = "suite_l1_core/transient_accuracy.rs"]
mod transient_accuracy;
#[path = "suite_l1_core/transient_dynamics.rs"]
mod transient_dynamics;
#[path = "suite_l1_core/transient_lte.rs"]
mod transient_lte;
#[path = "suite_l1_core/transient_mismatch.rs"]
mod transient_mismatch;
#[path = "suite_l1_core/workspace_lockfiles.rs"]
mod workspace_lockfiles;
#[path = "suite_l1_core/x6_prove.rs"]
mod x6_prove;
