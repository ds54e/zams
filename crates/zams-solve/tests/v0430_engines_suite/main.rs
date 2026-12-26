//! Solver engine regressions. Filter by the original target name, for example
//! `cargo test -p zams-solve --test v0430_engines_suite v0430_batched_mc_8lane::`.

mod v0430_batched_mc_8lane;
mod v0430_d0_d1_and_woodbury_telemetry;
mod v0430_d1_speculative_ax;
mod v0430_envelope_following_pmic;
mod v0430_finfet_rf_lane8_simd;
mod v0430_hb_coupled_precond_gcrodr;
mod v0430_high_sigma_audited;
mod v0430_m6_coarse_parareal;
mod v0430_modal_twiss_cert_mx;
mod v0430_multi_pdk_readiness;
mod v0430_nested_dissection_ordering;
mod v0430_sampled_clique_schur;
mod v0430_sprim_passive_rlc;
mod v0430_stale_lu_gmres_l2k;
mod v0430_wide_touchstone_128p;
