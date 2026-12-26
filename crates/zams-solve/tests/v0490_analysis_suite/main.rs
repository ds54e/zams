//! Linear solves, frequency-domain analyses and sensitivities.
//!
//! For paired benchmarks, copy the individual module to the reference
//! checkout's tests directory as a standalone target. Child processes use
//! two exact filters to match either the standalone name or its path here.

mod v0490_adjoint_cell_turbo;
mod v0490_adjoint_monodromy_diagnosis_turbo;
mod v0490_adjoint_sens_turbo;
mod v0490_condense_turbo;
mod v0490_hb_envelope_arnoldi_turbo;
mod v0490_hb_pnoise_pac_turbo;
mod v0490_lanczos3d_turbo;
mod v0490_linear_turbo;
mod v0490_modal_condense_turbo;
mod v0490_monodromy_turbo;
mod v0490_passive_passivity_linalg_turbo;
mod v0490_passive_rlgc_turbo;
mod v0490_port_sparam_turbo;
mod v0490_profiling_grid_turbo;
mod v0490_shooting_noise_pstb_turbo;
mod v0490_sparse_ldl_triplets_transpose_turbo;
