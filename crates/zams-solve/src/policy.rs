pub(crate) const HB_MAX_STEPS: usize = 32;
pub(crate) const HB_MAX_HALVINGS: usize = 12;
pub(crate) const HB_ARMIJO: f64 = 1e-4;
pub(crate) const HB_GROWTH_TOL: f64 = 1e-9;
pub(crate) const PARTITION_MIN_N: usize = 100_000;
pub(crate) use zams_lin::policy::{BACKWARD_LIMIT, LDL_PIVOT_TOL, LU_PIVOT_TOL, RELATIVE_LIMIT};
