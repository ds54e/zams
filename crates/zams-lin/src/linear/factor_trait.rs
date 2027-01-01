//! Canonical two-layer sparse direct solver abstraction for PEX P0 leaves.
//!
//! The symbolic layer analyses sparsity once and is shareable via `Arc`.
//! The numeric layer owns per-thread scratch and performs refactor + solve.
//! Both layers are decoupled so a single `Arc<Plan>` can back many numeric
//! workers without redoing ordering, elimination tree or pattern work.

use super::ldl_railless::LdlFactor;

/// Typed failure modes shared by every direct-solver backend.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FactorError {
    /// Pivot too small (relative to running max) or non-positive on SPD input.
    SingularPivot { col: usize, pivot: f64 },
    /// NaN / Inf propagated into pivot or scratch at column `col`.
    NonFinite { col: usize },
    /// Dimension of RHS or value array does not match the symbolic plan.
    DimMismatch,
    /// Pattern referenced by numeric values does not match the symbolic plan.
    SymbolicMismatch,
    /// Requested backend not available (e.g. External without feature).
    BackendUnavailable,
}

/// Opt-in backend selector. `External` is strictly user-driven; `Auto`
/// resolves to the in-tree deterministic solver family and never silently
/// routes to an external dependency.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum BackendSelection {
    #[default]
    Auto,
    External,
}

/// Immutable symbolic analysis shareable across threads via `Arc`.
pub trait SymbolicFactor<T>: Send + Sync {
    fn dim(&self) -> usize;
    fn factor_nnz(&self) -> usize;
    fn fingerprint(&self) -> u64;
}

/// Per-thread numeric workspace; one per worker, never aliased.
pub trait NumericFactor<T>: Send {
    fn refactor(&mut self, values: &[T]) -> Result<(), FactorError>;
    fn solve_in_place(&self, rhs: &mut [T]) -> Result<(), FactorError>;
    fn solve_multi(&self, rhss: &mut [&mut [T]]) -> Result<(), FactorError>;
}

/// Enum-dispatched facade. Extending the direct-solver family (e.g. sparse
/// LU) only adds a variant; no dynamic vtable crosses the hot path.
pub enum DirectSolver {
    Ldl(LdlFactor),
}

impl DirectSolver {
    #[inline]
    pub fn fingerprint(&self) -> u64 {
        match self {
            Self::Ldl(f) => <LdlFactor as SymbolicFactor<f64>>::fingerprint(f),
        }
    }
    #[inline]
    pub fn dim(&self) -> usize {
        match self {
            Self::Ldl(f) => <LdlFactor as SymbolicFactor<f64>>::dim(f),
        }
    }
    #[inline]
    pub fn factor_nnz(&self) -> usize {
        match self {
            Self::Ldl(f) => <LdlFactor as SymbolicFactor<f64>>::factor_nnz(f),
        }
    }
    #[inline]
    pub fn refactor(&mut self, values: &[f64]) -> Result<(), FactorError> {
        match self {
            Self::Ldl(f) => NumericFactor::refactor(f, values),
        }
    }
    #[inline]
    pub fn solve_in_place(&self, rhs: &mut [f64]) -> Result<(), FactorError> {
        match self {
            Self::Ldl(f) => NumericFactor::solve_in_place(f, rhs),
        }
    }
    #[inline]
    pub fn solve_multi(&self, rhss: &mut [&mut [f64]]) -> Result<(), FactorError> {
        match self {
            Self::Ldl(f) => NumericFactor::solve_multi(f, rhss),
        }
    }
}
