//! Compatibility for consumers of concrete Gilbert–Peierls factors.
//! HB Floquet takes a borrowed factor, LDO and saltation store owned
//! factors, and the periodic and thermal tapes convert them to StoredLu.
//! Keep their entry points separate from the HELIX adjoint sweeps.
use super::{matrix_csc, same_pattern, template, StageCsc, Templates};
use crate::linear::Matrix;
use crate::sparse_lu::{CscPattern, GpLu, SparseLuBackend};
use crate::{Node, Result};

// A streaming sweep only needs the most recent numeric factors.
pub(crate) struct PencilLu {
    stage: StageCsc,
    cached: Option<(CscPattern, GpLu)>,
}

impl PencilLu {
    pub(crate) fn new() -> Self {
        Self {
            stage: StageCsc::new(),
            cached: None,
        }
    }

    pub(crate) fn last(&self) -> Option<&GpLu> {
        self.cached.as_ref().map(|(_, lu)| lu)
    }

    pub(crate) fn factor(&mut self, g: &Matrix, c: &Matrix, alpha: f64) -> Result<&GpLu> {
        let (pattern, values) = self.stage.pencil(g, c, alpha)?;
        // Zero crossings (including underflow in alpha*C) can change the
        // actual pattern even if the Jacobian stencils are frozen.
        if self
            .cached
            .as_ref()
            .is_none_or(|(p, _)| !same_pattern(p, pattern))
        {
            // Release the previous fill storage before allocating its replacement.
            self.cached = None;
            self.cached = Some((pattern.clone(), GpLu::analyze(pattern)?));
        }
        let (_, lu) = self.cached.as_mut().unwrap();
        // Reuse the numeric buffers, but search for fresh pivots at every phase.
        lu.factor(values)?;
        Ok(lu)
    }
}

// Compatibility for the stored-factor and saltation APIs.
pub(crate) struct LuTemplatePool {
    pub(super) templates: Templates<GpLu>,
    stage: StageCsc,
}

impl LuTemplatePool {
    pub(crate) fn new() -> Self {
        Self {
            templates: Templates::new(),
            stage: StageCsc::new(),
        }
    }

    pub(crate) fn linearize(
        &mut self,
        flow: &Matrix,
        charge: &Matrix,
        alpha: f64,
        clamps: &[Node],
    ) -> Result<GpLu> {
        self.stage.assemble(flow, charge, alpha, clamps)?;
        let (_, plan) = template(&mut self.templates, &self.stage.pattern, GpLu::analyze)?;
        let mut lu = plan.new_workspace()?;
        lu.factor(&self.stage.values)?;
        Ok(lu)
    }
}

pub(super) fn factor_fresh(pattern: &CscPattern, values: &[f64]) -> Result<GpLu> {
    let mut lu = GpLu::analyze(pattern)?;
    lu.factor(values)?;
    Ok(lu)
}

pub(crate) fn factor(a: &Matrix) -> Result<GpLu> {
    let (pattern, values) = matrix_csc(a);
    factor_fresh(&pattern, &values)
}
