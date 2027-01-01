//! Real stage factors shared by forward tangents and reverse adjoints.
use super::{matrix_csc, same_pattern, template, StageCsc, Templates};
use crate::linear::{
    all_finite, check_live_rank_with_policy, rank_threshold, two_sum, Matrix, RankPolicy,
};
use crate::sparse_lu::{same_stamp, CscPattern, HelixLu, Symbolic};
use crate::{error, Circuit, Node, Result};
use std::sync::Arc;

pub(crate) struct AdjointPool {
    pub(super) templates: Templates<Arc<Symbolic>>,
    stage: StageCsc,
    rank_work: Vec<f64>,
    workers: usize,
}

impl AdjointPool {
    pub(crate) fn new(workers: usize) -> Self {
        Self {
            templates: Templates::new(),
            stage: StageCsc::new(),
            rank_work: Vec::new(),
            workers,
        }
    }

    pub(crate) fn linearize(
        &mut self,
        flow: &Matrix,
        charge: &Matrix,
        alpha: f64,
        clamps: &[Node],
    ) -> Result<AdjointLu> {
        self.stage.assemble(flow, charge, alpha, clamps)?;
        #[cfg(test)]
        if super::tests::BASELINE.get() {
            return AdjointLu::factor(&super::tests::baseline_matrix(flow, charge, alpha, clamps));
        }
        self.factor()
    }

    // Streaming sweeps own one workspace per implicit stage. Even a frozen
    // Jacobian can change pattern when alpha * Q crosses zero.
    pub(crate) fn reuse(
        &mut self,
        flow: &Matrix,
        charge: &Matrix,
        alpha: f64,
        previous: Option<Arc<AdjointLu>>,
    ) -> Result<Arc<AdjointLu>> {
        self.stage.assemble(flow, charge, alpha, &[])?;
        if let Some(mut lu) = previous.filter(|p| same_pattern(&p.pattern, &self.stage.pattern)) {
            if same_stamp(lu.values(), &self.stage.values) {
                return Ok(lu);
            }
            // A reverse sweep can recycle its numeric storage. An earlier
            // monodromy step may still hold this factor for later solves.
            if let Some(unique) = Arc::get_mut(&mut lu) {
                unique.install(&self.stage.values, &mut self.rank_work)?;
                return Ok(lu);
            }
        }
        self.factor().map(Arc::new)
    }

    pub(super) fn factor_matrix(&mut self, a: &Matrix) -> Result<AdjointLu> {
        #[cfg(test)]
        if super::tests::BASELINE.get() {
            return AdjointLu::factor(a);
        }
        // Projections already have their final pattern, including explicit zeros.
        (self.stage.pattern, self.stage.values) = matrix_csc(a);
        self.factor()
    }

    fn factor(&mut self) -> Result<AdjointLu> {
        let (p, plan) = template(
            &mut self.templates,
            &self.stage.pattern,
            HelixLu::adjoint_plan,
        )?;
        let mut lu = AdjointLu::new(p.clone(), plan.clone(), self.workers);
        lu.install(&self.stage.values, &mut self.rank_work)?;
        Ok(lu)
    }

    pub(crate) fn initial_dc(&mut self, c: &Circuit, t: f64, x: &[f64]) -> Result<AdjointLu> {
        let (f, q) = c.jacobians(t, x)?;
        self.linearize(&f, &q, 0., c.dc_clamps())
    }
}

pub(crate) struct AdjointLu {
    pub(super) helix: HelixLu,
    pattern: Arc<CscPattern>,
    pivoted_values: Vec<f64>,
    verify: bool,
}

impl AdjointLu {
    fn new(pattern: Arc<CscPattern>, plan: Arc<Symbolic>, workers: usize) -> Self {
        Self {
            helix: HelixLu::from_newton_plan(plan, workers),
            pattern,
            pivoted_values: Vec::new(),
            verify: false,
        }
    }

    pub(crate) fn factor(a: &Matrix) -> Result<Self> {
        let (pattern, values) = matrix_csc(a);
        let plan = HelixLu::adjoint_plan(&pattern)?;
        let mut lu = Self::new(Arc::new(pattern), plan, 1);
        lu.install(&values, &mut Vec::new())?;
        Ok(lu)
    }

    // DC sensitivity equilibrates the stamp before factorization. Estimate
    // its condition in those units, but leave rank and reference restoration
    // to the caller, which has the original circuit equations.
    pub(crate) fn factor_scaled_dc(
        pattern: CscPattern,
        values: &[f64],
        workers: usize,
    ) -> Result<(Self, f64, bool)> {
        let n = pattern.n;
        let plan = HelixLu::adjoint_plan(&pattern)?;
        let mut lu = Self::new(Arc::new(pattern), plan, workers);
        lu.factor_numeric(values)?;
        let condition = lu.helix.estimate_kappa_1(values);
        let rank_warning = n > 0
            && (lu.helix.rank_warning(n)
                || !condition.is_finite()
                || condition * rank_threshold(n) >= 1.);
        Ok((lu, condition, rank_warning))
    }

    // Transfer the clean DC tangent once. Retain the residual pattern
    // whenever the original real solve would require verification.
    pub(crate) fn into_bias_factor(
        self,
        matrix: &Matrix,
    ) -> Result<(crate::linear::SparseFactor, Option<Arc<CscPattern>>)> {
        let values = self.values().to_vec();
        let factor = crate::linear::SparseFactor::from_equilibrated(
            matrix,
            &self.pattern,
            self.helix,
            values,
        )?;
        Ok((factor, self.verify.then_some(self.pattern)))
    }

    // Check both lanes of an already solved complex RHS. Only a failed
    // backward-error check calls for a correction through the same LU.
    pub(crate) fn verify_bias(
        pattern: &CscPattern,
        factor: &crate::linear::SparseFactor,
        b: &[f64],
        solution: &mut [crate::Complex64],
        lane: fn(&mut crate::Complex64) -> &mut f64,
        work: &mut Vec<f64>,
    ) -> Result<()> {
        let n = pattern.n;
        work.resize(5 * n, 0.);
        let (x, scratch) = work.split_at_mut(n);
        for (v, z) in x.iter_mut().zip(solution.iter_mut()) {
            *v = *lane(z);
        }
        Self::refine::<true>(
            pattern,
            factor.equilibrated_values(),
            b,
            x,
            scratch,
            |r, temp| {
                factor.solve_transpose(r, temp);
                if !all_finite(r) {
                    return Err(error("non-finite adjoint solve"));
                }
                Ok(())
            },
        )?;
        for (z, &v) in solution.iter_mut().zip(x.iter()) {
            *lane(z) = v;
        }
        Ok(())
    }

    // Transfer the primal factors, including pivoted retries. The DAE
    // transpose must pass exactly the same residual checks as apply().
    pub(crate) fn solve_dae_transpose(
        self,
        matrix: &Matrix,
        values: Vec<f64>,
        assembly: &crate::dae_ir::Assembly,
        rhs: &mut [f64],
        work: &mut Vec<f64>,
    ) -> Result<()> {
        let factor = crate::linear::SparseFactor::from_equilibrated(
            matrix,
            &self.pattern,
            self.helix,
            values,
        )?;
        Self::apply_with::<true>(
            &self.pattern,
            factor.equilibrated_values(),
            self.verify,
            rhs,
            work,
            |x, scratch| crate::dae_ir::adjoint::dc_transpose(&factor, assembly, x, scratch),
        )
    }

    pub(crate) fn plan_metadata(&self) -> crate::sparse_lu::LuPlanMetadata {
        self.helix.plan_metadata()
    }

    fn values(&self) -> &[f64] {
        self.helix.unscaled_input().unwrap_or(&self.pivoted_values)
    }

    fn factor_numeric(&mut self, values: &[f64]) -> Result<()> {
        if !all_finite(values) {
            return Err(error("non-finite adjoint Jacobian"));
        }
        // A new stage must reconsider pivots. HELIX retries rejected static
        // pivots internally and propagates failure of the pivoted factor.
        self.helix.factor(values)?;
        // Static plans retain unscaled CSC coefficients. On a pivoted
        // retry the static input can be stale, so keep the original stamp.
        let pivoted = !self.helix.has_unscaled_input();
        if pivoted {
            self.pivoted_values.clear();
            self.pivoted_values.extend_from_slice(values);
        }
        // Only a known full pivot ratio can skip residual verification.
        let full_pivots = self.helix.stats().min_pivot_ratio >= 1.;
        self.verify = pivoted || !full_pivots;
        Ok(())
    }

    fn install(&mut self, values: &[f64], rank_work: &mut Vec<f64>) -> Result<()> {
        self.factor_numeric(values)?;
        let p = &self.pattern;
        let n = p.n;
        rank_work.clear();
        rank_work.resize(2 * n, 0.);
        let (diagonal, queue) = rank_work.split_at_mut(n);
        let warning =
            self.helix.rank_warning(n) || p.weak_reference_warning(values, diagonal, queue);
        if warning {
            // A rounded nonzero pivot can survive on a floating island.
            // Verify rank even for an identically zero objective.
            let mut live = Matrix::new(n);
            for (j, col) in p.col_ptr.windows(2).enumerate() {
                for s in col[0]..col[1] {
                    live.add(p.row_idx[s], j, values[s]);
                }
            }
            check_live_rank_with_policy(&live, RankPolicy::Adjoint)?;
            self.verify = true;
        }
        Ok(())
    }

    pub(crate) fn solve(&self, rhs: &mut [f64], work: &mut Vec<f64>) -> Result<()> {
        self.apply::<false>(rhs, work)
    }

    pub(crate) fn solve_transpose(&self, rhs: &mut [f64], work: &mut Vec<f64>) -> Result<()> {
        self.apply::<true>(rhs, work)
    }

    fn apply<const TRANSPOSE: bool>(&self, rhs: &mut [f64], work: &mut Vec<f64>) -> Result<()> {
        Self::apply_with::<TRANSPOSE>(
            &self.pattern,
            self.values(),
            self.verify,
            rhs,
            work,
            |x, scratch| {
                if TRANSPOSE {
                    self.helix.solve_transpose(x, scratch);
                } else {
                    self.helix.solve(x, scratch);
                }
                if !all_finite(x) {
                    return Err(error("non-finite adjoint solve"));
                }
                Ok(())
            },
        )
    }

    fn apply_with<const TRANSPOSE: bool>(
        pattern: &CscPattern,
        values: &[f64],
        verify: bool,
        rhs: &mut [f64],
        work: &mut Vec<f64>,
        solve: impl Fn(&mut [f64], &mut [f64]) -> Result<()>,
    ) -> Result<()> {
        let n = pattern.n;
        if rhs.len() != n || !all_finite(rhs) {
            return Err(error("invalid adjoint right hand side"));
        }
        let len = if verify { 5 * n } else { n };
        if work.len() < len {
            work.resize(len, 0.);
        }
        if !verify {
            return solve(rhs, &mut work[..n]);
        }
        let (b, scratch) = work[..len].split_at_mut(n);
        b.copy_from_slice(rhs);
        solve(rhs, &mut scratch[..n])?;
        Self::refine::<TRANSPOSE>(pattern, values, b, rhs, scratch, solve)
    }

    fn refine<const TRANSPOSE: bool>(
        pattern: &CscPattern,
        values: &[f64],
        b: &[f64],
        rhs: &mut [f64],
        work: &mut [f64],
        solve: impl Fn(&mut [f64], &mut [f64]) -> Result<()>,
    ) -> Result<()> {
        let n = pattern.n;
        let (scratch, extra) = work.split_at_mut(n);
        let (r, extra) = extra.split_at_mut(n);
        let (scale, row_max) = extra.split_at_mut(n);
        // Check componentwise backward error in original coordinates. The
        // triangular scratch doubles as the low part of each residual sum.
        let cutoff = 1000. * n as f64 * f64::EPSILON;
        for attempt in 0..=2 {
            let x_max = rhs.iter().map(|x| x.abs()).fold(0., f64::max);
            r.copy_from_slice(b);
            scratch.fill(0.);
            row_max.fill(0.);
            for (d, &v) in scale.iter_mut().zip(b.iter()) {
                *d = v.abs();
            }
            for (j, col) in pattern.col_ptr.windows(2).enumerate() {
                for s in col[0]..col[1] {
                    let i = pattern.row_idx[s];
                    let (row, x) = if TRANSPOSE { (j, rhs[i]) } else { (i, rhs[j]) };
                    let a = -values[s];
                    let term = a * x;
                    let (hi, lo) = two_sum(r[row], term);
                    r[row] = hi;
                    scratch[row] += lo + a.mul_add(x, -term);
                    scale[row] += term.abs();
                    row_max[row] = row_max[row].max(a.abs());
                }
            }
            let mut ok = true;
            for i in 0..n {
                r[i] += scratch[i];
                let mut d = scale[i];
                if !r[i].is_finite() || !d.is_finite() {
                    return Err(error("non-finite adjoint residual"));
                }
                // Arioli–Demmel–Duff: a row touching only near-zero solution
                // entries can have a denominator made entirely of roundoff.
                // Allow absolute underflow even if the relative bound vanishes.
                let ax = row_max[i] * x_max;
                if d < cutoff * (ax + b[i].abs()) {
                    d += ax;
                }
                ok &= r[i].abs() <= 1e-12 * d + 8. * f64::MIN_POSITIVE;
            }
            if ok {
                return Ok(());
            }
            if attempt < 2 {
                solve(r, scratch)?;
                for (x, &dx) in rhs.iter_mut().zip(r.iter()) {
                    *x += dx;
                }
            }
        }
        Err(error("adjoint solve failed residual check"))
    }
}

#[cfg(test)]
#[test]
fn adjoint_pad_requires_resolved_reciprocal_conductances() -> Result<()> {
    // #2128. Two 1 pS shunts, one to ground and one to an ideal supply.
    let wire = |resistances: [f64; 3]| {
        let mut pad = Matrix::new(6);
        pad.add(0, 1, 1.);
        pad.add(1, 0, 1.);
        for (i, r) in (2..5).zip(resistances) {
            let g = r.recip();
            pad.add(i, i, g);
            pad.add(i + 1, i + 1, g);
            pad.add(i, i + 1, -g);
            pad.add(i + 1, i, -g);
        }
        pad.add(0, 0, 1e-12);
        pad.add(0, 5, -1e-12);
        pad.add(5, 0, -1e-12);
        pad
    };
    for resistances in [[0.1; 3], [0.05, 0.3, 0.1]] {
        let mut pad = wire(resistances);
        // The middle diagonals can round in either direction. They
        // cannot ground the wire without a resolved shunt.
        assert!(AdjointLu::factor(&pad).is_err());
        pad.add(5, 5, 2e-12);
        let lu = AdjointLu::factor(&pad)?;
        assert!(lu.verify);
        let mut rhs = [0., 1., 0., 0., 0., 0.];
        lu.solve(&mut rhs, &mut Vec::new())?;
        assert!((rhs[5] / 0.5 - 1.).abs() < 0.005, "{rhs:?}");
        // Reject a real deficit even if the total shunt is positive.
        pad.add(3, 3, -1e-13);
        assert!(AdjointLu::factor(&pad).is_err());
        pad.add(3, 3, 1e-13);
        pad.add(3, 2, 1e-14);
        assert!(AdjointLu::factor(&pad).is_err());
    }
    // The local shunt survives at 10 mOhm, but its precision on the
    // scale of the whole wire is insufficient.
    for r in [0.01, 0.001] {
        let mut pad = wire([r; 3]);
        pad.add(5, 5, 2e-12);
        assert!(AdjointLu::factor(&pad).is_err());
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn issue_2307_floating_incidence_pivot_requires_unique_solution() -> Result<()> {
    // Keep the reserved zeros of the voltage block so AMD reaches the
    // incidence row before the final voltage. The null vector is (1,1,1,1,0).
    let pattern = CscPattern {
        n: 5,
        col_ptr: vec![0, 4, 8, 13, 18, 20],
        row_idx: vec![0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 2, 3],
    };
    let g = 1000.;
    #[rustfmt::skip]
    let mut values = [
        3. * g, -g, -2. * g, 0.,
        -g, 2. * g, -g, 0.,
        -2. * g, -g, 4. * g, -g, 1.,
        0., 0., -g, g, -1.,
        1., -1.,
    ];
    let plan = HelixLu::adjoint_plan(&pattern)?;
    let mut lu = AdjointLu::new(Arc::new(pattern), plan, 1);
    let mut work = Vec::new();
    let result = lu.install(&values, &mut work);
    assert!(!lu.helix.has_unscaled_input());
    // The raw triangular solve gives an exact zero residual. The adjoint
    // must still reject this factor because the solution is not unique.
    let mut rhs = [0.; 5];
    lu.helix.solve_transpose(&mut rhs, &mut [0.; 5]);
    assert_eq!(rhs, [0.; 5]);
    assert!(lu.helix.rank_warning(5));
    assert!(result.is_err());

    values[0] += 1.;
    lu.install(&values, &mut work)?;
    assert!(!lu.helix.rank_warning(5));
    Ok(())
}

#[cfg(test)]
#[test]
fn dc_relaxed_and_retried_pivots_verify_without_rank_warnings() -> Result<()> {
    // Both rows and columns are already equilibrated. The first pivot
    // is acceptable at 1/2 and forces a pivot search at 1/16.
    for (diagonal, pivoted) in [(0.5, false), (0.0625, true)] {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 2, 4],
            row_idx: vec![0, 1, 0, 1],
        };
        let values = [diagonal, 1., 1., diagonal];
        let (lu, condition, rank_warning) = AdjointLu::factor_scaled_dc(pattern, &values, 1)?;
        assert_eq!(!lu.helix.has_unscaled_input(), pivoted);
        assert!(condition <= 3. && !rank_warning);
        assert!(lu.verify);
        let mut rhs = [diagonal, 1.];
        lu.solve_transpose(&mut rhs, &mut Vec::new())?;
        assert_eq!(rhs, [1., 0.]);
    }
    Ok(())
}
