//! Read-only evidence from the assembled Newton system. Never restamp a
//! device, change a limiter or run another solve to explain a failure.
use super::{Circuit, Equation, Matrix, Workspace};
use crate::Method;
use std::sync::{Arc, Mutex};

#[derive(Clone, Debug)]
pub struct FailureRow {
    pub equation_index: usize,
    pub name: String,
    pub residual: f64,
    pub dx: Option<f64>,
    pub ratio: f64,
}

#[derive(Clone, Copy, Debug)]
pub enum RankFailure {
    Structural,
    Pivot,
    Conditioning,
    BackwardError,
    PhysicalDrift,
}

#[derive(Clone, Debug)]
pub struct RankProbe {
    pub size: usize,
    pub rcond: f64,
    pub tau: f64,
    pub weak_rank: bool,
    pub weak_tie: bool,
    pub grounded: bool,
    pub wire: bool,
    pub unresolved_cut: bool,
    pub failure: Option<RankFailure>,
    pub reduced: Option<(usize, f64)>,
    /// Representative original MNA coordinates, before ordering.
    pub row: usize,
    pub column: usize,
}

#[derive(Clone, Debug)]
pub enum DcOutcome {
    GenerationFail(String),
    PhysicalResidual,
    CleanStepFail(&'static str),
    RankReject(RankProbe),
    RankPass(RankProbe),
    Continuation,
    Accepted,
}

#[derive(Clone, Debug)]
pub struct DcAttempt {
    pub attempt_stage: usize,
    pub iterations: usize,
    pub shunt: f64,
    pub series: bool,
    pub junction_gmin: f64,
    pub outcome: DcOutcome,
    pub coordinates: Option<(String, String)>,
}

#[derive(Clone, Debug, Default)]
pub struct FailureReport {
    pub t: f64,
    pub dt: f64,
    pub method: Option<Method>,
    /// Stage of the recorded DC attempt, using the numbering in DcStats.
    pub dc_stage: Option<usize>,
    pub dc_attempts: Vec<DcAttempt>,
    pub breakpoint: Option<f64>,
    pub newton_iterations: usize,
    pub limiting: bool,
    pub clamps: Vec<String>,
    pub rows: Vec<FailureRow>,
}

#[derive(Debug, Default)]
struct Evidence {
    report: FailureReport,
    // Preserve the direct failure named in the final DC diagnostic while
    // the portfolio tries alternative continuations.
    direct: bool,
}

/// A passive handle survives ownership transfer into Simulator::new, even
/// when no simulator is returned. Independent workers never publish here.
#[derive(Clone, Debug, Default)]
pub struct FailureCapture(Arc<Mutex<Evidence>>);

impl Circuit {
    /// Continue collecting on an independently assembled bias in a DC sweep.
    pub fn set_failure_capture(&mut self, capture: &FailureCapture) {
        self.forensics = Some(capture.clone());
    }

    pub fn failure_capture(&self) -> Option<&FailureCapture> {
        self.forensics.as_ref()
    }
}

impl FailureCapture {
    pub fn report(&self) -> FailureReport {
        self.0.lock().unwrap().report.clone()
    }

    pub(super) fn record(
        &self,
        c: &Circuit,
        stage: usize,
        terms: super::DcTerms,
        outcome: DcOutcome,
    ) {
        let coordinates = match &outcome {
            DcOutcome::RankReject(p) | DcOutcome::RankPass(p) => Some((
                c.diagnostic_row_name(p.row),
                c.diagnostic_row_name(p.column),
            )),
            _ => None,
        };
        let item = DcAttempt {
            attempt_stage: stage,
            iterations: c.dc_stats().iterations,
            shunt: terms.g,
            series: terms.series_gmin,
            junction_gmin: c.core.gmin,
            outcome,
            coordinates,
        };
        self.0.lock().unwrap().report.dc_attempts.push(item);
    }

    pub(super) fn begin_dc(&self, stage: Option<usize>) {
        let mut data = self.0.lock().unwrap();
        let attempts = stage.map(|_| std::mem::take(&mut data.report.dc_attempts));
        *data = Evidence::default();
        data.report.dc_attempts = attempts.unwrap_or_default();
        data.report.dc_stage = stage;
    }

    pub(super) fn append(&self, lane: &Self) {
        self.0
            .lock()
            .unwrap()
            .report
            .dc_attempts
            .append(&mut lane.0.lock().unwrap().report.dc_attempts);
    }

    pub(super) fn direct_failure(&self) {
        self.0.lock().unwrap().direct = true;
    }

    pub(crate) fn trial(&self, end: f64, dt: f64, method: Method, breakpoint: Option<f64>) {
        let mut data = self.0.lock().unwrap();
        data.direct = false;
        let r = &mut data.report;
        r.t = end;
        r.dt = dt;
        r.method = Some(method);
        r.breakpoint = breakpoint;
        r.newton_iterations = 0;
        r.limiting = false;
        r.rows.clear();
        r.clamps.clear();
    }

    pub(crate) fn method(&self, method: Method) {
        self.0.lock().unwrap().report.method = Some(method);
    }

    // Sample before LU or a watchdog can overwrite rhs. In delta form rhs
    // is -F(x). In absolute form the physical residual is A*x - rhs.
    pub(super) fn stamp(
        &self,
        c: &Circuit,
        w: &Workspace,
        eq: Equation,
        t: f64,
        x: &[f64],
        delta: bool,
    ) {
        let mut data = self.0.lock().unwrap();
        if data.direct {
            return;
        }
        let r = &mut data.report;
        r.t = t;
        r.newton_iterations += 1;
        r.limiting = w.limited
            || w.jacobian_corrected
            || w.native.as_ref().is_some_and(|n| n.has_limit_correction());
        r.clamps.clear();
        if let Equation::Dc(terms) = eq {
            r.clamps.extend(
                terms
                    .clamps(c)
                    .map(|(node, _)| c.diagnostic_row_name(node.0)),
            );
        } else if let Some(rows) = &c.rail_rows {
            r.clamps
                .extend(rows.iter().map(|&i| c.diagnostic_row_name(i)));
        }
        let (matrix, rhs) = w.system(eq);
        Self::rank(r, c, matrix, rhs, x, delta);
    }

    // A cached solve bypasses ordinary Newton assembly. Its checked matrix
    // and current absolute RHS are still available if LTE rejects the step.
    pub(super) fn linear(&self, c: &Circuit, w: &Workspace, t: f64, x: &[f64], y: &[f64]) {
        let Some(matrix) = w.sparse.linear_matrix() else {
            return;
        };
        let mut data = self.0.lock().unwrap();
        if data.direct {
            return;
        }
        let r = &mut data.report;
        r.t = t;
        r.newton_iterations += 1;
        Self::rank(r, c, matrix, &w.rhs, x, false);
        Self::update(r, x, y);
    }

    fn rank(
        r: &mut FailureReport,
        c: &Circuit,
        matrix: &Matrix,
        rhs: &[f64],
        x: &[f64],
        delta: bool,
    ) {
        r.rows.clear();
        let score = |v: f64| if v.is_nan() { f64::INFINITY } else { v.abs() };
        for (i, &b) in rhs.iter().enumerate().take(x.len()) {
            let residual = if delta {
                -b
            } else {
                matrix.row(i).iter().map(|&(j, a)| a * x[j]).sum::<f64>() - b
            };
            // Visit equations in index order and insert after ties, including
            // zero rows on a rank-deficient system with a zero right hand side.
            let at = r
                .rows
                .partition_point(|row| score(row.residual) >= score(residual));
            if at < 5 {
                if r.rows.len() == 5 {
                    r.rows.pop();
                }
                let atol = if c.source_branch(i) {
                    c.core.tolerances[2]
                } else {
                    c.transient_residual_atol(i)
                };
                r.rows.insert(
                    at,
                    FailureRow {
                        equation_index: i,
                        name: String::new(),
                        residual,
                        dx: None,
                        ratio: residual.abs() / atol,
                    },
                );
            }
        }
    }

    pub(super) fn correction(&self, x: &[f64], y: &[f64]) {
        let mut data = self.0.lock().unwrap();
        if !data.direct {
            Self::update(&mut data.report, x, y);
        }
    }

    fn update(r: &mut FailureReport, x: &[f64], y: &[f64]) {
        for row in &mut r.rows {
            let i = row.equation_index;
            row.dx = Some(y[i] - x[i]);
        }
    }

    #[cold]
    pub(crate) fn label(&self, c: &Circuit) {
        let mut data = self.0.lock().unwrap();
        for row in &mut data.report.rows {
            if row.name.is_empty() {
                row.name = c.diagnostic_row_name(row.equation_index);
            }
        }
    }
}
