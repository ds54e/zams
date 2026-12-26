//! One compound step, with a single monolithic retry. The integrator owns
//! the device equations. This controller owns the signed charge ledger,
//! the acceptance certificate, state transaction and retry policy.
use super::{activity::ActivityProfile, vx_islands::Topology, CccPlan, Circuit, Node, GROUND};
use crate::linear::{self, all_finite, two_sum, Backend, Factorization, Matrix};
use crate::{error, ReducedPreset, Result, SimSnapshot, Simulator};
use std::sync::Arc;

const COOLDOWN: u8 = 8;

pub(super) fn balanced(residual: f64, transferred: f64) -> bool {
    residual.is_finite()
        && transferred.is_finite()
        && transferred >= 0.
        && residual.abs() <= 1e-12 * transferred
}

/// A saved point includes both blocks, integrator histories and limiters.
/// For owned models Clone must produce an independent image of all of them.
/// Live simulators use the native device-aware snapshot instead.
pub trait Checkpoint {
    type Image;
    fn save(&self) -> Result<Self::Image>;
    fn rewind(&mut self, mark: &Self::Image) -> Result<()>;
}

impl<S: Clone> Checkpoint for S {
    type Image = S;
    fn save(&self) -> Result<S> {
        Ok(self.clone())
    }
    fn rewind(&mut self, mark: &S) -> Result<()> {
        self.clone_from(mark);
        Ok(())
    }
}

impl Checkpoint for Simulator {
    type Image = Arc<SimSnapshot>;
    fn save(&self) -> Result<Self::Image> {
        self.snapshot()
    }
    fn rewind(&mut self, mark: &Self::Image) -> Result<()> {
        self.restore(mark)
    }
}

fn valid_matrix(a: &Matrix, n: usize) -> bool {
    a.dim() == n && (0..n).all(|i| a.row(i).iter().all(|&(j, v)| j < n && v.is_finite()))
}

// Compute the induced infinity norm by solving against the columns of
// A_SF in order. Never form either inverse or multiply separate norm bounds.
fn coupling(a: &Matrix, fast: usize, slow: usize, gamma: usize) -> Result<f64> {
    if !valid_matrix(a, fast + slow) {
        return Err(error("invalid CCC block Jacobian"));
    }
    // One-way RC ports have diagonal FF and SS. In the dense solver each
    // nonzero diagonal scales to magnitude [1, 2), so both blocks have full
    // rank. Still require every crossing to land on a listed slow port.
    if fast.max(slow) <= linear::DENSE_MAX
        && (0..a.dim()).all(|i| {
            a.get(i, i) != 0.
                && a.row(i).iter().all(|&(j, v)| {
                    i == j || v == 0. || (j < fast && (fast..fast + gamma).contains(&i))
                })
        })
    {
        return Ok(0.);
    }
    let mut ff = Matrix::new(fast);
    let mut ss = Matrix::new(slow);
    let mut driven = vec![false; fast];
    let mut reverse = false;
    for i in 0..a.dim() {
        for &(j, v) in a.row(i) {
            match (i < fast, j < fast) {
                (true, true) => ff.add(i, j, v),
                (false, false) => ss.add(i - fast, j - fast, v),
                _ if i.max(j) >= fast + gamma && v != 0. => {
                    return Err(error("unlisted CCC crossing"))
                }
                (true, false) => reverse |= v != 0.,
                (false, true) => driven[j] |= v != 0.,
            }
        }
    }
    let mut f = Factorization::new(&ff, &Backend::Auto)?;
    let mut s = Factorization::new(&ss, &Backend::Auto)?;
    if !reverse {
        return Ok(0.);
    }
    let mut norm = vec![0.; fast];
    let (mut rhs, mut x, mut y) = (Vec::new(), Vec::new(), Vec::new());
    for (j, connected) in driven.into_iter().enumerate() {
        if !connected {
            continue;
        }
        rhs.clear();
        rhs.extend((0..slow).map(|i| a.get(i + fast, j)));
        x = s.solve_into(&ss, &rhs, x)?.0;
        rhs.clear();
        rhs.extend((0..fast).map(|i| {
            a.row(i)
                .iter()
                .filter(|&&(k, _)| k >= fast)
                .map(|&(k, v)| v * x[k - fast])
                .sum::<f64>()
        }));
        y = f.solve_into(&ff, &rhs, y)?.0;
        for (sum, entry) in norm.iter_mut().zip(&y) {
            *sum += entry.abs();
        }
    }
    if !all_finite(&norm) {
        return Err(error("invalid CCC coupling"));
    }
    Ok(norm.into_iter().fold(0., f64::max))
}

#[derive(Default)]
struct Sum {
    main: f64,
    tail: f64,
}

impl Sum {
    fn add(&mut self, x: f64) {
        let (s, r) = two_sum(self.main, x);
        self.main = s;
        self.tail += r;
    }
    fn value(&self) -> f64 {
        self.main + self.tail
    }
}

#[derive(Default)]
pub struct FastWindow {
    /// Fast terminal storage change and provisional slow-side mean current,
    /// both positive for charge transferred from fast to slow.
    pub delta_q: Vec<f64>,
    pub slow_mean: Vec<f64>,
    elapsed: Sum,
    // Sample-major, with one entry per interface row.
    charges: Vec<f64>,
    predicted: Vec<f64>,
    gamma: usize,
}

impl FastWindow {
    /// Record every fast substep in time order, including its prediction.
    pub fn push(&mut self, h: f64, weight: f64, current: &[f64], predicted: &[f64]) -> Result<()> {
        if !h.is_finite()
            || h <= 0.
            || !weight.is_finite()
            || current.len() != self.gamma
            || predicted.len() != self.gamma
            || !all_finite(current)
            || !all_finite(predicted)
        {
            return Err(error("invalid fast CCC sample"));
        }
        self.elapsed.add(h);
        let wh = weight * h;
        self.charges.extend(current.iter().map(|&i| wh * i));
        self.predicted.extend_from_slice(predicted);
        Ok(())
    }

    fn reflux(&self, h: f64, workers: usize, transfers: &mut [Transfer]) -> Result<()> {
        let elapsed = self.elapsed.value();
        if self.charges.is_empty()
            || (elapsed - h).abs() > 8. * f64::EPSILON * h
            || !elapsed.is_finite()
            || transfers.len() != self.gamma
            || self.slow_mean.len() != self.gamma
            || self.delta_q.len() != self.gamma
        {
            return Err(error("incomplete CCC window"));
        }
        // Parallelize over interface rows only. The compensated sum within a
        // row always follows the integrator's sample order.
        linear::parallel_indexed_jobs(transfers.iter_mut(), workers.min(self.gamma), |j, row| {
            let mut flux = Sum::default();
            flux.add(self.delta_q[j]);
            row.volume = self.delta_q[j].abs();
            for &q in self.charges[j..].iter().step_by(self.gamma) {
                flux.add(q);
                row.volume += q.abs();
            }
            row.sent = flux.value();
            let provisional = h * self.slow_mean[j];
            flux.add(-provisional);
            row.correction = flux.value();
            row.rhs = provisional + row.correction;
            if !balanced(row.sent - row.rhs, row.volume) {
                return Err(error("unresolvable CCC charge correction"));
            }
            Ok(())
        })
    }
}

#[derive(Default)]
struct Transfer {
    sent: f64,
    volume: f64,
    correction: f64,
    rhs: f64,
}

/// Fill from the *refluxed* slow solution. The matrices are the slow
/// charge and flow Jacobians. Gamma occupies the leading slow rows.
pub struct SlowWindow {
    pub c: Matrix,
    pub g: Matrix,
    /// Independent KCL extraction of charge received by each slow port.
    pub received: Vec<f64>,
    /// Dense slow output at each fast sample time, including the endpoint.
    pub boundary: Vec<Vec<f64>>,
    /// Maximum normalized slow truncation error after injection.
    pub lte: f64,
}

#[derive(Default)]
struct SchurWork {
    rhs: Vec<f64>,
    correction: Vec<f64>,
    dense: linear::DenseScratch,
}

impl SlowWindow {
    fn schur_error(
        &mut self,
        h: f64,
        slow: usize,
        flux: &[Transfer],
        work: &mut SchurWork,
    ) -> Result<()> {
        if !valid_matrix(&self.c, slow) || !valid_matrix(&self.g, slow) {
            return Err(error("invalid CCC charge or flow Jacobian"));
        }
        // The slow callback is finished with C. Assemble C + hG in place.
        let a = &mut self.c;
        a.add_scaled(&self.g, h);
        work.rhs.clear();
        work.rhs.extend(flux.iter().map(|row| row.correction));
        work.rhs.resize(slow, 0.);
        // Solving the full slow system with zero interior RHS and restricting
        // to Gamma applies the inverse Schur complement, including fill-in.
        if !valid_matrix(a, slow) {
            return Err(error("nonfinite CCC Schur system"));
        }
        // A nonsingular bordered system alone does not prove that the
        // interior may be eliminated (e.g. an ideal voltage constraint).
        let boundary = flux.len();
        if slow > boundary {
            let mut interior = Matrix::new(slow - boundary);
            for i in boundary..slow {
                for &(j, v) in a.row(i) {
                    if j >= boundary {
                        interior.add(i - boundary, j - boundary, v);
                    }
                }
            }
            Factorization::new(&interior, &Backend::Auto)?;
        }
        let mut factor =
            Factorization::with_dense_scratch(a, &Backend::Auto, 1, true, &mut work.dense)?;
        work.correction = factor
            .solve_into(a, &work.rhs, std::mem::take(&mut work.correction))?
            .0;
        work.correction.truncate(boundary);
        work.dense.recycle(factor);
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rejection {
    Topology,
    Coupling,
    Fast,
    Charge,
    Slow,
    Schur,
    Prediction,
    Lte,
}

#[derive(Clone, Debug)]
pub struct StepReport {
    pub accepted_h: f64,
    pub compound: bool,
    pub rejected: Option<Rejection>,
    pub cooldown: u8,
    pub coupling: Option<f64>,
    pub transferred: f64,
    pub imbalance: f64,
    pub e_gamma: f64,
    pub prediction_error: f64,
    pub limit: f64,
}

pub struct MultiRate {
    fast: usize,
    slow: usize,
    gamma: usize,
    allowed: bool,
    // Side of every CCC in the native activity plan, 0 for an uninvolved CCC.
    sides: Vec<u8>,
    reltol: f64,
    vntol: f64,
    order: u8,
    workers: usize,
    cooldown: u8,
    window: FastWindow,
    flux: Vec<Transfer>,
    solved: SlowWindow,
    spare: Vec<Vec<f64>>,
    work: SchurWork,
}

// Callbacks can resize public vectors, even on an unsuccessful attempt.
fn reset_output(v: &mut Vec<f64>, n: usize) {
    v.clear();
    v.resize(n, f64::NAN);
}

impl Circuit {
    /// The condensed system is in fast, Gamma, slow-interior order.
    /// Include non-supply reference and decision nets in `protected`.
    /// A valid but inadmissible cut always takes the rollback path.
    pub fn ccc_multirate(
        &self,
        preset: &str,
        fast: &[Node],
        slow: &[Node],
        gamma: usize,
        protected: &[Node],
    ) -> Result<MultiRate> {
        if !matches!(preset, "mx" | "vx") || matches!(self.reduced_preset, Some(ReducedPreset::Ax))
        {
            return Err(error("CCC multi-rate requires mx or vx"));
        }
        if fast.is_empty() || gamma == 0 || gamma > slow.len() {
            return Err(error("invalid CCC cut dimensions"));
        }
        let mut t = Topology::new(self)?;
        // Fixed DC boundaries are already vetoed. Also protect conventional
        // reference labels even if the source has nonzero series impedance.
        for (name, row) in self.core.names.iter() {
            let leaf = name.rsplit('.').next().unwrap_or(name);
            if row.0 < t.can_cut.len()
                && (leaf.starts_with("vref")
                    || leaf.starts_with("ref_")
                    || matches!(leaf, "ref" | "refp" | "refn" | "reference"))
            {
                t.can_cut[row.0] = false;
            }
        }
        for &r in protected.iter().filter(|&&r| r != GROUND) {
            *t.can_cut
                .get_mut(r.0)
                .ok_or_else(|| error("unknown protected CCC row"))? = false;
        }
        let mut sides = vec![0; t.plan.partitions().len()];
        let mut used = vec![false; t.owner.len()];
        // Condensation can hide floating passive rows in any block, even
        // when neither side names a channel-connected component.
        let mut allowed = !t.floating_passive;
        for (rows, side) in [(fast, 1), (slow, 2)] {
            for &row in rows {
                if row == GROUND {
                    allowed = false;
                    continue;
                }
                let taken = used
                    .get_mut(row.0)
                    .ok_or_else(|| error("unknown CCC row"))?;
                if std::mem::replace(taken, true) {
                    return Err(error("duplicate CCC row"));
                }
                allowed &= t.can_cut[row.0];
                if let Some(id) = t.owner[row.0] {
                    let entry = &mut sides[id.index()];
                    allowed &= *entry == 0 || *entry == side;
                    *entry = side;
                }
            }
        }
        // A hidden contact on a selected CCC cannot bypass a protection
        // just because that contact was eliminated from the condensed rows.
        for (i, id) in t.owner.iter().enumerate() {
            if id.is_some_and(|p| sides[p.index()] != 0) {
                allowed &= t.can_cut[i];
            }
        }
        if !self.core.mos1_group.is_empty() {
            // MOS1 channels can join native groups. Project back by device
            // ordinal so a mixed circuit can use the native replay profile.
            let native = self.ccc_plan()?;
            sides = native
                .partitions()
                .iter()
                .map(|p| {
                    let first = native.devices(p.id())[0] as usize;
                    sides[t.plan.arena_partition_ids()[first]]
                })
                .collect();
        }
        let [reltol, _, vntol] = self.core.tolerances;
        Ok(MultiRate {
            fast: fast.len(),
            slow: slow.len(),
            gamma,
            allowed,
            sides,
            reltol,
            vntol,
            order: 1,
            workers: 1,
            cooldown: 0,
            window: FastWindow::default(),
            flux: (0..gamma).map(|_| Transfer::default()).collect(),
            solved: SlowWindow {
                c: Matrix::new(0),
                g: Matrix::new(0),
                received: Vec::new(),
                boundary: Vec::new(),
                lte: f64::NAN,
            },
            spare: Vec::new(),
            work: SchurWork::default(),
        })
    }
}

impl MultiRate {
    /// A measured wake domain may never be split by this cut. This can only
    /// further restrict the static gate. Use the profile from the same plan.
    pub fn constrain_activity(&mut self, profile: &ActivityProfile) -> Result<()> {
        let ids = profile.cluster_domains(CccPlan::TAU_VIOL)?;
        if ids.len() != self.sides.len() {
            return Err(error("incompatible CCC activity domains"));
        }
        let mut mask = vec![0; ids.len()];
        for (id, &side) in ids.into_iter().zip(&self.sides) {
            mask[id] |= side;
            self.allowed &= mask[id] != 3;
        }
        Ok(())
    }

    pub fn configure(&mut self, order: u8, workers: usize, reltol: f64, vntol: f64) -> Result<()> {
        if order == 0
            || workers == 0
            || !reltol.is_finite()
            || !vntol.is_finite()
            || reltol < 0.
            || vntol <= 0.
        {
            return Err(error("invalid CCC step control"));
        }
        self.order = order;
        self.workers = workers;
        self.reltol = reltol;
        self.vntol = vntol;
        Ok(())
    }

    fn attempt<S>(
        &mut self,
        state: &mut S,
        a: &Matrix,
        report: &mut StepReport,
        fast: impl FnOnce(&mut S, &mut FastWindow) -> Result<()>,
        slow: impl FnOnce(&mut S, &[f64], &mut SlowWindow) -> Result<()>,
    ) -> std::result::Result<(), Rejection> {
        let h = report.accepted_h;
        if !self.allowed {
            return Err(Rejection::Topology);
        }
        let norm =
            coupling(a, self.fast, self.slow, self.gamma).map_err(|_| Rejection::Coupling)?;
        report.coupling = Some(norm);
        if norm > 0.1 {
            return Err(Rejection::Coupling);
        }
        let window = &mut self.window;
        window.gamma = self.gamma;
        reset_output(&mut window.delta_q, self.gamma);
        reset_output(&mut window.slow_mean, self.gamma);
        window.elapsed = Sum::default();
        window.charges.clear();
        window.predicted.clear();
        fast(state, window).map_err(|_| Rejection::Fast)?;
        let flux = &mut self.flux;
        window
            .reflux(h, self.workers, flux)
            .map_err(|_| Rejection::Charge)?;
        let samples = window.charges.len() / self.gamma;
        let solved = &mut self.solved;
        solved.c = Matrix::new(self.slow);
        solved.g = Matrix::new(self.slow);
        solved.lte = f64::NAN;
        reset_output(&mut solved.received, self.gamma);
        if solved.boundary.len() > samples {
            self.spare.extend(solved.boundary.drain(samples..));
        }
        solved
            .boundary
            .resize_with(samples, || self.spare.pop().unwrap_or_default());
        for row in &mut solved.boundary {
            reset_output(row, self.gamma);
        }
        self.work.rhs.clear();
        self.work.rhs.extend(flux.iter().map(|q| q.rhs));
        // The slow solver sees the *integrated* RHS including delta Q, once.
        slow(state, &self.work.rhs, solved).map_err(|_| Rejection::Slow)?;
        if solved.received.len() != self.gamma
            || solved.boundary.len() != samples
            || solved
                .boundary
                .iter()
                .any(|v| v.len() != self.gamma || !all_finite(v))
        {
            return Err(Rejection::Slow);
        }
        solved
            .schur_error(h, self.slow, flux, &mut self.work)
            .map_err(|_| Rejection::Schur)?;
        let dv = &self.work.correction;
        let end = solved.boundary.last().unwrap();
        let mut charge_ok = true;
        let mut voltage_ok = true;
        let mut prediction_ok = true;
        for (j, q) in flux.iter().enumerate() {
            let residual = (q.sent - solved.received[j]).abs();
            report.imbalance += residual;
            report.transferred += q.volume;
            charge_ok &= balanced(residual, q.volume);
            let budget = 0.1 * (self.reltol * end[j].abs() + self.vntol);
            if !budget.is_finite() || budget <= 0. || !dv[j].is_finite() {
                return Err(Rejection::Schur);
            }
            report.limit = report.limit.max(budget);
            report.e_gamma = report.e_gamma.max(dv[j].abs());
            voltage_ok &= dv[j].abs() <= budget;
            let predictions = window.predicted[j..].iter().step_by(self.gamma);
            for (&predicted, actual) in predictions.zip(&solved.boundary) {
                let e = (predicted - actual[j]).abs();
                report.prediction_error = report.prediction_error.max(e);
                prediction_ok &= e <= budget;
            }
        }
        if !charge_ok || !balanced(report.imbalance, report.transferred) {
            return Err(Rejection::Charge);
        }
        if !voltage_ok {
            return Err(Rejection::Schur);
        }
        if !prediction_ok {
            return Err(Rejection::Prediction);
        }
        if !(0. ..=1.).contains(&solved.lte) {
            return Err(Rejection::Lte);
        }
        Ok(())
    }

    /// `a` is the proposed window's condensed block Jacobian. Every mutable
    /// quantity influencing the numerical trajectory must belong to `state`.
    /// The monolithic callback must either accept the requested step or fail.
    pub fn step<S: Checkpoint>(
        &mut self,
        state: &mut S,
        h: f64,
        a: &Matrix,
        fast: impl FnOnce(&mut S, &mut FastWindow) -> Result<()>,
        slow: impl FnOnce(&mut S, &[f64], &mut SlowWindow) -> Result<()>,
        monolithic: impl FnOnce(&mut S, f64) -> Result<()>,
    ) -> Result<StepReport> {
        if !h.is_finite() || h <= 0. {
            return Err(error("invalid CCC macro-step"));
        }
        let mark = state.save()?;
        let mut report = StepReport {
            accepted_h: h,
            compound: false,
            rejected: None,
            cooldown: 0,
            coupling: None,
            imbalance: 0.,
            transferred: 0.,
            e_gamma: 0.,
            limit: 0.,
            prediction_error: 0.,
        };
        if self.cooldown == 0 {
            match self.attempt(state, a, &mut report, fast, slow) {
                Ok(()) => {
                    report.compound = true;
                    return Ok(report);
                }
                Err(reason) => {
                    self.cooldown = COOLDOWN;
                    state.rewind(&mark)?;
                    report.rejected = Some(reason);
                    // No usable Schur estimate (including a static veto)
                    // takes the half-step cap, as does zero correction.
                    let factor = if report.e_gamma > 0. {
                        (0.9 * (report.limit / report.e_gamma)
                            .powf(1. / (f64::from(self.order) + 1.)))
                        .min(0.5)
                    } else {
                        0.5
                    };
                    report.accepted_h = h * factor;
                    if report.accepted_h <= 0. {
                        return Err(error("CCC retry underflow"));
                    }
                }
            }
        }
        if let Err(e) = monolithic(state, report.accepted_h) {
            state.rewind(&mark)?;
            return Err(e);
        }
        if report.rejected.is_none() {
            self.cooldown -= 1;
        }
        report.cooldown = self.cooldown;
        Ok(report)
    }
}

#[cfg(test)]
mod tests {
    use super::super::{RECONVERGENT_CMOS, THREE_INVERTERS};
    use super::*;
    use crate::{parse_netlist, CircuitBuilder, Config, Method, Mos1, MosType, Source};

    fn matrix(rows: &[&[f64]]) -> Matrix {
        let mut a = Matrix::new(rows.len());
        for (i, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a
    }

    fn two_blocks() -> Result<(Circuit, Node, Node)> {
        let mut b = CircuitBuilder::new();
        let [x, y] = ["x", "y"].map(|s| b.node(s));
        for n in [x, y] {
            b.resistor(n, GROUND, 1.);
            b.capacitor(n, GROUND, 1.);
        }
        b.resistor(x, y, 10.);
        Ok((b.build()?, x, y))
    }

    #[test]
    fn ccc_norm_is_full_product_and_schur_eliminates_interior() -> Result<()> {
        // Non-diagonal FF and SS. Two nonzero entries in one product
        // row are individually below 0.1 but jointly exceed it.
        let a = matrix(&[
            &[2., 1., 0.25, 0.],
            &[0., 1., 0., 0.],
            &[0.5, -0.5, 1.5, 1.],
            &[0., 0., 1., 2.],
        ]);
        assert!((coupling(&a, 2, 2, 1)? - 0.125).abs() < 1e-15);
        assert_eq!(coupling(&matrix(&[&[1., 0.1], &[1., 1.]]), 1, 1, 1)?, 0.1);
        assert!(coupling(&matrix(&[&[1., 0.], &[1., 0.]]), 1, 1, 1).is_err());
        assert!(coupling(&matrix(&[&[1., f64::NAN], &[1., 1.]]), 1, 1, 1).is_err());
        let mut slow = SlowWindow {
            c: matrix(&[&[1., 0.], &[0., 1.]]),
            g: matrix(&[&[2., -2.], &[-2., 2.]]),
            received: vec![],
            boundary: vec![],
            lte: 0.,
        };
        let mut work = SchurWork::default();
        slow.schur_error(
            0.5,
            2,
            &[Transfer {
                correction: 3.,
                ..Default::default()
            }],
            &mut work,
        )?;
        assert_eq!(work.correction, [2.]);
        slow.c = matrix(&[&[0., 1.], &[1., 0.]]);
        slow.g = Matrix::new(2);
        assert!(slow
            .schur_error(0.5, 2, &[Transfer::default()], &mut work)
            .is_err());
        Ok(())
    }

    fn weighted(s: &mut [f64], w: &mut FastWindow) -> Result<()> {
        s[0] += 100.;
        w.slow_mean[0] = 1.;
        w.delta_q[0] = 0.25;
        w.push(0.25, 0.5, &[4.], &[2.])?;
        w.push(0.75, 1.5, &[2.], &[2.])
    }

    fn receive(s: &mut Vec<f64>, rhs: &[f64], w: &mut SlowWindow) -> Result<()> {
        assert_eq!(rhs, [3.]); // 0.25 + 0.5 + 2.25, including 2 C of reflux
        s[1] = rhs[0];
        s.push(51.);
        w.c.add(0, 0, 1.);
        w.g.add(0, 0, 1.);
        w.received[0] = 2. * s[1] - 3.;
        w.boundary[0][0] = 2.;
        w.boundary[1][0] = 2.;
        w.lte = 1.;
        Ok(())
    }

    #[test]
    fn ccc_weighted_storage_reflux_and_every_failure_is_transactional() -> Result<()> {
        let (c, x, y) = two_blocks()?;
        let a = matrix(&[&[1., 0.1], &[1., 1.]]);
        for reason in [
            None,
            Some(Rejection::Charge),
            Some(Rejection::Schur),
            Some(Rejection::Prediction),
            Some(Rejection::Lte),
            Some(Rejection::Fast),
            Some(Rejection::Slow),
        ] {
            let mut ctl = c.ccc_multirate("vx", &[x], &[y], 1, &[])?;
            let tol = if reason == Some(Rejection::Schur) {
                0.01
            } else {
                10.
            };
            ctl.configure(2, 1, 0., tol)?;
            let mut state = vec![1., 2., 3., 4.];
            let before = state.clone();
            let report = ctl.step(
                &mut state,
                1.,
                &a,
                |s, w| {
                    weighted(s, w)?;
                    if reason == Some(Rejection::Fast) {
                        return Err(error("fast failed"));
                    }
                    Ok(())
                },
                |s, q, w| {
                    receive(s, q, w)?;
                    match reason {
                        Some(Rejection::Charge) => w.received[0] += 1e-10,
                        Some(Rejection::Prediction) => w.boundary[0][0] = 3.01,
                        Some(Rejection::Lte) => w.lte = 1.01,
                        Some(Rejection::Slow) => return Err(error("slow failed")),
                        _ => (),
                    }
                    Ok(())
                },
                |s, h| {
                    assert_eq!(*s, before);
                    s[0] += h;
                    Ok(())
                },
            )?;
            assert_eq!(report.rejected, reason);
            assert_eq!(report.compound, reason.is_none());
            if reason.is_none() {
                assert_eq!(state, [101., 3., 3., 4., 51.]);
                assert_eq!(report.imbalance, 0.);
                assert_eq!(report.e_gamma, 1.);
            } else {
                let retry = if reason == Some(Rejection::Schur) {
                    0.09
                } else {
                    0.5
                };
                assert!((report.accepted_h - retry).abs() < 1e-15);
                assert_eq!(state, [1. + report.accepted_h, 2., 3., 4.]);
                assert_eq!(report.cooldown, 8);
            }
        }
        Ok(())
    }

    fn assert_uncuttable_ring(feedback: &str) -> Result<()> {
        let c = parse_netlist(&format!("{THREE_INVERTERS}\n{feedback}"))?;
        let t = Topology::new(&c)?;
        let stages = ["y1", "y2", "y3"].map(|name| c.node(name).unwrap());
        assert_eq!(
            stages.map(|node| t.can_cut[node.0]),
            [false; 3],
            "{feedback}"
        );
        let [y1, y2, _] = stages;
        assert!(!c.ccc_multirate("mx", &[y1], &[y2], 1, &[])?.allowed);
        Ok(())
    }

    #[test]
    fn ccc_resistor_feedback_vetoes_every_inverter_in_the_ring() -> Result<()> {
        assert_uncuttable_ring("Rfb y3 a 1k")
    }

    #[test]
    fn ccc_moscap_feedback_vetoes_every_inverter_in_the_ring() -> Result<()> {
        assert_uncuttable_ring("Mfb y3 a y3 0 n")
    }

    #[test]
    fn ccc_mos_bulk_feedback_vetoes_every_inverter_in_the_ring() -> Result<()> {
        assert_uncuttable_ring("Mfb y3 vdd y3 a p")?;
        assert_uncuttable_ring("Mfb vdd y3 0 a n")
    }

    #[test]
    fn ccc_contested_mos_feedback_vetoes_every_inverter_in_the_ring() -> Result<()> {
        assert_uncuttable_ring("Mfb y3 a 0 0 n")?;
        assert_uncuttable_ring("Mfb y3 a y2 0 n")
    }

    #[test]
    fn ccc_reconvergent_static_cmos_allows_cuts() -> Result<()> {
        let c = parse_netlist(RECONVERGENT_CMOS)?;
        let t = Topology::new(&c)?;
        for name in ["x", "y1", "y2", "y3", "mid"] {
            assert!(t.can_cut[c.node(name).unwrap().0], "{name}");
        }
        let [y1, y2, y3] = ["y1", "y2", "y3"].map(|name| c.node(name).unwrap());
        assert!(c.ccc_multirate("mx", &[y1, y2], &[y3], 1, &[])?.allowed);
        Ok(())
    }

    #[test]
    fn ccc_hidden_floating_passive_nodes_veto_the_cut_in_any_block() -> Result<()> {
        fn allowed(c: &Circuit) -> Result<bool> {
            let [fast, slow] = ["fast", "slow"].map(|name| c.node(name).unwrap());
            Ok(c.ccc_multirate("mx", &[fast], &[slow], 1, &[])?.allowed)
        }

        for extra in [
            "C1 plate fast 1p",
            "C1 plate slow 1p",
            "C1 plate 0 1p",
            "R3 plate other 1k",
            ".model n nmos level=1 vto=0.3\nM1 sw 0 0 0 n\nR3 plate sw 1k",
            ".options rshunt=1e12\nC1 plate slow 1p",
        ] {
            let deck = format!("R1 fast 0 1k\nR2 slow 0 1k\n{extra}");
            assert!(!allowed(&parse_netlist(&deck)?)?, "{extra}");
            assert!(
                allowed(&parse_netlist(&format!("{deck}\nRdc plate 0 1k"))?)?,
                "{extra}"
            );
        }
        let mut b = CircuitBuilder::new();
        let [fast, slow] = ["fast", "slow"].map(|name| b.node(name));
        b.resistor(fast, GROUND, 1.);
        b.resistor(slow, GROUND, 1.);
        let hidden = b.private_node();
        b.capacitor(hidden, slow, 1e-12);
        assert!(!allowed(&b.build()?)?);
        Ok(())
    }

    #[test]
    fn ccc_forbidden_cuts_and_tight_coupling_force_eight_accepted_steps() -> Result<()> {
        let deck = "
.model n nmos level=1 vto=0.3
.model p pmos level=1 vto=-0.3
Vdd vdd 0 1
R1 fast 0 1k
R2 slow 0 1k
R3 vref 0 10
Rbias bias 0 1k
M1 sw slow other 0 n
R4 sw 0 1k
M2 left right vdd vdd p
M3 left right 0 0 n
M4 right left vdd vdd p
M5 right left 0 0 n
R5 tight 0 1k";
        // Keep the floating plate out of the independent coupling and veto cases.
        let mut c = parse_netlist(deck)?;
        let with_plate = parse_netlist(&format!("{deck}\nC1 plate fast 1p"))?;
        let weak = matrix(&[&[1., 0.1], &[0.1, 1.]]);
        let tight = matrix(&[&[1., 0.4], &[0.4, 1.]]);
        for name in [
            "tight", "plate", "vdd", "vref", "bias", "sw", "left", "right",
        ] {
            let c = if name == "plate" { &with_plate } else { &c };
            let fast = c.node("fast").unwrap();
            let reference = c.node("bias").unwrap();
            let slow = c.node(name).unwrap();
            let mut ctl = c.ccc_multirate("mx", &[fast], &[slow], 1, &[reference])?;
            let mut state = vec![0.];
            let blocked = |ctl: &mut MultiRate, state: &mut Vec<f64>, a: &Matrix, fail: bool| {
                ctl.step(
                    state,
                    1.,
                    a,
                    |_, _| panic!("cut {name}"),
                    |_, _, _| unreachable!(),
                    |s, h| {
                        s.push(h);
                        if fail {
                            Err(error("retry rejected"))
                        } else {
                            Ok(())
                        }
                    },
                )
            };
            let report = blocked(&mut ctl, &mut state, &tight, false)?;
            assert_eq!(
                report.rejected,
                Some(if name == "tight" {
                    Rejection::Coupling
                } else {
                    Rejection::Topology
                })
            );
            assert_eq!(report.cooldown, 8);
            assert_eq!(state, [0., 0.5]);
            assert!(blocked(&mut ctl, &mut state, &weak, true).is_err());
            assert_eq!(state, [0., 0.5]);
            for i in 1..=8 {
                let r = blocked(&mut ctl, &mut state, &weak, false)?;
                assert_eq!(r.cooldown, 8 - i);
                assert!(r.rejected.is_none() && !r.compound);
                assert_eq!(r.accepted_h, 1.);
            }
            if name == "tight" {
                ctl.configure(1, 1, 0., 10.)?;
                assert!(
                    ctl.step(
                        &mut state,
                        1.,
                        &weak,
                        |s, w| weighted(s, w),
                        receive,
                        |_, _| unreachable!()
                    )?
                    .compound
                );
            }
        }
        let fast = c.node("fast").unwrap();
        let y = c.node("tight").unwrap();
        assert!(c.ccc_multirate("ax", &[fast], &[y], 1, &[]).is_err());
        c.set_reduced_preset(Some(ReducedPreset::Ax));
        assert!(c.ccc_multirate("vx", &[fast], &[y], 1, &[]).is_err());
        Ok(())
    }

    #[test]
    fn ccc_retry_replays_native_limiter_and_history() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
        let [x, y, z] = ["x", "y", "z"].map(|name| b.node(name));
        for r in [x, y, z] {
            b.resistor(r, GROUND, 10.);
            b.capacitor(r, GROUND, 1e-3);
        }
        b.current(GROUND, z, Source::Pwl(vec![(0., 0.), (1., 0.1)]));
        b.add_osdi_instance("limiter", &[], &[], &[], &[z, GROUND], 27.)?;
        let c = b.build()?;
        let plan = c.ccc_plan()?;
        let mut profile = plan.activity_profile(&c, &c.linear_capacitances(), 1e-5)?;
        let initial = c.initial();
        profile.observe(0., &initial)?;
        profile.observe(1e-4, &initial)?;
        let mut ctl = c.ccc_multirate("mx", &[x], &[y], 1, &[])?;
        ctl.constrain_activity(&profile)?;
        let h = 2f64.powi(-12);
        let config = Config {
            method: Method::Gear2,
            adaptive: false,
            initial_step: h,
            max_step: h,
            observe_trajectory_hash: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        sim.advance(h)?;
        let mark = sim.snapshot()?;
        let sample = |s: &Simulator| {
            (
                s.time,
                s.trajectory_hash,
                s.x.to_vec(),
                s.accepted_charge().to_vec(),
                s.accepted_qdot().to_vec(),
            )
        };
        let before = sample(&sim);
        let report = ctl.step(
            &mut sim,
            2. * h,
            &matrix(&[&[1., 0.], &[0., 1.]]),
            |s, _| {
                s.advance(3. * h)?;
                assert_ne!(sample(s), before);
                Err(error("injected post-advance fault"))
            },
            |_, _, _| unreachable!(),
            |s, dt| {
                assert_eq!(sample(s), before);
                s.advance(s.time + dt)?;
                Ok(())
            },
        )?;
        assert_eq!(report.rejected, Some(Rejection::Fast));
        sim.advance(4. * h)?;
        let replayed = sample(&sim);
        sim.restore(&mark)?;
        sim.advance(2. * h)?;
        sim.advance(4. * h)?;
        assert_eq!(replayed, sample(&sim));
        Ok(())
    }

    const N: usize = 8;
    const WINDOWS: usize = 32;
    const DT: f64 = 1. / 1048576.;
    const CAP: f64 = 15. * DT;
    const RHO: f64 = 15. / 16.;

    fn amplitude(j: usize) -> f64 {
        (j + 1) as f64 / 32768.
    }
    fn gain(j: usize) -> f64 {
        amplitude(j) * (1. + RHO.powi(4))
    }
    fn clock(k: usize) -> f64 {
        f64::from((k + 1) % 8 >= 4)
    }

    // A nonlinear MOS inverter feeds eight RC filters via transconductances.
    // The full reference is the assembled backward-Euler MNA stage, sampled
    // every DT. Dyadic parameters and periodic ICs make bit comparisons exact.
    fn bank() -> Result<(Circuit, Node, [Node; N])> {
        let mut b = CircuitBuilder::new();
        let [vdd, clk, out] = ["vdd", "clk", "out"].map(|n| b.node(n));
        b.voltage(vdd, GROUND, Source::Dc(1.));
        b.voltage(
            clk,
            GROUND,
            Source::Pwl(
                (0..=4 * WINDOWS)
                    .map(|k| (k as f64 * DT, clock(k)))
                    .collect(),
            ),
        );
        for (kind, rail) in [(MosType::Nmos, GROUND), (MosType::Pmos, vdd)] {
            let mut m = Mos1::level1(kind, [out, clk, rail, rail]);
            m.vth = 0.25;
            m.kp = 1.;
            m.gmin = 0.;
            m.isat = 0.;
            b.mos1(m);
        }
        let loads = std::array::from_fn(|j| {
            let y = b.node(&format!("rc{j}"));
            b.resistor(vdd, y, 1.);
            b.capacitor(y, GROUND, CAP);
            b.vccs(GROUND, y, out, GROUND, gain(j));
            b.ic(y, 1. + amplitude(j) * (1. + RHO.powi(4) - RHO.powi(2)));
            y
        });
        b.ic(vdd, 1.);
        b.ic(out, 1.);
        Ok((b.build()?, out, loads))
    }

    fn inverter(c: &Circuit, input: f64) -> f64 {
        let mut v = 0.5;
        for _ in 0..10 {
            let mut f = 0.;
            let mut g = 0.;
            for (_, m) in &c.core.mos1_group {
                let rail = f64::from(m.kind == MosType::Pmos);
                let (i, j) = m.resist_only(&[v, input, rail, rail]);
                f += i[0];
                g += j[0];
            }
            if f == 0. {
                return v;
            }
            v = (v - f / g).clamp(0., 1.);
        }
        panic!("unconverged fast inverter");
    }

    #[derive(Clone)]
    struct Bank {
        output: f64,
        volts: [f64; N],
        currents: [[f64; N]; 4],
        solves: usize,
    }

    fn run_bank(workers: usize) -> Result<Vec<u64>> {
        let (c, out, loads) = bank()?;
        let mut reference = c.initial();
        let mut ctl = c.ccc_multirate("mx", &[out], &loads, N, &[])?;
        ctl.configure(1, workers, 1e-3, 1e-6)?;
        let (g, cap) = c.transient_jacobians(0., &reference)?;
        let rows: Vec<_> = std::iter::once(out).chain(loads).collect();
        let mut a = Matrix::new(rows.len());
        for (i, r) in rows.iter().enumerate() {
            for (j, col) in rows.iter().enumerate() {
                a.add(i, j, cap.get(r.0, col.0) + 4. * DT * g.get(r.0, col.0));
            }
        }
        let mut state = Bank {
            output: 1.,
            volts: loads.map(|r| reference[r.0]),
            currents: [[0.; N]; 4],
            solves: 0,
        };
        let mut reference_solves = 0;
        let mut bits = Vec::new();
        let mut total = Sum::default();
        for m in 0..WINDOWS {
            let mut expected = [[0.; N]; 4];
            for (k, v) in expected.iter_mut().enumerate() {
                let step = 4 * m + k + 1;
                let history: Vec<_> = c.charges(&reference)?.iter().map(|q| q / DT).collect();
                reference[c.node("clk").unwrap().0] = clock(step);
                reference[out.0] = 1. - clock(step);
                reference = c
                    .stage(
                        step as f64 * DT,
                        &reference,
                        1. / DT,
                        &history,
                        &Backend::Auto,
                    )?
                    .0;
                reference_solves += 1;
                *v = loads.map(|r| reference[r.0]);
            }
            let report = ctl.step(
                &mut state,
                4. * DT,
                &a,
                |s, w| {
                    w.delta_q.fill(0.);
                    for (j, mean) in w.slow_mean.iter_mut().enumerate() {
                        *mean = gain(j) * s.output;
                    }
                    for (k, i) in s.currents.iter_mut().enumerate() {
                        s.output = inverter(&c, clock(4 * m + k + 1));
                        *i = std::array::from_fn(|j| gain(j) * s.output);
                        w.push(DT, 1., i, &s.volts)?;
                    }
                    Ok(())
                },
                |s, rhs, slow| {
                    // Condense four BE equations analytically. The integrated
                    // source enters once, minus the charge already dissipated
                    // during the window. Dense output uses the same fixed poles.
                    let mut lhs = Matrix::new(N);
                    let mut b = vec![0.; N];
                    for j in 0..N {
                        let loss: f64 = (0..4)
                            .map(|k| (1. - RHO.powi(3 - k as i32)) * DT * s.currents[k][j])
                            .sum();
                        lhs.add(j, j, CAP + DT);
                        b[j] = CAP * RHO.powi(3) * (s.volts[j] - 1.) + rhs[j] - loss;
                        slow.c.add(j, j, CAP);
                        slow.g.add(j, j, 1.);
                    }
                    let solution = linear::solve(&lhs, &b, &Backend::Auto)?.0;
                    s.solves += 1;
                    slow.lte = 0.;
                    for j in 0..N {
                        let start = s.volts[j];
                        let end = 1. + solution[j];
                        for (k, sample) in slow.boundary.iter_mut().take(3).enumerate() {
                            let forced: f64 = (0..=k)
                                .map(|l| RHO.powi((k - l) as i32) * s.currents[l][j])
                                .sum();
                            sample[j] = 1. + RHO.powi(k as i32 + 1) * (start - 1.) + forced / 16.;
                        }
                        slow.boundary[3][j] = end;
                        let drain: f64 = slow.boundary.iter().map(|v| DT * (v[j] - 1.)).sum();
                        slow.received[j] = CAP * (end - start) + drain;
                        let coarse = 1. + (CAP * (start - 1.) + rhs[j]) / (CAP + 4. * DT);
                        slow.lte = slow
                            .lte
                            .max((coarse - end).abs() / (1e-3 * end.abs() + 1e-6));
                        s.volts[j] = end;
                    }
                    for (actual, full) in slow.boundary.iter().zip(expected) {
                        assert_eq!(
                            actual.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                            full.map(f64::to_bits)
                        );
                        bits.extend(actual.iter().map(|v| v.to_bits()));
                    }
                    Ok(())
                },
                |_, _| panic!("unexpected monolithic fallback"),
            )?;
            assert!(report.compound && report.e_gamma > 0. && report.prediction_error > 0.);
            assert!(report.imbalance <= 1e-12 * report.transferred);
            total.add(report.imbalance);
            assert_eq!(state.output.to_bits(), reference[out.0].to_bits());
            bits.extend(
                [
                    state.output,
                    report.transferred,
                    report.imbalance,
                    report.e_gamma,
                    report.prediction_error,
                ]
                .map(f64::to_bits),
            );
        }
        assert!(total.value() <= 1e-12);
        assert!(reference_solves as f64 >= 2.5 * state.solves as f64);
        eprintln!("{workers}T: {reference_solves} full-rate / {} compound slow solves, absolute charge residual {} C",state.solves,total.value());
        Ok(bits)
    }

    #[test]
    fn ccc_nonlinear_clock_rc_exact_reflux_and_worker_determinism() -> Result<()> {
        let serial = run_bank(1)?;
        for workers in [4, 8] {
            assert_eq!(serial, run_bank(workers)?);
        }
        Ok(())
    }
}
