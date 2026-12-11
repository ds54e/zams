//! Matrix-free shooting and small-signal analyses for forced and autonomous periodic orbits.
use crate::{
    adjoint::step_linearize, error, linear::Matrix, sparse_lu::GpLu, sparse_lu::SparseLuBackend,
    Complex64, DenseStep, Method, Node, Result, Simulator, GAMMA, GROUND,
};
use std::{f64::consts::TAU, sync::Arc};

#[derive(Clone, Copy, Debug)]
pub struct Shooting {
    /// Period in seconds. Fixed for forced shooting and an initial estimate for autonomous shooting.
    pub period: f64,
    pub max_newton: usize,
    /// Absolute and relative componentwise endpoint closure tolerances.
    pub atol: f64,
    pub rtol: f64,
}

/// A discrete periodic solution and the factored variational equations on its mesh.
pub struct ForcedOrbit {
    circuit: crate::Circuit,
    pnoise_validation: std::sync::OnceLock<Result<()>>,
    steps: Vec<Step>,
    start: f64,
    initial: Arc<[f64]>,
    residual_rows: Vec<Node>,
    period: f64,
    newton_iterations: usize,
    closure_error: f64,
}

struct Stage {
    lu: GpLu,
    left: Matrix,
}

struct Middle {
    stage: Stage,
    time: f64,
    to_end: Matrix,
}

struct Step {
    start: f64,
    end: f64,
    middle: Option<Middle>,
    last: Stage,
    // The intermediate transient sample supplies the frozen noise bias.
    bias: Vec<f64>,
    state: Arc<[f64]>,
}

// Jacobians can be stored as frozen contiguous rows or mutable sparse rows.
fn add_scaled(out: &mut Matrix, matrix: &Matrix, a: f64) {
    for i in 0..matrix.dim() {
        for &(j, v) in matrix.row(i) {
            out.add(i, j, a * v);
        }
    }
}

fn transpose_add(matrix: &Matrix, x: &[f64], out: &mut [f64]) {
    for (i, &v) in x.iter().enumerate() {
        for &(j, a) in matrix.row(i) {
            out[j] += a * v;
        }
    }
}

impl Step {
    fn factor(sim: &Simulator, s: DenseStep) -> Result<Self> {
        let c = &sim.circuit;
        let h = s.end - s.start;
        let (fl, ql) = c.transient_jacobians(s.start, &s.first)?;
        let (fe, qe) = c.transient_jacobians(s.end, &s.last)?;
        let n = ql.dim();
        let mut left = Matrix::new(n);
        let (alpha, middle) = if s.method == Method::TrBdf2 {
            let k = 2. / (GAMMA * h);
            let w = 1. / (GAMMA * (2. - GAMMA));
            let time = s.time_at(GAMMA);
            let (fm, qm) = c.transient_jacobians(time, &s.stage)?;
            let mut to_middle = Matrix::new(n);
            add_scaled(&mut to_middle, &ql, k);
            add_scaled(&mut to_middle, &fl, -1.);
            let mut to_end = Matrix::new(n);
            add_scaled(&mut to_end, &qm, k * w);
            add_scaled(&mut left, &ql, k * (1. - w));
            (
                k,
                Some(Middle {
                    stage: Stage {
                        lu: step_linearize(&fm, &qm, k, &[])?,
                        left: to_middle,
                    },
                    time,
                    to_end,
                }),
            )
        } else {
            add_scaled(&mut left, &ql, 1. / h);
            (1. / h, None)
        };
        Ok(Self {
            start: s.start,
            end: s.end,
            middle,
            last: Stage {
                lu: step_linearize(&fe, &qe, alpha, &[])?,
                left,
            },
            bias: s.stage,
            state: s.last,
        })
    }

    // Drive adds an independent source to the residual RHS at the indicated time.
    fn forward(
        &self,
        x: &[f64],
        work: &mut [f64],
        mut drive: impl FnMut(f64, &mut [f64]),
    ) -> Vec<f64> {
        let mut rhs = self.last.left.product(x);
        if let Some(m) = &self.middle {
            let mut stage = m.stage.left.product(x);
            drive(self.start, &mut stage);
            drive(m.time, &mut stage);
            m.stage.lu.solve(&mut stage, work);
            axpy(&mut rhs, 1., &m.to_end.product(&stage));
        }
        drive(self.end, &mut rhs);
        self.last.lu.solve(&mut rhs, work);
        rhs
    }

    // Transpose of forward. 'current' is the response to a constant RHS
    // over this interval, including both quadrature terms of the TR stage.
    fn reverse(&self, mut bar: Vec<f64>, work: &mut [f64], current: &mut [f64]) -> Vec<f64> {
        self.last.lu.solve_transpose(&mut bar, work);
        current.copy_from_slice(&bar);
        let mut left = vec![0.; bar.len()];
        transpose_add(&self.last.left, &bar, &mut left);
        if let Some(m) = &self.middle {
            let mut mid = vec![0.; bar.len()];
            transpose_add(&m.to_end, &bar, &mut mid);
            m.stage.lu.solve_transpose(&mut mid, work);
            transpose_add(&m.stage.left, &mid, &mut left);
            axpy(current, 2., &mid);
        }
        left
    }
}

fn axpy(out: &mut [f64], a: f64, x: &[f64]) {
    for (y, &v) in out.iter_mut().zip(x) {
        *y += a * v;
    }
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0., |n, &v| n.hypot(v))
}

// Restarted real GMRES with reorthogonalization and incremental Givens QR.
// Only the Krylov projection is dense. Verify each candidate with a fresh product.
pub(crate) fn gmres(
    b: &[f64],
    product_roundoff: f64,
    apply: impl Fn(&[f64]) -> Vec<f64>,
) -> Result<Vec<f64>> {
    let mut x = vec![0.; b.len()];
    let mut residual = b.to_vec();
    let target = 1e-10 * norm(b);
    let m = b.len().min(32);
    for _ in 0..16 {
        let beta = norm(&residual);
        if !beta.is_finite() {
            return Err(error("non-finite GMRES residual"));
        }
        if beta <= target {
            return Ok(x);
        }
        let mut basis = vec![residual.iter().map(|v| v / beta).collect::<Vec<_>>()];
        let mut columns = Vec::<Vec<f64>>::new();
        let mut rotations = Vec::<(f64, f64)>::new();
        let mut g = vec![0.; m + 1];
        g[0] = beta;
        for j in 0..m {
            let mut v = apply(&basis[j]);
            let mut h = vec![0.; j + 2];
            for _ in 0..2 {
                for (i, q) in basis.iter().enumerate() {
                    let a: f64 = v.iter().zip(q).map(|(v, q)| v * q).sum();
                    h[i] += a;
                    axpy(&mut v, -a, q);
                }
            }
            let next = norm(&v);
            h[j + 1] = next;
            for (i, &(c, s)) in rotations.iter().enumerate() {
                (h[i], h[i + 1]) = (c * h[i] + s * h[i + 1], -s * h[i] + c * h[i + 1]);
            }
            let diag = h[j].hypot(next);
            if diag == 0. || !diag.is_finite() {
                return Err(error("singular or non-finite periodic GMRES system"));
            }
            let (c, s) = (h[j] / diag, next / diag);
            rotations.push((c, s));
            h[j] = diag;
            columns.push(h);
            (g[j], g[j + 1]) = (c * g[j], -s * g[j]);
            if g[j + 1].abs() <= target || j + 1 == m {
                break;
            }
            basis.push(v.iter().map(|v| v / next).collect());
        }
        for j in (0..columns.len()).rev() {
            let y = g[j] / columns[j][j];
            axpy(&mut x, y, &basis[j]);
            axpy(&mut g[..j], -y, &columns[j][..j]);
        }
        residual.copy_from_slice(b);
        axpy(&mut residual, -1., &apply(&x));
        // I-Phi loses digits in a slow mode. Its matrix-free residual has
        // absolute roundoff proportional to the propagated state correction.
        if norm(&residual) <= target + product_roundoff * norm(&x) {
            return Ok(x);
        }
    }
    Err(error("periodic GMRES failed to converge"))
}

fn with_native_entry<T>(sim: &Simulator, shoot: impl FnOnce() -> Result<T>) -> Result<T> {
    let image = sim.circuit.native_snapshot();
    let result = shoot();
    let transaction = sim.circuit.native_transaction();
    let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
    sim.circuit.native_restore(&image)?;
    result
}

impl ForcedOrbit {
    /// Shoot from the current strobe, replaying each Newton trial from the same
    /// time and controller state. Factor the accepted fixed-step BE/TR-BDF2 mesh.
    /// The caller retains its original simulator state.
    pub fn shoot(sim: &Simulator, config: Shooting) -> Result<Self> {
        let end = sim.time + config.period;
        if !end.is_finite()
            || end <= sim.time
            || !config.atol.is_finite()
            || config.atol <= 0.
            || !config.rtol.is_finite()
            || config.rtol < 0.
            || sim.x.is_empty()
        {
            return Err(error(
                "invalid shooting period, dimension or closure tolerance",
            ));
        }
        if !matches!(sim.config.method, Method::BackwardEuler | Method::TrBdf2)
            || !sim.circuit.periodic_memoryless()
            || !sim.circuit.norton_drives.is_empty()
            || !sim.guards.is_empty()
            || sim.circuit.switches.iter().any(|s| s.control.is_some())
            || !sim.circuit.transitions.is_empty()
            || !sim.circuit.drivers.is_empty()
            || sim.config.white_noise_seed.is_some()
            || sim.config.tral.is_some()
            || sim.circuit.tral.is_some()
        {
            return Err(error(
                "forced shooting requires smooth deterministic memoryless BE or TR-BDF2 stages without Norton drives",
            ));
        }
        if !sim.circuit.forcing_repeats(sim.time, config.period) {
            return Err(error(
                "prescribed forcing does not repeat at the requested period",
            ));
        }
        with_native_entry(sim, || Self::shoot_period(sim, config, end))
    }

    fn shoot_period(sim: &Simulator, config: Shooting, end: f64) -> Result<Self> {
        let mark = sim.snapshot()?;
        let record = |initial: Arc<[f64]>, iterations| -> Result<Self> {
            let mut trial = sim.replay(&mark)?;
            trial.config.adaptive = false;
            trial.x = initial.clone();
            let mut steps = Vec::new();
            while trial.time < end {
                let (s, _) = trial.step(end)?;
                steps.push(Step::factor(&trial, s)?);
            }
            let closure_error = trial
                .x
                .iter()
                .zip(initial.iter())
                .map(|(&b, &a)| (b - a).abs() / (config.atol + config.rtol * a.abs().max(b.abs())))
                .fold(0., f64::max);
            Ok(Self {
                circuit: sim.circuit.clone(),
                pnoise_validation: Default::default(),
                steps,
                residual_rows: (0..initial.len())
                    .map(|i| sim.circuit.residual_row(Node(i)))
                    .collect(),
                start: sim.time,
                initial,
                period: config.period,
                newton_iterations: iterations,
                closure_error,
            })
        };
        let mut orbit = record(sim.x.clone(), 0)?;
        loop {
            let endpoint = &orbit.steps.last().unwrap().state;
            let scale: Vec<_> = endpoint
                .iter()
                .zip(orbit.initial.iter())
                .map(|(&b, &a)| config.atol + config.rtol * a.abs().max(b.abs()))
                .collect();
            let mut rhs: Vec<_> = endpoint
                .iter()
                .zip(orbit.initial.iter())
                .map(|(b, a)| b - a)
                .collect();
            if orbit.closure_error <= 1. {
                orbit.refine_drift(&sim.circuit, &mut rhs)?;
            }
            for (v, s) in rhs.iter_mut().zip(&scale) {
                *v /= s;
            }
            let dx = gmres(&rhs, 8. * f64::EPSILON * orbit.steps.len() as f64, |v| {
                let scaled: Vec<_> = v.iter().zip(&scale).map(|(v, s)| v * s).collect();
                v.iter()
                    .zip(orbit.product(&scaled, false))
                    .zip(&scale)
                    .map(|((&v, p), s)| v - p / s)
                    .collect()
            })?;
            // Slow modes have arbitrarily small endpoint drift far from the
            // fixed point. Check the scaled state correction on every trial.
            if orbit.closure_error <= 1. && dx.iter().all(|v| v.abs() <= 1.) {
                return Ok(orbit);
            }
            if orbit.newton_iterations == config.max_newton {
                return Err(error(format!("forced shooting did not close after {} Newton iterations (scaled residual {:e})",
                    orbit.newton_iterations, orbit.closure_error)));
            }
            let mut damping = 1.;
            orbit = loop {
                let initial = orbit
                    .initial
                    .iter()
                    .zip(&dx)
                    .zip(&scale)
                    .map(|((&a, &d), &s)| a + damping * d * s)
                    .collect();
                let candidate = record(initial, orbit.newton_iterations + 1);
                if let Ok(next) = &candidate {
                    if next.closure_error < orbit.closure_error
                        || next.closure_error <= 1. && orbit.closure_error <= 1.
                    {
                        // Once endpoints are close, the next correction tests
                        // progress in slow modes below the drift roundoff floor.
                        break candidate?;
                    }
                }
                if damping <= 1. / 128. {
                    candidate?;
                    return Err(error(
                        "shooting Newton line search did not reduce endpoint mismatch",
                    ));
                }
                damping *= 0.5;
            };
        }
    }

    /// Recover sub-ulp charge drift from the accepted stages' current integral.
    /// A tiny endpoint subtraction error is otherwise amplified by (I-Phi)^-1
    /// for a long time constant. Use the same quadrature as the discrete stages.
    fn refine_drift(&self, c: &crate::Circuit, drift: &mut [f64]) -> Result<()> {
        if !(0..drift.len()).any(|i| c.differential(i)) {
            return Ok(());
        }
        let mut dq = vec![0.; drift.len()];
        let mut left = c.flow(self.start, &self.initial)?;
        for s in &self.steps {
            let h = s.end - s.start;
            let right = c.flow(s.end, &s.state)?;
            if let Some(m) = &s.middle {
                let w = 0.5 / (2. - GAMMA);
                axpy(&mut dq, -h * w, &left);
                axpy(&mut dq, -h * w, &c.flow(m.time, &s.bias)?);
                axpy(&mut dq, -h * (1. - 2. * w), &right);
            } else {
                axpy(&mut dq, -h, &right);
            }
            left = right;
        }
        let last = self.steps.last().unwrap();
        let alpha = if last.middle.is_some() {
            2. / GAMMA
        } else {
            1.
        } / (last.end - last.start);
        let start_q = c.charges_at(self.start, &self.initial)?;
        let end_q = c.charges_at(last.end, &last.state)?;
        for (i, x) in dq.iter_mut().enumerate() {
            *x = if c.differential(i) {
                alpha * (*x - (end_q[i] - start_q[i]))
            } else {
                0.
            };
        }
        // The last stage maps the charge defect to a consistent state update,
        // including the algebraic voltages and currents dependent on that charge.
        last.last.lu.solve(&mut dq, &mut vec![0.; drift.len()]);
        axpy(drift, 1., &dq);
        Ok(())
    }

    pub fn newton_iterations(&self) -> usize {
        self.newton_iterations
    }
    pub fn closure_error(&self) -> f64 {
        self.closure_error
    }
    /// Absolute time and MNA state from the initial strobe through the endpoint.
    pub fn samples(&self) -> impl Iterator<Item = (f64, &[f64])> {
        std::iter::once((self.start, &*self.initial))
            .chain(self.steps.iter().map(|s| (s.end, &*s.state)))
    }

    fn product(&self, v: &[f64], transpose: bool) -> Vec<f64> {
        let mut work = vec![0.; v.len()];
        let mut x = v.to_vec();
        if transpose {
            let mut current = vec![0.; v.len()];
            for step in self.steps.iter().rev() {
                x = step.reverse(x, &mut work, &mut current);
            }
        } else {
            for step in &self.steps {
                x = step.forward(&x, &mut work, |_, _| {});
            }
        }
        x
    }

    // Solve (exp(i*w*T) I - Phi) on packed real and imaginary components.
    // The transposed variant uses a bilinear complex output functional.
    fn boundary(&self, hz: f64, rhs: &[f64], transpose: bool) -> Result<Vec<f64>> {
        let z = phase(hz, self.period);
        gmres(rhs, 0., |v| {
            let (r, i) = v.split_at(self.initial.len());
            let mut real = self.product(r, transpose);
            let mut imag = self.product(i, transpose);
            for k in 0..r.len() {
                real[k] = z.re * r[k] - z.im * i[k] - real[k];
                imag[k] = z.im * r[k] + z.re * i[k] - imag[k];
            }
            real.extend(imag);
            real
        })
    }
}

/// Shooting controls for a free-running oscillator, seeded near a rising crossing.
#[derive(Clone, Copy, Debug)]
pub struct AutonomousShooting {
    /// Initial period estimate and componentwise endpoint closure tolerances.
    pub shooting: Shooting,
    pub probe: Node,
    /// Probe value defining the phase section, at least 10% of the swing from either extreme.
    pub v_cross: f64,
    /// Smallest physical peak-to-peak probe swing accepted on either mesh.
    pub min_swing: f64,
    /// Number of equal phase intervals on the coarse mesh.
    pub intervals: usize,
    /// Relative frequency and swing-normalized probe waveform agreement at common nodes.
    pub mesh_rtol: f64,
}

/// A verified free-running orbit on the refined mesh.
pub struct AutonomousOrbit {
    pub period: f64,
    pub coarse_period: f64,
    pub newton_iterations: usize,
    /// Largest componentwise scaled closure residual on the final replay.
    pub closure_error: f64,
    samples: Vec<(f64, Arc<[f64]>)>,
    fine: Shot,
    probe: Node,
    circuit: crate::Circuit,
}

struct Shot {
    initial: Arc<[f64]>,
    period: f64,
    steps: Vec<Step>,
    // T * dPhi/dT with the initial state and normalized mesh held fixed.
    period_column: Vec<f64>,
    scale: Vec<f64>,
    residual: Vec<f64>,
    error: f64,
}

fn scaled_mismatch(a: &[f64], b: &[f64], tol: Shooting) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs() / (tol.atol + tol.rtol * x.abs().max(y.abs())))
        .fold(0., f64::max)
}

// Every trial, including the independent verification, follows exactly these nodes.
fn march(
    sim: &mut Simulator,
    initial: Arc<[f64]>,
    period: f64,
    intervals: usize,
    mut visit: impl FnMut(&Simulator, DenseStep) -> Result<()>,
) -> Result<()> {
    let start = sim.time;
    if !period.is_finite() || period <= 0. || !(start + period).is_finite() {
        return Err(error("invalid autonomous trial period"));
    }
    if initial.iter().any(|x| !x.is_finite()) {
        return Err(error("non-finite autonomous trial state"));
    }
    sim.x = initial;
    sim.config.adaptive = false;
    for m in 1..=intervals {
        let end = start + period * (m as f64 / intervals as f64);
        let step = sim.fixed_mesh_step(end)?;
        if step.time_at(GAMMA) <= step.start
            || step.time_at(GAMMA) >= end
            || step
                .stage
                .iter()
                .chain(step.last.iter())
                .any(|x| !x.is_finite())
        {
            return Err(error("unresolved autonomous shooting stage"));
        }
        visit(sim, step)?;
    }
    Ok(())
}

impl Shot {
    fn record(
        sim: &mut Simulator,
        initial: Arc<[f64]>,
        period: f64,
        cfg: AutonomousShooting,
    ) -> Result<Self> {
        let n = initial.len();
        let mut work = vec![0.; n];
        let mut column = vec![0.; n];
        let mut steps = Vec::new();
        let mut q0 = sim.circuit.charges_at(sim.time, &initial)?;
        march(sim, initial.clone(), period, cfg.intervals, |sim, dense| {
            let tm = dense.time_at(GAMMA);
            let qm = sim.circuit.charges_at(tm, &dense.stage)?;
            let qe = sim.circuit.charges_at(dense.end, &dense.last)?;
            let step = Step::factor(sim, dense)?;
            // k = 2/(gamma*h), so T*dk/dT = -k. Differentiating the
            // two implicit residuals adds k*(qm-q0) and k*(qe-qhist)
            // to the respective tangent RHS, including nonlinear storage.
            let k = 2. / (GAMMA * (step.end - step.start));
            let w = 1. / (GAMMA * (2. - GAMMA));
            column = step.forward(&column, &mut work, |time, rhs| {
                if time == tm {
                    for i in 0..n {
                        rhs[i] += k * (qm[i] - q0[i]);
                    }
                } else if time == step.end {
                    for i in 0..n {
                        rhs[i] += k * ((qe[i] - q0[i]) - w * (qm[i] - q0[i]));
                    }
                }
            });
            q0 = qe;
            steps.push(step);
            Ok(())
        })?;
        let tol = cfg.shooting;
        let scale: Vec<_> = initial
            .iter()
            .zip(sim.x.iter())
            .map(|(x, y)| tol.atol + tol.rtol * x.abs().max(y.abs()))
            .collect();
        let mut residual: Vec<_> = initial
            .iter()
            .zip(sim.x.iter())
            .zip(&scale)
            .map(|((x, y), s)| (y - x) / s)
            .collect();
        let p = cfg.probe.0;
        residual.push((cfg.v_cross - initial[p]) / scale[p]);
        if residual.iter().chain(&column).any(|v| !v.is_finite()) {
            return Err(error(
                "non-finite autonomous shooting residual or period sensitivity",
            ));
        }
        let error = residual.iter().fold(0_f64, |a, x| a.max(x.abs()));
        Ok(Self {
            initial,
            period,
            steps,
            period_column: column,
            scale,
            residual,
            error,
        })
    }

    fn solve(
        cfg: AutonomousShooting,
        seed: Arc<[f64]>,
        period: f64,
        mut record: impl FnMut(Arc<[f64]>, f64) -> Result<Self>,
    ) -> Result<(Self, usize, f64)> {
        let tol = cfg.shooting;
        let mut shot = record(seed, period)?;
        for iter in 0..=tol.max_newton {
            let p = cfg.probe.0;
            let closed = shot.error <= 1. && shot.initial[p] == cfg.v_cross;
            let dx = shot.correction(p)?;
            // Even a small endpoint mismatch can require a large correction
            // in a slow amplitude mode. Verify the section on a settled state.
            if closed && dx.iter().zip(&shot.scale).all(|(d, s)| d.abs() <= *s) {
                let swing = shot.verify_section(cfg)?;
                if (dx[shot.initial.len()] / shot.period).abs() <= tol.rtol + tol.atol / swing {
                    return Ok((shot, iter, swing));
                }
            }
            if iter == tol.max_newton {
                break;
            }
            let mut damping = 1.;
            shot = loop {
                let mut x = shot.initial.to_vec();
                axpy(&mut x, damping, &dx);
                if damping == 1. {
                    x[p] = cfg.v_cross;
                }
                let trial = record(x.into(), shot.period + damping * dx[shot.initial.len()]);
                if trial
                    .as_ref()
                    .is_ok_and(|next| next.error < shot.error || next.error <= 1.)
                {
                    break trial?;
                }
                if damping <= 1. / 128. {
                    trial?;
                    return Err(error("autonomous Newton line search failed"));
                }
                damping *= 0.5;
            };
        }
        Err(error(format!(
            "autonomous shooting did not close (scaled residual {:e})",
            shot.error
        )))
    }

    fn period_sensitivity_scale(&self) -> Result<f64> {
        // Balance the period unknown in units of fractional period change.
        let sensitivity = self
            .period_column
            .iter()
            .zip(&self.scale)
            .map(|(c, s)| (c / s).abs())
            .fold(0., f64::max);
        if sensitivity == 0. || !sensitivity.is_finite() {
            return Err(error(
                "autonomous shooting lost period sensitivity (DC collapse)",
            ));
        }
        Ok(sensitivity)
    }

    fn correction(&self, p: usize) -> Result<Vec<f64>> {
        let n = self.initial.len();
        let sensitivity = self.period_sensitivity_scale()?;
        let mut dx = gmres(
            &self.residual,
            8. * f64::EPSILON * self.steps.len() as f64,
            |v| {
                let mut tangent: Vec<_> = self.scale.iter().zip(v).map(|(s, x)| s * x).collect();
                let mut work = vec![0.; n];
                for step in &self.steps {
                    tangent = step.forward(&tangent, &mut work, |_, _| {});
                }
                for i in 0..n {
                    tangent[i] = v[i]
                        - (tangent[i] + self.period_column[i] * (v[n] / sensitivity))
                            / self.scale[i];
                }
                tangent.push(v[p]);
                tangent
            },
        )?;
        for (x, s) in dx.iter_mut().zip(&self.scale) {
            *x *= s;
        }
        dx[n] *= self.period / sensitivity;
        Ok(dx)
    }

    fn check_transverse_stability(&self, probe: Node) -> Result<()> {
        // Differentiate the return map on x[probe] = v_cross. Adjusting the
        // period by -T * column[probe] / period_column[probe] returns each
        // perturbation to the section and removes the neutral phase direction.
        let n = self.initial.len();
        let p = probe.0;
        let speed = self.period_column[p];
        if speed == 0. || !speed.is_finite() {
            return Err(error(
                "singular phase section in transverse Floquet analysis",
            ));
        }
        let transverse: Vec<_> = (0..n).filter(|&i| i != p).collect();
        let mut phi = vec![vec![Complex64::default(); n - 1]; n - 1];
        let mut work = vec![0.; n];
        for (j, &input) in transverse.iter().enumerate() {
            let mut column = vec![0.; n];
            column[input] = 1.;
            for step in &self.steps {
                column = step.forward(&column, &mut work, |_, _| {});
            }
            let dt = column[p] / speed;
            for (row, &i) in phi.iter_mut().zip(&transverse) {
                let value = (-dt).mul_add(self.period_column[i], column[i]);
                if !value.is_finite() {
                    return Err(error("non-finite transverse Floquet map"));
                }
                row[j] = Complex64::new(value, 0.);
            }
        }
        let tol = 8. * f64::EPSILON * self.steps.len() as f64;
        if crate::passive::eigen(phi)?
            .iter()
            .any(|mu| !mu.is_finite() || mu.abs() >= 1. - tol)
        {
            return Err(error("phase diffusion requires a stable cycle with all transverse Floquet multipliers inside the unit circle"));
        }
        Ok(())
    }

    // Transpose the same equilibrated border used by correction. With D =
    // diag(scale) and a = sensitivity, the upper block is D(I-Phi^T)D^-1,
    // and the bottom row is -period_column^T D^-1/a. Undo the scaling
    // so p0^T period_column / T = 1 in physical units.
    fn phase_adjoint(&self, probe: Node) -> Result<Vec<f64>> {
        let n = self.initial.len();
        let a = self.period_sensitivity_scale()?;
        let mut rhs = vec![0.; n + 1];
        rhs[n] = -1.;
        let z = gmres(&rhs, 8. * f64::EPSILON * self.steps.len() as f64, |v| {
            let mut bar: Vec<_> = v.iter().zip(&self.scale).map(|(x, s)| x / s).collect();
            let border = -self
                .period_column
                .iter()
                .zip(&bar)
                .map(|(col, x)| (col / a) * x)
                .sum::<f64>();
            let mut work = vec![0.; n];
            let mut current = vec![0.; n];
            for step in self.steps.iter().rev() {
                bar = step.reverse(bar, &mut work, &mut current);
            }
            for i in 0..n {
                bar[i] = v[i] - self.scale[i] * bar[i];
            }
            bar[probe.0] += v[n];
            bar.push(border);
            bar
        })?;
        Ok(z.iter()
            .zip(&self.scale)
            .map(|(v, s)| (v / s) * (self.period / a))
            .collect())
    }

    // Count increasing zero crossings of the TR-BDF2 dense output on [0,T).
    // Split each parabola at its vertex, including crossings hidden between samples.
    fn verify_section(&self, cfg: AutonomousShooting) -> Result<f64> {
        let p = cfg.probe.0;
        let mut left = self.initial[p] - cfg.v_cross;
        let mut lo = left;
        let mut hi = left;
        let mut crossings = 0;
        let mut above = false;
        let mut slope = 0.;
        let mut incoming_slope = 0.;
        for (m, s) in self.steps.iter().enumerate() {
            // Identify the closed endpoint with the anchored initial sample.
            let right = if m + 1 == self.steps.len() {
                self.initial[p]
            } else {
                s.state[p]
            } - cfg.v_cross;
            let poly = crate::Quadratic::through(left, s.bias[p] - cfg.v_cross, right, GAMMA);
            if m == 0 {
                slope = poly.b / (s.end - s.start);
            }
            if m + 1 == self.steps.len() {
                incoming_slope = (poly.b + 2. * poly.a) / (s.end - s.start);
            }
            let vertex = -poly.b / (2. * poly.a);
            let mut segment = |end: f64| {
                // Ignore a zero at a segment boundary until its outgoing sign
                // is known. A tangent contact does not cross the section.
                if end != 0. {
                    if !above && end > 0. {
                        crossings += 1;
                    }
                    above = end > 0.;
                }
                hi = hi.max(end);
                lo = lo.min(end);
            };
            if vertex > 0. && vertex < 1. {
                segment(poly.at(vertex));
            }
            segment(right);
            left = right;
        }
        let swing = hi - lo;
        let resolution = cfg.shooting.atol + cfg.shooting.rtol * self.initial[p].abs();
        if !swing.is_finite() || swing < cfg.min_swing || swing <= 8. * resolution {
            return Err(error(
                "autonomous shooting collapsed to DC or unresolved probe swing",
            ));
        }
        if ![slope, incoming_slope]
            .iter()
            .all(|s| s.is_finite() && *s > 0.)
            || above
            || hi.min(-lo) < 0.1 * swing
        {
            return Err(error("phase anchor must be a mid-swing rising crossing"));
        }
        if crossings != 1 {
            return Err(error(format!(
                "expected one rising crossing in [0,T), found {crossings}"
            )));
        }
        Ok(swing)
    }
}

impl AutonomousOrbit {
    /// Shoot from the current MNA state near the desired rising crossing. Supply
    /// a nonzero swing floor in probe units and a period estimate in seconds.
    /// Both meshes must close and contain one resolved crossing. The returned
    /// samples come from a fresh one-period integration on the 2N mesh.
    pub fn shoot(sim: &Simulator, cfg: AutonomousShooting) -> Result<Self> {
        let tol = cfg.shooting;
        if cfg.probe.0 >= sim.x.len()
            || sim.x.len() != sim.circuit.initial().len()
            || !cfg.v_cross.is_finite()
            || !(cfg.min_swing.is_finite() && cfg.min_swing > 0.)
            || !(cfg.mesh_rtol.is_finite() && cfg.mesh_rtol > 0.)
            || !(tol.atol.is_finite() && tol.atol > 0. && tol.rtol.is_finite() && tol.rtol >= 0.)
            || sim.x.iter().any(|x| !x.is_finite())
            || cfg.intervals < 2
            || cfg.intervals.checked_mul(2).is_none()
        {
            return Err(error(
                "invalid autonomous shooting section, tolerance or mesh",
            ));
        }
        if sim.config.method != Method::TrBdf2
            || !sim.circuit.periodic_memoryless()
            || !sim.circuit.norton_drives.is_empty()
            || !sim.circuit.autonomous_after(sim.time)
            || !sim.guards.is_empty()
            || sim.circuit.switches.iter().any(|s| s.control.is_some())
            || !sim.circuit.transitions.is_empty()
            || !sim.circuit.drivers.is_empty()
            || sim.config.white_noise_seed.is_some()
            || sim.config.tral.is_some()
            || sim.circuit.tral.is_some()
        {
            return Err(error("autonomous shooting requires unforced smooth deterministic memoryless TR-BDF2 stages without Norton drives"));
        }
        with_native_entry(sim, || Self::shoot_meshes(sim, cfg))
    }

    fn shoot_meshes(sim: &Simulator, cfg: AutonomousShooting) -> Result<Self> {
        let tol = cfg.shooting;
        let mark = sim.snapshot()?;
        let mut scratch = None;
        let mut solve = |cfg: AutonomousShooting, seed, period| -> Result<(Shot, usize, f64)> {
            let record = |initial, period| {
                sim.with_isolated_replay(&mark, &mut scratch, |trial| {
                    Shot::record(trial, initial, period, cfg)
                })
            };
            Shot::solve(cfg, seed, period, record)
        };
        let (coarse, coarse_iters, _) = solve(cfg, sim.x.clone(), tol.period)?;
        let fine_cfg = AutonomousShooting {
            intervals: 2 * cfg.intervals,
            ..cfg
        };
        let p = cfg.probe.0;
        let coarse_period = coarse.period;
        let seed = coarse.initial.clone();
        let waveform: Vec<_> = coarse.steps.iter().map(|s| s.state[p]).collect();
        drop(coarse);
        let (fine, fine_iters, swing) = solve(fine_cfg, seed, coarse_period)?;
        let freq_error = (fine.period / coarse_period - 1.).abs();
        let wave_error = waveform
            .into_iter()
            .zip(fine.steps.iter().skip(1).step_by(2))
            .map(|(a, b)| (a - b.state[p]).abs() / swing)
            .fold(0., f64::max);
        if freq_error.max(wave_error) > cfg.mesh_rtol {
            return Err(error(format!("autonomous N/2N mesh disagreement: relative frequency {freq_error:e}, waveform {wave_error:e}")));
        }
        let mut samples = vec![(sim.time, fine.initial.clone())];
        let (closure_error, circuit) = sim.with_isolated_replay(&mark, &mut None, |trial| {
            march(
                trial,
                fine.initial.clone(),
                fine.period,
                fine_cfg.intervals,
                |_, step| {
                    let expected = &fine.steps[samples.len() - 1];
                    if scaled_mismatch(&step.last, &expected.state, tol) > 1.
                        || scaled_mismatch(&step.stage, &expected.bias, tol) > 1.
                    {
                        return Err(error("autonomous fixed-mesh replay diverged"));
                    }
                    samples.push((step.end, step.last));
                    Ok(())
                },
            )?;
            Ok((
                scaled_mismatch(&trial.x, &fine.initial, tol),
                trial.circuit.clone(),
            ))
        })?;
        if closure_error > 1. {
            return Err(error("autonomous one-period replay did not close"));
        }
        Ok(Self {
            period: fine.period,
            coarse_period,
            newton_iterations: coarse_iters + fine_iters,
            closure_error,
            samples,
            fine,
            probe: cfg.probe,
            circuit,
        })
    }

    /// White timing diffusion on the refined shooting mesh. Each independent
    /// one-sided source is sampled at the intermediate stage's time and bias.
    pub fn phase_diffusion(&self) -> Result<PhaseDiffusion> {
        let shot = &self.fine;
        shot.check_transverse_stability(self.probe)?;
        let mut bar = shot.phase_adjoint(self.probe)?;
        let mut work = vec![0.; bar.len()];
        let mut current = vec![0.; bar.len()];
        let mut variance = 0.;
        for step in shot.steps.iter().rev() {
            bar = step.reverse(bar, &mut work, &mut current);
            let t = step.middle.as_ref().expect("autonomous TR-BDF2 stage").time;
            let power = self.circuit.phase_noise_power(t, &step.bias, &current)?;
            // reverse already integrated a constant current through both stages.
            variance += power / (2. * (step.end - step.start));
        }
        let c = variance / shot.period;
        if !c.is_finite() {
            return Err(error("non-finite phase diffusion"));
        }
        Ok(PhaseDiffusion {
            c,
            f0_hz: 1. / shot.period,
        })
    }

    /// Absolute time and MNA state, including the verified endpoint.
    pub fn samples(&self) -> impl Iterator<Item = (f64, &[f64])> {
        self.samples.iter().map(|(t, x)| (*t, x.as_ref()))
    }
}

/// Timing variance accumulated per second and the carrier of the verified orbit.
#[derive(Clone, Copy, Debug)]
pub struct PhaseDiffusion {
    /// Diffusion coefficient in seconds (s²/s).
    pub c: f64,
    pub f0_hz: f64,
}

impl PhaseDiffusion {
    /// Single-sideband Lorentzian phase noise in dBc/Hz at an offset in Hz.
    pub fn l_dbc_per_hz(&self, offset_hz: f64) -> Result<f64> {
        if !offset_hz.is_finite()
            || offset_hz < 0.
            || !self.f0_hz.is_finite()
            || self.f0_hz <= 0.
            || !self.c.is_finite()
            || self.c < 0.
        {
            return Err(error(
                "invalid phase noise offset, carrier or diffusion coefficient",
            ));
        }
        if self.c == 0. {
            return Ok(f64::NEG_INFINITY);
        }
        // Evaluate log(rate / ((pi*rate)^2 + offset^2)) without forming
        // the linewidth, which can underflow even for a finite dB result.
        let log_rate = 2. * self.f0_hz.ln() + self.c.ln();
        let width = std::f64::consts::PI.ln() + log_rate;
        let offset = offset_hz.ln();
        let log_sum = 2. * width.max(offset) + (-2. * (width - offset).abs()).exp().ln_1p();
        Ok((10. / std::f64::consts::LN_10) * (log_rate - log_sum))
    }
}

fn phase(hz: f64, t: f64) -> Complex64 {
    let (s, c) = (TAU * (hz * t).fract()).sin_cos();
    Complex64::new(c, s)
}

/// Complex voltage/current at the strobe and its Fourier coefficient at f + k/T.
pub struct PacPoint {
    pub strobe: Complex64,
    pub sideband: Complex64,
}

impl ForcedOrbit {
    /// The phasor of the additive MNA RHS is referenced to the initial strobe.
    pub fn pac(&self, hz: f64, rhs: &[Complex64], probe: Node, sideband: i32) -> Result<PacPoint> {
        let n = self.initial.len();
        let output_hz = hz + f64::from(sideband) / self.period;
        if !hz.is_finite()
            || !(output_hz * self.period).is_finite()
            || rhs.len() != n
            || probe.0 >= n
            || rhs.iter().any(|z| !z.is_finite())
        {
            return Err(error("invalid PAC frequency, probe or drive"));
        }
        let bandwidth = hz
            .abs()
            .max(output_hz.abs())
            .max(f64::from(sideband).abs() / self.period);
        if self
            .steps
            .iter()
            .any(|s| bandwidth * (s.end - s.start) >= 0.5)
        {
            return Err(error("PAC sideband exceeds the orbit mesh Nyquist limit"));
        }
        let mut drive = vec![Complex64::default(); n];
        for (&row, &v) in self.residual_rows.iter().zip(rhs) {
            if row != GROUND {
                drive[row.0] += v;
            }
        }
        let sweep = |initial: &[f64], imaginary: bool, visit: &mut dyn FnMut(f64, f64)| {
            let mut work = vec![0.; n];
            let mut x = initial.to_vec();
            visit(self.start, x[probe.0]);
            for step in &self.steps {
                x = step.forward(&x, &mut work, |t, b| {
                    let p = phase(hz, t - self.start);
                    for (b, &v) in b.iter_mut().zip(&drive) {
                        let v = v * p;
                        *b += if imaginary { v.im } else { v.re };
                    }
                });
                visit(step.end, x[probe.0]);
            }
            x
        };
        let zero = vec![0.; n];
        let mut forcing = sweep(&zero, false, &mut |_, _| {});
        forcing.extend(sweep(&zero, true, &mut |_, _| {}));
        let x0 = self.boundary(hz, &forcing, false)?;
        let strobe = Complex64::new(x0[probe.0], x0[n + probe.0]);
        let mut coefficient = Complex64::default();
        for (k, x) in x0.chunks(n).enumerate() {
            let mut prev = (self.start, Complex64::default());
            sweep(x, k == 1, &mut |t, value| {
                let v = if k == 0 {
                    Complex64::new(value, 0.)
                } else {
                    Complex64::new(0., value)
                };
                let sample = phase(-output_hz, t - self.start) * v;
                coefficient += (sample + prev.1) * (0.5 * (t - prev.0) / self.period);
                prev = (t, sample);
            });
        }
        if !coefficient.is_finite() {
            return Err(error("non-finite PAC sideband"));
        }
        Ok(PacPoint {
            strobe,
            sideband: coefficient,
        })
    }
}

/// An independent noise source. All of its weighted MNA injections are coherent.
pub struct NoiseSource {
    pub rows: Vec<(Node, f64)>,
    pub spectrum: NoiseSpectrum,
}

impl NoiseSource {
    pub fn between(positive: Node, negative: Node, spectrum: NoiseSpectrum) -> Self {
        Self {
            rows: vec![(positive, 1.), (negative, -1.)],
            spectrum,
        }
    }

    pub(crate) fn white_density(&self, dim: usize) -> Result<f64> {
        let NoiseSpectrum::White(psd) = self.spectrum else {
            return Err(error(
                "periodic noise supports white sources only; modulated 1/f flicker noise is unsupported",
            ));
        };
        if !psd.is_finite() || psd < 0. {
            return Err(error("invalid periodic white noise density"));
        }
        if self
            .rows
            .iter()
            .any(|&(node, weight)| !weight.is_finite() || (node != GROUND && node.0 >= dim))
        {
            return Err(error("invalid periodic white noise injection"));
        }
        Ok(psd)
    }
}

pub enum NoiseSpectrum {
    /// One-sided white density in A²/Hz (V²/Hz for a KVL source).
    White(f64),
    Flicker,
}

#[derive(Clone, Copy, PartialEq)]
pub enum NoiseReadout {
    /// Once-per-period samples, folded to the first Nyquist interval.
    Sampled,
    /// Continuous output spectrum, averaged over the forcing period.
    TimeAverage,
}

impl ForcedOrbit {
    fn check_stability(&self) -> Result<()> {
        // Removing zero columns and the corresponding rows only drops zero
        // eigenvalues (algebraic unknowns can outnumber dynamic ones).
        let n = self.initial.len();
        let mut columns = Vec::new();
        let mut basis = vec![0.; n];
        let mut one_norm = 0_f64;
        for j in 0..n {
            basis[j] = 1.;
            let column = self.product(&basis, false);
            basis[j] = 0.;
            let sum: f64 = column.iter().map(|v| v.abs()).sum();
            if !sum.is_finite() {
                return Err(error("non-finite PNoise monodromy"));
            }
            if sum > 0. {
                columns.push((j, column));
                one_norm = one_norm.max(sum);
            }
        }
        // Leave room for accumulated stage-solve roundoff at the unit circle.
        let tol = 8. * f64::EPSILON * self.steps.len() as f64;
        if one_norm < 1. - tol {
            return Ok(());
        }
        let phi = columns
            .iter()
            .map(|(i, _)| {
                columns
                    .iter()
                    .map(|(_, col)| Complex64::new(col[*i], 0.))
                    .collect()
            })
            .collect();
        let multipliers = crate::passive::eigen(phi)?;
        if multipliers
            .iter()
            .any(|mu| !mu.is_finite() || mu.abs() > 1. + tol)
        {
            return Err(error("PNoise requires a stable orbit with all Floquet multipliers inside the unit circle"));
        }
        if multipliers.iter().any(|mu| mu.abs() >= 1. - tol) {
            return Err(error(
                "PNoise stability is numerically undecidable near the unit circle",
            ));
        }
        Ok(())
    }

    fn reverse_readout(
        &self,
        hz: f64,
        probe: Node,
        readout: NoiseReadout,
        terminal: &[f64],
        mut visit: impl FnMut(&Step, &[f64], &[f64]) -> Result<()>,
    ) -> Result<Vec<f64>> {
        let n = self.initial.len();
        let (real, imag) = terminal.split_at(n);
        let mut bar = [real.to_vec(), imag.to_vec()];
        let mut current = [vec![0.; n], vec![0.; n]];
        let mut work = vec![0.; n];
        for s in self.steps.iter().rev() {
            let weight = |t| {
                if readout == NoiseReadout::Sampled {
                    return Complex64::default();
                }
                phase(-hz, t - self.start) * (0.5 * (s.end - s.start) / self.period)
            };
            let right = weight(s.end);
            let left = weight(s.start);
            for (k, (v, u)) in bar.iter_mut().zip(&mut current).enumerate() {
                v[probe.0] += [right.re, right.im][k];
                *v = s.reverse(std::mem::take(v), &mut work, u);
                v[probe.0] += [left.re, left.im][k];
            }
            visit(s, &current[0], &current[1])?;
        }
        let [mut re, im] = bar;
        re.extend(im);
        Ok(re)
    }

    /// One-sided output PSD per Hz on a stable orbit. The callback supplies independent source
    /// densities at each interval's intermediate time and orbit bias. A white
    /// interval-average drive has two-sided variance S/(2h). All implicit
    /// stages see that same drive. Resolve the noise bandwidth on the time mesh.
    pub fn pnoise(
        &self,
        hz: f64,
        probe: Node,
        readout: NoiseReadout,
        mut sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<f64> {
        let n = self.initial.len();
        if probe.0 >= n
            || !hz.is_finite()
            || hz < 0.
            || !(hz * self.period).is_finite()
            || (readout == NoiseReadout::Sampled && hz * self.period > 0.5)
        {
            return Err(error("invalid PNoise frequency or probe"));
        }
        if readout == NoiseReadout::TimeAverage
            && self.steps.iter().any(|s| hz * (s.end - s.start) >= 0.5)
        {
            return Err(error(
                "PNoise frequency exceeds the orbit mesh Nyquist limit",
            ));
        }
        // The orbit biases are frozen for every frequency and attribution callback.
        self.pnoise_validation
            .get_or_init(|| {
                for step in &self.steps {
                    self.circuit
                        .require_white_device_noise(&step.bias, "forced pnoise")?;
                }
                self.check_stability()
            })
            .clone()?;
        // Seed the period-average functional at both endpoints of each
        // interval. Sampled readout instead observes the initial state.
        let mut rhs = vec![0.; 2 * n];
        if readout == NoiseReadout::Sampled {
            rhs[probe.0] = 1.;
        } else {
            rhs = self.reverse_readout(hz, probe, readout, &rhs, |_, _, _| Ok(()))?;
        }
        let terminal = self.boundary(hz, &rhs, true)?;
        let mut power = 0.;
        self.reverse_readout(hz, probe, readout, &terminal, |s, re, im| {
            let h = s.end - s.start;
            let t = s.middle.as_ref().map_or(s.start + h * 0.5, |m| m.time);
            for source in sources(t, &s.bias)? {
                let psd = source.white_density(n)?;
                let mut gain = Complex64::default();
                for (node, weight) in source.rows {
                    if node != GROUND {
                        let row = self.residual_rows[node.0];
                        gain += Complex64::new(crate::voltage(re, row), crate::voltage(im, row))
                            * weight;
                    }
                }
                power += (self.period / h) * psd * gain.norm2();
            }
            Ok(())
        })?;
        if !power.is_finite() {
            return Err(error("non-finite PNoise spectrum"));
        }
        Ok(power)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, NonlinearCapacitor};

    // Unit-radius attracting cycle with angular frequency 1 rad/s. Capacitors
    // supply storage; this device stamps the two autonomous current equations.
    struct Hopf([Node; 2], f64);
    impl crate::DeviceEval for Hopf {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(Vec::new())
        }
        fn flicker_noise_sources(
            &self,
            bias: &[f64],
        ) -> Result<Vec<(Node, Node, crate::PowerLaw)>> {
            Ok(vec![(
                self.0[0],
                GROUND,
                crate::PowerLaw {
                    pwr: bias[0].max(0.),
                    exp: 1.5,
                },
            )])
        }
        fn evaluate(
            &self,
            pt: &crate::EvalPoint<'_>,
            s: &mut crate::LocalStamp,
        ) -> crate::EvalFlags {
            let (x, y) = (pt.x[0], pt.x[1]);
            let r = self.1 * (x * x + y * y - 1.);
            s.clear(2);
            s.f.copy_from_slice(&[x * r + y, y * r - x]);
            s.jf.copy_from_slice(&[
                r + 2. * self.1 * x * x,
                2. * self.1 * x * y + 1.,
                2. * self.1 * x * y - 1.,
                r + 2. * self.1 * y * y,
            ]);
            Default::default()
        }
    }

    fn oscillator(
        y0: f64,
        nonlinear_charge: bool,
        relaxation: f64,
    ) -> Result<(Simulator, AutonomousShooting)> {
        oscillator_on(CircuitBuilder::new(), y0, nonlinear_charge, relaxation)
    }

    fn oscillator_on(
        mut b: CircuitBuilder,
        y0: f64,
        nonlinear_charge: bool,
        relaxation: f64,
    ) -> Result<(Simulator, AutonomousShooting)> {
        let x = b.node("x");
        let y = b.node("y");
        b.capacitor(x, GROUND, 1.);
        b.capacitor(y, GROUND, 1.);
        if nonlinear_charge {
            b.nonlinear_capacitor(NonlinearCapacitor::new(x, GROUND, 0.1, 0.3));
        }
        b.device(Box::new(Hopf([x, y], relaxation)));
        b.ic(y, y0);
        let sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period: TAU * 1.01,
                max_newton: 8,
                atol: 1e-10,
                rtol: 1e-8,
            },
            intervals: 48,
            probe: x,
            v_cross: 0.,
            min_swing: 1.,
            mesh_rtol: 0.002,
        };
        Ok((sim, cfg))
    }

    #[test]
    fn autonomous_shoot_restores_the_live_native_image_on_success_and_failure() -> Result<()> {
        let mut b = CircuitBuilder::new();
        unsafe {
            b.load_osdi_library(crate::mock_fixture::mock_mos())?;
        }
        let drain = b.node("d");
        b.resistor(drain, GROUND, 1.);
        b.add_osdi_instance("mos4", &[], &[], &[], &[drain, GROUND, GROUND, GROUND], 27.)?;
        let (sim, cfg) = oscillator_on(b, -0.9, false, 1.)?;

        // Leave the live native arena at a bias different from the accepted mark.
        let mut bias = sim.x.to_vec();
        bias[drain.0] = 0.75;
        sim.circuit.transient_jacobians(sim.time, &bias)?;
        let entry = sim.circuit.native_snapshot().unwrap();
        for (swing, succeeds) in [(cfg.min_swing, true), (3., false)] {
            let shot = AutonomousOrbit::shoot(
                &sim,
                AutonomousShooting {
                    min_swing: swing,
                    ..cfg
                },
            );
            assert_eq!(shot.is_ok(), succeeds, "{:?}", shot.err());
            let restored = sim.circuit.native_snapshot().unwrap();
            assert_eq!(entry[0].1.epoch(), restored[0].1.epoch());
            assert_eq!(entry[0].1.prev_solve(), restored[0].1.prev_solve());
        }
        Ok(())
    }

    #[test]
    fn nonlinear_charge_period_column_matches_normalized_mesh_difference() -> Result<()> {
        let (mut sim, mut cfg) = oscillator(-0.8, true, 1.)?;
        cfg.intervals = 5;
        let period = 1.25;
        // Test dPhi/dT at a nonzero absolute start and away from closure.
        sim.time = 3.;
        let mark = sim.snapshot()?;
        let make = |t| Shot::record(&mut sim.replay(&mark)?, sim.x.clone(), t, cfg);
        let shot = make(period)?;
        let eps = 1e-5;
        let plus = make(period * (1. + eps))?;
        let minus = make(period * (1. - eps))?;
        for (i, &column) in shot.period_column.iter().enumerate() {
            let fd = (plus.steps.last().unwrap().state[i] - minus.steps.last().unwrap().state[i])
                / (2. * eps);
            assert!((column - fd).abs() < 1e-7, "{column} vs {fd}");
        }
        Ok(())
    }

    #[test]
    fn phase_adjoint_satisfies_physical_border() -> Result<()> {
        let (sim, cfg) = oscillator(-0.8, true, 1.)?;
        // Away from the limit cycle Phi need not have a unit eigenvalue.
        // Use a nonzero probe index so the section column is observable.
        let mark = sim.snapshot()?;
        let shot = Shot::record(&mut sim.replay(&mark)?, sim.x.clone(), 1.25, cfg)?;
        let probe = Node(1);
        let p0 = shot.phase_adjoint(probe)?;
        let normalization: f64 = p0
            .iter()
            .zip(&shot.period_column)
            .map(|(p, c)| p * c / shot.period)
            .sum();
        assert!((normalization - 1.).abs() < 1e-9);
        // Test against forward products independently of Step::reverse.
        let mut tangent = vec![1., 0.];
        let mut work = vec![0.; 2];
        for step in &shot.steps {
            tangent = step.forward(&tangent, &mut work, |_, _| {});
        }
        let phi_t_p0_0: f64 = tangent.iter().zip(&p0).map(|(v, p)| v * p).sum();
        assert!((p0[0] - phi_t_p0_0).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn phase_diffusion_rejects_repelling_cycle() -> Result<()> {
        let (sim, cfg) = oscillator(-1., false, -0.05)?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        let err = orbit.phase_diffusion().unwrap_err();
        assert!(err.to_string().contains("transverse Floquet"), "{err}");
        Ok(())
    }

    #[test]
    fn phase_diffusion_rejects_flicker_active_on_part_of_the_cycle() -> Result<()> {
        let (sim, cfg) = oscillator(-1., false, 1.)?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        let err = orbit.phase_diffusion().unwrap_err();
        assert!(err.to_string().contains("nonzero device flicker"), "{err}");
        Ok(())
    }

    #[test]
    fn lorentzian_handles_extreme_linewidths_and_invalid_inputs() -> Result<()> {
        let tiny = PhaseDiffusion {
            f0_hz: 1e-150,
            c: 1e-150,
        };
        assert!((tiny.l_dbc_per_hz(1.)? + 4500.).abs() < 1e-10);
        let peak = 4500. - 20. * std::f64::consts::PI.log10();
        assert!((tiny.l_dbc_per_hz(0.)? - peak).abs() < 1e-10);
        for (carrier, diffusion, offset) in [
            (0., 0., 1.),
            (-1., 1., 1.),
            (f64::INFINITY, 1., 0.),
            (1., -1., 0.),
            (1., f64::NAN, 0.),
            (1., 0., -1.),
        ] {
            assert!(PhaseDiffusion {
                f0_hz: carrier,
                c: diffusion
            }
            .l_dbc_per_hz(offset)
            .is_err());
        }
        assert_eq!(
            PhaseDiffusion { f0_hz: 1., c: 0. }.l_dbc_per_hz(0.)?,
            f64::NEG_INFINITY
        );
        Ok(())
    }

    #[test]
    fn parallel_rlc_phase_diffusion_matches_thermal_noise() -> Result<()> {
        const C: f64 = 200e-12;
        const L: f64 = 50e-9;
        const R: f64 = 4e3;
        const A: f64 = 0.7;
        // A noiseless radial restoring force stabilizes the tank energy.
        // In (v, sqrt(L/C)*i) coordinates it leaves d(theta)/dt constant,
        // so the exact voltage PPV is a sinusoid with amplitude 1/(omega*C*A)
        // for injected current. The only noisy component is the parallel R.
        struct Restore([Node; 2]);
        impl crate::DeviceEval for Restore {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn is_time_invariant(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
                Ok(vec![])
            }
            fn evaluate(
                &self,
                pt: &crate::EvalPoint<'_>,
                s: &mut crate::LocalStamp,
            ) -> crate::EvalFlags {
                let (v, i) = (pt.x[0], pt.x[1]);
                let alpha = 0.2 / (L * C).sqrt();
                let radial = (v * v + (L / C) * i * i) / (A * A) - 1.;
                let dv = 2. * v / (A * A);
                let di = 2. * (L / C) * i / (A * A);
                s.clear(2);
                s.f.copy_from_slice(&[C * alpha * v * radial, -L * alpha * i * radial]);
                s.jf.copy_from_slice(&[
                    C * alpha * (radial + v * dv),
                    C * alpha * v * di,
                    -L * alpha * i * dv,
                    -L * alpha * (radial + i * di),
                ]);
                Default::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let v = b.node("tank");
        let out = b.node("probe");
        let i = b.inductor(v, GROUND, L);
        b.capacitor(v, GROUND, C);
        b.resistor(v, GROUND, R);
        b.vccs(v, GROUND, v, GROUND, -1. / R);
        b.device(Box::new(Restore([v, i])));
        // Algebraic voltage probe makes the full MNA charge Jacobian singular.
        b.vcvs(out, GROUND, v, GROUND, 1.);
        b.ic(i, -A * (C / L).sqrt());
        let sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
        let orbit = AutonomousOrbit::shoot(
            &sim,
            AutonomousShooting {
                shooting: Shooting {
                    period: TAU * (L * C).sqrt(),
                    max_newton: 8,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
                intervals: 96,
                probe: out,
                v_cross: 0.,
                min_swing: A,
                mesh_rtol: 0.001,
            },
        )?;
        let noise = orbit.phase_diffusion()?;
        for df in [1e4, 1e5, 1e6] {
            let expected =
                10. * (1.380649e-23 * 300.15 / (R * C * C * A * A * (TAU * df).powi(2))).log10();
            let actual = noise.l_dbc_per_hz(df)?;
            eprintln!("parallel RLC at {df} Hz: {actual:.6} vs {expected:.6} dBc/Hz");
            assert!((actual - expected).abs() <= 0.1, "{actual} vs {expected}");
        }
        let half_width = std::f64::consts::PI * noise.f0_hz.powi(2) * noise.c;
        let peak = noise.l_dbc_per_hz(0.)?;
        assert!((peak - noise.l_dbc_per_hz(half_width)? - 10. * 2_f64.log10()).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn slow_amplitude_correction_precedes_section_verification() -> Result<()> {
        let (sim, mut cfg) = oscillator(-0.87, false, 0.005)?;
        cfg.shooting.period = TAU;
        cfg.shooting.atol = 0.01;
        cfg.intervals = 96;
        cfg.min_swing = 1.9;
        let mark = sim.snapshot()?;
        let shot = Shot::record(&mut sim.replay(&mark)?, sim.x.clone(), TAU, cfg)?;
        assert!(shot.error <= 1. && shot.verify_section(cfg).is_err());
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        assert!(orbit.newton_iterations > 0);
        Ok(())
    }

    #[test]
    fn shooting_rejects_registered_norton_ports() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, GROUND, 1.);
        b.norton_port(p, None, 1e-4, 0.)?;
        let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period: 1.,
                max_newton: 1,
                atol: 1e-6,
                rtol: 1e-5,
            },
            probe: p,
            v_cross: 0.,
            min_swing: 0.1,
            intervals: 8,
            mesh_rtol: 0.01,
        };
        for failure in [
            ForcedOrbit::shoot(&sim, cfg.shooting).err(),
            AutonomousOrbit::shoot(&sim, cfg).err(),
        ] {
            assert!(failure.unwrap().to_string().contains("Norton"));
        }
        Ok(())
    }

    #[test]
    fn verifies_fundamental_and_rejects_wrong_section_or_mesh() -> Result<()> {
        let (mut sim, cfg) = oscillator(-0.9, false, 1.)?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        assert!((orbit.period / TAU - 1.).abs() < 0.001);
        assert_eq!(sim.time, 0.);
        for (m, (t, _)) in orbit.samples().enumerate() {
            assert_eq!(t, orbit.period * (m as f64 / (2 * cfg.intervals) as f64));
        }
        let rejection = |s: &Simulator, cfg| {
            AutonomousOrbit::shoot(s, cfg)
                .err()
                .expect("accepted invalid orbit")
                .to_string()
        };
        let mut twice = cfg;
        twice.shooting.period *= 2.;
        assert!(rejection(&sim, twice).contains("found 2"));
        assert!(rejection(
            &sim,
            AutonomousShooting {
                mesh_rtol: 1e-10,
                ..cfg
            }
        )
        .contains("mesh disagreement"));
        let (falling, _) = oscillator(1., false, 1.)?;
        assert!(rejection(&falling, cfg).contains("rising crossing"));
        let (dc, _) = oscillator(0., false, 1.)?;
        assert!(rejection(&dc, cfg).contains("DC"));
        sim.config.method = Method::BackwardEuler;
        assert!(rejection(&sim, cfg).contains("TR-BDF2"));
        Ok(())
    }

    #[test]
    fn shoots_nonlinear_charge_from_a_cold_capacitor() -> Result<()> {
        // Manufacture I(t)=dQ(v(t))/dt+Gv(t) for a known periodic solution.
        let v = |t: f64| 0.5 + 0.2 * (TAU * t).cos();
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.resistor(out, GROUND, 5.);
            b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 0.4, 0.7));
            b.smooth_current(GROUND, out, move |t| {
                let x = v(t);
                let dx = -0.2 * TAU * (TAU * t).sin();
                let ddx = -0.2 * TAU * TAU * (TAU * t).cos();
                let c = 0.4 + 2.1 * x * x;
                (c * dx + 0.2 * x, c * ddx + 4.2 * x * dx * dx + 0.2 * dx)
            });
            let h = 1. / 512.;
            let sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    initial_step: h,
                    max_step: h,
                    adaptive: false,
                    ..Config::default()
                },
                vec![],
                false,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1.,
                    max_newton: 10,
                    atol: 1e-9,
                    rtol: 1e-7,
                },
            )?;
            assert!(orbit.newton_iterations() > 1);
            assert_eq!(sim.time, 0.);
            for (t, x) in orbit.samples() {
                assert!(
                    (x[out.0] - v(t)).abs() < 0.003,
                    "{method:?} at {t}: {} vs {}",
                    x[out.0],
                    v(t)
                );
            }
        }
        Ok(())
    }
}
