//! Period, frequency and white timing diffusion on the refined mesh of
//! [AutonomousOrbit]. The phase section is a fixed rising probe voltage.
//!
//! Write M = d Phi/d x0 and b = T d Phi/d T for the one-period shooting
//! map. Eliminating the implicit stages from the periodic adjoint gives
//!
//! ```text
//! (I - M^T) z + grad(phi) eta = 0,     b^T z = 1.
//! dT/dp = -T z^T Phi_p,               df/dp = -(dT/dp)/T².
//! ```
//!
//! A single reverse accumulation of the flow and charge weights serves
//! every parameter. The number of linear solves is independent of the
//! number of parameters. Local stamp contractions still cost work per axis.
//!
//! A time-discrete integrator generally preserves only *discrete* phase
//! shifts. The unpinned monodromy can have a multiplier close to, but
//! different from, one. We measure it, require an isolated neutral mode,
//! and solve its left eigenproblem separately from the pinned derivative.
//! The PPV uses the endpoint residual coordinates and the backward charge
//! difference for its time normalization. Neither this local normalization
//! nor the Floquet multiplier enters the period gradient.

use crate::{
    adjoint::{LuTemplatePool, TransientParameter},
    checkpoint_sens::MosPartial,
    error,
    floquet::{gmres, projected_values, AutonomousOrbit, AutonomousShooting},
    linear::{all_finite, parallel, Matrix},
    sparse_lu::StoredLu,
    Circuit, DcMismatchDerivative, LocalStamp, Result, Simulator, GAMMA, GROUND,
};
use std::sync::Arc;
use zams_osdi::abi::ANALYSIS_TRAN;

/// A signed derivative in seconds and Hz per native parameter unit.
#[derive(Clone, Copy, Debug, Default)]
pub struct Sensitivity {
    pub nominal: f64,
    pub dt_dp: f64,
    pub df_dp: f64,
}

impl Sensitivity {
    // The local contraction is d(log T)/dp, so neither conversion
    // needs T squared (which could underflow or overflow).
    fn new(period: f64, d: DcMismatchDerivative) -> Result<Self> {
        let dt_dp = period * d.derivative;
        let df_dp = -period.recip() * d.derivative;
        if !all_finite(&[dt_dp, df_dp, d.nominal, d.nominal * d.derivative]) {
            return Err(error("non-finite oscillator sensitivity"));
        }
        Ok(Self {
            nominal: d.nominal,
            dt_dp,
            df_dp,
        })
    }
}

/// Timing adjoint of a verified free-running oscillator.
#[derive(Clone, Debug)]
pub struct PpvAdjoint {
    pub period: f64,
    pub f0_hz: f64,
    /// Two-sided timing variance per second (s²/s).
    pub c: f64,
    /// RMS timing jitter over one period, in seconds.
    pub sigma_c: f64,
    /// Residual-row PPVs at x1, ..., xN. The last point is the phase seam.
    pub ppv: Vec<Vec<f64>>,
    /// Maximum absolute defect in v^T (Q_k - Q_{k-1})/h = 1.
    pub normalization_error: f64,
    /// Measured phase multiplier of the fixed-period discrete map.
    /// Orbits with |mu - 1| > 1e-6 require mesh refinement.
    pub phase_multiplier: f64,
    /// Relative infinity norm of the left eigenvector residual in
    /// coordinates scaled by peak state magnitudes with a floor set by
    /// the shooting tolerances.
    pub floquet_residual: f64,
    /// Derivatives in request order.
    pub gradients: Vec<Sensitivity>,
    /// Indices by decreasing |p/f0 df0/dp|, ties in request order.
    pub ranking: Vec<usize>,
    samples: Vec<Sample>,
}

struct Projection {
    ppv: Vec<Vec<f64>>,
    normalization_error: f64,
    floquet_residual: f64,
    c: f64,
    sigma_c: f64,
}

const W: f64 = 1. / (GAMMA * (2. - GAMMA));

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn transpose_add(m: &Matrix, x: &[f64], scale: f64, out: &mut [f64]) {
    for (i, &v) in x.iter().enumerate() {
        for &(j, a) in m.row(i) {
            out[j] += scale * a * v;
        }
    }
}

// With a = 2/(gamma h), the two residuals, including sources in F, are
//   Fm + F0 + a (Qm - Q0)
//   Fe      + a (Qe - Q0 - W (Qm - Q0)).
// Both implicit Jacobians are G + a C. The two drives are -T dR/dT.
struct Interval {
    a: f64,
    g0: Matrix,
    c0: Matrix,
    cm: Matrix,
    middle: StoredLu,
    end: StoredLu,
    drive_m: Vec<f64>,
    drive_e: Vec<f64>,
    qdot: Vec<f64>,
}

struct Sweep {
    middle: Vec<f64>,
    left: Vec<f64>,
    work: Vec<f64>,
}

impl Sweep {
    fn new(n: usize) -> Self {
        Self {
            middle: vec![0.; n],
            left: vec![0.; n],
            work: vec![0.; n],
        }
    }

    // Leave the two residual multipliers available to the caller until
    // the next step. bar enters as a state covector and leaves as lambda_e.
    fn pull(&mut self, step: &Interval, bar: &mut [f64]) {
        let a = step.a;
        step.end.solve_transpose(bar, &mut self.work);
        self.middle.fill(0.);
        transpose_add(&step.cm, bar, a * W, &mut self.middle);
        step.middle
            .solve_transpose(&mut self.middle, &mut self.work);
        self.left.fill(0.);
        transpose_add(&step.c0, bar, a * (1. - W), &mut self.left);
        transpose_add(&step.c0, &self.middle, a, &mut self.left);
        transpose_add(&step.g0, &self.middle, -1., &mut self.left);
    }

    // Apply M^T and b^T together, without forming a dense monodromy.
    fn product(&mut self, steps: &[Interval], bar: &mut [f64]) -> f64 {
        let mut period = 0.;
        for step in steps.iter().rev() {
            self.pull(step, bar);
            period += dot(&self.middle, &step.drive_m) + dot(bar, &step.drive_e);
            bar.copy_from_slice(&self.left);
        }
        period
    }
}

#[derive(Clone, Debug)]
struct Sample {
    time: f64,
    state: Arc<[f64]>,
    // Coefficients of the partials of F and Q at fixed bias.
    weights: Vec<(f64, f64)>,
}

impl Sample {
    fn new(time: f64, state: Arc<[f64]>) -> Self {
        Self {
            time,
            weights: vec![(0., 0.); state.len()],
            state,
        }
    }
}

struct Mesh {
    period: f64,
    steps: Vec<Interval>,
    samples: Vec<Sample>,
    scale: Vec<f64>,
}

impl Mesh {
    // Reconstruct each closed trajectory from its own seam. Check the fine
    // mesh against every published endpoint and both meshes at closure.
    fn replay(
        sim: &mut Simulator,
        orbit: &AutonomousOrbit,
        cfg: AutonomousShooting,
        coarse: bool,
    ) -> Result<Self> {
        let n = sim.x.len();
        let mut path = orbit.samples();
        let (start, x0) = path.next().ok_or_else(|| error("empty shooting orbit"))?;
        let p = cfg.probe.0;
        let (count, t, x0) = if coarse {
            (
                cfg.intervals,
                orbit.coarse_period,
                orbit.coarse_initial.as_ref(),
            )
        } else {
            (2 * cfg.intervals, orbit.period, x0)
        };
        let h = t / count as f64;
        let tol = cfg.shooting;
        if cfg.intervals < 2
            || !(h.is_finite() && h > 0. && t.recip().is_finite())
            || !(cfg.mesh_rtol.is_finite() && cfg.mesh_rtol > 0.)
            || !(tol.period.is_finite()
                && tol.period > 0.
                && (0.5..=2.).contains(&(t / tol.period)))
            || !(orbit.coarse_period > 0.
                && (orbit.period / orbit.coarse_period - 1.).abs() <= cfg.mesh_rtol)
            || start != sim.time
            || n != x0.len()
            || p >= n
            || x0[p] != cfg.v_cross
            || !(cfg.min_swing.is_finite() && cfg.min_swing > 0.)
            || !(tol.atol.is_finite() && tol.atol > 0. && tol.rtol.is_finite() && tol.rtol >= 0.)
            || !(0. ..=1.).contains(&orbit.closure_error)
        {
            return Err(error("invalid periodic orbit, mesh or phase section"));
        }
        sim.x = x0.into();
        sim.config.adaptive = false;
        let mut pool = LuTemplatePool::new();
        let mut jac = sim.circuit.transient_jacobians(start, x0)?;
        let mut q0 = sim.circuit.charges_at(start, x0)?;
        let mut samples = vec![Sample::new(start, sim.x.clone())];
        let mut steps = Vec::new();
        // Below the shooting norm's absolute/relative crossover, peak
        // currents can be pure roundoff. Inverting such a peak hides large
        // adjoint errors on an unloaded branch. Cap the floor at unit
        // scale, also covering absolute-only shooting (rtol = 0).
        let floor = tol.atol / tol.rtol.max(tol.atol);
        let mut scale: Vec<_> = x0.iter().map(|x| x.abs().max(floor)).collect();
        let (mut low, mut high) = (x0[p], x0[p]);
        // Use the shooting verification norm for every landing and the seam.
        // Reconstructing the initial charge (e.g. across a biased capacitor)
        // can change the last bits of an otherwise identical trajectory.
        let matches = |a: &[f64], b: &[f64]| {
            a.len() == b.len()
                && a.iter().zip(b).all(|(x, y)| {
                    let bound = tol.atol + tol.rtol * x.abs().max(y.abs());
                    bound.is_finite() && (x - y).abs() <= bound
                })
        };
        for i in 1..=count {
            let time = start + t * (i as f64 / count as f64);
            if time <= sim.time {
                return Err(error("shooting orbit does not match the fixed period mesh"));
            }
            sim.config.max_step = time - sim.time;
            let s = sim.fixed_mesh_step(time)?;
            if !all_finite(&s.stage)
                || !coarse
                    && !path
                        .next()
                        .is_some_and(|(end, expected)| end == time && matches(&s.last, expected))
            {
                return Err(error("PPV replay diverged from verified shooting orbit"));
            }
            // Linearize and contract on the same uninterrupted replay.
            let state = &s.last;
            let tm = s.time_at(GAMMA);
            let c = &sim.circuit;
            let (gm, cm) = c.transient_jacobians(tm, &s.stage)?;
            let (g0, c0) = std::mem::replace(&mut jac, c.transient_jacobians(time, state)?);
            let qm = c.charges_at(tm, &s.stage)?;
            let qe = c.charges_at(time, state)?;
            let a = 2. / (GAMMA * (time - s.start));
            let mut drive_m = Vec::with_capacity(n);
            let mut drive_e = Vec::with_capacity(n);
            let mut qdot = Vec::with_capacity(n);
            for j in 0..n {
                let dm = qm[j] - q0[j];
                let de = qe[j] - q0[j];
                drive_m.push(a * dm);
                drive_e.push(a * (de - W * dm));
                qdot.push(de / h);
                scale[j] = scale[j].max(state[j].abs()).max(s.stage[j].abs());
            }
            q0 = qe;
            steps.push(Interval {
                a,
                g0,
                c0,
                middle: pool.linearize(&gm, &cm, a, &[])?.into_stored(),
                end: pool.linearize(&jac.0, &jac.1, a, &[])?.into_stored(),
                cm,
                drive_m,
                drive_e,
                qdot,
            });
            low = low.min(state[p]).min(s.stage[p]);
            high = high.max(state[p]).max(s.stage[p]);
            samples.push(Sample::new(tm, s.stage.into()));
            samples.push(Sample::new(time, s.last));
        }
        if !matches(&sim.x, x0) {
            return Err(error("PPV replay diverged at the oscillator seam"));
        }
        if high - low < cfg.min_swing
            || samples[1].state[p] <= x0[p]
            || samples[2 * count - 1].state[p] >= x0[p]
        {
            return Err(error("open, damped or unpinned oscillator orbit"));
        }
        // Even a positive atol can underflow in the crossover ratio.
        // A coordinate that stayed identically zero then has no natural scale.
        for value in &mut scale {
            if *value == 0. {
                *value = 1.;
            }
        }
        Ok(Self {
            period: t,
            steps,
            samples,
            scale,
        })
    }

    // S M^T S^-1 in the equilibrated replay coordinates.
    fn product(&self, sweep: &mut Sweep, x: &[f64], out: &mut [f64]) -> f64 {
        for ((b, v), s) in out.iter_mut().zip(x).zip(&self.scale) {
            *b = v / s;
        }
        let period = sweep.product(&self.steps, out);
        for (b, s) in out.iter_mut().zip(&self.scale) {
            *b *= s;
        }
        period
    }

    fn phase_multiplier(&self, sweep: &mut Sweep) -> Result<f64> {
        let n = self.scale.len();
        let values = projected_values(n, n, 24, |v| {
            let mut image = vec![0.; n];
            self.product(sweep, v, &mut image);
            Ok(image)
        })
        .map_err(|e| error(e.to_string()))?;
        let (&mu, rest) = values
            .split_first()
            .ok_or_else(|| error("missing oscillator phase mode"))?;
        // Resolve a unique real phase mode. All transverse modes must
        // decay by more than the uncertainty in the neutral multiplier.
        let drift = (mu.re - 1.).abs();
        let tolerance = 8. * f64::EPSILON * self.steps.len() as f64;
        if mu.im.abs() > 1e-9 || rest.iter().any(|z| z.abs() >= 1. - drift - tolerance) {
            return Err(error(format!(
                "unresolved oscillator phase or unstable cycle, leading multiplier {mu:?}"
            )));
        }
        Ok(mu.re)
    }

    // At shift 1 this is the transpose of the phase-pinned shooting
    // Newton system. At the measured phase multiplier the section
    // multiplier must vanish, giving a left Floquet vector.
    fn border(&self, sweep: &mut Sweep, probe: usize, shift: f64) -> Result<Vec<f64>> {
        let n = self.scale.len();
        let mut rhs = vec![0.; n + 1];
        rhs[n] = 1.;
        let mut z = gmres(
            &rhs,
            8. * f64::EPSILON * self.steps.len() as f64,
            1e-12,
            |v, out| {
                let (state, bottom) = out.split_at_mut(n);
                bottom[0] = self.product(sweep, v, state);
                for (y, x) in state.iter_mut().zip(v) {
                    *y = shift * x - *y;
                }
                state[probe] += v[n];
            },
        )?;
        z.pop();
        for (x, s) in z.iter_mut().zip(&self.scale) {
            *x /= s;
        }
        if !all_finite(&z) {
            return Err(error("non-finite shooting adjoint"));
        }
        Ok(z)
    }

    fn contract(&mut self, sweep: &mut Sweep, mut z: Vec<f64>) -> Result<()> {
        let mut normalization = 0.;
        for (i, step) in self.steps.iter().enumerate().rev() {
            sweep.pull(step, &mut z);
            normalization += dot(&sweep.middle, &step.drive_m) + dot(&z, &step.drive_e);
            let a = step.a;
            for (j, (&lm, &le)) in sweep.middle.iter().zip(&z).enumerate() {
                let left = &mut self.samples[2 * i].weights[j];
                left.0 += lm;
                left.1 += a * ((W - 1.) * le - lm);
                self.samples[2 * i + 1].weights[j] = (lm, a * (lm - W * le));
                let end = &mut self.samples[2 * i + 2].weights[j];
                end.0 += le;
                end.1 += a * le;
            }
            std::mem::swap(&mut z, &mut sweep.left);
        }
        if !normalization.is_finite() || (normalization - 1.).abs() > 1e-9 {
            return Err(error("unresolved period adjoint normalization"));
        }
        Ok(())
    }

    fn project(
        &self,
        sweep: &mut Sweep,
        circuit: &Circuit,
        mu: f64,
        mut z: Vec<f64>,
        period: f64,
    ) -> Result<Projection> {
        let seed = z.clone();
        let mut ppv = Vec::with_capacity(self.steps.len());
        let mut normalization_error = 0_f64;
        let h = period / self.steps.len() as f64;
        let mut variance = 0.;
        for (i, step) in self.steps.iter().enumerate().rev() {
            sweep.pull(step, &mut z);
            // An impulse in the endpoint equation maps to state via
            // (G_e + a C_e)^-1. Thus lambda_e is the left mode in
            // residual coordinates, even for singular charge matrices.
            let norm = dot(&z, &step.qdot);
            if !(norm.is_finite() && norm > 0.) {
                return Err(error("singular PPV charge normalization"));
            }
            let v: Vec<_> = z.iter().map(|x| x / norm).collect();
            let defect = (dot(&v, &step.qdot) - 1.).abs();
            if !defect.is_finite() || defect > 1e-9 || !all_finite(&v) {
                return Err(error("unresolved PPV charge normalization"));
            }
            normalization_error = normalization_error.max(defect);
            let end = &self.samples[2 * i + 2];
            // Circuit white PSDs are one-sided. DMR uses two-sided S_j.
            let power = circuit.phase_noise_power(end.time, &end.state, &v)?;
            if !(power.is_finite() && power >= 0.) {
                return Err(error("invalid white-noise phase power"));
            }
            variance += 0.5 * h * power;
            ppv.push(v);
            std::mem::swap(&mut z, &mut sweep.left);
        }
        let mut norm = 0_f64;
        let mut defect = 0_f64;
        for ((x, y), s) in z.iter().zip(&seed).zip(&self.scale) {
            norm = norm.max((s * y).abs());
            defect = defect.max((s * (x - mu * y)).abs());
        }
        let floquet_residual = defect / norm;
        if !all_finite(&z) || !floquet_residual.is_finite() || floquet_residual > 1e-9 {
            return Err(error("unresolved left Floquet eigenvector"));
        }
        ppv.reverse();
        let c = variance / period;
        let sigma_c = (c * period).sqrt();
        if !c.is_finite() || !sigma_c.is_finite() {
            return Err(error("non-finite white timing diffusion"));
        }
        Ok(Projection {
            ppv,
            normalization_error,
            floquet_residual,
            c,
            sigma_c,
        })
    }
}

// The transient catalog owns passive and source row routing (including
// coupled inductors and KVL rows), and MOS1 W/L with all gate charges.
// For the additional intrinsic process axes use the very same analytic
// device partial as the checkpointed transient solver.
fn derivative(c: &Circuit, name: &str, samples: &[Sample]) -> Result<DcMismatchDerivative> {
    if let Some((base, axis)) = name.rsplit_once('.') {
        let axis = axis.to_ascii_lowercase();
        let axis = if axis == "vth0" { "vto" } else { &axis };
        if matches!(
            axis,
            "vto" | "vt0" | "vth" | "kp" | "lambda" | "cgso" | "cgdo" | "cgbo" | "cox"
        ) {
            if let Some(mos) = c.mos1_instance(base) {
                let mut matches = c
                    .transient_mos1_instances()
                    .filter(|(n, _)| n.eq_ignore_ascii_case(base));
                let (_, meyer) = matches
                    .next()
                    .ok_or_else(|| error("missing MOS1 instance"))?;
                if matches.next().is_some()
                    || meyer && matches!(axis, "vto" | "vt0" | "vth" | "cox")
                {
                    return Err(error(format!(
                        "ambiguous or unsupported MOS1 partial {name}"
                    )));
                }
                let partial = MosPartial::new(mos, None, axis, mos.multiplier)
                    .ok_or_else(|| error(format!("unsupported MOS1 partial {name}")))?;
                let rows = mos.terminals.map(|node| c.residual_row(node));
                let mut derivative = 0.;
                let mut stamp = LocalStamp::default();
                for s in samples {
                    partial.evaluate(s.time, &s.state, ANALYSIS_TRAN, &mut stamp);
                    for (i, &row) in rows.iter().enumerate() {
                        if row != GROUND {
                            let (wf, wq) = s.weights[row.0];
                            derivative += wf * stamp.f[i] + wq * stamp.q[i];
                        }
                    }
                }
                return Ok(DcMismatchDerivative {
                    nominal: partial.nominal,
                    derivative,
                });
            }
        }
    }
    c.transient_derivative(
        &TransientParameter::Primitive(name.to_owned()),
        samples.iter().map(|s| {
            (
                s.time,
                s.state.as_ref(),
                ANALYSIS_TRAN,
                s.weights.as_slice(),
            )
        }),
    )
}

impl PpvAdjoint {
    /// Solve both shooting meshes and differentiate the verified fine mesh.
    /// Parameters are case-insensitive flattened element names, e.g.
    /// R1, Cload, L1, Vdd, Mn.w, Mn.l, Mp.vto (signed) and Mn.kp.
    /// MOS1 axes refer to the assembled, temperature-adjusted device.
    /// The phase threshold stays fixed even for supply derivatives.
    /// For other analytic parameters use [Self::stamp_sensitivity].
    /// The requested named partial must cover all device stamps, so
    /// separate Meyer-gate VTO and COX axes are rejected.
    pub fn shoot(sim: &Simulator, cfg: AutonomousShooting, parameters: &[&str]) -> Result<Self> {
        let orbit = AutonomousOrbit::shoot(sim, cfg)?;
        Self::from_orbit(sim, cfg, &orbit, parameters)
    }

    /// Reuse a converged orbit with the simulator and section used to
    /// shoot it. Independent parameters use the simulator's worker budget.
    /// This differentiates the discrete fine trajectory. Use
    /// [Self::from_orbit_checked] to require N/2N agreement of the readouts.
    pub fn from_orbit(
        sim: &Simulator,
        cfg: AutonomousShooting,
        orbit: &AutonomousOrbit,
        parameters: &[&str],
    ) -> Result<Self> {
        let c = &sim.circuit;
        if sim.x.len() != c.initial().len()
            || !c.supports_adjoint()
            || !c.periodic_memoryless()
            || !c.autonomous_after(sim.time)
            || sim.config.method != crate::Method::TrBdf2
            || !sim.guards.is_empty()
            || !c.norton_drives.is_empty()
            || !c.transitions.is_empty()
            || !c.drivers.is_empty()
            || c.switches.iter().any(|s| s.control.is_some())
            || !c.lumped_channels().is_empty()
            || sim.config.tral.is_some()
            || c.tral.is_some()
            || sim.config.white_noise_seed.is_some()
            || !(1..=256).contains(&sim.config.osdi_workers)
        {
            return Err(error(
                "PPV requires a deterministic autonomous smooth TR-BDF2 circuit with white noise",
            ));
        }
        c.require_white_declarations("oscillator PPV", true)?;
        if cfg.intervals.checked_mul(2) != Some(orbit.samples().skip(1).count()) {
            return Err(error("shooting orbit does not match the fixed period mesh"));
        }
        Self::solve_mesh(sim, cfg, orbit, parameters, false)
    }

    /// Require mesh agreement before reporting converged sensitivities and
    /// diffusion. Return the fine adjoint and the worst relative error across
    /// the period, signed derivatives and white timing diffusion.
    pub fn from_orbit_checked(
        sim: &Simulator,
        cfg: AutonomousShooting,
        orbit: &AutonomousOrbit,
        parameters: &[&str],
    ) -> Result<(Self, f64)> {
        let fine = Self::from_orbit(sim, cfg, orbit, parameters)?;
        // A closed N-grid orbit can still have a frequency derivative
        // dominated by amplitude error. Replay it from its own seam after
        // releasing the fine factorization.
        let coarse = Self::solve_mesh(sim, cfg, orbit, parameters, true)?;
        let error = fine.check_mesh(&coarse, parameters, cfg.mesh_rtol)?;
        Ok((fine, error))
    }

    fn solve_mesh(
        sim: &Simulator,
        cfg: AutonomousShooting,
        orbit: &AutonomousOrbit,
        parameters: &[&str],
        coarse: bool,
    ) -> Result<Self> {
        let mark = sim.snapshot()?;
        sim.with_isolated_replay(&mark, &mut None, |trial| {
            let mut mesh = Mesh::replay(trial, orbit, cfg, coarse)?;
            let mut sweep = Sweep::new(mesh.scale.len());
            let mu = mesh.phase_multiplier(&mut sweep)?;
            // Both meshes need an isolated real mode. The coarse projection
            // uses its measured multiplier only for estimating discretization
            // error. Keep the 1e-6 acceptance bound on the published PPV.
            let drift = (mu - 1.).abs();
            if !coarse && drift > 1e-6 {
                return Err(crate::api::AmsError::FloquetUnresolved(format!(
                    "oscillator phase multiplier {mu} differs from one by {drift:e}, refine the mesh"
                )));
            }
            let period = mesh.period;
            let f0_hz = period.recip();
            let z = mesh.border(&mut sweep, cfg.probe.0, 1.)?;
            mesh.contract(&mut sweep, z)?;
            let mode = mesh.border(&mut sweep, cfg.probe.0, mu)?;
            let c = &trial.circuit;
            let projection = mesh.project(&mut sweep, c, mu, mode, period)?;
            let mut gradients = vec![Sensitivity::default(); parameters.len()];
            parallel(&mut gradients, sim.config.osdi_workers, 1, |i, out| {
                *out = Sensitivity::new(period, derivative(c, parameters[i], &mesh.samples)?)?;
                Ok(())
            })?;
            let score = |i: usize| {
                let g = gradients[i];
                (g.nominal * (g.df_dp / f0_hz)).abs()
            };
            let mut ranking: Vec<_> = (0..parameters.len()).collect();
            ranking.sort_by(|&i, &j| score(j).total_cmp(&score(i)));
            Ok(Self {
                period,
                f0_hz,
                c: projection.c,
                sigma_c: projection.sigma_c,
                ppv: projection.ppv,
                normalization_error: projection.normalization_error,
                phase_multiplier: mu,
                floquet_residual: projection.floquet_residual,
                gradients,
                ranking,
                samples: mesh.samples,
            })
        })
    }

    fn check_mesh(&self, coarse: &Self, parameters: &[&str], rtol: f64) -> Result<f64> {
        let mut worst = (self.period / coarse.period - 1.).abs();
        let mut check = |quantity: &str, a: f64, b: f64, floor: f64| -> Result<()> {
            let delta = (a - b).abs();
            if delta <= floor {
                return Ok(());
            }
            let relative = delta / a.abs().max(b.abs());
            if !relative.is_finite() || relative > rtol {
                return Err(crate::api::AmsError::FloquetUnresolved(format!(
                    "oscillator N/2N mesh disagreement for {quantity}: {a:e} vs {b:e}, relative error {relative:e} exceeds {rtol:e}, refine the mesh"
                )));
            }
            worst = worst.max(relative);
            Ok(())
        };
        check("diffusion_s", coarse.c, self.c, 0.)?;
        for ((a, b), name) in coarse.gradients.iter().zip(&self.gradients).zip(parameters) {
            // A symmetry can make the exact derivative zero. Allow accumulated
            // roundoff in the dimensionless elasticity, using one native unit
            // as the perturbation scale for a zero-valued source.
            let scale = if b.nominal == 0. { 1. } else { b.nominal.abs() };
            let floor = 64. * f64::EPSILON * self.ppv.len() as f64 / scale;
            check(
                &format!("df0_dp({name})"),
                a.df_dp,
                b.df_dp,
                self.f0_hz * floor,
            )?;
            check(
                &format!("dt_dp({name})"),
                a.dt_dp,
                b.dt_dp,
                self.period * floor,
            )?;
        }
        Ok(worst)
    }

    /// Differentiate an additional device or shared design variable
    /// without replaying the orbit or solving another linear system.
    /// At each fixed (time, state) the callback stamps dF/dp and dQ/dp
    /// into zeroed MNA rows. Include independent sources with their
    /// residual sign. The parameter must leave the phase condition fixed.
    pub fn stamp_sensitivity(
        &self,
        nominal: f64,
        mut partial: impl FnMut(f64, &[f64], &mut [f64], &mut [f64]) -> Result<()>,
    ) -> Result<Sensitivity> {
        let n = self.samples[0].state.len();
        let mut df = vec![0.; n];
        let mut dq = vec![0.; n];
        let mut derivative = 0.;
        for s in &self.samples {
            df.fill(0.);
            dq.fill(0.);
            partial(s.time, &s.state, &mut df, &mut dq)?;
            for (i, &(wf, wq)) in s.weights.iter().enumerate() {
                derivative += wf * df[i] + wq * dq[i];
            }
        }
        Sensitivity::new(
            self.period,
            DcMismatchDerivative {
                nominal,
                derivative,
            },
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{floquet::Shooting, parse_netlist, Config};

    const NAMES: [&str; 11] = [
        "R1", "Cload", "Vdd", "Mn1.w", "Mn1.l", "Mn1.vto", "Mn1.kp", "Mp2.w", "Mp2.l", "Mp2.vto",
        "Mp2.kp",
    ];
    const NOMINAL: [f64; NAMES.len()] = [
        22e3, 80e-15, 1.8, 2.1e-6, 1.05e-6, 0.43, 205e-6, 3.9e-6, 1e-6, -0.46, 103e-6,
    ];

    // Separate cards let the oracle perturb a single transistor. Include
    // both nonlinear channel charge and overlap charge in the three loads.
    fn ring(params: [f64; NAMES.len()], workers: usize) -> Result<(Simulator, AutonomousShooting)> {
        let [r, c, v, wn, ln, vtn, kn, wp, lp, vtp, kp] = params;
        let circuit = parse_netlist(&format!(
            "Vdd rail 0 {v:e}
             .model na nmos level=1 vto={vtn:e} kp={kn:e} lambda=0.03 cox=1m cgdo=0.2n
             .model pa pmos level=1 vto={vtp:e} kp={kp:e} lambda=0.04 cox=1m cgso=0.3n
             .model nb nmos level=1 vto=0.45 kp=200u lambda=0.02 cox=1m
             .model pb pmos level=1 vto=-0.45 kp=100u lambda=0.02 cox=1m
             Mn1 x z 0 0 na w={wn:e} l={ln:e}
             Mp1 x z rail rail pb w=4u l=1u
             Mn2 y x 0 0 nb w=2u l=1u
             Mp2 y x rail rail pa w={wp:e} l={lp:e}
             Mn3 z y 0 0 nb w=2u l=1u
             Mp3 z y rail rail pb w=4u l=1u
             R1 x 0 {r:e}
             Cload x 0 {c:e}
             Cy y 0 75f
             Cz z 0 85f
             .ic v(x)=0.9 v(y)=1.65 v(z)=0.15 v(rail)={v:e}"
        ))?;
        let probe = circuit.node("x").unwrap();
        let mut sim = Simulator::new(
            circuit,
            Config {
                osdi_workers: workers,
                adaptive: false,
                initial_step: 10e-12,
                max_step: 10e-12,
                atol: 1e-13,
                rtol: 1e-12,
                ..Config::default()
            },
            vec![],
            false,
        )?;
        let mut crossings = Vec::new();
        while crossings.len() < 5 {
            assert!(sim.time < 40e-9, "no ring startup");
            let (step, _) = sim.step(40e-9)?;
            if step.first[probe.0] < 0.9 && step.last[probe.0] >= 0.9 {
                crossings.push(step.end);
            }
        }
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period: crossings[4] - crossings[3],
                max_newton: 12,
                atol: 2e-13,
                rtol: 2e-12,
            },
            probe,
            v_cross: 0.9,
            min_swing: 1.,
            intervals: 256,
            mesh_rtol: 1e-3,
        };
        Ok((sim, cfg))
    }

    // Exercise the return map independently. Lift the exported seam PPV
    // back to state coordinates and perturb x0 with T held fixed.
    fn check_left_mode(
        sim: &Simulator,
        orbit: &AutonomousOrbit,
        result: &PpvAdjoint,
    ) -> Result<()> {
        let path: Vec<_> = orbit.samples().collect();
        let k = path.len() - 1;
        let (time, state) = path[k];
        let (g, c) = sim.circuit.transient_jacobians(time, state)?;
        let a = 2. / (GAMMA * (time - path[k - 1].0));
        let v = &result.ppv[k - 1];
        let p: Vec<_> = (0..state.len())
            .map(|j| {
                v.iter()
                    .enumerate()
                    .map(|(i, w)| w * (g.get(i, j) + a * c.get(i, j)))
                    .sum::<f64>()
            })
            .collect();
        let mark = sim.snapshot()?;
        let advance = |j: usize, dx: f64| {
            sim.with_isolated_replay(&mark, &mut None, |trial| {
                let mut x = path[0].1.to_vec();
                x[j] += dx;
                trial.x = x.into();
                trial.config.adaptive = false;
                for &(end, _) in &path[1..] {
                    trial.config.max_step = end - trial.time;
                    trial.fixed_mesh_step(end)?;
                }
                Ok(trial.x.clone())
            })
        };
        let norm = p.iter().copied().map(f64::abs).fold(0., f64::max);
        for node in ["x", "y", "z"] {
            let j = sim.circuit.node(node).unwrap().0;
            let delta = 1e-5;
            let (lo, hi) = (advance(j, -delta)?, advance(j, delta)?);
            let image = p
                .iter()
                .enumerate()
                .map(|(i, w)| w * ((hi[i] - lo[i]) / (2. * delta)))
                .sum::<f64>();
            let defect = (image - result.phase_multiplier * p[j]).abs() / norm;
            assert!(defect < 1e-6, "{node}: left mode discrepancy {defect:e}");
        }
        Ok(())
    }

    #[test]
    fn nonlinear_cmos_ring_two_step_central_differences() -> Result<()> {
        let (sim, cfg) = ring(NOMINAL, 1)?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        let result = PpvAdjoint::shoot(&sim, cfg, &NAMES)?;
        eprintln!(
            "ring T={:e} f={:e} mu={:.14e} residual={:e} norm={:e} c={:e} sigma={:e}",
            result.period,
            result.f0_hz,
            result.phase_multiplier,
            result.floquet_residual,
            result.normalization_error,
            result.c,
            result.sigma_c
        );
        assert!(result.c.is_finite() && result.c > 0.);
        assert!(result.sigma_c.is_finite() && result.sigma_c > 0.);
        assert_eq!(result.ppv.len(), 2 * cfg.intervals);
        assert!(result.floquet_residual < 1e-10);
        assert!((result.phase_multiplier - 1.).abs() <= 1e-6);
        assert!(result.normalization_error < 1e-12);
        assert_eq!(result.f0_hz, orbit.period.recip());
        assert_eq!(result.period, orbit.period);
        assert!((result.period / cfg.shooting.period - 1.).abs() < 0.01);
        check_left_mode(&sim, &orbit, &result)?;
        // A shared scale on R1 and Cload exercises both custom stamps
        // using only the already-computed period adjoint.
        let shared = result.stamp_sensitivity(1., |_, x, df, dq| {
            let i = cfg.probe.0;
            df[i] = -x[i] / NOMINAL[0];
            dq[i] = x[i] * NOMINAL[1];
            Ok(())
        })?;
        let expected = result.gradients[..2]
            .iter()
            .map(|g| g.nominal * g.dt_dp)
            .sum::<f64>();
        assert!((shared.dt_dp / expected - 1.).abs() < 1e-12);
        let mut diffusion = 0.;
        let h = result.period / result.ppv.len() as f64;
        let mut path = orbit.samples();
        let (t, x) = path.next().unwrap();
        let mut q0 = sim.circuit.charges_at(t, x)?;
        for ((time, state), v) in path.zip(&result.ppv) {
            let q = sim.circuit.charges_at(time, state)?;
            let norm: f64 = v
                .iter()
                .zip(q.iter().zip(&q0))
                .map(|(v, (b, a))| v * ((b - a) / h))
                .sum();
            assert!((norm - 1.).abs() < 1e-12);
            // Independently sum the actual two-terminal PSDs. The
            // residual-row injections of one source must remain coherent.
            for src in sim.circuit.periodic_device_noise(time, state)? {
                let psd = src.white_density(state.len())?;
                let gain: f64 = src
                    .rows
                    .iter()
                    .map(|&(row, w)| w * crate::voltage(v, row))
                    .sum();
                diffusion += 0.5 * psd * gain * gain / result.ppv.len() as f64;
            }
            q0 = q;
        }
        assert!((result.c / diffusion - 1.).abs() < 1e-12);
        assert!((result.sigma_c / (diffusion * result.period).sqrt() - 1.).abs() < 1e-12);
        let mut worst = 0_f64;
        for (i, g) in result.gradients.iter().enumerate() {
            assert!((g.nominal / NOMINAL[i] - 1.).abs() < 1e-12);
            for size in [2e-5, 1e-5] {
                let delta = size * NOMINAL[i].abs();
                let oracle = |d: f64| -> Result<_> {
                    let mut params = NOMINAL;
                    params[i] += d;
                    let (sim, cfg) = ring(params, 1)?;
                    Ok(AutonomousOrbit::shoot(&sim, cfg)?.period)
                };
                let (lo, hi) = (oracle(-delta)?, oracle(delta)?);
                let dt = (hi - lo) / (2. * delta);
                let df = (hi.recip() - lo.recip()) / (2. * delta);
                let et = (g.dt_dp / dt - 1.).abs();
                let ef = (g.df_dp / df - 1.).abs();
                eprintln!(
                    "{} size={size:e} dt={:e} df={:e} relT={et:e} relF={ef:e}",
                    NAMES[i], g.dt_dp, g.df_dp
                );
                assert!(et.is_finite() && ef.is_finite());
                worst = worst.max(et).max(ef);
            }
        }
        assert!(worst <= 1e-6, "worst error {worst}");
        Ok(())
    }

    #[test]
    fn cross_coupled_lc() -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source};
        let build = |l: f64| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [x, y, rail, tail] = ["x", "y", "rail", "tail"].map(|s| b.node(s));
            b.voltage(rail, GROUND, Source::Dc(1.5));
            b.current(tail, GROUND, Source::Dc(1e-4));
            b.resistor(x, y, 8000.);
            for (d, g, sign, inductance, label) in [(x, y, -1., l, "lx"), (y, x, 1., 1e-7, "ly")] {
                b.capacitor(d, GROUND, 1e-11);
                let current = b.inductor(d, rail, inductance);
                b.record_sens_primitive(label, 'l', None);
                b.resistor(d, rail, 2e4);
                let mut m = Mos1::new(MosType::Nmos, d, g, tail, GROUND);
                m.lambda = 0.;
                b.mos1(m);
                b.ic(current, sign * 2e-3 - 5e-5);
                b.ic(d, 1.5);
            }
            b.ic(tail, 0.73);
            b.ic(rail, 1.5);
            let sim = Simulator::new(
                b.build()?,
                Config {
                    atol: 1e-13,
                    rtol: 1e-12,
                    ..Config::default()
                },
                vec![],
                false,
            )?;
            let cfg = AutonomousShooting {
                shooting: Shooting {
                    period: std::f64::consts::TAU * 1e-9,
                    max_newton: 15,
                    atol: 2e-12,
                    rtol: 2e-11,
                },
                intervals: 128,
                probe: x,
                v_cross: 1.5,
                min_swing: 0.02,
                mesh_rtol: 0.005,
            };
            Ok((sim, cfg))
        };
        let (sim, cfg) = build(1e-7)?;
        let result = PpvAdjoint::shoot(&sim, cfg, &["lx"])?;
        let period = |l: f64| -> Result<_> {
            let (sim, cfg) = build(l)?;
            Ok(AutonomousOrbit::shoot(&sim, cfg)?.period)
        };
        let fd = (period(1e-7 + 1e-11)? - period(1e-7 - 1e-11)?) / 2e-11;
        eprintln!(
            "LC mu={:.14e} dT={:e} fd={fd:e} c={:e}",
            result.phase_multiplier, result.gradients[0].dt_dp, result.c
        );
        assert!(result.c > 0. && (result.gradients[0].dt_dp / fd - 1.).abs() <= 1e-6);
        Ok(())
    }

    #[test]
    fn deterministic_workers_and_fail_closed_guards() -> Result<()> {
        let run = |workers| -> Result<_> {
            let (sim, cfg) = ring(NOMINAL, workers)?;
            let initial = sim.x.clone();
            let time = sim.time;
            let r = PpvAdjoint::shoot(&sim, cfg, &NAMES)?;
            assert_eq!(time.to_bits(), sim.time.to_bits());
            assert!(std::sync::Arc::ptr_eq(&sim.x, &initial));
            let mut words = vec![
                r.period.to_bits(),
                r.f0_hz.to_bits(),
                r.c.to_bits(),
                r.sigma_c.to_bits(),
                r.phase_multiplier.to_bits(),
                r.floquet_residual.to_bits(),
                r.normalization_error.to_bits(),
            ];
            for g in &r.gradients {
                words.extend([g.nominal, g.dt_dp, g.df_dp].map(f64::to_bits));
            }
            words.extend(r.ppv.iter().flatten().map(|x| x.to_bits()));
            assert_eq!(r.gradients.len(), NAMES.len());
            assert_eq!(r.ranking.len(), NAMES.len());
            let magnitude = |i: usize| (r.gradients[i].nominal * r.gradients[i].df_dp).abs();
            assert!(r
                .ranking
                .windows(2)
                .all(|ij| magnitude(ij[0]) >= magnitude(ij[1])));
            Ok((words, r.ranking))
        };
        assert_eq!(run(1)?, run(4)?);

        let (sim, cfg) = ring(NOMINAL, 1)?;
        let mut orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        let unranked = PpvAdjoint::from_orbit(&sim, cfg, &orbit, &[])?;
        assert!(unranked.ranking.is_empty());
        assert!(unranked
            .stamp_sensitivity(1., |_, _, df, _| {
                df[0] = f64::NAN;
                Ok(())
            })
            .is_err());
        let coarse = AutonomousShooting {
            intervals: 64,
            ..cfg
        };
        assert!(PpvAdjoint::shoot(&sim, coarse, &[]).is_err());
        let mut bad = cfg;
        bad.shooting.atol = 0.;
        assert!(PpvAdjoint::from_orbit(&sim, bad, &orbit, &[]).is_err());
        bad = cfg;
        bad.probe = GROUND;
        assert!(PpvAdjoint::shoot(&sim, bad, &[]).is_err());
        bad = cfg;
        bad.v_cross += 0.1;
        assert!(PpvAdjoint::from_orbit(&sim, bad, &orbit, &[]).is_err());
        bad = cfg;
        bad.shooting.max_newton = 0;
        assert!(PpvAdjoint::shoot(&sim, bad, &[]).is_err());
        assert!(PpvAdjoint::from_orbit(&sim, cfg, &orbit, &["Mn1.unknown"]).is_err());
        let mut changed = NOMINAL;
        changed[0] *= 2.;
        let (mut other, _) = ring(changed, 1)?;
        // Align the mesh so only the altered dynamics can reject the replay.
        other.time = sim.time;
        let err = PpvAdjoint::from_orbit(&other, cfg, &orbit, &[]).unwrap_err();
        assert!(err.to_string().contains("PPV replay diverged"), "{err}");
        orbit.period *= 1.01;
        assert!(PpvAdjoint::from_orbit(&sim, cfg, &orbit, &[]).is_err());

        // A lossy LC transient has zero crossings, but no periodic
        // solution of nonzero amplitude. A forced cycle is invalid too.
        for drive in ["", "Iin x 0 sin(0 1u 100meg)"] {
            let tank = parse_netlist(&format!(
                "R1 x 0 2k\nC1 x 0 10p\nL1 x 0 100n\n.ic v(x)=-1\n{drive}"
            ))?;
            let probe = tank.node("x").unwrap();
            let sim = Simulator::new(tank, Config::default(), vec![], false)?;
            let mut bad = cfg;
            bad.probe = probe;
            bad.v_cross = 0.;
            bad.shooting.period = std::f64::consts::TAU * 1e-9;
            assert!(PpvAdjoint::shoot(&sim, bad, &[]).is_err());
        }
        Ok(())
    }
}
