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
    /// False for a deterministic-only adjoint. In that case c and sigma_c
    /// are empty accumulators and must not be reported as noise estimates.
    pub has_diffusion: bool,
    /// Two-sided timing variance per second (s²/s).
    pub c: f64,
    /// RMS timing jitter over one period, in seconds.
    pub sigma_c: f64,
    /// Residual-row PPVs at x1, ..., xN. The last point is the phase seam.
    pub ppv: Vec<Vec<f64>>,
    /// Maximum absolute defect in v^T (Q_k - Q_{k-1})/h = 1.
    pub normalization_error: f64,
    /// Measured phase multiplier of the fixed-period variational map.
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

// A Meyer current is a piecewise-smooth partition f(V) times a private
// rate r. A point derivative can put an entire interval on the wrong side
// of a kink. Linearize along the centered phase chord with the discrete
// product rule Δ(fr) = mean(f) Δr + mean(r) Δf. Keep the analytic voltage
// tangent transverse to the chord. Removing common mode preserves voltage
// translation invariance, and the paired stamps preserve terminal KCL.
fn meyer_secant(c: &Circuit, g: &mut Matrix, states: [&[f64]; 3]) {
    use crate::device::{DeviceEval, EvalPoint};
    let mut stamp = LocalStamp::default();
    for gate in c.meyer_gates() {
        let [lo, x, hi] = states.map(|state| gate.nodes.map(|node| crate::voltage(state, node)));
        let mut chord: [f64; 4] = std::array::from_fn(|i| hi[i] - lo[i]);
        let common = chord.iter().sum::<f64>() / 4.;
        chord.iter_mut().for_each(|d| *d -= common);
        let norm2 = dot(&chord, &chord);
        let peak = lo[..4]
            .iter()
            .chain(&hi[..4])
            .fold(0_f64, |v, x| v.max(x.abs()));
        if norm2 <= (32. * f64::EPSILON * peak).powi(2) {
            continue;
        }
        // The last evaluation leaves the ordinary point tangent in stamp.
        let pins = [0, 2, 3];
        let [before, after, center] = [lo, hi, x].map(|bias| {
            gate.evaluate(
                &EvalPoint {
                    x: &bias,
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: true,
                },
                &mut stamp,
            );
            std::array::from_fn::<_, 3, _>(|k| stamp.jf[7 * pins[k] + 4 + k])
        });
        for (k, i) in pins.into_iter().enumerate() {
            let rate = 4 + k;
            let slope = &stamp.jf[i * 7..i * 7 + 4];
            let change = lo[rate].midpoint(hi[rate]) * (after[k] - before[k]);
            let correction = (change - dot(slope, &chord)) / norm2;
            let mut add = |j: usize, value: f64| {
                let col = gate.nodes[j];
                if col == GROUND {
                    return;
                }
                for (idx, sign) in [(i, 1.), (1, -1.)] {
                    let row = c.residual_row(gate.nodes[idx]);
                    if row != GROUND {
                        g.add(row.0, col.0, sign * value);
                    }
                }
            };
            add(rate, before[k].midpoint(after[k]) - center[k]);
            for (j, &d) in chord.iter().enumerate() {
                add(j, correction * d);
            }
        }
    }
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
            let tm = s.time_at(GAMMA);
            low = low.min(s.last[p]).min(s.stage[p]);
            high = high.max(s.last[p]).max(s.stage[p]);
            samples.push(Sample::new(tm, s.stage.into()));
            samples.push(Sample::new(time, s.last));
        }
        let c = &sim.circuit;
        // Both neighbors must be from the same TR-BDF2 stage. Wrap the
        // stencil at the periodic seam, skipping the repeated endpoint.
        let meyer = c.has_meyer_gates();
        let linearize = |i: usize| -> Result<_> {
            let sample = &samples[i];
            let (mut g, cap) = c.transient_jacobians(sample.time, &sample.state)?;
            if meyer {
                let left = &samples[(i + 2 * count - 2) % (2 * count)].state;
                let right = &samples[(i + 2) % (2 * count)].state;
                meyer_secant(c, &mut g, [left, &sample.state, right]);
            }
            Ok((g, cap))
        };
        let mut jac = linearize(0)?;
        let mut q0 = c.charges_at(start, x0)?;
        for i in 1..=count {
            let mid = &samples[2 * i - 1];
            let end = &samples[2 * i];
            let (gm, cm) = linearize(2 * i - 1)?;
            let (g0, c0) = std::mem::replace(&mut jac, linearize(2 * i)?);
            let qm = c.charges_at(mid.time, &mid.state)?;
            let qe = c.charges_at(end.time, &end.state)?;
            let a = 2. / (GAMMA * (end.time - samples[2 * i - 2].time));
            let mut drive_m = Vec::with_capacity(n);
            let mut drive_e = Vec::with_capacity(n);
            let mut qdot = Vec::with_capacity(n);
            for j in 0..n {
                let dm = qm[j] - q0[j];
                let de = qe[j] - q0[j];
                drive_m.push(a * dm);
                drive_e.push(a * (de - W * dm));
                qdot.push(de / h);
                scale[j] = scale[j].max(end.state[j].abs()).max(mid.state[j].abs());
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
        noise: Option<&Circuit>,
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
            if let Some(circuit) = noise {
                let end = &self.samples[2 * i + 2];
                // Circuit white PSDs are one-sided. DMR uses two-sided S_j.
                let power = circuit.phase_noise_power(end.time, &end.state, &v)?;
                if !(power.is_finite() && power >= 0.) {
                    return Err(error("invalid white-noise phase power"));
                }
                variance += 0.5 * h * power;
            }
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
    /// This differentiates the fine trajectory using centered phase secants
    /// for the piecewise Meyer partition when present. Use
    /// [Self::from_orbit_checked] to require N/2N agreement of the readouts.
    pub fn from_orbit(
        sim: &Simulator,
        cfg: AutonomousShooting,
        orbit: &AutonomousOrbit,
        parameters: &[&str],
    ) -> Result<Self> {
        Self::validate_orbit(sim, cfg, orbit)?;
        sim.circuit
            .require_white_declarations("oscillator PPV", true)?;
        Self::solve_mesh(sim, cfg, orbit, parameters, false, true)
    }

    fn validate_orbit(
        sim: &Simulator,
        cfg: AutonomousShooting,
        orbit: &AutonomousOrbit,
    ) -> Result<()> {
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
                "PPV requires a deterministic autonomous smooth TR-BDF2 circuit",
            ));
        }
        if cfg.intervals.checked_mul(2) != Some(orbit.samples().skip(1).count()) {
            return Err(error("shooting orbit does not match the fixed period mesh"));
        }
        Ok(())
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
        Self::sensitivities_checked(sim, cfg, orbit, parameters, true)
    }

    /// Check the deterministic derivatives on both meshes. When diffusion
    /// is optional, a non-white declaration disables noise projection only.
    pub fn sensitivities_checked(
        sim: &Simulator,
        cfg: AutonomousShooting,
        orbit: &AutonomousOrbit,
        parameters: &[&str],
        require_diffusion: bool,
    ) -> Result<(Self, f64)> {
        Self::validate_orbit(sim, cfg, orbit)?;
        let diffusion = match sim
            .circuit
            .require_white_declarations("oscillator PPV", true)
        {
            Ok(()) => true,
            Err(e) if require_diffusion || crate::circuit::is_fatal_osdi_error(&e) => {
                return Err(e)
            }
            Err(_) => false,
        };
        let fine = Self::solve_mesh(sim, cfg, orbit, parameters, false, diffusion)?;
        // A closed N-grid orbit can still have a frequency derivative
        // dominated by amplitude error. Replay it from its own seam after
        // releasing the fine factorization.
        let coarse = Self::solve_mesh(sim, cfg, orbit, parameters, true, diffusion)?;
        let error = fine.check_mesh(&coarse, parameters, cfg.mesh_rtol)?;
        Ok((fine, error))
    }

    fn solve_mesh(
        sim: &Simulator,
        cfg: AutonomousShooting,
        orbit: &AutonomousOrbit,
        parameters: &[&str],
        coarse: bool,
        diffusion: bool,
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
            let projection = mesh.project(&mut sweep, diffusion.then_some(c), mu, mode, period)?;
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
                has_diffusion: diffusion,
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
        let mut check = |quantity: &str, a: f64, b: f64, unit: f64, floor: f64| -> Result<()> {
            let delta = (a - b).abs();
            let peak = a.abs().max(b.abs());
            // Only two negligible derivatives qualify. Report their absolute
            // elasticity disagreement instead of dividing by rounding noise.
            let relative = if peak <= unit * floor {
                delta / unit
            } else {
                delta / peak
            };
            if !relative.is_finite() || relative > rtol {
                return Err(crate::api::AmsError::FloquetUnresolved(format!(
                    "oscillator N/2N mesh disagreement for {quantity}: {a:e} vs {b:e}, relative error {relative:e} exceeds {rtol:e}, refine the mesh"
                )));
            }
            worst = worst.max(relative);
            Ok(())
        };
        if self.has_diffusion {
            check("diffusion_s", coarse.c, self.c, 1., 0.)?;
        }
        for ((a, b), name) in coarse.gradients.iter().zip(&self.gradients).zip(parameters) {
            // A symmetry can make the exact derivative zero. Allow accumulated
            // roundoff in the dimensionless elasticity, using one native unit
            // as the perturbation scale for a zero-valued source.
            let scale = if b.nominal == 0. { 1. } else { b.nominal.abs() };
            // Cancellation in a phase-pinned solve is limited by orbit
            // accuracy as well as arithmetic. Use a small absolute budget
            // in normalized units, independent of the other requested axes.
            let roundoff = 64. * f64::EPSILON * self.ppv.len() as f64;
            let floor = roundoff.max(f64::EPSILON.sqrt().min(rtol * rtol));
            check(
                &format!("df0_dp({name})"),
                a.df_dp,
                b.df_dp,
                self.f0_hz / scale,
                floor,
            )?;
            check(
                &format!("dt_dp({name})"),
                a.dt_dp,
                b.dt_dp,
                self.period / scale,
                floor,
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
    use crate::{floquet::Shooting, parse_netlist, CircuitBuilder, Config, Node};
    use std::f64::consts::{PI, TAU};

    const OMEGA: f64 = 2.;
    const WHITE: f64 = 8e-6; // Independent, one-sided current PSD on each axis.

    struct StuartLandau {
        nodes: [Node; 2],
        a: f64,
        eps: f64,
    }

    impl crate::DeviceEval for StuartLandau {
        fn nodes(&self) -> &[Node] {
            &self.nodes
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
        fn noise_capability(&self) -> crate::NoiseCapability {
            crate::NoiseCapability::WhiteOnly
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(self.nodes.map(|node| (node, GROUND, WHITE)).to_vec())
        }
        fn evaluate(&self, pt: &crate::EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            // Unit capacitors give xdot = -F. In polar coordinates
            // rdot/r = -d, theta_dot = w, so (theta - a ln r)' = omega.
            let (x, y) = (pt.x[0], pt.x[1]);
            let k = self.eps * OMEGA;
            let d = k * (x * x + y * y - 1.);
            let w = OMEGA - self.a * d;
            let dx = 2. * k * (x - self.a * y);
            let dy = 2. * k * (y + self.a * x);
            s.clear(2);
            s.f.copy_from_slice(&[d * x + w * y, d * y - w * x]);
            s.jf.copy_from_slice(&[d + dx * x, w + dx * y, -w + dy * x, d + dy * y]);
            Default::default()
        }
    }

    fn stuart_landau(a: f64, eps: f64, r: f64) -> Result<(Simulator, AutonomousShooting)> {
        stuart_landau_with(a, eps, r, |_, _, _| {})
    }

    fn stuart_landau_with(
        a: f64,
        eps: f64,
        r: f64,
        extend: impl FnOnce(&mut CircuitBuilder, Node, Node),
    ) -> Result<(Simulator, AutonomousShooting)> {
        let mut b = CircuitBuilder::new();
        let [x, y] = ["x", "y"].map(|name| b.node(name));
        b.capacitor(x, GROUND, 1.);
        b.capacitor(y, GROUND, 1.);
        b.device(Box::new(StuartLandau {
            nodes: [x, y],
            a,
            eps,
        }));
        extend(&mut b, x, y);
        b.ic(x, r);
        let sim = Simulator::new(
            b.build()?,
            Config {
                adaptive: false,
                max_step: 1.,
                atol: 1e-13,
                rtol: 1e-12,
                ..Config::default()
            },
            vec![],
            false,
        )?;
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period: TAU / OMEGA,
                max_newton: 8,
                atol: 1e-12,
                rtol: 1e-11,
            },
            intervals: 256,
            probe: y,
            v_cross: 0.,
            min_swing: 1.,
            mesh_rtol: 0.001,
        };
        Ok((sim, cfg))
    }

    #[test]
    fn mesh_floor_applies_only_to_two_negligible_elasticities() {
        let mesh = |f0_hz: f64, nominal, df_dp: f64| PpvAdjoint {
            period: f0_hz.recip(),
            f0_hz,
            has_diffusion: false,
            c: 0.,
            sigma_c: 0.,
            ppv: vec![],
            normalization_error: 0.,
            phase_multiplier: 1.,
            floquet_residual: 0.,
            gradients: vec![Sensitivity {
                nominal,
                df_dp,
                dt_dp: -df_dp / f0_hz / f0_hz,
            }],
            ranking: vec![0],
            samples: vec![],
        };
        let coarse = mesh(1e9, 1., 1000.);
        let fine = mesh(1e9, 1., 1010.);
        assert!(fine.check_mesh(&coarse, &["vdd"], 1e-3).is_err());
        let err = fine.check_mesh(&coarse, &["vdd"], 0.01).unwrap();
        assert!((err - 10. / 1010.).abs() < 1e-15);
        let coarse = mesh(3.23e9, 1.8, -14.);
        let fine = mesh(3.23e9, 1.8, 14.);
        let err = fine.check_mesh(&coarse, &["vdd"], 1e-3).unwrap();
        assert!((err - 28. * 1.8 / 3.23e9).abs() < 1e-20);
    }

    #[test]
    fn stuart_landau_radial_kick_has_signed_asymptotic_phase() -> Result<()> {
        for eps in [1., 1e-3] {
            for a in [0., 0.75, -0.75] {
                // Use the same time grid for both traces to cancel accumulated
                // numerical dispersion over the slow cycle's long recovery.
                let crossings = |r| -> Result<_> {
                    let (mut sim, cfg) = stuart_landau(a, eps, r)?;
                    let x = sim.circuit.node("x").unwrap();
                    let steps = if eps == 1. { 1024 } else { 128 };
                    let h = cfg.shooting.period / steps as f64;
                    // Allow at least eight transverse time constants.
                    let cycles = (4. / (eps * TAU)).ceil() as usize;
                    let mut first = None;
                    for i in 1..=steps * (cycles + 1) {
                        let step = sim.fixed_mesh_step(i as f64 * h)?;
                        if step.first[x.0] > 0. && step.last[x.0] <= 0. {
                            let u = step.polynomial(x).roots()[0];
                            let t = step.time_at(u);
                            let first_time = *first.get_or_insert(t);
                            if t > cycles as f64 * cfg.shooting.period {
                                return Ok((first_time, t));
                            }
                        }
                    }
                    panic!("no late crossing for a={a}, eps={eps}, r={r}")
                };
                let (t0, late0) = crossings(1.)?;
                let (t, late) = crossings(1.1)?;
                let first = OMEGA * (t0 - t);
                let settled = OMEGA * (late0 - late);
                let expected = -a * 1.1_f64.ln();
                // r(t)^-2 = 1 + (r(0)^-2 - 1) exp(-2 eps omega t).
                let radius = (1. + (1.1_f64.powi(-2) - 1.) * (-2. * eps * OMEGA * t).exp())
                    .sqrt()
                    .recip();
                let at_crossing = expected + a * radius.ln();
                assert!(
                    (first - at_crossing).abs() < 5e-6,
                    "a={a}, eps={eps}, first {first} vs {at_crossing}"
                );
                assert!(
                    (settled - expected).abs() < 4e-5,
                    "a={a}, eps={eps}, settled {settled} vs {expected}"
                );
                if a != 0. {
                    assert!(first.abs() < settled.abs() && first * settled > 0.);
                    assert!((first - settled).abs() > 1e-3);
                }
            }
        }
        Ok(())
    }

    // Integrate the reported SSB spectrum across the linewidth and in
    // the K/f^2 tail. Double SSB power before converting radians to seconds.
    fn check_band_jitter(noise: crate::floquet::PhaseDiffusion, c: f64) -> Result<()> {
        let k = c * (OMEGA / TAU).powi(2);
        let width = PI * k;
        for (lo, hi) in [(0.5 * width, 5. * width), (1e-3, 1e-2)] {
            let df = (hi - lo) / 1024.;
            let mut ssb = 0.;
            for i in 0..1024 {
                let db = noise.l_dbc_per_hz(lo + (i as f64 + 0.5) * df)?;
                ssb += 10_f64.powf(db / 10.) * df;
            }
            let rms = (2. * ssb).sqrt() / (TAU * noise.f0_hz);
            let area = ((hi / width).atan() - (lo / width).atan()) / PI;
            let expected = (2. * area).sqrt() / OMEGA;
            assert!(
                (rms / expected - 1.).abs() < 1e-4,
                "{lo}..{hi}: {rms} vs {expected}"
            );
            if lo > 1000. * width {
                let tail = (2. * k * (lo.recip() - hi.recip())).sqrt() / OMEGA;
                assert!((rms / tail - 1.).abs() < 1e-4);
            }
        }
        Ok(())
    }

    #[test]
    fn stuart_landau_ppv_and_white_am_pm_diffusion() -> Result<()> {
        for eps in [1., 1e-3] {
            let mut reference = 0.;
            for a in [0., 0.75, -0.75] {
                let (sim, cfg) = stuart_landau(a, eps, 1.)?;
                let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
                let adj = PpvAdjoint::from_orbit(&sim, cfg, &orbit, &[])?;
                let coarse = PpvAdjoint::solve_mesh(&sim, cfg, &orbit, &[], true, true)?;
                let n = 2 * cfg.intervals;
                assert_eq!(adj.ppv.len(), n);
                let h = orbit.period / n as f64;
                let path: Vec<_> = orbit.samples().collect();
                for (i, v) in adj.ppv.iter().enumerate() {
                    let (s, c) = (TAU * (i + 1) as f64 / n as f64).sin_cos();
                    let expected = [(-s - a * c) / OMEGA, (c - a * s) / OMEGA];
                    // Endpoint residual PPVs and backward differences have
                    // O(h) bias. Cancel it at every common phase on N and 2N.
                    for j in 0..2 {
                        assert!((v[j] - expected[j]).abs() * OMEGA < 0.01);
                        if i % 2 == 1 {
                            let limit = 2. * v[j] - coarse.ppv[i / 2][j];
                            assert!((limit - expected[j]).abs() * OMEGA < 5e-4);
                        }
                    }
                    assert!((OMEGA * (-v[0] * s + v[1] * c) - 1.).abs() < 0.005);
                    let (left, right) = (path[i].1, path[i + 1].1);
                    let charge = v[0] * (right[0] - left[0]) + v[1] * (right[1] - left[1]);
                    assert!((charge / h - 1.).abs() < 1e-12);
                }
                let c0 = 0.5 * WHITE / OMEGA.powi(2);
                let gain = 1. + a * a;
                let diffusion = orbit.phase_diffusion()?;
                if a == 0. {
                    reference = diffusion.c;
                }
                let ratio = diffusion.c / reference;
                assert!((ratio - gain).abs() < 1e-4);
                if a != 0. {
                    assert!((10. * ratio.log10() - 1.94).abs() < 0.005);
                }
                assert!(((2. * adj.c - coarse.c) / c0 - gain).abs() < 1e-3);
                assert!((diffusion.c / c0 - gain).abs() < 1e-4);
                let mu2 = (-2. * TAU * eps).exp();
                assert!((orbit.transverse_radius()? / mu2 - 1.).abs() < 0.002);
                check_band_jitter(diffusion, c0 * gain)?;
            }
        }
        Ok(())
    }

    type Dense3 = [[f64; 3]; 3];

    fn row_product(v: [f64; 3], m: Dense3) -> [f64; 3] {
        std::array::from_fn(|j| v[0] * m[0][j] + v[1] * m[1][j] + v[2] * m[2][j])
    }

    fn cross(u: [f64; 3], v: [f64; 3]) -> [f64; 3] {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    }

    // Cofactors keep the oracle independent of the sparse LU and its transpose.
    fn inverse(m: Dense3) -> Dense3 {
        let cols = [cross(m[1], m[2]), cross(m[2], m[0]), cross(m[0], m[1])];
        let det = dot(&m[0], &cols[0]);
        std::array::from_fn(|i| std::array::from_fn(|j| cols[j][i] / det))
    }

    #[test]
    fn dense_monodromy_matches_both_ppvs_on_a_singular_charge_dae() -> Result<()> {
        // z = y is algebraic, but its residual drives x. The cycle is
        // unchanged and v_z = -0.6 v_x even though C = diag(1, 1, 0).
        let (mut sim, cfg) = stuart_landau_with(0.75, 0.25, 1., |b, x, y| {
            let z = b.node("z");
            b.vccs(z, GROUND, z, y, 1.);
            b.vccs(x, GROUND, z, y, 0.6);
        })?;
        let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
        let adj = PpvAdjoint::from_orbit(&sim, cfg, &orbit, &[])?;
        assert!((adj.phase_multiplier - 1.).abs() < 1e-10);
        let path: Vec<_> = orbit.samples().collect();
        let n = path.len() - 1;
        assert_eq!(n, 2 * cfg.intervals);
        let h = orbit.period / n as f64;
        let mut m = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        let mut steps = Vec::new();
        let w = 1. / (GAMMA * (2. - GAMMA));
        sim.x = path[0].1.into();
        for &(time, _) in &path[1..] {
            let s = sim.fixed_mesh_step(time)?;
            let a = 2. / (GAMMA * (s.end - s.start));
            let pencil = |time, state: &[f64], sign: f64| -> Result<Dense3> {
                let (g, _) = sim.circuit.transient_jacobians(time, state)?;
                Ok(std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        let ac = if i == j && i < 2 { a } else { 0. };
                        ac + sign * g.get(i, j)
                    })
                }))
            };
            // Forward maps from the two stage drives to the endpoint.
            // E = (aC+Ge)^-1, D = E a w C (aC+Gm)^-1.
            let left = pencil(s.start, &s.first, -1.)?;
            let mid = inverse(pencil(s.time_at(GAMMA), &s.stage, 1.)?);
            let end = inverse(pencil(time, &s.last, 1.)?);
            let tr = end.map(|[x, y, _]| row_product([a * w * x, a * w * y, 0.], mid));
            // M_k = E a(1-w) C + D (aC-G0). Multiply in time order.
            let step: Dense3 = std::array::from_fn(|i| {
                let row = row_product(tr[i], left);
                [
                    row[0] + a * (1. - w) * end[i][0],
                    row[1] + a * (1. - w) * end[i][1],
                    row[2],
                ]
            });
            m = step.map(|row| row_product(row, m));
            steps.push((step, tr, end, s.stage));
        }

        // Rotational symmetry fixes the neutral eigenvalue at one. Take
        // the null vector of (M-I)^T using the radial and algebraic columns.
        let mut p = cross(
            [m[0][0] - 1., m[1][0], m[2][0]],
            [m[0][2], m[1][2], m[2][2] - 1.],
        );
        let scale = p[1] + p[2];
        p = p.map(|x| x / scale);
        for (x, y) in row_product(p, m).into_iter().zip(p) {
            assert!((x - y).abs() < 1e-10);
        }
        let mut dense = Vec::new();
        let mut period_gain = 0.;
        for (i, (step, tr, end, mid)) in steps.into_iter().enumerate().rev() {
            let (d, e) = (row_product(p, tr), row_product(p, end));
            let (left, right) = (path[i].1, path[i + 1].1);
            // Contract with the log-period perturbation. Only x and y
            // contribute to the two charge differences.
            for j in 0..2 {
                let dm = mid[j] - left[j];
                let de = right[j] - left[j];
                period_gain += 2. / (GAMMA * h) * (d[j] * dm + e[j] * (de - w * dm));
            }
            dense.push((d, e));
            p = row_product(p, step);
        }

        let scale = orbit.period / period_gain;
        let weights = orbit.phase_stage_weights()?;
        assert_eq!(weights.len(), n);
        assert_eq!(adj.ppv.len(), n);
        let mut endpoint_power = 0.;
        let mut stage_power = 0.;
        for (i, ((tr, end), (d, e))) in weights.zip(dense.into_iter().rev()).enumerate() {
            let (left, right) = (path[i].1, path[i + 1].1);
            let qdot = [(right[0] - left[0]) / h, (right[1] - left[1]) / h, 0.];
            let norm = dot(&e, &qdot);
            assert!(norm > 0.);
            let v = &adj.ppv[i];
            assert!((dot(v, &qdot) - 1.).abs() < 1e-12);
            let end_norm = dot(end, &qdot);
            assert!(end_norm > 0.);
            for j in 0..3 {
                assert!((v[j] - e[j] / norm).abs() < 1e-9, "endpoint {i}, row {j}");
                assert!((v[j] - end[j] / end_norm).abs() < 1e-9, "PPV {i}, row {j}");
                assert!((tr[j] - scale * d[j]).abs() < 1e-9 * h, "TR {i}, row {j}");
                assert!((end[j] - scale * e[j]).abs() < 1e-9 * h, "BDF {i}, row {j}");
            }
            for j in 0..2 {
                endpoint_power += WHITE * (e[j] / norm).powi(2) / n as f64;
                stage_power += WHITE * (scale * (2. * d[j] + e[j]) / h).powi(2) / n as f64;
            }
        }
        // Positive y crossing is the seam, stored at the last endpoint.
        let seam = &adj.ppv[n - 1];
        assert!((OMEGA * seam[0] + 0.75).abs() < 0.01 && (OMEGA * seam[1] - 1.).abs() < 0.01);
        assert!((seam[2] + 0.6 * seam[0]).abs() < 1e-12);
        assert!(orbit.phase_normalization_error()? < 1e-4);
        assert!((2. * adj.c / endpoint_power - 1.).abs() < 1e-9);
        let diffusion = orbit.phase_diffusion()?;
        assert!((2. * diffusion.c / stage_power - 1.).abs() < 1e-9);
        let offset = 1e-3;
        let point = orbit.phase_noise_at(offset)?;
        let psd = stage_power / (orbit.period * offset).powi(2);
        assert!((point.phase_psd / psd - 1.).abs() < 1e-9);
        assert!((point.l_dbc_per_hz - 10. * (psd / 2.).log10()).abs() < 1e-8);
        // Well outside the linewidth, the endpoint and stage quadratures
        // differ by the first-order backward charge normalization.
        let endpoint = crate::floquet::PhaseDiffusion {
            c: adj.c,
            f0_hz: adj.f0_hz,
        };
        assert!((endpoint.l_dbc_per_hz(offset)? - point.l_dbc_per_hz).abs() < 0.02);
        Ok(())
    }

    #[test]
    fn ppv_resolves_slow_decay_and_rejects_indistinguishable_phase_modes() -> Result<()> {
        // The extra RC pole stays exactly at zero bias. Move its multiplier
        // through the separation guard without perturbing cycle closure.
        let intervals = 128;
        let tolerance = 8. * f64::EPSILON * (2 * intervals) as f64;
        for gap in [0.002, 4. * tolerance, 0.375 * tolerance] {
            let (sim, mut cfg) = stuart_landau_with(0.75, 1., 1., |b, _, _| {
                let z = b.node("z");
                b.capacitor(z, GROUND, 1.);
                b.vccs(z, GROUND, z, GROUND, -(-gap).ln_1p() * OMEGA / TAU);
            })?;
            cfg.intervals = intervals;
            let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
            // Measure the decoupled pole on this exact discrete mesh.
            let decay = sim.with_isolated_replay(sim.snapshot()?.as_ref(), &mut None, |trial| {
                let mesh = Mesh::replay(trial, &orbit, cfg, false)?;
                let mut z = [0., 0., 1.];
                Sweep::new(3).product(&mesh.steps, &mut z);
                Ok(1. - z[2])
            })?;
            let result = PpvAdjoint::from_orbit(&sim, cfg, &orbit, &[]);
            if gap < tolerance {
                assert!(decay > 0. && decay < tolerance, "decay={decay:e}");
                let err = result.unwrap_err();
                assert!(
                    err.to_string()
                        .contains("unresolved oscillator phase or unstable cycle"),
                    "{err}"
                );
            } else {
                let ppv = result?;
                let drift = (ppv.phase_multiplier - 1.).abs();
                assert!(
                    decay > tolerance + drift,
                    "decay={decay:e}, drift={drift:e}"
                );
                assert!(ppv.normalization_error < 1e-12 && ppv.floquet_residual < 1e-10);
                if gap == 0.002 {
                    let mu2 = orbit.transverse_radius()?;
                    assert!((mu2 - (1. - gap)).abs() < 1e-7, "{mu2}");
                }
            }
        }
        Ok(())
    }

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
