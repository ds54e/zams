//! Opt-in dormancy for stateless, time-independent MOS devices.
//! A partition contains either four-pin devices or entire nine-row devices.
//! Internal rows share the decision, history and drift budget with the ports.
//!
//! Call `evaluate` for every Newton trial, including the final accepted point.
//! Use `evaluate_step` for multistep methods. Supply the actual charge
//! coefficients and the device's share of the row tolerance. The caller owns
//! integration history and must wake before changing the law or limiter.
//! No Jacobian secant from a finite trace establishes a certificate.
#![cfg_attr(
    not(test),
    expect(
        dead_code,
        reason = "certificate-based partition API is exercised in tests"
    )
)]

use crate::{error, LocalStamp, Result};

type Voltages<const N: usize = 4> = [f64; N];

/// Sum the independent rows in local device order, with the return path
/// last. A grounded return is implicit in MNA (reference == q.len()).
/// Close the *transfer* separately: subtracting two rounded absolute sums
/// loses the low bits of a small transfer on top of a large standing charge.
#[inline]
pub(crate) fn close_transfer(
    f: &mut [f64],
    q: &mut [f64],
    previous: &[f64],
    reference: usize,
    electrical: u16,
) -> (f64, f64, f64) {
    let mut flow = 0.;
    let mut charge = 0.;
    let mut change = 0.;
    for i in 0..q.len() {
        if i != reference && electrical & (1 << i) != 0 {
            flow += f[i];
            charge += q[i];
            change += q[i] - previous[i];
        }
    }
    let dq = -change;
    if reference < q.len() {
        f[reference] = -flow;
        // Rebase against the independently closed absolute charge when
        // rounding the addition would accumulate a history error.
        let next = previous[reference] + dq;
        q[reference] = if (next + charge).abs() <= f64::EPSILON * charge.abs() {
            next
        } else {
            -charge
        };
    }
    (-flow, -charge, dq)
}

/// Coefficients of Q_n, Q_{n-1}, Q_{n-2}. Use the actual integration
/// stencil, including the unequal-step coefficients for variable BDF2.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ChargeStep(pub [f64; 3]);

impl ChargeStep {
    pub fn euler(h: f64) -> Self {
        Self([h.recip(), -h.recip(), 0.])
    }

    pub(crate) fn valid(self) -> bool {
        let [a, b, c] = self.0;
        a.is_normal() && a > 0. && b.is_finite() && b < 0. && c.is_finite() && c >= 0.
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DormancyMode {
    Off,
    Shadow,
    Enabled,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct DormancyConfig {
    pub mode: DormancyMode,
    pub quiet_abs_v: f64,
    pub quiet_rel: f64,
    pub min_quiet_steps: u32,
    pub eta_margin: f64,
    /// Sum of absolute KCL error bounds in amperes since the last exact anchor.
    pub drift_budget: f64,
    pub max_sleep_steps: u32,
}

impl Default for DormancyConfig {
    fn default() -> Self {
        Self {
            mode: DormancyMode::Off,
            quiet_abs_v: 1e-6,
            quiet_rel: 1e-5,
            min_quiet_steps: 3,
            eta_margin: 0.1,
            drift_budget: 1e-12,
            max_sleep_steps: 32,
        }
    }
}

impl DormancyConfig {
    fn quiet<const N: usize>(self, old: Voltages<N>, new: Voltages<N>) -> bool {
        old.into_iter().zip(new).all(|(a, b)| {
            let limit = self.quiet_abs_v + self.quiet_rel * a.abs().max(b.abs());
            limit.is_finite() && (a - b).abs() < limit
        })
    }
}

/// Upper bounds on the Lipschitz constants of G and C in the induced
/// infinity norm throughout the stated voltage cube around this exact stamp.
/// Zero explicitly certifies an affine law. Return None for an unknown bound,
/// a limited evaluation or a model with unaccounted state or time dependence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Curvature {
    pub l_i: f64,
    pub l_q: f64,
    pub radius_v: f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct DormancyShadowStats {
    pub eligible_evals: u64,
    pub skipped_evals: u64,
    pub exact_evals: u64,
    pub wakeups_by_voltage: u64,
    pub wakeups_by_drift: u64,
    pub wakeups_by_refresh: u64,
    pub wakeups_by_reject: u64,
    pub wakeups_by_force: u64,
    pub wakeups_by_certificate: u64,
    pub max_certified_residual: f64,
    pub max_actual_residual: f64,
    pub max_current_error: f64,
    pub max_charge_error: f64,
    pub false_sleeps: u64,
}

impl DormancyShadowStats {
    /// Share of requests passing the gate. Shadow audits these requests
    /// and counts the actual callback in exact_evals, with no skipped work.
    pub fn eligible_fraction(&self) -> f64 {
        self.eligible_evals as f64 / (self.skipped_evals + self.exact_evals).max(1) as f64
    }

    fn audit<const N: usize>(&mut self, predicted: &Prediction<N>, exact: &LocalStamp, a0: f64) {
        let difference = |a: Voltages<N>, b: &[f64]| {
            if b.len() != N || !b.iter().all(|v| v.is_finite()) {
                return f64::INFINITY;
            }
            a.into_iter()
                .zip(b)
                .map(|(x, y)| (x - y).abs())
                .fold(0., f64::max)
        };
        let di = difference(predicted.i, &exact.f);
        let dq = difference(predicted.q, &exact.q);
        let actual = di + dq * a0;
        self.max_current_error = self.max_current_error.max(di);
        self.max_charge_error = self.max_charge_error.max(dq);
        self.max_actual_residual = self.max_actual_residual.max(actual);
        if actual > predicted.local {
            self.false_sleeps += 1;
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Anchor<const N: usize> {
    x: Voltages<N>,
    i: Voltages<N>,
    q: Voltages<N>,
    g: [[f64; N]; N],
    c: [[f64; N]; N],
    curvature: Curvature,
    roundoff_i: f64,
    roundoff_q: f64,
}

struct Certificate {
    radius: f64,
    quadratic: f64,
    roundoff: f64,
    history: f64,
    limit: f64,
}

struct Prediction<const N: usize> {
    i: Voltages<N>,
    q: Voltages<N>,
    local: f64,
    bound: f64,
    point: ChargePoint,
    drift: f64,
}

#[derive(Debug)]
enum Wake {
    Voltage,
    Drift,
    Refresh,
    Reject,
    Force,
    Certificate,
}

impl<const N: usize> Anchor<N> {
    fn capture(x: Voltages<N>, s: &LocalStamp, curvature: Curvature) -> Option<Self> {
        let Curvature { l_i, l_q, radius_v } = curvature;
        if !radius_v.is_finite()
            || radius_v <= 0.
            || ![l_i, l_q].into_iter().all(|l| l.is_finite() && l >= 0.)
            || !x.iter().all(|v| v.is_finite())
            || !s.dq_dt.is_empty()
        {
            return None;
        }
        let i = s.f.as_slice().try_into().ok()?;
        let q = s.q.as_slice().try_into().ok()?;
        let matrix = |j: &[f64]| -> Option<[[f64; N]; N]> {
            let (rows, rest) = j.as_chunks::<N>();
            if !rest.is_empty() {
                return None;
            }
            rows.try_into().ok()
        };
        let g = matrix(&s.jf)?;
        let c = matrix(&s.jq)?;
        // Do not turn a nonconserving stamp into a conserving one. The
        // bridge constructs the last row as the dependent row in this order.
        let validate = |v: &Voltages<N>, j: &[[f64; N]; N]| {
            // Every entry participates in a conservation sum. NaN or
            // infinity anywhere makes its sum unequal to zero.
            if v.iter().sum::<f64>() != 0.
                || (0..N).any(|k| j.iter().map(|row| row[k]).sum::<f64>() != 0.)
            {
                return None;
            }
            // Subtractions, products, accumulation and dependent row sum.
            let scale = v.iter().map(|x| x.abs()).sum::<f64>()
                + radius_v * j.as_flattened().iter().map(|x| x.abs()).sum::<f64>();
            let allowance = (16. * N as f64 * f64::EPSILON) * scale.max(f64::MIN_POSITIVE);
            allowance.is_finite().then_some(allowance)
        };
        Some(Self {
            x,
            i,
            q,
            g,
            c,
            curvature,
            roundoff_i: validate(&i, &g)?,
            roundoff_q: validate(&q, &c)?,
        })
    }

    /// Integrating the Jacobian difference along the segment gives the
    /// Ostrowski remainder (L_I + L_Q/h) * ||dx||_inf^2 / 2. Round costs up
    /// and the available budget and radius down. Recheck the bound at use.
    fn certificate(&self, a0: f64, tol: f64, eta: f64) -> Option<Certificate> {
        if !a0.is_normal() || a0 <= 0. || !tol.is_finite() || tol <= 0. {
            return None;
        }
        let Curvature { l_i, l_q, radius_v } = self.curvature;
        let limit = (eta * tol).next_down();
        let roundoff = (self.roundoff_i + (self.roundoff_q * a0).next_up()).next_up();
        let available = (limit - roundoff).next_down();
        if !available.is_normal() || available <= 0. {
            return None;
        }
        let (quadratic, radius) = if l_i == 0. && l_q == 0. {
            (0., radius_v)
        } else {
            let k = (0.5 * (l_i + (l_q * a0).next_up()).next_up()).next_up();
            let square = available / k;
            if !k.is_normal() || !square.is_normal() {
                return None;
            }
            (k, square.next_down().sqrt().next_down().min(radius_v))
        };
        Some(Certificate {
            radius,
            quadratic,
            roundoff,
            history: 0.,
            limit,
        })
    }

    fn displacement(&self, x: Voltages<N>) -> std::result::Result<(Voltages<N>, f64), Wake> {
        let dx = std::array::from_fn(|k| x[k] - self.x[k]);
        if !dx.iter().all(|v| v.is_finite()) {
            return Err(Wake::Voltage);
        }
        let d = dx.into_iter().map(f64::abs).fold(0., f64::max);
        Ok((dx, if d == 0. { 0. } else { d.next_up() }))
    }

    fn predict(
        &self,
        x: Voltages<N>,
        cert: Certificate,
        spent: f64,
        budget: f64,
    ) -> std::result::Result<Prediction<N>, Wake> {
        let (dx, d) = self.displacement(x)?;
        if d >= cert.radius {
            return Err(Wake::Voltage);
        }
        let remainder = |k: f64, rounding: f64| {
            if d == 0. {
                return 0.;
            }
            // Affine laws have k = 0 or the least subnormal. At d <= 1/2
            // both products round to zero (including the tie to even).
            // Keep the final upward rounding without subnormal multiplies.
            const TINY: f64 = f64::from_bits(1);
            let nonlinear = if k <= TINY && d <= 0.5 {
                TINY
            } else {
                ((k * d).next_up() * d).next_up()
            };
            (nonlinear + rounding).next_up()
        };
        let local = remainder(cert.quadratic, cert.roundoff);
        let charge_error = remainder((0.5 * self.curvature.l_q).next_up(), self.roundoff_q);
        let bound = if cert.history == 0. {
            local
        } else {
            (local + cert.history).next_up()
        };
        if bound >= cert.limit {
            return Err(Wake::Certificate);
        }
        // Charge every reused Newton trial, even if a later trial moves back.
        let drift = if bound == 0. {
            spent
        } else {
            (spent + bound).next_up()
        };
        if drift >= budget {
            return Err(Wake::Drift);
        }
        let affine = |mut v: Voltages<N>, j: &[[f64; N]; N]| {
            if d != 0. {
                for (value, row) in v[..N - 1].iter_mut().zip(j) {
                    for (slope, change) in row.iter().zip(dx) {
                        *value += slope * change;
                    }
                }
                v[N - 1] = -v[..N - 1].iter().sum::<f64>();
            }
            v
        };
        let i = affine(self.i, &self.g);
        let q = affine(self.q, &self.c);
        if d != 0. && !i.iter().chain(&q).all(|v| v.is_finite()) {
            return Err(Wake::Certificate);
        }
        Ok(Prediction {
            i,
            q,
            local,
            bound,
            point: ChargePoint {
                distance: d,
                error: charge_error,
            },
            drift,
        })
    }
}

// The anchor stays fixed throughout sleep. Cache the outward-rounded norm,
// never the radius test or the history cost, which depend on the new step.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct ChargePoint {
    distance: f64,
    error: f64,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct DeviceDormancyState<const N: usize = 4> {
    previous_exact: Option<Voltages<N>>,
    accepted: [ChargePoint; 2],
    pending: Option<ChargePoint>,
    pending_bound: f64,
    quiet_steps: u32,
    sleep_steps: u32,
    drift_accum: f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Membership {
    // Both pending and accepted anchors need processing, even if a device
    // was omitted from the latest trial. Asleep is always a subset.
    anchored: u64,
    asleep: u64,
}

/// Dense device ordinals within a solver partition. Keep membership, small
/// counters, the large immutable anchors and diagnostics in separate arrays.
/// There is no cross-device error reduction or shared drift budget.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct DormancyManager<const N: usize = 4> {
    config: DormancyConfig,
    membership: Vec<Membership>,
    state: Vec<DeviceDormancyState<N>>,
    anchors: Vec<Option<Anchor<N>>>,
    stats: Vec<DormancyShadowStats>,
}

impl<const N: usize> DormancyManager<N> {
    pub fn new(devices: usize, config: DormancyConfig) -> Result<Self> {
        if !matches!(N, 4 | 9)
            || config.min_quiet_steps < 2
            || config.max_sleep_steps == 0
            || !config.quiet_abs_v.is_finite()
            || config.quiet_abs_v <= 0.
            || !config.quiet_rel.is_finite()
            || config.quiet_rel < 0.
            || !(0. < config.eta_margin && config.eta_margin < 1.)
            || !config.drift_budget.is_finite()
            || config.drift_budget <= 0.
        {
            return Err(error("invalid device dormancy thresholds"));
        }
        Ok(Self {
            config,
            membership: vec![Membership::default(); devices.div_ceil(64)],
            state: vec![DeviceDormancyState::default(); devices],
            anchors: vec![None; devices],
            stats: vec![DormancyShadowStats::default(); devices],
        })
    }

    pub fn enabled(&self) -> bool {
        self.config.mode == DormancyMode::Enabled
    }

    pub fn stats(&self, device: usize) -> &DormancyShadowStats {
        &self.stats[device]
    }

    pub fn is_dormant(&self, device: usize) -> bool {
        self.membership[device / 64].asleep & (1 << (device % 64)) != 0
    }

    fn wake(&mut self, device: usize, reason: Wake) {
        let word = &mut self.membership[device / 64];
        let bit = 1 << (device % 64);
        if word.anchored & bit == 0 {
            return;
        }
        word.anchored &= !bit;
        if word.asleep & bit != 0 {
            let stats = &mut self.stats[device];
            match reason {
                Wake::Voltage => stats.wakeups_by_voltage += 1,
                Wake::Drift => stats.wakeups_by_drift += 1,
                Wake::Refresh => stats.wakeups_by_refresh += 1,
                Wake::Reject => stats.wakeups_by_reject += 1,
                Wake::Force => stats.wakeups_by_force += 1,
                Wake::Certificate => stats.wakeups_by_certificate += 1,
            }
            word.asleep &= !bit;
        }
        self.state[device] = DeviceDormancyState::default();
        self.anchors[device] = None;
    }

    fn predict(
        &self,
        device: usize,
        x: Voltages<N>,
        step: ChargeStep,
        tol: f64,
    ) -> std::result::Result<Prediction<N>, Wake> {
        let state = &self.state[device];
        if !step.valid() {
            return Err(Wake::Certificate);
        }
        if state.sleep_steps >= self.config.max_sleep_steps {
            return Err(Wake::Refresh);
        }
        let anchor = self.anchors[device].as_ref().ok_or(Wake::Certificate)?;
        let mut cert = anchor
            .certificate(step.0[0], tol, self.config.eta_margin)
            .ok_or(Wake::Certificate)?;
        // Never use the last Newton trial as a predecessor. Even returning
        // right to the anchor cannot repair an out-of-radius Q_{n-1} or
        // Q_{n-2} after a step shrink. Debit their actual stencil weights.
        for (point, &weight) in state.accepted.iter().zip(&step.0[1..]) {
            if weight == 0. {
                continue;
            }
            if point.distance >= cert.radius {
                return Err(Wake::Certificate);
            }
            if point.error > 0. {
                cert.history = (cert.history + (point.error * weight.abs()).next_up()).next_up();
            }
        }
        anchor.predict(x, cert, state.drift_accum, self.config.drift_budget)
    }

    /// The callback fills the exact stamp at x and supplies a fresh bound.
    /// Shadow always runs it exactly once and leaves its result untouched.
    pub fn evaluate(
        &mut self,
        device: usize,
        x: Voltages<N>,
        h: f64,
        kcl_tol: f64,
        out: &mut LocalStamp,
        exact: impl FnOnce(&mut LocalStamp) -> Result<Option<Curvature>>,
    ) -> Result<()> {
        self.evaluate_step(device, x, ChargeStep::euler(h), kcl_tol, out, exact)
    }

    pub fn evaluate_step(
        &mut self,
        device: usize,
        x: Voltages<N>,
        step: ChargeStep,
        kcl_tol: f64,
        out: &mut LocalStamp,
        exact: impl FnOnce(&mut LocalStamp) -> Result<Option<Curvature>>,
    ) -> Result<()> {
        if device >= self.state.len() {
            return Err(error("device outside dormancy partition"));
        }
        let mut shadow = None;
        if self.is_dormant(device) {
            match self.predict(device, x, step, kcl_tol) {
                Ok(p) => {
                    let enabled = self.enabled();
                    let stats = &mut self.stats[device];
                    stats.eligible_evals += 1;
                    stats.max_certified_residual = stats.max_certified_residual.max(p.bound);
                    self.state[device].drift_accum = p.drift;
                    self.state[device].pending = Some(p.point);
                    self.state[device].pending_bound = p.bound;
                    if enabled {
                        let anchor = self.anchors[device].as_ref().unwrap();
                        out.dq_dt.clear();
                        // Fully overwrite the stamp without zeroing either
                        // Jacobian first, including after a change of width.
                        fn overwrite(dst: &mut Vec<f64>, src: &[f64]) {
                            dst.clear();
                            dst.extend_from_slice(src);
                        }
                        overwrite(&mut out.f, &p.i);
                        overwrite(&mut out.q, &p.q);
                        overwrite(&mut out.jf, anchor.g.as_flattened());
                        overwrite(&mut out.jq, anchor.c.as_flattened());
                        stats.skipped_evals += 1;
                        return Ok(());
                    }
                    shadow = Some(p);
                }
                Err(reason) => self.wake(device, reason),
            }
        }

        self.stats[device].exact_evals += 1;
        let curvature = exact(out).inspect_err(|_| self.wake(device, Wake::Certificate))?;
        if self.config.mode == DormancyMode::Off {
            return Ok(());
        }
        if let Some(p) = shadow {
            // Audit-only data (including a missing fresh certificate) cannot
            // influence the hypothetical Enabled trajectory or its counters.
            self.stats[device].audit(&p, out, step.0[0]);
        } else if let Some(anchor) = curvature
            .filter(|_| step.valid())
            .and_then(|l| Anchor::capture(x, out, l))
            .filter(|a| {
                a.certificate(step.0[0], kcl_tol, self.config.eta_margin)
                    .is_some()
            })
        {
            self.anchors[device] = Some(anchor);
            self.membership[device / 64].anchored |= 1 << (device % 64);
            self.state[device].pending = Some(ChargePoint::default());
            self.state[device].pending_bound = 0.;
        } else {
            self.wake(device, Wake::Certificate);
        }
        Ok(())
    }

    // Visit each anchor once in ordinal order. The callback may wake the
    // current device, so consume a copy of each word.
    fn for_each_anchor(&mut self, mut visit: impl FnMut(&mut Self, usize)) {
        for i in 0..self.membership.len() {
            let mut bits = self.membership[i].anchored;
            while bits != 0 {
                visit(self, 64 * i + bits.trailing_zeros() as usize);
                bits &= bits - 1;
            }
        }
    }

    /// Only accepted transitions count toward dwell and periodic refresh.
    /// An omitted device breaks the run of consecutive observations.
    pub fn on_step_accepted(&mut self) {
        if self.config.mode == DormancyMode::Off {
            return;
        }
        self.for_each_anchor(|m, device| {
            let Some(point) = m.state[device].pending.take() else {
                m.force_wake(device);
                return;
            };
            let dormant = m.is_dormant(device);
            let state = &mut m.state[device];
            if dormant {
                state.accepted = [point, state.accepted[0]];
                state.sleep_steps += 1;
                return;
            }
            let anchor = m.anchors[device].as_ref().unwrap();
            let previous = state.previous_exact.replace(anchor.x);
            let Some(old) = previous.filter(|&old| m.config.quiet(old, anchor.x)) else {
                state.quiet_steps = 0;
                return;
            };
            state.quiet_steps += 1;
            if state.quiet_steps >= m.config.min_quiet_steps {
                // Both points are exact. Only the older one is displaced
                // from the final anchor. Quiet implies finite differences.
                let distance = anchor.displacement(old).expect("quiet transition").1;
                state.accepted = [
                    point,
                    ChargePoint {
                        distance,
                        error: 0.,
                    },
                ];
                m.membership[device / 64].asleep |= 1 << (device % 64);
            }
        });
    }

    pub fn force_wake(&mut self, device: usize) {
        self.wake(device, Wake::Force);
    }

    /// Invalidate trial anchors and require a new exact dwell on retry.
    pub fn on_step_reject(&mut self) {
        self.for_each_anchor(|m, device| m.wake(device, Wake::Reject));
    }

    /// Pure in-memory rollback image, including pending trials and telemetry.
    pub fn snapshot(&self) -> Self {
        self.clone()
    }

    pub fn restore(&mut self, snapshot: &Self) {
        self.config = snapshot.config;
        self.membership.clone_from(&snapshot.membership);
        self.state.clone_from(&snapshot.state);
        self.anchors.clone_from(&snapshot.anchors);
        self.stats.clone_from(&snapshot.stats);
    }

    /// An exact copy, including pending trials, accepted history and counters.
    pub fn checkpoint(&self) -> Self {
        self.snapshot()
    }

    pub fn pending_bound(&self, device: usize) -> Option<f64> {
        let state = &self.state[device];
        state.pending.map(|_| state.pending_bound)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DeviceEval, EvalPoint, Mos1, MosType, Node};

    #[test]
    fn vx_dormancy_auxiliary_equations_do_not_enter_terminal_balance() {
        let mut f = [1., -2., 4., 7., -8., 1e6, -1e5];
        let mut q = [3., 1., 2., 9., 7., 8e5, 5e4];
        let prev = [1., 2., 3., -10., 4., 0., 0.];
        // The last two rows represent an absolute noise drive and a branch.
        let ret = close_transfer(&mut f, &mut q, &prev, 3, 0b11111);
        assert_eq!(ret, (5., -13., -3.));
        assert_eq!(f[..5].iter().sum::<f64>(), 0.);
        assert_eq!(q[..5].iter().sum::<f64>(), 0.);
        assert_eq!(&f[5..], &[1e6, -1e5]);
        assert_eq!(&q[5..], &[8e5, 5e4]);
    }

    #[test]
    fn vx_dormancy_transfer_closes_across_repeated_wakes() {
        for n in [4, 9] {
            for reference in [3, n] {
                let mut old = vec![0.; n];
                for step in 0..4096 {
                    // A tiny drift between large, nonlinear wake transfers.
                    let bias = f64::from(step / 31) + f64::from(step % 31) * 1e-8;
                    let mut q: Vec<_> = (0..n).map(|i| (bias + i as f64).sin() * 1e-12).collect();
                    let mut f: Vec<_> = q.iter().map(|v| v * 1e7).collect();
                    let (current, charge, delta) =
                        close_transfer(&mut f, &mut q, &old, reference, u16::MAX);
                    let independent = || (0..n).filter(|&i| i != reference);
                    assert_eq!(independent().map(|i| f[i]).sum::<f64>() + current, 0.);
                    assert_eq!(independent().map(|i| q[i]).sum::<f64>() + charge, 0.);
                    assert_eq!(
                        independent().map(|i| q[i] - old[i]).sum::<f64>() + delta,
                        0.
                    );
                    if reference < n {
                        assert_eq!(f[reference], current);
                        assert!((q[reference] - charge).abs() <= f64::EPSILON * charge.abs());
                        let roundoff =
                            q.iter().chain(&old).map(|v| v.abs()).sum::<f64>() * f64::EPSILON;
                        assert!(((q[reference] - old[reference]) - delta).abs() <= 4. * roundoff);
                    }
                    old = q;
                }
            }
        }
    }

    fn config(mode: DormancyMode) -> DormancyConfig {
        DormancyConfig {
            mode,
            quiet_abs_v: 1e-3,
            quiet_rel: 0.,
            min_quiet_steps: 2,
            eta_margin: 0.25,
            drift_budget: 1e-2,
            max_sleep_steps: 16,
        }
    }

    fn bits(stamp: &LocalStamp) -> Vec<u64> {
        stamp
            .f
            .iter()
            .chain(&stamp.q)
            .chain(&stamp.jf)
            .chain(&stamp.jq)
            .chain(&stamp.dq_dt)
            .map(|v| v.to_bits())
            .collect()
    }

    // Three quadratic branches into the fourth terminal. Each branch
    // voltage can change by twice the maximum terminal displacement.
    fn quadratic(x: Voltages, s: &mut LocalStamp) -> Curvature {
        s.clear(4);
        for (k, a) in [0.5, -1., 2.].into_iter().enumerate() {
            let v = x[k] - x[3];
            s.f[k] = a * v * v;
            s.q[k] = (1. + a * v) * v;
            for (j, sign) in [(k, 1.), (3, -1.)] {
                s.jf[4 * k + j] = sign * 2. * a * v;
                s.jq[4 * k + j] = sign * (1. + 2. * a * v);
            }
        }
        s.f[3] = -s.f[..3].iter().sum::<f64>();
        s.q[3] = -s.q[..3].iter().sum::<f64>();
        for j in [&mut s.jf, &mut s.jq] {
            for k in 0..4 {
                j[12 + k] = -(j[k] + j[k + 4] + j[k + 8]);
            }
        }
        Curvature {
            l_i: 28.,
            l_q: 28.,
            radius_v: 0.1,
        }
    }

    fn trial(m: &mut DormancyManager, x: Voltages, h: f64, tol: f64) -> LocalStamp {
        let mut out = LocalStamp::default();
        m.evaluate(0, x, h, tol, &mut out, |s| Ok(Some(quadratic(x, s))))
            .unwrap();
        out
    }

    fn sleeping(cfg: DormancyConfig, x: Voltages) -> DormancyManager {
        let mut m = DormancyManager::new(1, cfg).unwrap();
        for _ in 0..=cfg.min_quiet_steps {
            assert!(!m.is_dormant(0));
            trial(&mut m, x, 1., 1e-3);
            m.on_step_accepted();
        }
        assert!(m.is_dormant(0));
        m
    }

    #[test]
    fn empty_partition_rejects_trials_without_mutating_the_image() {
        let cfg = config(DormancyMode::Enabled);
        assert!(DormancyManager::<0>::new(0, cfg).is_err());
        let mut m = DormancyManager::<9>::new(0, cfg).unwrap();
        let image = m.checkpoint();
        m.on_step_accepted();
        m.on_step_reject();
        let mut out = LocalStamp::default();
        assert!(m
            .evaluate(0, [0.; 9], 1., 1., &mut out, |_| unreachable!())
            .is_err());
        assert_eq!(m, image);
    }

    #[test]
    fn first_bdf_trial_checks_the_pre_sleep_point_even_after_restore() {
        let mut m = DormancyManager::new(1, config(DormancyMode::Enabled)).unwrap();
        for v in [9e-4, 9e-4] {
            trial(&mut m, [v; 4], 1., 1e-3);
            m.on_step_accepted();
        }
        trial(&mut m, [0.; 4], 1., 1e-3);
        let pending = m.snapshot();
        for _ in 0..2 {
            m.on_step_accepted();
            assert!(m.is_dormant(0));
            let mut out = LocalStamp::default();
            m.evaluate_step(
                0,
                [0.; 4],
                ChargeStep([192., -256., 64.]),
                1e-3,
                &mut out,
                |s| Ok(Some(quadratic([0.; 4], s))),
            )
            .unwrap();
            assert_eq!(m.stats(0).wakeups_by_certificate, 1);
            m.on_step_reject();
            m.restore(&pending);
            assert_eq!(m, pending);
        }
    }

    #[test]
    fn affine_conserves_current_and_charge_without_recentering() {
        let x = [0.6, 0.3, 0.15, -0.05];
        let mut m = sleeping(config(DormancyMode::Enabled), x);
        let mut exact = LocalStamp::default();
        quadratic(x, &mut exact);
        let y = [0.6002, 0.2997, 0.15025, -0.0499];
        let p = trial(&mut m, y, 1., 1e-3);
        assert_eq!(p.f.iter().sum::<f64>(), 0.);
        assert_eq!(p.q.iter().sum::<f64>(), 0.);
        for (v, base, j) in [(&p.f, &exact.f, &p.jf), (&p.q, &exact.q, &p.jq)] {
            for k in 0..4 {
                let expected =
                    (0..4).fold(base[k], |val, col| val + j[4 * k + col] * (y[col] - x[col]));
                assert!((v[k] - expected).abs() < 4. * f64::EPSILON);
                assert_ne!(v[k], base[k]);
            }
        }
        assert_eq!(p.jf, exact.jf);
        assert_eq!(p.jq, exact.jq);
        m.on_step_accepted();
        let back = trial(&mut m, x, 1., 1e-3);
        assert_eq!(bits(&back), bits(&exact));
        assert_eq!(m.stats(0).skipped_evals, 2);
    }

    #[test]
    fn strict_dwell_counts_only_consecutive_accepted_transitions() {
        let mut cfg = config(DormancyMode::Enabled);
        cfg.quiet_abs_v = 0.125;
        let mut m = DormancyManager::new(1, cfg).unwrap();
        for k in 0..5 {
            let x = [0., 0., 0., if k >= 2 { 0.125 } else { 0. }];
            for _ in 0..8 {
                trial(&mut m, x, 1., 1e-3);
                assert!(!m.is_dormant(0));
            }
            m.on_step_accepted();
            assert_eq!(m.is_dormant(0), k == 4);
        }
        assert_eq!(m.stats(0).exact_evals, 40);
        m.force_wake(0);
        assert!(!m.is_dormant(0));
        assert_eq!(m.stats(0).wakeups_by_force, 1);
        cfg.quiet_rel = 0.125;
        assert!(cfg.quiet([1.; 4], [1.25; 4]));
        assert!(!cfg.quiet([0.; 4], [0.25; 4]));
    }

    #[test]
    fn radius_is_strict_and_recomputed_on_every_newton_trial() {
        let mut s = LocalStamp::default();
        s.clear(4);
        let c = Curvature {
            l_i: 2.,
            l_q: 6.,
            radius_v: 2.,
        };
        let a = Anchor::capture([0.; 4], &s, c).unwrap();
        let cert = || a.certificate(1., 4., 0.25).unwrap();
        // 0.5 * (2 + 6) * 0.5^2 == 1 A.
        assert!((0.5 - cert().radius).abs() < 8. * f64::EPSILON);
        assert!(a.predict([0.499; 4], cert(), 0., 2.).is_ok());
        for v in [0.5_f64.next_down(), 0.5, 0.5_f64.next_up(), f64::NAN] {
            for k in 0..4 {
                let mut x = [0.; 4];
                x[k] = v;
                assert!(a.predict(x, cert(), 0., 2.).is_err());
            }
        }
        let linear = Anchor::capture(
            [0.; 4],
            &s,
            Curvature {
                l_i: 0.,
                l_q: 0.,
                radius_v: 0.1,
            },
        )
        .unwrap();
        assert_eq!(linear.certificate(1., 1., 0.25).unwrap().radius, 0.1);
        let mut wide = linear;
        wide.curvature.radius_v = 2.;
        let tiny = f64::from_bits(1);
        for d in [
            f64::MIN_POSITIVE,
            0.5_f64.next_down(),
            0.5,
            0.5_f64.next_up(),
            1.,
        ] {
            let cert = wide.certificate(1., 1., 0.25).unwrap();
            let original =
                |k: f64, r: f64| (((k * d).next_up() * d).next_up() + r).next_up().to_bits();
            let local = original(0., cert.roundoff);
            let q = original(tiny, wide.roundoff_q);
            let p = wide.predict([d.next_down(); 4], cert, 0., 1.).unwrap();
            assert_eq!((p.local.to_bits(), p.point.error.to_bits()), (local, q));
        }
        for (h, tol) in [(1e-4, 1e-3), (1., 1e-7)] {
            let mut m = sleeping(config(DormancyMode::Enabled), [0.; 4]);
            let x = [1e-4, 0., 0., 0.];
            trial(&mut m, x, 1., 1e-3);
            assert!(m.is_dormant(0));
            let exact = trial(&mut m, x, h, tol);
            assert_eq!(exact.f[0], 0.5e-8);
            assert_eq!(m.stats(0).skipped_evals, 1);
            assert_eq!(m.stats(0).wakeups_by_voltage, 1);
            assert!(!m.is_dormant(0));
        }
    }

    #[test]
    fn charge_history_is_recertified_on_step_shrink() {
        let x = [0.; 4];
        let far = [0.0025, 0., 0., 0.];
        let tol = 1e-3;
        for mode in [DormancyMode::Enabled, DormancyMode::Shadow] {
            for shrink in [4., 16.] {
                for bdf2 in [false, true] {
                    let mut m = sleeping(config(mode), x);
                    trial(&mut m, far, 1., tol);
                    m.on_step_accepted();
                    if bdf2 {
                        trial(&mut m, x, 1., tol);
                        m.on_step_accepted();
                        // Euler only needs n-1. The pending trial must not
                        // displace n-2 in the accepted BDF2 stencil.
                        trial(&mut m, x, 1. / shrink, tol);
                        assert!(m.is_dormant(0));
                    }
                    let before = *m.stats(0);
                    let step = if bdf2 {
                        // Unequal-step BDF2 with previous h=1.
                        let ratio = 1. / shrink;
                        ChargeStep([
                            shrink * (1. + 2. * ratio) / (1. + ratio),
                            -shrink * (1. + ratio),
                            shrink * ratio * ratio / (1. + ratio),
                        ])
                    } else {
                        ChargeStep::euler(1. / shrink)
                    };
                    // At the anchor the new-point error is exactly zero.
                    // Only the accepted, now too distant predecessor can wake.
                    let mut out = LocalStamp::default();
                    m.evaluate_step(0, x, step, tol, &mut out, |s| Ok(Some(quadratic(x, s))))
                        .unwrap();
                    assert!(!m.is_dormant(0));
                    assert_eq!(m.stats(0).wakeups_by_certificate, 1);
                    assert_eq!(m.stats(0).exact_evals, before.exact_evals + 1);
                    assert_eq!(m.stats(0).eligible_evals, before.eligible_evals);
                }
            }
        }
        // Both points fit the radius individually, but their error sum
        // exceeds the row budget. This must also trigger an exact wake.
        let mut m = sleeping(config(DormancyMode::Enabled), x);
        trial(&mut m, far, 1., tol);
        m.on_step_accepted();
        trial(&mut m, far, 1., tol);
        assert_eq!(m.stats(0).wakeups_by_certificate, 1);
    }

    #[test]
    fn an_audit_cannot_change_the_hypothetical_enabled_path() {
        let x = [0.; 4];
        let mut live = sleeping(config(DormancyMode::Enabled), x);
        let mut shadow = sleeping(config(DormancyMode::Shadow), x);
        for n in 1..=12 {
            let y = [f64::from(n) * 1e-5, 0., 0., 0.];
            let mut out = LocalStamp::default();
            for m in [&mut live, &mut shadow] {
                m.evaluate(0, y, 1., 1e-3, &mut out, |s| {
                    quadratic(y, s);
                    if n == 4 {
                        s.q[0] += 1.;
                    }
                    Ok(None) // An audit need not requalify the anchor.
                })
                .unwrap();
                m.on_step_accepted();
            }
            assert_eq!(live.state, shadow.state);
            assert_eq!(live.anchors, shadow.anchors);
            assert_eq!(live.membership, shadow.membership);
            assert_eq!(live.stats(0).skipped_evals, shadow.stats(0).eligible_evals);
        }
        assert_eq!(shadow.stats(0).eligible_evals, 12);
        assert_eq!(shadow.stats(0).false_sleeps, 1);
    }

    #[test]
    fn invalid_inputs_never_seed_or_reuse_an_anchor() {
        let cfg = config(DormancyMode::Enabled);
        for bad in [
            DormancyConfig {
                min_quiet_steps: 1,
                ..cfg
            },
            DormancyConfig {
                max_sleep_steps: 0,
                ..cfg
            },
            DormancyConfig {
                eta_margin: 1.,
                ..cfg
            },
            DormancyConfig {
                eta_margin: f64::NAN,
                ..cfg
            },
            DormancyConfig {
                quiet_abs_v: -1.,
                ..cfg
            },
            DormancyConfig {
                quiet_rel: f64::INFINITY,
                ..cfg
            },
            DormancyConfig {
                drift_budget: 0.,
                ..cfg
            },
        ] {
            assert!(DormancyManager::<4>::new(1, bad).is_err());
        }
        let mut m = DormancyManager::new(1, DormancyConfig::default()).unwrap();
        for _ in 0..10 {
            trial(&mut m, [0.; 4], 1., 1.);
            m.on_step_accepted();
        }
        assert_eq!(m.stats(0).eligible_fraction(), 0.);
        assert_eq!(m.stats(0).exact_evals, 10);
        let mut out = LocalStamp::default();
        let bounds = quadratic([0.; 4], &mut out);
        for invalid in [f64::NAN, f64::INFINITY, -1.] {
            for l in [
                Curvature {
                    l_i: invalid,
                    ..bounds
                },
                Curvature {
                    l_q: invalid,
                    ..bounds
                },
                Curvature {
                    radius_v: invalid,
                    ..bounds
                },
            ] {
                assert!(Anchor::capture([0.; 4], &out, l).is_none());
            }
        }
        for invalid in [f64::NAN, f64::INFINITY, -1., 0., f64::from_bits(1)] {
            for (h, tol) in [(invalid, 1.), (1., invalid)] {
                let mut m = sleeping(cfg, [0.; 4]);
                trial(&mut m, [0.; 4], h, tol);
                assert!(!m.is_dormant(0));
                assert_eq!(m.stats(0).wakeups_by_certificate, 1);
                assert!(m.anchors[0].is_none());
            }
        }
        let mut m = DormancyManager::new(1, cfg).unwrap();
        for defect in 0..6 {
            for _ in 0..5 {
                m.evaluate(0, [0.; 4], 1., 1., &mut out, |s| {
                    let l = quadratic([0.; 4], s);
                    match defect {
                        0 => return Ok(None),
                        1 => s.q[3] = 1.,
                        2 => s.jf[7] = 2.,
                        3 => s.jq[0] = f64::NAN,
                        4 => s.dq_dt.push(1.),
                        _ => s.f.clear(),
                    }
                    Ok(Some(l))
                })
                .unwrap();
                m.on_step_accepted();
                assert!(!m.is_dormant(0));
            }
        }
        assert_eq!(m.stats(0).exact_evals, 30);
    }

    #[test]
    fn drift_is_charged_per_iterate_and_exact_wake_replaces_curvature() {
        let mut cfg = config(DormancyMode::Enabled);
        cfg.drift_budget = 7e-7;
        let mut m = sleeping(cfg, [0.; 4]);
        let x = [1e-4, 0., 0., 0.];
        // The per-iterate bound is just over 2.8e-7 A. The third request
        // must evaluate exactly even though no timestep has been accepted.
        for _ in 0..2 {
            trial(&mut m, x, 1., 1e-3);
        }
        assert_eq!(m.stats(0).skipped_evals, 2);
        let mut out = LocalStamp::default();
        for _ in 0..=cfg.min_quiet_steps {
            m.evaluate(0, x, 1., 1e-3, &mut out, |s| {
                Ok(Some(Curvature {
                    l_q: 1e6,
                    ..quadratic(x, s)
                }))
            })
            .unwrap();
            m.on_step_accepted();
        }
        assert_eq!(m.stats(0).wakeups_by_drift, 1);
        assert!(m.is_dormant(0));
        // The old radius allowed this displacement, the new one cannot.
        trial(&mut m, [0.; 4], 1., 1e-3);
        assert_eq!(m.stats(0).wakeups_by_voltage, 1);
        assert!(!m.is_dormant(0));
        // Losing a bound before acceptance must discard the earlier seed.
        m.evaluate(0, [0.; 4], 1., 1e-3, &mut out, |_| Ok(None))
            .unwrap();
        m.on_step_accepted();
        assert!(m.anchors[0].is_none());
    }

    #[test]
    fn shadow_detects_a_false_certificate_and_returns_exact_data() {
        let mut m = sleeping(config(DormancyMode::Shadow), [0.; 4]);
        let x = [1e-4; 4];
        let mut out = LocalStamp::default();
        m.evaluate(0, x, 1., 1e-3, &mut out, |s| {
            let l = quadratic(x, s);
            s.q[0] = 0.1;
            s.q[3] = -0.1;
            Ok(Some(l))
        })
        .unwrap();
        assert_eq!(out.q[0], 0.1);
        assert_eq!(m.stats(0).max_charge_error, 0.1);
        assert_eq!(m.stats(0).false_sleeps, 1);
        assert_eq!(m.stats(0).skipped_evals, 0);
        // Keep auditing the whole hypothetical run, even after a violation.
        assert!(m.is_dormant(0));
    }

    #[test]
    fn rejected_step_and_checkpoint_replay_are_bit_exact() {
        let mut cfg = config(DormancyMode::Enabled);
        cfg.max_sleep_steps = 2;
        let x = [0.25, 0.3, -0., 0.];
        let y = [0.2501, 0.3, 0., 0.];
        let mut m = sleeping(cfg, x);
        trial(&mut m, y, 1., 1e-3);
        m.on_step_accepted();
        assert!(m.state[0].drift_accum > 0.);
        let image = m.snapshot();
        let replay = |m: &mut DormancyManager| {
            let stamps = [y, x, y, y, x].map(|point| {
                let result = trial(m, point, 0.25, 1e-3);
                m.on_step_accepted();
                bits(&result)
            });
            (stamps, m.snapshot())
        };
        let reference = replay(&mut m);
        assert_eq!(m.stats(0).wakeups_by_refresh, 1);
        m.restore(&image);
        trial(&mut m, y, 0.5, 1e-3);
        m.on_step_reject();
        assert_eq!(m.stats(0).wakeups_by_reject, 1);
        assert_eq!(m.state[0], DeviceDormancyState::default());
        assert!(m.anchors[0].is_none());
        let exact = m.stats(0).exact_evals;
        trial(&mut m, y, 0.125, 1e-3);
        assert_eq!(m.stats(0).exact_evals, exact + 1);
        // Reject after a voltage wake has installed a speculative exact stamp.
        m.restore(&image);
        trial(&mut m, [5.; 4], 1., 1e-3);
        assert_eq!(m.anchors[0].as_ref().unwrap().x, [5.; 4]);
        m.on_step_reject();
        assert!(m.anchors[0].is_none());
        m.restore(&image);
        assert_eq!(
            m.state[0].drift_accum.to_bits(),
            image.state[0].drift_accum.to_bits()
        );
        assert_eq!(m, image);
        assert_eq!(replay(&mut m), reference);

        m.restore(&image);
        let immutable: &DormancyManager = &m;
        let restart = immutable.checkpoint();
        assert!(m.is_dormant(0));
        assert_eq!(m.stats(0).wakeups_by_force, 0);
        assert_eq!(m, image);
        assert_eq!(replay(&mut m), reference);
        m.restore(&restart);
        assert_eq!(replay(&mut m), reference);
    }

    const VTH: f64 = 0.45;
    const TAU: f64 = 1e-11;

    // Weak inversion with a matched quadratic continuation at threshold.
    // Certify only the exponential branch, including its whole Vgs interval.
    fn subthreshold(x: Voltages, s: &mut LocalStamp) -> Option<Curvature> {
        const VT: f64 = 0.026;
        const ITH: f64 = 1e-5;
        let z = (x[1] - x[2] - VTH) / VT;
        let (i, gm) = if z < 0. {
            let i = ITH * crate::detmath::exp(z);
            (i, i / VT)
        } else {
            (ITH * (1. + z + z * z / 2.), ITH * (1. + z) / VT)
        };
        s.clear(4);
        s.f.copy_from_slice(&[i, 0., -i, 0.]);
        s.q.copy_from_slice(&[0., TAU * i, -TAU * i, 0.]);
        for (k, slope) in [(1, gm), (2, -gm)] {
            s.jf[k] = slope;
            s.jf[8 + k] = -slope;
            s.jq[4 + k] = TAU * slope;
            s.jq[8 + k] = -TAU * slope;
        }
        let radius_v = (0.49 * -z * VT).min(2e-3);
        let l_i = 4.01 * ITH * crate::detmath::exp(z + 2. * radius_v / VT) / (VT * VT);
        (z < 0.).then_some(Curvature {
            l_i,
            l_q: TAU * l_i,
            radius_v,
        })
    }

    #[test]
    fn slow_subthreshold_ramp_and_comparator_kick_wake_before_crossing() {
        let cfg = DormancyConfig {
            quiet_abs_v: 1e-4,
            drift_budget: 2e-9,
            max_sleep_steps: 128,
            ..config(DormancyMode::Enabled)
        };
        let mut live = DormancyManager::new(1, cfg).unwrap();
        let mut shadow = DormancyManager::new(
            1,
            DormancyConfig {
                mode: DormancyMode::Shadow,
                ..cfg
            },
        )
        .unwrap();
        let mut reference = LocalStamp::default();
        let mut out = LocalStamp::default();
        let mut worst_relative = 0_f64;
        let mut probe = |m: &mut DormancyManager, gate: f64| {
            let x = [0.8, gate, 0., 0.];
            subthreshold(x, &mut reference);
            let mut ran = false;
            m.evaluate(0, x, TAU, 4e-9, &mut out, |s| {
                ran = true;
                Ok(subthreshold(x, s))
            })
            .unwrap();
            if ran {
                assert_eq!(bits(&out), bits(&reference));
            } else {
                assert!(gate < VTH);
                let di = (out.f[0] - reference.f[0]).abs();
                let dq = (out.q[1] - reference.q[1]).abs();
                assert!(di + dq / TAU < 1e-9);
                worst_relative = worst_relative
                    .max(di / reference.f[0])
                    .max(dq / reference.q[1]);
            }
            ran
        };
        // Every increment is quiet in isolation. Both budget and curvature
        // must wake before even reaching the threshold's local domain cap.
        for n in 0..=1202 {
            let gate = VTH + f64::from(n - 1200) * 5e-5;
            let was_asleep = live.is_dormant(0);
            let ran = probe(&mut live, gate);
            assert!(probe(&mut shadow, gate));
            if n == 1100 {
                assert!(live.stats(0).wakeups_by_drift > 0);
                assert!(live.stats(0).wakeups_by_voltage > 0);
            }
            if n == 1198 {
                assert!(gate < VTH && was_asleep && ran && !live.is_dormant(0));
            }
            if n >= 1199 {
                assert!(ran);
            }
            live.on_step_accepted();
            shadow.on_step_accepted();
            assert_eq!(live.is_dormant(0), shadow.is_dormant(0));
            assert_eq!(live.stats(0).skipped_evals, shadow.stats(0).eligible_evals);
        }
        for m in [&mut live, &mut shadow] {
            for _ in 0..3 {
                probe(m, 0.42);
                m.on_step_accepted();
            }
            assert!(m.is_dormant(0));
            probe(m, 0.42001);
            let wakes = m.stats(0).wakeups_by_voltage;
            assert!(probe(m, 0.62));
            assert_eq!(m.stats(0).wakeups_by_voltage, wakes + 1);
            assert!(probe(m, 0.42)); // Newton backs up within the same step.
        }
        let audit = shadow.stats(0);
        eprintln!("ramp max relative error {worst_relative:e}, audit {audit:?}");
        assert!((4.59e-5..4.60e-5).contains(&worst_relative));
        assert_eq!(audit.eligible_evals, 620);
        assert_eq!(live.stats(0).skipped_evals, audit.eligible_evals);
        assert_eq!(audit.exact_evals, 1209);
        assert!((8.73e-11..8.74e-11).contains(&audit.max_current_error));
        assert!((8.73e-22..8.74e-22).contains(&audit.max_charge_error));
        assert!(audit.max_actual_residual <= audit.max_certified_residual);
        assert!(audit.max_certified_residual < 1e-9);
        assert_eq!(audit.false_sleeps, 0);
        assert_eq!(audit.skipped_evals, 0);
        assert!(audit.eligible_fraction() > 0.);
    }

    #[test]
    fn device_partitions_are_bit_exact_across_workers() {
        // Uneven device partitions cross word boundaries, with different
        // wake, refresh and acceptance patterns in adjacent lanes.
        const N: usize = 197;
        for mode in [DormancyMode::Enabled, DormancyMode::Shadow] {
            let run = |workers: usize| {
                std::thread::scope(|scope| {
                    let jobs: Vec<_> = (0..workers)
                        .map(|worker| {
                            scope.spawn(move || {
                                let start = worker * N / workers;
                                let count = (worker + 1) * N / workers - start;
                                let mut m = DormancyManager::new(count, config(mode)).unwrap();
                                let mut trace = vec![Vec::new(); count];
                                let mut out = LocalStamp::default();
                                for step in 0..55 {
                                    for (k, record) in trace.iter_mut().enumerate() {
                                        let id = start + k;
                                        let phase = (step + id * 7) % (17 + id % 19);
                                        let kick =
                                            if phase == 1 { 0.2 } else { phase as f64 * 8e-5 };
                                        let x = [0.1 + kick, id as f64 * 0.001, -0., 0.];
                                        m.evaluate(k, x, 1., 1e-3, &mut out, |s| {
                                            Ok(Some(quadratic(x, s)))
                                        })
                                        .unwrap();
                                        record.extend(bits(&out));
                                        record.push(m.state[k].drift_accum.to_bits());
                                        record.push(u64::from(m.is_dormant(k)));
                                    }
                                    if step == 27 {
                                        m.on_step_reject();
                                    } else {
                                        m.on_step_accepted();
                                    }
                                }
                                trace.into_iter().zip(m.stats).collect::<Vec<_>>()
                            })
                        })
                        .collect();
                    jobs.into_iter()
                        .flat_map(|job| job.join().unwrap())
                        .collect::<Vec<_>>()
                })
            };
            let serial = run(1);
            assert!(serial
                .iter()
                .all(|(_, stats)| stats.eligible_evals > 0 && stats.false_sleeps == 0));
            for workers in [4, 8, 20] {
                let parallel = run(workers);
                assert_eq!(serial.len(), parallel.len());
                for (id, (a, b)) in serial.iter().zip(&parallel).enumerate() {
                    assert_eq!(a, b, "device {id}, {workers} workers");
                }
            }
        }
    }

    const STAGES: usize = 16;
    const DT: f64 = 0.5e-12;

    struct Sample {
        input: f64,
        v: [f64; STAGES],
        calls: [usize; STAGES],
    }

    fn inverter_chain(mode: DormancyMode) -> (Vec<Sample>, DormancyManager) {
        let devices = [MosType::Nmos, MosType::Pmos].map(|kind| {
            let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
            m.vth = 0.35;
            m.lambda = 0.;
            m.gmin = 0.;
            m.isat = 0.;
            // Use nonlinear junction charge and lump fanout gate loads
            // to ground. This makes the full Newton system triangular.
            m.cox = 0.;
            m.cgdo = 0.;
            m.cgso = 0.;
            m.cgbo = 0.;
            m
        });
        let cfg = DormancyConfig {
            mode,
            quiet_abs_v: 5e-5,
            quiet_rel: 1e-5,
            eta_margin: 0.2,
            drift_budget: 1e-8,
            max_sleep_steps: 48,
            ..Default::default()
        };
        let mut manager = DormancyManager::new(2 * STAGES, cfg).unwrap();
        let mut stamp = LocalStamp::default();
        let mut v = std::array::from_fn(|k| if k % 2 == 0 { 1. } else { 0. });
        let mut last_q = [0.; STAGES];
        let mut samples = Vec::new();
        const LOAD: f64 = 3e-15;
        for step in 0..=3400 {
            // Two edges plus a small triangular rail ripple throughout idle.
            let vdd = 1. + 2e-6 * f64::from((step % 64).min(64 - step % 64));
            let ramp = |start: i32| (f64::from(step - start) / 20.).clamp(0., 1.);
            let input = vdd * (ramp(200) - ramp(1800));
            let mut gate = input;
            let mut calls = [0; STAGES];
            for k in 0..STAGES {
                let mut drain = v[k];
                for iter in 0.. {
                    assert!(iter < 12, "Newton failed at step {step}, stage {k}");
                    let mut i = 0.;
                    let mut q = LOAD * drain;
                    let mut jac = LOAD / DT;
                    for (j, m) in devices.iter().enumerate() {
                        let rail = if j == 0 { 0. } else { vdd };
                        let x = [drain, gate, rail, rail];
                        manager
                            .evaluate(2 * k + j, x, DT, 1e-8, &mut stamp, |s| {
                                calls[k] += 1;
                                m.evaluate(
                                    &EvalPoint {
                                        x: &x,
                                        time: f64::from(step) * DT,
                                        init_lim: false,
                                        enable_lim: false,
                                        tran: true,
                                    },
                                    s,
                                );
                                // With lambda = gamma = 0, Id is a difference of
                                // two positive-part squares scaled by beta/2.
                                // Each contributes at most 4 beta. For both
                                // junctions |dC/dV| < 1e-15 F/V up to 0.1 V
                                // forward bias (Cj=1 fF, Pb=0.8, m=1/2).
                                assert!((-0.05..=1.05).contains(&drain));
                                Ok(Some(Curvature {
                                    l_i: 8.01 * m.kp * m.w / m.l,
                                    l_q: 8.1e-15,
                                    radius_v: 0.01,
                                }))
                            })
                            .unwrap();
                        i += stamp.f[0];
                        q += stamp.q[0];
                        jac += stamp.jf[0] + stamp.jq[0] / DT;
                    }
                    // Backward Euler with the accepted total charge, also
                    // across refreshes and the dormant-to-exact transition.
                    let residual = i + (q - last_q[k]) / DT;
                    if step == 0 || residual.abs() < 1e-13 {
                        last_q[k] = q;
                        break;
                    }
                    drain -= residual / jac;
                }
                gate = drain;
                v[k] = drain;
            }
            manager.on_step_accepted();
            samples.push(Sample { input, v, calls });
        }
        (samples, manager)
    }

    #[test]
    fn native_cmos_chain_saves_idle_evaluations_and_preserves_edges() {
        let (reference, _) = inverter_chain(DormancyMode::Off);
        let (fast, live) = inverter_chain(DormancyMode::Enabled);
        let (shadow, audit) = inverter_chain(DormancyMode::Shadow);
        let mut squared = 0.;
        let mut max_edge_error = 0_f64;
        let mut idle_exact = 0;
        let mut idle_fast = 0;
        for k in 0..STAGES {
            let mut baseline = 0;
            let mut reduced = 0;
            for ((a, b), c) in reference.iter().zip(&fast).zip(&shadow) {
                assert_eq!(a.v[k].to_bits(), c.v[k].to_bits());
                assert_eq!(a.calls[k], c.calls[k]);
                squared += (b.v[k] - a.v[k]).powi(2);
                // Classify once from the exact input and output. Use actual
                // native callback counts, including extra Newton iterations.
                let gate = if k == 0 { a.input } else { a.v[k - 1] };
                let at_rail = |v: f64| v.abs().min((1. - v).abs()) < 1e-3;
                if at_rail(gate) && at_rail(a.v[k]) {
                    baseline += a.calls[k];
                    reduced += b.calls[k];
                }
            }
            assert!(
                baseline > 0 && 10 * reduced <= baseline,
                "stage {k}: {reduced}/{baseline}"
            );
            idle_exact += baseline;
            idle_fast += reduced;
            let crossings = |trace: &[Sample]| {
                trace
                    .windows(2)
                    .enumerate()
                    .filter_map(|(n, pair)| {
                        let (a, b) = (pair[0].v[k], pair[1].v[k]);
                        ((a < 0.5) != (b < 0.5)).then(|| (n as f64 + (0.5 - a) / (b - a)) * DT)
                    })
                    .collect::<Vec<_>>()
            };
            let expected = crossings(&reference);
            let actual = crossings(&fast);
            assert_eq!(expected.len(), 2);
            assert_eq!(actual.len(), 2);
            for (a, b) in expected.iter().zip(actual) {
                max_edge_error = max_edge_error.max((a - b).abs());
            }
        }
        let rmse = (squared / (reference.len() * STAGES) as f64).sqrt();
        eprintln!("MOS1 chain idle exact calls {idle_fast}/{idle_exact}, worst edge {max_edge_error:e} s, RMSE {rmse:e} V");
        assert_eq!((idle_fast, idle_exact), (17_196, 196_112));
        assert!((2.26e-20..2.29e-20).contains(&max_edge_error));
        assert!((1.64e-9..1.65e-9).contains(&rmse));
        assert_eq!(
            live.stats.iter().map(|s| s.skipped_evals).sum::<u64>(),
            177_840
        );
        assert_eq!(
            live.stats.iter().map(|s| s.exact_evals).sum::<u64>(),
            51_282
        );
        assert_eq!(
            live.stats.iter().map(|s| s.wakeups_by_voltage).sum::<u64>(),
            56
        );
        for id in 0..2 * STAGES {
            assert!(live.stats(id).skipped_evals >= 5533);
            assert!(live.stats(id).wakeups_by_drift >= 4);
            assert!(audit.stats(id).wakeups_by_voltage > 0);
            assert!(audit.stats(id).eligible_fraction() > 0.77);
            assert!(audit.stats(id).max_actual_residual < 8.5e-11);
            assert_eq!(audit.stats(id).false_sleeps, 0);
        }
    }
}
