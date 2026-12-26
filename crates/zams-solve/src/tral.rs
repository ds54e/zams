//! Trust-region affine models for stateless, time-independent native devices.

#[path = "tral_checkpoint.rs"]
mod checkpoint;

use crate::{Node, GROUND};
use std::cell::Cell;
use std::sync::Arc;

/// Transient-only device latency. The radius bounds each local branch-voltage
/// change and each ground-referenced or flow unknown independently. Age is measured in accepted integration steps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TralConfig {
    /// Maximum radius. Reduced Newton may tighten it for charge curvature.
    pub rho_v: f64,
    pub max_latent_steps: u32,
    pub enable_incremental_scatter: bool,
    /// Use native residuals and check the charge defect before accepting a latent stage.
    pub certify: bool,
}

impl Default for TralConfig {
    fn default() -> Self {
        Self {
            rho_v: 1e-3,
            max_latent_steps: 64,
            enable_incremental_scatter: true,
            certify: false,
        }
    }
}

impl TralConfig {
    // The affine remainder is quadratic in the local displacement. Use
    // the same square-root budget scaling as calibrated_radius. Leave the
    // 1e-4 reference, looser presets and explicit smaller bounds intact.
    pub(crate) fn full_radius(self, reltol: f64) -> f64 {
        self.rho_v * (reltol / 1e-4).min(1.).sqrt()
    }
}

// Presets are expanded before entering the solver. Only mx requests this
// radius with reduced Newton. Leave the default TRAL calibration unchanged.
pub(crate) const MX_RADIUS: f64 = 2.5e-4;

thread_local! {
    // The controller passes only the defect delta to accepted(). The
    // transient driver owns the circuit and runs acceptance on this thread.
    static MX_DEVICES: Cell<Option<usize>> = const { Cell::new(None) };
}

fn with_device_count<T>(count: usize, run: impl FnOnce() -> T) -> T {
    struct Restore(Option<usize>);
    impl Drop for Restore {
        fn drop(&mut self) {
            MX_DEVICES.set(self.0);
        }
    }
    let _restore = Restore(MX_DEVICES.replace(Some(count)));
    run()
}

impl crate::Simulator {
    /// Scale the mx defect governor by the assembled native device count.
    /// Scope the count to this run, including any retries and checkpoint
    /// restores. The countdown itself stays in the checkpointed controller.
    pub fn with_mx_defect_governor<T>(&mut self, run: impl FnOnce(&mut Self) -> T) -> T {
        if self.config.reduced_newton && self.config.tral.is_some_and(|t| t.rho_v == MX_RADIUS) {
            let count = self.tral_arena_stats().len();
            with_device_count(count, || run(self))
        } else {
            run(self)
        }
    }
}

/// The pause countdown occupies a disjoint range from the seven two-bit
/// history samples used by legacy, unscoped solver callers. Keep the same
/// encoding so the controller can read existing checkpoints.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct DefectGovernor(pub(crate) usize);

impl DefectGovernor {
    const PAUSE: usize = 8;
    const WINDOW: usize = 8;
    const PAUSED: usize = 1 << (2 * (Self::WINDOW - 1));
    const LEGACY_PROBE_INTERVAL: usize = 256;
    pub(crate) const MAX_STATE: usize = Self::PAUSED + Self::LEGACY_PROBE_INTERVAL - 2;

    pub(crate) fn paused(self) -> bool {
        self.0 >= Self::PAUSED
    }

    // The last exact step must capture fresh anchors for the probe.
    pub(crate) fn seed_probe(self) -> bool {
        self.0 == Self::PAUSED
    }

    pub(crate) fn accepted(self, wakes: u64) -> Self {
        if self.seed_probe() {
            return Self::default();
        }
        let devices = MX_DEVICES.get();
        let pause = Self::PAUSED + Self::PAUSE - 1;
        if self.paused() {
            // Bound the remaining pause on older checkpoints too.
            let remaining = if devices.is_some() {
                self.0.min(pause)
            } else {
                self.0
            };
            return Self(remaining - 1);
        }
        if let Some(count) = devices {
            return if count != 0 && wakes >= count.div_ceil(8) as u64 {
                Self(pause)
            } else {
                Self::default()
            };
        }
        // Preserve the original rolling window for unscoped solver clients.
        let mut history = self.0;
        if wakes >= (Self::WINDOW / 2) as u64 {
            return Self::pause();
        }
        let mut total = wakes as usize;
        while history != 0 {
            total += history & 3;
            history >>= 2;
        }
        if total >= Self::WINDOW / 2 {
            Self::pause()
        } else {
            Self(((self.0 << 2) | wakes as usize) & (Self::PAUSED - 1))
        }
    }

    fn pause() -> Self {
        // Probe on the 256th acceptance following the threshold.
        Self(Self::MAX_STATE)
    }
}

/// Actual work, including rejected trials, speculative passes and LTE repairs.
/// Whole-circuit cache hits issue no per-device requests.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TralStats {
    pub total_device_evals: u64,
    pub active_evals: u64,
    pub latent_hits: u64,
    pub wake_events: u64,
    /// Native residual requests for latent devices, included in active_evals.
    pub certify_evals: u64,
    /// Failed stage checks that woke at least one device.
    pub defect_wakes: u64,
}

/// Work attributed to one OSDI instance, including rejected and speculative trials.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TralArenaStats {
    /// Native evaluations, including time probes and charge history repairs.
    pub active_evals: u64,
    /// Requests served by the instance's affine anchor.
    pub latent_hits: u64,
}

/// Projection direction for a floating electrical network within one descriptor.
// The release benchmark drives these two opaque types with in-memory stamps
// so it can exercise the solver kernels without loading foreign models.
#[doc(hidden)]
#[derive(Debug)]
pub struct Gauge {
    potential: Vec<bool>,
    reference: usize,
}

impl Gauge {
    pub fn new(slots: &[usize], names: &[String]) -> Option<Arc<Self>> {
        let &first = slots.first()?;
        let mut potential = vec![false; names.len()];
        for &slot in slots {
            *potential.get_mut(slot)? = true;
        }
        let reference = slots
            .iter()
            .copied()
            .find(|&i| {
                ["s", "source", "bulk", "b"]
                    .iter()
                    .any(|name| names[i].eq_ignore_ascii_case(name))
            })
            .unwrap_or(first);
        Some(Arc::new(Self {
            potential,
            reference,
        }))
    }

    // The incremental Newton stamp uses the original sparse Jacobians. Both
    // must annihilate this translation at the actual anchor bias.
    fn is_null_direction(&self, terms: &[Term]) -> bool {
        // Most devices fit in 512 bytes of scratch. Keep the same descriptor
        // order and row test for models with more internal nodes.
        let n = self.potential.len();
        let mut large;
        let sums = if n <= 16 {
            &mut [[0.; 4]; 16][..n]
        } else {
            large = vec![[0.; 4]; n];
            &mut large[..]
        };
        for t in terms.iter().filter(|t| self.potential[t.col]) {
            let row = &mut sums[t.row];
            row[0] += t.jr;
            row[1] += t.jr.abs();
            row[2] += t.jq;
            row[3] += t.jq.abs();
        }
        sums.iter().all(|&[r, r_norm, q, q_norm]| {
            r.abs() <= 128. * f64::EPSILON * r_norm && q.abs() <= 128. * f64::EPSILON * q_norm
        })
    }
}

/// An anchor is immutable once a trial accepts it. Checkpoints share the
/// linearizations of devices which stayed dormant.
#[doc(hidden)]
#[derive(Debug)]
pub struct Anchor {
    pub(crate) step: u64,
    pub(crate) gmin: f64,
    pub(crate) bound: Option<f64>,
    gauge: Option<Arc<Gauge>>,
    pub(crate) rows: Vec<[f64; 3]>, // local voltage, resistive and reactive residual
    pub(crate) terms: Vec<Term>,
    intercept: Vec<[f64; 2]>,
}

#[derive(Debug)]
pub(crate) struct Term {
    row: usize,
    col: usize,
    pub(crate) jr: f64,
    pub(crate) jq: f64,
    pub(crate) static_slot: usize,
    pub(crate) charge_slot: Option<usize>,
}

impl Anchor {
    // Both signs of zero are absent. Test the magnitude bits together so
    // capture and stamp comparison also agree on subnormals and NaNs.
    fn nonzero(jr: f64, jq: f64) -> bool {
        (jr.to_bits() | jq.to_bits()) << 1 != 0
    }

    pub fn matches_stamp(
        &self,
        static_slots: &[(usize, usize)],
        out: &zams_osdi::InstanceEvalOutput<'_>,
    ) -> bool {
        !out.limited
            && self.bound == out.bound_step
            && self.rows.len() == out.f.len()
            && self.rows.len() == out.q.len()
            && self.rows.iter().zip(out.f).zip(out.q)
                .all(|((row, &f), &q)| row[1].to_bits() == f.to_bits() && row[2].to_bits() == q.to_bits())
            // Capture omits zero terms. Compare in descriptor order so a
            // previously zero coefficient becoming nonzero also wakes us.
            && self.terms.iter().map(|t| (t.static_slot, t.jr.to_bits(), t.jq.to_bits())).eq(
                static_slots.iter().filter_map(|&(k, slot)| {
                    let (g, c) = (out.jr[k], out.jq[k]);
                    Self::nonzero(g, c).then_some((slot, g.to_bits(), c.to_bits()))
                })
            )
    }

    // For a quadratic law through zero, J*v - f is exactly its
    // quadratic component. Use that as a curvature estimate, scaling
    // current and charge independently. This is a wake heuristic only.
    // Recompute from immutable checkpoint data so a retry cannot train it.
    pub fn calibrated_radius(&self, ceiling: f64, tolerances: [f64; 3], k: f64) -> f64 {
        let [reltol, abstol, vntol] = tolerances;
        let mut scale = 0.0_f64;
        let mut magnitude = [0.0_f64; 2];
        let mut offset = [0.0_f64; 2];
        let mut stage_ratio = 1.0_f64;
        // All running peaks start at +0, so an unordered comparison retains
        // the prior peak exactly as max(abs(value)) does.
        let peak = |old: f64, v: f64| if v.abs() > old { v.abs() } else { old };
        let reference = self
            .gauge
            .as_ref()
            .map_or(0., |g| self.rows[g.reference][0]);
        for (i, (&[mut v, f, q], intercept)) in self.rows.iter().zip(&self.intercept).enumerate() {
            if self.gauge.as_ref().is_some_and(|g| g.potential[i]) {
                v -= reference;
            }
            scale = peak(scale, v);
            if ceiling == MX_RADIUS {
                // Form the signed stage defect on each row before reducing.
                // A large current elsewhere must not hide a weak KCL row.
                let defect = (intercept[0] + k * intercept[1]).abs();
                let budget = abstol + reltol * f.abs();
                if defect > budget {
                    stage_ratio = stage_ratio.min(budget / defect);
                }
            }
            for (j, value) in [f, q].into_iter().enumerate() {
                magnitude[j] = peak(magnitude[j], value);
                offset[j] = peak(offset[j], intercept[j]);
            }
        }
        // Below one trust radius the anchor cannot resolve curvature
        // over the requested excursion. Keep the configured small-signal
        // region and its normal endpoint checks.
        if scale <= ceiling {
            return ceiling;
        }
        let mut radius = ceiling;
        for (value, intercept) in magnitude.into_iter().zip(offset) {
            if intercept > reltol * value {
                let estimate = scale * (reltol * value / intercept).sqrt();
                radius = radius.min(estimate.max(vntol));
            }
        }
        // Preserve the static calibration. In a transient, the curvature
        // defect in Q contributes |k| * |dQ| to KCL. Compare that estimate
        // with the current budget, excluding any common DC charge in history.
        radius = radius.max(0.5 * ceiling);
        if stage_ratio < 1. {
            radius = radius.min((scale * stage_ratio.sqrt()).max(vntol));
        }
        let dynamic = k.abs() * offset[1];
        let budget = abstol + reltol * magnitude[0];
        if dynamic > budget {
            let estimate = scale * (budget / dynamic).sqrt();
            radius = radius.min(estimate.max(vntol));
        }
        radius
    }

    pub fn in_region(
        &self,
        x: &[f64],
        rows: &[usize],
        is_flow: &[bool],
        delta: &mut [f64],
        store_delta: bool,
        radius: f64,
    ) -> bool {
        let common = self
            .gauge
            .as_ref()
            .map_or(0., |g| x[rows[g.reference]] - self.rows[g.reference][0]);
        // The largest change between any pair of potentials is their span.
        // A flow unknown has its own radius and does not enter that voltage span.
        let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
        for (i, &row) in rows.iter().enumerate() {
            let mut dv = x[row] - self.rows[i][0];
            if self.gauge.as_ref().is_some_and(|g| g.potential[i]) {
                dv -= common;
            }
            if !dv.is_finite() || dv.abs() > radius {
                return false;
            }
            if !is_flow[i] {
                if dv < lo {
                    lo = dv;
                }
                if dv > hi {
                    hi = dv;
                }
            }
            if store_delta {
                delta[i] = dv;
            }
        }
        hi - lo <= radius
    }

    pub fn affine(&self, delta: &[f64], values: &mut Vec<[f64; 2]>) {
        values.clear();
        values.extend(self.rows.iter().map(|&[_, f, q]| [f, q]));
        if delta.iter().any(|&dv| dv != 0.) {
            for term in &self.terms {
                let dv = delta[term.col];
                let row = &mut values[term.row];
                row[0] += term.jr * dv;
                row[1] += term.jq * dv;
            }
        }
    }

    pub fn capture(
        local: &[f64],
        gauge: Option<&Arc<Gauge>>,
        static_slots: &[(usize, usize)],
        charge_slots: &[(usize, usize)],
        out: &zams_osdi::InstanceEvalOutput<'_>,
        step: u64,
        gmin: f64,
    ) -> Self {
        let rows = local
            .iter()
            .zip(out.f)
            .zip(out.q)
            .map(|((&v, &f), &q)| [v, f, q])
            .collect();
        let mut charges = charge_slots;
        let mut terms = Vec::with_capacity(static_slots.len());
        let mut intercept: Vec<_> = out.f.iter().zip(out.q).map(|(&f, &q)| [-f, -q]).collect();
        for &(k, static_slot) in static_slots {
            let charge_slot = match charges {
                [(j, slot), tail @ ..] if *j == k => {
                    charges = tail;
                    Some(*slot)
                }
                _ => None,
            };
            let (jr, jq) = (out.jr[k], out.jq[k]);
            if Self::nonzero(jr, jq) {
                let (row, col) = out.scatter.jacobian[k];
                let offset = &mut intercept[row as usize];
                let v = local[col as usize];
                offset[0] += jr * v;
                if charge_slot.is_some() {
                    offset[1] += jq * v;
                }
                terms.push(Term {
                    row: row as usize,
                    col: col as usize,
                    jr,
                    jq,
                    static_slot,
                    charge_slot,
                });
            }
        }
        Self {
            step,
            gmin,
            bound: out.bound_step,
            gauge: gauge.filter(|g| g.is_null_direction(&terms)).cloned(),
            rows,
            terms,
            intercept,
        }
    }
}

/// Contribution of the current latent set to the Newton matrix and RHS.
#[derive(Default)]
pub(crate) struct Baseline {
    pub(crate) valid: bool,
    pub(crate) jr: Vec<f64>,
    pub(crate) jq: Vec<f64>,
    pub(crate) rhs_r: Vec<f64>,
    pub(crate) rhs_q: Vec<f64>,
}

impl Baseline {
    pub(crate) fn clear(&mut self, resist_slots: usize, charge_slots: usize, nodes: usize) {
        for (values, len) in [
            (&mut self.jr, resist_slots),
            (&mut self.jq, charge_slots),
            (&mut self.rhs_r, nodes),
            (&mut self.rhs_q, nodes),
        ] {
            values.clear();
            values.resize(len, 0.);
        }
    }

    pub(crate) fn add(&mut self, anchor: &Anchor, rows: &[usize], charge_rows: &[Node]) {
        for ((&r, &qr), offset) in rows.iter().zip(charge_rows).zip(&anchor.intercept) {
            self.rhs_r[r] += offset[0];
            if qr != GROUND {
                self.rhs_q[qr.0] += offset[1];
            }
        }
        for term in &anchor.terms {
            self.jr[term.static_slot] += term.jr;
            if let Some(slot) = term.charge_slot {
                self.jq[slot] += term.jq;
            }
        }
    }
}

#[derive(Debug, Clone)]
pub(crate) struct TralImage {
    pub(crate) step: u64,
    pub(crate) anchors: Arc<[Option<Arc<Anchor>>]>,
    // Last accepted step to keep each woken instance active. The trial
    // copies this array only on a defect, so rejection cannot age a wake.
    pub(crate) cooldown_until: Option<Arc<[u64]>>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tral_analytic_transient_matches_across_worker_counts() -> crate::Result<()> {
        use crate::{AnalyticWaveform, CircuitBuilder, Config, Simulator, Source};
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let h = 2f64.powi(-30);
        let stop = 64. * h;
        let input = b.node("input");
        let drive = Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0.1, 0.003, 1. / stop, 4. * h, 0., 30.],
            h,
            stop,
        )?);
        b.voltage(input, GROUND, drive.clone());
        for _ in 0..256 {
            b.add_osdi_instance("resistor", &[], &[], &[], &[input, GROUND], 25.)?;
        }
        let c = b.build()?;
        let run = |osdi_workers| -> crate::Result<_> {
            let config = Config {
                osdi_workers,
                tral: Some(TralConfig::default()),
                adaptive: false,
                initial_step: h,
                max_step: h,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < stop {
                let (s, _) = sim.step(stop)?;
                assert!((s.last[input.0] - drive.value(s.end)).abs() < 1e-11);
                trace.extend([s.middle.to_bits(), s.end.to_bits()]);
                trace.extend(s.stage.iter().chain(s.last.iter()).map(|v| v.to_bits()));
            }
            let stats = sim.tral_stats();
            assert!(stats.latent_hits > 0 && stats.wake_events > 0);
            Ok((trace, stats, sim.tral_arena_stats()))
        };
        let one = run(1)?;
        for workers in [4, 8] {
            assert_eq!(one, run(workers)?);
        }
        Ok(())
    }

    #[test]
    fn mx_stage_radius_combines_signed_defects_on_the_same_row() {
        let anchor = Anchor {
            step: 1,
            gmin: 0.,
            bound: None,
            gauge: None,
            rows: vec![[1., 0., 0.], [0., 1., 0.]],
            terms: vec![],
            intercept: vec![[1., 0.5], [0., 0.]],
        };
        let tolerances = [1e-4, 1e-10, 1e-6];
        let radius = |k| anchor.calibrated_radius(MX_RADIUS, tolerances, k);
        assert_eq!(radius(0.), 1e-5);
        assert_eq!(radius(2.), (1e-10_f64 / 2.).sqrt());
        // Cancellation may relax the stage check only within the existing
        // separate static and charge bounds.
        assert_eq!(radius(-2.), 0.5 * MX_RADIUS);
        assert_eq!(radius(2e4), tolerances[2]);
        assert_eq!(anchor.calibrated_radius(1e-3, tolerances, 2.), 0.5e-3);
    }

    #[test]
    fn mx_governor_counts_assembled_native_devices() -> crate::Result<()> {
        let mut builder = crate::CircuitBuilder::with_mock_resistor()?;
        let p = builder.node("p");
        for _ in 0..40 {
            builder.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 25.)?;
        }
        let config = crate::Config {
            reduced_newton: true,
            tral: Some(TralConfig {
                rho_v: MX_RADIUS,
                ..Default::default()
            }),
            ..Default::default()
        };
        let mut sim = crate::Simulator::new(builder.build()?, config, vec![], true)?;
        sim.with_mx_defect_governor(|_| {
            let active = DefectGovernor::default();
            assert!(!active.accepted(4).paused());
            assert!(active.accepted(5).paused());
        });
        assert_eq!(MX_DEVICES.get(), None);
        Ok(())
    }

    #[test]
    fn mx_fractional_defects_pause_for_eight_acceptances() {
        let active = DefectGovernor::default();
        with_device_count(1024, || {
            assert_eq!(active.accepted(4), active);
            assert_eq!(active.accepted(127), active);
            let mut paused = active.accepted(128);
            for left in (1..=8).rev() {
                assert!(paused.paused());
                assert_eq!(paused.seed_probe(), left == 1);
                paused = paused.accepted(0);
            }
            assert_eq!(paused, active);
            with_device_count(9, || {
                assert_eq!(active.accepted(1), active);
                assert!(active.accepted(2).paused());
            });
            assert_eq!(active.accepted(2), active);
        });
        with_device_count(0, || assert_eq!(active.accepted(0), active));
        with_device_count(1, || assert!(active.accepted(1).paused()));
    }

    #[test]
    fn mx_defect_window_counts_multiple_wakes_and_expires_old_samples() {
        let mut g = DefectGovernor::default();
        for wakes in [2, 0, 0, 1, 0, 0, 0, 0, 2, 0, 0] {
            g = g.accepted(wakes);
            assert!(!g.paused());
        }
        // Only the two recent wakes remain in the eight-step window.
        g = g.accepted(2);
        for i in 1..256 {
            assert!(g.paused());
            assert_eq!(g.seed_probe(), i == 255);
            g = g.accepted(0);
        }
        assert_eq!(g, DefectGovernor::default());
        for _ in 0..1024 {
            g = g.accepted(0);
        }
        assert!(!g.paused());
        assert!(g.accepted(u64::MAX).paused());
    }

    #[test]
    fn projected_voltage_span_and_flow_have_independent_limits() {
        let anchor = Anchor {
            step: 1,
            gmin: 0.,
            bound: None,
            gauge: Gauge::new(&[0, 1, 2], &["s", "d", "g", "flow"].map(String::from)),
            rows: vec![[0.; 3]; 4],
            terms: vec![],
            intercept: vec![],
        };
        let mut delta = [0.; 4];
        let mut inside = |x: [f64; 4]| {
            anchor.in_region(
                &x,
                &[0, 1, 2, 3],
                &[false, false, false, true],
                &mut delta,
                true,
                1.,
            )
        };
        // All three voltages moved together by 4 V. At exactly the radius
        // the device may stay latent, even with an opposite-signed flow.
        assert!(!inside([4., 3.25, 4.75, 0.]));
        assert!(!inside([4., 4., 4., 1.01]));
        assert!(inside([4., 4.5, 5., -1.]));
        assert_eq!(delta, [0., 0.5, 1., -1.]);
    }
}
