//! Trust-region affine models for stateless, time-independent native devices.

#[path = "tral_checkpoint.rs"]
mod checkpoint;

use crate::{Node, GROUND};
use std::sync::Arc;

/// Transient-only device latency. The radius bounds each local branch-voltage
/// change and each ground-referenced or flow unknown independently. Age is measured in accepted integration steps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TralConfig {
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
#[derive(Debug)]
pub(crate) struct Gauge {
    potential: Vec<bool>,
    reference: usize,
}

impl Gauge {
    pub(crate) fn new(slots: &[usize], names: &[String]) -> Option<Arc<Self>> {
        let &first = slots.first()?;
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
            potential: (0..names.len()).map(|i| slots.contains(&i)).collect(),
            reference,
        }))
    }

    // The incremental Newton stamp uses the original sparse Jacobians. Both
    // must annihilate this translation at the actual anchor bias.
    fn is_null_direction(&self, terms: &[Term]) -> bool {
        let mut sums = vec![[0.; 4]; self.potential.len()];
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
#[derive(Debug)]
pub(crate) struct Anchor {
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
    pub(crate) fn matches_stamp(
        &self,
        static_slots: &[(usize, usize)],
        out: &zams_osdi::InstanceEvalOutput<'_>,
    ) -> bool {
        !out.limited
            && self.bound == out.bound_step
            && self.rows.iter().zip(out.f).zip(out.q)
                .all(|((row, &f), &q)| row[1].to_bits() == f.to_bits() && row[2].to_bits() == q.to_bits())
            // Capture omits zero terms. Compare in descriptor order so a
            // previously zero coefficient becoming nonzero also wakes us.
            && self.terms.iter().map(|t| (t.static_slot, t.jr.to_bits(), t.jq.to_bits())).eq(
                static_slots.iter().filter_map(|&(k, slot)| {
                    let (g, c) = (out.jr[k], out.jq[k]);
                    (g != 0. || c != 0.).then_some((slot, g.to_bits(), c.to_bits()))
                })
            )
    }

    pub(crate) fn in_region(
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
                lo = lo.min(dv);
                hi = hi.max(dv);
            }
            if store_delta {
                delta[i] = dv;
            }
        }
        hi - lo <= radius
    }

    pub(crate) fn affine(&self, delta: &[f64], values: &mut Vec<[f64; 2]>) {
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

    pub(crate) fn capture(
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
        let mut charges = charge_slots.iter().peekable();
        let mut terms = Vec::with_capacity(static_slots.len());
        let mut intercept: Vec<_> = out.f.iter().zip(out.q).map(|(&f, &q)| [-f, -q]).collect();
        for &(k, static_slot) in static_slots {
            let charge_slot = charges.next_if(|&&(j, _)| j == k).map(|&(_, slot)| slot);
            let (row, col) = out.scatter.jacobian[k];
            if out.jr[k] != 0. || out.jq[k] != 0. {
                let offset = &mut intercept[row as usize];
                offset[0] += out.jr[k] * local[col as usize];
                if charge_slot.is_some() {
                    offset[1] += out.jq[k] * local[col as usize];
                }
                terms.push(Term {
                    row: row as usize,
                    col: col as usize,
                    jr: out.jr[k],
                    jq: out.jq[k],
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
            values.resize(len, 0.);
            values.fill(0.);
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
}

#[cfg(test)]
mod tests {
    use super::*;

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
