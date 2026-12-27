//! Solver-owned, split F/Q tangents for the reduced transient path.
//! Only a clean native Jacobian can create an anchor. Neither a residual
//! nor an affine prediction can move it. Slots keep descriptor order even
//! when the native batch has holes.
use super::*;
use crate::dormancy::close_transfer;
use zams_osdi::InstanceEvalOutput;

const MAX_ROWS: usize = 9;
type Rows = [f64; MAX_ROWS];
const ZERO: Rows = [0.; MAX_ROWS];

// All iterates since capture lie inside the same half-radius ball. This
// bounds consecutive motion as well as cumulative motion on a slow ramp.
const RADIUS: f64 = 125e-6;

pub(super) struct Bank {
    pub(super) lanes: Vec<Lane>,
}

impl Bank {
    pub(super) fn new(core: &Core, devices: &[OsdiArena]) -> Option<Self> {
        let lanes: Vec<_> = devices
            .iter()
            .enumerate()
            .map(|(i, a)| {
                let recipe = &core.recipes[i].0;
                let map = a.scatter();
                let report = a.purity_report();
                let psp = recipe.library.is_pinned_psp103(&recipe.model);
                let bsim = recipe.model.eq_ignore_ascii_case("bsim4_ecl")
                    && core.layouts[i].layout.non_electrical_slots.is_empty()
                    && a.stateless_instance();
                let eligible = (bsim
                    || (psp && a.num_states() == 0 && report.purity == Purity::Pure))
                    && recipe.terminals.len() == 4
                    && (1..=MAX_ROWS).contains(&a.active_nodes())
                    && !map.has_thermal
                    && !a.has_accept()
                    && !a.has_events()
                    && report.periodic_memoryless()
                    && report.time_independent
                    && report.repeatable
                    && report.limiter_replays
                    && report.charge_conserved
                    && !a.stamp_may_depend_on_time();
                // The solver discards grounded rows. Their combined current
                // and charge are the return path, never a live bulk contact.
                let reference = if eligible && !map.node_mapping[..4].contains(&abi::GROUND) {
                    map.node_mapping[3] as usize
                } else {
                    a.active_nodes()
                };
                let mut lane = Lane::new(eligible, reference);
                if eligible && psp {
                    // NOI and the auxiliary branch equation are absolute.
                    // Test their motion but do not sum them into bulk KCL.
                    lane.electrical = 0;
                    for (name, &row) in a.node_names().iter().zip(&map.node_mapping) {
                        if row != abi::GROUND && PSP103_FLOATING_NODES.contains(&name.as_str()) {
                            lane.electrical |= 1 << row;
                        }
                    }
                }
                lane
            })
            .collect();
        lanes.iter().any(|d| d.eligible).then_some(Self { lanes })
    }

    pub(super) fn reset(&mut self) {
        for lane in &mut self.lanes {
            lane.quiet = false;
            lane.valid = false;
            lane.asleep = false;
        }
    }

    fn accept(&mut self, core: &Core, before: &[f64], after: &[f64], charge: &[f64]) {
        let mut tail = charge;
        for (lane, layout) in self.lanes.iter_mut().zip(core.layouts.iter()) {
            let (q, rest) = tail.split_at(layout.rows.len());
            tail = rest;
            if lane.eligible {
                lane.accepted[..q.len()].copy_from_slice(q);
                lane.quiet = true;
                for (i, &row) in layout.rows.iter().enumerate() {
                    let x = after[row];
                    lane.bias[i] = x;
                    lane.quiet &= (x - before[row]).abs() <= 2. * RADIUS;
                    lane.valid &= (x - lane.x0[i]).abs() <= RADIUS;
                }
                lane.valid &= lane.quiet;
                lane.asleep &= lane.valid;
            }
        }
    }
}

impl Circuit {
    pub(crate) fn accept_dormancy(&self, before: &[f64], after: &[f64], storage: Option<&[f64]>) {
        if self.adapter_mode != zams_api::AdapterMode::Vx {
            return;
        }
        let mut w = self.workspace.lock().unwrap();
        if let Some(native) = w.native.as_mut().map(|n| &mut n.inner) {
            if let Some(bank) = &mut native.vx {
                let local = storage
                    .and_then(|q| q.get(after.len()..))
                    .filter(|q| q.len() == native.local_charge.len())
                    .unwrap_or(&native.local_charge);
                bank.accept(&self.core, before, after, local);
            }
        }
    }
}

impl Native {
    // Keep only the voltage/charge history on a cut. Any subsequent
    // anchor must be rebuilt by a native call at the retry bias.
    pub(in crate::circuit) fn reject_dormancy(&mut self) {
        if let Some(bank) = &mut self.vx {
            for lane in &mut bank.lanes {
                lane.valid = false;
                lane.asleep = false;
            }
        }
    }

    // A failed contraction or changed solver image cannot authorize another
    // speculative solve before the next accepted step.
    pub(in crate::circuit) fn wake_dormant(&mut self) {
        if let Some(bank) = &mut self.vx {
            self.tral_stats.wake_events += bank.lanes.iter().filter(|l| l.asleep).count() as u64;
            bank.reset();
        }
    }
}

struct Term {
    row: u8,
    col: u8,
    g: f64,
    c: f64,
}

pub(super) struct Lane {
    eligible: bool,
    quiet: bool,
    valid: bool,
    asleep: bool,
    reference: usize,
    electrical: u16,
    gmin: u64,
    // A generation names one captured tangent, even across scratch swaps.
    pub(super) epoch: u64,
    pub(super) hits: u64,
    bias: Rows,
    x0: Rows,
    f0: Rows,
    q0: Rows,
    accepted: Rows,
    f: Rows,
    q: Rows,
    terms: Vec<Term>,
    jac: Vec<f64>,
}

impl Lane {
    fn new(eligible: bool, reference: usize) -> Self {
        Self {
            eligible,
            reference,
            electrical: u16::MAX,
            quiet: false,
            valid: false,
            asleep: false,
            gmin: 0,
            epoch: 0,
            hits: 0,
            bias: ZERO,
            x0: ZERO,
            f0: ZERO,
            q0: ZERO,
            accepted: ZERO,
            f: ZERO,
            q: ZERO,
            terms: Vec::new(),
            jac: Vec::new(),
        }
    }

    fn close(&mut self, n: usize) {
        close_transfer(
            &mut self.f[..n],
            &mut self.q[..n],
            &self.accepted[..n],
            self.reference,
            self.electrical,
        );
    }

    pub(super) fn predict(
        &mut self,
        rows: impl ExactSizeIterator<Item = usize>,
        request: &DeviceEvaluation<'_>,
    ) -> bool {
        if !self.valid || self.gmin != request.gmin.to_bits() {
            return false;
        }
        let mut dx = ZERO;
        let n = rows.len();
        let mut moved = false;
        for (i, row) in rows.enumerate() {
            dx[i] = request.x[row] - self.x0[i];
            moved |= dx[i] != 0.;
            if dx[i].abs() > RADIUS || !dx[i].is_finite() {
                return false;
            }
        }
        self.f = self.f0;
        self.q = self.q0;
        if moved {
            for term in &self.terms {
                let v = dx[term.col as usize];
                self.f[term.row as usize] += term.g * v;
                self.q[term.row as usize] += term.c * v;
            }
        }
        self.close(n);
        self.hits += 1;
        self.asleep = true;
        true
    }

    pub(super) fn output<'a>(&'a self, arena: &'a OsdiArena) -> InstanceEvalOutput<'a> {
        let n = arena.active_nodes();
        let (jr, jq) = self.jac.split_at(self.jac.len() / 2);
        InstanceEvalOutput {
            scatter: arena.scatter(),
            f: &self.f[..n],
            q: &self.q[..n],
            jr,
            jq,
            lim_rhs_resist: &ZERO[..n],
            lim_rhs_react: &ZERO[..n],
            limited: false,
            bound_step: None,
        }
    }

    pub(super) fn miss<'a>(
        &'a mut self,
        rows: impl Iterator<Item = usize>,
        request: &DeviceEvaluation<'_>,
        out: InstanceEvalOutput<'a>,
    ) -> (InstanceEvalOutput<'a>, bool) {
        let woke = std::mem::take(&mut self.asleep);
        self.valid = false;
        if woke {
            self.quiet = false;
        }
        if !self.eligible {
            return (out, false);
        }
        let clean = !out.limited
            && out.bound_step.is_none()
            && !out
                .lim_rhs_resist
                .iter()
                .chain(out.lim_rhs_react)
                .any(|&v| v != 0.);
        if !clean {
            self.quiet = false;
        }
        let n = out.f.len();
        if self.reference == n && !(self.quiet && request.need_jacobian) {
            // With a grounded return the live rows are already independent.
            return (out, woke);
        }
        self.f[..n].copy_from_slice(out.f);
        self.q[..n].copy_from_slice(out.q);
        self.close(n);
        if self.quiet && request.need_jacobian {
            self.gmin = request.gmin.to_bits();
            // An extrapolated first iterate may be far from a quiet
            // accepted history. Never use that excursion as a sleep anchor.
            for (i, row) in rows.enumerate() {
                self.x0[i] = request.x[row];
                self.quiet &= (self.x0[i] - self.bias[i]).abs() <= RADIUS;
            }
        }
        if self.quiet && request.need_jacobian {
            self.f0 = self.f;
            self.q0 = self.q;
            self.jac.clear();
            self.jac.extend_from_slice(out.jr);
            self.jac.extend_from_slice(out.jq);
            self.terms.clear();
            for k in out.scatter.active_jacobian_indices() {
                let (r, c) = out.scatter.jacobian[k];
                let (g, c_q) = (out.jr[k], out.jq[k]);
                if g != 0. || c_q != 0. {
                    self.terms.push(Term {
                        row: r as u8,
                        col: c as u8,
                        g,
                        c: c_q,
                    });
                }
            }
            self.valid = true;
        }
        (
            InstanceEvalOutput {
                f: &self.f[..n],
                q: &self.q[..n],
                ..out
            },
            woke,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn request(x: &[f64]) -> DeviceEvaluation<'_> {
        DeviceEvaluation {
            x,
            trial: None,
            latent: false,
            t: 1e-9,
            flags: abi::ANALYSIS_TRAN,
            gmin: 1e-12,
            mode: EvalMode {
                limit: true,
                ..EvalMode::SAMPLE
            },
            need_jacobian: true,
            tangent_source: TangentSource::Newton,
            affine_stamp: false,
            combined: None,
        }
    }

    #[test]
    fn vx_dormancy_internal_motion_and_wake_conserve_all_nine_rows() {
        let mut lane = Lane::new(true, 3);
        lane.quiet = true;
        let mut map = zams_osdi::ScatterMap::default();
        map.jacobian = vec![(0, 8), (2, 8), (7, 8), (3, 8)];
        let unit = 2f64.powi(-50);
        let c = [unit, 2. * unit, -4. * unit, unit];
        let f = [1., -2., 4., -13., 5., -6., 7., -8., 12.];
        let q = f.map(|v| v * unit);
        let stamp = |q| InstanceEvalOutput {
            scatter: &map,
            f: &f,
            q,
            jr: &[1., 2., -4., 1.],
            jq: &c,
            lim_rhs_resist: &ZERO,
            lim_rhs_react: &ZERO,
            limited: false,
            bound_step: None,
        };
        let mut x = [0.5; 9];
        lane.bias = x;
        lane.miss(0..9, &request(&x), stamp(&q));
        lane.accepted = lane.q;
        for i in 1..=16 {
            x[8] = 0.5 + f64::from(i) * 2f64.powi(-20);
            assert!(lane.predict(0..9, &request(&x)));
            assert_eq!(lane.q[0], q[0] + unit * (x[8] - 0.5));
            assert_eq!(lane.f.iter().sum::<f64>(), 0.);
            assert_eq!(lane.q.iter().sum::<f64>(), 0.);
            assert_eq!(
                lane.q
                    .iter()
                    .zip(lane.accepted)
                    .map(|(a, b)| a - b)
                    .sum::<f64>(),
                0.
            );
            lane.accepted = lane.q;
        }
        // Only a private node moves. A new physical sample supplies the
        // wake-up transfer, including its nonlinear departure from C0 dx.
        x[8] += 0.05;
        assert!(!lane.predict(0..9, &request(&x)));
        let mut fresh = q;
        fresh[0] += 3. * unit;
        fresh[3] -= 3. * unit;
        fresh[3] = fresh[3].next_up();
        let old = lane.accepted;
        let (out, woke) = lane.miss(0..9, &request(&x), stamp(&fresh));
        assert!(woke);
        assert_eq!(out.q.iter().sum::<f64>(), 0.);
        assert_eq!(out.q.iter().zip(old).map(|(a, b)| a - b).sum::<f64>(), 0.);
        assert!(!lane.predict(0..9, &request(&x)));
    }

    #[test]
    fn vx_dormancy_guard_includes_drift_gmin_and_nonfinite_bias() {
        let mut lane = Lane::new(true, 4);
        lane.valid = true;
        lane.gmin = 1e-12f64.to_bits();
        assert!(lane.predict(0..4, &request(&[RADIUS; 4])));
        assert!(!lane.predict(0..4, &request(&[RADIUS.next_up(); 4])));
        assert!(!lane.predict(0..4, &request(&[f64::NAN; 4])));
        let mut req = request(&[0.; 4]);
        req.gmin = 1e-9;
        assert!(!lane.predict(0..4, &req));
        let mut bank = Bank { lanes: vec![lane] };
        bank.reset();
        assert!(!bank.lanes[0].predict(0..4, &request(&[0.; 4])));
    }
}
