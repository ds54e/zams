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
    // Epochs are local to a descriptor in this bank. A different workspace
    // can share the arena pool but must not inherit these keys.
    pub(super) owner: Arc<()>,
    // A cold stage retry evaluates all native laws. Keep the last accepted
    // anchors separate from the failed stage until acceptance or rollback.
    pub(super) retry: bool,
}

impl Bank {
    pub(super) fn new(core: &Core, devices: &[OsdiArena]) -> Option<Self> {
        let mut offset = 0;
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
                lane.offset = offset;
                offset += core.layouts[i].rows.len();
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
        lanes.iter().any(|d| d.eligible).then_some(Self {
            lanes,
            owner: Arc::default(),
            retry: false,
        })
    }

    pub(super) fn reset(&mut self) {
        self.retry = false;
        for lane in &mut self.lanes {
            lane.quiet = false;
            lane.valid = false;
            lane.asleep = false;
        }
    }

    pub(super) fn rollback(&mut self) {
        self.retry = false;
        for lane in &mut self.lanes {
            lane.valid &= lane.committed;
            lane.asleep &= lane.valid;
        }
    }

    fn wake_rows<'a>(
        &mut self,
        slots: impl Iterator<Item = &'a InstanceSlots>,
        rows: &[bool],
        private: Option<(&ReducedScratch, f64)>,
        abstol: f64,
    ) -> u64 {
        let mut wakes = 0;
        for (i, (lane, device)) in self.lanes.iter_mut().zip(slots).enumerate() {
            // Each eliminated block belongs to exactly one writer. Its
            // pre-elimination norm covers the rows missing from the Schur RHS.
            if lane.valid
                && (device.touches(rows)
                    || private.is_some_and(|(scratch, old)| {
                        let norm = scratch.outputs[i].private_norm / abstol;
                        !norm.is_finite() || norm >= old
                    }))
            {
                wakes += u64::from(lane.asleep);
                lane.asleep = false;
                lane.valid = false;
                lane.quiet = false;
            }
        }
        wakes
    }

    fn accept(
        &mut self,
        core: &Core,
        before: &[f64],
        after: &[f64],
        charge: &[f64],
        workers: usize,
    ) -> Result<()> {
        self.retry = false;
        let layouts = &core.layouts;
        crate::linear::parallel(&mut self.lanes, workers, JOB, |i, lane| {
            if lane.eligible {
                let layout = &layouts[i];
                let n = layout.rows.len();
                if lane.reference != n {
                    lane.accepted[..n].copy_from_slice(&charge[lane.offset..lane.offset + n]);
                }
                lane.quiet = true;
                for (i, &row) in layout.rows.iter().enumerate() {
                    let x = after[row];
                    lane.bias[i] = x;
                    lane.quiet &= (x - before[row]).abs() <= 2. * RADIUS;
                    lane.valid &= (x - lane.x0[i]).abs() <= RADIUS;
                }
                lane.valid &= lane.quiet;
                lane.asleep &= lane.valid;
                lane.committed = lane.valid;
            }
            Ok(())
        })?;
        Ok(())
    }
}

impl Circuit {
    pub(crate) fn accept_dormancy(
        &self,
        before: &[f64],
        after: &[f64],
        storage: Option<&[f64]>,
    ) -> Result<()> {
        if self.adapter_mode != zams_api::AdapterMode::Vx {
            return Ok(());
        }
        let mut w = self.workspace.lock().unwrap();
        if let Some(native) = w.native.as_mut().map(|n| &mut n.inner) {
            if let Some(bank) = &mut native.vx {
                let local = storage
                    .and_then(|q| q.get(after.len()..))
                    .filter(|q| q.len() == native.local_charge.len())
                    .unwrap_or(&native.local_charge);
                bank.accept(&self.core, before, after, local, native.workers)?;
            }
        }
        Ok(())
    }
}

impl Native {
    // A cut discards speculative captures. An untouched tangent that was
    // valid at acceptance still refers to the same bias and charge history.
    pub(in crate::circuit) fn reject_dormancy(&mut self) {
        if let Some(bank) = &mut self.vx {
            bank.rollback();
        }
    }

    pub(in crate::circuit) fn wake_dormant(&mut self) {
        if let Some(bank) = &mut self.vx {
            self.tral_stats.wake_events += bank.lanes.iter().filter(|l| l.asleep).count() as u64;
            bank.reset();
        }
    }

    pub(in crate::circuit) fn restore_sample_inputs(&self) -> Result<()> {
        self.pool.lock().unwrap().restore(&self.residual_history)
    }

    pub(in crate::circuit) fn has_dormancy(&self) -> bool {
        self.vx.as_ref().is_some_and(|bank| !bank.retry)
    }

    // Ordinary pin motion produces a fresh native stamp in the same pass.
    // Only a failed residual invalidates a VX chord's contraction witness.
    pub(in crate::circuit) fn chord_wakes(&self) -> u64 {
        if self.vx.is_some() && self.trial.is_none() {
            self.tral_stats.defect_wakes
        } else {
            self.tral_stats.wake_events
        }
    }

    pub(in crate::circuit) fn wake_dormant_rows(
        &mut self,
        rows: &[bool],
        private: Option<(&ReducedScratch, f64)>,
    ) -> bool {
        let Some(bank) = &mut self.vx else {
            return false;
        };
        let wakes = bank.wake_rows(
            self.devices.iter().map(|d| d.slots.as_ref()),
            rows,
            private,
            self.tral_tolerances[1],
        );
        if wakes == 0 {
            return false;
        }
        self.tral_stats.wake_events += wakes;
        self.tral_stats.defect_wakes += 1;
        self.generation = None;
        self.endpoint_generation = None;
        true
    }
}

#[derive(Clone, Copy)]
pub(super) enum Stamp {
    Native(u64),
    Predicted(u64),
}

impl Stamp {
    // A residual updates F/Q only. Its local factors still belong to the
    // previous Jacobian, even if the residual retired its anchor.
    pub(super) fn record(self, slot: &mut ReducedOutput) -> bool {
        let same = matches!(self, Self::Predicted(epoch) if epoch != 0 && epoch == slot.vx_epoch);
        slot.vx_epoch = match self {
            Self::Native(epoch) | Self::Predicted(epoch) => epoch,
        };
        same
    }
}

// Emit complete hits without entering the adapter. Pack all remaining
// lanes into one native batch, preserving their descriptor indices, limiter
// snapshots and the adapter's own Jacobian residency bits.
pub(super) fn evaluate<'a, 'r>(
    lanes: &'a mut [Lane],
    batch: &'a mut [OsdiArena],
    request: &DeviceEvaluation<'_>,
    binding: impl Fn(usize) -> &'r [u32],
    mut history: Option<&mut ProbeBatch>,
    mut emit: impl FnMut(usize, InstanceEvalOutput<'a>, u32, Stamp),
) -> Result<(u64, u16)> {
    let mut misses = [const { None }; REDUCED_CHUNK];
    let mut entries = [const { None }; REDUCED_CHUNK];
    let mut mask = 0;
    let mut wakes = 0;
    let rows = |j| binding(j).iter().map(|&r| r as usize);
    let count = lanes.len();
    for (j, (lane, arena)) in lanes.iter_mut().zip(batch).enumerate() {
        if lane.predict(rows(j), request) {
            emit(j, lane.output(arena), 0, Stamp::Predicted(lane.vx_epoch));
        } else {
            if let Some(history) = &mut history {
                history.miss(j, arena);
            }
            entries[j] = Some(lane);
            misses[j] = Some(arena);
            mask |= 1u32 << j;
        }
    }
    let hits = count - mask.count_ones() as usize;
    if mask != 0 {
        OsdiArena::eval_batch_with_bits(
            OsdiArena::packed_lanes(&mut misses, mask),
            request.x,
            &binding,
            request.t,
            request.flags,
            request.gmin,
            request.mapped_stamp(),
            |j, out, bits| {
                let lane = entries[j].take().unwrap();
                // Never rebase a Rust tangent on a native Taylor prediction.
                let (out, woke, epoch) = lane.observe(rows(j), request, out, bits);
                wakes += u16::from(woke);
                emit(j, out, bits, Stamp::Native(epoch));
            },
        )
        .map_err(native_error)?;
    }
    Ok((hits as u64, wakes))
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
    offset: usize,
    electrical: u16,
    gmin: u64,
    // Never rewind on a wake, retry, reset or limiter image restore.
    vx_epoch: u64,
    committed: bool,
    pub(super) hits: u64,
    bias: Rows,
    x0: Rows,
    anchor: [[f64; 2]; MAX_ROWS],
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
            offset: 0,
            electrical: u16::MAX,
            quiet: false,
            valid: false,
            asleep: false,
            gmin: 0,
            vx_epoch: 0,
            committed: false,
            hits: 0,
            bias: ZERO,
            x0: ZERO,
            anchor: [[0.; 2]; MAX_ROWS],
            accepted: ZERO,
            f: ZERO,
            q: ZERO,
            terms: Vec::new(),
            jac: Vec::new(),
        }
    }

    fn close(&mut self, n: usize) {
        if self.reference == n {
            return;
        }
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
        // The two products share the same displacement and descriptor
        // order. Keep the pair together through the entire dot product.
        let mut values = self.anchor;
        if moved {
            for term in &self.terms {
                let v = dx[term.col as usize];
                let row = &mut values[term.row as usize];
                row[0] += term.g * v;
                row[1] += term.c * v;
            }
        }
        for (i, [f, q]) in values.into_iter().enumerate() {
            self.f[i] = f;
            self.q[i] = q;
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
        let (out, woke, _) = self.observe(rows, request, out, 0);
        (out, woke)
    }

    fn observe<'a>(
        &'a mut self,
        rows: impl Iterator<Item = usize>,
        request: &DeviceEvaluation<'_>,
        out: InstanceEvalOutput<'a>,
        bits: u32,
    ) -> (InstanceEvalOutput<'a>, bool, u64) {
        let woke = std::mem::take(&mut self.asleep);
        self.valid = false;
        if woke {
            self.quiet = false;
        }
        if !self.eligible {
            return (out, false, 0);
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
        let capture = self.quiet && request.need_jacobian && bits & abi::RET_ANCHOR_HIT == 0;
        if self.reference == n && !capture {
            // With a grounded return the live rows are already independent.
            return (out, woke, 0);
        }
        self.f[..n].copy_from_slice(out.f);
        self.q[..n].copy_from_slice(out.q);
        self.close(n);
        if capture {
            self.gmin = request.gmin.to_bits();
            // An extrapolated first iterate may be far from a quiet
            // accepted history. Never use that excursion as a sleep anchor.
            for (i, row) in rows.enumerate() {
                self.x0[i] = request.x[row];
                self.quiet &= (self.x0[i] - self.bias[i]).abs() <= RADIUS;
            }
        }
        if capture && self.quiet {
            self.vx_epoch = self
                .vx_epoch
                .checked_add(1)
                .expect("VX anchor epoch exhausted");
            self.committed = false;
            self.anchor = std::array::from_fn(|i| [self.f[i], self.q[i]]);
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
            if self.valid { self.vx_epoch } else { 0 },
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
    fn vx_dormancy_recapture_cannot_reuse_a_stale_private_jacobian() {
        let mut bank = Bank {
            lanes: vec![Lane::new(true, 4)],
            owner: Arc::default(),
            retry: false,
        };
        let map = zams_osdi::ScatterMap::default();
        let capture = |lane: &mut Lane, slope: f64, bits| {
            lane.quiet = true;
            let zero = &[0.; 4];
            let jr = [slope];
            lane.observe(
                0..4,
                &request(zero),
                InstanceEvalOutput {
                    scatter: &map,
                    f: zero,
                    q: zero,
                    jr: &jr,
                    jq: &[0.],
                    lim_rhs_resist: zero,
                    lim_rhs_react: zero,
                    limited: false,
                    bound_step: None,
                },
                bits,
            )
            .2
        };
        let mut slot = ReducedOutput::default();
        let first = capture(&mut bank.lanes[0], 1., 0);
        assert_ne!(first, 0);
        assert!(!Stamp::Native(first).record(&mut slot));
        assert!(Stamp::Predicted(first).record(&mut slot));
        // A stateless restore can leave the arena generation unchanged.
        // Another scratch captures a different slope at the same voltage.
        bank.reset();
        assert_eq!(capture(&mut bank.lanes[0], 2., abi::RET_ANCHOR_HIT), 0);
        let next = capture(&mut bank.lanes[0], 3., 0);
        assert!(next > first);
        assert_eq!(bank.lanes[0].jac[0], 3.);
        assert!(!Stamp::Predicted(next).record(&mut slot));
        assert!(Stamp::Predicted(next).record(&mut slot));
    }

    #[test]
    fn vx_dormancy_wakes_only_failed_flow_charge_and_private_writers() {
        let slots: Vec<_> = (0..5)
            .map(|i| InstanceSlots {
                rows: vec![i].into(),
                charge_rows: vec![Node(5 + i)],
                static_slots: vec![],
                charge_slots: vec![],
                columns: vec![],
            })
            .collect();
        let mut bank = Bank {
            lanes: (0..5)
                .map(|i| {
                    let mut lane = Lane::new(true, 4);
                    lane.asleep = true;
                    lane.valid = true;
                    lane.committed = i != 4;
                    lane.quiet = true;
                    lane
                })
                .collect(),
            owner: Arc::default(),
            retry: false,
        };
        let mut rows = [false; 10];
        rows[0] = true;
        rows[6] = true;
        let mut scratch = ReducedScratch::default();
        scratch.outputs.resize_with(5, ReducedOutput::default);
        scratch.outputs[2].private_norm = 4e-12;
        scratch.outputs[3].private_norm = 3e-12;
        assert_eq!(
            bank.wake_rows(slots.iter(), &rows, Some((&scratch, 4.)), 1e-12),
            3
        );
        assert!(bank.lanes[..3]
            .iter()
            .all(|l| !l.valid && !l.quiet && !l.asleep));
        assert!(bank.lanes[3..]
            .iter()
            .all(|l| l.valid && l.quiet && l.asleep));
        bank.rollback();
        assert!(bank.lanes[3].valid && bank.lanes[3].quiet && bank.lanes[3].asleep);
        assert!(!bank.lanes[4].valid);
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
        let mut bank = Bank {
            lanes: vec![lane],
            owner: Arc::default(),
            retry: false,
        };
        bank.reset();
        assert!(!bank.lanes[0].predict(0..4, &request(&[0.; 4])));
    }
}
