//! Host-owned 0.5 histories. A trial reads the accepted curves. Only accept
//! publishes knots, so a saved endpoint includes the exact replay schedule.
use super::*;
use std::collections::VecDeque;

#[derive(Clone, Debug, Default)]
pub(super) struct History {
    ramps: Vec<Curve>,
    delays: Vec<Curve>,
    next: Option<f64>,
    corner: bool,
    accepted_time: Option<f64>,
    finished: bool,
}

#[derive(Clone, Debug, Default)]
struct Curve(VecDeque<(f64, f64)>);

impl Curve {
    fn value(&self, t: f64) -> f64 {
        let i = self.0.partition_point(|&(time, _)| time <= t);
        if i == 0 {
            return self.0.front().map_or(0., |p| p.1);
        }
        let (left, a) = self.0[i - 1];
        match self.0.get(i) {
            Some(&(right, b)) if t > left => a + (b - a) * ((t - left) / (right - left)),
            _ => a,
        }
    }

    fn prune(&mut self, before: f64) {
        while self.0.len() > 1 && self.0[1].0 <= before {
            self.0.pop_front();
        }
    }

    fn post(&mut self, time: f64, start: f64, target: f64, rise: f64, fall: f64) -> Result<()> {
        self.prune(time);
        let from = self.value(start);
        let end = start + if target > from { rise } else { fall };
        if ![target, start, end, rise, fall]
            .iter()
            .all(|v| v.is_finite())
            || start < time
            || rise < 0.
            || fall < 0.
        {
            return Err(invalid("invalid transition parameters"));
        }
        // A new edge can interrupt a ramp. Preserve its value at the cut.
        self.0.truncate(self.0.partition_point(|&(t, _)| t < start));
        self.0.push_back((start, from));
        self.0.push_back((end, target));
        Ok(())
    }
}

impl Storage {
    // All real offsets below are checked by Model::read against the
    // instance extent, alignment and control fields before native setup.
    fn event_value(&self, off: u32) -> f64 {
        self.values(Buffer::<false> {
            off: off as usize,
            len: 1,
        })[0]
    }

    fn delay(&self, d: &OsdiAbsDelay) -> Result<(f64, f64)> {
        let td = self.event_value(d.td_offset);
        let max = if d.maxdelay_offset == u32::MAX {
            td
        } else {
            self.event_value(d.maxdelay_offset)
        };
        if !td.is_finite() || !max.is_finite() || td < 0. || td > max {
            return Err(invalid("invalid absdelay interval"));
        }
        Ok((td, max))
    }
}

impl OsdiStateSnapshot {
    /// Earliest absolute time requested by an accepted transition or delay.
    pub fn next_step(&self) -> Option<f64> {
        self.full()?.events.as_ref()?.next
    }

    pub fn discontinuity(&self) -> bool {
        self.full()
            .and_then(|image| image.events.as_ref())
            .is_some_and(|h| h.corner)
    }
}

impl OsdiArena {
    /// A real, frequency-independent Jacobian cannot represent these delays.
    pub fn has_absdelay(&self) -> bool {
        !self.model().events.delays.is_empty()
    }

    pub(super) fn check_small_signal(&self) -> Result<()> {
        if self.has_absdelay() {
            return Err(OsdiError::UnsupportedFeature(
                "absdelay is unsupported in small-signal analysis".into(),
            ));
        }
        Ok(())
    }

    /// Includes history managed by the host even without a native callback.
    pub fn has_events(&self) -> bool {
        let m = self.model();
        m.module_flags & (MODULEFLAG_HIDDEN_STATE | MODULEFLAG_INITIAL_STEP | MODULEFLAG_FINAL_STEP)
            != 0
            || m.events.discontinuity.is_some()
            || self.has_absdelay()
            || !m.events.transitions.is_empty()
    }

    pub(super) fn setup_events(&mut self) -> Result<()> {
        if !self.has_events() {
            return Ok(());
        }
        let slots = &self.lib.models[self.id as usize].events;
        let mut used = HashSet::new();
        for d in &slots.delays {
            for node in [d.y_node, d.z_node] {
                let slot = self.scatter.node_mapping[node as usize];
                if slot == GROUND || !used.insert(slot) {
                    return Err(invalid("collapsed absdelay node"));
                }
            }
        }
        if let Transient::Osdi05(runtime) = &mut self.transient {
            runtime.events = Some(Arc::new(History {
                ramps: vec![Curve::default(); slots.transitions.len()],
                delays: vec![Curve::default(); slots.delays.len()],
                ..History::default()
            }));
        }
        Ok(())
    }

    /// Initialize once at the solved time-zero bias. Qualification and
    /// iterative OP probes never consume a transient event.
    pub fn initialize_transient(&mut self, bias: &[f64]) -> Result<()> {
        if !self.has_events() {
            return Ok(());
        }
        if let Transient::Osdi05(runtime) = &self.transient
            && runtime
                .events
                .as_ref()
                .is_some_and(|h| h.accepted_time == Some(0.))
        {
            return Ok(());
        }
        let initial = if self.module_flags() & MODULEFLAG_INITIAL_STEP != 0 {
            INITIAL_STEP
        } else {
            0
        };
        self.eval(bias, 0., ANALYSIS_TRAN | ANALYSIS_IC | initial)?;
        self.accept_step(0.)
    }

    /// Explicit end of analysis. A communication horizon may be followed
    /// by additional steps or rolled back and is not an end-of-run signal.
    pub fn finish_transient(&mut self, bias: &[f64], time: f64) -> Result<()> {
        if self.module_flags() & MODULEFLAG_FINAL_STEP == 0 {
            return Ok(());
        }
        if let Transient::Osdi05(runtime) = &self.transient
            && let Some(history) = &runtime.events
        {
            if history.accepted_time != Some(time) {
                return Err(invalid("final_step requires the accepted time"));
            }
            if history.finished {
                return Ok(());
            }
        }
        self.eval(bias, time, ANALYSIS_TRAN | FINAL_STEP)?;
        self.accept_step(time)
    }

    pub(super) fn prepare_transitions(&mut self, time: f64) {
        let Transient::Osdi05(runtime) = &self.transient else {
            return;
        };
        let Some(history) = &runtime.events else {
            return;
        };
        for (tr, curve) in self.lib.models[self.id as usize]
            .events
            .transitions
            .iter()
            .zip(&history.ramps)
        {
            self.storage.values_mut(Buffer::<false> {
                off: tr.output_offset as usize,
                len: 1,
            })[0] = curve.value(time);
        }
    }

    /// Return global (output, input, seconds) for the last evaluated bias.
    pub fn ac_delays(&self) -> Result<Vec<(usize, usize, f64)>> {
        self.model()
            .events
            .delays
            .iter()
            .map(|d| {
                Ok((
                    self.scatter.external_node(d.z_node as usize)? as usize,
                    self.scatter.external_node(d.y_node as usize)? as usize,
                    self.storage.delay(d)?.0,
                ))
            })
            .collect()
    }

    pub(super) fn stamp_delays(&mut self, time: f64, flags: u32, mode: EvalMode) -> Result<()> {
        let m = &self.lib.models[self.id as usize];
        let Transient::Osdi05(runtime) = &self.transient else {
            return Ok(());
        };
        let Some(history) = &runtime.events else {
            return Ok(());
        };
        for (i, (d, curve)) in m.events.delays.iter().zip(&history.delays).enumerate() {
            let (td, _) = self.storage.delay(d)?;
            let y = self.scatter.node_mapping[d.y_node as usize] as usize;
            let z = self.scatter.node_mapping[d.z_node as usize] as usize;
            let v = self.storage.values(self.prev_solve());
            // Keep the equilibrium residual. The complex sweep supplies the
            // entire input derivative, including at zero delay.
            let (target, weight) = match curve.0.back() {
                _ if flags & ANALYSIS_TRAN == 0 || td == 0. => (v[y], 1.),
                None => (v[y], 1.),
                Some(&(last, a)) if time - td > last => {
                    let fraction = (time - td - last) / (time - last);
                    (a + (v[y] - a) * fraction, fraction)
                }
                Some(_) => (curve.value(time - td), 0.),
            };
            let residual = v[z] - target;
            self.storage.values_mut(m.layout.residual[0])[z] += residual;
            if !mode.residual_only() {
                let j = m.jac.len() - 2 * (history.delays.len() - i);
                self.storage.values_mut(m.layout.jac[0])[j..j + 2].copy_from_slice(&[
                    1.,
                    if flags & (ANALYSIS_AC | ANALYSIS_NOISE) != 0 {
                        0.
                    } else {
                        -weight
                    },
                ]);
            }
        }
        Ok(())
    }

    pub(super) fn commit_events(&mut self, step: StepInfo) -> Result<()> {
        let solve = self.prev_solve();
        let Transient::Osdi05(runtime) = &mut self.transient else {
            return Ok(());
        };
        let Some(history) = &mut runtime.events else {
            return Ok(());
        };
        let h = Arc::make_mut(history);
        if step.flags & FINAL_STEP != 0 {
            h.finished = true;
            return Ok(());
        }
        let time = step.time;
        h.accepted_time = Some(time);
        h.finished = false;
        let slots = &self.lib.models[self.id as usize].events;
        h.corner = step.corner || h.next == Some(time);
        h.next = None;
        let mut schedule = |t: f64| {
            if t > time && t.is_finite() && h.next.is_none_or(|next| t < next) {
                h.next = Some(t);
            }
        };
        for (tr, curve) in slots.transitions.iter().zip(&mut h.ramps) {
            let read = |off| self.storage.event_value(off);
            let start = read(tr.tbegin_offset);
            let target = read(tr.input_accepted_offset);
            if !target.is_finite() {
                return Err(invalid("nonfinite transition input"));
            }
            if time == 0. {
                curve.0.clear();
                curve.0.push_back((time, target));
            } else if start != -1. {
                curve.post(time, start, target, read(tr.tr_offset), read(tr.tf_offset))?;
                h.corner |= start == time;
            }
            if let Some(&(t, _)) = curve.0.iter().find(|p| p.0 > time) {
                schedule(t);
            }
        }
        for (d, curve) in slots.delays.iter().zip(&mut h.delays) {
            let (td, max) = self.storage.delay(d)?;
            let y = self.scatter.node_mapping[d.y_node as usize] as usize;
            if time == 0. {
                curve.0.clear();
            }
            curve.0.push_back((time, self.storage.values(solve)[y]));
            curve.prune(time - max);
            let first = curve.0.partition_point(|p| p.0 + td <= time);
            if let Some(&(t, _)) = curve.0.get(first) {
                schedule(t + td);
            }
        }
        Ok(())
    }
}
