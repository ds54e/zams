//! Private natural steps. Nothing here issues sequences, updates the public
//! horizon, filters delivered events, or consumes a poll's step budget.
use super::*;

pub(super) struct Ahead {
    pub from: PhysTime,
    pub at: PhysTime,
    pub dense: crate::DenseStep,
    pub events: Vec<Publication>,
    pub state: Arc<crate::integrate::SimSnapshot>,
    pub facts: Facts,
}

#[derive(Clone, Copy)]
pub(super) struct Facts {
    pub freeze: bool,
    pub started: bool,
    pub outgoing: bool,
}

impl Timeline {
    pub(super) fn accepted(&self) -> u64 {
        // Each successful observed_step accepts exactly one natural step.
        self.sim.stats.accepted - self.ahead.len() as u64
    }

    fn physical_facts(&self) -> Facts {
        Facts {
            freeze: self.sim.will_freeze_noise(),
            started: self.sim.time > 0.,
            outgoing: self.sim.circuit.is_corner(self.sim.time)
                || self
                    .bindings
                    .values()
                    .any(|b| b.needs_outgoing_step(&self.sim)),
        }
    }

    pub(super) fn facts(&self) -> Facts {
        self.ahead
            .front()
            .map_or_else(|| self.physical_facts(), |s| s.facts)
    }

    pub(super) fn clear_ahead(&mut self) {
        if !self.ahead.is_empty() {
            self.ahead.clear();
            self.quota = 8;
        }
    }

    pub(super) fn flush_ahead(&mut self) -> Result<()> {
        if !self.ahead.is_empty() {
            let (mark, _) = self.bracket(self.through)?;
            self.sim.restore(&mark.state)?;
            self.clear_ahead();
        }
        Ok(())
    }

    pub(super) fn can_prefetch(&self, target: PhysTime) -> bool {
        self.through < target.min(self.stop.unwrap_or(target))
            && self.ahead.len() < self.quota
            && self
                .ahead
                .back()
                .is_none_or(|last| self.stop.is_none_or(|s| last.at < s))
    }

    fn predict(&mut self, from: PhysTime) -> Result<Ahead> {
        let facts = self.physical_facts();
        let limit = self.natural_step_limit(from);
        let (dense, events) = Self::observed_step(&self.bindings, &mut self.sim, limit)?;
        let at = self.mesh_end(from, &dense)?;
        Ok(Ahead {
            from,
            at,
            dense,
            events,
            state: self.sim.snapshot()?,
            facts,
        })
    }

    // At a drive corner the first outgoing arc can decide a real-valued
    // crossing at the corner itself. Publish only that instant. Keep the
    // rest of the step private so the sealed checkpoint has no extra step
    // to replay and the next advance can reuse the prediction.
    pub(super) fn drain_boundary(&mut self, at: PhysTime) -> Result<()> {
        let Some(mark) = self.restart.as_ref().filter(|m| m.at == at) else {
            return self.advance_boundary(at);
        };
        if self.bindings.is_empty()
            || !self.ahead.is_empty()
            || !self.needs_outgoing_step(at, false)
            || self.facts().freeze
        {
            return self.advance_boundary(at);
        }
        let state = mark.state.clone();
        let Ok(step) = self.predict(at) else {
            // Retry on the usual boundary path for its preview error handling.
            self.sim.restore(&state)?;
            return self.advance_boundary(at);
        };
        let events = self.queue_events(step.events.clone(), at, step.at, Vec::new());
        self.ahead.push_back(step);
        self.queue
            .extend(events?.into_iter().take_while(|q| q.at == at));
        Ok(())
    }

    pub(super) fn run_ahead(&mut self) -> Result<()> {
        let mut end = self.ahead.back().map_or(self.through, |last| last.at);
        while self.ahead.len() < self.quota && self.stop.is_none_or(|stop| end < stop) {
            let Ok(step) = self.predict(end) else {
                // A failed prediction might never be reached. Retry on the
                // serial path, where the preview bound and error order are known.
                let state = match self.ahead.back() {
                    Some(last) => last.state.clone(),
                    None => self.bracket(self.through)?.0.state,
                };
                self.sim.restore(&state)?;
                self.quota = 8;
                return Ok(());
            };
            end = step.at;
            self.ahead.push_back(step);
        }
        self.quota = (self.quota * 2).min(64);
        Ok(())
    }
}
