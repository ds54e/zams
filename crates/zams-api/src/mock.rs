//! Scripted FIFO bridge for exercising the kernel protocol without a solver.
use crate::{
    AmsBoundaryEvent, AmsBridge, AmsError, BoundaryChange, Certification, PhysTime, SvTick,
};
use std::collections::VecDeque;

#[derive(Clone, Debug, Eq, PartialEq)]
pub enum BridgeTraceEvent {
    Open {
        k: SvTick,
    },
    Settle {
        phi: PhysTime,
        generation: u64,
        changes: Vec<BoundaryChange>,
    },
    Invalidate {
        generation: u64,
        changed_slots: Vec<u32>,
    },
    Certify {
        phi: PhysTime,
        upper: PhysTime,
        generation: u64,
        producers: Vec<u32>,
    },
    Seal {
        k: SvTick,
        phi: PhysTime,
    },
    Negotiate {
        digital: Option<SvTick>,
        generation: u64,
    },
}

/// One FIFO per operation. Unscripted open/settle calls deliver no events.
/// An unscripted certification or negotiation stays pending.
#[derive(Default)]
pub struct MockScriptedAmsBridge {
    open: VecDeque<Vec<AmsBoundaryEvent>>,
    settle: VecDeque<Vec<AmsBoundaryEvent>>,
    certify: VecDeque<Certification>,
    negotiate: VecDeque<Certification>,
    pub trace: Vec<BridgeTraceEvent>,
    last_open: Option<SvTick>,
    phi: Option<PhysTime>, // Some while the slot is open
    sealed_phi: Option<PhysTime>,
    generation: u64,
    clear: bool,
}

fn violation(message: &str) -> AmsError {
    AmsError::ProtocolViolation(message.into())
}

impl MockScriptedAmsBridge {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn queue_open(&mut self, events: Vec<AmsBoundaryEvent>) {
        self.open.push_back(events);
    }
    pub fn queue_settle(&mut self, events: Vec<AmsBoundaryEvent>) {
        self.settle.push_back(events);
    }
    pub fn queue_certify(&mut self, response: Certification) {
        self.certify.push_back(response);
    }
    pub fn queue_negotiate(&mut self, response: Certification) {
        self.negotiate.push_back(response);
    }

    fn check_phi(&self, phi: PhysTime) -> Result<(), AmsError> {
        match self.phi {
            None => Err(violation("no open tick")),
            Some(previous) if phi < previous => Err(violation("phi moved backwards")),
            _ => Ok(()),
        }
    }

    fn accept_generation(&mut self, generation: u64) -> Result<(), AmsError> {
        if generation < self.generation {
            return Err(violation("generation decreased"));
        }
        if generation > self.generation {
            self.clear = false;
        }
        self.generation = generation;
        Ok(())
    }
}

fn batch(queue: &mut VecDeque<Vec<AmsBoundaryEvent>>) -> Vec<AmsBoundaryEvent> {
    let mut events = queue.pop_front().unwrap_or_default();
    events.sort();
    events
}

fn response(queue: &mut VecDeque<Certification>) -> Certification {
    let mut response = queue.pop_front().unwrap_or(Certification::Pending);
    if let Certification::Earliest(events) = &mut response {
        events.sort();
    }
    response
}

impl AmsBridge for MockScriptedAmsBridge {
    fn open(&mut self, k: SvTick) -> Result<Vec<AmsBoundaryEvent>, AmsError> {
        self.trace.push(BridgeTraceEvent::Open { k });
        if self.last_open.is_some_and(|previous| k <= previous) {
            return Err(violation("open ticks must strictly increase"));
        }
        if self.phi.is_some() {
            return Err(violation("previous tick is still open"));
        }
        self.last_open = Some(k);
        self.sealed_phi = None;
        self.phi = Some(PhysTime::slot_lower_bound(k));
        self.clear = false;
        Ok(batch(&mut self.open))
    }

    fn settle(
        &mut self,
        phi: PhysTime,
        generation: u64,
        changes: &[BoundaryChange],
    ) -> Result<Vec<AmsBoundaryEvent>, AmsError> {
        self.trace.push(BridgeTraceEvent::Settle {
            phi,
            generation,
            changes: changes.to_vec(),
        });
        self.check_phi(phi)?;
        self.accept_generation(generation)?;
        self.phi = Some(phi);
        self.clear = false;
        Ok(batch(&mut self.settle))
    }

    fn invalidate(&mut self, generation: u64, changed_slots: &[u32]) -> Result<(), AmsError> {
        self.trace.push(BridgeTraceEvent::Invalidate {
            generation,
            changed_slots: changed_slots.to_vec(),
        });
        let advanced = generation > self.generation;
        self.accept_generation(generation)?;
        if advanced && self.phi.is_none() {
            self.phi = self.sealed_phi.take();
        }
        self.clear = false;
        // Future generations in the script model responses after recomputation.
        let valid = |e: &AmsBoundaryEvent| {
            e.generation > generation
                || (e.generation == generation && !changed_slots.contains(&e.slot))
        };
        for events in self.open.iter_mut().chain(&mut self.settle) {
            events.retain(valid);
        }
        for queue in [&mut self.certify, &mut self.negotiate] {
            queue.retain_mut(|r| match r {
                Certification::Earliest(events) => {
                    events.retain(valid);
                    !events.is_empty()
                }
                Certification::Clear(proofs) => proofs.iter().all(|p| p.generation >= generation),
                Certification::Pending => true,
            });
        }
        Ok(())
    }

    fn certify(
        &mut self,
        phi: PhysTime,
        upper: PhysTime,
        generation: u64,
        producers: &[u32],
    ) -> Result<Certification, AmsError> {
        self.trace.push(BridgeTraceEvent::Certify {
            phi,
            upper,
            generation,
            producers: producers.to_vec(),
        });
        self.check_phi(phi)?;
        if upper < phi {
            return Err(violation("certification upper bound precedes phi"));
        }
        self.accept_generation(generation)?;
        self.phi = Some(phi);
        let r = response(&mut self.certify);
        self.clear = matches!(r, Certification::Clear(_));
        Ok(r)
    }

    fn seal(&mut self, k: SvTick, phi: PhysTime) -> Result<(), AmsError> {
        self.trace.push(BridgeTraceEvent::Seal { k, phi });
        self.check_phi(phi)?;
        if self.last_open != Some(k) || !self.clear {
            return Err(violation(
                "seal requires a clear certification for the open tick",
            ));
        }
        self.sealed_phi = Some(phi);
        self.phi = None;
        self.clear = false;
        Ok(())
    }

    fn negotiate(
        &mut self,
        digital: Option<SvTick>,
        generation: u64,
    ) -> Result<Certification, AmsError> {
        self.trace.push(BridgeTraceEvent::Negotiate {
            digital,
            generation,
        });
        self.accept_generation(generation)?;
        Ok(response(&mut self.negotiate))
    }
}

/// Fisher-Yates shuffle with a reproducible seed, then canonical delivery.
pub fn permute_and_canonicalize(
    mut events: Vec<AmsBoundaryEvent>,
    seed: u64,
) -> Vec<AmsBoundaryEvent> {
    let mut state = seed;
    for i in (1..events.len()).rev() {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let j = ((state as u128 * (i + 1) as u128) >> 64) as usize;
        events.swap(i, j);
    }
    events.sort();
    events
}
