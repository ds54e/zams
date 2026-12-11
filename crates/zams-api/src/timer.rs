use crate::PhysTime;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap};

/// Equal-time timers are delivered in producer order.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct TimerEntry {
    pub at: PhysTime,
    pub producer: u32,
    pub generation: u64,
    pub token: u64,
}

#[derive(Default, Debug)]
pub struct CancelTimerHeap {
    heap: BinaryHeap<Reverse<TimerEntry>>,
    active: BTreeMap<u32, (u64, u64)>, // producer -> (generation, token)
    last_token: u64,
    min_generation: u64,
}

impl CancelTimerHeap {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn arm(&mut self, producer: u32, generation: u64, at: PhysTime) -> u64 {
        self.last_token = self
            .last_token
            .checked_add(1)
            .expect("exhausted timer tokens");
        let token = self.last_token;
        self.active.insert(producer, (generation, token));
        self.heap.push(Reverse(TimerEntry {
            producer,
            generation,
            token,
            at,
        }));
        token
    }

    pub fn cancel(&mut self, producer: u32, token: u64) -> bool {
        if self
            .active
            .get(&producer)
            .is_some_and(|&(g, t)| g >= self.min_generation && t == token)
        {
            self.cancel_producer(producer);
            true
        } else {
            false
        }
    }

    pub fn cancel_producer(&mut self, producer: u32) {
        self.active.remove(&producer);
    }

    pub fn invalidate_below_generation(&mut self, min_generation: u64) {
        self.min_generation = self.min_generation.max(min_generation);
    }

    pub fn peek_earliest(&mut self) -> Option<TimerEntry> {
        while let Some(&Reverse(entry)) = self.heap.peek() {
            if self.active.get(&entry.producer) == Some(&(entry.generation, entry.token)) {
                if entry.generation >= self.min_generation {
                    return Some(entry);
                }
                self.cancel_producer(entry.producer);
            }
            self.heap.pop();
        }
        None
    }

    pub fn pop_earliest(&mut self) -> Option<TimerEntry> {
        let entry = self.peek_earliest()?;
        self.heap.pop();
        self.cancel_producer(entry.producer);
        Some(entry)
    }

    /// Remove every active timer at `at`. In the usual case `at` is the
    /// earliest deadline, so the earlier-entry buffer never allocates.
    pub fn pop_all_at(&mut self, at: PhysTime) -> Vec<TimerEntry> {
        let mut earlier = Vec::new();
        let mut due = Vec::new();
        while let Some(entry) = self.peek_earliest() {
            if entry.at > at {
                break;
            }
            self.heap.pop();
            if entry.at < at {
                earlier.push(Reverse(entry));
            } else {
                self.cancel_producer(entry.producer);
                due.push(entry);
            }
        }
        self.heap.extend(earlier);
        due
    }

    pub fn is_empty(&mut self) -> bool {
        self.peek_earliest().is_none()
    }
}
