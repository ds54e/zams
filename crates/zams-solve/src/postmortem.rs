//! Bounded evidence from rejected transient attempts. Store numerical indices
//! until an error escapes, so retries never format names or error reports.
use crate::{api::AmsError, Circuit};
use std::{fmt::Write, sync::Arc};

/// Number of most recent failed attempts retained per simulator.
pub const FAILURE_CAPACITY: usize = 8;

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct TopFive {
    // Descending magnitude, then ascending unknown / storage index.
    pub(crate) entries: [(usize, f64); 5],
}

impl TopFive {
    pub(crate) fn peak(&self) -> f64 {
        self.entries[0].1
    }

    pub(crate) fn insert(&mut self, index: usize, magnitude: f64) {
        let score = if magnitude.is_nan() {
            f64::INFINITY
        } else {
            magnitude.abs()
        };
        if score == 0. {
            return;
        }
        if let Some(at) = self.entries.iter().position(|&(i, s)| i == index && s > 0.) {
            if self.entries[at].1 >= score {
                return;
            }
            self.entries[at..].rotate_left(1);
            self.entries[4] = (0, 0.);
        }
        if let Some(at) = self
            .entries
            .iter()
            .position(|&(i, s)| score > s || (score == s && index < i))
        {
            self.entries[at..].rotate_right(1);
            self.entries[at] = (index, score);
        }
    }

    pub(crate) fn merge(&mut self, other: Self) {
        for (i, score) in other.entries {
            self.insert(i, score);
        }
    }

    pub(crate) fn from_scores(scores: impl Iterator<Item = (usize, f64)>) -> Self {
        let mut top = Self::default();
        for (i, s) in scores {
            top.insert(i, s);
        }
        top
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct NewtonEvidence {
    pub residual: TopFive,
    pub oscillation: TopFive,
    // Device index and the oscillating control it drives.
    pub comparator: Option<(usize, usize)>,
}

impl NewtonEvidence {
    // Rank persistent reversals by the smallest of three consecutive
    // correction magnitudes. A single turning point is not an oscillation.
    pub(crate) fn reversal(states: [&[f64]; 4], i: usize) -> Option<f64> {
        let [a, b, c, d] = states.map(|x| x[i]);
        let (u, v, w) = (b - a, c - b, d - c);
        let flips = |a: f64, b: f64| (a > 0. && b < 0.) || (a < 0. && b > 0.);
        (flips(u, v) && flips(v, w)).then(|| u.abs().min(v.abs()).min(w.abs()))
    }

    pub(crate) fn reversals(states: [&[f64]; 4]) -> TopFive {
        TopFive::from_scores(
            (0..states[0].len()).filter_map(|i| Self::reversal(states, i).map(|score| (i, score))),
        )
    }
}

#[derive(Debug)]
pub(crate) struct StageFailure {
    pub cause: AmsError,
    pub evidence: Option<Box<NewtonEvidence>>,
}

impl From<AmsError> for StageFailure {
    fn from(cause: AmsError) -> Self {
        Self {
            cause,
            evidence: None,
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) enum LteKind {
    Charge,
    Algebraic,
    Port,
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum Failure {
    Newton(NewtonEvidence),
    Lte([TopFive; 3]),
}

#[derive(Clone, Debug)]
struct Ring {
    slots: [Option<(f64, f64, Failure)>; FAILURE_CAPACITY],
    next: usize,
}

/// Lazily allocated, copy-on-write failure history. Snapshots retain their
/// own history if the simulator subsequently rejects another attempt.
#[derive(Clone, Debug, Default)]
pub struct FailureHistory(Option<Arc<Ring>>);

impl FailureHistory {
    pub fn len(&self) -> usize {
        self.0
            .as_ref()
            .map_or(0, |r| r.slots.iter().flatten().count())
    }
    pub fn is_empty(&self) -> bool {
        self.0.is_none()
    }

    #[cold]
    pub(crate) fn record(&mut self, time: f64, h: f64, failure: Failure) {
        let ring = Arc::make_mut(self.0.get_or_insert_with(|| {
            Arc::new(Ring {
                slots: [None; FAILURE_CAPACITY],
                next: 0,
            })
        }));
        ring.slots[ring.next] = Some((time, h, failure));
        ring.next = (ring.next + 1) % FAILURE_CAPACITY;
    }

    // At the time-step floor an input can round onto the threshold and
    // lose the exact two-cycle. Retain the diagnosis only after two
    // successive cuts with the same feedback path and continued reversal
    // of that control. A successful step clears the entire history.
    #[cold]
    pub(crate) fn comparator(&self) -> Option<usize> {
        let ring = self.0.as_ref()?;
        let recent = |back: usize| {
            let slot = (ring.next + FAILURE_CAPACITY - back) % FAILURE_CAPACITY;
            let (_, h, Failure::Newton(e)) = ring.slots[slot]? else {
                return None;
            };
            Some((h, e))
        };
        let (h, last) = recent(1)?;
        if let Some((source, _)) = last.comparator {
            return Some(source);
        }
        let (prev_h, prev) = recent(2)?;
        let (first_h, first) = recent(3)?;
        let (source, control) = prev.comparator?;
        (h < prev_h
            && prev_h < first_h
            && first.comparator == prev.comparator
            && last
                .oscillation
                .entries
                .iter()
                .any(|&(i, magnitude)| i == control && magnitude > 0.))
        .then_some(source)
    }

    /// Highest observed magnitude per unknown across the retained attempts.
    pub fn postmortem(&self, circuit: &Circuit) -> Option<String> {
        let ring = self.0.as_ref()?;
        let mut tops = [TopFive::default(); 5];
        let mut out = String::from("transient failure postmortem (oldest first)");
        for &(t, h, kind) in ring.slots[ring.next..]
            .iter()
            .chain(&ring.slots[..ring.next])
            .flatten()
        {
            let label = match kind {
                Failure::Newton(n) => {
                    tops[0].merge(n.residual);
                    tops[1].merge(n.oscillation);
                    "Newton"
                }
                Failure::Lte(lte) => {
                    for (index, top) in lte.into_iter().enumerate() {
                        tops[2 + index].merge(top);
                    }
                    "LTE"
                }
            };
            write!(out, "\n  {label} t={t:e} h={h:e}").unwrap();
        }
        for (label, top) in [
            "residual",
            "Newton sign-flip oscillation",
            "LTE charge-curvature",
            "LTE algebraic interpolation",
            "LTE port quadrature",
        ]
        .into_iter()
        .zip(tops)
        {
            write!(out, "\n  {label} Top-5:").unwrap();
            if top.entries[0].1 == 0. {
                out.push_str(" none");
            }
            for (i, s) in top.entries.into_iter().take_while(|&(_, s)| s > 0.) {
                write!(out, " {}={s:e}", circuit.diagnostic_row_name(i)).unwrap();
            }
        }
        Some(out)
    }

    #[cold]
    pub(crate) fn attach(&self, circuit: &Circuit, mut cause: AmsError) -> AmsError {
        if let AmsError::ProtocolViolation(message)
        | AmsError::ComparatorChatter {
            details: message, ..
        } = &mut cause
        {
            if let Some(report) = self.postmortem(circuit) {
                message.push('\n');
                message.push_str(&report);
            }
        }
        cause
    }

    pub(crate) fn retained_bytes(&self) -> usize {
        self.0
            .as_ref()
            .map_or(0, |_| size_of::<Ring>() + 2 * size_of::<usize>())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranking_breaks_ties_by_row_and_keeps_only_latest_attempts() {
        let mut history = FailureHistory::default();
        let c = crate::parse_netlist("R1 a 0 1").unwrap();
        for k in 0..FAILURE_CAPACITY + 2 {
            let mut top = TopFive::default();
            for i in (0..8).rev() {
                top.insert(i, 1.);
            }
            top.insert(4, 5.);
            top.insert(4, 3.);
            assert_eq!(top.entries, [(4, 5.), (0, 1.), (1, 1.), (2, 1.), (3, 1.)]);
            history.record(
                k as f64,
                0.5,
                Failure::Lte([top, TopFive::default(), TopFive::default()]),
            );
        }
        let report = history.postmortem(&c).unwrap();
        let times: Vec<_> = report
            .lines()
            .filter(|s| s.starts_with("  LTE t="))
            .collect();
        assert_eq!(times.len(), FAILURE_CAPACITY);
        assert!(times[0].contains("t=2e0 "));
        assert!(times.last().unwrap().contains("t=9e0 "));
        assert_eq!(history.len(), FAILURE_CAPACITY);
    }
}
