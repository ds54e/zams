//! Bounded, exact recurrence detection at sealed boundaries only. This
//! diagnostic deliberately starts with an empty history after disk restore.
use super::*;
use std::collections::VecDeque;

const PERIODS: usize = 16;

struct Sample {
    tick: u64,
    hash: u64,
    state: Vec<u64>,
    causal: bool,
}

#[derive(Default)]
pub(super) struct Detector {
    history: VecDeque<Sample>,
    valid: usize,
    scratch: Vec<u64>,
    matches: [u64; PERIODS],
    since: [u64; PERIODS],
    warned: bool,
}

impl Detector {
    fn buffer(&mut self) -> Vec<u64> {
        std::mem::take(&mut self.scratch)
    }

    fn observe(
        &mut self,
        tick: u64,
        gap: u64,
        state: Vec<u64>,
        causal: bool,
    ) -> Option<(usize, bool)> {
        if self
            .history
            .back()
            .is_some_and(|s| tick <= s.tick || tick - s.tick > gap)
        {
            // Keep the storage, but never compare across a discontinuity.
            self.valid = 0;
            self.matches.fill(0);
        }
        // This local filter hashes whole words. Equality below still checks
        // every bit, independently of the public trajectory and event hashes.
        let hash = state.iter().fold(FNV_OFFSET, |h, &word| {
            (h ^ word).wrapping_mul(0x100000001b3)
        });
        let mut cycle = None;
        for (i, old) in self.history.iter().rev().take(self.valid).enumerate() {
            let period = i + 1;
            if hash != old.hash || state != old.state {
                self.matches[i] = 0;
                continue;
            }
            if self.matches[i] == 0 {
                self.since[i] = old.tick;
            }
            self.matches[i] += 1;
            if self.matches[i] >= 32 * period as u64
                && (tick - self.since[i]) / gap >= 32
                && self
                    .history
                    .iter()
                    .rev()
                    .take(period)
                    .any(|s| s.state != state)
            {
                let known = causal && self.history.iter().rev().take(period - 1).all(|s| s.causal);
                cycle = Some((period, known));
                break;
            }
        }
        if self.history.len() == PERIODS {
            // Evict only after testing period 16. The next seal can refill
            // this vector without allocating another solution-sized buffer.
            self.scratch = self.history.pop_front().unwrap().state;
            self.scratch.clear();
        }
        self.valid = (self.valid + 1).min(PERIODS);
        self.history.push_back(Sample {
            tick,
            hash,
            state,
            causal,
        });
        cycle
    }
}

impl Circuit<'_> {
    pub(super) fn check_recurrence(
        &mut self,
        tick: SvTick,
        result: &Settlement,
        ee: bool,
    ) -> Result<()> {
        if self.io.is_empty()
            && self.rnm.values().next().is_none()
            && (self.drives.is_empty() || self.senses.is_empty())
        {
            return Ok(());
        }
        let mut state = self.detector.buffer();
        state.extend(self.drives.iter().map(|v| v.map_or(u64::MAX, |x| x as u64)));
        state.extend(self.senses.iter().map(|&v| v as u64));
        for value in self.rnm.values() {
            state.push(value?.to_bits());
        }
        self.bridge.solver().append_sealed_bits(&mut state);
        let causal = ee
            || self
                .io
                .iter()
                .zip(&result.feedback)
                .any(|(pin, (activity, before))| {
                    activity.responded() && *before != self.senses[pin.receiver.sense]
                });
        if let Some((period, known)) =
            self.detector
                .observe(tick.0, *self.feedback_gap.end(), state, causal)
        {
            let time = self.quantum.display(tick.0);
            let samples = self
                .labels
                .iter()
                .take(self.drives.len() + self.senses.len())
                .enumerate()
                .map(|(i, name)| {
                    let values = self
                        .detector
                        .history
                        .iter()
                        .rev()
                        .take(period)
                        .rev()
                        .map(|s| match s.state[i] {
                            0 => '0',
                            1 => '1',
                            2 => 'x',
                            3 => 'z',
                            _ => '?',
                        })
                        .collect();
                    (name.as_str(), values)
                });
            let diagnostics = zams_cli::oscillation::detail(&time, 0, samples);
            let detail = format!("period-{period} recurrence at {time}\n{diagnostics}");
            if known {
                return Err(format!("COSIM-OSC: sustained pad feedback, {detail}").into());
            }
            if !self.detector.warned {
                self.detector.warned = true;
                eprintln!("warning: COSIM-OSC: possible feedback or external clock, {detail}");
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sealed_buffers_rotate_even_across_gaps() {
        let mut d = Detector::default();
        let mut buffers = Vec::new();
        for t in 0..4 * (PERIODS + 1) {
            let mut state = d.buffer();
            assert!(state.is_empty());
            if t > PERIODS {
                assert_eq!(state.as_ptr(), buffers[t % (PERIODS + 1)]);
                assert!(state.capacity() >= 300);
            }
            state.resize(300, t as u64);
            buffers.push(state.as_ptr());
            let tick = if t < 24 { t } else { t + 10 };
            assert_eq!(d.observe(tick as u64, 1, state, true), None);
            if t == 24 {
                assert_eq!(d.valid, 1);
            }
        }
    }

    #[test]
    fn exact_recurrence_needs_repeats_elapsed_time_and_activity() {
        for p in 2..=16 {
            let mut d = Detector::default();
            let at = 32 * p + p - 1;
            for t in 0..=at {
                let cycle = d.observe(t, 1, vec![t % p], true);
                assert_eq!(cycle, (t == at).then_some((p as usize, true)));
            }
        }
        let mut d = Detector::default();
        for t in 0..3200 {
            assert_eq!(d.observe(t, 100, vec![t % 3], false), None);
        }
        assert_eq!(d.observe(3200, 100, vec![2], false), Some((3, false)));
        for t in 3400..7000 {
            assert_eq!(d.observe(t, 100, vec![0], true), None);
        }
    }
}
