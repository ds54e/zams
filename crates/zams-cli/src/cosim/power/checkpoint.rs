//! The shared FSM deliberately exposes no mutable state import. Replaying a
//! bounded journal through the same kernel also restores partial qualification,
//! staged releases and sticky failures. Only a pending save needs the journal.
use super::{Monitor, Reading, Result};
use crate::cosim::checkpoint::{logic, word, MAX_IMAGE_BYTES};
use std::io::{BufReader, Read};

impl Monitor {
    pub(in crate::cosim) fn recording(&mut self, enable: bool) {
        self.journal = (enable && !self.domains.is_empty()).then(Vec::new);
    }

    pub(in crate::cosim) fn save(&self, out: &mut Vec<u8>) -> Result<()> {
        if self.domains.is_empty() {
            return Ok(());
        }
        let bytes = self
            .journal
            .as_ref()
            .ok_or("missing power checkpoint prefix")?;
        out.extend((bytes.len() as u64).to_le_bytes());
        out.extend(bytes);
        Ok(())
    }

    pub(in crate::cosim) fn restore(
        &mut self,
        input: &mut impl Read,
        cut: u64,
        quantum: u64,
        readings: &[Vec<Reading>],
    ) -> Result<()> {
        if self.domains.is_empty() {
            return Ok(());
        }
        let size = word(input)?;
        // Each frame holds one time word and a voltage plus the boundary
        // bits for each rail. Stream directly from the bounded host section.
        let width = 8 + self
            .domains
            .iter()
            .map(|d| 8 + d.pending.len() as u64)
            .sum::<u64>();
        if size > MAX_IMAGE_BYTES || !size.is_multiple_of(width) {
            return Err("invalid power checkpoint size".into());
        }
        let end = super::SvTick(cut).femtoseconds(quantum)?;
        let mut data = BufReader::new(input.take(size));
        let mut last = None;
        for _ in 0..size / width {
            let at = word(&mut data)?;
            if at > end || !at.is_multiple_of(quantum) || last.map_or(at != 0, |t| at <= t) {
                return Err("invalid power checkpoint clock".into());
            }
            self.commit_frame(at, readings, |d| {
                let v = f64::from_bits(word(&mut data)?);
                for bit in &mut d.pending {
                    *bit = logic(&mut data)?;
                }
                Ok(v)
            })?;
            last = Some(at);
        }
        if last != Some(end) {
            return Err("power checkpoint cut mismatch".into());
        }
        Ok(())
    }
}
