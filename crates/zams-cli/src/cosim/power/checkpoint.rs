//! The shared FSM deliberately exposes no mutable state import. Replaying a
//! bounded journal through the same kernel also restores partial qualification,
//! staged releases and sticky failures. Only a pending save needs the journal.
use super::{Logic, Monitor, Reading, Result};
use crate::cosim::checkpoint::{logic, word, MAX_IMAGE_BYTES};
use crate::cosim::digit;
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
        // Corrections produced by settlement are for the next OPEN. They
        // can differ from both the raw and delivered bits in the last frame.
        out.extend(self.raw_senses.values().map(|&bit| digit(bit) as u8));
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
        let mut data = BufReader::new((&mut *input).take(size));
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
                for cell in &d.cells {
                    if cell.enable.is_none() && d.pending[cell.offset + 1] != Logic::Low {
                        return Err("unexpected enable on unisolated checkpoint crossing".into());
                    }
                }
                Ok(v)
            })?;
            last = Some(at);
        }
        if last != Some(end) {
            return Err("power checkpoint cut mismatch".into());
        }
        for bit in self.raw_senses.values_mut() {
            *bit = logic(input)?;
        }
        Ok(())
    }

    // The transcript witnesses the original DUT word. The analog bridge,
    // wave and host latches see the effective output of each isolation cell.
    pub(in crate::cosim) fn verify_latches(
        &self,
        bits: &str,
        drives: &[Option<Logic>],
        senses: &[Logic],
        host: &[Logic],
    ) -> Result<()> {
        let mut raw = drives.to_vec();
        for domain in &self.domains {
            for cell in &domain.cells {
                if let Some((_, en, _)) = &cell.enable {
                    // A sense may already contain the post-settlement correction.
                    // DRIVE and host controls are stable across the cut.
                    let at = domain.held[cell.offset + 1];
                    if (*en < drives.len() && drives[*en] != Some(at))
                        || (*en >= drives.len() + senses.len()
                            && host.get(*en - drives.len() - senses.len()) != Some(&at))
                    {
                        return Err("checkpoint iso_en differs from power journal".into());
                    }
                }
                let s = cell.slot;
                let output = if s < drives.len() {
                    raw[s] = Some(domain.held[cell.offset]);
                    drives[s]
                } else {
                    Some(senses[s - drives.len()])
                };
                if cell.delivered != output {
                    return Err("checkpoint isolation latch differs from power journal".into());
                }
            }
        }
        let matches = if raw.is_empty() {
            bits == "0"
        } else {
            bits.chars()
                .eq(raw.iter().rev().map(|bit| digit(bit.unwrap())))
        };
        if !matches {
            return Err("checkpoint drive latch differs from final DRIVE".into());
        }
        Ok(())
    }
}
