//! Public OPEN and DRIVE alternate, with optional private renewals before OPEN.
//! Store tick deltas and reuse unchanged wire words.
//! Noncanonical decimal spellings have an escape so replay is byte-exact.
use crate::Result;

// Overlong varints never occur in a legacy journal. The versioned journal
// tags each frame so a control frame cannot be substituted for a public one.
const RENEW_V1: &[u8] = b"\x80\0R1";
const RENEW_V2: &[u8] = b"\x80\0R2";
const MAX_EXCHANGES: u64 = 1 << 26;

#[derive(Default)]
pub(super) struct Wire {
    bytes: Vec<u8>,
    pos: usize,
    tick: u64,
    previous: [String; 3], // senses, drives (including split/RNM fields), ACK
    exchanges: u64,
    // Full checkpoints start at OPEN 0. A raw journal fragment can begin
    // mid-exchange and has no preceding grant to check.
    expected: Option<Expected>,
}

enum Expected {
    Open {
        earliest: u64,
        deadline: u64,
        private: bool,
    },
    Drive(u64),
}

fn decimal(text: &str) -> Result<u64> {
    if !text.bytes().all(|b| b.is_ascii_digit()) {
        return Err("invalid unsigned transcript tick".into());
    }
    Ok(text.parse()?)
}

fn varint(mut value: u64, bytes: &mut Vec<u8>) {
    while value >= 128 {
        bytes.push(value as u8 | 128);
        value >>= 7;
    }
    bytes.push(value as u8);
}

impl Wire {
    pub fn from_bytes(bytes: Vec<u8>) -> Self {
        Self {
            pos: if bytes.starts_with(RENEW_V1) || bytes.starts_with(RENEW_V2) {
                RENEW_V1.len()
            } else {
                0
            },
            bytes,
            ..Self::default()
        }
    }

    pub fn from_checkpoint(bytes: Vec<u8>) -> Self {
        Self {
            expected: Some(Expected::Open {
                earliest: 0,
                deadline: 0,
                private: false,
            }),
            ..Self::from_bytes(bytes)
        }
    }

    pub fn enable_renewals(&mut self, fixed_slice: bool) {
        debug_assert!(self.bytes.is_empty());
        self.bytes
            .extend(if fixed_slice { RENEW_V1 } else { RENEW_V2 });
    }

    pub fn renewals(&self) -> bool {
        self.fixed_slice() || self.bytes.starts_with(RENEW_V2)
    }

    pub fn fixed_slice(&self) -> bool {
        self.bytes.starts_with(RENEW_V1)
    }

    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }

    pub fn last_drives(&self) -> &str {
        &self.previous[1]
    }

    pub fn done(&self) -> bool {
        self.pos == self.bytes.len()
    }

    fn count(&mut self) -> Result<()> {
        if self.exchanges >= MAX_EXCHANGES {
            return Err("cosim checkpoint exceeds 2^26 exchanges".into());
        }
        self.exchanges += 1;
        Ok(())
    }

    fn put_word(&mut self, index: usize, word: &str) {
        if self.previous[index] != word {
            self.bytes.extend(word.as_bytes());
            self.previous[index].clear();
            self.previous[index].push_str(word);
        }
        self.bytes.push(b'\n');
    }

    pub fn record(&mut self, frame: &str, ending: usize, reply: &str) -> Result<()> {
        self.record_bounded(
            frame,
            ending,
            reply,
            super::checkpoint::MAX_IMAGE_BYTES as usize,
        )
    }

    fn record_bounded(
        &mut self,
        frame: &str,
        ending: usize,
        reply: &str,
        budget: usize,
    ) -> Result<()> {
        let (time, drives) = split(frame);
        let tick = decimal(time)?;
        if reply.is_empty()
            || drives == Some("")
            || frame.contains(['\r', '\n'])
            || reply.contains(['\r', '\n'])
        {
            return Err("invalid transcript word".into());
        }
        let delta = tick
            .checked_sub(self.tick)
            .ok_or("backwards transcript tick")?;
        let escaped = time != tick.to_string();
        let packed = delta
            .checked_mul(8)
            .ok_or("transcript tick delta overflow")?;
        if !matches!(ending, 1 | 2) {
            return Err("invalid transcript line ending".into());
        }
        let encoded = packed | (u64::from(escaped) << 2) | ending as u64;
        let header = (64 - encoded.leading_zeros()).max(1).div_ceil(7) as usize;
        let size = |index: usize, word: &str| {
            1 + if self.previous[index] == word {
                0
            } else {
                word.len()
            }
        };
        let renewal = drives == Some("RENEW");
        let tagged = self.renewals();
        if renewal && !tagged {
            return Err("unadvertised renewal in checkpoint transcript".into());
        }
        let words = match drives {
            Some("RENEW") => size(2, reply),
            Some(bits) => size(1, bits) + size(2, reply),
            None => size(0, reply),
        };
        let spelling = if escaped { time.len() + 1 } else { 0 };
        let append = header + spelling + words + usize::from(tagged);
        if append > budget.saturating_sub(self.bytes.len()) {
            return Err("cosim checkpoint transcript exceeds byte budget".into());
        }
        let needed = self.bytes.len() + append;
        if needed > self.bytes.capacity() {
            let capacity = needed
                .max(self.bytes.capacity().saturating_mul(2))
                .min(budget);
            self.bytes.try_reserve_exact(capacity - self.bytes.len())?;
        }
        if drives.is_some() {
            self.count()?;
        }
        if tagged {
            self.bytes.push(kind(drives));
        }
        varint(encoded, &mut self.bytes);
        self.tick = tick;
        if escaped {
            self.bytes.extend(time.as_bytes());
            self.bytes.push(b'\n');
        }
        if renewal {
            self.put_word(2, reply);
        } else if let Some(bits) = drives {
            self.put_word(1, bits);
            self.put_word(2, reply);
        } else {
            self.put_word(0, reply);
        }
        Ok(())
    }

    fn delta(&mut self) -> Result<u64> {
        let mut value = 0;
        for shift in (0..64).step_by(7) {
            let &byte = self
                .bytes
                .get(self.pos)
                .ok_or("truncated transcript time")?;
            self.pos += 1;
            if shift == 63 && byte > 1 {
                break;
            }
            value |= u64::from(byte & 127) << shift;
            if byte < 128 {
                if shift != 0 && byte == 0 {
                    return Err("overlong transcript time".into());
                }
                return Ok(value);
            }
        }
        Err("invalid transcript time".into())
    }

    fn line(&mut self) -> Result<std::ops::Range<usize>> {
        let start = self.pos;
        let rest = &self.bytes[start..];
        let end = rest
            .iter()
            .position(|&b| b == b'\n')
            .ok_or("truncated transcript word")?;
        self.pos += end + 1;
        Ok(start..start + end)
    }

    fn word(&mut self, index: usize) -> Result<&str> {
        let range = self.line()?;
        if !range.is_empty() {
            std::str::from_utf8(&self.bytes[range])?.clone_into(&mut self.previous[index]);
        }
        if self.previous[index].is_empty() {
            return Err("transcript repeats a missing word".into());
        }
        Ok(&self.previous[index])
    }

    pub fn verify(&mut self, frame: &str, ending: usize, awaiting_drives: bool) -> Result<String> {
        let (time, drives) = split(frame);
        let renewal = drives == Some("RENEW");
        if self.renewals() {
            if self.bytes.get(self.pos) != Some(&kind(drives)) {
                return Err(format!("unexpected transcript frame {frame:?}").into());
            }
            self.pos += 1;
        } else if renewal {
            return Err("unexpected private renewal in legacy transcript".into());
        }
        let encoded = self.delta()?;
        self.tick = self
            .tick
            .checked_add(encoded >> 3)
            .ok_or("transcript tick overflow")?;
        if !matches!(ending, 1 | 2) || encoded & 3 != ending as u64 {
            return Err(format!("wire line ending changed at tick {}", self.tick).into());
        }
        let canonical = self.tick.to_string();
        let expected = if encoded & 4 == 0 {
            &canonical
        } else {
            let range = self.line()?;
            let spelling = std::str::from_utf8(&self.bytes[range])?;
            if decimal(spelling)? != self.tick {
                return Err("transcript tick spelling differs from delta".into());
            }
            spelling
        };
        if expected != time || (drives.is_some() && !renewal) != awaiting_drives {
            return Err(format!(
                "expected {} at tick {expected}, received {frame:?}",
                if awaiting_drives { "DRIVE" } else { "OPEN" }
            )
            .into());
        }
        if let Some(expected) = &self.expected {
            let valid = match *expected {
                Expected::Drive(tick) => awaiting_drives && self.tick == tick,
                Expected::Open {
                    earliest,
                    deadline,
                    private,
                } => {
                    !awaiting_drives
                        && (earliest..=deadline).contains(&self.tick)
                        && (!renewal || (private && self.tick == deadline))
                }
            };
            if !valid {
                return Err(format!("out-of-order transcript frame {frame:?}").into());
            }
        }
        if let Some(bits) = drives {
            self.count()?;
            if !renewal && bits != self.word(1)? {
                return Err(format!(
                    "at tick {time} expected drives {:?}, received {bits:?}",
                    self.previous[1]
                )
                .into());
            }
            let ack = self.word(2)?.to_owned();
            if self.expected.is_some() && !self.done() {
                let private = ack.starts_with('-');
                let target = decimal(ack.strip_prefix('-').unwrap_or(&ack))?;
                // Sampled ACK 0 carries no deadline. Only a renewal allows
                // another OPEN in a later delta of the same time slot.
                let deadline = if ack == "0" { u64::MAX } else { target };
                if deadline <= self.tick || (private && !self.renewals()) {
                    return Err(format!("invalid transcript grant {ack} at {time}").into());
                }
                self.expected = Some(Expected::Open {
                    earliest: if renewal { self.tick } else { self.tick + 1 },
                    deadline,
                    private,
                });
            }
            Ok(ack)
        } else {
            if self.expected.is_some() {
                self.expected = Some(Expected::Drive(self.tick));
            }
            Ok(self.word(0)?.to_owned())
        }
    }
}

fn kind(fields: Option<&str>) -> u8 {
    match fields {
        None => 0,
        Some("RENEW") => 2,
        Some(_) => 1,
    }
}

fn split(frame: &str) -> (&str, Option<&str>) {
    frame
        .split_once(' ')
        .map_or((frame, None), |(t, bits)| (t, Some(bits)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn append_budget_counts_escaped_time_and_only_changed_words() -> Result<()> {
        let mut wire = Wire::default();
        wire.record_bounded("00 11", 2, "9000", 12)?;
        for (frame, reply, size) in [("20 11", "9000", 4), ("20", "101", 5)] {
            let limit = wire.bytes.len() + size;
            let before = wire.bytes.clone();
            assert!(wire.record_bounded(frame, 1, reply, limit - 1).is_err());
            assert_eq!(wire.bytes, before);
            wire.record_bounded(frame, 1, reply, limit)?;
            assert_eq!(wire.bytes.len(), limit);
        }
        let mut replay = Wire::from_bytes(wire.bytes);
        assert_eq!(replay.verify("00 11", 2, true)?, "9000");
        assert_eq!(replay.verify("20 11", 1, true)?, "9000");
        assert_eq!(replay.verify("20", 1, false)?, "101");
        Ok(())
    }

    #[test]
    fn renewal_verifies_kind_phase_spelling_and_terminator() -> Result<()> {
        let mut wire = Wire::default();
        wire.enable_renewals(false);
        wire.record("015 RENEW", 2, "-31")?;
        for (frame, ending, drive) in [
            ("015", 2, false),
            ("015 RENEW", 2, true),
            ("15 RENEW", 2, false),
            ("015 RENEW", 1, false),
        ] {
            assert!(Wire::from_bytes(wire.bytes.clone())
                .verify(frame, ending, drive)
                .is_err());
        }
        let mut replay = Wire::from_bytes(wire.bytes);
        assert_eq!(replay.verify("015 RENEW", 2, false)?, "-31");
        assert!(replay.done());
        Ok(())
    }

    #[test]
    fn tick_delta_fits_alongside_spelling_and_ending_flags() -> Result<()> {
        let mut wire = Wire::default();
        let max_delta = u64::MAX >> 3;
        assert!(wire.record(&(max_delta + 1).to_string(), 1, "0").is_err());
        let frame = format!("0{max_delta}");
        wire.record(&frame, 2, "1")?;
        let mut replay = Wire::from_bytes(wire.bytes);
        assert_eq!(replay.verify(&frame, 2, false)?, "1");
        assert!(replay.done());
        Ok(())
    }

    #[test]
    fn truncated_and_noncanonical_frames_do_not_supply_replies() -> Result<()> {
        let mut journal = Wire::default();
        journal.enable_renewals(false);
        journal.record("00", 1, "10xz")?;
        for n in 0..journal.bytes().len() {
            let mut wire = Wire::from_checkpoint(journal.bytes()[..n].to_vec());
            assert!(wire.verify("00", 1, false).is_err(), "cut {n}");
        }
        let mut unknown = journal.bytes;
        unknown[RENEW_V2.len()] = 3;
        assert!(Wire::from_checkpoint(unknown)
            .verify("00", 1, false)
            .is_err());
        for (bad, frame) in [
            (b"\x01\n".as_slice(), "0"),
            (b"\x81\x000\n", "0"),
            (b"\x05-0\n1\n", "-0"),
            (b"\x0501\n1\n", "01"),
            (b"\x00x\n", "0"),
        ] {
            let mut wire = Wire::from_checkpoint(bad.to_vec());
            assert!(wire.verify(frame, 1, false).is_err(), "{bad:?}");
        }
        for (frame, ending, reply) in [("+1", 1, "0"), ("0", 0, "0"), ("0", 1, "1\n2")] {
            assert!(Wire::default().record(frame, ending, reply).is_err());
        }
        Ok(())
    }

    #[test]
    fn checkpoint_enforces_grants_and_preserves_four_state_words() -> Result<()> {
        let replay = |frames: &[(&str, &str)]| -> Result<()> {
            let mut journal = Wire::default();
            journal.enable_renewals(false);
            for &(frame, reply) in frames {
                journal.record(frame, 1, reply)?;
            }
            let mut wire = Wire::from_checkpoint(journal.bytes);
            for &(frame, reply) in frames {
                let drive = matches!(split(frame).1, Some(bits) if bits != "RENEW");
                assert_eq!(wire.verify(frame, 1, drive)?, reply);
            }
            assert!(wire.done());
            Ok(())
        };
        replay(&[
            ("00", "z10x"),
            ("0 x01z", "-7"),
            ("7 RENEW", "10"),
            ("7", "z10x"),
            ("7 x01z", "10"),
        ])?;
        assert!(replay(&[("1", "0")]).is_err());
        assert!(replay(&[("0", "0"), ("1 1", "2")]).is_err());
        for (ack, next) in [
            ("2", "0"),
            ("2", "3"),
            ("2", "2 RENEW"),
            ("-2", "1 RENEW"),
            ("-0", "1"),
        ] {
            assert!(
                replay(&[("0", "0"), ("0 1", ack), (next, "3")]).is_err(),
                "{ack} {next}"
            );
        }
        Ok(())
    }
}
