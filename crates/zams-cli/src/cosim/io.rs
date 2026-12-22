//! Convert one participant's digital intent to its two physical conductances.
use crate::Result;
use std::io::{BufRead, Write};
use zams_api::{BoundaryChange, SvTick};
use zams_solve::Logic;

#[derive(Clone, Copy, Default)]
pub(super) enum DriveMode {
    #[default]
    PushPull,
    OpenDrain,
}

#[derive(Clone, Copy, Default)]
pub(super) enum XEnable {
    #[default]
    Uncertain,
    Drive,
    Release,
    Fatal,
}

#[derive(Clone, Copy, Default)]
pub(super) struct IoModel {
    /// The DUT exposes one wire. Its Z state supplies the enable.
    pub raw: bool,
    pub mode: DriveMode,
    pub active_low: bool,
    pub x_enable: XEnable,
}

impl IoModel {
    /// The scalar logic and strength consumed by ConnectModuleBridge.
    fn intent(self, out: Logic, oe: Logic) -> Result<(Logic, i8)> {
        use Logic::*;
        let strength = match oe {
            Low | High if (oe == Low) == self.active_low => 6,
            Low | High => 0,
            X | Z => match self.x_enable {
                XEnable::Uncertain => 3,
                XEnable::Drive => 6,
                XEnable::Release => 0,
                XEnable::Fatal => return Err("unknown output enable".into()),
            },
        };
        Ok(match (self.mode, out) {
            _ if strength == 0 => (Z, 0),
            (DriveMode::OpenDrain, High) => (Z, 0),
            (DriveMode::OpenDrain, Low) => (Low, strength),
            (DriveMode::OpenDrain, X | Z) => (Low, 3),
            (DriveMode::PushPull, X | Z) => (X, strength),
            (DriveMode::PushPull, value) => (value, strength),
        })
    }
}

pub(super) struct Participant {
    model: IoModel,
    pub out: usize,
    pub pad: usize,
    pub receiver: PadWatch,
    intent: (Logic, i8),
}

impl Participant {
    pub fn new(model: IoModel, out: usize, pad: usize, sense: usize) -> Self {
        Self {
            model,
            out,
            pad,
            receiver: PadWatch::new(sense),
            intent: (Logic::Z, 0),
        }
    }

    pub fn change(&mut self, drives: &[Option<Logic>]) -> Result<Option<BoundaryChange>> {
        let Some([Some(out), Some(oe), ..]) = drives.get(self.out..) else {
            return Err(format!("missing split-pad out/OE pair at slot {}", self.out).into());
        };
        // Raw wires derive OE from the resolved drive net. A mismatched
        // pair must not turn a release into an uncertain active driver.
        if self.model.raw {
            let expected = if *out == Logic::Z {
                Logic::Low
            } else {
                Logic::High
            };
            if *oe != expected {
                return Err("inconsistent raw inout drive and output enable".into());
            }
        }
        let intent = self.model.intent(*out, *oe)?;
        if self.intent == intent {
            return Ok(None);
        }
        self.intent = intent;
        let (value, strength) = intent;
        Ok(Some(BoundaryChange {
            slot: self.out.try_into()?,
            value: value.value(),
            strength: vec![(-strength, strength)],
            forced_bits: vec![],
        }))
    }
}

// Participants on one electrical node contribute to a single round trip.
#[derive(Default, Clone, Copy)]
pub(super) struct PadActivity {
    changed: bool,
    unattributed: bool,
}

impl PadActivity {
    pub fn drive_changed(&mut self, responded: bool) {
        self.changed = true;
        self.unattributed |= !responded;
    }
}

pub(super) struct PadWatch {
    pub sense: usize,
    pub(super) last_toggle: Option<(SvTick, Logic)>,
    pub(super) feedback_ticks: u64,
}

impl PadWatch {
    pub fn new(sense: usize) -> Self {
        Self {
            sense,
            last_toggle: None,
            feedback_ticks: 0,
        }
    }

    /// Only a sealed receiver flip can start the next round trip. Speculative
    /// predictions and changes of uncertain origin cannot extend it.
    pub fn sealed(
        &mut self,
        tick: SvTick,
        gap: &std::ops::RangeInclusive<u64>,
        activity: PadActivity,
        before: Logic,
        after: Logic,
    ) -> bool {
        let toggled = activity.changed
            && matches!(
                (before, after),
                (Logic::High, Logic::Low) | (Logic::Low, Logic::High)
            );
        // Accumulate elapsed simulation time. A fast 10 fs round trip is
        // adjacent too, but it contributes only 10 fs toward the 32 ps limit.
        let delta = self.last_toggle.and_then(|(last, level)| {
            tick.0
                .checked_sub(last.0)
                .filter(|&dt| level == before && gap.contains(&dt))
        });
        self.feedback_ticks = match delta {
            Some(dt) if toggled && !activity.unattributed => self.feedback_ticks + dt,
            _ => 0,
        };
        self.last_toggle = toggled.then_some((tick, after));
        self.feedback_ticks / gap.end() >= 32
    }
}

// Runner-core's V2 line format, specialized to a known host binding list.
// The CLI has no dependency on the standalone runner workspace. Check the
// negotiated layout before expanding any lengths supplied by the child.
pub(super) const PROTOCOL_V2: &str = "ZAMS_COSIM_RUNNER_V2";

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Binding {
    Logic(u32),
    Real,
    Norton,
}

pub(super) struct RunnerV2 {
    pub inputs: Vec<Binding>,
    pub outputs: Vec<Binding>,
    pub period: Option<u64>,
    pub stop: u64,
    pub udn: bool,
    pub logic_width: usize,
}

const MAX_LINE: usize = 64 * 1024 * 1024;
const FOUR_STATE: u8 = 1;
const REAL_PORTS: u8 = 2;
const NORTON_NET: u8 = 4;

fn write_frame(output: &mut impl Write, bytes: &[u8]) -> Result<()> {
    const HEX: &[u8] = b"0123456789abcdef";
    let mut line = Vec::with_capacity(PROTOCOL_V2.len() + 2 + 2 * bytes.len());
    line.extend(PROTOCOL_V2.as_bytes());
    line.push(b' ');
    for &byte in bytes {
        line.push(HEX[usize::from(byte >> 4)]);
        line.push(HEX[usize::from(byte & 15)]);
    }
    line.push(b'\n');
    output.write_all(&line)?;
    output.flush()?;
    Ok(())
}

fn read_frame(input: &mut impl BufRead, expected: &str) -> Result<Vec<u8>> {
    use std::io::Read;
    let mut line = Vec::new();
    input
        .take(MAX_LINE as u64 + 1)
        .read_until(b'\n', &mut line)?;
    if line.is_empty() {
        return Err(format!("V2 runner closed stdout (EOF awaiting {expected})").into());
    }
    if line.pop() != Some(b'\n') {
        return Err(format!("truncated or oversized V2 {expected} frame (missing LF)").into());
    }
    let hex = line
        .strip_prefix(PROTOCOL_V2.as_bytes())
        .and_then(|s| s.strip_prefix(b" "))
        .ok_or_else(|| format!("protocol mismatch: expected {PROTOCOL_V2} {expected} frame"))?;
    fn digit(c: u8) -> Result<u8> {
        match c {
            b'0'..=b'9' => Ok(c - b'0'),
            b'a'..=b'f' => Ok(c - b'a' + 10),
            _ => Err("expected lowercase hex in V2 frame".into()),
        }
    }
    let (pairs, tail) = hex.as_chunks::<2>();
    if !tail.is_empty() {
        return Err("truncated V2 hex byte".into());
    }
    pairs
        .iter()
        .map(|&[hi, lo]| Ok(digit(hi)? << 4 | digit(lo)?))
        .collect()
}

fn frame_size(bindings: &[Binding]) -> Result<usize> {
    let mut size = 1 + 8 + 4;
    for binding in bindings {
        size += match binding {
            Binding::Logic(0) => return Err("zero V2 logic width".into()),
            Binding::Logic(width) => 5 + 16 * width.div_ceil(64) as usize,
            Binding::Real => 9,
            Binding::Norton => 17,
        };
        if size > (MAX_LINE - PROTOCOL_V2.len() - 1) / 2 {
            return Err("V2 frame too large".into());
        }
    }
    Ok(size)
}

fn checked_word(bits: u64, conductance: bool) -> Result<u64> {
    let value = f64::from_bits(bits);
    if !value.is_finite() || (conductance && value < 0.) {
        return Err("expected finite V2 binary64 and nonnegative Norton conductance".into());
    }
    Ok(bits)
}

impl RunnerV2 {
    pub(super) fn negotiate(
        &self,
        input: &mut impl BufRead,
        output: &mut impl Write,
    ) -> Result<()> {
        let offer = read_frame(input, "capabilities")?;
        let &[b'C', flags] = offer.as_slice() else {
            return Err("expected V2 capabilities (truncated or invalid advertisement)".into());
        };
        if flags & !0x0f != 0 {
            return Err("unknown V2 capability".into());
        }
        frame_size(&self.inputs)?;
        frame_size(&self.outputs)?;
        let mut required = 0;
        for binding in self.inputs.iter().chain(&self.outputs) {
            required |= match binding {
                Binding::Logic(_) => FOUR_STATE,
                Binding::Real => REAL_PORTS,
                Binding::Norton => NORTON_NET,
            };
        }
        // As in BridgeV2::connect, let both peers see a missing feature.
        write_frame(output, &[b'R', required])?;
        for (bit, name) in [
            (FOUR_STATE, "four_state"),
            (REAL_PORTS, "real_ports"),
            (NORTON_NET, "norton_net"),
        ] {
            if required & !flags & bit != 0 {
                return Err(format!("V2 runner does not support {name}").into());
            }
        }
        Ok(())
    }

    pub(super) fn sense(&self, output: &mut impl Write, tick: u64, reply: &str) -> Result<()> {
        let mut fields = reply.split(' ');
        let logic = fields.next().unwrap();
        let has_logic = self.inputs.iter().any(|b| matches!(b, Binding::Logic(_)));
        let mut bits = match (has_logic, logic) {
            (false, "0") => "".bytes().rev(),
            (false, _) => return Err("invalid empty V2 sense placeholder".into()),
            _ => logic.bytes().rev(),
        };
        let mut frame = Vec::with_capacity(frame_size(&self.inputs)?);
        frame.push(b'S');
        frame.extend(tick.to_be_bytes());
        frame.extend(u32::try_from(self.inputs.len())?.to_be_bytes());
        for &binding in &self.inputs {
            match binding {
                Binding::Logic(width) => {
                    frame.push(b'L');
                    frame.extend(width.to_be_bytes());
                    let words = width.div_ceil(64) as usize;
                    let mut planes = vec![0u64; 2 * words];
                    for i in 0..width as usize {
                        let bit = bits.next().ok_or("short V2 sense vector")?;
                        if !b"01xz".contains(&bit) {
                            return Err("invalid four-state V2 sense bit".into());
                        }
                        let mask = 1 << (i % 64);
                        if matches!(bit, b'1' | b'x') {
                            planes[i / 64] |= mask;
                        }
                        if matches!(bit, b'x' | b'z') {
                            planes[words + i / 64] |= mask;
                        }
                    }
                    for word in planes {
                        frame.extend(word.to_be_bytes());
                    }
                }
                Binding::Real | Binding::Norton => {
                    let pair = binding == Binding::Norton;
                    frame.push(if pair { b'N' } else { b'R' });
                    for index in 0..=usize::from(pair) {
                        let text = fields.next().ok_or("missing V2 sense word")?;
                        if text.len() != 16 || !text.bytes().all(|b| b.is_ascii_hexdigit()) {
                            return Err("expected 16 hexadecimal digits for V2 sense word".into());
                        }
                        let word = u64::from_str_radix(text, 16)?;
                        frame.extend(checked_word(word, pair && index == 0)?.to_be_bytes());
                    }
                }
            }
        }
        if bits.next().is_some() || fields.next().is_some() {
            return Err("extra V2 sense data".into());
        }
        write_frame(output, &frame)
    }

    pub(super) fn drive_frame(&self, input: &mut impl BufRead, tick: u64) -> Result<String> {
        use std::fmt::Write;
        let frame = read_frame(input, "Drive")?;
        let mut data = frame.as_slice();
        fn take<const N: usize>(data: &mut &[u8]) -> Result<[u8; N]> {
            let (bytes, rest) = data
                .split_first_chunk::<N>()
                .ok_or("truncated V2 Drive frame")?;
            *data = rest;
            Ok(*bytes)
        }
        if take(&mut data)? != *b"D" {
            return Err("expected V2 Drive tag".into());
        }
        let actual = u64::from_be_bytes(take(&mut data)?);
        if actual != tick {
            return Err(format!("V2 Drive tick mismatch: expected {tick}, got {actual}").into());
        }
        if u32::from_be_bytes(take(&mut data)?) as usize != self.outputs.len() {
            return Err("V2 Drive port count mismatch".into());
        }
        let mut logic = Vec::new();
        let mut words = String::new();
        for &binding in &self.outputs {
            match (binding, take(&mut data)?) {
                (Binding::Logic(width), [b'L']) => {
                    if u32::from_be_bytes(take(&mut data)?) != width {
                        return Err("V2 Drive logic width mismatch".into());
                    }
                    let count = width.div_ceil(64) as usize;
                    let planes = data
                        .split_off(..16 * count)
                        .ok_or("truncated V2 logic planes")?;
                    let (mut aval, mut bval) = planes.split_at(8 * count);
                    for word in 0..count {
                        let a = u64::from_be_bytes(take(&mut aval)?);
                        let b = u64::from_be_bytes(take(&mut bval)?);
                        let used = (width as usize - 64 * word).min(64);
                        if used < 64 && (a | b) >> used != 0 {
                            return Err("nonzero V2 logic padding".into());
                        }
                        for i in 0..used {
                            let index = ((a >> i) & 1) | (((b >> i) & 1) << 1);
                            logic.push(b"01zx"[index as usize]);
                        }
                    }
                }
                (Binding::Real, [b'R']) | (Binding::Norton, [b'N']) => {
                    let pair = binding == Binding::Norton;
                    for index in 0..=usize::from(pair) {
                        let bits =
                            checked_word(u64::from_be_bytes(take(&mut data)?), pair && index == 0)?;
                        write!(words, " {bits:016x}")?;
                    }
                }
                _ => return Err("V2 Drive port type mismatch".into()),
            }
        }
        if !data.is_empty() {
            return Err("trailing V2 Drive bytes".into());
        }
        if logic.is_empty() {
            logic.push(b'0');
        }
        // Each split capture has the same packed width as the settled
        // logic. Reverse within each vector, preserving capture order.
        for vector in logic.chunks_mut(self.logic_width) {
            vector.reverse();
        }
        if logic.len() > self.logic_width {
            logic.insert(2 * self.logic_width, b' ');
            logic.insert(self.logic_width, b' ');
        }
        Ok(format!(
            "ZAMS_COSIM {tick} {}{words}\n",
            std::str::from_utf8(&logic)?
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use Logic::*;

    #[test]
    fn raw_tristate_checks_the_resolved_pair_before_changing_intent() -> Result<()> {
        let mut pad = Participant::new(
            IoModel {
                raw: true,
                ..Default::default()
            },
            0,
            0,
            0,
        );
        for invalid in [
            &[][..],
            &[None, Some(High)],
            &[Some(Low)],
            &[Some(Z), Some(High)],
            &[Some(X), Some(Low)],
        ] {
            assert!(pad.change(invalid).is_err());
        }
        for (out, oe, strength) in [(Low, High, 6), (X, High, 6), (Z, Low, 0)] {
            let bits = [Some(out), Some(oe)];
            let change = pad.change(&bits)?.unwrap();
            assert_eq!(Logic::from_value(&change.value)?, out);
            assert_eq!(change.strength, [(-strength, strength)]);
            assert!(pad.change(&bits)?.is_none());
        }
        Ok(())
    }

    #[test]
    fn active_low_open_drain_never_sources_a_high_level() -> Result<()> {
        let model = IoModel {
            active_low: true,
            mode: DriveMode::OpenDrain,
            ..Default::default()
        };
        for oe in [Low, High, X, Z] {
            assert_eq!(model.intent(High, oe)?, (Z, 0));
        }
        assert_eq!(model.intent(Low, Low)?, (Low, 6));
        assert_eq!(model.intent(Low, High)?, (Z, 0));
        assert_eq!(model.intent(Low, X)?, (Low, 3));
        assert_eq!(model.intent(Z, Low)?, (Low, 3));
        Ok(())
    }
}
