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

#[derive(Clone)]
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
    pub fn responded(self) -> bool {
        self.changed && !self.unattributed
    }
    pub fn drive_changed(&mut self, responded: bool) {
        self.changed = true;
        self.unattributed |= !responded;
    }
}

#[derive(Clone)]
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

// Runner-core's V4 line format, specialized to a known host binding list.
// The CLI has no dependency on the standalone runner workspace. Check the
// negotiated layout before expanding any lengths supplied by the child.
pub(super) const PROTOCOL_V4: &str = "ZAMS_COSIM_RUNNER_V4";

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Binding {
    Logic(u32),
    Real,
    Norton,
    Ee(u64),
}

#[derive(Clone, PartialEq, Eq)]
pub(super) struct RunnerV4 {
    pub ties: Vec<u8>, // LSB first, after the mapped logic bits.
    pub inputs: Vec<Binding>,
    pub offer: String,
    pub adc_indices: Option<[usize; 2]>,
    pub mapped_bits: usize,
    pub capture_bits: usize,
    pub outputs: Vec<Binding>,
    pub period: Option<u64>,
    pub stop: u64,
    pub udn: bool,
    pub logic_width: usize,
}

const MAX_LINE: usize = 64 * 1024 * 1024;
pub(super) const MAX_BINARY: usize = (MAX_LINE - PROTOCOL_V4.len() - 1) / 2;
fn write_frame(output: &mut impl Write, bytes: &[u8]) -> Result<()> {
    const HEX: &[u8] = b"0123456789abcdef";
    let mut line = Vec::with_capacity(PROTOCOL_V4.len() + 2 + 2 * bytes.len());
    line.extend(PROTOCOL_V4.as_bytes());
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

fn read_frame(input: &mut impl BufRead, expected: &str, bytes: usize) -> Result<Vec<u8>> {
    use std::io::Read;
    // Fixed layouts need never buffer an entire 64 MiB line. Even an
    // unterminated overrun is conclusive as soon as the LF slot is occupied.
    let limit = MAX_LINE.min(PROTOCOL_V4.len() + 1 + 2 * bytes.min(MAX_LINE));
    let mut line = Vec::new();
    input.take(limit as u64 + 1).read_until(b'\n', &mut line)?;
    if line.is_empty() {
        return Err(format!("V4 runner closed stdout (EOF awaiting {expected})").into());
    }
    if line.len() > limit && !line.ends_with(b"\n") {
        return Err(format!("oversized V4 {expected} frame (trailing bytes or missing LF)").into());
    }
    if line.pop() != Some(b'\n') {
        return Err(format!("truncated or oversized V4 {expected} frame (missing LF)").into());
    }
    let hex = line
        .strip_prefix(PROTOCOL_V4.as_bytes())
        .and_then(|s| s.strip_prefix(b" "))
        .ok_or_else(|| format!("protocol mismatch: expected {PROTOCOL_V4} {expected} frame"))?;
    fn digit(c: u8) -> Result<u8> {
        match c {
            b'0'..=b'9' => Ok(c - b'0'),
            b'a'..=b'f' => Ok(c - b'a' + 10),
            _ => Err("expected lowercase hex in V4 frame".into()),
        }
    }
    let (pairs, tail) = hex.as_chunks::<2>();
    if !tail.is_empty() {
        return Err("truncated V4 hex byte".into());
    }
    pairs
        .iter()
        .map(|&[hi, lo]| Ok(digit(hi)? << 4 | digit(lo)?))
        .collect()
}

pub(super) fn frame_size(bindings: &[Binding]) -> Result<usize> {
    let mut size = 1 + 8 + 4;
    for binding in bindings {
        size += match binding {
            Binding::Logic(0) => return Err("zero V4 logic width".into()),
            Binding::Logic(width) => 5 + 16 * width.div_ceil(64) as usize,
            Binding::Real => 9,
            Binding::Norton | Binding::Ee(_) => 41,
        };
        if size > MAX_BINARY {
            return Err("V4 frame too large".into());
        }
    }
    Ok(size)
}

fn checked_word(bits: u64, conductance: bool) -> Result<u64> {
    let value = f64::from_bits(bits);
    if !value.is_finite() || (conductance && value < 0.) {
        return Err("expected finite V4 binary64 and nonnegative Norton conductance".into());
    }
    Ok(bits)
}

fn take<const N: usize>(data: &mut &[u8]) -> Result<[u8; N]> {
    let (bytes, rest) = data
        .split_first_chunk::<N>()
        .ok_or("truncated V4 Drive frame")?;
    *data = rest;
    Ok(*bytes)
}

impl RunnerV4 {
    pub(super) fn multi_island(&self) -> bool {
        self.offer
            .split_ascii_whitespace()
            .nth(1)
            .and_then(|s| u8::from_str_radix(s, 16).ok())
            .is_some_and(|m| m & 16 != 0)
    }

    pub(super) fn negotiate(
        &self,
        input: &mut impl BufRead,
        output: &mut impl Write,
    ) -> Result<()> {
        use zams_cli::pdk_install::{hex, sha256_bytes};
        frame_size(&self.inputs)?;
        frame_size(&self.outputs)?;
        let digest = hex(&sha256_bytes(self.offer.as_bytes()));
        for expected in [&self.offer, &digest] {
            let mut line = Vec::new();
            std::io::Read::take(&mut *input, expected.len() as u64 + 2)
                .read_until(b'\n', &mut line)?;
            if line.pop() != Some(b'\n') || line != expected.as_bytes() {
                if expected == &self.offer && self.multi_island() {
                    return Err("runner protocol mismatch: multi-island requires a v0.24+ V4 runner (capability 0x10)".into());
                }
                return Err("runner protocol mismatch: V4 layout or digest".into());
            }
            if expected == &self.offer {
                writeln!(output, "{digest}")?;
                output.flush()?;
            }
        }
        Ok(())
    }
    pub(super) fn sense(&self, output: &mut impl Write, tick: u64, reply: &str) -> Result<()> {
        let mut frame = Vec::with_capacity(frame_size(&self.inputs)?);
        frame.push(b'S');
        frame.extend(tick.to_be_bytes());
        frame.extend(u32::try_from(self.inputs.len())?.to_be_bytes());
        self.sense_values(&mut frame, reply)?;
        write_frame(output, &frame)
    }

    pub(super) fn sense_values(&self, frame: &mut Vec<u8>, reply: &str) -> Result<()> {
        let mut fields = reply.split(' ');
        let logic = fields.next().unwrap();
        let width: usize = self
            .inputs
            .iter()
            .map(|b| match b {
                Binding::Logic(n) => *n as usize,
                _ => 0,
            })
            .sum();
        let has_logic = width > self.ties.len();
        let mut bits = match (has_logic, logic) {
            (false, "0") => "".bytes().rev(),
            (false, _) => return Err("invalid empty V4 sense placeholder".into()),
            _ => logic.bytes().rev(),
        }
        .chain(self.ties.iter().copied());
        for &binding in &self.inputs {
            match binding {
                Binding::Logic(width) => {
                    frame.push(b'L');
                    frame.extend(width.to_be_bytes());
                    let words = width.div_ceil(64) as usize;
                    let mut planes = vec![0u64; 2 * words];
                    for i in 0..width as usize {
                        let bit = bits.next().ok_or("short V4 sense vector")?;
                        if !b"01xz".contains(&bit) {
                            return Err("invalid four-state V4 sense bit".into());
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
                Binding::Ee(_) => return Err("EEnet Sense requires a voltage".into()),
                Binding::Real | Binding::Norton => {
                    let pair = binding != Binding::Real;
                    frame.push(if pair { b'N' } else { b'R' });
                    for index in 0..if pair { 5 } else { 1 } {
                        if pair && !matches!(index, 2 | 3) {
                            frame.extend([0; 8]);
                            continue;
                        }
                        let text = fields.next().ok_or("missing V4 sense word")?;
                        if text.len() != 16 || !text.bytes().all(|b| b.is_ascii_hexdigit()) {
                            return Err("expected 16 hexadecimal digits for V4 sense word".into());
                        }
                        let word = u64::from_str_radix(text, 16)?;

                        frame.extend(checked_word(word, pair && index != 3)?.to_be_bytes());
                    }
                }
            }
        }
        if bits.next().is_some() || fields.next().is_some() {
            return Err("extra V4 sense data".into());
        }
        Ok(())
    }

    pub(super) fn observe_count(&self) -> usize {
        self.offer
            .split_ascii_whitespace()
            .filter(|s| s.starts_with('#'))
            .count()
    }

    pub(super) fn resolve(&self, input: &mut impl BufRead) -> Result<Vec<Binding>> {
        let n = self.observe_count();
        if n == 0 {
            return Ok(vec![]);
        }
        Self::parse_resolve(&read_frame(input, "Resolve", 5 + 10 * n)?, n)
    }

    pub(super) fn parse_resolve(frame: &[u8], n: usize) -> Result<Vec<Binding>> {
        if frame.len() != 5 + 10 * n
            || frame[0] != b'P'
            || u32::from_be_bytes(frame[1..5].try_into()?) as usize != n
        {
            return Err("invalid V4 Resolve frame".into());
        }
        frame[5..]
            .as_chunks::<10>()
            .0
            .iter()
            .enumerate()
            .map(|(i, r)| {
                if u32::from_be_bytes(r[..4].try_into()?) as usize != i {
                    return Err("invalid V4 Resolve index".into());
                }
                let width = u32::from_be_bytes(r[6..].try_into()?);
                if r[4] != 0 {
                    let reason = match r[4] {
                        1 => "missing",
                        2 => "ambiguous",
                        3 => "array",
                        4 => "unsupported type",
                        _ => "bad status",
                    };
                    return Err(format!("observe.rtl[{i}]: {reason}").into());
                }
                match r[5] {
                    b'L' if width > 0 => Ok(Binding::Logic(width)),
                    b'R' if width == 64 => Ok(Binding::Real),
                    _ => Err("invalid V4 Resolve type or width".into()),
                }
            })
            .collect()
    }
    pub(super) fn drive_frame(
        &self,
        input: &mut impl BufRead,
        tick: u64,
        resolved: &[Binding],
    ) -> Result<String> {
        let limit = if resolved.is_empty() {
            frame_size(&self.outputs)?
        } else {
            MAX_LINE
        };
        let frame = read_frame(input, "Drive", limit)?;
        self.parse_drive(&frame, tick, resolved)
    }

    pub(super) fn parse_drive(
        &self,
        mut data: &[u8],
        tick: u64,
        resolved: &[Binding],
    ) -> Result<String> {
        if take(&mut data)? != *b"D" {
            return Err("expected V4 Drive tag".into());
        }
        let actual = u64::from_be_bytes(take(&mut data)?);
        if actual != tick {
            return Err(format!("V4 Drive tick mismatch: expected {tick}, got {actual}").into());
        }
        if u32::from_be_bytes(take(&mut data)?) as usize != self.outputs.len() {
            return Err("V4 Drive port count mismatch".into());
        }
        self.drive_values(data, tick, resolved)
    }

    pub(super) fn drive_values(
        &self,
        mut data: &[u8],
        tick: u64,
        resolved: &[Binding],
    ) -> Result<String> {
        use std::fmt::Write;
        let mut logic = Vec::new();
        let mut words = String::new();
        let mut adc = [String::new(), String::new()];
        let mut offset = 0;
        for (port, &binding) in self.outputs.iter().enumerate() {
            match (binding, take(&mut data)?) {
                (Binding::Logic(width), [b'L']) => {
                    if u32::from_be_bytes(take(&mut data)?) != width {
                        return Err("V4 Drive logic width mismatch".into());
                    }
                    let start = logic.len();
                    let count = width.div_ceil(64) as usize;
                    let planes = data
                        .split_off(..16 * count)
                        .ok_or("truncated V4 logic planes")?;
                    let (mut aval, mut bval) = planes.split_at(8 * count);
                    for word in 0..count {
                        let a = u64::from_be_bytes(take(&mut aval)?);
                        let b = u64::from_be_bytes(take(&mut bval)?);
                        let used = (width as usize - 64 * word).min(64);
                        if used < 64 && (a | b) >> used != 0 {
                            return Err("nonzero V4 logic padding".into());
                        }
                        for i in 0..used {
                            let index = ((a >> i) & 1) | (((b >> i) & 1) << 1);
                            logic.push(b"01zx"[index as usize]);
                        }
                    }
                    if let Some(indices) = self.adc_indices {
                        for (k, idx) in indices.into_iter().enumerate() {
                            if port == idx {
                                adc[k] = logic[start..]
                                    .iter()
                                    .rev()
                                    .map(|&b| char::from(b))
                                    .collect();
                            }
                        }
                        if offset >= self.mapped_bits {
                            logic.truncate(start);
                        }
                        offset += width as usize;
                        if offset == self.capture_bits {
                            offset = 0;
                        }
                    }
                }
                (Binding::Real, [b'R']) | (Binding::Norton | Binding::Ee(_), [b'N']) => {
                    let pair = binding != Binding::Real;
                    for index in 0..if pair { 5 } else { 1 } {
                        let bits = u64::from_be_bytes(take(&mut data)?);
                        if index == 4 && matches!(binding, Binding::Ee(cap) if bits != cap) {
                            return Err("COSIM-EE-CAP: runtime capacitance changed".into());
                        }
                        let bits = checked_word(bits, pair && index != 3)?;
                        if let Binding::Ee(_) = binding {
                            write!(words, " {bits:016x}")?;
                        } else if !pair || matches!(index, 2 | 3) {
                            write!(words, " {bits:016x}")?;
                        } else if f64::from_bits(bits) != 0. {
                            return Err(
                                "unexpected rail or COSIM-EE-CAP on absolute Norton pair".into()
                            );
                        }
                    }
                }
                _ => return Err("V4 Drive port type mismatch".into()),
            }
        }
        let mut obs = String::new();
        if !resolved.is_empty() {
            let [tag, flags] = take(&mut data)?;
            let n = u32::from_be_bytes(take(&mut data)?);
            if tag != b'O' || flags > 1 || n > 65536 {
                return Err("invalid V4 OBS section".into());
            }
            write!(obs, "ZAMS_COSIM_OBS {tick} {flags} {n}")?;
            let mut last = None;
            for _ in 0..n {
                let fs = u64::from_be_bytes(take(&mut data)?);
                let idx = u32::from_be_bytes(take(&mut data)?) as usize;
                if last.is_some_and(|prev| prev > (fs, idx)) {
                    return Err("unordered V4 OBS".into());
                }
                last = Some((fs, idx));
                write!(obs, " {fs}:{idx}:")?;
                match (resolved.get(idx), take(&mut data)?) {
                    (Some(Binding::Logic(width)), [b'L'])
                        if u32::from_be_bytes(take(&mut data)?) == *width =>
                    {
                        if *width as usize > MAX_LINE.saturating_sub(obs.len()) {
                            return Err("oversized V4 OBS".into());
                        }
                        let count = width.div_ceil(64) as usize;
                        let planes = data.split_off(..16 * count).ok_or("short V4 OBS planes")?;
                        let (mut a, mut b) = planes.split_at(8 * count);
                        let mut bits = Vec::new();
                        for word in 0..count {
                            let a = u64::from_be_bytes(take(&mut a)?);
                            let b = u64::from_be_bytes(take(&mut b)?);
                            let used = (*width as usize - 64 * word).min(64);
                            if used < 64 && (a | b) >> used != 0 {
                                return Err("nonzero V4 OBS padding".into());
                            }
                            for i in 0..used {
                                bits.push(
                                    b"01zx"[(((a >> i) & 1) | (((b >> i) & 1) << 1)) as usize],
                                );
                            }
                        }
                        obs.extend(bits.into_iter().rev().map(char::from));
                    }
                    (Some(Binding::Real), [b'R']) => write!(
                        obs,
                        "r{:016x}",
                        checked_word(u64::from_be_bytes(take(&mut data)?), false)?
                    )?,
                    _ => return Err("V4 OBS binding mismatch".into()),
                }
            }
            obs.push('\n');
        }
        if !data.is_empty() {
            return Err("trailing V4 Drive bytes".into());
        }
        if self.adc_indices.is_some() {
            write!(words, " {} {}", adc[0], adc[1])?;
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
            "{obs}ZAMS_COSIM {tick} {}{words}\n",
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

#[test]
fn shared_v3_golden() -> Result<()> {
    let cap = 1e-12_f64.to_bits();
    let host = RunnerV4 {
        ties: Vec::new(),
        inputs: vec![],
        outputs: vec![Binding::Logic(129), Binding::Ee(cap)],
        offer: String::new(),
        adc_indices: None,
        mapped_bits: 129,
        capture_bits: 129,
        logic_width: 129,
        stop: 42,
        period: None,
        udn: true,
    };
    let golden = include_bytes!("v4.golden");
    let line = host.drive_frame(&mut &golden[..], 42, &[])?;
    assert_eq!(line,format!("ZAMS_COSIM 42 x{}zx{} 3fd0000000000000 3fc0000000000000 3fe0000000000000 bff0000000000000 {cap:016x}\n","0".repeat(63),"0".repeat(63)));
    let mut changed = golden.to_vec();
    changed[golden.len() - 2] = b'0';
    assert!(host
        .drive_frame(&mut &changed[..], 42, &[])
        .unwrap_err()
        .to_string()
        .contains("COSIM-EE-CAP"));
    Ok(())
}
