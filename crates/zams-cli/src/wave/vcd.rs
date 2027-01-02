//! Streaming merge of a single cosim recording and its boundary event log.
use super::layout::{Layout, TraceLayout};
use crate::{cosim::Tick, Result};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader, BufWriter, Read, Write},
    path::Path,
};
use zams_api::{PhysTime, SvTick, HALF_TICK, ONE_TICK};
use zams_cli::{
    fst::{Decl, Kind, Writer},
    zwf::Reader,
};

pub(crate) fn pulse_limit(s: &str, quantum: Tick) -> Result<PhysTime> {
    let (mut digits, power) = zams_cli::numeric::picoseconds(s)
        .ok_or("--min-pulse-ps expects a nonnegative decimal width in ps")?;
    // Shift from ps to ticks before rounding to Q64.64. Values smaller
    // than one quantum still round up to one fractional tick.
    let point = power
        .saturating_add(digits.len() as i64)
        .saturating_add(i64::from(quantum.per_ps().ilog10()));
    if point > 20 {
        return Err("--min-pulse-ps exceeds the Q64.64 range".into());
    }
    if point < -20 {
        return Ok(PhysTime(1));
    }
    let point = if point <= 0 {
        digits.insert_str(0, &"0".repeat((1 - point) as usize));
        1
    } else {
        point as usize
    };
    if point > digits.len() {
        digits.push_str(&"0".repeat(point - digits.len()));
    }
    let (whole, frac) = digits.split_at(point);
    let whole: u64 = whole.parse()?;
    // Convert the decimal fraction by long division in base two. Round UP:
    // a representable width is below the decimal limit iff it is below this integer.
    let mut decimal: Vec<_> = frac.bytes().map(|b| b - b'0').collect();
    let mut q = u128::from(whole);
    for _ in 0..64 {
        let mut carry = 0;
        for digit in decimal.iter_mut().rev() {
            let twice = *digit * 2 + carry;
            *digit = twice % 10;
            carry = twice / 10;
        }
        q = (q << 1) | u128::from(carry);
    }
    Ok(PhysTime(
        q.checked_add(u128::from(decimal.iter().any(|&d| d != 0)))
            .ok_or("--min-pulse-ps exceeds the Q64.64 range")?,
    ))
}

// Keep the integer tick exact even beyond binary64's integer precision.
fn decimal_ticks(at: PhysTime) -> String {
    let mut text = (at.0 >> 64).to_string();
    let mut fraction = at.0 % ONE_TICK;
    if fraction != 0 {
        text.push('.');
        for _ in 0..20 {
            if fraction == 0 {
                break;
            }
            fraction *= 10;
            text.push(char::from(b'0' + (fraction >> 64) as u8));
            fraction %= ONE_TICK;
        }
    }
    text
}

fn femtoseconds(t: PhysTime, quantum: Tick) -> Result<u64> {
    let fraction = u128::from(t.0 as u64) * u128::from(quantum.fs());
    let lower = (t.0 >> 64) * u128::from(quantum.fs()) + (fraction >> 64);
    let rest = fraction % ONE_TICK;
    let up = rest > HALF_TICK || rest == HALF_TICK && lower % 2 == 1;
    (lower + u128::from(up))
        .try_into()
        .map_err(|_| "trace timestamp exceeds u64 femtoseconds".into())
}

pub(crate) fn sample_time(s: f64, quantum: Tick) -> Result<PhysTime> {
    let tick_sec = quantum.seconds();
    // Recover the whole tick when the seconds match the cosim recorder's
    // tick * tick_sec. The multiplication can land just below an exact boundary.
    // Once rounding seconds can lose a tick, find the first integer tick
    // that could have produced this sample and require a unique preimage.
    if s >= (1_u64 << 51) as f64 * tick_sec {
        let mut low = 0_u64;
        let mut high = u64::MAX;
        while low < high {
            let mid = low + (high - low) / 2;
            if (mid as f64) * tick_sec < s {
                low = mid + 1;
            } else {
                high = mid;
            }
        }
        if low as f64 * tick_sec == s {
            if low == u64::MAX || (low + 1) as f64 * tick_sec == s {
                return Err(
                    "trace timestamp precision loss: multiple ticks map to the same XWF2 time"
                        .into(),
                );
            }
            return Ok(PhysTime::at(SvTick(low)));
        }
    }
    let ticks = (s / tick_sec).round();
    if ticks >= 0. && ticks < ONE_TICK as f64 && ticks * tick_sec == s {
        return Ok(PhysTime::at(SvTick(ticks as u64)));
    }
    // Decimal samples and window bounds round only once. Require an exact
    // round trip before snapping either to an integral tick.
    if let Some(tick) = quantum.decimal_tick(s) {
        return Ok(PhysTime::at(SvTick(tick)));
    }
    // Recover exact fractional edges too, e.g. 62.5 fs = 1/16 ps.
    // Only the power-of-two factor of the half-fs count per tick can
    // divide a Q64.64 tick exactly. Require the same decimal round trip.
    let bits = (2 * quantum.fs()).trailing_zeros();
    if let Some(units) = quantum.decimal_tick(s * (1_u64 << bits) as f64) {
        if units < 1 << 52 {
            return Ok(PhysTime(u128::from(units) << (64 - bits)));
        }
    }
    quantum
        .fractional_time(s)
        .ok_or_else(|| "trace timestamp outside Q64.64 range".into())
}

#[derive(Clone, Copy, PartialEq)]
enum Direction {
    Host,
    A2d,
    D2a,
}

struct Event {
    at: PhysTime,
    col: usize,
    value: Value,
    direction: Direction,
}

pub(super) struct Events {
    strict: bool,
    input: BufReader<File>,
    line: String,
    previous: PhysTime,
    number: usize,
}

impl Events {
    fn read_line(&mut self, limit: u64) -> Result<bool> {
        self.line.clear();
        let n = self
            .input
            .by_ref()
            .take(limit + 1)
            .read_line(&mut self.line)?;
        if n == 0 {
            return Ok(false);
        }
        self.number += 1;
        if n as u64 > limit {
            return Err(format!("oversized cosim event at line {}", self.number).into());
        }
        if self.line.ends_with('\n') {
            self.line.pop();
            if !self.strict && self.line.ends_with('\r') {
                self.line.pop();
            }
        } else if self.strict {
            return Err(format!("unterminated cosim event at line {}", self.number).into());
        }
        Ok(true)
    }

    pub(super) fn open(event_file: &Path, strict: bool) -> Result<(Self, Tick)> {
        let mut events = Events {
            strict,
            input: BufReader::new(crate::source_text::open_input_file(event_file)?),
            line: String::new(),
            previous: PhysTime(0),
            number: 0,
        };
        // Windows editors may prepend a UTF-8 BOM before the header or first event.
        if events.input.fill_buf()?.starts_with(b"\xef\xbb\xbf") {
            if strict {
                return Err("unexpected BOM in event log".into());
            }
            events.input.consume(3);
        }
        // A headerless recording uses the original 1 ps wire format.
        let quantum = if events.input.fill_buf()?.first() == Some(&b'#') {
            events.read_line(32)?;
            match events.line.as_str() {
                "#tick_fs=1" => Tick::Fs1,
                "#tick_fs=10" => Tick::Fs10,
                "#tick_fs=100" => Tick::Fs100,
                "#tick_fs=1000" => Tick::Ps,
                _ => return Err("invalid cosim tick_fs header".into()),
            }
        } else {
            Tick::Ps
        };

        Ok((events, quantum))
    }
    pub(super) fn record(&mut self) -> Result<Option<(PhysTime, &'static str, &str, String)>> {
        let Some((at, pin, dir, value)) = self.read()? else {
            return Ok(None);
        };
        let source = match (dir, value) {
            (Direction::Host, _) => "host",
            (Direction::A2d, Value::Bit(_)) => "a2d",
            (Direction::D2a, Value::Bit(_)) => "d2a",
            (Direction::A2d, Value::Real(_)) => "a2d_real",
            (Direction::D2a, Value::Real(_)) => "d2a_real",
        };
        Ok(Some((
            at,
            source,
            pin,
            match value {
                Value::Bit(b) => b.to_string(),
                Value::Real(v) => format!("{v:016x}"),
            },
        )))
    }

    fn next(&mut self, pins: &BTreeMap<&str, usize>) -> Result<Option<Event>> {
        let number = self.number + 1;
        let Some((at, pin, direction, value)) = self.read()? else {
            return Ok(None);
        };
        let col = *pins
            .get(pin)
            .ok_or_else(|| format!("unknown boundary pin {pin:?} at line {number}"))?;
        Ok(Some(Event {
            at,
            col,
            value,
            direction,
        }))
    }
    fn read(&mut self) -> Result<Option<(PhysTime, &str, Direction, Value)>> {
        // A pin fits in the 16 MiB XWF2 schema. Allow room for the tick,
        // fractional word, direction, value and separators as well.
        if !self.read_line((16 << 20) + 128)? {
            return Ok(None);
        }
        let invalid = || format!("invalid cosim event at line {}", self.number);
        let mut fields = self.line.split('\t');
        let (tick, frac) = fields
            .next()
            .and_then(|s| s.split_once('.'))
            .ok_or_else(invalid)?;
        if !tick.bytes().all(|b| b.is_ascii_digit())
            || frac.len() != 16
            || !frac.bytes().all(|b| b.is_ascii_hexdigit())
        {
            return Err(invalid().into());
        }
        let at = PhysTime::from_tick_and_frac(
            tick.parse().map_err(|_| invalid())?,
            u64::from_str_radix(frac, 16)?,
        );
        if at < self.previous {
            return Err(format!("event time moved backwards at line {}", self.number).into());
        }
        self.previous = at;
        let (direction, real) = match fields.next() {
            Some("host") if at.0 as u64 == 0 => (Direction::Host, false),
            Some("a2d") => (Direction::A2d, false),
            Some("a2d_real") => (Direction::A2d, true),
            Some("d2a") if at.0 as u64 == 0 => (Direction::D2a, false),
            Some("d2a_real") if at.0 as u64 == 0 => (Direction::D2a, true),
            _ => return Err(invalid().into()),
        };
        let pin = fields.next().ok_or_else(invalid)?;
        if pin.trim().is_empty()
            || pin.contains(char::is_control)
            || pin.contains('\u{feff}')
            || self.strict && pin.contains(char::is_whitespace)
        {
            return Err(invalid().into());
        }
        let value = match fields.next() {
            Some(s) if real => {
                let bits = crate::cosim::rnm::hex64(s)?;
                if !f64::from_bits(bits).is_finite() {
                    return Err(invalid().into());
                }
                Value::Real(bits)
            }
            Some(s @ ("0" | "1" | "x" | "z")) => Value::Bit(char::from(s.as_bytes()[0])),
            _ => return Err(invalid().into()),
        };
        if fields.next().is_some() {
            return Err(invalid().into());
        }
        Ok(Some((at, pin, direction, value)))
    }
}

#[derive(Default)]
struct Pulses {
    narrowest: Option<PhysTime>,
    violations: u64,
    examples: Vec<String>,
}
impl Pulses {
    fn verdict(self, limit: PhysTime, tick: Tick) {
        use crate::{outcome, Exit};
        let exit = if self.violations != 0 {
            Exit::Fail
        } else if self.narrowest.is_none() {
            Exit::Inconclusive
        } else {
            Exit::Ok
        };
        let mut check = outcome::Check::new("min_pulse", "min_pulse", exit);
        check.unit = Some("s");
        check.value = self
            .narrowest
            .map(|t| t.diff_sec(PhysTime(0), tick.seconds()));
        check.min = Some(limit.diff_sec(PhysTime(0), tick.seconds()));
        check.margin = self.narrowest.map(|t| t.diff_sec(limit, tick.seconds()));
        if self.narrowest.is_none() {
            check.reason = Some("no complete pulse".into());
        }
        outcome::field("pulse_violations", self.violations.to_string());
        outcome::field(
            "pulse_examples",
            format!("[{}]", crate::quoted_list(&self.examples)),
        );
        for msg in self.examples {
            let _ = writeln!(std::io::stderr(), "{msg}");
        }
        outcome::check(check);
    }
}

#[derive(Default)]
struct Pin {
    direction: Option<Direction>,
    value: Option<Value>,
    level: Option<char>,
    edge: Option<PhysTime>,
}

impl Pin {
    fn change(
        &mut self,
        e: &Event,
        name: &str,
        limit: Option<PhysTime>,
        quantum: Tick,
        pulses: &mut Pulses,
    ) -> Result<()> {
        // A delayed voltage recording can start after several pulses.
        // The first transition cannot stand in for the initial level.
        if self.value.is_none() && e.at.0 != 0 {
            return Err(format!("missing initial event for {name} at time zero").into());
        }
        if self
            .direction
            .replace(e.direction)
            .is_some_and(|d| d != e.direction)
        {
            return Err(format!("event direction changed for {name}").into());
        }
        // Keep X in the trace and sample check. A receiver crossing the
        // threshold band completes an edge only at the opposite known level.
        self.value = Some(e.value);
        let level = match e.value {
            Value::Bit('x') if e.direction == Direction::A2d => return Ok(()),
            Value::Bit(bit @ ('0' | '1')) => Some(bit),
            _ => None,
        };
        if let (Some(old), Some(new)) = (self.level, level) {
            if old == new {
                return Ok(());
            }
            if let (Some(start), Some(limit)) = (self.edge, limit) {
                let width = PhysTime(e.at.0 - start.0);
                pulses.narrowest = Some(pulses.narrowest.map_or(width, |v| v.min(width)));
                if width < limit {
                    pulses.violations += 1;
                    if pulses.examples.len() < 20 {
                        let polarity = if old == '1' { "high" } else { "low" };
                        pulses.examples.push(format!("{name} {polarity} pulse below --min-pulse-ps from {} to {} ({} fs ticks)",decimal_ticks(start),decimal_ticks(e.at),quantum.fs()));
                    }
                }
            }
            self.edge = Some(e.at);
        } else {
            self.edge = None;
        }
        self.level = level;
        Ok(())
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Value {
    Bit(char),
    Real(u64),
}

impl Value {
    fn sample(self) -> f64 {
        match self {
            Self::Bit('0') => 0.,
            Self::Bit('1') => 1.,
            Self::Bit('x') => 2.,
            Self::Bit(_) => 3.,
            Self::Real(bits) => f64::from_bits(bits),
        }
    }
}

pub(crate) struct Outputs<'a> {
    pub vcd: Option<&'a mut dyn Write>,
    pub fst: Option<BufWriter<File>>,
    pub complete: bool,
}

struct Vcd<'a> {
    out: &'a mut dyn Write,
    stamp: Option<u64>,
}

impl Vcd<'_> {
    fn time(&mut self, fs: u64) -> Result<()> {
        if self.stamp.is_some_and(|last| fs < last) {
            return Err("VCD timestamp moved backwards".into());
        }
        if self.stamp != Some(fs) {
            writeln!(self.out, "#{fs}")?;
            self.stamp = Some(fs);
        }
        Ok(())
    }
}

type Fst = Writer<BufWriter<File>>;

struct Bus {
    id: usize,
    bits: Vec<u8>,
    dirty: bool,
}

impl Bus {
    fn emit(
        &self,
        fs: u64,
        handle: usize,
        vcd: &mut Option<Vcd>,
        fst: &mut Option<Fst>,
    ) -> Result<()> {
        if let Some(vcd) = vcd {
            vcd.time(fs)?;
            vcd.out.write_all(b"b")?;
            vcd.out.write_all(&self.bits)?;
            writeln!(vcd.out, " s{}", self.id)?;
        }
        if let Some(fst) = fst {
            fst.change_vector_at(fs, handle, &self.bits)?;
        }
        Ok(())
    }
}

struct Sinks<'a> {
    vcd: Option<Vcd<'a>>,
    fst: Option<Fst>,
    targets: Vec<(usize, usize)>, // source column -> handle and MSB-first offset
    buses: Vec<Option<Bus>>,
    pending: Vec<usize>,
}

impl<'a> Sinks<'a> {
    fn new(outputs: Outputs<'a>, layout: Layout, columns: usize) -> Result<Self> {
        let mut targets = vec![(0, 0); columns];
        let mut buses = Vec::with_capacity(layout.vars.len());
        for (handle, var) in layout.vars.iter().enumerate() {
            for (offset, &col) in var.cols.iter().enumerate() {
                targets[col] = (handle, offset);
            }
            buses.push(matches!(var.kind, Kind::Vector(_)).then(|| Bus {
                id: var.id,
                bits: vec![b'x'; var.cols.len()],
                dirty: false,
            }));
        }
        let mut vcd = outputs.vcd;
        if let Some(out) = &mut vcd {
            writeln!(out, "$timescale 1fs $end")?;
            let mut vars = layout.vars.iter();
            let mut names = BTreeSet::new();
            for decl in layout.declarations("cosim") {
                match decl {
                    Decl::Scope(name) => {
                        names.clear();
                        writeln!(out, "$scope module {name} $end")?;
                    }
                    Decl::Upscope => writeln!(out, "$upscope $end")?,
                    Decl::Var(name, kind) => {
                        // Packing d(q[1]) and d(q[0]) can collide with a
                        // literal d(q[1:0]) in the same scope.
                        if !names.insert(name) {
                            return Err(format!("duplicate VCD variable {name:?}").into());
                        }
                        let (ty, width) = match kind {
                            Kind::Real => ("real", 64),
                            Kind::Wire => ("wire", 1),
                            Kind::Vector(width) => ("wire", width),
                        };
                        let id = vars.next().unwrap().id;
                        writeln!(out, "$var {ty} {width} s{id} \\{name} $end")?;
                    }
                }
            }
            writeln!(out, "$enddefinitions $end")?;
        }
        let fst = outputs
            .fst
            .map(|out| Writer::new_scoped(out, layout.declarations("zams")))
            .transpose()?;
        Ok(Self {
            vcd: vcd.map(|out| Vcd { out, stamp: None }),
            fst,
            targets,
            buses,
            pending: Vec::new(),
        })
    }

    fn time(&mut self, fs: u64) -> Result<()> {
        if let Some(vcd) = &mut self.vcd {
            vcd.time(fs)?;
        }
        if let Some(fst) = &mut self.fst {
            fst.time(fs)?;
        }
        Ok(())
    }

    // Group by physical timestamp before rounding to the file timescale.
    // Distinct sub-femtosecond pulses must survive even if their stamps coincide.
    fn flush_buses(&mut self, fs: u64) -> Result<()> {
        for handle in self.pending.drain(..) {
            let bus = self.buses[handle].as_mut().unwrap();
            bus.emit(fs, handle, &mut self.vcd, &mut self.fst)?;
            bus.dirty = false;
        }
        Ok(())
    }

    fn change(&mut self, fs: u64, col: usize, value: Value) -> Result<()> {
        let (handle, offset) = self.targets[col];
        if let Some(bus) = &mut self.buses[handle] {
            let Value::Bit(bit) = value else {
                return Err("real value on digital bus".into());
            };
            bus.bits[offset] = bit as u8;
            if !bus.dirty {
                self.pending.push(handle);
                bus.dirty = true;
            }
        } else {
            if let Some(vcd) = &mut self.vcd {
                vcd.time(fs)?;
                match value {
                    Value::Bit(bit) => writeln!(vcd.out, "{bit}s{col}")?,
                    Value::Real(bits) => writeln!(vcd.out, "r{:e} s{col}", f64::from_bits(bits))?,
                }
            }
            if let Some(fst) = &mut self.fst {
                fst.change_at(fs, handle, value.sample())?;
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<()> {
        if let Some(vcd) = self.vcd {
            vcd.out.flush()?;
        }
        if let Some(fst) = self.fst {
            fst.finish()?;
        }
        Ok(())
    }
}

// Seed a clipped trace with the last known value of each selected signal.
// Consume and check events in physical order even when several project to one fs.
struct Trace<'a> {
    quantum: Tick,
    sinks: Sinks<'a>,
    start: PhysTime,
    end: PhysTime,
    stamp: Option<PhysTime>,
    values: Vec<Option<(Value, PhysTime)>>,
}

impl Trace<'_> {
    fn advance(&mut self, at: PhysTime) -> Result<()> {
        let previous = self.stamp.replace(at);
        if previous.is_none() {
            let fs = femtoseconds(self.start, self.quantum)?;
            self.sinks.time(fs)?;
            for (col, v) in self.values.iter().enumerate() {
                if let Some((value, _)) = v {
                    self.sinks.change(fs, col, *value)?;
                }
            }
        }
        let previous = previous.unwrap_or(self.start);
        if at != previous && !self.sinks.pending.is_empty() {
            self.sinks
                .flush_buses(femtoseconds(previous, self.quantum)?)?;
        }
        Ok(())
    }

    fn anchor(&mut self, prev: PhysTime, col: usize, next: f64) -> Result<()> {
        if let Some((Value::Real(bits), changed)) = self.values[col] {
            if changed < prev && bits != next.to_bits() {
                self.advance(prev)?;
                if let Some(fst) = &mut self.sinks.fst {
                    fst.change_at(
                        femtoseconds(prev, self.quantum)?,
                        self.sinks.targets[col].0,
                        f64::from_bits(bits),
                    )?;
                }
            }
        }
        Ok(())
    }

    fn change(&mut self, at: PhysTime, col: usize, v: Value) -> Result<()> {
        if at <= self.end && self.values[col].map(|(old, _)| old) != Some(v) {
            if at >= self.start {
                self.advance(at)?;
                self.sinks.change(femtoseconds(at, self.quantum)?, col, v)?;
            }
            self.values[col] = Some((v, at));
        }
        Ok(())
    }
}

struct Signals<'a> {
    pulses: Pulses,
    quantum: Tick,
    labels: &'a [String],
    selected: Vec<bool>,
    pins: BTreeMap<&'a str, usize>,
    states: Vec<Option<Pin>>,
    read: Vec<usize>,
    voltages: Vec<(usize, usize)>, // batch index and waveform column
}

impl<'a> Signals<'a> {
    fn declare(
        labels: &'a [String],
        quantum: Tick,
        time: usize,
        cols: &[usize],
        tracing: bool,
    ) -> Result<Self> {
        let mut selected = vec![false; labels.len()];
        for &col in cols {
            selected[col] = col > time;
        }
        let mut signals = Self {
            pulses: Default::default(),
            quantum,
            labels,
            selected,
            pins: BTreeMap::new(),
            states: (0..labels.len()).map(|_| None).collect(),
            read: vec![time],
            voltages: Vec::new(),
        };
        for (col, label) in labels.iter().enumerate().skip(time + 1) {
            let Some((kind, pin)) = label
                .strip_suffix(')')
                .and_then(|s| s.split_once('('))
                .filter(|(k, name)| matches!(*k, "v" | "d" | "r") && !name.trim().is_empty())
            else {
                return Err(format!("unexpected cosim waveform column {label:?}").into());
            };
            if kind != "v" {
                if signals.pins.insert(pin, col).is_some() {
                    return Err(format!("duplicate boundary pin {pin:?}").into());
                }
                signals.states[col] = Some(Pin::default());
                signals.read.push(col); // Check the sidecar against all settled boundary samples.
            } else if signals.selected[col] && tracing {
                signals.voltages.push((signals.read.len(), col));
                signals.read.push(col);
            }
        }
        if signals.pins.is_empty() && !tracing {
            return Err("pulse checking requires boundary pins".into());
        }
        if !signals.selected.iter().any(|&s| s) {
            return Err("trace requires a selected signal".into());
        }
        Ok(signals)
    }

    fn event(
        &mut self,
        event: &Event,
        limit: Option<PhysTime>,
        trace: &mut Option<Trace>,
    ) -> Result<()> {
        let col = event.col;
        if matches!(event.value, Value::Real(_)) != self.labels[col].starts_with("r(") {
            return Err(format!("event type disagrees with {}", self.labels[col]).into());
        }
        self.states[col].as_mut().unwrap().change(
            event,
            &self.labels[col],
            limit.filter(|_| self.selected[col]),
            self.quantum,
            &mut self.pulses,
        )?;
        if let Some(t) = trace.as_mut().filter(|_| self.selected[col]) {
            t.change(event.at, col, event.value)?;
        }
        Ok(())
    }

    fn sample(
        &self,
        col: usize,
        value: f64,
        at: PhysTime,
        trace: &mut Option<Trace>,
    ) -> Result<()> {
        if let Some(pin) = &self.states[col] {
            let expected = pin
                .value
                .ok_or_else(|| format!("missing initial event for {}", self.labels[col]))?
                .sample();
            if value.to_bits() != expected.to_bits() {
                return Err(format!(
                    "event log disagrees with {} at {}.{:016x} ({} fs ticks)",
                    self.labels[col],
                    at.0 >> 64,
                    at.0 as u64,
                    self.quantum.fs()
                )
                .into());
            }
        } else if let Some(t) = trace {
            if !value.is_finite() {
                return Err(format!("nonfinite cosim voltage in {}", self.labels[col]).into());
            }
            t.change(at, col, Value::Real(value.to_bits()))?;
        }
        Ok(())
    }
}

pub(crate) fn export(
    outputs: Outputs,
    r: &mut Reader<File>,
    cols: &[usize],
    event_file: &Path,
    limit: Option<&str>,
    window: (Option<f64>, Option<f64>),
) -> Result<()> {
    export_with_layout(
        outputs,
        r,
        cols,
        event_file,
        limit,
        window,
        TraceLayout::default(),
    )
}

pub(super) fn export_with_layout(
    outputs: Outputs,
    r: &mut Reader<File>,
    cols: &[usize],
    event_file: &Path,
    limit: Option<&str>,
    window: (Option<f64>, Option<f64>),
    layout: TraceLayout,
) -> Result<()> {
    if r.run_count() != 1 || r.rows() == 0 {
        return Err("unified trace requires a single nonempty cosim run".into());
    }
    let (mut events, quantum) = Events::open(event_file, false)?;
    let limit = limit.map(|s| pulse_limit(s, quantum)).transpose()?;
    let labels = r.labels().to_vec();
    let start = sample_time(window.0.unwrap_or(0.).max(0.), quantum)?;
    let end = window
        .1
        .map(|s| sample_time(s, quantum))
        .transpose()?
        .unwrap_or(PhysTime(u128::MAX));
    if start > end {
        return Err("trace start exceeds end".into());
    }
    let complete = outputs.complete;
    let pwl = outputs.fst.is_some();
    let tracing = pwl || outputs.vcd.is_some();
    let mut signals = Signals::declare(&labels, quantum, r.time_column()?, cols, tracing)?;
    let mut trace = if tracing {
        let selected = (0..labels.len()).filter(|&col| signals.selected[col]);
        let sinks = Sinks::new(outputs, layout.build(&labels, selected)?, labels.len())?;
        Some(Trace {
            quantum,
            sinks,
            start,
            end,
            stamp: None,
            values: vec![None; labels.len()],
        })
    } else {
        None
    };
    let mut next = events.next(&signals.pins)?;
    let mut previous = None;
    let mut after_edge = false;
    let mut first = 0;
    while first < r.rows() {
        let end = r
            .block_end(first)
            .min(first + ((1 << 20) / signals.read.len()).max(1) as u64);
        // Look ahead one timestamp so a pair split across storage blocks
        // consumes its coincident events only on the settled row.
        let batch = signals
            .read
            .iter()
            .map(|&c| {
                let extra = u64::from(c == signals.read[0] && end < r.rows());
                r.samples(c, first..end + extra)
            })
            .collect::<std::io::Result<Vec<_>>>()?;
        for (i, &sec) in batch[0][..(end - first) as usize].iter().enumerate() {
            let at = sample_time(sec, quantum)?;
            let before_edge = batch[0].get(i + 1) == Some(&sec);
            if (!after_edge && previous.is_some_and(|p| at <= p))
                || (before_edge && (after_edge || at.0 == 0))
            {
                return Err("cosim row times must increase except for paired jump samples".into());
            }
            // TSTART clips the recording, but the boundary log still starts
            // at zero. Replay that prefix for initial values and pulse widths
            // without publishing changes before the first voltage sample.
            if let (None, Some(t)) = (previous, trace.as_mut()) {
                t.start = t.start.max(at);
            }
            after_edge = before_edge;
            // Before consuming intervening edges, anchor the last flat voltage
            // sample before a slope. A boundary event is never a voltage sample.
            if let (Some(prev), Some(t)) = (previous, trace.as_mut()) {
                if pwl && prev > t.start && at <= t.end {
                    for &(index, col) in &signals.voltages {
                        t.anchor(prev, col, batch[index][i])?;
                    }
                }
            }
            previous = Some(at);
            while let Some(event) = next
                .as_ref()
                .filter(|e| e.at < at || (!before_edge && e.at == at))
            {
                signals.event(event, limit, &mut trace)?;
                next = events.next(&signals.pins)?;
            }
            for (&col, data) in signals.read[1..].iter().zip(&batch[1..]) {
                signals.sample(col, data[i], at, &mut trace)?;
            }
        }
        first = end;
    }
    // OPEN can publish a crossing before the DUT stops without a DRIVE.
    // For interrupted runs only, end traces and pulse checks at the last
    // recorded row. Keep the raw event log for diagnosis.
    if complete && next.is_some() {
        return Err("boundary event after the final waveform row".into());
    }
    if let Some(mut t) = trace {
        let last = t.end.min(previous.unwrap());
        if t.start <= last {
            t.advance(last)?;
            let fs = femtoseconds(last, quantum)?;
            t.sinks.flush_buses(fs)?;
            t.sinks.time(fs)?;
        }
        t.sinks.finish()?;
    }
    if let Some(limit) = limit {
        signals.pulses.verdict(limit, quantum);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::PS;

    #[test]
    fn scaled_pulse_widths_preserve_directed_rounding() -> Result<()> {
        for literal in ["1", "1000m", "1ps", ".001ns", "1e3fs"] {
            assert_eq!(pulse_limit(literal, Tick::Fs10)?.0, 100 * ONE_TICK);
        }
        assert_eq!(
            pulse_limit("1000.0000000000000000001m", Tick::Ps)?.0,
            ONE_TICK + 1
        );
        assert_eq!(pulse_limit("1e-500", Tick::Ps)?.0, 1);
        assert!(pulse_limit("1e500", Tick::Ps).is_err());
        Ok(())
    }

    #[test]
    fn fractional_samples_preserve_tick_sides_and_half_fs_ties() -> Result<()> {
        let edge = PhysTime(ONE_TICK / 16);
        let sec = 62.5e-15_f64;
        assert!(sample_time(sec.next_down(), Tick::Ps)? < edge);
        assert_eq!(sample_time(sec, Tick::Ps)?, edge);
        assert!(sample_time(sec.next_up(), Tick::Ps)? > edge);
        assert_eq!(femtoseconds(edge, Tick::Ps)?, 62);
        assert_eq!(
            femtoseconds(sample_time(187.5e-15, Tick::Ps)?, Tick::Ps)?,
            188
        );
        // Multiplying these binary64 samples by the tick frequency first
        // pushes them onto or across the wrong side of a half-fs boundary.
        for (quantum, seconds, fs) in [
            (Tick::Ps, 2.45e-14, 24),
            (Tick::Fs100, 2.55e-14, 25),
            (Tick::Fs10, 2.45e-14, 24),
        ] {
            assert_eq!(femtoseconds(sample_time(seconds, quantum)?, quantum)?, fs);
        }
        for invalid in [-1., f64::INFINITY, f64::NAN, 18447.] {
            assert!(sample_time(invalid, Tick::Fs1).is_err());
        }
        Ok(())
    }

    #[test]
    fn sampled_seconds_must_identify_a_unique_tick() {
        let first = 1_u64 << 53;
        assert_eq!(first as f64 * PS, (first + 1) as f64 * PS);
        assert!(sample_time((first + 1) as f64 * PS, Tick::Ps)
            .unwrap_err()
            .to_string()
            .contains("precision loss"));
        // Below 2^53, division can also round to the wrong integer even
        // though multiplication maps just one tick to these seconds.
        let tick = (1_u64 << 52) - 15;
        let seconds = tick as f64 * PS;
        assert_eq!(
            sample_time(seconds, Tick::Ps).unwrap(),
            PhysTime::at(SvTick(tick))
        );
        let unique = first + 2;
        assert_eq!(
            sample_time(unique as f64 * PS, Tick::Ps).unwrap(),
            PhysTime::at(SvTick(unique))
        );
    }
}
