//! Isolation acts on the digital side of an interface element. Keep raw
//! receiver latches across settlement and journal the raw exchange. Neither
//! an analog guard publication nor an unchanged DRIVE can bypass a cell.
use super::*;
use crate::cosim::{digit, EventLog};
use std::borrow::Cow;
use zams_cli::map_v4::Clamp;
use Logic::{High, Low, X, Z};

#[derive(Clone, Copy, Default)]
pub(super) struct Filter {
    high: bool,
    since: Option<u64>,
}

impl Filter {
    // A return to the retained level (including the Schmitt dead band)
    // cancels qualification. No extrapolation between public samples.
    fn sample(&mut self, now: u64, high: bool, dwell: u64) -> bool {
        if high == self.high {
            self.since = None;
        } else if now - *self.since.get_or_insert(now) >= dwell {
            self.high = high;
            self.since = None;
        }
        self.high
    }

    pub(super) fn deadline(self, dwell: u64) -> u64 {
        self.since.map_or(u64::MAX, |t| t.saturating_add(dwell))
    }

    pub(super) fn voltage(&mut self, now: u64, v: f64, cfg: &PowerDomain, dwell: u64) -> f64 {
        if dwell == 0 || !v.is_finite() {
            return v;
        }
        let high = v >= cfg.v_on || (self.high && v >= cfg.v_off);
        match self.sample(now, high, dwell) {
            // Suppress only the pending edge. The kernel still controls
            // qualification, recovery, staged POR and minimum brownout time.
            true if v < cfg.v_off => cfg.v_off,
            false if v >= cfg.v_on => cfg.v_on.next_down(),
            _ => v,
        }
    }
}

pub(super) struct Cell {
    pub name: String,
    pub slot: usize,
    pub enable: Option<(String, usize, Clamp)>,
    pub dwell: u64,
    pub offset: usize,
    filter: Filter,
    latched: Logic,
    pub delivered: Option<Logic>,
    clamped: u64,
    fault: Option<Fault>,
}

impl Cell {
    pub(super) fn new(
        name: String,
        slot: usize,
        enable: Option<(String, usize, Clamp)>,
        dwell: u64,
        offset: usize,
    ) -> Self {
        Self {
            name,
            slot,
            enable,
            dwell,
            offset,
            filter: Filter::default(),
            latched: X,
            delivered: None,
            clamped: 0,
            fault: None,
        }
    }

    // Preview the current frame on a copy of the qualification clock.
    // Only the seal (or its CKP4 replay) can publish history and witnesses.
    fn evaluate(&self, now: u64, state: DomainState, bits: &[Logic]) -> (Filter, Logic, Exit) {
        let mut filter = self.filter;
        let raw = bits[self.offset];
        let en = bits[self.offset + 1];
        if matches!(en, X | Z) {
            filter.since = None;
            return (filter, X, Exit::Inconclusive);
        }
        if filter.sample(now, en == High, self.dwell) {
            let value = match self.enable {
                Some((_, _, Clamp::Low)) => Low,
                Some((_, _, Clamp::High)) => High,
                Some((_, _, Clamp::Latch)) => self.latched,
                None => X,
            };
            if matches!(value, Low | High) {
                (filter, value, Exit::Ok)
            } else {
                // A latch with no known sample cannot be a valid high-Z clamp.
                (filter, X, Exit::Inconclusive)
            }
        } else if state == DomainState::On {
            (filter, raw, Exit::Ok)
        } else {
            (filter, X, Exit::Fail)
        }
    }

    pub(super) fn commit(&mut self, now: u64, state: DomainState, bits: &[Logic]) {
        let (filter, value, exit) = self.evaluate(now, state, bits);
        self.filter = filter;
        self.delivered = Some(value);
        if exit == Exit::Ok {
            if filter.high {
                self.clamped += 1;
            } else {
                // Capture the last transparent sample, including X/Z. A
                // stale known bit cannot certify a floating latch input.
                self.latched = value;
            }
        } else {
            self.latched = X;
            if self
                .fault
                .as_ref()
                .is_none_or(|f| f.exit != f.exit.merge(exit))
            {
                let en = bits[self.offset + 1];
                let cause = match &self.enable {
                    None => "missing isolation".to_owned(),
                    Some((name, _, _)) if matches!(en, X | Z) => {
                        format!("unknown iso_en {name}={}", digit(en))
                    }
                    Some(_) if filter.high => "latch has no known value".to_owned(),
                    Some((name, _, _)) => format!(
                        "inactive iso_en {name}={} (dwell {} fs)",
                        digit(en),
                        self.dwell
                    ),
                };
                self.fault = Some(Fault {
                    exit,
                    at: now,
                    reason: format!(
                        "isolation violation: {cause}, {}={} -> x during {state:?} at {now} fs",
                        self.name,
                        digit(bits[self.offset])
                    ),
                });
            }
        }
    }

    pub(super) fn deadline(&self) -> u64 {
        self.filter.deadline(self.dwell)
    }

    pub(super) fn report(&self, rail: &str) -> Check {
        let mut check = Check::new(&self.name, "isolation", Exit::Ok);
        check.object = Some(rail.to_owned());
        check.value = Some(self.clamped as f64);
        if let Some(fault) = &self.fault {
            fault.apply(&mut check);
        }
        check
    }

    fn stage(&self, pending: &mut [Logic], mut read: impl FnMut(usize) -> Logic) {
        pending[self.offset] = read(self.slot);
        pending[self.offset + 1] = self.enable.as_ref().map_or(Low, |e| read(e.1));
    }
}

impl Monitor {
    pub fn isolated(&self, slot: usize) -> bool {
        self.raw_senses.contains_key(&slot)
    }

    pub fn receive(&mut self, slot: usize, bit: Logic) -> bool {
        if let Some(raw) = self.raw_senses.get_mut(&slot) {
            *raw = bit;
            true
        } else {
            false
        }
    }

    pub fn open(
        &mut self,
        solver: &AnalogSolverBridge,
        tick: SvTick,
        quantum: Tick,
        senses: &mut [Logic],
        host: &[Logic],
        log: &mut EventLog,
    ) -> Result<()> {
        if !self.has_cells {
            return Ok(());
        }
        let now = tick.femtoseconds(quantum.fs())?;
        let at = PhysTime::at(tick);
        for d in self.domains.iter_mut().filter(|d| !d.cells.is_empty()) {
            // The public OPEN is causal: sample before applying this DRIVE,
            // even if an output load will change the rail at settlement.
            let [dd, ss] = d.pair;
            let v = solver.group_voltage_at(d.group, at, dd)?
                - solver.group_voltage_at(d.group, at, ss)?;
            d.advance(now, v)?;
            d.opened = Some((now, v));
            for cell in &d.cells {
                if cell.slot < self.drives {
                    continue;
                }
                cell.stage(&mut d.pending, |s| {
                    self.raw_senses.get(&s).copied().unwrap_or_else(|| {
                        let i = s - self.drives;
                        if i < senses.len() {
                            senses[i]
                        } else {
                            host[i - senses.len()]
                        }
                    })
                });
                let bit = cell.evaluate(now, d.state, &d.pending).1;
                senses[cell.slot - self.drives] = bit;
                if cell.delivered != Some(bit) {
                    log.event(at, "a2d", &cell.name, bit)?;
                }
            }
        }
        Ok(())
    }

    pub fn drive<'a>(
        &mut self,
        bits: &'a str,
        senses: &[Logic],
        host: &[Logic],
    ) -> Result<Cow<'a, str>> {
        if !self.has_cells {
            return Ok(Cow::Borrowed(bits));
        }
        if bits.len() != self.drives || !bits.bytes().all(|b| b"01xz".contains(&b)) {
            return Err("invalid isolation DRIVE word".into());
        }
        let mut effective = bits.as_bytes().to_vec();
        for d in &mut self.domains {
            for cell in d.cells.iter().filter(|c| c.slot < self.drives) {
                let (now, _) = d.opened.ok_or("missing power OPEN")?;
                cell.stage(&mut d.pending, |s| {
                    if s < self.drives {
                        match bits.as_bytes()[self.drives - 1 - s] {
                            b'0' => Low,
                            b'1' => High,
                            b'x' => X,
                            _ => Z,
                        }
                    } else if s < self.drives + senses.len() {
                        senses[s - self.drives]
                    } else {
                        host[s - self.drives - senses.len()]
                    }
                });
                effective[self.drives - 1 - cell.slot] =
                    digit(cell.evaluate(now, d.state, &d.pending).1) as u8;
            }
        }
        Ok(Cow::Owned(String::from_utf8(effective)?))
    }
}
