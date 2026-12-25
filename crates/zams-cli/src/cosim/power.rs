//! Passive monitors use sealed voltages. Active crossings sample at public
//! OPEN, before the peer can react, and commit the exchanged bits at seal.
//! Speculative analog steps and private renewals never clock a power domain.
mod bind;
mod checkpoint;
mod isolation;
use isolation::{Cell, Filter};
#[cfg(test)]
mod tests;

use super::{AnalogSolverBridge, Logic, Node, PhysTime, Result, SvTick, Tick};
use crate::{measure::Reading, outcome::Check, Exit};
use std::collections::VecDeque;
use zams_solve::power_fsm::{Action, DomainState, PowerDomain, PowerFsm};

pub(super) const PINS: [&str; 4] = ["VPWR", "VGND", "VPB", "VNB"];
pub(super) const CANARY: &str = "power_canary";
const PREFIX: &str = "cosim_power_";

// Only the rail__field form opts in. Ordinary deck parameters that happen
// to start with this prefix must not change a run or its checkpoint identity.
pub(super) fn parameters(deck: &super::LoadedDeck) -> impl Iterator<Item = (&str, f64)> {
    deck.parameters
        .range(PREFIX.to_owned()..)
        .map_while(|(name, &v)| Some((name.strip_prefix(PREFIX)?, v)))
        .filter(|(key, _)| key.contains("__"))
}

struct Reset {
    name: String,
    slot: usize,
    active_high: bool,
    releases: u64,
    last_release: Option<u64>,
    fault: Option<Fault>,
}

#[derive(Default)]
struct Canary {
    slots: [usize; 5],
    off_x: bool,
    powered: bool,
    brownout: bool,
    fault: Option<Fault>,
}

struct Fault {
    exit: Exit,
    at: u64,
    reason: String,
}

// Retain the earliest witness of the strongest verdict. A later recovery
// cannot erase an incorrect reset. Only a declared power-good primitive
// expects X, and only on its output while unpowered.
fn compare(fault: &mut Option<Fault>, at: u64, name: &str, bit: Logic, expected: Logic) {
    let exit = match bit {
        _ if bit == expected => return,
        Logic::X | Logic::Z => Exit::Inconclusive,
        _ => Exit::Fail,
    };
    if fault.as_ref().is_none_or(|f| f.exit != f.exit.merge(exit)) {
        *fault = Some(Fault {
            exit,
            at,
            reason: format!(
                "{name}={} expected {} at {at} fs",
                super::digit(bit),
                super::digit(expected)
            ),
        });
    }
}

impl Canary {
    fn sample(&mut self, now: u64, bits: &[Logic], v: f64, cfg: &PowerDomain, state: DomainState) {
        use Logic::{High, Low, X, Z};
        let power = if v >= cfg.v_on {
            self.powered |= state == DomainState::On;
            High
        } else if v < cfg.v_off {
            // An ON state reached only via a snapshot cannot establish the
            // powered side of a live high-to-low response.
            self.brownout |= self.powered && state == DomainState::Brownout;
            Low
        } else {
            // In the transition band either retained level is legal. The body
            // tie and the canary must still agree with the power pin.
            // If VPWR is unknown there is no reference level for VPB or
            // the canary, but either incorrect return is still a failure.
            if matches!(bits[0], X | Z) {
                for i in [0, 1, 3] {
                    compare(&mut self.fault, now, PINS[i], bits[i], Low);
                }
                return;
            }
            bits[0]
        };
        let output = if power == Low && self.off_x { X } else { power };
        for ((name, expected), &bit) in PINS
            .into_iter()
            .chain([CANARY])
            .zip([power, Low, power, Low, output])
            .zip(bits)
        {
            compare(&mut self.fault, now, name, bit, expected);
        }
    }
}

struct Domain {
    rail: String,
    group: usize,
    pair: [Node; 2],
    cfg: PowerDomain,
    fsm: PowerFsm,
    state: DomainState,
    resets: Vec<Reset>,
    released: usize,
    canary: Option<Canary>,
    limit: Option<u64>,
    brownouts: u64,
    first_brownout: Option<u64>,
    exceeded: Option<u64>,
    samples: u64,
    snapshots: VecDeque<(u64, usize)>,
    pending: Vec<Logic>,
    held: Vec<Logic>,
    cells: Vec<Cell>,
    dwell: u64,
    filter: Filter,
    opened: Option<(u64, f64)>,
    watch: bool,
}

impl Domain {
    fn new(
        rail: String,
        group: usize,
        pair: [Node; 2],
        cfg: PowerDomain,
        resets: Vec<Reset>,
        canary: Option<Canary>,
        limit: Option<u64>,
    ) -> Result<Self> {
        // A separate clock per rail lets an interior snapshot of one supply
        // qualify that supply only. Every rail shares the public seals.
        let fsm = PowerFsm::new(vec![cfg.clone()])
            .map_err(|e| format!("power rail {rail}: {}", e.reason_code))?;
        let bits = resets.len() + if canary.is_some() { 5 } else { 0 };
        Ok(Self {
            rail,
            group,
            pair,
            cfg,
            fsm,
            resets,
            released: 0,
            canary,
            limit,
            state: DomainState::Off,
            brownouts: 0,
            first_brownout: None,
            exceeded: None,
            samples: 0,
            snapshots: VecDeque::new(),
            pending: vec![Logic::X; bits],
            held: vec![Logic::X; bits],
            cells: Vec::new(),
            dwell: 0,
            filter: Filter::default(),
            opened: None,
            watch: false,
        })
    }

    fn advance(&mut self, now: u64, v: f64) -> Result<()> {
        let v = self.filter.voltage(now, v, &self.cfg, self.dwell);
        let events = self.fsm.tick(now, &[v]).map_err(|e| {
            crate::outcome::execution(format!(
                "power rail {} at {now} fs: {}",
                self.rail, e.reason_code
            ))
        })?;
        self.samples += 1;
        for event in events {
            match event.action {
                Action::State(state) => {
                    self.state = state;
                    if state == DomainState::Brownout {
                        self.brownouts += 1;
                        self.first_brownout.get_or_insert(event.at_fs);
                        if self.limit.is_some_and(|max| self.brownouts > max) {
                            self.exceeded.get_or_insert(event.at_fs);
                        }
                    }
                }
                Action::AssertPor => self.released = 0,
                Action::ReleasePor(port) => {
                    // The kernel drains due stages in declaration order,
                    // including releases sharing a physical timestamp.
                    let reset = self
                        .resets
                        .get_mut(self.released)
                        .filter(|r| r.name == port)
                        .ok_or("unknown power FSM release port")?;
                    self.released += 1;
                    reset.releases += 1;
                    reset.last_release = Some(event.at_fs);
                }
                Action::Clamp(..) => return Err("unsupported power FSM clamp".into()),
            }
        }
        Ok(())
    }

    fn tick(&mut self, now: u64, v: f64, boundary: bool) -> Result<()> {
        if let Some((at, sampled)) = self.opened.take() {
            if at != now || sampled.to_bits() != v.to_bits() {
                return Err("unmatched power OPEN at seal".into());
            }
        } else {
            // Passive observations and journal replay have no live OPEN.
            self.advance(now, v)?;
        }
        for cell in &mut self.cells {
            cell.commit(now, self.state, &self.held);
        }
        for (i, (r, &bit)) in self.resets.iter_mut().zip(&self.held).enumerate() {
            let released = i < self.released;
            let expected = if r.active_high != released {
                Logic::High
            } else {
                Logic::Low
            };
            compare(&mut r.fault, now, &r.name, bit, expected);
        }
        // Only a live peer exchange can prove a gate-level canary response.
        if boundary {
            if let Some(c) = &mut self.canary {
                c.sample(
                    now,
                    &self.held[self.resets.len()..],
                    v,
                    &self.cfg,
                    self.state,
                );
            }
        }
        Ok(())
    }

    fn commit(&mut self, now: u64, v: f64, readings: &[Reading]) -> Result<()> {
        // The scalar sink has committed the interval, including right limits.
        // Consume its FIND results directly. At coincident times the sealed
        // endpoint wins, so there is never a second tick at the same fs.
        while let Some(&(at, index)) = self.snapshots.front().filter(|(at, _)| *at <= now) {
            self.snapshots.pop_front();
            if at < now {
                let m = &readings[index];
                let value = m.value().ok_or_else(|| {
                    Exit::Inconclusive.error(format!("unresolved power snapshot {}", m.name()))
                })?;
                self.tick(at, value, false)?;
            }
        }
        std::mem::swap(&mut self.held, &mut self.pending);
        self.pending.fill(Logic::X);
        self.tick(now, v, true)
    }

    fn report(&self, checks: &mut Vec<Check>, report_only: bool) {
        let (state, since, _) = self.fsm.states()[0];
        let (label, exit) = match state {
            DomainState::On => ("ON", Exit::Ok),
            DomainState::Ramp => ("RAMP", Exit::Inconclusive),
            DomainState::Brownout => ("BROWNOUT", Exit::Fail),
            DomainState::Off => ("OFF", Exit::Fail),
        };
        let mut check = Check::new(&self.rail, "power_state", exit);
        check.binding = !report_only;
        check.object = Some(label.into());
        check.value = Some(state as u8 as f64);
        check.t_s = Some(seconds(since));
        check.reason = Some(format!("expect ON, {} samples", self.samples));
        checks.push(check);
        let mut count = Check::new(
            &self.rail,
            "brownout",
            if self.exceeded.is_some() {
                Exit::Fail
            } else {
                Exit::Ok
            },
        );
        count.binding = self.limit.is_some() && !report_only;
        count.value = Some(self.brownouts as f64);
        count.max = self.limit.map(|n| n as f64);
        count.t_s = self.exceeded.or(self.first_brownout).map(seconds);
        checks.push(count);
        checks.extend(self.cells.iter().map(|c| c.report(&self.rail)));
        for r in &self.resets {
            let mut check = Check::new(&r.name, "power_reset", Exit::Ok);
            check.binding = !report_only;
            check.object = Some(self.rail.clone());
            check.value = Some(r.releases as f64);
            check.t_s = r.last_release.map(seconds);
            if let Some(f) = &r.fault {
                f.apply(&mut check);
            }
            checks.push(check);
        }
        if let Some(c) = &self.canary {
            let mut check = Check::new(&self.rail, "sky130_power_pins", Exit::Ok);
            // Canary evidence always binds, even if ordinary checks were
            // requested as report-only. A missing reset response invalidates it.
            if let Some(f) = c
                .fault
                .iter()
                .chain(self.resets.iter().filter_map(|r| r.fault.as_ref()))
                .min_by_key(|f| (f.exit != Exit::Fail, f.at))
            {
                f.apply(&mut check);
            } else if !c.powered || !c.brownout {
                check.exit = Exit::Inconclusive;
                check.reason = Some("SKY130 canary needs live ON and BROWNOUT samples".into());
            }
            checks.push(check);
        }
    }
}

fn seconds(fs: u64) -> f64 {
    fs as f64 / 1e15
}

impl Fault {
    fn apply(&self, check: &mut Check) {
        check.exit = self.exit;
        check.reason = Some(self.reason.clone());
        check.t_s = Some(seconds(self.at));
    }
}

#[derive(Default)]
pub(super) struct Monitor {
    domains: Vec<Domain>,
    journal: Option<Vec<u8>>,
    drives: usize,
    grid_ps: Option<u64>,
    guard_slots: std::ops::Range<usize>,
    pub edge: bool,
    has_cells: bool,
    raw_senses: std::collections::BTreeMap<usize, Logic>,
}

impl Monitor {
    pub fn active(&self) -> bool {
        !self.domains.is_empty()
    }

    pub fn watches_rails(&self) -> bool {
        self.grid_ps.is_some()
    }

    pub fn needs_proof(&self) -> bool {
        self.has_cells || self.domains.iter().any(|d| d.canary.is_some())
    }

    pub fn guard(&self, slot: u32) -> bool {
        self.guard_slots.contains(&(slot as usize))
    }

    pub fn deadline(&self, tick: u64, quantum: Tick) -> Option<SvTick> {
        // A quiet digital design need not have a receiver on the rail.
        // Poll on the MAP grid and wake on the first visible dwell deadline.
        let period = self.grid_ps? * quantum.per_ps();
        let mut next = (tick - tick % period).saturating_add(period);
        for d in &self.domains {
            let mut due = d.filter.deadline(d.dwell);
            if !d.cells.is_empty() {
                if let Some((at, _)) = d.snapshots.front() {
                    due = due.min(*at);
                }
                for cell in &d.cells {
                    due = due.min(cell.deadline());
                }
            }
            next = next.min(due.div_ceil(quantum.fs()));
        }
        Some(SvTick(next))
    }

    pub fn check_peer(&self, map: &super::Map, held: bool) -> Result<()> {
        for domain in &self.domains {
            if !domain.cells.is_empty() {
                if held {
                    return Err(crate::outcome::input(
                        "isolation requires live exchanges after restore",
                    ));
                }
                let proof = map.design.get().and_then(|d| d.ports.power.as_ref())
                    .ok_or_else(|| crate::outcome::input("BACKEND_LACKS_4STATE_POWER: opaque peer cannot prove four-state isolation"))?;
                for cell in &domain.cells {
                    proof.check(&cell.name, cell.slot, self.drives)?;
                    if let Some((name, slot, _)) = &cell.enable {
                        proof.check(name, *slot, self.drives)?;
                    }
                }
            }
            let Some(canary) = &domain.canary else {
                continue;
            };
            if held {
                return Err(crate::outcome::input(
                    "SKY130 requires live exchanges after restore",
                ));
            }
            let proof = map
                .design
                .get()
                .and_then(|d| d.ports.sky130.as_ref())
                .ok_or_else(|| {
                    crate::outcome::input("SKY130 gate-level bindings unproven for this peer")
                })?
                .as_ref()
                .map_err(crate::outcome::input)?;
            // A constant zero mask can turn an unpowered X into an apparent
            // low. Require the live canary to exercise the mask on power loss.
            if proof.masked && !canary.off_x {
                return Err(crate::outcome::input(
                    "SKY130 on a two-state peer requires sky130_off_x=1 and a live X via drive_bval",
                ));
            }
            for reset in &domain.resets {
                if !proof.scalar_ports.contains(&reset.name) {
                    return Err(crate::outcome::input(format!(
                        "SKY130 reset {} requires a four-state scalar terminal",
                        reset.name
                    )));
                }
            }
        }
        Ok(())
    }

    pub fn wire(&mut self, drives: &[Option<Logic>], senses: &[Logic], host: &[Logic]) {
        for d in &mut self.domains {
            let slots = d
                .resets
                .iter()
                .map(|p| p.slot)
                .chain(d.canary.iter().flat_map(|c| c.slots));
            for (dest, s) in d.pending.iter_mut().zip(slots) {
                *dest = if s < drives.len() {
                    drives[s].unwrap_or(Logic::X)
                } else if s < drives.len() + senses.len() {
                    senses[s - drives.len()]
                } else {
                    host[s - drives.len() - senses.len()]
                };
            }
        }
    }

    pub fn seal(
        &mut self,
        solver: &AnalogSolverBridge,
        tick: SvTick,
        quantum: Tick,
        readings: &[Vec<Reading>],
    ) -> Result<()> {
        if self.domains.is_empty() {
            return Ok(());
        }
        let now = tick.femtoseconds(quantum.fs())?;
        let at = PhysTime::at(tick);
        self.commit_frame(now, readings, |d| {
            if !d.cells.is_empty() {
                return Ok(d.opened.ok_or("missing live power OPEN")?.1);
            }
            let [dd, ss] = d.pair;
            Ok(solver.group_voltage_at(d.group, at, dd)?
                - solver.group_voltage_at(d.group, at, ss)?)
        })
    }

    // Live and restored frames follow the same path, including a new save
    // taken after restoring an earlier cut.
    fn commit_frame(
        &mut self,
        now: u64,
        readings: &[Vec<Reading>],
        mut sample: impl FnMut(&mut Domain) -> Result<f64>,
    ) -> Result<()> {
        if let Some(bytes) = &mut self.journal {
            bytes.extend(now.to_le_bytes());
        }
        for d in &mut self.domains {
            let v = sample(d)?;
            d.commit(now, v, &readings[d.group])?;
            if let Some(bytes) = &mut self.journal {
                bytes.extend(v.to_le_bytes());
                bytes.extend(d.held.iter().map(|&bit| super::digit(bit) as u8));
                if bytes.len() as u64 > super::checkpoint::MAX_IMAGE_BYTES {
                    return Err("cosim checkpoint exceeds 1 GiB".into());
                }
            }
        }
        Ok(())
    }

    pub fn report(
        &self,
        checks: &mut Vec<Check>,
        report_only: bool,
        out: &mut dyn std::io::Write,
    ) -> Result<()> {
        let start = checks.len();
        for domain in &self.domains {
            domain.report(checks, report_only);
        }
        if self.active() && !crate::outcome::json() {
            for c in &checks[start..] {
                write!(out, "{}[{}] {}", c.kind, c.name, c.exit.status(true))?;
                if let Some(obj) = &c.object {
                    write!(out, " {obj}")?;
                }
                if let Some(value) = c.value {
                    write!(out, " value={value}")?;
                }
                if let Some(at) = c.t_s {
                    write!(out, " t_s={at:e}")?;
                }
                if let Some(reason) = &c.reason {
                    write!(out, " ({reason})")?;
                }
                writeln!(out, "{}", if c.binding { "" } else { " (report only)" })?;
            }
        }
        Ok(())
    }
}
