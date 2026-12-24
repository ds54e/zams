//! Minimum setup and hold margins for committed analog and delivered logic edges.
use super::{
    checkpoint, jitter::Crossings, AnalogSolverBridge, Logic, Node, PhysTime, Result, SvTick, Tick,
};
use std::io::Read;
use zams_solve::{voltage, CommittedSegment};

pub(super) struct Request {
    pub name: String,
    pub pins: [String; 2], // data, clock
    pub edges: [Option<bool>; 2],
    pub limits_ps: [Option<f64>; 2],
    pub report_only: bool, // setup, hold
}

fn labels(name: &str) -> impl Iterator<Item = String> + '_ {
    ["physical", "wire"].into_iter().flat_map(move |domain| {
        ["setup", "hold"].map(|check| format!("timing_{name}_{domain}_{check}_slack_s"))
    })
}

impl Request {
    pub fn labels(&self) -> impl Iterator<Item = String> + '_ {
        labels(&self.name)
    }
}

pub(super) struct Pin {
    pub wire_only: bool,
    pub group: usize,
    pub slot: usize,
    pub pad: Node,
    pub reference: Node,
    pub rail: Option<Node>, // Live span for ratiometric receivers
    pub levels: [f64; 2],   // falling and rising
}

impl Pin {
    fn residual(&self, [pad, reference, rail]: [f64; 3], high: bool) -> f64 {
        let level = self.levels[usize::from(high)];
        pad - reference
            - if self.rail.is_some() {
                level * (rail - reference)
            } else {
                level
            }
    }

    fn nodes(&self) -> [Node; 3] {
        [
            self.pad,
            self.reference,
            self.rail.unwrap_or(self.reference),
        ]
    }
}

struct Signal {
    pin: Pin,
    edge: Option<bool>,
    sides: [Crossings; 2],
    delivered: Option<bool>,
}

#[derive(Default)]
struct History {
    last: [Option<PhysTime>; 2],
    gap: [Option<PhysTime>; 2],
}
impl History {
    fn edge(&mut self, at: PhysTime, pin: usize) {
        self.last[pin] = Some(at);
        if let Some(other) = self.last[1 - pin] {
            if super::jitter::coincident(at, other) {
                self.gap = [Some(PhysTime(0)); 2];
                return;
            }
            let gap = PhysTime(at.0 - other.0);
            let min = &mut self.gap[1 - pin];
            *min = Some(min.unwrap_or(gap).min(gap));
        }
    }
}

pub(super) struct Check {
    name: String,
    signals: [Signal; 2],
    limits: [Option<PhysTime>; 2],
    binding: bool,
    physical: History,
    wire: History,
    pending: Vec<(PhysTime, usize)>,
}

impl Check {
    pub fn bind(req: &Request, quantum: Tick, pin: impl Fn(&str) -> Result<Pin>) -> Result<Self> {
        let signal = |i: usize| -> Result<_> {
            Ok(Signal {
                pin: pin(&req.pins[i])?,
                edge: req.edges[i],
                sides: Default::default(),
                delivered: None,
            })
        };
        let limit = |ps| PhysTime::from_sec(ps, 1. / quantum.per_ps() as f64);
        Ok(Self {
            name: req.name.clone(),
            signals: [signal(0)?, signal(1)?],
            limits: [
                req.limits_ps[0].map(limit).transpose()?,
                req.limits_ps[1].map(limit).transpose()?,
            ],
            binding: !req.report_only,
            physical: Default::default(),
            wire: Default::default(),
            pending: vec![],
        })
    }

    fn wire_only(&self) -> bool {
        self.signals.iter().any(|s| s.pin.wire_only)
    }

    pub fn pair(&self, group: usize) -> Option<[Node; 2]> {
        let [data, clock] = &self.signals;
        (!self.wire_only() && data.pin.group == group && clock.pin.group == group)
            .then_some([data.pin.pad, clock.pin.pad])
    }

    pub fn wire(&mut self, tick: SvTick, drives: &[Option<Logic>], senses: &[Logic]) {
        for (i, s) in self.signals.iter_mut().enumerate() {
            let slot = s.pin.slot;
            let bit = if slot < drives.len() {
                drives[slot]
            } else {
                Some(senses[slot - drives.len()])
            };
            let next = match bit {
                Some(Logic::Low) => Some(false),
                Some(Logic::High) => Some(true),
                _ => None,
            };
            if let (Some(old), Some(high)) = (s.delivered, next) {
                if high != old && s.edge.is_none_or(|e| e == high) {
                    self.wire.edge(PhysTime::at(tick), i);
                }
            }
            s.delivered = next;
        }
    }

    pub fn segment(&mut self, group: usize, seg: &CommittedSegment<'_>) {
        if self.wire_only() {
            return;
        }
        for (i, s) in self
            .signals
            .iter_mut()
            .enumerate()
            .filter(|(_, s)| s.pin.group == group)
        {
            for high in [false, true] {
                if s.edge.is_some_and(|e| e != high) {
                    continue;
                }
                let value = |x: &[f64]| s.pin.residual(s.pin.nodes().map(|n| voltage(x, n)), high);
                s.sides[usize::from(high)].segment(seg, value, &mut |at, rising| {
                    if rising == high {
                        self.pending.push((at, i));
                    }
                });
            }
        }
    }

    pub fn seal(&mut self, solver: &AnalogSolverBridge, at: PhysTime) -> Result<()> {
        if self.wire_only() {
            return Ok(());
        }
        for (i, s) in self.signals.iter_mut().enumerate() {
            let [a, b, c] = s
                .pin
                .nodes()
                .map(|n| solver.group_voltage_at(s.pin.group, at, n));
            let values = [a?, b?, c?];
            for high in [false, true] {
                if s.edge.is_some_and(|e| e != high) {
                    continue;
                }
                s.sides[usize::from(high)].sample(
                    at,
                    s.pin.residual(values, high),
                    &mut |at, rising| {
                        if rising == high {
                            self.pending.push((at, i));
                        }
                    },
                );
            }
        }
        // Independent islands can visit overlapping segments in either order.
        self.pending.sort_unstable();
        for (at, i) in self.pending.drain(..) {
            self.physical.edge(at, i);
        }
        Ok(())
    }

    pub fn report(&self, tick: Tick) -> impl Iterator<Item = (String, Option<f64>)> + '_ {
        labels(&self.name).zip([&self.physical, &self.wire].into_iter().flat_map(move |h| {
            h.gap.into_iter().zip(self.limits).map(move |(gap, limit)| {
                gap.map(|g| g.diff_sec(limit.unwrap_or(PhysTime(0)), tick.seconds()))
            })
        }))
    }

    pub fn verdicts(&self, tick: Tick) -> Vec<crate::outcome::Check> {
        use crate::{outcome::Check, Exit};
        let mut checks = Vec::new();
        for (domain, h) in [("physical", &self.physical), ("wire", &self.wire)] {
            if domain == "physical" && self.wire_only() {
                continue;
            }
            for (i, kind) in ["setup", "hold"].into_iter().enumerate() {
                let Some(limit) = self.limits[i] else {
                    continue;
                };
                let gap = h.gap[i];
                let exit = match gap {
                    Some(g) if g < limit => Exit::Fail,
                    Some(_) => Exit::Ok,
                    None => Exit::Inconclusive,
                };
                let mut check =
                    Check::new(format!("{}_{}_{}", self.name, domain, kind), kind, exit);
                check.binding = self.binding;
                check.unit = Some("s");
                check.value = gap.map(|g| g.diff_sec(PhysTime(0), tick.seconds()));
                check.min = Some(limit.diff_sec(PhysTime(0), tick.seconds()));
                check.margin = gap.map(|g| g.diff_sec(limit, tick.seconds()));
                if gap.is_none() {
                    check.reason = Some("no qualifying edge pair".into())
                }
                checks.push(check);
            }
        }
        checks
    }

    pub fn save(&self, out: &mut Vec<u8>) {
        for s in &self.signals {
            for v in [s.sides[0].0, s.sides[1].0, s.delivered] {
                out.push(v.map_or(2, u8::from));
            }
        }
        for h in [&self.physical, &self.wire] {
            for v in h.last.into_iter().chain(h.gap) {
                out.push(u8::from(v.is_some()));
                if let Some(at) = v {
                    out.extend(at.0.to_le_bytes());
                }
            }
        }
    }

    pub fn restore(&mut self, input: &mut impl Read, sealed: SvTick) -> Result<()> {
        for s in &mut self.signals {
            let mut side = || -> Result<_> {
                Ok(match checkpoint::read_bytes(input)? {
                    [0] => Some(false),
                    [1] => Some(true),
                    [2] => None,
                    _ => return Err("invalid checkpoint timing side".into()),
                })
            };
            s.sides[0].0 = side()?;
            s.sides[1].0 = side()?;
            s.delivered = side()?;
        }
        for h in [&mut self.physical, &mut self.wire] {
            for v in h.last.iter_mut().chain(&mut h.gap) {
                *v = match checkpoint::read_bytes(input)? {
                    [0] => None,
                    [1] => Some(PhysTime(u128::from_le_bytes(checkpoint::read_bytes(
                        input,
                    )?))),
                    _ => return Err("invalid checkpoint timing history".into()),
                };
                if v.is_some_and(|t| t > PhysTime::at(sealed)) {
                    return Err("timing history exceeds seal".into());
                }
            }
        }
        if self.wire_only() {
            // Older images incorrectly sampled the shared pad as OE.
            self.physical = History::default();
        }
        Ok(())
    }
}
