//! Elaborated element identity and terminal flows shared by ERC and the doctor.
use crate::{
    analysis::op::model_polarity,
    deck::{osdi_instance, LoadedDeck},
    devices::{BehaviorKind, Control, Extra},
    expr::Expr,
};
use std::{cell::OnceCell, collections::BTreeMap, rc::Rc};
use zams_solve::{voltage, Circuit, MosType, SourceLine, SpiceElement};

// Only primitive stamps consume an ordinal in their device family. In
// particular neither OSDI nor the built-in BSIM4 evaluator owns a MOS1 slot.
pub enum Stamp<'a> {
    Primitive(usize),
    Jfet(Box<dyn Fn([f64; 3]) -> f64>),
    Osdi(usize),
    Bsim4(Rc<Bsim4Probe<'a>>),
}

pub struct Bsim4Probe<'a> {
    deck: &'a LoadedDeck,
    element: &'a SpiceElement,
    kind: MosType,
    local: OnceCell<Option<Circuit>>,
}

pub struct Mos {
    pub kind: MosType,
    pub threshold: Option<f64>,
}

impl Mos {
    fn bsim4(deck: &LoadedDeck, e: &SpiceElement) -> Self {
        let kind = if model_polarity(deck, e) < 0. {
            MosType::Pmos
        } else {
            MosType::Nmos
        };
        // Use the declared zero-bias threshold for the static domain check.
        // Respect BSIM4 aliases and last assignment within each scope.
        let param = |names: &[&str]| {
            deck.models[&e.args[0]]
                .numeric
                .iter()
                .rev()
                .find(|(k, _)| names.contains(&k.as_str()))
                .map(|(_, v)| *v)
        };
        let shifts = ["delvto", "delvt0"];
        let (params, _) = e.args[1..].as_chunks::<2>();
        let shift = params
            .iter()
            .rev()
            .find(|[key, _]| shifts.contains(&key.as_str()))
            .and_then(|[_, value]| crate::expr::scalar(value).ok())
            .or_else(|| param(&shifts))
            .unwrap_or_default();
        Self {
            kind,
            threshold: param(&["vth0", "vtho"]).map(|v| (v + shift).abs()),
        }
    }
}

pub struct Part<'a> {
    pub name: &'a str,
    pub kind: char,
    pub pins: Vec<&'a str>,
    pub loc: Option<&'a SourceLine>,
    pub stamp: Stamp<'a>,
    pub mos: Option<Mos>,
    pub value: Option<f64>,
    pub law: Option<&'a Expr>,
}

impl Part<'_> {
    pub fn osdi(&self) -> Option<usize> {
        match self.stamp {
            Stamp::Osdi(i) => Some(i),
            _ => None,
        }
    }
}

pub fn parts<'a>(deck: &'a LoadedDeck, c: Option<&Circuit>) -> Vec<Part<'a>> {
    let mut counts = BTreeMap::new();
    let mut models = c.into_iter().flat_map(Circuit::mos_models);
    let mut primitive = |kind: char| {
        // Voltage and current controlled switches share one stamp array.
        let family = if kind == 'w' { 's' } else { kind };
        let count = counts.entry(family).or_insert(0);
        let index = *count;
        *count += 1;
        let mos = if kind == 'm' {
            models.next().map(|m| Mos {
                kind: m.kind,
                threshold: Some(m.vth.abs()),
            })
        } else {
            None
        };
        (Stamp::Primitive(index), mos)
    };
    let mut probes = BTreeMap::new();
    let mut parts = vec![];
    let mut native = 0;
    for e in deck.elements() {
        let (stamp, mos) = if deck.builtin_bsim4_instance(e) {
            // Share a four-terminal probe for identical expanded cards.
            let mos = Mos::bsim4(deck, e);
            let probe = probes.entry(e.args.as_slice()).or_insert_with(|| {
                Rc::new(Bsim4Probe {
                    deck,
                    element: e,
                    kind: mos.kind,
                    local: OnceCell::new(),
                })
            });
            (Stamp::Bsim4(probe.clone()), Some(mos))
        } else if e.kind == 'j' && c.is_some() {
            // A device with private RD/RS rows has no external-only probe.
            // Keep the ordinary missing-sample path for that case.
            match deck.jfet_channel(e) {
                Ok(channel) => (Stamp::Jfet(Box::new(channel)), None),
                Err(_) => primitive(e.kind),
            }
        } else if c.is_some() && osdi_instance(deck, e) {
            // Assembly order is authoritative. Probe aliases are for user
            // lookups and can collide with another element's spelling.
            let i = native;
            native += 1;
            (Stamp::Osdi(i), None)
        } else {
            primitive(e.kind)
        };
        let mut pins: Vec<_> = e.nodes.iter().map(String::as_str).collect();
        let mut kind = if mos.is_some() { 'm' } else { e.kind };
        if let (Some(c), Stamp::Osdi(i), 'n') = (c, &stamp, kind) {
            // Terminal currents are sampled in D/G/S/B order, independent
            // of descriptor order. Keep tied pins separate until KCL.
            if let Some(nodes) = c.osdi_mos_terminals(*i) {
                let ordered = nodes
                    .iter()
                    .map(|&node| pins.iter().copied().find(|pin| c.node(pin) == Some(node)))
                    .collect::<Option<Vec<_>>>();
                if let Some(ordered) = ordered {
                    kind = 'm';
                    pins = ordered;
                }
            }
        }
        parts.push(Part {
            name: &e.name,
            kind,
            pins,
            loc: e.location.as_ref(),
            stamp,
            mos,
            value: e.args.first().and_then(|s| crate::expr::scalar(s).ok()),
            law: None,
        });
    }
    for (e, loc) in &deck.extra {
        let (name, kind, pins, law, value): (&str, char, Vec<&str>, _, _) = match e {
            Extra::Behavior {
                name,
                p,
                n,
                expr,
                kind,
                ..
            } => (
                name,
                match kind {
                    BehaviorKind::Current | BehaviorKind::Relay(_) => 'b',
                    BehaviorKind::Voltage | BehaviorKind::Measurement => 'v',
                    BehaviorKind::Resistance { .. } => 'r',
                    BehaviorKind::Inductance | BehaviorKind::Flux => 'l',
                    BehaviorKind::Charge => 'c',
                },
                vec![p, n],
                Some(expr),
                None,
            ),
            Extra::Mos1(pins, _, name, ..) => (
                name,
                'm',
                pins.iter().map(String::as_str).collect(),
                None,
                None,
            ),
            Extra::Resistor(name, [p, n], r) => (name, 'r', vec![p, n], None, Some(*r)),
            Extra::CurrentSwitch {
                name, pins: [p, n], ..
            } => (name, 's', vec![p, n], None, None),
            Extra::Linear {
                name,
                p,
                n,
                voltage: false,
                control: Control::Voltage { p: cp, n: cn, td },
                gain,
            } => {
                // Only an instantaneous VCCS sensing its own terminal
                // difference has a two-terminal conductance. Keep the
                // controlled stamp for its signed branch current.
                let g = if td.is_some_and(|delay| delay > 0.) {
                    None
                } else if (p, n) == (cp, cn) {
                    Some(*gain)
                } else if (p, n) == (cn, cp) {
                    Some(-gain)
                } else {
                    None
                };
                (name, 'g', vec![p, n], None, g)
            }
            Extra::FileSource {
                name,
                pins: [p, n],
                voltage,
                ..
            }
            | Extra::Linear {
                name,
                p,
                n,
                voltage,
                ..
            }
            | Extra::Laplace {
                name,
                p,
                n,
                voltage,
                ..
            } => (
                name,
                if *voltage {
                    'v'
                } else if matches!(e, Extra::FileSource { .. }) {
                    'i'
                } else {
                    'g'
                },
                vec![p, n],
                None,
                None,
            ),
            _ => continue,
        };
        let (stamp, mos) = primitive(kind);
        parts.push(Part {
            name,
            kind,
            pins,
            law,
            value,
            stamp,
            mos,
            loc: loc.as_ref(),
        });
    }
    parts
}

pub struct Law {
    pub expr: Expr,
    pub controls: Vec<String>,
    pub bias: Vec<f64>,
}
impl Law {
    pub fn voltage_control(p: &str, n: &str) -> String {
        if n == "0" {
            format!("v({p})")
        } else {
            format!("v({p},{n})")
        }
    }
    pub fn bind(expr: &Expr, c: Option<&Circuit>, x: &[f64]) -> Option<Self> {
        let mut expr = expr.clone();
        let mut controls = vec![];
        let mut bias = vec![];
        let read = |n: &str| c.and_then(|c| c.node(n)).map_or(0., |n| voltage(x, n));
        expr.bind(&mut |e| {
            let (name, value) = match e {
                Expr::Voltage(p, n) => (Self::voltage_control(p, n), read(p) - read(n)),
                Expr::Current(b) => (
                    format!("i({b})"),
                    c.and_then(|c| c.branch(b)).map_or(0., |n| voltage(x, n)),
                ),
                _ => return Err("unbound expression".into()),
            };
            let i = controls.iter().position(|v| *v == name).unwrap_or_else(|| {
                bias.push(value);
                controls.push(name);
                bias.len() - 1
            });
            Ok(Expr::Input(i))
        })
        .ok()?;
        Some(Self {
            expr,
            controls,
            bias,
        })
    }
}

#[derive(Default)]
pub struct Sample {
    pub currents: Vec<f64>,
    pub conductance: Option<f64>,
}

impl Sample {
    pub fn node_current(&self, part: &Part, pin: usize) -> Option<f64> {
        match (pin, part.pins.as_slice(), self.currents.as_slice()) {
            // Both signs of a two-terminal stamp reach a shorted output.
            (0, [p, n, ..], [a, b]) if p == n => Some(a + b),
            // Report the channel terminal on a gate-source tie, just as
            // drain precedes gate and source precedes bulk on other ties.
            (1, [_, g, s, ..], [_, _, source, ..]) if part.kind == 'm' && g == s => Some(*source),
            _ => self.currents.get(pin).copied(),
        }
    }
}

impl Bsim4Probe<'_> {
    fn sample(&self, pins: [f64; 4]) -> Option<Sample> {
        let probe = self
            .local
            .get_or_init(|| self.deck.mos_probe(self.element).ok())
            .as_ref()?;
        // Sample the resistive stamp, excluding displacement current. The solver
        // rejects four-pin replay if the model also needs private bias rows.
        let currents = probe.dc_residual(0., &pins).ok()?;
        // Hold the active source, gate and bulk fixed. Subtract the source
        // leakage at zero Vds so a junction current cannot drive the path.
        let (d, s) = if (pins[0] < pins[2]) == (self.kind == MosType::Nmos) {
            (2, 0)
        } else {
            (0, 2)
        };
        let vds = pins[d] - pins[s];
        let conductance = if vds.abs() > 1e-12 {
            let mut zero = pins;
            zero[d] = pins[s];
            probe
                .dc_residual(0., &zero)
                .ok()
                .map(|idle| (idle[s] - currents[s]) / vds)
        } else {
            probe.jacobians(0., &pins).ok().map(|(g, _)| -g.get(s, d))
        };
        Some(Sample {
            currents,
            conductance,
        })
    }
}

pub fn sample(parts: &[Part], c: &Circuit, x: &[f64], t: f64, tran: bool) -> Vec<Sample> {
    let controlled: BTreeMap<_, _> = c.controlled_currents(x).collect();
    let mos = c.mos_terminal_flows(x);
    let channels: Vec<_> = c
        .mos_models()
        .map(|m| m.channel_conductance(&m.terminals.map(|node| voltage(x, node))))
        .collect();
    let bjt = c.bipolar_flows(x);
    let read = |name: &str| c.node(name).map_or(0., |n| voltage(x, n));
    parts
        .iter()
        .map(|p| {
            let dv = match p.pins.as_slice() {
                [a, b, ..] => read(a) - read(b),
                _ => 0.,
            };
            let branch = c.branch(p.name).map(|n| voltage(x, n));
            let value = || {
                p.value.or_else(|| {
                    p.law
                        .and_then(|e| Law::bind(e, Some(c), x))
                        .map(|l| l.expr.value(&l.bias, t))
                })
            };
            let pair = |i: Option<f64>, g| Sample {
                currents: i.map_or_else(Vec::new, |v| vec![v, -v]),
                conductance: g,
            };
            let index = match &p.stamp {
                Stamp::Primitive(i) => *i,
                Stamp::Jfet(channel) => {
                    let [d, g, s] = p.pins.as_slice() else {
                        return Sample::default();
                    };
                    return pair(None, Some(channel([*d, *g, *s].map(read))));
                }
                Stamp::Osdi(i) => {
                    let [id, ids, ig, is, ib, gds] = c
                        .info_opvars(*i, x, ["id", "ids", "ig", "is", "ib", "gds"])
                        .unwrap_or_default();
                    let id = id.or(ids);
                    return Sample {
                        currents: vec![id, ig, is.or_else(|| id.map(|v| -v)), ib]
                            .into_iter()
                            .map(|v| v.unwrap_or(f64::NAN))
                            .collect(),
                        conductance: gds,
                    };
                }
                Stamp::Bsim4(probe) => {
                    let [d, g, s, b] = p.pins.as_slice() else {
                        return Sample::default();
                    };
                    return probe.sample([*d, *g, *s, *b].map(read)).unwrap_or_default();
                }
            };
            match p.kind {
                'm' => Sample {
                    currents: mos.get(index).cloned().unwrap_or_default(),
                    conductance: channels.get(index).copied(),
                },
                'q' => {
                    let currents = bjt.get(index).cloned().unwrap_or_default();
                    let [d, _, s, ..] = p.pins.as_slice() else {
                        return Sample::default();
                    };
                    let v = read(d) - read(s);
                    let conductance = if v.abs() > 1e-12 {
                        currents.first().map(|i| (i / v).abs())
                    } else {
                        c.bjt_point(index, x).ok().map(|p| p.gds)
                    };
                    Sample {
                        currents,
                        conductance,
                    }
                }
                'r' => {
                    let g = value().map(f64::recip);
                    pair(branch.or_else(|| g.map(|g| dv * g)), g)
                }
                's' | 'w' => {
                    let g = c.switch_conductance(index);
                    pair(branch.or_else(|| g.map(|g| dv * g)), g)
                }
                'd' => c
                    .diode_bias(index, x)
                    .map_or_else(|| pair(None, None), |(i, g)| pair(Some(i), Some(g))),
                'i' => pair(c.source_bias(p.name, t, tran).or_else(value), None),
                'b' => pair(value(), None),
                'g' => pair(controlled.get(p.name).copied(), p.value),
                'f' => pair(controlled.get(p.name).copied(), None),
                'l' | 'v' => pair(branch, Some(f64::INFINITY)),
                _ => pair(branch, None),
            }
        })
        .collect()
}
