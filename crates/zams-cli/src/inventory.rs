//! Elaborated element identity and terminal flows shared by ERC and the doctor.
use crate::{
    analysis::op::model_polarity,
    deck::{osdi_instance, LoadedDeck},
    devices::{BehaviorKind, Control, Extra},
    expr::Expr,
};
use std::{cell::OnceCell, collections::BTreeMap, rc::Rc};
use zams_solve::{voltage, ChannelDrive, Circuit, MosType, SourceLine, SpiceElement};

// Only primitive stamps consume an ordinal in their device family. In
// particular neither OSDI nor the built-in BSIM4 evaluator owns a MOS1 slot.
pub enum Stamp<'a> {
    Primitive(usize),
    Jfet(usize, Box<dyn Fn([f64; 3]) -> ChannelDrive>),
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
    fn bsim4(deck: &LoadedDeck, e: &SpiceElement, threshold: Option<f64>) -> Self {
        let kind = if model_polarity(deck, e) < 0. {
            MosType::Pmos
        } else {
            MosType::Nmos
        };
        // Retain the inconclusive verdict for an undeclared threshold.
        let threshold = threshold.filter(|_| {
            deck.models[&e.args[0]]
                .numeric
                .iter()
                .any(|(key, _)| matches!(key.as_str(), "vth0" | "vtho"))
        });
        Self { kind, threshold }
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
    pub fn diode_connected_bjt(&self) -> bool {
        self.kind == 'q' && matches!(self.pins.as_slice(), [c, b, e, ..] if b == c || b == e)
    }

    pub fn osdi(&self) -> Option<usize> {
        match self.stamp {
            Stamp::Osdi(i) => Some(i),
            _ => None,
        }
    }
}

// Only a scalar line without DC shunt loss reduces to a series resistor.
// The solver scales per-length R by the number of parallel copies.
fn ltra_resistance(deck: &LoadedDeck, e: &SpiceElement) -> Option<f64> {
    let card = deck.models.get(e.args.first()?)?;
    let get = |key| card.numeric.iter().find(|(k, _)| k == key).map(|p| p.1);
    if card.model_type != "ltra" || get("g").unwrap_or(0.) != 0. {
        return None;
    }
    let r = get("r")? / e.multiplier * get("len")?;
    (r.is_finite() && r > 0.).then_some(r)
}

// Only a VCCS sensing its own terminal difference is a conductance.
fn vccs_conductance(p: &str, n: &str, cp: &str, cn: &str, gain: f64) -> Option<f64> {
    if (p, n) == (cp, cn) {
        Some(gain)
    } else if (p, n) == (cn, cp) {
        Some(-gain)
    } else {
        None
    }
}

pub fn parts<'a>(
    deck: &'a LoadedDeck,
    c: Option<&Circuit>,
    mut bsim4_thresholds: impl Iterator<Item = f64>,
) -> Vec<Part<'a>> {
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
        (index, mos)
    };
    let mut probes = BTreeMap::new();
    let mut parts = vec![];
    let mut native = 0;
    for (ordinal, e) in deck.assembly_order() {
        let (stamp, mos) = if deck.builtin_bsim4_instance(e) {
            // Share a four-terminal probe for identical expanded cards.
            let mos = Mos::bsim4(deck, e, bsim4_thresholds.next());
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
            // Both variants occupy a JFET charge slot. Private RD/RS
            // rows only prevent the external-only channel probe.
            let (i, _) = primitive(e.kind);
            match deck.jfet_channel_drive(e) {
                Ok(channel) => (Stamp::Jfet(i, Box::new(channel)), None),
                Err(_) => (Stamp::Primitive(i), None),
            }
        } else if c.is_some() && osdi_instance(deck, e) {
            // Assembly order is authoritative. Probe aliases are for user
            // lookups and can collide with another element's spelling.
            let i = native;
            native += 1;
            (Stamp::Osdi(i), None)
        } else {
            let (i, mos) = primitive(e.kind);
            (Stamp::Primitive(i), mos)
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
        let scalar = || e.args.first().and_then(|s| crate::expr::scalar(s).ok());
        let value = match (e.kind, pins.as_slice()) {
            ('o', _) => ltra_resistance(deck, e),
            ('g', [p, n, cp, cn]) => scalar().and_then(|g| vccs_conductance(p, n, cp, cn, g)),
            ('g', _) => None,
            _ => scalar(),
        };
        parts.push((
            ordinal,
            Part {
                name: &e.name,
                kind,
                pins,
                loc: e.location.as_ref(),
                stamp,
                mos,
                value,
                law: None,
            },
        ));
    }
    // Model and terminal slots follow assembly, reports follow the deck.
    parts.sort_unstable_by_key(|(ordinal, _)| *ordinal);
    let mut parts: Vec<_> = parts.into_iter().map(|(_, part)| part).collect();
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
                    BehaviorKind::Current
                    | BehaviorKind::Relay(_)
                    | BehaviorKind::Poly { voltage: false, .. } => 'b',
                    BehaviorKind::Voltage
                    | BehaviorKind::Measurement
                    | BehaviorKind::Poly { voltage: true, .. } => 'v',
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
            Extra::Resistor(name, [p, n], r) => (name, 'r', vec![p, n], None, Some(r.ohms())),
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
                let g = if td.is_some_and(|delay| delay > 0.) {
                    None
                } else {
                    vccs_conductance(p, n, cp, cn, *gain)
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
        let (i, mos) = primitive(kind);
        parts.push(Part {
            name,
            kind,
            pins,
            law,
            value,
            stamp: Stamp::Primitive(i),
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
    // Keep directional derivatives and slew separate from the passive G_th stamp.
    pub drive: Option<ChannelDrive>,
    // A terminal Jacobian can establish a passive drive even when the
    // operating-point outputs required for current-path checks are incomplete.
    pub missing_native_gds: bool,
}

// Only passive small-signal drive belongs in the conductance Laplacian.
// Let each model supply its own subthreshold law at the actual bias.
fn channel(gds: f64) -> Option<f64> {
    gds.is_finite().then(|| gds.max(0.))
}

// Reduce the passive branch to its external pins. The assembled resistance
// already accounts for parallel copies, geometry and temperature.
fn series_channel(gds: f64, resistance: f64) -> Option<f64> {
    let g = channel(gds)?;
    if !resistance.is_finite() || resistance < 0. {
        return None;
    }
    Some(if resistance == 0. || g == 0. {
        g
    } else {
        (g.recip() + resistance).recip()
    })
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
            .get_or_init(|| self.deck.bsim4_probe(self.element).ok())
            .as_ref()?;
        // Sample the resistive stamp, excluding displacement current. The solver
        // rejects four-pin replay if the model also needs private bias rows.
        let currents = probe.dc_residual(0., &pins).ok()?;
        let reversed = match self.kind {
            MosType::Nmos => pins[0] < pins[2],
            MosType::Pmos => pins[0] > pins[2],
        };
        let (d, s) = if reversed { (2, 0) } else { (0, 2) };
        // Cross derivatives exclude the terminal-to-bulk junctions.
        let Ok((g, _)) = probe.jacobians(0., &pins) else {
            return Some(Sample {
                currents,
                ..Sample::default()
            });
        };
        // The source derivative includes body effect. Recover gmbs by
        // common-mode invariance without using the junction-loaded bulk column.
        let gds = -g.get(s, d);
        let gm = g.get(d, 1);
        let gmbs = -g.get(d, s) - (gds + gm);
        // For slew only, subtract source leakage with the channel at zero Vds.
        let current = if pins[d] == pins[s] {
            0.
        } else {
            let mut zero = pins;
            zero[d] = pins[s];
            probe
                .dc_residual(0., &zero)
                .map_or(f64::NAN, |idle| idle[s] - currents[s])
        };
        Some(Sample {
            currents,
            conductance: channel(gds),
            drive: Some(ChannelDrive {
                reversed,
                current,
                drain_conductance: gds,
                gm,
                gmbs,
            }),
            ..Sample::default()
        })
    }
}

pub fn sample(parts: &[Part], c: &Circuit, x: &[f64], t: f64, tran: bool) -> Vec<Sample> {
    let controlled: BTreeMap<_, _> = c.controlled_currents(x).collect();
    let mos = c.mos_terminal_flows(x);
    let channels: Vec<_> = c
        .mos_models_with_series()
        .map(|(m, r)| {
            let drive = m.channel_drive(&m.terminals.map(|node| voltage(x, node)));
            (
                series_channel(drive.drain_conductance, r),
                (r == 0.).then_some(drive),
            )
        })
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
                ..Sample::default()
            };
            let index = match &p.stamp {
                Stamp::Primitive(i) => *i,
                Stamp::Jfet(_, probe) => {
                    let [d, g, s] = p.pins.as_slice() else {
                        return Sample::default();
                    };
                    let drive = probe([*d, *g, *s].map(read));
                    return Sample {
                        conductance: channel(drive.drain_conductance),
                        drive: Some(drive),
                        ..Sample::default()
                    };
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
                        conductance: c.osdi_channel_conductance(*i, x, t).ok().and_then(channel),
                        missing_native_gds: !gds.is_some_and(f64::is_finite),
                        ..Sample::default()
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
                'm' => {
                    let (conductance, drive) = channels.get(index).copied().unwrap_or_default();
                    Sample {
                        currents: mos.get(index).cloned().unwrap_or_default(),
                        conductance,
                        drive,
                        ..Sample::default()
                    }
                }
                'q' => {
                    let currents = bjt.get(index).cloned().unwrap_or_default();
                    if p.diode_connected_bjt() {
                        // A single two-terminal slope includes the tied lead's
                        // current. A separate gm path would bypass series loads.
                        return Sample {
                            currents,
                            conductance: c.bjt_base_conductance(index, x, [f64::INFINITY; 2]),
                            ..Sample::default()
                        };
                    }
                    let point = c.bjt_point(index, x).ok();
                    let series = c.bjt_series_resistance(index);
                    let conductance = point.as_ref().and_then(|p| {
                        // The collector row keeps physical pin order. In
                        // inverse operation gds includes the active gain.
                        let forward = channel(p.gds)?;
                        let reverse = channel(p.gds + p.gm)?;
                        series_channel(forward.min(reverse), series?)
                    });
                    // Keep C/E fixed even in saturation, where Ic can vanish.
                    let drive = point
                        .filter(|_| series == Some(0.))
                        .zip(currents.first())
                        .map(|(q, &current)| ChannelDrive {
                            reversed: false,
                            current,
                            drain_conductance: q.gds,
                            gm: q.gm,
                            gmbs: 0.,
                        });
                    Sample {
                        currents,
                        conductance,
                        drive,
                        ..Sample::default()
                    }
                }
                'r' => {
                    let g = value().map(f64::recip);
                    pair(branch.or_else(|| g.map(|g| dv * g)), g)
                }
                's' | 'w' => {
                    let g = c.switch_conductance_at(index, x);
                    pair(branch.or_else(|| g.map(|g| dv * g)), g)
                }
                'd' => c.diode_bias(index, x).map_or_else(
                    || pair(None, None),
                    |(i, g)| {
                        let drive = c
                            .diode_series_resistance(index)
                            .and_then(|r| series_channel(g, r))
                            .filter(|_| i.is_finite())
                            .map(|g| if i > 0. { g } else { 0. });
                        pair(Some(i), drive)
                    },
                ),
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
