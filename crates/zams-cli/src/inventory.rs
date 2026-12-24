//! Elaborated element identity and terminal flows shared by ERC and the doctor.
use crate::{
    analysis::op::DeviceIndex,
    deck::LoadedDeck,
    devices::{BehaviorKind, Extra},
    expr::Expr,
};
use zams_solve::{voltage, Circuit, SourceLine};

pub struct Part<'a> {
    pub name: &'a str,
    pub kind: char,
    pub pins: Vec<&'a str>,
    pub loc: Option<&'a SourceLine>,
    pub native: Option<usize>,
    pub value: Option<f64>,
    pub law: Option<&'a Expr>,
    pub index: usize,
}
pub fn parts<'a>(deck: &'a LoadedDeck, c: Option<&Circuit>) -> Vec<Part<'a>> {
    let mut counts = [0usize; 128];
    let mut parts = vec![];
    for e in deck.elements() {
        let native = c
            .and_then(|c| DeviceIndex::get(deck, c, &e.name))
            .and_then(|(_, i)| i);
        let index = counts[e.kind as usize];
        if native.is_none() {
            counts[e.kind as usize] += 1;
        }
        parts.push(Part {
            name: &e.name,
            kind: e.kind,
            pins: e.nodes.iter().map(String::as_str).collect(),
            loc: e.location.as_ref(),
            native,
            index,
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
                    BehaviorKind::Current => 'b',
                    BehaviorKind::Voltage | BehaviorKind::Measurement => 'v',
                    BehaviorKind::Resistance { .. } => 'r',
                    BehaviorKind::Flux => 'l',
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
        let index = counts[kind as usize];
        counts[kind as usize] += 1;
        parts.push(Part {
            name,
            kind,
            pins,
            law,
            value,
            index,
            native: None,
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

pub struct Sample {
    pub currents: Vec<f64>,
    pub conductance: Option<f64>,
}
pub fn sample(parts: &[Part], c: &Circuit, x: &[f64], t: f64, tran: bool) -> Vec<Sample> {
    let controlled: std::collections::BTreeMap<_, _> = c.controlled_currents(x).collect();
    let mos = c.mos_terminal_flows(x);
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
            if let Some(i) = p.native {
                let [id, ids, ig, is, ib, gds] = c
                    .info_opvars(i, x, ["id", "ids", "ig", "is", "ib", "gds"])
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
            match p.kind {
                'm' | 'q' => {
                    let currents = if p.kind == 'm' {
                        mos.get(p.index)
                    } else {
                        bjt.get(p.index)
                    }
                    .cloned()
                    .unwrap_or_default();
                    let v = read(p.pins[0]) - read(p.pins[2]);
                    let conductance = if v.abs() > 1e-12 {
                        currents.first().map(|i| (i / v).abs())
                    } else if p.kind == 'm' {
                        c.mos1_points(x)
                            .nth(p.index)
                            .and_then(|p| p.ok())
                            .map(|p| p.gds)
                    } else {
                        c.bjt_point(p.index, x).ok().map(|p| p.gds)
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
                    let g = c.switch_conductance(p.index);
                    pair(branch.or_else(|| g.map(|g| dv * g)), g)
                }
                'd' => c
                    .diode_bias(p.index, x)
                    .map_or_else(|| pair(None, None), |(i, g)| pair(Some(i), Some(g))),
                'i' => pair(c.source_bias(p.name, t, tran).or_else(value), None),
                'b' => pair(value(), None),
                'g' | 'f' => pair(controlled.get(p.name).copied(), None),
                'l' | 'v' => pair(branch, Some(f64::INFINITY)),
                _ => pair(branch, None),
            }
        })
        .collect()
}
