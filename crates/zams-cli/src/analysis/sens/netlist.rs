//! Shared SPICE design gradients for consumers of scalar netlist metrics.
//! The design stencil maps top-level parameters to primitive arguments by
//! elaboration only. Each bias/frequency shares one solve across readouts.
use super::{circuit, lti, Backend, Column, Flags, LoadedDeck, Node, Request, Result, Work};
use crate::probe_core::Component;
use std::collections::BTreeMap;
use zams_cli::campaign::center::{
    MetricGradient, NetlistGradientProvider, NetlistGradients, NetlistPoint,
};
use zams_cli::crossing_contract::fraction;
use zams_solve::{Circuit, Complex64, SensitivityPoint};

pub(crate) struct DesignAdjoint;

type Pair = (Node, Node);
type Row = std::result::Result<MetricGradient, String>;

struct Contribution {
    row: usize,
    component: Component,
    weight: f64,
}

// Collapse duplicate probes, including the two ends of interpolated AC FINDs.
type Readouts = BTreeMap<usize, BTreeMap<Pair, Vec<Contribution>>>;

fn bind(
    deck: &LoadedDeck,
    c: &Circuit,
    frequencies: &[f64],
    metric: &str,
    row: usize,
    outputs: &mut Readouts,
) -> Result<()> {
    let mut add = |index, pair, component, weight| {
        outputs
            .entry(index)
            .or_default()
            .entry(pair)
            .or_default()
            .push(Contribution {
                row,
                component,
                weight,
            });
    };
    if metric.starts_with("v(") || metric.starts_with("i(") {
        let pair = deck.resolve_pair(metric, c)?;
        if frequencies.is_empty() {
            add(0, pair, Component::Real, 1.);
        } else {
            add(frequencies.len() - 1, pair, Component::Magnitude, 1.);
        }
        return Ok(());
    }
    let measure = deck
        .measures
        .iter()
        .find(|m| {
            m.analysis == "ac" && !frequencies.is_empty() && m.name.eq_ignore_ascii_case(metric)
        })
        .ok_or_else(|| format!("unsupported or design-dependent measurement {metric}"))?;
    let (signal, hz, _) = measure.wire_objective()?;
    if signal.component == Component::Phase {
        return Err("unwrapped phase requires the complete sweep".into());
    }
    let pair = signal.nodes(c)?;
    // Match MC by interpolating between projected samples on its sweep grid.
    let index = frequencies.partition_point(|&f| f < hz);
    if frequencies.get(index) == Some(&hz) {
        add(index, pair, signal.component, 1.);
    } else if index > 0 && index < frequencies.len() {
        let weight = fraction(frequencies[index - 1], frequencies[index], hz);
        add(index - 1, pair, signal.component, 1. - weight);
        add(index, pair, signal.component, weight);
    } else {
        return Err("FIND outside the AC grid".into());
    }
    Ok(())
}

fn accumulate(
    row: &mut MetricGradient,
    part: &Contribution,
    point: &SensitivityPoint,
    indices: &BTreeMap<String, usize>,
    columns: &[Column],
) -> Result<()> {
    let v = point.output;
    let mag = v.abs();
    let (value, re, im) = match part.component {
        Component::Real => (v.re, 1., 0.),
        Component::Imaginary => (v.im, 0., 1.),
        Component::Phase => return Err("unsupported phase".into()),
        _ if mag == 0. => return Err("non-differentiable AC magnitude at zero".into()),
        Component::Magnitude => (mag, v.re / mag, v.im / mag),
        Component::Decibels => {
            let gain = (20. / std::f64::consts::LN_10) / mag;
            (20. * mag.log10(), gain * (v.re / mag), gain * (v.im / mag))
        }
    };
    row.value += part.weight * value;
    for (g, column) in row.gradient.iter_mut().zip(columns) {
        let mut d = Complex64::default();
        for (axis, scale) in column {
            let derivative = indices
                .get(axis)
                .and_then(|&i| point.derivatives.get(i))
                .ok_or_else(|| format!("missing primitive derivative for {axis}"))?;
            d += *derivative * *scale;
        }
        *g += part.weight * (re * d.re + im * d.im);
        if !g.is_finite() {
            return Err("nonfinite design derivative".into());
        }
    }
    Ok(())
}

// The final applied bias may be short of .dc STOP. A swept source
// overwrites its nominal card value, including any design dependence.
fn final_dc(deck: &mut LoadedDeck, columns: &mut [Column]) -> Result<()> {
    let (source, last) = if let Some(list) = &deck.dc_list {
        (
            list.source.clone(),
            *list.values.last().ok_or("empty DC list")?,
        )
    } else if let Some(sweep) = &deck.dc {
        crate::limits::dc(sweep, None)?;
        (
            sweep.source.clone(),
            *sweep.values()?.last().ok_or("empty DC sweep")?,
        )
    } else {
        return Ok(());
    };
    let axis = format!("{}.dc", deck.element_name(&source)?.to_ascii_lowercase());
    deck.set_dc_source(&source, last)?;
    for column in columns {
        column.remove(&axis);
    }
    Ok(())
}

fn prepare(point: &NetlistPoint) -> Result<(Circuit, Vec<f64>, Vec<Column>, LoadedDeck)> {
    if point.axes.len() != point.design.len() {
        return Err("expected one design value per axis".into());
    }
    let analysis = match point.analysis {
        "op" | "dc" => "dc",
        "ac" => "ac",
        _ => return Err(format!("unsupported adjoint analysis {}", point.analysis).into()),
    };
    let mut flags = Flags::from([("--param-seed".into(), point.seed.to_string())]);
    if let Some(temp) = point.temp_c {
        flags.insert("--temp".into(), temp.to_string());
    }
    for (key, value) in point.axes.iter().zip(point.design).chain(point.params) {
        crate::collect_override(&mut flags, "--set".into(), &format!("{key}={value}"))?;
    }
    let request = Request {
        path: point.deck,
        flags: &flags,
        workers: 1,
        analysis,
        probes: vec![],
    };
    let mut deck = request.load(None)?;
    let mut work = Work::default();
    let mut columns = Vec::with_capacity(point.axes.len());
    // A moving FIND coordinate or PARAM expression changes the measurement
    // without changing the circuit. Only fixed measurement cards are eligible
    // for the pullback. Keep the usual strict checks on all circuit inputs.
    let mut fixed: Vec<_> = std::mem::take(&mut deck.measures)
        .into_iter()
        .enumerate()
        .collect();
    for name in point.axes {
        let key = name.to_ascii_lowercase();
        let x = *deck
            .parameters
            .get(&key)
            .ok_or_else(|| format!("unknown parameter {name}"))?;
        let h = request.step(&deck, &key, x, &mut work);
        let column = request
            .stencil_with(&deck, &key, x, h, &mut work, |side| {
                fixed.retain(|(i, m)| side.measures.get(*i) == Some(m));
                side.measures.clear();
            })?
            .ok_or_else(|| format!("unsupported or nonsmooth parameter mapping for {name}"))?;
        columns.push(column);
    }
    deck.measures = fixed.into_iter().map(|(_, m)| m).collect();
    if point.analysis == "dc" {
        final_dc(&mut deck, &mut columns)?;
    }
    let frequencies = if analysis == "ac" {
        lti::prepare_sweep(&deck, "ac", &flags)?
    } else {
        vec![]
    };
    let c = circuit(&deck)?;
    c.set_osdi_workers(1);
    if !deck.resistances(&c)?.is_empty() {
        return Err("behavioral resistance requires bias verification".into());
    }
    Ok((c, frequencies, columns, deck))
}

impl NetlistGradientProvider for DesignAdjoint {
    fn gradients(&self, point: NetlistPoint<'_>, max_forwards: u64) -> Option<NetlistGradients> {
        let (c, frequencies, columns, deck) = match prepare(&point) {
            Ok(data) => data,
            Err(e) => {
                return Some(NetlistGradients {
                    rows: point.metrics.iter().map(|_| Err(e.to_string())).collect(),
                    forward_solves: 0,
                    adjoint_solves: 0,
                })
            }
        };
        let mut outputs = Readouts::new();
        let mut rows: Vec<Row> = point
            .metrics
            .iter()
            .enumerate()
            .map(|(i, metric)| {
                bind(&deck, &c, &frequencies, metric, i, &mut outputs)
                    .map(|()| MetricGradient {
                        value: 0.,
                        gradient: vec![0.; columns.len()],
                    })
                    .map_err(|e| e.to_string())
            })
            .collect();
        let forward_solves = outputs.len() as u64;
        if forward_solves > max_forwards {
            return None;
        }
        let mut adjoint_solves = 0;
        for (index, group) in outputs {
            let pairs: Vec<_> = group.keys().copied().collect();
            let table = if frequencies.is_empty() {
                c.dc_design(&pairs, &Backend::Auto)
            } else {
                c.ac_design(frequencies[index], &pairs, &Backend::Auto)
            };
            let table = match table {
                Ok(table) => table,
                Err(e) => {
                    for part in group.values().flatten() {
                        rows[part.row] = Err(e.to_string());
                    }
                    continue;
                }
            };
            adjoint_solves += table.points.len() as u64;
            let indices: BTreeMap<_, _> = table
                .parameters
                .iter()
                .enumerate()
                .map(|(i, (name, _))| (name.to_ascii_lowercase(), i))
                .collect();
            if table.parameters.len() != indices.len() || table.points.len() != pairs.len() {
                for part in group.values().flatten() {
                    rows[part.row] = Err("ambiguous or incomplete sensitivity table".into());
                }
                continue;
            }
            for (sample, parts) in table.points.iter().zip(group.values()) {
                for part in parts {
                    let row = &mut rows[part.row];
                    if let Ok(gradient) = row {
                        if let Err(e) = accumulate(gradient, part, sample, &indices, &columns) {
                            *row = Err(e.to_string());
                        }
                    }
                }
            }
        }
        Some(NetlistGradients {
            rows,
            forward_solves,
            adjoint_solves,
        })
    }
}
