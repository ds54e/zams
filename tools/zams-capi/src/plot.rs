//! ABI 1 numeric plots from the same public sweep and dense-output APIs.
use crate::{
    ffi::builtin_builder,
    invalid,
    session::{AnalysisKind, Columns},
    solve,
    transient::Noise as TransientNoise,
    Error, Result,
};
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{
    linear::Backend, voltage, Circuit, Complex64, Node, Simulator, SpiceDeck, GROUND,
};

type Probe = (String, Node, Node);

pub fn probes(circuit: &Circuit, saves: &[String]) -> Result<Vec<Probe>> {
    let mut labels = vec![];
    if saves.is_empty() || saves.iter().any(|s| s == "all") {
        let mut v: Vec<_> = circuit
            .named_voltages()
            .map(|(name, _)| format!("v({name})"))
            .collect();
        let mut i: Vec<_> = circuit
            .named_branches()
            .map(|(name, _)| format!("i({name})"))
            .collect();
        v.sort();
        i.sort();
        labels.extend(v);
        labels.extend(i);
    }
    let mut seen = BTreeSet::new();
    labels.extend(
        saves
            .iter()
            .filter(|s| !matches!(s.as_str(), "all" | "dc" | "ac" | "tran" | "op"))
            .cloned(),
    );
    labels
        .into_iter()
        .filter(|s| seen.insert(s.clone()))
        .map(|name| {
            let missing = || Error::Parse(format!("unknown probe {name}"));
            let node = |n| circuit.probe_node(n).ok_or_else(missing);
            let (p, n) =
                if let Some(key) = name.strip_prefix("i(").and_then(|s| s.strip_suffix(')')) {
                    (circuit.branch(key).ok_or_else(missing)?, GROUND)
                } else {
                    let pair = name
                        .strip_prefix("v(")
                        .and_then(|s| s.strip_suffix(')'))
                        .unwrap_or(&name);
                    let (a, b) = pair.split_once(',').unwrap_or((pair, "0"));
                    (node(a)?, node(b)?)
                };
            Ok((name, p, n))
        })
        .collect()
}

pub fn append(
    columns: &mut Columns,
    deck: &SpiceDeck,
    saves: &[String],
    axes: BTreeMap<String, f64>,
    kind: AnalysisKind,
    workers: usize,
) -> Result<()> {
    use AnalysisKind::*;
    let names: &[&str] = match kind {
        Op => &[],
        Dc if deck.dc2.is_some() => &["outer_value", "inner_value"],
        Dc => &["source_value"],
        Tran => &["time_s"],
        Ac => &["frequency_hz"],
        Sp => return Err(Error::Missing("missing .sp analysis".into())),
        Noise => return Err(Error::Missing("missing .noise analysis".into())),
    };
    let mut circuit = builtin_builder(deck)?.build().map_err(solve)?;
    circuit.set_osdi_workers(workers);
    let probes = probes(&circuit, saves)?;
    let mut labels: Vec<_> = axes.keys().cloned().collect();
    labels.extend(names.iter().map(|s| s.to_string()));
    for (name, _, _) in &probes {
        if kind == Ac {
            labels.extend([format!("real({name})"), format!("imag({name})")]);
        } else {
            labels.push(name.clone());
        }
    }
    if columns.is_empty() {
        columns.extend(labels.into_iter().map(|name| (name, vec![])));
    } else if columns.iter().map(|(k, _)| k).ne(&labels) {
        return Err(Error::Unsupported("sweep changed output columns".into()));
    }
    let mut sample = |x: &[f64], read: &dyn Fn(Node) -> f64| {
        let mut row = columns.iter_mut();
        for v in axes.values().chain(x) {
            row.next().unwrap().1.push(*v);
        }
        for (_, p, n) in &probes {
            row.next().unwrap().1.push(read(*p) - read(*n));
        }
    };
    match kind {
        Sp | Noise => unreachable!(),
        Op => {
            let x = circuit
                .operating_point(None, None, &Backend::Auto)
                .map_err(solve)?;
            sample(&[], &|n| voltage(&x, n));
        }
        Dc => {
            if let (Some(inner), Some(outer)) = (&deck.dc, &deck.dc2) {
                for pt in circuit
                    .dc_sweep_nested(inner, outer, &Backend::Auto)
                    .map_err(solve)?
                {
                    sample(&[pt.outer, pt.inner], &|n| voltage(&pt.x, n));
                }
            } else {
                let values;
                let (name, grid) = if let Some((source, grid)) = &deck.dc_list {
                    (source, grid)
                } else {
                    let dc = deck
                        .dc
                        .as_ref()
                        .ok_or_else(|| Error::Missing("missing .dc analysis".into()))?;
                    values = dc.values().map_err(solve)?;
                    (&dc.source, &values)
                };
                single_dc(&mut circuit, name, grid, |v, x| {
                    sample(&[v], &|n| voltage(x, n))
                })?;
            }
        }
        Ac => {
            let ac = deck
                .ac
                .ok_or_else(|| Error::Missing("missing .ac analysis".into()))?;
            let frequencies = ac.frequencies().map_err(solve)?;
            let points = circuit
                .map_ac_frequencies_ref(&frequencies, None, workers, &Backend::Auto, |pt| {
                    let read = |n: Node| {
                        if n == GROUND {
                            Complex64::default()
                        } else {
                            pt.x[n.0]
                        }
                    };
                    probes
                        .iter()
                        .map(|&(_, p, n)| read(p) - read(n))
                        .collect::<Vec<_>>()
                })
                .map_err(solve)?;
            for (f, values) in frequencies.into_iter().zip(points) {
                let mut row = columns.iter_mut();
                for &v in axes.values() {
                    row.next().unwrap().1.push(v);
                }
                row.next().unwrap().1.push(f);
                for z in values {
                    row.next().unwrap().1.push(z.re);
                    row.next().unwrap().1.push(z.im);
                }
            }
        }
        Tran => {
            let (dt, stop) = deck
                .tran
                .ok_or_else(|| Error::Missing("missing .tran analysis".into()))?;
            if (stop - deck.tran_start) / dt > 1e7 {
                return Err(invalid("too many transient samples"));
            }
            let mut cfg = deck.transient_config().map_err(solve)?;
            cfg.osdi_workers = workers;
            cfg.spd_ldlt = circuit.sparse_rc_candidate();
            cfg.tral = Some(Default::default());
            if let Some(noise) = TransientNoise::from_options(deck)? {
                noise.apply(deck, stop, &mut cfg)?;
            }
            let mut sim = Simulator::new(circuit, cfg, vec![], !deck.tran_uic).map_err(solve)?;
            let mut index = 0u64;
            if deck.tran_start == 0. {
                sample(&[0.], &|n| sim.voltage(n));
                index = 1;
            }
            if !deck.tran_uic && !deck.ic.is_empty() {
                sim.jump().map_err(solve)?;
            }
            while sim.time < stop {
                let (step, _) = sim.step(stop).map_err(solve)?;
                loop {
                    let mut time = sim
                        .config
                        .noise_sample_time(deck.tran_start + dt * index as f64);
                    if stop - time <= 8. * f64::EPSILON * stop {
                        time = sim.config.noise_sample_time(stop).min(stop);
                    }
                    if time > step.end {
                        break;
                    }
                    if time <= step.start {
                        return Err(invalid("unrepresentable print interval"));
                    }
                    let u = (time - step.start) / (step.end - step.start);
                    let last = stop - time <= 8. * f64::EPSILON * stop;
                    sample(&[if last { stop } else { time }], &|n| step.node_at(n, u));
                    if last {
                        break;
                    }
                    index += 1;
                }
                sim.recycle_step(step);
            }
            sim.finish_transient().map_err(solve)?;
        }
    }
    Ok(())
}

// The ABI 1 batch grid uses a two-point secant, including its rounding.
// Circuit::dc_sweep_values also uses a quadratic predictor on smooth runs.
fn single_dc(
    c: &mut Circuit,
    name: &str,
    grid: &[f64],
    mut emit: impl FnMut(f64, &[f64]),
) -> Result<()> {
    let mut last: Option<Vec<f64>> = None;
    let mut prior: Option<Vec<f64>> = None;
    for (i, &v) in grid.iter().enumerate() {
        let bias = (name, v);
        let mut trial = None;
        if let (Some(a), Some(mut b)) = (&last, prior.take()) {
            let ratio = (v - grid[i - 1]) / (grid[i - 1] - grid[i - 2]);
            if ratio > 0. && ratio <= 2. && c.can_predict_dc() {
                for (y, &x) in b.iter_mut().zip(a) {
                    *y = ratio.mul_add(x - *y, x);
                }
                if b.iter().all(|v| v.is_finite()) {
                    trial = c
                        .try_dc_prediction(&b, bias, &Backend::Auto)
                        .map_err(solve)?;
                }
            }
        }
        let x = match trial {
            Some(x) => x,
            None => c
                .operating_point_at_with_prev_bias(
                    0.,
                    last.as_deref(),
                    Some(bias),
                    grid[..i].last().copied().filter(|&prev| prev != v),
                    &Backend::Auto,
                )
                .map_err(solve)?,
        };
        emit(v, &x);
        prior = last.replace(x);
    }
    Ok(())
}
