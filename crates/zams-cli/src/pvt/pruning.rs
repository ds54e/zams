//! Cold PVT sweeps. Bound the elaborated circuit at each interior point, so
//! process and temperature expressions need no monotonicity assumptions.
use super::Corner;
use crate::{
    deck::{dc_source_value, DeckPlan, LoadedDeck, Probe},
    devices::{BehaviorKind, Control, Extra},
    outcome, quoted, Exit, Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
    path::Path,
};
use zams_solve::{
    corner_pruning::{AdjointCornerPruner, CornerSpec, Direction, ScreenStatus},
    linear::Backend,
    voltage, ActiveStampSummary, BranchPool, Circuit, CircuitBuilder, Node, SensOutput, GROUND,
};

type Flags = BTreeMap<String, String>;
type Coordinates = BTreeMap<String, f64>;

struct Point<'a> {
    name: &'a str,
    step: usize,
    coordinates: Coordinates,
    value: Option<f64>,
    interval: Option<[f64; 2]>,
    gradient: Option<f64>,
}

fn options(corner: &Corner, prune: bool) -> Result<Flags> {
    let flags = crate::parse_flags(
        corner.args().cloned(),
        &[
            "--analysis",
            "--probe",
            "--set",
            "--temp",
            "--threads",
            "--worst",
            "--source",
            "--prune-safety",
        ],
    )?
    .ok_or("unexpected study help")?;
    if flags.get("--analysis").is_some_and(|s| s != "op") {
        return Err("expected --analysis op and stdout JSON or -o FILE.json".into());
    }
    if !prune && (flags.contains_key("--prune-safety") || flags.contains_key("--source")) {
        return Err("--source and --prune-safety require --prune".into());
    }
    Ok(flags)
}

// Bound an accepted OP including the residual permitted by dc_converged.
// The conductances below are actual stamps, after model, option, temperature
// and parameter substitution. Unknown stamp families require an exact solve.
fn enclosure(
    deck: &LoadedDeck,
    c: &Circuit,
    (p, n): (Node, Node),
    defaults: [f64; 3],
) -> Option<[f64; 2]> {
    // Compare effective tolerances after all deck overrides.
    let tolerances = c.newton_tolerances();
    if tolerances
        .into_iter()
        .zip(defaults)
        .any(|(active, default)| !active.is_finite() || active > default)
    {
        return None;
    }
    let network = c.passive_linear_decomposition();
    let mut rails = BTreeMap::new();
    let mut branches = BTreeSet::new();
    let mut peak = 1.0_f64;
    for e in deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'r'))
    {
        let a = c.probe_node(&e.nodes[0])?;
        let b = c.probe_node(&e.nodes[1])?;
        // A self-connected resistor has no triplets to check for passivity.
        if a == b {
            return None;
        }
        if e.kind == 'r' {
            continue;
        }
        let v = dc_source_value(&e.args)?;
        let (node, value) = match (a, b) {
            (node, GROUND) => (node, v),
            (GROUND, node) => (node, -v),
            _ => return None,
        };
        if rails.insert(node.0, value).is_some() {
            return None;
        }
        branches.insert(c.branch(&e.name)?.0);
        peak = peak.max(v.abs());
    }
    if network.active
        != (ActiveStampSummary {
            voltage_sources: rails.len(),
            ..Default::default()
        })
        || network.g_lin.len() > 1_000_000
    {
        return None;
    }
    let mut rows = vec![(0., 0.); c.initial().len()];
    // Exclude auxiliary KVL rows (including tiny signed R cards). Only
    // the independent supply branches may be non-voltage unknowns.
    if c.named_voltages().count() + branches.len() != rows.len() {
        return None;
    }
    // g_lin preserves individual stamps, including RSHUNT. Check each
    // before accumulation so parallel positive and negative R cannot cancel.
    // GMIN applies to junctions, excluded above. Clean OP has no continuation shunt.
    for &(i, j, stamp) in &network.g_lin {
        let g = if i == j { stamp } else { -stamp };
        if !g.is_normal() || g <= 0. || branches.contains(&i) || branches.contains(&j) {
            return None;
        }
        if i == j {
            rows[i].0 += g;
        } else if !rails.contains_key(&j) {
            rows[i].1 += g;
        }
    }

    // Let M bound all node magnitudes. At each free node with diagonal G,
    // |G v - sum(g_j v_j)| <= A + 1e-5 G M. Regardless of RELTOL,
    // dc_converged allows ABSTOL + 1e-10 sum |I| or the roundoff cap
    // 1e-9 + 1e-6 sum |I|, with sum |I| <= 2 G M. The slack
    // covers binary64 sums/products (at most 10^6 terms), KVL and rounding.
    // Require at least 10% direct conductance to fixed rails. At the largest
    // excursion E beyond the rails this gives .1 E <= A/G + 1e-5 (peak+E).
    let [_, abstol, vntol] = tolerances;
    let absolute = 2. * abstol.max(1e-9);
    // A grounded source satisfies |v - V| <= min(VNTOL, 1e-12)
    // + 1e-10 (|v| + |V|). Allow for both magnitudes and rounding.
    let rail_error = 2. * vntol.min(1e-12) + 1e-9 * peak;
    let mut drop = 0_f64;
    for (i, &(g, free)) in rows.iter().enumerate() {
        if rails.contains_key(&i) || branches.contains(&i) {
            continue;
        }
        if !g.is_normal() || free > 0.89 * g {
            return None;
        }
        drop = drop.max(absolute / g);
    }
    let excursion = 12. * (drop + 1e-5 * peak);
    let limit = peak + excursion;
    if !limit.is_finite() || rows.iter().any(|&(g, _)| !(4. * limit * g).is_finite()) {
        return None;
    }
    // One KCL interval pass at each probe terminal. Other unknown nodes
    // retain the full rail enclosure, with no guessed operating voltages.
    let terminal = |node: zams_solve::Node| {
        if node == GROUND {
            return (0., 0.);
        }
        if let Some(&v) = rails.get(&node.0) {
            return (v, rail_error);
        }
        let (g, free) = rows[node.0];
        let mut drive = 0.;
        for &(i, j, weight) in &network.g_lin {
            if i == node.0 {
                if let Some(v) = rails.get(&j) {
                    drive -= weight * v;
                }
            }
        }
        (drive / g, (free * limit + absolute) / g + 1e-5 * limit)
    };
    let (vp, ep) = terminal(p);
    let (vn, en) = terminal(n);
    let radius = (ep + en + 1e-12 * limit).next_up();
    let lo = (vp - vn - radius).next_down();
    let hi = (vp - vn + radius).next_up();
    (lo.is_finite() && hi.is_finite()).then_some([lo, hi])
}

// Cold OP admits static controlled sources as well as native SPICE
// stamps. The enclosure has its own, narrower passive RC gate below.
fn static_extra(device: &Extra) -> bool {
    match device {
        Extra::Nodeset(..) | Extra::Resistor(..) | Extra::Mutual(..) => true,
        Extra::Linear { control, .. } => {
            !matches!(control, Control::Voltage { td: Some(t), .. } if *t > 0.)
        }
        Extra::Behavior {
            kind:
                BehaviorKind::Current
                | BehaviorKind::Voltage
                | BehaviorKind::Poly { .. }
                | BehaviorKind::Resistance { .. },
            expr,
            td,
            ..
        } => !expr.time_dependent(true) && td.is_none_or(|t| t == 0.),
        _ => false,
    }
}

fn load(plan: &DeckPlan<'_>, id: usize) -> Result<LoadedDeck> {
    let d = plan.point(id, &plan.models)?;
    if d.tran.is_some()
        || d.dc.is_some()
        || d.ac.is_some()
        || d.dc_list.is_some()
        || d.tf.is_some()
        || d.noise.is_some()
        || d.stb.is_some()
        || d.sens.is_some()
        || !d.four.is_empty()
        || d.extra.iter().any(|(device, _)| !static_extra(device))
        || !d.libraries.is_empty()
        || !d.typed.is_empty()
        || !d.nports.is_empty()
        || !d.rf.lines.is_empty()
        || !d.measures.is_empty()
        || !d.soa.is_empty()
        || d.elements().iter().any(|e| {
            // The OP reader already selected any explicit DC bias.
            matches!(e.kind, 's' | 'w' | 't' | 'o')
                || matches!(e.kind, 'v' | 'i') && dc_source_value(&e.args).is_none()
                || crate::deck::osdi_instance(&d, e)
        })
    {
        return Err("study sim OP requires a static built-in SPICE deck without other analyses or measurements".into());
    }
    Ok(d)
}

fn sweep(
    plan: &DeckPlan<'_>,
    flags: &Flags,
    spec: &CornerSpec,
    points: &mut [Point<'_>],
    workers: usize,
    safety: Option<f64>,
) -> Result<()> {
    let build = |id| {
        load(plan, id)
            .and_then(|d| d.circuit())
            .map_err(|e| zams_api::AmsError::ProtocolViolation(format!("OP point {id}: {e}")))
    };
    let Some(safety) = safety else {
        // Keep point construction and probe binding in the input phase.
        // Return solve failures separately in declaration order.
        let values = BranchPool::map_sweep(
            points.len(),
            workers,
            || Ok(()),
            |_, id| {
                let mut c = build(id)?;
                c.set_osdi_workers(1);
                let (p, n) = spec.output.resolve(&c)?;
                Ok(c.operating_point(None, None, &Backend::Auto)
                    .map(|bias| voltage(&bias, p) - voltage(&bias, n)))
            },
        )?;
        outcome::phase(Exit::Exec);
        for (point, v) in points.iter_mut().zip(values) {
            let v = v?;
            if !v.is_finite() {
                return Err("non-finite corner value".into());
            }
            point.value = Some(v);
        }
        return Ok(());
    };

    let mut ranges = BTreeMap::new();
    for point in points.iter() {
        for (name, &v) in &point.coordinates {
            let (lo, hi) = ranges.entry(name).or_insert((v, v));
            *lo = lo.min(v);
            *hi = hi.max(v);
        }
    }
    ranges.retain(|_, (lo, hi)| lo != hi);
    let boundary = |point: &Point<'_>| {
        ranges.is_empty()
            || ranges.iter().any(|(name, &(lo, hi))| {
                point
                    .coordinates
                    .get(*name)
                    .is_none_or(|&v| v == lo || v == hi)
            })
    };
    let nominal = points
        .iter()
        .position(boundary)
        .ok_or("missing PVT boundary")?;
    let source = if let Some(name) = flags.get("--source") {
        name.to_ascii_lowercase()
    } else {
        load(plan, nominal)?
            .elements()
            .iter()
            .find(|e| e.kind == 'v' && dc_source_value(&e.args).is_some())
            .ok_or("--prune needs an independent DC voltage source")?
            .name
            .clone()
    };
    let defaults = CircuitBuilder::new().newton_tolerances();
    let prepare = |id: usize| -> Result<_> {
        let d = load(plan, id)?;
        let v = d
            .elements()
            .iter()
            .find(|e| e.name == source && e.kind == 'v')
            .and_then(|e| dc_source_value(&e.args))
            .ok_or_else(|| format!("expected DC voltage source {source} at point {id}"))?;
        // Validate even boundary points before screening can enter a solve.
        let circuit = d.circuit()?;
        let output = spec.output.resolve(&circuit)?;
        // The front end can store .nodeset in extra or in the base deck.
        // Preserve both kinds of hints on the cold solve.
        let bound = if boundary(&points[id])
            || !d.ic.is_empty()
            || !d.nodeset.is_empty()
            || !d.extra.is_empty()
            || d.elements()
                .iter()
                .any(|e| !matches!(e.kind, 'r' | 'c' | 'v'))
        {
            None
        } else {
            enclosure(&d, &circuit, output, defaults)
        };
        Ok(([v], bound))
    };
    let prepared = BranchPool::map_sweep(
        points.len(),
        workers,
        || Ok(()),
        |_, id| {
            prepare(id)
                .map_err(|e| zams_api::AmsError::ProtocolViolation(format!("OP point {id}: {e}")))
        },
    )?;
    let (volts, bounds): (Vec<_>, Vec<_>) = prepared.into_iter().unzip();
    outcome::phase(Exit::Exec);
    let report = AdjointCornerPruner {
        nominal,
        extra_anchors: 0,
        top_k: 1,
        // The intervals are fixed. Solve every remaining candidate in one
        // pass, even if a large grid ties at the boundary incumbent.
        batch_size: points.len(),
        max_evals: points.len(),
        safety,
        workers,
    }
    .screen_enclosed(&volts, &source, spec, &bounds, build)?;
    if report.status != ScreenStatus::CertifiedComplete
        || report.exact_spice_evals + report.pruned_corners != points.len()
    {
        return Err("incomplete PVT certificate".into());
    }
    let result = &report.specs[0];
    points[nominal].gradient = Some(result.anchors[0].gradient[0]);
    for (point, score) in points.iter_mut().zip(&result.scores) {
        point.value = score.exact;
        point.interval = score.interval;
    }
    Ok(())
}

fn coordinates(point: &Point<'_>) -> String {
    let fields = point
        .coordinates
        .iter()
        .map(|(key, v)| format!("{}:{v}", quoted(key)))
        .collect::<Vec<_>>()
        .join(",");
    format!("{{{fields}}}")
}

fn emit(points: &[Point<'_>], probe: &str, direction: Direction, json: bool) -> Result<()> {
    let maximize = direction == Direction::Maximize;
    let worse = |x: f64, y: f64| if maximize { x > y } else { x < y };
    let mut worst = None;
    let mut bound = None;
    let mut pruned = 0;
    for (id, point) in points.iter().enumerate() {
        if let Some(value) = point.value {
            if worst.is_none_or(|(_, v)| worse(value, v)) {
                worst = Some((id, value));
            }
        } else {
            let [lo, hi] = point.interval.ok_or("missing corner certificate")?;
            let endpoint = if maximize { hi } else { lo };
            if bound.is_none_or(|b| worse(endpoint, b)) {
                bound = Some(endpoint);
            }
            pruned += 1;
        }
    }
    let (id, value) = worst.ok_or("empty OP sweep")?;
    if bound.is_some_and(|b| !worse(value, b)) {
        return Err("unresolved PVT corner overlaps the worst value".into());
    }
    let point = &points[id];
    let worst_corner = format!(
        r#"{{"id":{id},"name":{},"step":{},"coordinates":{}}}"#,
        quoted(point.name),
        point.step,
        coordinates(point)
    );
    let total = points.len();
    let evaluated = total - pruned;
    let ratio = pruned as f64 / total as f64;
    let adjoints = points.iter().filter(|p| p.gradient.is_some()).count();
    let status = if adjoints > 0 {
        "certified_complete"
    } else {
        "exhaustive"
    };
    let mode = if maximize { "max" } else { "min" };
    let bound = crate::json_number(bound);
    let mut out = outcome::stdout();
    if !json {
        writeln!(
            out,
            "{mode} {probe} worst_corner={worst_corner} worst_value={value}"
        )?;
        writeln!(out, "total_corners={total} evaluated_corners={evaluated} pruned_corners={pruned} pruning_ratio={ratio}")?;
        writeln!(
            out,
            "certificate_status={status} certified_bound={bound} adjoint_solves={adjoints}"
        )?;
        return Ok(());
    }
    write!(
        out,
        r#"{{"probe":{},"direction":"{mode}","worst_corner":{worst_corner},"worst_value":{value},"total_corners":{total},"evaluated_corners":{evaluated},"pruned_corners":{pruned},"pruning_ratio":{ratio},"certificate_status":"{status}","certified_bound":{bound},"adjoint_solves":{adjoints},"runs":["#,
        quoted(probe)
    )?;
    for (i, p) in points.iter().enumerate() {
        if i > 0 {
            write!(out, ",")?;
        }
        let interval = p
            .interval
            .map_or("null".into(), |[lo, hi]| format!("[{lo},{hi}]"));
        write!(
            out,
            r#"{{"analysis":"op","corner":{},"step":{},"coordinates":{},"value":{},"pruned":{},"interval":{interval},"source_derivative":{}}}"#,
            quoted(p.name),
            p.step,
            coordinates(p),
            crate::json_number(p.value),
            p.value.is_none(),
            crate::json_number(p.gradient)
        )?;
    }
    writeln!(out, "]}}")?;
    Ok(())
}

pub(super) fn run<'a>(corners: &'a [Corner], jobs: Option<usize>, prune: bool) -> Result<()> {
    let all = corners
        .iter()
        .map(|c| options(c, prune))
        .collect::<Result<Vec<_>>>()?;
    let first = all.first().ok_or("study requires at least one --corner")?;
    let probe = first
        .get("--probe")
        .ok_or("study sim OP requires --probe v(node[,ref])")?;
    let (Probe::Voltage(p), n) = Probe::parse_pair(probe)? else {
        return Err("expected one voltage --probe v(node[,ref])".into());
    };
    let direction = match first.get("--worst").map(String::as_str).unwrap_or("max") {
        "max" => Direction::Maximize,
        "min" => Direction::Minimize,
        _ => return Err("--worst requires max or min".into()),
    };
    let spec = CornerSpec {
        output: SensOutput::Voltage(p, n.unwrap_or_else(|| "0".into())),
        direction,
        threshold: None,
        bound: None,
    };
    let safety = first
        .get("--prune-safety")
        .map_or(Ok(1.), |v| crate::sample_number("--prune-safety", v))?;
    if safety < 1. {
        return Err("--prune-safety must be at least one".into());
    }
    let workers = crate::analysis::threads(first)?;
    let workers = jobs.map_or(workers, |n| n.min(workers));
    for f in &all {
        for key in [
            "--probe",
            "--analysis",
            "--worst",
            "--prune-safety",
            "--threads",
        ] {
            if f.get(key) != first.get(key) {
                return Err(format!("expected the same {key} for all corners").into());
            }
        }
    }
    // The thread budget distributes independent points. The inner solver
    // always uses one worker, which is the provenance recorded in the result.
    outcome::report().threads = Some(1);
    let mut points = Vec::new();
    let mut run_corner = |corner: &'a Corner, flags: &Flags| -> Result<()> {
        outcome::phase(Exit::Input);
        let (cards, network) =
            crate::deck::load_inputs(Path::new(&corner.file), flags, false, Some("op"))?;
        if cards.control.present || !cards.spectre.is_empty() || cards.rows.is_some() {
            return Err("expected a static SPICE parameter grid without .control".into());
        }
        let plan = DeckPlan::new(&cards, flags, network)?;
        if plan.resample_params || plan.template.axes().iter().any(|a| a == "alter") {
            return Err("statistical draws and .alter are unsupported in OP sweeps".into());
        }
        let start = points.len();
        let count = plan.template.point_count();
        crate::limits::sweep("PVT sweep", start, count)?;
        if prune && corners.len() == 1 && count < 2 {
            return Err(Exit::Usage.error("--prune requires at least two PVT points"));
        }
        for step in 0..count {
            let coordinates = plan.template.point_parameters(step)?;
            if coordinates.values().any(|v| !v.is_finite()) {
                return Err("non-finite PVT coordinate".into());
            }
            points.push(Point {
                name: &corner.name,
                step,
                coordinates,
                value: None,
                interval: None,
                gradient: None,
            });
        }
        sweep(
            &plan,
            flags,
            &spec,
            &mut points[start..],
            workers,
            prune.then_some(safety),
        )
    };
    for (corner, flags) in corners.iter().zip(&all) {
        run_corner(corner, flags).map_err(|e| outcome::corner_error(&corner.name, e))?;
    }
    emit(&points, probe, direction, outcome::json())
}
