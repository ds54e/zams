//! Paired parasitic counterfactuals. A solve is one complete metric
//! evaluation, including any frequency grid or orbit refinement.
pub(crate) mod budget;

use super::{
    campaign, hb, lti, mc::scalar::ScalarRequest, Circuit, DeckPlan, Flags, LoadedDeck, Result,
};
use crate::{
    cards::Cards,
    json_number,
    outcome::{self, Check},
    quoted,
    rc::{Network, Selection},
    rows::Tables,
    Exit,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
    path::Path,
    sync::Arc,
};

#[derive(Default)]
struct Score {
    r: f64,
    c: f64,
    impact: f64,
}
type Scores = BTreeMap<String, Score>;
fn screen(rc: &Network) -> Scores {
    let mut scores = Scores::new();
    for p in &rc.wires.as_ref().unwrap().records {
        for name in std::iter::once(&p.net_name).chain(&p.aggressor_net) {
            let entry = scores.entry(name.to_ascii_lowercase()).or_default();
            if p.kind == "R" {
                entry.r += p.nominal_value;
            } else {
                entry.c += p.nominal_value;
            }
        }
    }
    scores
}
fn candidates(scores: &Scores, pairs: Vec<String>, adjoint: bool) -> Result<Vec<Vec<String>>> {
    let mut used = BTreeSet::new();
    let mut groups = Vec::new();
    for pair in pairs {
        let (a, b) = pair.split_once(',').ok_or("expected --pair A,B")?;
        let group = vec![a.trim().to_ascii_lowercase(), b.trim().to_ascii_lowercase()];
        if group
            .iter()
            .any(|n| !scores.contains_key(n) || !used.insert(n.clone()))
        {
            return Err(format!("unknown or overlapping --pair {pair}").into());
        }
        groups.push(group);
    }
    for name in scores.keys() {
        if !used.insert(name.clone()) {
            continue;
        }
        let mut group = vec![name.clone()];
        let partner = match name.as_str() {
            "inn" => Some("inp".to_string()),
            "outn" => Some("outp".to_string()),
            _ => name
                .strip_suffix("_n")
                .filter(|s| !matches!(*s, "vdd" | "vss" | "gnd" | "vcc" | "vee"))
                .map(|s| format!("{s}_p")),
        };
        if let Some(other) = partner.filter(|k| scores.contains_key(k) && used.insert(k.clone())) {
            group.push(other);
        }
        groups.push(group);
    }
    // A lumped load has no extracted wire resistance. Use a typical wire
    // resistance from this layout as a proxy to compare it on the same RC scale.
    let mut resistances: Vec<_> = scores.values().map(|s| s.r).filter(|r| *r > 0.).collect();
    let middle = resistances.len() / 2;
    let reference = if resistances.is_empty() {
        1.
    } else {
        *resistances.select_nth_unstable_by(middle, f64::total_cmp).1
    };
    let value = |g: &Vec<String>| {
        g.iter()
            .map(|n| {
                let s = &scores[n];
                if adjoint {
                    s.impact
                } else {
                    (if s.r == 0. { reference } else { s.r }) * s.c
                }
            })
            .sum::<f64>()
    };
    groups.sort_by(|a, b| {
        value(b)
            .total_cmp(&value(a))
            .then_with(|| {
                let cap = |g: &Vec<String>| g.iter().map(|n| scores[n].c).sum::<f64>();
                cap(b).total_cmp(&cap(a))
            })
            .then(a.cmp(b))
    });
    Ok(groups)
}

#[derive(Clone, Copy, Default)]
pub(crate) struct MetricValue {
    pub value: f64,
    pub scale: f64,
}

// Bind both terminals on each rebuilt circuit, just as the adjoint screen does.
pub(crate) fn op_voltage(deck: &LoadedDeck, mut c: Circuit, label: &str) -> Result<MetricValue> {
    let pair = deck.resolve_pair(label, &c)?;
    let bias = super::dc_bias(deck, &mut c, &mut None)?;
    deck.check_swept_bias(&c, &bias)?;
    Ok(MetricValue {
        value: crate::probe_core::voltage_difference(&bias, pair),
        scale: crate::measure::voltage_scale(&c, |n| zams_solve::voltage(&bias, n)),
    })
}

struct Metric {
    name: String,
    op: String,
    limit: f64,
}
impl Metric {
    fn parse(spec: &str) -> Result<Self> {
        let i = spec
            .find(['<', '>'])
            .ok_or("expected --spec 'measurement < limit'")?;
        let (name, rest) = spec.split_at(i);
        let (op, value) = rest.split_at(if rest[1..].starts_with('=') { 2 } else { 1 });
        Ok(Self {
            name: name.trim().to_ascii_lowercase(),
            op: op.into(),
            limit: crate::expr::measurement_scalar(value.trim())?,
        })
    }
    fn passes(&self, x: f64) -> bool {
        match self.op.as_str() {
            "<" => x < self.limit,
            "<=" => x <= self.limit,
            ">" => x > self.limit,
            _ => x >= self.limit,
        }
    }
    fn resolve<'a>(&'a self, deck: &'a LoadedDeck) -> Result<(&'a str, &'a str)> {
        let name = self.name.as_str();
        if let Some(m) = deck
            .measures
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(name))
        {
            return Ok((&m.analysis, name));
        }
        Self::builtin(name).ok_or_else(|| format!("unknown --spec metric {name}").into())
    }
    fn builtin(name: &str) -> Option<(&'static str, &str)> {
        Some(match name {
            "ugbw" | "unity_gain_hz" => ("stb", "unity_gain_hz"),
            "pm" | "phase_margin_deg" => ("stb", "phase_margin_deg"),
            "gm" | "gain_margin_db" => ("stb", "gain_margin_db"),
            "settling" | "settling_time" => ("settling", name),
            "f0" | "f_0" | "f0_hz" => ("oscillator", name),
            _ if name.starts_with("v(") => ("op", name),
            _ => return None,
        })
    }
    fn evaluate(
        &self,
        deck: &LoadedDeck,
        flags: &Flags,
        screen: Option<&mut Scores>,
        passes: &mut usize,
    ) -> Result<f64> {
        let mut options = flags.clone();
        let name = self.name.as_str();
        let measure = deck
            .measures
            .iter()
            .find(|m| m.name.eq_ignore_ascii_case(name));
        let (analysis, field) = self.resolve(deck)?;
        match analysis {
            "settling" => return campaign::study::settling(deck, flags),
            "oscillator" => {
                if use_hb(flags, deck.rf.hb_autonomous) {
                    hb::period_estimate(&mut options)?;
                    return Ok(hb::autonomous::solve(
                        deck,
                        &deck.circuit()?,
                        &options,
                        1,
                        &mut std::io::sink(),
                    )?
                    .1
                    .frequency_hz);
                }
                return Ok(crate::periodic::autonomous::Options::parse(flags)?
                    .shoot(deck)?
                    .0
                    .period
                    .recip());
            }
            _ if measure.is_some() => {
                options.remove("--probe");
            }
            _ => {
                options.insert("--probe".into(), field.into());
            }
        }
        let c = deck.circuit()?;
        let direct_voltage = analysis == "op" && measure.is_none() && field.starts_with("v(");
        // A single-signal sweep can reuse the forward factorization. The
        // transpose pass adds no separate circuit evaluation to the screen.
        if let Some(scores) = screen {
            let ac = measure
                .filter(|m| m.analysis == "ac" && matches!(m.signals(), [Some(_), None, None]));
            if ac.is_some() || direct_voltage {
                let rc = deck.parasitics.as_ref().unwrap();
                let map = rc.wires.as_ref().unwrap();
                let (grid, pair) = if let Some(m) = ac {
                    let signal = m.signals()[0].unwrap();
                    (
                        lti::prepare_sweep(deck, "ac", &Flags::new())?,
                        signal.nodes(&c)?,
                    )
                } else {
                    (Vec::new(), deck.resolve_pair(field, &c)?)
                };
                let mut reading = ac.map(|m| m.start(&c)).transpose()?;
                deck.resistances(&c)?.check_implicit_dc(&c)?;
                let points = c.wire_sensitivity(pair, &grid, &rc.wire_nodes(&c)?, &[], 1)?;
                *passes = points.len();
                let mut dc = None;
                for point in points {
                    let v = point.output;
                    if let Some(reading) = &mut reading {
                        let samples =
                            reading
                                .ac_values(|n| if n == pair.0 { (v.re, v.im) } else { (0., 0.) });
                        reading.record_ac(point.frequency_hz.unwrap(), samples);
                    } else {
                        dc = Some(v.re);
                    }
                    for (p, d) in map.records.iter().zip(point.derivatives.as_chunks::<2>().0) {
                        let impact = if p.kind == "R" {
                            if p.nominal_value == 0. {
                                continue;
                            }
                            d[0].abs() / p.nominal_value
                        } else {
                            d[1].abs() * p.nominal_value
                        };
                        for n in std::iter::once(&p.net_name).chain(&p.aggressor_net) {
                            scores.get_mut(&n.to_ascii_lowercase()).unwrap().impact += impact;
                        }
                    }
                }
                return dc
                    .or_else(|| reading?.value())
                    .ok_or_else(|| "unresolved wire measure".into());
            }
        }
        if direct_voltage {
            return Ok(op_voltage(deck, c, field)?.value);
        }
        let request = ScalarRequest::new(analysis, deck, &options)?;
        let column = request
            .labels(deck)
            .iter()
            .position(|n| n.eq_ignore_ascii_case(field))
            .ok_or("missing measurement")?;
        let binding = request.bind(deck, &c)?;
        request.solve(deck, c, binding, 0, None, &mut None)?[column]
            .ok_or_else(|| format!("unresolved {field}").into())
    }
}

fn verdict(ratio: Option<f64>) -> (&'static str, Exit) {
    match ratio {
        Some(r) if r <= 0.30 => ("EXPLAINED", Exit::Ok),
        Some(_) => ("PARTIAL", Exit::Inconclusive),
        None => ("INCONCLUSIVE", Exit::Inconclusive),
    }
}
fn masked(a: f64, b: f64, tol: f64) -> bool {
    let small = tol.max(0.01 * a.abs().max(b.abs()));
    (a.abs() <= small) != (b.abs() <= small) || a * b < 0.
}
fn use_hb(flags: &Flags, autonomous: bool) -> bool {
    autonomous || flags.get("--engine").is_some_and(|s| s == "hb") || flags.contains_key("--fund")
}

// A direct PEX voltage is a DC objective evaluated at one operating
// point. Bind its .dc row without changing the standalone op command.
pub(crate) fn metric_table(analysis: &str) -> &str {
    match analysis {
        "op" => "dc",
        other => other,
    }
}

// Bind known metrics up front. Scoped and conditional measurements need
// elaboration, which may itself require a parameter from the selected row.
pub(crate) fn select_metric_table(
    cards: &mut Cards,
    flags: &Flags,
    discover: impl Fn(&Cards) -> Result<String>,
) -> Result<()> {
    if let Some(tables) = &cards.pending_tables {
        let name = flags.get("--spec").map(|s| Tables::metric_name(s));
        let kind = tables
            .measure_analysis(name.as_deref())
            .or_else(|| Metric::builtin(name.as_deref()?).map(|(kind, _)| kind));
        let analysis = match kind {
            // Shooting starts from .tran. Autonomous HB has no data= grid.
            Some("oscillator") if use_hb(flags, tables.hb_autonomous) => "hb".into(),
            Some(kind) => kind.to_owned(),
            None => Tables::discover(cards, &[".dc", ".ac", ".tran"], discover)?,
        };
        cards.select_table(metric_table(&analysis))?;
    }
    Ok(())
}

pub(crate) fn plan<'a>(
    cards: &'a Cards,
    flags: &'a Flags,
    net: Option<Arc<Network>>,
) -> Result<DeckPlan<'a>> {
    let plan = DeckPlan::new(cards, flags, net)?;
    if plan.template.point_count() != 1 {
        return Err("why pex requires a single deck point".into());
    }
    Ok(plan)
}

pub(crate) fn run(args: impl Iterator<Item = String>) -> Result<()> {
    let mut pairs = Vec::new();
    let Some(mut flags) = crate::parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--parasitics",
            "--spec",
            "--top-nets",
            "--pair",
            "--json",
            "--threads",
            "--osdi",
            "--param-seed",
            "--temp",
            "--set",
            "--probe",
            "--engine",
            "--period",
            "--start",
            "--max-newton",
            "--fund",
            "--harmonics",
            "--initial-amplitude",
            "--initial",
            "--target",
            "--bits",
        ],
        |k, v| {
            if k == "--pair" {
                pairs.push(v.to_string());
                true
            } else {
                false
            }
        },
        |_| Ok("--netlist"),
    )?
    else {
        return Ok(());
    };
    let k = flags
        .get("--top-nets")
        .map_or(Ok(5usize), |s| crate::integer(s))?;
    if k == 0 {
        return Err("--top-nets must be positive".into());
    }
    super::threads(&flags)?;
    if flags
        .get("--engine")
        .is_some_and(|s| !matches!(s.as_str(), "hb" | "shooting"))
    {
        return Err("--engine requires hb or shooting".into());
    }
    let spec = super::required(&flags, "--spec")?.to_owned();
    let metric = Metric::parse(&spec)?;
    super::required(&flags, "--parasitics")?;
    flags.insert("--spef".into(), String::new());
    let path = Path::new(super::required(&flags, "--netlist")?);
    outcome::phase(Exit::Input);
    let (mut cards, network) = crate::deck::load_mixed_inputs(path, &flags)?;
    let rc = network.unwrap();
    let mut scores = screen(&rc);
    if scores.is_empty() {
        return Err("no extracted wire candidates".into());
    }
    let build = |cards: &Cards, net| -> Result<LoadedDeck> {
        let plan = plan(cards, &flags, net)?;
        plan.point(0, &plan.models)
    };
    select_metric_table(&mut cards, &flags, |cards| {
        Ok(metric.resolve(&build(cards, None)?)?.0.to_owned())
    })?;
    let mut schematic = build(&cards, None)?;
    let (analysis, _) = metric.resolve(&schematic)?;
    if matches!(analysis, "op" | "dc" | "ac" | "stb") {
        cards.source_override = None;
        cards.analysis = Some(analysis.into());
        schematic = build(&cards, None)?;
    }
    let full = build(&cards, Some(rc.clone()))?;
    let mut solves = 0;
    let mut adjoint = 0;
    let mut problems = Vec::new();
    let mut solve = |deck: Result<LoadedDeck>, screen: Option<&mut Scores>, passes: &mut usize| {
        solves += 1;
        match deck.and_then(|deck| metric.evaluate(&deck, &flags, screen, passes)) {
            Ok(value) if value.is_finite() => Some(value),
            other => {
                problems.push(format!(
                    "solve {solves}: {}",
                    other
                        .err()
                        .map_or_else(|| "unresolved metric".into(), |e| e.to_string())
                ));
                None
            }
        }
    };
    let sch = solve(Ok(schematic), None, &mut 0);
    let extracted = solve(Ok(full), Some(&mut scores), &mut adjoint);
    let pass = extracted.is_some_and(|v| metric.passes(v));
    let mut check = Check::new(
        &spec,
        "spec",
        if pass {
            Exit::Ok
        } else if extracted.is_some() {
            Exit::Fail
        } else {
            Exit::Inconclusive
        },
    );
    check.binding = false;
    check.value = extracted;
    if metric.op.starts_with('<') {
        check.max = Some(metric.limit);
    } else {
        check.min = Some(metric.limit);
    }
    outcome::check(check);
    let mut groups = candidates(&scores, pairs, adjoint > 0)?;
    groups.truncate(if pass { 0 } else { k });
    let mut rows = Vec::new();
    let mut joint = None;
    let mut ratio = None;
    let tolerance = 64.
        * f64::EPSILON
        * sch
            .unwrap_or_default()
            .abs()
            .max(extracted.unwrap_or_default().abs());
    if !pass {
        let mut variant = |selection| {
            let deck = rc
                .select(selection)
                .and_then(|net| build(&cards, Some(Arc::new(net))));
            solve(deck, None, &mut 0)
        };
        for group in &groups {
            let removed = variant(Selection::Removed(group));
            let only = variant(Selection::Only(group));
            let loo = extracted.zip(removed).map(|(a, b)| a - b);
            let aoi = only.zip(sch).map(|(a, b)| a - b);
            rows.push((group, loo, aoi));
        }
        let union = groups.iter().flatten().cloned().collect::<Vec<_>>();
        joint = variant(Selection::Removed(&union));
        if let (Some(a), Some(b), Some(c)) = (sch, extracted, joint) {
            if (b - a).abs() > tolerance && problems.is_empty() {
                ratio = Some((c - a).abs() / (b - a).abs());
            }
        }
    }
    assert_eq!(solves, if pass { 2 } else { 2 * groups.len() + 3 });
    let (status, exit) = if pass && sch.is_some() {
        ("NO_VIOLATION", Exit::Ok)
    } else {
        verdict(ratio)
    };
    let mut blame = Check::new(status, "blame", exit);
    blame.value = ratio;
    blame.max = Some(0.30);
    if !problems.is_empty() {
        blame.reason = Some(problems.join("; "));
    }
    outcome::check(blame);
    rows.sort_by(|a, b| {
        b.1.unwrap_or_default()
            .abs()
            .total_cmp(&a.1.unwrap_or_default().abs())
    });
    let rows = rows
        .iter()
        .enumerate()
        .map(|(i, (names, loo, aoi))| {
            let names = names.iter().map(|n| quoted(n)).collect::<Vec<_>>().join(",");
            let interaction = loo.zip(*aoi).map(|(a, b)| a - b);
            let masked = loo.zip(*aoi).is_some_and(|(a, b)| masked(a, b, tolerance));
            format!(
                r#"{{"rank":{},"nets":[{names}],"loo":{},"aoi":{},"interaction":{},"masked":{masked}}}"#,
                i + 1,
                json_number(*loo),
                json_number(*aoi),
                json_number(interaction)
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let screen = if adjoint > 0 {
        "adjoint"
    } else {
        "rc_magnitude"
    };
    writeln!(
        outcome::stdout(),
        r#"{{"verdict":"{status}","solves":{solves},"k":{},"screen":"{screen}","adjoint_passes":{adjoint},"schematic_fails":{},"m_sch":{},"m_full":{},"m_joint":{},"residual_ratio":{},"nets":[{rows}]}}"#,
        groups.len(),
        sch.map_or("null".into(), |v| (!metric.passes(v)).to_string()),
        json_number(sch),
        json_number(extracted),
        json_number(joint),
        json_number(ratio)
    )?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn strict_residual_boundary_and_cancellation() {
        assert_eq!(verdict(Some(0.30)).1, Exit::Ok);
        assert_eq!(verdict(Some(0.30f64.next_up())).1, Exit::Inconclusive);
        assert!(masked(1., -1., 1e-12));
        assert!(masked(0., 1., 1e-12));
        assert!(!masked(1., 1., 1e-12));
    }
}
