//! Shared scalar readout and original-wire ranking for sens and why.
use super::{count, hb, json_format, lti, required, threads, Flags, LoadedDeck, Probe, Result};
use crate::{
    probe_core::{Component, Signal},
    rc::WireMap,
};
use std::io::Write as _;
use std::{fmt::Write, path::Path, sync::Arc};
use zams_solve::{ticer::Branch, Complex64 as Z, SensOutput, SensitivityPoint};

struct Objective {
    signal: Signal,
    radians: bool,
    frequencies: Vec<f64>,
    label: String,
    limit: Option<(String, f64)>,
}

fn parse_signal(text: &str, ac: bool) -> Result<Signal> {
    let lower = text.to_ascii_lowercase();
    let mut probe = lower.as_str();
    let mut component = None;
    for (prefix, suffix, kind) in [
        ("|", "|", Component::Magnitude),
        ("mag(", ")", Component::Magnitude),
        ("abs(", ")", Component::Magnitude),
        ("gain(", ")", Component::Magnitude),
        ("db(", ")", Component::Decibels),
        ("phase(", ")", Component::Phase),
    ] {
        if let Some(inner) = lower
            .strip_prefix(prefix)
            .and_then(|p| p.strip_suffix(suffix))
        {
            probe = inner.trim();
            component = Some(kind);
            break;
        }
    }
    let mut signal = Signal::parse(
        probe,
        if ac { "ac" } else { "dc" },
        &|s| s.to_owned(),
        &|s| s.to_owned(),
    )
    .map_err(|e| format!("non-differentiable or unsupported wire objective {text:?}: {e}"))?;
    if let Some(kind) = component {
        if !ac || signal.component != Component::Real {
            return Err("expected an AC voltage or current for scalar projection".into());
        }
        signal.component = kind;
    } else if ac && (probe.starts_with("v(") || probe.starts_with("i(")) {
        signal.component = Component::Magnitude;
    }
    Ok(signal)
}

fn objective(deck: &LoadedDeck, flags: &Flags) -> Result<Objective> {
    let mut limit = None;
    let input = match (flags.get("--spec"), flags.get("--probe")) {
        (Some(_), Some(_)) => return Err("choose --spec or --probe".into()),
        (Some(spec), None) => {
            if let Some(at) = spec.find(['<', '>']) {
                let (name, condition) = spec.split_at(at);
                let width = if condition[1..].starts_with('=') {
                    2
                } else {
                    1
                };
                limit = Some((
                    condition[..width].into(),
                    crate::expr::measurement_scalar(condition[width..].trim())?,
                ));
                Some(name.trim())
            } else {
                Some(spec.trim())
            }
        }
        (None, probe) => probe.map(|s| s.trim()),
    };
    if input.is_none() && deck.sens.is_none() && deck.measures.len() > 1 {
        return Err(
            "multiple measurements, select a differentiable objective with --probe or --spec"
                .into(),
        );
    }
    let default = || match deck.sens.as_ref().map(|card| &card.output) {
        Some(SensOutput::Voltage(p, n)) => format!("v({p},{n})"),
        Some(SensOutput::Current(name)) => format!("i({name})"),
        None if deck.measures.len() == 1 => deck.measures[0].name.clone(),
        None => "v(out)".into(),
    };
    let label = input.map_or_else(default, String::from);
    if let Some(m) = deck
        .measures
        .iter()
        .find(|m| m.name.eq_ignore_ascii_case(&label))
    {
        if lti::sweep_override(flags) {
            return Err("a FIND measurement already specifies its frequency".into());
        }
        let (signal, hz, radians) = m.wire_objective()?;
        return Ok(Objective {
            signal,
            radians,
            frequencies: vec![hz],
            label,
            limit,
        });
    }
    let command = if deck.sens.as_ref().is_some_and(|s| s.sweep.is_some()) {
        "sens"
    } else {
        "ac"
    };
    let frequencies = if lti::sweep_override(flags)
        || command == "sens"
        || (deck.sens.is_none() && deck.ac.is_some())
    {
        lti::prepare_sweep(deck, command, flags)?
    } else {
        Vec::new()
    };
    let mut signal = parse_signal(&label, !frequencies.is_empty())?;
    signal.bind_names(deck)?;
    Ok(Objective {
        signal,
        radians: false,
        frequencies,
        label,
        limit,
    })
}

// Project the complex derivative only after the plain-transpose solve.
fn projection(objective: &Objective, v: Z) -> Result<(f64, impl Fn(Z) -> f64)> {
    let component = objective.signal.component;
    // AC measures interpolate in degrees and convert at publication.
    let radians = objective.radians;
    let phase = move |angle: f64| {
        let degrees = angle.to_degrees();
        if radians {
            degrees.to_radians()
        } else {
            degrees
        }
    };
    let magnitude = v.abs();
    let value = match component {
        Component::Real => v.re,
        Component::Imaginary => v.im,
        _ if magnitude == 0. => {
            return Err("non-differentiable AC magnitude, gain or phase at zero output".into())
        }
        Component::Magnitude => magnitude,
        Component::Decibels => 20. * magnitude.log10(),
        Component::Phase if v.re < 0. && v.im == 0. => {
            return Err("non-differentiable phase at branch cut".into())
        }
        Component::Phase => phase(v.im.atan2(v.re)),
    };
    if !value.is_finite() {
        return Err("non-finite wire objective".into());
    }
    Ok((value, move |d: Z| match component {
        Component::Real => d.re,
        Component::Imaginary => d.im,
        Component::Magnitude => (v.re / magnitude) * d.re + (v.im / magnitude) * d.im,
        Component::Decibels => (d / v).re * (20. / std::f64::consts::LN_10),
        Component::Phase => phase((d / v).im),
    }))
}

struct Row {
    index: usize,
    sensitivity: f64,
    impact: f64,
}

fn rank(
    map: &WireMap,
    point: &SensitivityPoint,
    project: impl Fn(Z) -> f64,
    top: usize,
) -> Result<Vec<Row>> {
    let gradient = |d: &[Z]| Branch {
        g: project(d[0]),
        c: project(d[1]),
    };
    let derivatives = point.derivatives.as_chunks::<2>().0;
    let values = map.pullback(derivatives.iter().map(|d| gradient(d)).collect());
    let map = map.original();
    let mut rows = Vec::with_capacity(map.records.len());
    for (index, (p, d)) in map.records.iter().zip(values).enumerate() {
        let sensitivity = if p.kind == "R" {
            -d.g / p.nominal_value / p.nominal_value
        } else {
            d.c
        };
        let impact = sensitivity * p.nominal_value;
        if !sensitivity.is_finite() || !impact.is_finite() {
            return Err(format!(
                "{}:{}: non-finite sensitivity for {}",
                map.file, p.line, p.segment_id
            )
            .into());
        }
        rows.push(Row {
            index,
            sensitivity,
            impact,
        });
    }
    let compare = |a: &Row, b: &Row| {
        b.impact
            .abs()
            .total_cmp(&a.impact.abs())
            .then(a.index.cmp(&b.index))
    };
    if top < rows.len() {
        rows.select_nth_unstable_by(top, compare);
        rows.truncate(top);
    }
    rows.sort_unstable_by(compare);
    Ok(rows)
}

fn report(
    map: &WireMap,
    objective: &Objective,
    points: &[SensitivityPoint],
    json: bool,
    top: usize,
    reduction: &str,
    eliminated: usize,
) -> Result<()> {
    let q = |s: &str| hb::quoted(s, json);
    let mut out = String::new();
    if json {
        write!(
            out,
            r#"{{"schema_version":1,"objective":{},"reduction":{},"eliminated":{eliminated},"#,
            q(&objective.label),
            q(reduction)
        )?;
        if map.archived_eliminations() > 0 {
            write!(
                out,
                r#""exported_eliminations":{},"#,
                map.archived_eliminations()
            )?;
        }
        if points.len() > 1 {
            out.push_str("\"points\":[");
        }
    } else {
        out.push_str("frequency_hz,value,");
        if objective.limit.is_some() {
            out.push_str("verdict,");
        }
        out.push_str("net,layer,segment,kind,aggressor_net,nominal,sensitivity,fractional_impact,source_file,line\n");
    }
    let file = q(&map.original().file);
    for (index, point) in points.iter().enumerate() {
        let (value, project) = projection(objective, point.output)?;
        let rows = rank(map, point, project, top)?;
        let hz = point.frequency_hz.map_or_else(
            || if json { "null".into() } else { String::new() },
            |f| f.to_string(),
        );
        if json {
            if points.len() > 1 {
                out.push_str(if index == 0 { "{" } else { ",{" });
            }
            write!(out, r#""frequency_hz":{hz},"value":{value},"#)?;
        }
        let mut verdict = "";
        if let Some((op, t)) = &objective.limit {
            let pass = match op.as_str() {
                "<" => value < *t,
                "<=" => value <= *t,
                ">" => value > *t,
                _ => value >= *t,
            };
            let mut check = crate::outcome::Check::new(
                &objective.label,
                "objective",
                if pass {
                    crate::Exit::Ok
                } else {
                    crate::Exit::Fail
                },
            );
            check.point = Some(index);
            check.value = Some(value);
            check.margin = Some(if op.starts_with('<') {
                check.max = Some(*t);
                t - value
            } else {
                check.min = Some(*t);
                value - t
            });
            crate::outcome::check(check);
            if json {
                write!(
                    out,
                    r#""operator":{},"threshold":{t},"pass":{pass},"#,
                    q(op)
                )?;
            } else {
                verdict = if pass { "PASS," } else { "FAIL," };
            }
        }
        if json {
            out.push_str("\"culprits\":[");
        }
        for (i, row) in rows.iter().enumerate() {
            let p = &map.original().records[row.index];
            let aggressor = p
                .aggressor_net
                .as_deref()
                .map_or_else(|| if json { "null".into() } else { String::new() }, q);
            if json {
                if i != 0 {
                    out.push(',');
                }
                write!(
                    out,
                    r#"{{"net":{},"layer":{},"segment":{},"kind":{},"aggressor_net":{aggressor},"nominal":{},"sensitivity":{},"fractional_impact":{},"source_file":{file},"line":{}}}"#,
                    q(&p.net_name),
                    q(&p.layer),
                    q(&p.segment_id),
                    q(p.kind),
                    p.nominal_value,
                    row.sensitivity,
                    row.impact,
                    p.line
                )?;
            } else {
                writeln!(
                    out,
                    "{hz},{value},{verdict}{},{},{},{},{aggressor},{},{},{},{file},{}",
                    q(&p.net_name),
                    q(&p.layer),
                    q(&p.segment_id),
                    p.kind,
                    p.nominal_value,
                    row.sensitivity,
                    row.impact,
                    p.line
                )?;
            }
        }
        if json {
            out.push_str("]}");
        }
    }
    if json {
        if points.len() > 1 {
            out.push_str("]}");
        }
        out.push('\n');
    }
    write!(crate::outcome::stdout(), "{out}")?;
    Ok(())
}

pub(crate) fn run(args: Vec<String>) -> Result<()> {
    let Some(mut flags) = crate::parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--parasitics",
            "--spef",
            "--probe",
            "--spec",
            "--start",
            "--stop",
            "--scale",
            "--points",
            "--json",
            "--format",
            "--top",
            "--threads",
            "--reduction",
            "--rc-fmax",
            "--osdi",
            "--param-seed",
            "--temp",
            "--set",
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        return Ok(());
    };
    flags.entry("--spef".into()).or_default();
    let json = json_format(&flags)? || flags.contains_key("--json");
    // The deck loader reserves --top for a Verilog-AMS module.
    let top = if flags.contains_key("--top") {
        let n = usize::try_from(count(&flags, "--top")?)?;
        flags.remove("--top");
        n
    } else {
        usize::MAX
    };
    let path = Path::new(required(&flags, "--netlist")?).to_owned();
    if !flags.contains_key("--parasitics") {
        let files = ["spef", "dspf"].map(|ext| path.with_extension(ext));
        let mut files = files.iter().filter(|p| p.is_file());
        let extraction = files
            .next()
            .ok_or("missing --parasitics FILE (no matching .spef or .dspf)")?;
        if files.next().is_some() {
            return Err("ambiguous extraction, select --parasitics FILE".into());
        }
        flags.insert("--parasitics".into(), extraction.display().to_string());
    }
    let workers = threads(&flags)?.min(20);
    let reduction = flags.get("--reduction").map(String::as_str).unwrap_or(
        if flags.contains_key("--rc-fmax") {
            "ticer"
        } else {
            "none"
        },
    );
    let fmax = match reduction {
        "ticer" => Some(
            flags
                .get("--rc-fmax")
                .map_or(Ok(1e9), |s| crate::number("--rc-fmax", s))?,
        ),
        "none" | "schur" if !flags.contains_key("--rc-fmax") => None,
        _ => {
            return Err(
                "--reduction expects none, schur or ticer (--rc-fmax requires ticer)".into(),
            )
        }
    };
    if fmax.is_some_and(|hz| hz <= 0.) {
        return Err("--rc-fmax requires a positive band edge".into());
    }
    // Both objectives use the DC source bias. Select the table separately,
    // before checking the point count or differentiating the circuit.
    let (mut cards, rc) = crate::deck::load_wire_inputs(&path, &flags)?;
    if let Some(tables) = &cards.pending_tables {
        let known = if lti::sweep_override(&flags) {
            Some("ac")
        } else if !cards.has_deferred_cards() {
            let probe = flags.get("--probe").or_else(|| flags.get("--spec"));
            tables.wire_analysis(probe.map(String::as_str))
        } else {
            None
        };
        let analysis = match known {
            Some(kind) => kind,
            None => crate::rows::Tables::discover(&mut cards, &[".dc", ".ac"], |cards| {
                let nominal = crate::deck::single_point(cards, &flags, rc.clone())?;
                Ok(if objective(&nominal, &flags)?.frequencies.is_empty() {
                    "dc"
                } else {
                    "ac"
                })
            })?,
        };
        cards.select_table(analysis)?;
    }
    let mut deck = crate::deck::single_point(&cards, &flags, rc)?;
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    let obj = objective(&deck, &flags)?;
    let mut rc = deck.parasitics.take().ok_or("missing wire extraction")?;
    let map = rc.wires.as_ref().ok_or("missing wire provenance")?;
    let archived = map.archived_eliminations();
    let map = map.original();
    if map.records.is_empty() {
        return Err("no extracted wire parameters".into());
    }
    if let Some(p) = map
        .records
        .iter()
        .find(|p| p.kind == "R" && p.nominal_value == 0.)
    {
        return Err(format!(
            "{}:{}: non-differentiable ideal short {}",
            map.file, p.line, p.segment_id
        )
        .into());
    }
    if !deck.rf.parasitic_multipliers.is_empty() {
        Arc::get_mut(&mut rc)
            .ok_or("shared extraction during wire scaling")?
            .scale_wire_inputs(&deck.rf.parasitic_multipliers)?;
    }
    let (count, interior) = if reduction == "none" {
        (0, Vec::new())
    } else {
        let mut outputs = Vec::new();
        if let Probe::Voltage(name) = &obj.signal.probe {
            outputs.push(name.as_str());
        }
        outputs.extend(obj.signal.negative.as_deref());
        Arc::get_mut(&mut rc)
            .ok_or("shared extraction during wire reduction")?
            .wire_partition(&deck.builder()?, &outputs, fmax, workers)?
    };
    deck.parasitics = Some(rc);
    let c = deck.circuit()?;
    c.set_osdi_workers(workers);
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let rc = deck.parasitics.as_ref().unwrap();
    let nodes = rc.wire_nodes(&c)?;
    let interior: Vec<_> = interior.iter().filter_map(|name| c.node(name)).collect();
    let points = c.wire_sensitivity(
        obj.signal.nodes(&c)?,
        &obj.frequencies,
        &nodes,
        &interior,
        workers,
    )?;
    report(
        rc.wires.as_ref().unwrap(),
        &obj,
        &points,
        json,
        top,
        reduction,
        count + interior.len() + archived,
    )
}
