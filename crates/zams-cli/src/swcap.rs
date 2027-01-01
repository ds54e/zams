//! Deck bindings for the switched transient tape and the two-phase MOS1 stage.
use crate::deck::{self, LoadedDeck};
use crate::devices::{Control, Extra};
use crate::{help, number, outcome, parse_flags_with_inputs, quoted, Exit, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::Path;
use zams_solve::saltation_adjoint::{Objective, SaltationError, SwitchTape};
use zams_solve::swcap_adjoint::{self, Metrics, Parameter, Stage};
use zams_solve::{
    Circuit, Method, Mos1, MosType, Node, PulseWaveform, Simulator, Source, SpiceElement, GROUND,
};

pub(super) fn run(args: impl Iterator<Item = String>) -> Result<()> {
    // One forward trajectory. The worker budget only distributes complete
    // reverse columns, so it does not change the result or its provenance.
    if outcome::json() {
        outcome::report().threads = Some(1);
    }
    let mut params = Vec::new();
    let Some(flags) = parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--mode",
            "--objective",
            "--param",
            "--threads",
            "--startup",
            "--eps-grazing",
            "--steps-per-span",
            "--set",
        ],
        |flag, value| {
            if flag != "--param" {
                return false;
            }
            params.extend(value.split(',').map(|s| s.trim().to_owned()));
            true
        },
        |_| Ok("--netlist"),
    )?
    else {
        writeln!(outcome::stdout(), "{}", help::SWCAP)?;
        return Ok(());
    };
    let mut seen = BTreeSet::new();
    for p in &params {
        if p.is_empty() || !seen.insert(p.to_ascii_lowercase()) {
            return Err(format!("empty or repeated --param {p:?}").into());
        }
    }
    let arg = |key| flags.get(key).map(String::as_str);
    let path = Path::new(arg("--netlist").ok_or("expected a SPICE deck (see swcap --help)")?);
    let workers = crate::analysis::threads(&flags)?;
    let objective = arg("--objective");
    let load = || -> Result<LoadedDeck> {
        outcome::phase(Exit::Input);
        let deck = deck::load_transient_deck(path, &flags)?;
        crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
        Ok(deck)
    };
    match arg("--mode").unwrap_or("saltation") {
        "saltation" => {
            if arg("--steps-per-span").is_some() {
                return Err("--steps-per-span requires --mode swcap".into());
            }
            let eps = number("--eps-grazing", arg("--eps-grazing").unwrap_or("1e-7"))?;
            if eps < 0. {
                return Err("expected nonnegative --eps-grazing".into());
            }
            let dc = match arg("--startup").unwrap_or("dc") {
                "dc" => true,
                "charge" => false,
                _ => return Err("expected --startup dc or charge".into()),
            };
            saltation(
                &load()?,
                objective.unwrap_or("v(out)"),
                params,
                workers,
                eps,
                dc,
            )
        }
        "swcap" => {
            if arg("--eps-grazing").is_some() || arg("--startup").is_some() {
                return Err("--eps-grazing and --startup require --mode saltation".into());
            }
            let steps = arg("--steps-per-span")
                .map(|s| {
                    s.parse::<usize>()
                        .ok()
                        .filter(|n| (1..=65536).contains(n))
                        .ok_or("expected --steps-per-span 1..65536")
                })
                .transpose()?;
            let objective = objective.unwrap_or("v_out_transfer");
            let index = METRICS
                .iter()
                .position(|&s| s == objective)
                .ok_or_else(|| format!("unknown switched-capacitor objective {objective:?}"))?;
            let axes = if params.is_empty() {
                Parameter::ALL.to_vec()
            } else {
                params
                    .iter()
                    .map(|name| {
                        Parameter::ALL
                            .iter()
                            .copied()
                            .find(|p| name.eq_ignore_ascii_case(&format!("{p:?}")))
                            .ok_or_else(|| format!("unknown switched-capacitor parameter {name:?}"))
                    })
                    .collect::<std::result::Result<_, _>>()?
            };
            switched_capacitor(&load()?, index, &axes, workers, steps)
        }
        _ => Err("expected --mode saltation or swcap".into()),
    }
}

struct Row {
    parameter: String,
    nominal: f64,
    derivative: f64,
    metrics: Option<Measurements>,
}

impl Row {
    fn score(&self) -> f64 {
        (self.nominal * self.derivative).abs()
    }
}

fn report(mode: &str, objective: &str, value: f64, mut rows: Vec<Row>) -> Result<()> {
    if !value.is_finite() || rows.iter().any(|r| !r.score().is_finite()) {
        return Err("non-finite adjoint objective or ranking".into());
    }
    rows.sort_by(|a, b| {
        b.score()
            .total_cmp(&a.score())
            .then_with(|| a.parameter.cmp(&b.parameter))
    });
    if outcome::json() {
        outcome::field("mode", quoted(mode));
        outcome::field("objective", quoted(objective));
        outcome::field("nominal", value.to_string());
        let data = rows
            .iter()
            .map(|r| {
                let metrics = r
                    .metrics
                    .as_ref()
                    .map_or_else(String::new, |m| format!(r#","derivatives":{}"#, m.json()));
                format!(
                    r#"{{"parameter":{},"nominal":{},"derivative":{},"score":{}{metrics}}}"#,
                    quoted(&r.parameter),
                    r.nominal,
                    r.derivative,
                    r.score()
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        outcome::field("sensitivities", format!("[{data}]"));
    } else {
        let mut out = outcome::stdout();
        writeln!(out, "{mode}   {objective} = {value:.12e}")?;
        writeln!(
            out,
            "{:<24} {:>16} {:>16} {:>16}",
            "parameter", "nominal", "derivative", "|p dJ/dp|"
        )?;
        for r in rows {
            writeln!(
                out,
                "{:<24} {:16.8e} {:16.8e} {:16.8e}",
                r.parameter,
                r.nominal,
                r.derivative,
                r.score()
            )?;
        }
    }
    Ok(())
}

fn tape_error(e: SaltationError) -> Box<dyn std::error::Error> {
    let kind = match e {
        SaltationError::GrazingEvent => "grazing",
        SaltationError::Sliding => "sliding",
        SaltationError::Chattering => "chattering",
        SaltationError::AmbiguousEvent => "ambiguous",
        SaltationError::Invalid(_) => return outcome::input(e),
        _ => return outcome::execution(e),
    };
    Exit::Inconclusive.error(format!("{kind} switch event: {e}"))
}

fn switch_objective(deck: &LoadedDeck, circuit: &Circuit, label: &str) -> Result<Objective> {
    Ok(if let Some(n) = label.strip_prefix("event:") {
        Objective::EventTime(
            n.parse::<usize>()
                .ok()
                .and_then(|i| i.checked_sub(1))
                .ok_or("expected event:N with N starting at 1")?,
        )
    } else if let Some(name) = label.strip_prefix("duty:") {
        Objective::DutyCycleFrom {
            index: circuit
                .switch_index(name)
                .ok_or_else(|| format!("unknown switch {name}"))?,
            start: deck.tran_start,
        }
    } else {
        let (name, reference) = deck::voltage_terminals(label)?;
        if reference.is_some_and(|s| circuit.node(s) != Some(GROUND)) {
            return Err("expected a single terminal voltage v(node)".into());
        }
        let node = circuit
            .node(deck.node_name(name)?)
            .filter(|&n| n != GROUND)
            .ok_or_else(|| format!("unknown or grounded output node {name:?}"))?;
        Objective::Terminal(node)
    })
}

fn saltation(
    deck: &LoadedDeck,
    label: &str,
    mut params: Vec<String>,
    workers: usize,
    eps: f64,
    dc: bool,
) -> Result<()> {
    let (_, stop) = deck.tran.ok_or("saltation requires .tran")?;
    let mut config = deck.transient_config()?;
    if deck.uic || config.uic {
        return Err("saltation does not support .tran UIC".into());
    }
    if config.method == Method::Gear2 {
        return Err("saltation requires a one-step method (be, trap or trbdf2)".into());
    }
    // A free step translates with the last crossing until a corner or the
    // final strobe. Keep its width independent of LTE decisions.
    config.adaptive = false;
    config.initial_step = config.max_step;
    config.atol = config.atol.min(1e-11);
    config.rtol = config.rtol.min(1e-10);
    if !deck.options.contains_key("method") {
        config.method = Method::TrBdf2;
    }
    let circuit = deck.circuit()?;
    let mut switches = BTreeMap::new();
    let defaults = params.is_empty();
    for e in deck.elements() {
        match e.kind {
            's' => {
                let i = circuit
                    .switch_index(&e.name)
                    .ok_or("unbound voltage switch")?;
                if switches.insert(i, e.name.as_str()).is_some() {
                    return Err(format!("ambiguous switch {}", e.name).into());
                }
                if defaults {
                    let model = deck.switch_model(e)?;
                    for axis in ["ron", "roff", "vt", "vh"] {
                        // At zero VH a perturbation would change the switch law.
                        if axis != "vh" || deck::first_numeric(&model, "vh") != Some(0.) {
                            params.push(format!("{}.{axis}", e.name));
                        }
                    }
                }
            }
            'r' | 'l' | 'c' if defaults => params.push(e.name.clone()),
            'w' => return Err("saltation only supports voltage-controlled switches".into()),
            _ => (),
        }
    }
    if switches.is_empty() {
        return Err("saltation requires a voltage-controlled switch (S element)".into());
    }
    if switches.len() != circuit.switch_state_snapshot().len() {
        return Err("saltation only supports voltage-controlled switches".into());
    }
    let objective = switch_objective(deck, &circuit, label)?;

    outcome::phase(Exit::Exec);
    let mut sim = Simulator::new(circuit, config, vec![], dc)?;
    let tape = SwitchTape::record(&mut sim, stop, eps).map_err(tape_error)?;
    let axes: Vec<_> = params.iter().map(String::as_str).collect();
    let (value, gradient) = tape
        .gradient(objective, &axes, workers)
        .map_err(tape_error)?;
    let card = crate::analysis::sens::card_axes(deck);
    let rows = params
        .into_iter()
        .zip(gradient)
        .map(|(parameter, g)| {
            let (nominal, scale) = card(&parameter, g.nominal).unwrap_or((g.nominal, 1.));
            Row {
                parameter,
                nominal,
                derivative: g.derivative * scale,
                metrics: None,
            }
        })
        .collect();
    report("saltation", label, value, rows)?;
    let count = tape.events().len();
    if outcome::json() {
        outcome::field("startup", quoted(if dc { "dc" } else { "charge" }));
        let events = tape
            .events()
            .iter()
            .map(|e| {
                format!(
                    r#"{{"switch":{},"time":{},"on":{}}}"#,
                    quoted(switches[&e.switch]),
                    e.time,
                    e.on
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        outcome::field("event_count", count.to_string());
        outcome::field("events", format!("[{events}]"));
    } else {
        let mut out = outcome::stdout();
        writeln!(out, "{count} switching events")?;
        for e in tape.events() {
            writeln!(
                out,
                "{:.12e} s   {} {}",
                e.time,
                switches[&e.switch],
                if e.on { "ON" } else { "OFF" }
            )?;
        }
    }
    Ok(())
}

// Stage is a specific four-state model. Match the elaborated connectivity
// and consume every device once. Instance names and declaration order are free.
struct Part<'a> {
    card: &'a SpiceElement,
    pins: Vec<Node>,
}

impl Part<'_> {
    fn value(&self) -> Result<f64> {
        let [v] = self.card.args.as_slice() else {
            return Err(format!("expected a scalar value for {}", self.card.name).into());
        };
        number(&self.card.name, v)
    }

    fn other(&self, node: Node) -> Result<Node> {
        match *self.pins.as_slice() {
            [a, b] if a == node => Ok(b),
            [a, b] if b == node => Ok(a),
            _ => Err(format!("unexpected connections on {}", self.card.name).into()),
        }
    }
}

struct Parts<'a>(Vec<Part<'a>>);

impl<'a> Parts<'a> {
    fn take(&mut self, role: &str, matches: impl Fn(&Part) -> bool) -> Result<Part<'a>> {
        let mut found = self.0.iter().enumerate().filter(|(_, p)| matches(p));
        let (index, _) = found
            .next()
            .ok_or_else(|| format!("missing {role} in MOS1 stage"))?;
        if found.next().is_some() {
            return Err(format!("ambiguous {role} in MOS1 stage").into());
        }
        Ok(self.0.swap_remove(index))
    }

    fn capacitor(&mut self, role: &str, a: Node, b: Node) -> Result<f64> {
        self.take(role, |p| {
            p.card.kind == 'c' && (p.pins == [a, b] || p.pins == [b, a])
        })?
        .value()
    }

    fn drive(&mut self, role: &str, node: Node) -> Result<&'a SpiceElement> {
        Ok(self
            .take(role, |p| p.card.kind == 'v' && p.pins == [node, GROUND])?
            .card)
    }

    fn dc(&mut self, role: &str, node: Node) -> Result<f64> {
        let source = self.drive(role, node)?;
        deck::dc_source_value(&source.args).ok_or_else(|| format!("expected DC {role}").into())
    }
}

fn close(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && (a - b).abs() <= 128. * f64::EPSILON * a.abs().max(b.abs())
}

fn stage_mos<'a>(deck: &LoadedDeck, circuit: &'a Circuit, part: &Part) -> Result<&'a Mos1> {
    let e = part.card;
    let m = circuit
        .mos1_instance(&e.name)
        .ok_or_else(|| format!("{} requires MOS1", e.name))?;
    let card = e
        .args
        .first()
        .and_then(|name| deck.models.get(name))
        .ok_or("missing MOS1 model")?;
    // Series nodes and junction charges are separate stamps in the builder.
    let junctions = card
        .numeric
        .iter()
        .any(|(k, v)| matches!(k.as_str(), "cj" | "cjsw" | "cbd" | "cbs") && *v != 0.);
    if m.terminals != part.pins.as_slice()
        || junctions
        || m.multiplier != 1.
        || [m.isat, m.gmin, m.js, m.gamma, m.cgbo, m.cj, m.meyer_cox]
            .iter()
            .any(|&v| v != 0.)
    {
        return Err(format!("{} requires unit MOS1 with is=0 gmin=0 and no body effect, series or junction parasitics", e.name).into());
    }
    Ok(m)
}

fn gate_pair<'a>(mos: &[&'a Mos1], src: Node) -> Result<[&'a Mos1; 2]> {
    let find = |kind| {
        let mut found = mos
            .iter()
            .copied()
            .filter(|m| m.kind == kind && m.terminals[2] == src);
        let m = found.next().ok_or("missing complementary MOS1 switch")?;
        if found.next().is_some() {
            return Err("ambiguous complementary MOS1 switch");
        }
        Ok(m)
    };
    Ok([find(MosType::Nmos)?, find(MosType::Pmos)?])
}

fn width_ratio(track: [&Mos1; 2], pair: [&Mos1; 2]) -> Result<f64> {
    let ratio = pair[0].w / track[0].w;
    for (a, b) in track.into_iter().zip(pair) {
        if a.l != b.l
            || a.vth != b.vth
            || a.kp != b.kp
            || a.lambda != b.lambda
            || a.terminals[3] != b.terminals[3]
            || !close(b.w / a.w, ratio)
        {
            return Err("expected matched MOS1 laws and a common N/P width ratio per gate".into());
        }
    }
    Ok(ratio)
}

#[derive(Clone, Copy)]
struct Ramp {
    start: f64,
    end: f64,
    from: f64,
    to: f64,
}

fn ramps(e: &SpiceElement, step: f64, stop: f64) -> Result<Vec<Ramp>> {
    let points = if let Some(Source::Pwl(points)) = e.pwl()? {
        points
    } else if let Some(i) = e.args.iter().position(|a| a == "pulse") {
        let params = e.args[i + 1..]
            .iter()
            .map(|a| number(&e.name, a))
            .collect::<Result<Vec<_>>>()?;
        let p = PulseWaveform::from_spice(&params, step, stop)?;
        if p.delay < 0. || p.delay + p.period < stop {
            return Err("expected one non-repeating clock cycle".into());
        }
        let rise = p.delay + p.rise;
        let fall = rise + p.width;
        vec![
            (p.delay, p.lo),
            (rise, p.hi),
            (fall, p.hi),
            (fall + p.fall, p.lo),
        ]
    } else {
        return Err(format!("{} requires a PWL or PULSE clock", e.name).into());
    };
    let mut edges = Vec::new();
    for &[(start, from), (end, to)] in points.array_windows() {
        if start >= stop || close(start, stop) || from == to {
            continue;
        }
        if end <= start || end > stop {
            return Err(format!("invalid clock edge on {}", e.name).into());
        }
        edges.push(Ramp {
            start,
            end,
            from,
            to,
        });
    }
    Ok(edges)
}

fn clock(parts: &mut Parts, pair: [&Mos1; 2], vdd: f64, step: f64, stop: f64) -> Result<Vec<Ramp>> {
    let pos = ramps(parts.drive("NMOS clock", pair[0].terminals[1])?, step, stop)?;
    let neg = ramps(parts.drive("PMOS clock", pair[1].terminals[1])?, step, stop)?;
    if pos.len() != neg.len()
        || !pos.iter().zip(neg).all(|(p, n)| {
            close(p.start, n.start)
                && close(p.end, n.end)
                && close(p.from + n.from, vdd)
                && close(p.to + n.to, vdd)
        })
    {
        return Err("expected complementary NMOS and PMOS clocks".into());
    }
    Ok(pos)
}

struct Amplifier {
    driver: Option<Node>,
    cm: Node,
    sum: Node,
    out: Node,
    gain: f64,
    r_out: f64,
}

fn bind_amplifier(deck: &LoadedDeck, circuit: &Circuit, parts: &mut Parts) -> Result<Amplifier> {
    let node = |n: &str| circuit.node(n).ok_or_else(|| format!("unknown node {n}"));
    // Vdriver = Vcm - A (Vsum - Vcm), or its Norton equivalent.
    // The CLI elaborator lowers SPICE E and G into linear controlled sources.
    let [(
        Extra::Linear {
            p,
            n,
            voltage,
            control:
                Control::Voltage {
                    p: cp,
                    n: cn,
                    td: None,
                },
            gain,
            ..
        },
        _,
    )] = deck.extra.as_slice()
    else {
        return Err("expected one undelayed E or G amplifier in MOS1 stage".into());
    };
    let (driver, cm, plus, minus) = (node(p)?, node(n)?, node(cp)?, node(cn)?);
    let (sum, coeff) = if plus == cm {
        (minus, *gain)
    } else if minus == cm {
        (plus, -*gain)
    } else {
        return Err("amplifier must sense the summing node relative to Vcm".into());
    };
    let rout = parts.take("output resistance", |p| {
        p.card.kind == 'r' && p.pins.contains(&driver)
    })?;
    let r_out = rout.value()?;
    let (out, gain) = if *voltage {
        (rout.other(driver)?, coeff)
    } else if rout.other(driver)? == cm {
        (driver, -coeff * r_out)
    } else {
        return Err("Norton output resistance must return to Vcm".into());
    };
    Ok(Amplifier {
        driver: voltage.then_some(driver),
        cm,
        sum,
        out,
        gain,
        r_out,
    })
}

fn bind_stage(deck: &LoadedDeck, steps: usize) -> Result<Stage> {
    deck.reject_global_shunts("swcap --mode swcap")?;
    let (step, stop) = deck
        .tran
        .ok_or("swcap requires .tran ending at the transfer strobe")?;
    let config = deck.transient_config()?;
    if deck.options.contains_key("method") && config.method != Method::BackwardEuler {
        return Err("the switched-capacitor stage requires backward Euler (method=be)".into());
    }
    if !deck.nports.is_empty()
        || !deck.rf.ports.is_empty()
        || !deck.rf.lines.is_empty()
        || !deck.typed.is_empty()
        || !deck.capacitor_ic.is_empty()
    {
        return Err("unsupported devices or capacitor ICs in MOS1 stage".into());
    }
    let circuit = deck.circuit()?;
    let mut parts = Parts(Vec::new());
    let mut mos = Vec::new();
    for e in deck.elements() {
        let pins = e
            .nodes
            .iter()
            .map(|n| circuit.node(n).ok_or_else(|| format!("unknown node {n}")))
            .collect::<std::result::Result<_, _>>()?;
        let part = Part { card: e, pins };
        match e.kind {
            'm' => mos.push(stage_mos(deck, &circuit, &part)?),
            'r' | 'c' | 'v' => parts.0.push(part),
            _ => return Err(format!("unsupported device {} in MOS1 stage", e.name).into()),
        }
    }
    if !matches!(mos.len(), 4 | 6) {
        return Err("expected two MOS1 transmission gates and an optional tied dummy pair".into());
    }
    let cap = mos[0].terminals[0];
    if mos.iter().any(|m| m.terminals[0] != cap) {
        return Err("all MOS1 drains must share the sampling node".into());
    }

    let Amplifier {
        driver,
        cm,
        sum,
        out,
        gain,
        r_out,
    } = bind_amplifier(deck, &circuit, &mut parts)?;
    let rin = parts.take("input resistance", |p| p.card.kind == 'r')?;
    let input = *rin
        .pins
        .iter()
        .find(|&&n| mos.iter().any(|m| m.terminals[2] == n))
        .ok_or("input resistance must feed the track gate")?;
    let vin = rin.other(input)?;
    let track @ [n, p] = gate_pair(&mos, input)?;
    let transfer = gate_pair(&mos, sum)?;
    let supply = p.terminals[3];
    let mut distinct = vec![
        GROUND,
        input,
        cap,
        sum,
        out,
        vin,
        cm,
        supply,
        n.terminals[1],
        p.terminals[1],
        transfer[0].terminals[1],
        transfer[1].terminals[1],
    ];
    distinct.extend(driver);
    if n.terminals[3] != GROUND
        || distinct
            .iter()
            .enumerate()
            .any(|(i, v)| distinct[..i].contains(v))
    {
        return Err("shorted stage nodes or invalid MOS1 body connections".into());
    }
    if mos
        .iter()
        .any(|m| (m.cox, m.cgdo, m.cgso) != (n.cox, n.cgdo, n.cgso))
    {
        return Err("expected common MOS1 cox, cgdo and cgso".into());
    }
    let dummy_ratio = if mos.len() == 6 {
        let dummy = gate_pair(&mos, cap)?;
        if dummy[0].terminals[1] != p.terminals[1] || dummy[1].terminals[1] != n.terminals[1] {
            return Err("dummy must use the opposite track clocks".into());
        }
        width_ratio(track, dummy)?
    } else {
        0.
    };

    let vdd = parts.dc("Vdd", supply)?;
    let v_in = parts.dc("Vin", vin)?;
    let v_cm = parts.dc("Vcm", cm)?;
    if !close(v_cm, vdd / 2.) {
        return Err("expected Vcm = Vdd/2".into());
    }
    let mut missing = BTreeMap::from([(input, v_in), (cap, v_cm), (sum, v_cm), (out, v_cm)]);
    for (name, &value) in &deck.ic {
        let expected = circuit
            .node(name)
            .and_then(|node| missing.remove(&node))
            .ok_or_else(|| format!("unsupported initial condition for {name}"))?;
        if !close(value, expected) {
            return Err(format!("expected initial voltage {expected} on {name}").into());
        }
    }
    if !missing.is_empty() {
        let assignments = circuit
            .named_nodes()
            .filter_map(|(name, node)| missing.get(&node).map(|v| format!("v({name})={v}")))
            .collect::<Vec<_>>()
            .join(" ");
        return Err(format!("missing initial conditions (add .ic {assignments})").into());
    }
    let phi1 = clock(&mut parts, track, vdd, step, stop)?;
    let phi2 = clock(&mut parts, transfer, vdd, step, stop)?;
    let ([rise, fall], [share]) = (phi1.as_slice(), phi2.as_slice()) else {
        return Err("expected track rise, track fall and one transfer rise".into());
    };
    if rise.start != 0.
        || rise.from != 0.
        || fall.to != 0.
        || share.from != 0.
        || !close(rise.to, fall.from)
        || !close(rise.to, share.to)
        || !close(fall.end, fall.start + rise.end)
        || !close(share.end, share.start + rise.end)
    {
        return Err("expected equal clock swings and edge times, with track rising at zero".into());
    }
    let stage = Stage {
        steps_per_span: steps,
        mos_level: 1,
        c_s: parts.capacitor("sampling capacitor", cap, GROUND)?,
        c_f: parts.capacitor("feedback capacitor", sum, out)?,
        c_load: parts.capacitor("load capacitor", out, GROUND)?,
        r_in: rin.value()?,
        r_out,
        gain,
        vdd,
        v_in,
        w_n: n.w,
        w_p: p.w,
        l_n: n.l,
        l_p: p.l,
        vto_n: n.vth,
        vto_p: -p.vth,
        kp_n: n.kp,
        kp_p: p.kp,
        lambda_n: n.lambda,
        lambda_p: p.lambda,
        c_ox: n.cox,
        c_gd: n.cgdo,
        c_gs: n.cgso,
        transfer_ratio: width_ratio(track, transfer)?,
        dummy_ratio,
        clock_swing: rise.to,
        edge_slope: rise.to / rise.end,
        t_sample: fall.start,
        t_hold: share.start,
        t_transfer: stop,
        temperature: deck
            .options
            .get("temp")
            .map_or(Ok(27.), |t| number("temperature", t))?
            + 273.15,
    };
    if let Some(extra) = parts.0.first() {
        return Err(format!("unexpected device {} in MOS1 stage", extra.card.name).into());
    }
    stage.validate()?;
    Ok(stage)
}

const METRICS: [&str; 8] = [
    "v_track_err",
    "v_pedestal",
    "v_out_transfer",
    "gain_error",
    "v_n_rms",
    "total_error_rss",
    "gain",
    "q_load",
];

struct Measurements([f64; METRICS.len()]);

impl Measurements {
    // Relative to precharge, gain = ΔVout/ΔVin and Qload = Cload ΔVout.
    // The two derived observations also depend directly on the design axes.
    fn new(
        stage: &Stage,
        nominal: Metrics,
        gradient: Option<&swcap_adjoint::Sensitivity>,
    ) -> Result<Self> {
        let input = stage.v_in - stage.vdd / 2.;
        let output = nominal.v_out_transfer - stage.vdd / 2.;
        let gain = output / input;
        let (m, gain, charge) = if let Some(g) = gradient {
            let d = |p| f64::from(g.parameter == p);
            let dcm = d(Parameter::Vdd) / 2.;
            let dy = g.derivative.v_out_transfer - dcm;
            (
                g.derivative,
                (dy - gain * (d(Parameter::Vin) - dcm)) / input,
                d(Parameter::Cload) * output + stage.c_load * dy,
            )
        } else {
            (nominal, gain, stage.c_load * output)
        };
        let values = [
            m.v_track_err,
            m.v_pedestal,
            m.v_out_transfer,
            m.gain_error,
            m.v_n_rms,
            m.total_error_rss,
            gain,
            charge,
        ];
        if values.iter().any(|v| !v.is_finite()) {
            return Err("non-finite switched-capacitor measurement".into());
        }
        Ok(Self(values))
    }

    fn json(&self) -> String {
        let fields = METRICS
            .into_iter()
            .zip(self.0)
            .map(|(key, v)| format!(r#""{key}":{v}"#))
            .collect::<Vec<_>>()
            .join(",");
        format!("{{{fields}}}")
    }
}

fn switched_capacitor(
    deck: &LoadedDeck,
    index: usize,
    axes: &[Parameter],
    workers: usize,
    steps: Option<usize>,
) -> Result<()> {
    let mut stage = bind_stage(
        deck,
        steps.unwrap_or_else(|| Stage::default().steps_per_span),
    )?;
    outcome::phase(Exit::Exec);
    if steps.is_none() {
        // Backward Euler is first order. Compare gain error itself: a small
        // change in the gain can reverse the sign of this residual.
        let mut coarse = stage.measure()?.gain_error;
        loop {
            stage.steps_per_span *= 2;
            let fine = stage.measure()?.gain_error;
            let change = (fine - coarse).abs();
            if change <= 1e-7 + 0.005 * fine.abs() && coarse.signum() == fine.signum() {
                break;
            }
            if stage.steps_per_span == 65536 {
                return Err(Exit::Inconclusive.error(format!(
                    "gain_error did not converge at 65536 steps per span (last change {change:e})"
                )));
            }
            coarse = fine;
        }
    }
    let result = swcap_adjoint::analyze(&stage, axes, workers)?;
    let metrics = Measurements::new(&stage, result.metrics, None)?;
    let mut rows = Vec::new();
    for g in &result.gradients {
        let derivatives = Measurements::new(&stage, result.metrics, Some(g))?;
        rows.push(Row {
            parameter: format!("{:?}", g.parameter),
            nominal: stage[g.parameter],
            derivative: derivatives.0[index],
            metrics: Some(derivatives),
        });
    }
    report("swcap", METRICS[index], metrics.0[index], rows)?;
    if outcome::json() {
        outcome::field("metrics", metrics.json());
        outcome::field("steps_per_span", stage.steps_per_span.to_string());
        outcome::field("reverse_solves", result.reverse_solves.to_string());
        outcome::field("sha256", quoted(&result.sha256));
    } else {
        writeln!(
            outcome::stdout(),
            "steps_per_span       {}",
            stage.steps_per_span
        )?;
        for (name, value) in METRICS.into_iter().zip(metrics.0) {
            writeln!(outcome::stdout(), "{name:<20} {value:.12e}")?;
        }
    }
    Ok(())
}
