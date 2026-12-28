//! Single-point adjoints on elaborated SPICE cards. Keep the fixed driver
//! separate from the differentiated primitives so each is stamped once.
use crate::{
    deck::{load_single_deck, LoadedDeck, Probe},
    devices::{Control, Extra},
    outcome, quoted, Exit, Result,
};
use std::{collections::BTreeMap, io::Write, path::Path};
use zams_solve::{
    delta_adjoint::{
        DeltaAdjointCache, DeltaAdjointConfig, DeltaAdjointMode, DeltaAdjointResult, Element,
        WoodburyFallback,
    },
    pex_adjoint::{Attribution, Budget, PexCircuit, PexElement, PexKind, PexTag, RcValue, Rollup},
    Circuit, CircuitBuilder, Complex64 as Z, Node, SpiceElement, GROUND,
};

struct Measurement<'a> {
    probe: &'a str,
    positive: String,
    negative: String,
    hz: f64,
    workers: usize,
}

impl Measurement<'_> {
    fn output(&self, deck: &LoadedDeck, driver: &CircuitBuilder) -> Result<(Node, Node)> {
        let resolve = |name: &str| {
            driver
                .probe_node(deck.node_name(name)?)
                .ok_or_else(|| outcome::input(format!("unknown --probe node {name}")))
        };
        let pair = (resolve(&self.positive)?, resolve(&self.negative)?);
        if pair.0 == pair.1 {
            return Err(outcome::input(
                "--probe requires distinct voltage terminals",
            ));
        }
        Ok(pair)
    }

    fn load(&self, path: &Path, point: usize) -> Result<LoadedDeck> {
        let analysis = if self.hz == 0. { "op" } else { "ac" };
        let deck = load_single_deck(path, &BTreeMap::new(), false, Some(analysis))?;
        if !deck.typed.is_empty()
            || !deck.nports.is_empty()
            || !deck.rf.ports.is_empty()
            || !deck.rf.lines.is_empty()
            || !deck.libraries.is_empty()
        {
            return Err(outcome::input(
                "unsupported delta sensitivity device or model",
            ));
        }
        if self.hz > 0.
            && !deck
                .elements()
                .iter()
                .any(|e| e.ac.is_some_and(|ac| ac != Z::default()))
        {
            return Err(outcome::input(
                "set a nonzero AC drive on an independent source",
            ));
        }
        // Check the complete, bound circuit before either adjoint removes
        // parameter stamps from its fixed driver.
        crate::soa::check_assertions(&deck, crate::soa::Scope::Point(point))?;
        Ok(deck)
    }
}

fn frequency(s: &str) -> Result<f64> {
    let invalid = || Exit::Usage.error("--freq requires a positive finite frequency in Hz");
    let Some((number, power, 1)) = zams_solve::expr::scale(s) else {
        return Err(invalid());
    };
    let unit = &s[number.len() + zams_solve::expr::scale_len(power)..];
    if !unit.is_empty() && !unit.eq_ignore_ascii_case("hz") {
        return Err(invalid());
    }
    crate::number("--freq", s)
        .ok()
        .filter(|f| f.is_normal() && *f > 0. && (std::f64::consts::TAU * f).is_finite())
        .ok_or_else(invalid)
}

pub(super) fn run(args: &[String], out: &mut impl Write) -> Result<()> {
    let mut args = args.iter().map(String::as_str);
    let mut paths = Vec::new();
    let mut mode = None;
    let mut flags = BTreeMap::new();
    let mut tags = Vec::new();
    while let Some(arg) = args.next() {
        match arg {
            "--sens" | "--pex-sens" => {
                if mode.replace(arg).is_some() {
                    return Err(Exit::Usage.error("specify exactly one of --sens and --pex-sens"));
                }
            }
            "--threads" | "--freq" | "--probe" | "--pex-tag" => {
                let value = args
                    .next()
                    .filter(|s| !s.starts_with("--") && !s.is_empty())
                    .ok_or_else(|| Exit::Usage.error(format!("missing {arg} value")))?;
                if arg == "--pex-tag" {
                    tags.push(value);
                } else if flags.insert(arg, value).is_some() {
                    return Err(Exit::Usage.error(format!("repeated {arg}")));
                }
            }
            flag if flag.starts_with('-') => {
                return Err(Exit::Usage.error(format!("unknown option {flag}")));
            }
            path => paths.push(Path::new(path)),
        }
    }
    let workers = flags
        .get("--threads")
        .map_or(Ok(1), |s| crate::analysis::worker_count("--threads", s))?;
    let hz = match flags.get("--freq") {
        Some(s) => frequency(s)?,
        None if mode == Some("--pex-sens") => {
            return Err(Exit::Usage.error("--pex-sens requires --freq HZ"))
        }
        None => 0.,
    };
    let probe = *flags
        .get("--probe")
        .ok_or_else(|| Exit::Usage.error("missing --probe v(node[,ref])"))?;
    let (Probe::Voltage(positive), reference) =
        Probe::parse_pair(probe).map_err(|e| Exit::Usage.error(e))?
    else {
        return Err(Exit::Usage.error("delta sensitivities require --probe v(node[,ref])"));
    };
    let measurement = Measurement {
        probe,
        positive,
        negative: reference.unwrap_or_else(|| "0".into()),
        hz,
        workers,
    };
    for path in &paths {
        if !path.is_file() {
            return Err(Exit::Usage.error(format!("expected a SPICE file at {}", path.display())));
        }
    }
    outcome::phase(Exit::Input);
    match (mode, paths.as_slice()) {
        (Some("--pex-sens"), [path]) => pex(out, &measurement, &measurement.load(path, 0)?, &tags),
        (Some("--pex-sens"), _) => Err(Exit::Usage.error("--pex-sens requires one extracted deck")),
        _ if !tags.is_empty() => Err(Exit::Usage.error("--pex-tag requires --pex-sens")),
        (_, [base, edited]) => eco(
            out,
            &measurement,
            measurement.load(base, 0)?,
            measurement.load(edited, 1)?,
        ),
        _ => Err(Exit::Usage.error("--sens requires a base deck and an edited deck")),
    }
}

// Use the bound, flattened value. A model card or extra parameter can
// change the actual stamp and cannot be treated as a scalar R, C, L or G.
fn value(deck: &LoadedDeck, e: &SpiceElement) -> Result<f64> {
    let invalid = || outcome::input(format!("expected a scalar value for {}", e.name));
    let [token] = e.args.as_slice() else {
        return Err(invalid());
    };
    if matches!(e.kind, 'r' | 'c') && deck.models.contains_key(token) {
        return Err(invalid());
    }
    let v = crate::expr::scalar(token).map_err(|_| invalid())?;
    // Raw RLC literals use multiplication for normal stamps. Match that
    // rounding even when the ECO changes only the spelling of a number.
    if matches!(e.kind, 'r' | 'c' | 'l') {
        if let Some((number, power, 1)) = zams_solve::expr::scale(token) {
            let raw = number.parse::<f64>()? * 10_f64.powi(power as i32);
            if raw.is_normal() {
                return Ok(raw);
            }
        }
    }
    Ok(v)
}

// The CLI can elaborate voltage-controlled sources outside SpiceDeck.
// Move them out of the fixed builder and match them like ordinary cards.
fn take_gains(deck: &mut LoadedDeck) -> Result<Vec<SpiceElement>> {
    let mut cards = Vec::new();
    for (device, location) in std::mem::take(&mut deck.extra) {
        let Extra::Linear {
            name,
            p,
            n,
            voltage,
            gain,
            control:
                Control::Voltage {
                    p: cp,
                    n: cn,
                    td: None,
                },
        } = device
        else {
            return Err(outcome::input("unsupported device or delay in --sens"));
        };
        cards.push(SpiceElement {
            location,
            kind: if voltage { 'e' } else { 'g' },
            name,
            nodes: vec![p, n, cp, cn],
            args: vec![gain.to_string()],
            multiplier: 1.,
            ac: None,
        });
    }
    Ok(cards)
}

fn driver(deck: &LoadedDeck, parameters: &[&SpiceElement]) -> Result<CircuitBuilder> {
    if parameters.is_empty() {
        return Err(outcome::input("no elements selected for delta sensitivity"));
    }
    let names = parameters
        .iter()
        .map(|e| e.name.as_str())
        .collect::<Vec<_>>();
    deck.builder_from(&deck.without_elements(&names))
}

// A voltage source drives its KVL row. Positive SPICE current flows
// from p to n. Retain the low words when several drives share a row.
fn ac_drive(base: &LoadedDeck, circuit: &Circuit, size: usize) -> Result<Vec<Z>> {
    let mut rhs = vec![Z::default(); size];
    let mut tail = vec![Z::default(); size];
    for e in base.elements() {
        let Some(ac) = e.ac else { continue };
        let (inject, withdraw) = if e.kind == 'v' {
            (
                circuit.branch(&e.name).ok_or("missing voltage branch")?,
                GROUND,
            )
        } else {
            (
                circuit.node(&e.nodes[1]).ok_or("missing source terminal")?,
                circuit.node(&e.nodes[0]).ok_or("missing source terminal")?,
            )
        };
        for (row, z) in [(inject, ac), (withdraw, ac * -1.)] {
            if row != GROUND {
                let old = rhs[row.0];
                let sum = old + z;
                let part = sum - old;
                tail[row.0] += (old - (sum - part)) + (z - part);
                rhs[row.0] = sum;
            }
        }
    }
    for (z, low) in rhs.iter_mut().zip(tail) {
        *z += low;
    }
    Ok(rhs)
}

fn eco(
    out: &mut impl Write,
    m: &Measurement<'_>,
    mut base: LoadedDeck,
    mut edited: LoadedDeck,
) -> Result<()> {
    let base_gains = take_gains(&mut base)?;
    let edited_gains = take_gains(&mut edited)?;
    let mut live = BTreeMap::new();
    for e in edited.elements().iter().chain(&edited_gains) {
        if live.insert(&e.name, e).is_some() {
            return Err(outcome::input(format!("duplicate element {}", e.name)));
        }
    }
    if base.options != edited.options || base.elements().len() + base_gains.len() != live.len() {
        return Err(outcome::input(
            "--sens requires unchanged options and topology",
        ));
    }
    let mut parameters = Vec::new();
    let mut edits = Vec::new();
    for e in base.elements().iter().chain(&base_gains) {
        let next = live
            .remove(&e.name)
            .filter(|next| next.kind == e.kind && next.nodes == e.nodes)
            .ok_or_else(|| outcome::input(format!("--sens topology changed at {}", e.name)))?;
        match e.kind {
            'v' | 'i' => {
                if e.ac != next.ac || e.args != next.args || e.multiplier != next.multiplier {
                    return Err(outcome::input(format!("--sens source {} changed", e.name)));
                }
            }
            'r' | 'c' | 'l' | 'g' | 'e' => {
                let v = value(&edited, next)?;
                edits.push((parameters.len(), v));
                parameters.push(e);
            }
            _ => {
                return Err(outcome::input(format!(
                    "unsupported --sens element {}",
                    e.name
                )))
            }
        }
    }

    let mut fixed = driver(&base, &parameters)?;
    let mut elements = Vec::with_capacity(parameters.len());
    for e in &parameters {
        let v = value(&base, e)?;
        let p = fixed.node(&e.nodes[0]);
        let n = fixed.node(&e.nodes[1]);
        elements.push(match e.kind {
            'r' => Element::Resistor(p, n, v),
            'c' => Element::Capacitor(p, n, v),
            'l' => Element::Inductor(p, n, v),
            _ => {
                // E keeps the voltage-source incidence fixed. Its gain
                // contributes -gain * V(cp,cn) in that branch's KVL row.
                let (p, n) = if e.kind == 'e' {
                    (GROUND, fixed.dependent_voltage(&e.name, p, n)?)
                } else {
                    (p, n)
                };
                Element::Vccs(p, n, fixed.node(&e.nodes[2]), fixed.node(&e.nodes[3]), v)
            }
        });
    }
    let (p, n) = m.output(&base, &fixed)?;
    let circuit = fixed.build()?;
    let mut zero = circuit.initial();
    zero.fill(0.);
    let (g, c) = circuit.ac_jacobians(0., &zero)?;
    let mut readout = vec![Z::default(); zero.len()];
    for (node, sign) in [(p, 1.), (n, -1.)] {
        if node != GROUND {
            readout[node.0].re = sign;
        }
    }
    let drive = if m.hz == 0. {
        // At x=0 the DC residual is -b, including source waveform biases.
        circuit
            .dc_residual(0., &zero)?
            .into_iter()
            .map(|r| Z::new(-r, 0.))
            .collect()
    } else {
        ac_drive(&base, &circuit, zero.len())?
    };
    if drive.iter().all(|z| *z == Z::default()) {
        return Err(outcome::input("delta sensitivity requires a nonzero drive"));
    }
    let config = DeltaAdjointConfig {
        frequency_hz: m.hz,
        workers: m.workers,
        ..Default::default()
    };
    let mut cache =
        DeltaAdjointCache::with_linearization(&g, &c, &elements, &drive, &readout, config)?;
    edits.retain(|&(i, v)| cache.values()[i] != v);
    let result = cache.apply(&edits)?;
    report_eco(out, m, &parameters, cache.values(), &result)
}

fn pex(
    out: &mut impl Write,
    m: &Measurement<'_>,
    deck: &LoadedDeck,
    annotations: &[&str],
) -> Result<()> {
    if !deck.extra.is_empty() {
        return Err(outcome::input("unsupported PEX driver device"));
    }
    // With explicit extraction labels, unlisted RC stays in the driver.
    let mut labels = BTreeMap::new();
    for spec in annotations {
        let parts = spec.split(',').map(str::trim).collect::<Vec<_>>();
        if !(3..=4).contains(&parts.len()) || parts.iter().any(|s| s.is_empty()) {
            return Err(Exit::Usage.error("expected --pex-tag ELEMENT,NET,LAYER[,AGGRESSOR]"));
        }
        let name = deck
            .element_name(&parts[0].to_ascii_lowercase())?
            .to_owned();
        if labels
            .insert(name, (parts[1], parts[2], parts.get(3).copied()))
            .is_some()
        {
            return Err(Exit::Usage.error(format!("duplicate --pex-tag for {}", parts[0])));
        }
    }
    let mut parameters = Vec::new();
    for e in deck.elements() {
        match e.kind {
            'r' | 'c' if labels.is_empty() || labels.contains_key(&e.name) => parameters.push(e),
            'r' | 'c' | 'v' | 'i' | 'd' | 'm' => {}
            _ => return Err(outcome::input(format!("unsupported PEX device {}", e.name))),
        }
    }
    if parameters.len() < labels.len() {
        return Err(outcome::input("--pex-tag must name an existing R or C"));
    }
    let mut driver = driver(deck, &parameters)?;
    let mut elements = Vec::with_capacity(parameters.len());
    let mut tags = Vec::with_capacity(parameters.len());
    for e in parameters {
        let p = driver.node(&e.nodes[0]);
        let n = driver.node(&e.nodes[1]);
        let v = value(deck, e)?;
        let (kind, value) = match e.kind {
            'r' => (PexKind::WireR, RcValue::Ohms(v)),
            _ if p == GROUND || n == GROUND => (PexKind::GroundC, RcValue::Farads(v)),
            _ => (PexKind::CouplingC, RcValue::Farads(v)),
        };
        let (net, layer, aggressor) = labels.get(&e.name).copied().unwrap_or_else(|| {
            // Inline extractions commonly use net:tap names. Coupling
            // direction follows card order, even for parallel capacitors.
            let root = |i: usize| e.nodes[i].split(':').next().unwrap();
            (
                root(usize::from(p == GROUND)),
                "unknown",
                (kind == PexKind::CouplingC).then(|| root(1)),
            )
        });
        elements.push(PexElement {
            name: e.name.clone(),
            terminals: (p, n),
            value,
        });
        tags.push(PexTag {
            element_name: e.name.clone(),
            kind,
            net_name: net.into(),
            metal_layer: layer.into(),
            aggressor_net: aggressor.map(String::from),
        });
    }
    let output = m.output(deck, &driver)?;
    let circuit = PexCircuit::new(driver, &elements, &tags)?;
    let point = circuit
        .ac(output, &[m.hz], m.workers)?
        .pop()
        .ok_or("missing PEX frequency")?;
    report_pex(out, m, point.transfer, &point.magnitude)
}

fn header(out: &mut impl Write, m: &Measurement<'_>, mode: &str, transfer: Z) -> Result<()> {
    outcome::phase(Exit::Output);
    let value = if m.hz == 0. {
        transfer.re
    } else {
        transfer.abs()
    };
    if outcome::json() {
        outcome::field("mode", quoted(mode));
        outcome::field("probe", quoted(m.probe));
        outcome::field("frequency_hz", m.hz.to_string());
        outcome::field(
            "transfer",
            format!(r#"{{"re":{},"im":{}}}"#, transfer.re, transfer.im),
        );
        outcome::field("value", value.to_string());
        // Keep the scalar measurement usable by ordinary result/2 table
        // consumers. The full ranked lists in summary have no preview cap.
        if m.hz == 0. {
            writeln!(
                out,
                r#"{{"analysis":"dc","columns":[{}],"rows":[[{value}]]}}"#,
                quoted(m.probe)
            )?;
        } else {
            writeln!(
                out,
                r#"{{"analysis":"ac","columns":["frequency_hz",{}, {},"magnitude"],"rows":[[{},{},{},{value}]]}}"#,
                quoted(&format!("real({})", m.probe)),
                quoted(&format!("imag({})", m.probe)),
                m.hz,
                transfer.re,
                transfer.im
            )?;
        }
    } else {
        writeln!(out, "mode={mode} probe={} frequency_hz={:e} transfer_re={:e} transfer_im={:e} value={value:e}", m.probe, m.hz, transfer.re, transfer.im)?;
    }
    Ok(())
}

fn report_eco(
    out: &mut impl Write,
    m: &Measurement<'_>,
    parameters: &[&SpiceElement],
    values: &[f64],
    result: &DeltaAdjointResult,
) -> Result<()> {
    let (mode, fallback) = match result.mode {
        DeltaAdjointMode::WoodburyReuse => ("woodbury_reuse", None),
        DeltaAdjointMode::ColdFallback { reason } => (
            "cold_fallback",
            Some(match reason {
                WoodburyFallback::RankExceeded => "rank_exceeded",
                WoodburyFallback::IllConditioned => "ill_conditioned",
                WoodburyFallback::ResidualExceeded => "residual_exceeded",
                WoodburyFallback::NonFinite => "non_finite",
            }),
        ),
    };
    let mut rows = Vec::with_capacity(parameters.len());
    for ((e, &v), g) in parameters.iter().zip(values).zip(&result.gradients) {
        let sensitivity = if m.hz == 0. {
            g.d_output.re
        } else {
            (g.d_output / result.output).re * result.output.abs()
        };
        let impact = v * sensitivity;
        if !impact.is_finite() {
            return Err(outcome::input(format!("nonfinite impact for {}", e.name)));
        }
        rows.push((e, v, g, sensitivity, impact));
    }
    rows.sort_by(|a, b| {
        b.4.abs()
            .total_cmp(&a.4.abs())
            .then_with(|| a.0.name.cmp(&b.0.name))
    });
    header(out, m, mode, result.output)?;
    if outcome::json() {
        outcome::field("woodbury_rank", result.rank.to_string());
        outcome::field("fallback_reason", fallback.map_or("null".into(), quoted));
        outcome::field("new_factorizations", result.new_factorizations.to_string());
        outcome::field("forward_residual", result.forward_residual.to_string());
        outcome::field("adjoint_residual", result.adjoint_residual.to_string());
        outcome::field("adjoint_sha256", quoted(&result.sha256()));
        outcome::field("elements", array(rows.iter().map(|(e, v, g, sensitivity, impact)| {
            format!(r#"{{"name":{},"kind":"{}","nominal":{v},"sensitivity":{sensitivity},"impact":{impact},"d_re":{},"d_im":{},"d_db":{},"d_phase_rad":{}}}"#,
                quoted(&e.name), e.kind, g.d_output.re, g.d_output.im, g.d_db, g.d_phase_rad)
        })));
    } else {
        writeln!(out, "woodbury_rank={} fallback_reason={} new_factorizations={} forward_residual={:e} adjoint_residual={:e}",
            result.rank, fallback.unwrap_or("none"), result.new_factorizations, result.forward_residual, result.adjoint_residual)?;
        for (e, v, g, sensitivity, impact) in rows {
            writeln!(out, "{} nominal={v:e} sensitivity={sensitivity:e} impact={impact:e} d_re={:e} d_im={:e} d_db={:e} d_phase_rad={:e}",
                e.name, g.d_output.re, g.d_output.im, g.d_db, g.d_phase_rad)?;
        }
    }
    Ok(())
}

fn array(entries: impl Iterator<Item = String>) -> String {
    format!("[{}]", entries.collect::<Vec<_>>().join(","))
}

fn budget(b: Budget) -> String {
    format!(
        r#"{{"count":{},"sensitivity":{},"impact":{},"fraction":{}}}"#,
        b.count, b.sensitivity, b.impact, b.fraction
    )
}

fn groups<K>(rows: &[Rollup<K>], key: impl Fn(&K) -> String) -> String {
    array(rows.iter().map(|r| {
        format!(
            r#"{{{},"total":{},"wire_r":{},"ground_c":{},"coupling_c":{}}}"#,
            key(&r.key),
            budget(r.total),
            budget(r.wire_r),
            budget(r.ground_c),
            budget(r.coupling_c)
        )
    }))
}

fn report_pex(
    out: &mut impl Write,
    m: &Measurement<'_>,
    transfer: Z,
    report: &Attribution,
) -> Result<()> {
    header(out, m, "pex_adjoint", transfer)?;
    let kind = |k| match k {
        PexKind::WireR => "wire_r",
        PexKind::GroundC => "ground_c",
        PexKind::CouplingC => "coupling_c",
    };
    if outcome::json() {
        outcome::field("adjoint_sha256", quoted(&report.sha256()));
        outcome::field("total", budget(report.total));
        let work = report.work;
        outcome::field(
            "work",
            format!(
                r#"{{"ac_forward_solves":{},"dc_transposes":{},"complex_transposes":{}}}"#,
                work.ac_forward_solves, work.dc_transposes, work.complex_transposes
            ),
        );
        outcome::field("elements", array(report.elements.iter().map(|e| {
            let t = &e.tag;
            format!(r#"{{"name":{},"kind":"{}","net":{},"layer":{},"aggressor_net":{},"nominal":{},"sensitivity":{},"impact":{},"fraction":{}}}"#,
                quoted(&t.element_name), kind(t.kind), quoted(&t.net_name), quoted(&t.metal_layer),
                t.aggressor_net.as_deref().map_or("null".into(), quoted), e.nominal, e.sensitivity, e.impact, e.fraction)
        })));
        outcome::field(
            "nets",
            groups(&report.nets, |k| format!(r#""net":{}"#, quoted(k))),
        );
        outcome::field(
            "layers",
            groups(&report.layers, |k| format!(r#""layer":{}"#, quoted(k))),
        );
        outcome::field(
            "coupling_pairs",
            groups(&report.coupling_pairs, |(net, other)| {
                format!(
                    r#""victim_net":{},"aggressor_net":{}"#,
                    quoted(net),
                    quoted(other)
                )
            }),
        );
    } else {
        for e in &report.elements {
            writeln!(out, "{} kind={} net={} layer={} nominal={:e} sensitivity={:e} impact={:e} fraction={:e}",
                e.tag.element_name, kind(e.tag.kind), e.tag.net_name, e.tag.metal_layer, e.nominal, e.sensitivity, e.impact, e.fraction)?;
        }
        for r in &report.nets {
            writeln!(
                out,
                "net={} count={} impact={:e} fraction={:e}",
                r.key, r.total.count, r.total.impact, r.total.fraction
            )?;
        }
        for r in &report.coupling_pairs {
            writeln!(
                out,
                "victim_net={} aggressor_net={} count={} impact={:e} fraction={:e}",
                r.key.0, r.key.1, r.total.count, r.total.impact, r.total.fraction
            )?;
        }
    }
    Ok(())
}
