//! Map named drives and SPICE input ports to the solver's unit XF excitations.
use super::{Flags, LoadedDeck, Result, Table};
use crate::probe_core::voltage_difference;
use crate::{front::tokens, rf::voltage_nodes};
use zams_solve::{Circuit, Node, PoleZero, SensOutput, Source, XfSource, GROUND};

pub(super) const HELP: &str =
    "Find finite s-plane poles and zeros at the DC operating point (rad/s).
  --source NAME         Unit voltage or current source, or RF port
  --probe V(out[,ref])  Differential output voltage
  --doublet-tol VALUE   Maximum relative pole-zero separation (default 0.2)
  --poles-only          Skip transfer zeros and the transfer check
With no source or card, report circuit poles. Options override the deck readout.
  .pz V(out[,ref]) [SOURCE]
  analysis (out ref) pz [iprobe=SOURCE]
  .pz IN+ IN- OUT+ OUT- vol|cur pol|zer|pz
The port form drives V(IN+,IN-) or injects current into IN+ from IN-.
Keep repeated roots and common factors. Gain is K in H(s) = K product(s-z)/product(s-p).
max_relative_error compares this transfer with three independent XF samples.
A summary row preserves gain for a transfer with no finite roots.";

#[derive(PartialEq)]
enum Input {
    Named(String),
    Voltage([String; 2]),
    Current([String; 2]),
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Poles,
    Zeros,
    Both,
}

#[derive(PartialEq)]
pub(crate) struct Card {
    input: Option<Input>,
    output: [String; 2],
    mode: Mode,
}

impl Card {
    pub(crate) fn named(output: [String; 2], source: Option<String>) -> Self {
        Self {
            input: source.map(Input::Named),
            output,
            mode: Mode::Both,
        }
    }

    pub(crate) fn parse(
        args: &str,
        node: impl Fn(&str) -> String,
        name: impl Fn(&str) -> String,
    ) -> Result<Self> {
        let args = args.to_ascii_lowercase();
        let fields = tokens(&args)?;
        match fields.as_slice() {
            [probe, rest @ ..] if rest.len() <= 1 => Ok(Self::named(
                voltage_nodes(probe)?.map(|n| node(&n)),
                rest.first().map(|s| name(s)),
            )),
            [p, n, out, reference, drive, mode] => {
                let pins = [node(p), node(n)];
                Ok(Self {
                    input: Some(match *drive {
                        "vol" => Input::Voltage(pins),
                        "cur" => Input::Current(pins),
                        _ => return Err(".pz input requires vol or cur".into()),
                    }),
                    output: [node(out), node(reference)],
                    mode: match *mode {
                        "pol" => Mode::Poles,
                        "zer" => Mode::Zeros,
                        "pz" => Mode::Both,
                        _ => return Err(".pz requires pol, zer or pz".into()),
                    },
                })
            }
            _ => Err(
                "expected .pz V(out[,ref]) [SOURCE] or .pz IN+ IN- OUT+ OUT- vol|cur pol|zer|pz"
                    .into(),
            ),
        }
    }
}

fn named(deck: &LoadedDeck, label: &str) -> Result<XfSource> {
    let name = deck.element_name(label)?;
    if let Some((id, volts, _)) = deck
        .independent_sources()
        .find(|(s, _, _)| s.eq_ignore_ascii_case(name))
    {
        return Ok(if volts {
            XfSource::Voltage(id.into())
        } else {
            XfSource::Current(id.into())
        });
    }
    deck.rf
        .analyzed_ports()
        .iter()
        .position(|port| port.name.eq_ignore_ascii_case(name))
        .map(XfSource::RfPort)
        .ok_or_else(|| format!("unknown independent source or RF port {label}").into())
}

// Clamp only the small-signal voltage. A resistor or current source can
// establish a nonzero bias even without an independent voltage source.
fn port_bias(deck: &LoadedDeck, pins: &[String; 2]) -> Result<f64> {
    let mut original = deck.circuit()?;
    let [p, n] = pins.clone();
    let (p, n) = SensOutput::Voltage(p, n).resolve(&original)?;
    let bias = deck
        .resistances(&original)?
        .operating_point(&mut original, 0., None, None)
        .map_err(crate::outcome::execution)?;
    Ok(voltage_difference(&bias, (p, n)))
}

impl Input {
    // The sign converts an existing reversed voltage source to the card orientation.
    fn bind(&self, deck: &LoadedDeck) -> Result<(Circuit, XfSource, f64)> {
        let pins = match self {
            Self::Named(label) => {
                let drive = named(deck, label)?;
                return Ok((deck.circuit()?, drive, 1.));
            }
            Self::Voltage(pins) | Self::Current(pins) => pins,
        };
        let mut b = deck.builder()?;
        let node = |s: &str| {
            b.probe_node(s)
                .ok_or_else(|| format!("unknown .pz input node {s}"))
        };
        let [p, n] = [node(&pins[0])?, node(&pins[1])?];
        if p == n {
            return Err(".pz requires distinct input terminals".into());
        }
        // Whitespace keeps the test source outside the deck namespace.
        let id = " pz drive";
        if matches!(self, Self::Current(_)) {
            b.named_current(id, n, p, Source::Dc(0.), Default::default())?;
            return Ok((deck.finish_circuit(b)?, XfSource::Current(id.into()), 1.));
        }
        for (name, volts, terminals) in deck.independent_sources() {
            if volts {
                let pair = [node(&terminals[0])?, node(&terminals[1])?];
                if pair == [p, n] || pair == [n, p] {
                    let sign = if pair == [p, n] { 1. } else { -1. };
                    return Ok((
                        deck.finish_circuit(b)?,
                        XfSource::Voltage(name.into()),
                        sign,
                    ));
                }
            }
        }
        let bias = port_bias(deck, pins);
        let dc = bias.as_ref().copied().unwrap_or(0.);
        let branch = b.named_voltage(id, p, n, Source::Dc(dc), Default::default())?;
        let mut circuit = deck.finish_circuit(b)?;
        if let Err(error) = bias {
            // A floating input can leave the original DC system singular.
            // A zero-volt clamp solves the original equations only if it
            // supplies no current, even with other bias sources present.
            let x = deck
                .resistances(&circuit)?
                .operating_point(&mut circuit, 0., None, None)
                .map_err(crate::outcome::execution)?;
            if x[branch.0] != 0. {
                return Err(error);
            }
        }
        Ok((circuit, XfSource::Voltage(id.into()), 1.))
    }
}

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let card = deck.rf.pz.as_ref();
    let source = flags.get("--source").cloned().map(Input::Named);
    let input = source
        .as_ref()
        .or_else(|| card.and_then(|c| c.input.as_ref()));
    let mode = if flags.contains_key("--poles-only") || input.is_none() {
        Mode::Poles
    } else if source.is_some() || flags.contains_key("--probe") {
        Mode::Both
    } else {
        card.map_or(Mode::Both, |c| c.mode)
    };
    let probe = flags
        .get("--probe")
        .map(|s| voltage_nodes(s))
        .transpose()?
        .or_else(|| card.map(|c| c.output.clone()));
    let (c, drive, sign) = match input {
        Some(input) => {
            let (c, drive, sign) = input.bind(deck)?;
            (c, (mode != Mode::Poles).then_some(drive), sign)
        }
        None => (deck.circuit()?, None, 1.),
    };
    let output = match probe {
        Some([p, n]) => SensOutput::Voltage(p, n).resolve(&c)?,
        None if mode == Mode::Poles => (GROUND, GROUND),
        None => return Err("pz --source requires --probe V(out[,ref]) or a .pz card".into()),
    };
    deck.resistances(&c)?.check_implicit_dc(&c)?;
    let mut result = c
        .pole_zero_with_workers(drive, output, workers)
        .map_err(crate::outcome::execution)?;
    if result
        .poles
        .iter()
        .chain(&result.zeros)
        .any(|z| !z.is_finite())
        || result.gain.is_some_and(|k| !k.is_finite())
        || result.max_relative_error.is_some_and(|e| !e.is_finite())
    {
        return Err("non-finite pole-zero result".into());
    }
    if let Some((rank, bound)) = passive_rc_order(deck, &c, input) {
        if mode == Mode::Poles {
            // A rounded residual pivot in a floating capacitor component
            // can turn an infinite eigenvalue into a very fast pole of
            // either sign. Discard only modes excluded by passivity.
            result.poles.retain(|p| p.re <= 0. && p.abs() <= bound);
        }
        // A transfer can pass the XF samples even if a small shunt was
        // rounded away during stamping. Never edit a checked transfer.
        if result.poles.len() != rank {
            return Err("could not resolve the finite order of the passive RC pencil".into());
        }
    }
    result.gain = result.gain.map(|k| k * sign);
    let tol = flags
        .get("--doublet-tol")
        .map_or(Ok(0.2), |s| crate::expr::scalar(s))?;
    if tol < 0. {
        return Err(crate::Exit::Usage.error("negative --doublet-tol"));
    }
    if mode == Mode::Both && crate::outcome::json() {
        table.summaries.push((
            "doublets",
            format!(
                r#"{{"point":{},"pairs":[{}]}}"#,
                table.run,
                doublets(&result, tol)
            ),
        ));
    }
    report(table, result, mode)
}

// In an RC network the rank of C after shorting independent voltage
// sources is the number of independent capacitor voltages. Count a spanning
// forest directly, without subtracting nearly equal capacitances.
fn passive_rc_order(deck: &LoadedDeck, c: &Circuit, input: Option<&Input>) -> Option<(usize, f64)> {
    if !deck.extra.is_empty()
        || !deck.typed.is_empty()
        || deck.parasitics.is_some()
        || !deck.rf.ports.is_empty()
        || !deck.rf.lines.is_empty()
        || !deck.nports.is_empty()
    {
        return None;
    }
    let n = c.initial().len() + 1;
    let mut parent: Vec<_> = (0..n).collect();
    let mut join = |p, q| {
        let mut root = |node: Node| {
            let mut i = if node == GROUND { n - 1 } else { node.0 };
            while i != parent[i] {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            i
        };
        let (a, b) = (root(p), root(q));
        parent[a] = b;
        a != b
    };
    if let Some(Input::Voltage([p, q])) = input {
        join(c.node(p)?, c.node(q)?);
    }
    let mut conductance = 0.;
    if let Some(r) = deck.options.get("rshunt") {
        // At most one numerical shunt per named node.
        conductance += c.named_nodes().count() as f64 / crate::expr::scalar(r).ok()?;
    }
    for e in deck.elements() {
        match e.kind {
            'v' => {
                join(c.node(&e.nodes[0])?, c.node(&e.nodes[1])?);
            }
            'i' => (),
            'r' | 'c' if e.args.len() == 1 => {
                let value = crate::expr::scalar(&e.args[0]).ok().filter(|&v| v > 0.)?;
                if e.kind == 'r' {
                    conductance += value.recip();
                }
            }
            _ => return None,
        }
    }
    // Use the same capacitors as the pencil. CSHUNT adds grounded stamps
    // without adding C cards, and can change both rank and frequency bound.
    let mut rank = 0;
    let mut min_cap = f64::INFINITY;
    for &(p, q, value) in c.fixed_capacitors() {
        if value <= 0. {
            return None;
        }
        min_cap = min_cap.min(value);
        rank += usize::from(join(p, q));
    }
    // On each connected component, path differences bound the smallest
    // nonzero eigenvalue of C below by Cmin/n². Eliminating algebraic
    // voltages can only decrease G, whose norm is at most twice sum(1/R).
    Some((rank, 2. * conductance * (n as f64).powi(2) / min_cap))
}

#[test]
fn zero_capacitor_card_disables_passive_rc_filtering() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("zero.sp");
    std::fs::write(&path, "Zero capacitor\nR1 x 0 1k\nC1 x 0 0\n.end\n")?;
    let deck = crate::deck::load_deck(&path, &Flags::new())?;
    let c = deck.circuit()?;
    // The zero card has no stamp, so checking fixed_capacitors alone misses it.
    assert!(c.fixed_capacitors().is_empty());
    assert!(passive_rc_order(&deck, &c, None).is_none());
    Ok(())
}

fn report(table: &mut Table, result: PoleZero, mode: Mode) -> Result<()> {
    table.columns(
        [
            "kind",
            "index",
            "real_rad_s",
            "imag_rad_s",
            "gain",
            "max_relative_error",
        ]
        .map(String::from),
    )?;
    let missing = table.missing();
    let scalar = |v: Option<f64>| v.map_or_else(|| missing.to_owned(), |v| v.to_string());
    let gain = scalar(result.gain);
    let error = scalar(result.max_relative_error);
    if result.poles.is_empty() && result.zeros.is_empty() && mode == Mode::Both {
        table.row(&format!(
            "\"summary\",{missing},{missing},{missing},{gain},{error}"
        ));
    }
    let poles = if mode == Mode::Zeros {
        &[][..]
    } else {
        &result.poles
    };
    for (kind, roots) in [("pole", poles), ("zero", &result.zeros)] {
        for (i, root) in roots.iter().enumerate() {
            table.row(&format!(
                "\"{kind}\",{},{},{},{gain},{error}",
                i + 1,
                root.re,
                root.im
            ));
        }
    }
    Ok(())
}

// For a simple pole p, the relative step residue is the residue of
// H(s)/(s H(0)). Normalizing each factor cancels the fitted gain.
fn doublets(result: &PoleZero, tol: f64) -> String {
    use crate::json_number as n;
    let mut candidates = vec![];
    for (i, p) in result.poles.iter().enumerate() {
        for (j, z) in result.zeros.iter().enumerate() {
            let d = (*p - *z).abs() / p.abs().max(z.abs()).max(f64::MIN_POSITIVE);
            if d <= tol {
                candidates.push((d, i, j))
            }
        }
    }
    // The stable sort retains pole then zero index order on ties.
    candidates.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut poles = vec![false; result.poles.len()];
    let mut zeros = vec![false; result.zeros.len()];
    let mut rows = vec![];
    for (d, i, j) in candidates {
        if poles[i] || zeros[j] {
            continue;
        }
        poles[i] = true;
        zeros[j] = true;
        let p = result.poles[i];
        let mut residue = 1.;
        for z in &result.zeros {
            residue *= (*z - p).abs() / z.abs()
        }
        for (k, q) in result.poles.iter().enumerate() {
            if i != k {
                residue *= q.abs() / (*q - p).abs()
            }
        }
        let kind = if d == 0. { "cancelled" } else { "doublet" };
        let complex = p.im != 0.;
        let tau = n(Some(-1. / p.re));
        let amplitude = n(Some(residue));
        let omega = n(complex.then(|| p.abs()));
        let q = n(complex.then(|| -p.abs() / (2. * p.re)));
        rows.push(format!(
            r#"{{"pole":{},"zero":{},"kind":"{kind}","separation":{d},"tau_s":{tau},"relative_step_residue":{amplitude},"omega_n_rad_s":{omega},"q":{q}}}"#,i+1,j+1
        ));
    }
    rows.join(",")
}
