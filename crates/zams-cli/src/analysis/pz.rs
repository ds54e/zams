//! Map named drives and SPICE input ports to the solver's unit XF excitations.
use super::{Flags, LoadedDeck, Result, Table};
use crate::{devices::Extra, front::tokens, rf::voltage_nodes};
use zams_solve::{voltage, Circuit, PoleZero, SensOutput, Source, XfSource, GROUND};

pub(super) const HELP: &str =
    "Find finite s-plane poles and zeros at the DC operating point (rad/s).
  --source NAME         Unit voltage or current source, or RF port
  --probe V(out[,ref])  Differential output voltage
  --poles-only          Skip transfer zeros and the transfer check
With no source or card, report circuit poles. Options override the deck readout.
  .pz V(out[,ref]) [SOURCE]
  analysis (out ref) pz [iprobe=SOURCE]
  .pz IN+ IN- OUT+ OUT- vol|cur pol|zer|pz
The port form drives V(IN+,IN-) or injects current into IN+ from IN-.
Keep repeated roots and common factors. Gain is K in H(s) = K product(s-z)/product(s-p).
max_relative_error compares this transfer with three independent XF samples.
A summary row preserves gain for a transfer with no finite roots.";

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

fn sources(deck: &LoadedDeck) -> impl Iterator<Item = (&str, bool, &[String])> {
    deck.elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'i'))
        .map(|e| (e.name.as_str(), e.kind == 'v', e.nodes.as_slice()))
        .chain(deck.extra.iter().filter_map(|(extra, _)| match extra {
            Extra::FileSource {
                name,
                voltage,
                pins,
                ..
            } => Some((name.as_str(), *voltage, pins.as_slice())),
            _ => None,
        }))
}

fn named(deck: &LoadedDeck, label: &str) -> Result<XfSource> {
    let name = deck.name(label);
    if let Some((id, volts, _)) = sources(deck).find(|(s, _, _)| s.eq_ignore_ascii_case(name)) {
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
        .operating_point(&mut original, 0., None, None)?;
    Ok(voltage(&bias, p) - voltage(&bias, n))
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
        for (name, volts, terminals) in sources(deck) {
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
                .operating_point(&mut circuit, 0., None, None)?;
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
    let mut result = c.pole_zero_with_workers(drive, output, workers)?;
    result.gain = result.gain.map(|k| k * sign);
    report(table, result, mode)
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
