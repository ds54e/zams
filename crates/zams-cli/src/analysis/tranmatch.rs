//! Crossing times and delays on the nominal TR-BDF2 mesh.
use super::{dcmatch::Readout, *};
use crate::devices::{BehaviorKind, Extra, LocatedExtra};
use zams_solve::adjoint::{CrossingDirection, CrossingSpec, TimingSensitivity};
use zams_solve::Node;

pub(super) const HELP: &str = "Project mismatch on the nominal TR-BDF2 mesh of a .tran deck.
Waveform sources start at their time-zero values, even with an explicit DC bias.
Without --threshold, report terminal voltage and its spread at the stop time.
Switch Ron/Roff draws and draws in circuits with coupled inductors use paired solves.
  --probe EXPR --threshold V     Target v(node) or v(p,n) and threshold
  --direction rising|falling|either   Target edge (default either)
  --occurrence N                 Count matching edges from time zero (default 1)
  --trigger EXPR                 Report target time minus trigger time
  --trigger-threshold V          Defaults to the target threshold
  --trigger-direction EDGE       Default either
  --trigger-occurrence N         Default 1
  --h VALUE                      Elaboration half-step in standard deviations (default 0.001)
With --threshold, nominal, sigma and sensitivities are in seconds and variance in s².";

pub(super) const FLAGS: &[&str] = &[
    "--probe",
    "--threshold",
    "--direction",
    "--occurrence",
    "--trigger",
    "--trigger-threshold",
    "--trigger-direction",
    "--trigger-occurrence",
    "--h",
];

// Bind without starting a simulation so a campaign can validate every
// nominal point before scheduling its pilot or opening a ledger.
pub(super) fn crossings(
    deck: &LoadedDeck,
    c: &Circuit,
    probe: &str,
    flags: &Flags,
) -> Result<(CrossingSpec, Option<CrossingSpec>)> {
    let threshold = scalar(flags, "--threshold")?;
    let spec = |expr: &str, prefix: &str| -> Result<CrossingSpec> {
        crossing(flags, voltage_probe(deck, c, expr)?, prefix, || {
            Ok(threshold)
        })
    };
    let target = spec(probe, "--")?;
    let trigger = if let Some(expr) = flags.get("--trigger") {
        let mut trigger = spec(expr, "--trigger-")?;
        if flags.contains_key("--trigger-threshold") {
            trigger.threshold = scalar(flags, "--trigger-threshold")?;
        }
        Some(trigger)
    } else {
        if flags.keys().any(|k| k.starts_with("--trigger-")) {
            return Err("trigger options require --trigger".into());
        }
        None
    };
    Ok((target, trigger))
}

pub(super) fn measure(
    deck: &LoadedDeck,
    c: Circuit,
    readout: Readout<'_>,
    parameters: &[zams_solve::DcMismatchParameter],
    workers: usize,
) -> Result<TimingSensitivity> {
    let (target, trigger) = crossings(deck, &c, readout.probe, readout.flags)?;
    let (mut sim, resistances, stop) = start(deck, c, workers)?;
    let tape = resistances.record(&mut sim, stop)?;
    Ok(match trigger {
        Some(t) => tape.delay_gradient(&t, &target, parameters, workers)?,
        None => tape.crossing_gradient(&target, parameters, workers)?,
    })
}

pub(super) fn voltage_probe(deck: &LoadedDeck, c: &Circuit, expr: &str) -> Result<(Node, Node)> {
    if !expr.to_ascii_lowercase().starts_with("v(") {
        return Err("tranmatch requires a voltage probe".into());
    }
    deck.resolve_pair(expr, c)
}

pub(super) fn crossing(
    flags: &Flags,
    (p, n): (Node, Node),
    prefix: &str,
    threshold: impl FnOnce() -> Result<f64>,
) -> Result<CrossingSpec> {
    use CrossingDirection::*;
    let direction = match flags.get(&format!("{prefix}direction")).map(String::as_str) {
        Some("rising") => Rising,
        Some("falling") => Falling,
        None | Some("either") => Either,
        _ => return Err(format!("{prefix}direction requires rising, falling or either").into()),
    };
    let occurrence = format!("{prefix}occurrence");
    Ok(CrossingSpec {
        terms: vec![(p, 1.), (n, -1.)],
        threshold: threshold()?,
        direction,
        occurrence: if flags.contains_key(&occurrence) {
            count(flags, &occurrence)?.try_into()?
        } else {
            1
        },
    })
}

fn winding_pins((device, _): &LocatedExtra) -> Option<[&String; 2]> {
    match device {
        Extra::Behavior {
            kind: BehaviorKind::Inductance | BehaviorKind::Flux,
            p,
            n,
            ..
        } => Some([p, n]),
        _ => None,
    }
}

pub(super) fn start(
    deck: &LoadedDeck,
    c: Circuit,
    workers: usize,
) -> Result<(
    zams_solve::Simulator,
    crate::devices::resistance::Resistances,
    f64,
)> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let mut config = deck.transient_config()?;
    config.method = zams_solve::Method::TrBdf2;
    let elements = deck.elements();
    let mut windings = elements
        .iter()
        .filter(|e| e.kind == 'l')
        .map(|e| [&e.nodes[0], &e.nodes[1]])
        .chain(deck.extra.iter().filter_map(winding_pins));
    let winding = windings.next();
    // With only current sources at one terminal, KCL sets the winding
    // current. Refining L di/dt near zero amplifies subtraction noise
    // when there is no other storage.
    let forced = winding.is_some_and(|pins| {
        windings.next().is_none()
            && deck.parasitics.is_none()
            && deck.typed.is_empty()
            && deck.extra.iter().all(|e| winding_pins(e).is_some())
            && elements
                .iter()
                .all(|e| matches!(e.kind, 'i' | 'v' | 'r' | 'l'))
            && pins.into_iter().any(|pin| {
                pin != "0"
                    && elements
                        .iter()
                        .all(|e| matches!(e.kind, 'i' | 'l') || !e.nodes.contains(pin))
            })
    });
    if forced {
        crate::sim::limit_measurement_step(&mut config, &c);
    }
    // Keep equivalent linear networks on the same TR-BDF2 grid.
    // Regenerative edges still need adaptive error control.
    let linear = c.is_purely_linear_for_lu_reuse();
    if forced || linear {
        config.adaptive = false;
        config.initial_step = config.max_step;
    }
    config.osdi_workers = workers;
    let resistances = deck.resistances(&c)?;
    // As in sim, the waveform at t=0 supplies the transient operating point.
    let mut sim = resistances
        .start(c, config, vec![])
        .map_err(crate::outcome::execution)?;
    if winding.is_some() {
        // A forced inductor current can have a nonzero slope at t=0+. Starting
        // TR from the DC voltage instead doubles L di/dt at the first stage.
        // Project the whole circuit, including the drive seen by continuous
        // downstream probes. The tape retains the DC bias for sensitivities.
        let bias = (linear && !forced).then(|| sim.x.clone());
        sim.jump()?;
        // A voltage jump can excite a fast RC that the full step overshoots.
        if let Some(bias) = bias {
            sim.config.adaptive = sim
                .x
                .iter()
                .zip(bias.iter())
                .any(|(right, dc)| (right - dc).abs() > sim.config.atol);
        }
    }
    Ok((sim, resistances, stop))
}
