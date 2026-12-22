//! Crossing times and delays on the nominal TR-BDF2 mesh.
use super::{dcmatch::Readout, *};
use zams_solve::adjoint::{AdjointTape, CrossingDirection, CrossingSpec, TimingSensitivity};
use zams_solve::Node;

pub(super) const HELP: &str = "Project mismatch on the nominal TR-BDF2 mesh of a .tran deck.
  --probe EXPR --threshold V     Target v(node) or v(p,n) and threshold
  --direction rising|falling|either   Target edge (default either)
  --occurrence N                 Count matching edges from time zero (default 1)
  --trigger EXPR                 Report target time minus trigger time
  --trigger-threshold V          Defaults to the target threshold
  --trigger-direction EDGE       Default either
  --trigger-occurrence N         Default 1
  --h VALUE                      Elaboration half-step in standard deviations (default 0.001)
Nominal, sigma and signed draw sensitivities are seconds. Variance and contributions are s².";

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

pub(super) fn measure(
    deck: &LoadedDeck,
    c: Circuit,
    readout: Readout<'_>,
    parameters: &[zams_solve::DcMismatchParameter],
    workers: usize,
) -> Result<TimingSensitivity> {
    let flags = readout.flags;
    let threshold = scalar(flags, "--threshold")?;
    let spec = |expr: &str, prefix: &str| -> Result<CrossingSpec> {
        crossing(flags, voltage_probe(deck, &c, expr)?, prefix, || {
            Ok(threshold)
        })
    };
    let target = spec(readout.probe, "--")?;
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
    let (mut sim, _, stop) = start(deck, c, false, workers)?;
    let tape = AdjointTape::record(&mut sim, stop)?;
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

// The startup path validates threshold after direction, while the nominal
// path has already parsed it before binding the target.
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

pub(super) fn start(
    deck: &LoadedDeck,
    c: Circuit,
    startup: bool,
    workers: usize,
) -> Result<(
    zams_solve::Simulator,
    crate::devices::resistance::Resistances,
    f64,
)> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let mut config = deck.transient_config()?;
    config.method = zams_solve::Method::TrBdf2;
    config.adaptive = false;
    config.initial_step = config.max_step;
    config.osdi_workers = workers;
    let resistances = deck.resistances(&c)?;
    let mut sim = if startup {
        c.start_sine_mismatch(config)?
    } else {
        resistances.start(c, config, vec![])?
    };
    if !startup && deck.elements().iter().any(|e| e.kind == 'l') {
        // A forced inductor current can have a nonzero slope at t=0+. Starting
        // TR from the DC voltage instead doubles L di/dt at the first stage.
        // Project the whole circuit, including the drive seen by continuous
        // downstream probes. The tape retains the DC bias for sensitivities.
        let bias = sim.x.clone();
        sim.jump()?;
        // A voltage jump can excite a fast RC whose first trapezoidal
        // stage overshoots on the full deck step. Resolve that transient
        // with error control, then differentiate on the recorded mesh.
        sim.config.adaptive = sim
            .x
            .iter()
            .zip(bias.iter())
            .any(|(right, dc)| (right - dc).abs() > sim.config.atol);
    }
    Ok((sim, resistances, stop))
}
