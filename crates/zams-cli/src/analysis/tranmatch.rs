//! Crossing times and delays on one nominal TR-BDF2 trajectory.
use super::{
    dcmatch::{pair, Projection, Readout},
    *,
};
use zams_solve::adjoint::{AdjointTape, CrossingDirection, CrossingSpec, TimingSensitivity};

pub(super) const HELP: &str = "Project mismatch on the fixed TR-BDF2 mesh of a .tran deck.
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
    draws: &Projection,
    workers: usize,
) -> Result<TimingSensitivity> {
    use CrossingDirection::*;
    let flags = readout.flags;
    let threshold = scalar(flags, "--threshold")?;
    let spec = |expr: &str, prefix: &str| -> Result<CrossingSpec> {
        if !expr.to_ascii_lowercase().starts_with("v(") {
            return Err("tranmatch requires a voltage probe".into());
        }
        let (p, n) = pair(deck, &c, expr)?;
        let direction = match flags.get(&format!("{prefix}direction")).map(String::as_str) {
            Some("rising") => Rising,
            Some("falling") => Falling,
            None | Some("either") => Either,
            _ => {
                return Err(format!("{prefix}direction requires rising, falling or either").into())
            }
        };
        let occurrence = format!("{prefix}occurrence");
        Ok(CrossingSpec {
            terms: vec![(p, 1.), (n, -1.)],
            threshold,
            direction,
            occurrence: if flags.contains_key(&occurrence) {
                count(flags, &occurrence)?.try_into()?
            } else {
                1
            },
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
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let mut config = deck.transient_config()?;
    config.method = zams_solve::Method::TrBdf2;
    config.adaptive = false;
    config.initial_step = config.max_step;
    config.osdi_workers = workers;
    let mut sim = deck.resistances(&c)?.start(c, config, vec![])?;
    let tape = AdjointTape::record(&mut sim, stop)?;
    Ok(match trigger {
        Some(t) => tape.delay_gradient(&t, &target, &draws.parameters, workers)?,
        None => tape.crossing_gradient(&target, &draws.parameters, workers)?,
    })
}
