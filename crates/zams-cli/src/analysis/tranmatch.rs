//! Crossing times and delays on the nominal TR-BDF2 mesh.
use super::{dcmatch::Readout, *};
use crate::devices::{BehaviorKind, Extra, LocatedExtra};
use zams_solve::adjoint::{CrossingDirection, CrossingSpec, TimingSensitivity};
use zams_solve::{Config, Node, GROUND};

pub(super) const HELP: &str = "Project mismatch on the nominal TR-BDF2 mesh of a .tran deck.
Waveform sources start at their time-zero values, even with an explicit DC bias.
Without --threshold, report V(node) or I(branch) and its spread at the stop time.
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
    mesh(deck, &c, Some(readout.flags))?.measure(deck, c, readout, parameters, workers)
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

// The poles-only solve eliminates the algebraic constraints of a T
// equivalent and retains modes invisible at the probe. Keep adaptive
// control when there is no usable finite rate.
fn rl_step(c: &Circuit, config: &Config) -> Option<f64> {
    let spectrum = c.pole_zero_with_workers(None, (GROUND, GROUND), 1).ok()?;
    let fastest = spectrum.poles.iter().map(|p| p.abs()).reduce(f64::max)?;
    if !fastest.is_finite() || fastest == 0. {
        return None;
    }
    // Halve the measurement step to resolve the fastest mode. Round
    // near-ties down so equivalent pencils choose the same subdivision.
    let limit = (fastest.recip() * (1. - 1e-12) / 32.).max(config.min_step);
    let mut step = config.max_step;
    while step > limit {
        step = (step * 0.5).max(config.min_step);
    }
    Some(step)
}

pub(super) struct Mesh {
    config: Config,
    stop: f64,
    jump: bool,
}

pub(super) fn mesh(deck: &LoadedDeck, c: &Circuit, flags: Option<&Flags>) -> Result<Mesh> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let mut config = deck.transient_config()?;
    config.policy_inputs = crate::sim::deck_policy_inputs(deck)?;
    config.observe_trajectory_hash = crate::outcome::json();
    if let Some(flags) = flags {
        crate::solver_options::Surface::MismatchTran
            .resolve(flags)?
            .configure_analysis(&mut config);
    }
    // Both the mismatch adjoint and time-domain noise require a TR-BDF2
    // tape, regardless of the ordinary transient method selected by the deck.
    config.method = zams_solve::Method::TrBdf2;
    let elements = deck.elements();
    let mut windings = elements
        .iter()
        .filter(|e| e.kind == 'l')
        .map(|e| [&e.nodes[0], &e.nodes[1]])
        .chain(deck.extra.iter().filter_map(winding_pins));
    let winding = windings.next();
    let multiple_windings = windings.next().is_some();
    // fixed_capacitors only lists primitive stamps. LU reuse excludes
    // native transmission lines and device models. Check deck inputs too.
    let lumped = deck.parasitics.is_none()
        && deck.typed.is_empty()
        && deck.rf.lines.is_empty()
        && deck.nports.is_empty();
    // With only current sources at one terminal, KCL sets the winding
    // current. Refining L di/dt near zero amplifies subtraction noise
    // when there is no other storage.
    let forced = winding.is_some_and(|pins| {
        !multiple_windings
            && lumped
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
    let linear = c.is_purely_linear_for_lu_reuse();
    let memoryless = linear && !c.has_storage();
    let rl =
        multiple_windings && lumped && linear && !memoryless && c.fixed_capacitors().is_empty();
    if forced || rl {
        crate::sim::limit_measurement_step(&mut config, c);
    }
    let fixed = if forced || memoryless {
        Some(config.max_step)
    } else if rl {
        rl_step(c, &config).filter(|&step| crate::limits::transient(step, stop).is_ok())
    } else {
        None
    };
    if let Some(step) = fixed {
        config.adaptive = false;
        config.max_step = step;
        config.initial_step = step;
    }
    Ok(Mesh {
        config,
        stop,
        jump: winding.is_some(),
    })
}

type Transient = (
    zams_solve::Simulator,
    crate::devices::resistance::Resistances,
    f64,
);

pub(super) fn start(deck: &LoadedDeck, c: Circuit, workers: usize) -> Result<Transient> {
    mesh(deck, &c, None)?.start(deck, c, workers)
}

impl Mesh {
    pub(super) fn policy(&self, circuit: &Circuit) -> Result<zams_api::ResolvedSolverPolicy> {
        Ok(circuit.resolved_policy(&self.config)?)
    }

    pub(super) fn measure(
        &self,
        deck: &LoadedDeck,
        c: Circuit,
        readout: Readout<'_>,
        parameters: &[zams_solve::DcMismatchParameter],
        workers: usize,
    ) -> Result<TimingSensitivity> {
        // Even a paired timing measurement records the nominal trajectory.
        deck.check_transient_adjoint("tranmatch")?;
        let (target, trigger) = crossings(deck, &c, readout.probe, readout.flags)?;
        let (mut sim, resistances, stop) = self.start(deck, c, workers)?;
        let tape = resistances.record(&mut sim, stop)?;
        crate::sim::observe_run(&sim, 0)?;
        Ok(match trigger {
            Some(t) => tape.delay_gradient(&t, &target, parameters, workers)?,
            None => tape.crossing_gradient(&target, parameters, workers)?,
        })
    }

    pub(super) fn start(&self, deck: &LoadedDeck, c: Circuit, workers: usize) -> Result<Transient> {
        let mut config = self.config.clone();
        config.osdi_workers = workers;
        let resistances = deck.resistances(&c)?;
        // As in sim, the waveform at t=0 supplies the transient operating point.
        let mut sim = crate::sim::start_transient(deck, c, config, &resistances)
            .map_err(crate::outcome::execution)?;
        if self.jump && !deck.uic {
            // A forced inductor current can have a nonzero slope at t=0+. Starting
            // TR from the DC voltage instead doubles L di/dt at the first stage.
            // Project the whole circuit, including the drive seen by continuous
            // downstream probes. The tape retains the DC bias for sensitivities.
            sim.jump()?;
        }
        Ok((sim, resistances, self.stop))
    }
}

#[test]
fn mismatch_mesh_overrides_gear_and_trap_for_both_presets() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("mesh.sp");
    for method in ["gear", "trap"] {
        std::fs::write(
            &path,
            format!("mesh\n.options method={method}\nR1 a 0 1k\n.tran 1n 5n\n.end\n"),
        )?;
        let deck = crate::deck::load_deck(&path, &Flags::new())?;
        assert_ne!(deck.transient_config()?.method, zams_solve::Method::TrBdf2);
        for preset in ["cx", "ax"] {
            let flags = Flags::from([("--preset".into(), preset.into())]);
            let resolved = mesh(&deck, &deck.circuit()?, Some(&flags))?;
            assert_eq!(resolved.config.method, zams_solve::Method::TrBdf2);
            assert_eq!(resolved.config.step_ladder, preset == "ax");
        }
    }
    Ok(())
}
