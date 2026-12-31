//! Ranked card derivatives on the same deck points as the other analyses.
use super::{lti, required, scalar, Backend, Flags, LoadedDeck, Probe, Result, Table};
use crate::{devices::Extra, outcome};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use zams_solve::adjoint::TransientParameter;
use zams_solve::eye_adjoint::{eye_adjoint, Active, EyeSpec};
use zams_solve::stb_adjoint::{LoopGain, MarginGradient};
use zams_solve::{AcMismatchParameter, AcScale, AcSweep, StbSweep, GROUND};

pub(super) const EYE_HELP: &str =
    "Measure a labeled NRZ word from time zero on a DC-started TR-BDF2 .tran deck.
  --probe V(node)      Single-ended received voltage. A bare node also works.
  --ui SEC             Fixed unit interval. The .tran stop must cover the entire word.
  --bits 010...        Expected received bits, one per UI, including repeated bits.
  --threshold V        Fixed crossing threshold. Both rising and falling edges are required.
  --sample-phase SEC   Strobe offset in [0, UI), default UI/2.
  --sens NAME[,NAME...]  Rank signed adjoint derivatives for flattened card parameters
                       such as Rterm,Cload,M1.w. The labels, clock and mesh stay fixed.
                       Normalized impact is nominal times derivative. Rank by its maximum
                       absolute value across tied branches, retaining every active pair.
Report height in volts, width, peak-to-peak jitter and duty-cycle distortion in seconds.
The two zero-based indices identify the limiting one/zero UIs for height or latest/earliest
crossings for width and jitter. Duty-cycle distortion uses all crossings.
Use zams wave eye for an existing recording.";

// The solver differentiates the assembled stamp. Keep the requested name
// and the chain rule back to one card, including inherited multiplicity.
struct Card<'a> {
    name: &'a str,
    nominal: Option<f64>,
    scale: f64,
}

impl Card<'_> {
    fn gradient(&self, effective: f64, derivative: f64) -> Result<[f64; 3]> {
        let nominal = self.nominal.unwrap_or(effective / self.scale);
        let sensitivity = derivative * self.scale;
        let normalized = nominal * sensitivity;
        if !normalized.is_finite() {
            return Err(format!("non-finite normalized sensitivity for {}", self.name).into());
        }
        Ok([nominal, sensitivity, normalized])
    }
}

fn parameters<'a, T>(
    deck: &LoadedDeck,
    flags: &'a Flags,
    primitive: impl Fn(String) -> T,
) -> Result<(Vec<Card<'a>>, Vec<T>)> {
    let mut seen = BTreeSet::new();
    let mut cards = Vec::new();
    let mut params = Vec::new();
    if let Some(list) = flags.get("--sens") {
        let mut copies: BTreeMap<_, _> = deck
            .elements()
            .iter()
            .filter(|e| matches!(e.kind, 'i' | 's' | 'w') && e.multiplier != 1.)
            .map(|e| (e.name.as_str(), e.multiplier))
            .collect();
        for (extra, _) in &deck.extra {
            if let Extra::CurrentSwitch {
                name, multiplier, ..
            } = extra
            {
                copies.insert(name, *multiplier);
            }
        }
        for name in list.split(',').map(str::trim) {
            crate::deck::probe::validate_name(name, "--sens parameter")?;
            let mut key = deck.element_name(name)?.to_ascii_lowercase();
            if let Some((device, suffix)) = key.rsplit_once('.') {
                let owner = deck.element_name(device)?;
                key = format!("{owner}.{suffix}");
            }
            let identity = match key.rsplit_once('.') {
                Some((source, "dc")) => source.to_owned(),
                Some((mos, "vto")) => format!("{mos}.vth0"),
                _ => key.clone(),
            };
            if !seen.insert(identity) {
                return Err(format!("duplicate --sens parameter {name}").into());
            }
            // R and MOS derivatives already include their copies in the
            // solver. C, L and controlled sources have explicit card axes.
            let (nominal, scale) =
                if let Some(&(value, scale)) = deck.sensitivity_nominals.get(&key) {
                    (Some(value), scale)
                } else {
                    let (device, axis) = key.rsplit_once('.').unwrap_or((&key, ""));
                    let current = |source: &str| {
                        deck.current_multiplier(source)
                            .or_else(|| copies.get(source).copied())
                    };
                    let scale = match axis {
                        "dc" | "acmag" | "offset" => current(device),
                        "ron" | "roff" => copies.get(device).map(|m| m.recip()),
                        _ => current(&key),
                    };
                    (None, scale.unwrap_or(1.))
                };
            cards.push(Card {
                name,
                nominal,
                scale,
            });
            params.push(primitive(key));
        }
    }
    Ok((cards, params))
}

const COLUMNS: [&str; 7] = [
    "metric",
    "value",
    "rank",
    "parameter",
    "nominal",
    "sensitivity",
    "normalized",
];

fn band(deck: &LoadedDeck, flags: &Flags) -> Result<AcSweep> {
    let sweep = if lti::sweep_override(flags) {
        // CLI --points counts the entire band. The root finder takes a
        // density per decade and may further refine its search internally.
        let grid = lti::prepare_sweep(deck, "stb", flags)?;
        if flags.get("--scale").is_some_and(|s| s == "lin") || grid.len() < 2 {
            return Err("stb --sens requires a logarithmic frequency interval".into());
        }
        let (start, stop) = (grid[0], grid[grid.len() - 1]);
        let decades = crate::limits::log_span(start, stop, 1., std::f64::consts::LN_10);
        AcSweep {
            start,
            stop,
            scale: AcScale::Dec,
            points: ((grid.len() - 1) as f64 / decades).ceil() as usize,
        }
    } else {
        let sweep = deck
            .stb
            .as_ref()
            .ok_or("missing .stb sweep or --start")?
            .sweep;
        // Spectre keeps grid metadata even when the native sweep captures
        // the full range and density. Never discard supplemental frequencies.
        if deck.grids.get("stb").is_some_and(|grid| {
            !grid.range
                || !grid.explicit.is_empty()
                || !matches!(grid.spacing, crate::spectre::Spacing::Native)
                || sweep.scale == AcScale::Lin
        }) {
            return Err("stb --sens requires a regular DEC or OCT grid".into());
        }
        sweep
    };
    crate::limits::frequency(sweep)?;
    Ok(sweep)
}

pub(super) fn stb(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    if deck.stb.as_ref().is_some_and(|s| s.probe.contains(',')) {
        return Err("stb --sens requires a single .stb probe".into());
    }
    let spec = StbSweep {
        probe: lti::stb_probe(deck, flags)?.into(),
        sweep: band(deck, flags)?,
    };
    let mode = if flags.contains_key("--tian") {
        LoopGain::Tian
    } else {
        LoopGain::Middlebrook
    };
    let (cards, params) = parameters(deck, flags, AcMismatchParameter::Primitive)?;
    let circuit = deck.circuit()?;
    circuit.validate_stb_probe(&spec.probe)?;
    deck.resistances(&circuit)?.check_implicit_dc(&circuit)?;
    let report = circuit.stb_adjoint(&spec, mode, &params, workers, &Backend::Auto)?;
    table.columns(COLUMNS.map(String::from))?;
    type Derivative = fn(&MarginGradient) -> f64;
    let metrics: [(&str, f64, Derivative); 4] = [
        ("phase_margin_deg", report.phase_margin_deg, |g| {
            g.d_phase_margin_deg
        }),
        ("gain_margin_db", report.gain_margin_db, |g| {
            g.d_gain_margin_db
        }),
        ("unity_gain_hz", report.unity_gain.frequency_hz, |g| {
            g.d_unity_gain_hz
        }),
        (
            "phase_crossing_hz",
            report.phase_crossing.frequency_hz,
            |g| g.d_phase_crossing_hz,
        ),
    ];
    for (label, value, derivative) in metrics {
        let mut rows = Vec::with_capacity(cards.len());
        for (card, gradient) in cards.iter().zip(&report.gradients) {
            rows.push((
                card.name,
                card.gradient(gradient.nominal, derivative(gradient))?,
            ));
        }
        rows.sort_by(|a, b| b.1[2].abs().total_cmp(&a.1[2].abs()));
        for (i, (name, fields)) in rows.into_iter().enumerate() {
            table.screening_row(
                format_args!(r#""{label}",{value},{},"{name}""#, i + 1),
                fields.map(Some),
            );
        }
    }
    Ok(())
}

// EyeTape retains two biases and their factorizations per accepted step.
// Only preflight a streaming measurement when it could need the same
// tight-tolerance retry as --sens (including for finite differences).
fn check_eye_mesh(
    sim: &mut zams_solve::Simulator,
    end: f64,
    table: &mut Table,
    record: bool,
) -> Result<()> {
    let limit = 65_536.min(524_288 / sim.x.len());
    let too_large = || format!("eye exceeds the adjoint tape limit of {limit} steps");
    // Very tight Newton tolerances can make the algebraic interpolation
    // test alone consume millions of steps. Keep explicit TRTol binding.
    let trtol = (1e-6 / sim.config.rtol).min(1e-8 / sim.config.atol);
    let mut retry =
        (sim.config.trtol.is_none() && trtol.is_finite() && trtol > 1.).then_some(trtol);
    let exceeds = end / sim.config.max_step > (limit as f64).next_up();
    if !record && (retry.is_none() || exceeds) {
        return Ok(());
    }
    if exceeds {
        return Err(too_large().into());
    }
    let dc = sim.snapshot()?;
    loop {
        for _ in 0..limit {
            if sim.time >= end {
                break;
            }
            let (step, _) = sim.step(end).map_err(outcome::execution)?;
            sim.recycle_step(step);
        }
        let fits = sim.time >= end;
        sim.restore(&dc)?;
        if fits {
            return Ok(());
        }
        let trtol = retry.take().ok_or_else(too_large)?;
        sim.config.trtol = Some(trtol);
        writeln!(
            table.diagnostics,
            "warning: {} at default trtol, retrying with trtol={trtol}",
            too_large()
        )?;
        if table.json {
            table.summaries.push((
                "eye_lte_retry",
                format!(
                    r#"{{"point":{},"step_limit":{limit},"trtol":{trtol}}}"#,
                    table.run
                ),
            ));
        }
        if !record {
            return Ok(());
        }
    }
}

pub(super) fn eye(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let word = required(flags, "--bits")?;
    if !word.bytes().all(|b| matches!(b, b'0' | b'1')) {
        return Err("--bits requires a binary word".into());
    }
    let bits: Vec<_> = word.bytes().map(|b| b == b'1').collect();
    let ui_s = scalar(flags, "--ui")?;
    let t_sample_offset = flags
        .get("--sample-phase")
        .map_or(Ok(ui_s * 0.5), |s| crate::number("--sample-phase", s))?;
    if !(0. ..ui_s).contains(&t_sample_offset) {
        return Err("eye requires positive --ui and 0 <= --sample-phase < UI".into());
    }
    let (_, stop) = deck.tran.ok_or("eye requires .tran")?;
    let end = bits.len() as f64 * ui_s;
    if deck.tran_start != 0. || !end.is_finite() || end - stop > 4. * f64::EPSILON * stop {
        return Err("eye requires .tran from time zero through the full --bits word".into());
    }
    let inductor_ic = deck.elements().iter().any(|e| {
        e.kind == 'l'
            && e.args
                .iter()
                .skip(1)
                .any(|arg| arg.eq_ignore_ascii_case("ic"))
    });
    if deck.uic
        || deck.tran_uic
        || !deck.ic.is_empty()
        || !deck.capacitor_ic.is_empty()
        || inductor_ic
    {
        return Err("eye requires DC initialization without UIC or initial conditions".into());
    }
    if deck
        .options
        .get("method")
        .is_some_and(|m| !m.eq_ignore_ascii_case("trbdf2"))
    {
        return Err("eye requires TR-BDF2 integration".into());
    }
    let (name, reference) = crate::deck::voltage_terminals(required(flags, "--probe")?)?;
    // Land on the labeled strobes so parameter perturbations cannot move
    // the endpoint interpolation interval through a limiting sample.
    let mut builder = deck.builder()?;
    let strobes = (0..bits.len())
        .map(|i| (i as f64 * ui_s + t_sample_offset, 0.))
        .collect();
    builder.current(GROUND, GROUND, zams_solve::Source::Pwl(strobes));
    let circuit = deck.finish_circuit(builder)?;
    let node = deck.resolve(&Probe::Voltage(name.to_ascii_lowercase()), &circuit)?;
    if node == GROUND || reference.is_some() {
        return Err("eye requires a single non-ground voltage probe".into());
    }
    let spec = EyeSpec {
        node,
        bits: &bits,
        ui_s,
        t_sample_offset,
        v_th: scalar(flags, "--threshold")?,
        tie_tol_v: 0.,
        tie_tol_s: 0.,
    };
    let (cards, params) = parameters(deck, flags, TransientParameter::Primitive)?;
    // Keep the DC bias on the tape, including for RLC channels. Projecting
    // a forced inductor current would invalidate the MOS threshold pullback.
    let mut config = deck.transient_config()?;
    config.method = zams_solve::Method::TrBdf2;
    // TSTEP is the print interval. Seed the LTE controller from TMAX.
    config.max_step = deck.tran_max_step().unwrap_or(stop / 50.);
    config.initial_step = (0.01 * config.max_step).max(config.min_step);
    config.osdi_workers = workers;
    let mut sim = deck
        .resistances(&circuit)?
        .start(circuit, config, vec![])
        .map_err(outcome::execution)?;
    check_eye_mesh(&mut sim, end, table, !cards.is_empty())?;
    let labels = [
        "eye_height_v",
        "eye_width_s",
        "peak_to_peak_jitter_s",
        "dcd_s",
    ];
    if cards.is_empty() {
        // Bound forward work independently of the size of an adjoint tape.
        const MAX_STEPS: usize = 2_000_000;
        if end / sim.config.max_step > (MAX_STEPS as f64).next_up() {
            return Err("eye transient step budget exceeded".into());
        }
        return table.numeric(
            labels.map(String::from),
            &[spec
                .values(&mut sim, MAX_STEPS)
                .map_err(outcome::transient_error)?],
        );
    }
    let report =
        eye_adjoint(&mut sim, &spec, &params, workers).map_err(outcome::transient_error)?;
    let metrics = [
        &report.eye_height,
        &report.eye_width,
        &report.peak_to_peak_jitter,
        &report.dcd,
    ];
    table.columns(
        COLUMNS
            .into_iter()
            .chain(["positive_index", "negative_index"])
            .map(String::from),
    )?;
    for (label, metric) in labels.into_iter().zip(metrics) {
        let mut ranks = Vec::with_capacity(cards.len());
        for (index, card) in cards.iter().enumerate() {
            let mut score = 0_f64;
            for branch in metric.gradient.branches() {
                let p = branch.parameters[index];
                score = score.max(card.gradient(p.nominal, p.derivative)?[2].abs());
            }
            ranks.push((index, score));
        }
        ranks.sort_by(|a, b| b.1.total_cmp(&a.1));
        for (i, (index, _)) in ranks.into_iter().enumerate() {
            let card = &cards[index];
            for branch in metric.gradient.branches() {
                let pair = match branch.active {
                    Active::Height { one_ui, zero_ui } => [one_ui, zero_ui].map(|x| Some(x as f64)),
                    Active::Timing { latest, earliest } => {
                        [latest, earliest].map(|x| Some(x as f64))
                    }
                    Active::AllCrossings => [None; 2],
                };
                let p = branch.parameters[index];
                let [nominal, sensitivity, impact] = card.gradient(p.nominal, p.derivative)?;
                table.screening_row(
                    format_args!(r#""{label}",{},{},"{}""#, metric.value, i + 1, card.name),
                    [
                        Some(nominal),
                        Some(sensitivity),
                        Some(impact),
                        pair[0],
                        pair[1],
                    ],
                );
            }
        }
    }
    Ok(())
}
