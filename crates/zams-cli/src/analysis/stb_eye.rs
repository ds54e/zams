//! Ranked card derivatives on the same deck points as the other analyses.
use super::{lti, required, scalar, Backend, Flags, LoadedDeck, Probe, Result, Table};
use std::collections::BTreeSet;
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

// Keep the requested public spelling, even if a deck alias or MOS threshold
// suffix is translated to a different name internally.
fn parameters<'a, T>(
    deck: &LoadedDeck,
    flags: &'a Flags,
    primitive: impl Fn(String) -> T,
) -> Result<(Vec<&'a str>, Vec<T>)> {
    let mut seen = BTreeSet::new();
    let mut names = Vec::new();
    let mut params = Vec::new();
    if let Some(list) = flags.get("--sens") {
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
            names.push(name);
            params.push(primitive(key));
        }
    }
    Ok((names, params))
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
        if deck.grids.contains_key("stb") {
            return Err("stb --sens requires a regular DEC or OCT grid".into());
        }
        deck.stb
            .as_ref()
            .ok_or("missing .stb sweep or --start")?
            .sweep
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
    let (names, params) = parameters(deck, flags, AcMismatchParameter::Primitive)?;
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
        let mut rows = Vec::with_capacity(names.len());
        for (name, gradient) in names.iter().zip(&report.gradients) {
            let sensitivity = derivative(gradient);
            let normalized = gradient.nominal * sensitivity;
            if !normalized.is_finite() {
                return Err(format!("non-finite normalized {label} sensitivity for {name}").into());
            }
            rows.push((name, gradient.nominal, sensitivity, normalized));
        }
        rows.sort_by(|a, b| b.3.abs().total_cmp(&a.3.abs()));
        for (i, (name, nominal, sensitivity, normalized)) in rows.into_iter().enumerate() {
            table.screening_row(
                format_args!(r#""{label}",{value},{},"{name}""#, i + 1),
                [nominal, sensitivity, normalized].map(Some),
            );
        }
    }
    Ok(())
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
    let circuit = deck.circuit()?;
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
    let (names, params) = parameters(deck, flags, TransientParameter::Primitive)?;
    // Keep the DC bias on the tape, including for RLC channels. Projecting
    // a forced inductor current would invalidate the MOS threshold pullback.
    let mut config = deck.transient_config()?;
    config.method = zams_solve::Method::TrBdf2;
    config.adaptive = false;
    config.initial_step = config.max_step;
    config.osdi_workers = workers;
    let mut sim = deck.resistances(&circuit)?.start(circuit, config, vec![])?;
    let report = eye_adjoint(&mut sim, &spec, &params, workers)?;
    let metrics = [
        ("eye_height_v", &report.eye_height),
        ("eye_width_s", &report.eye_width),
        ("peak_to_peak_jitter_s", &report.peak_to_peak_jitter),
        ("dcd_s", &report.dcd),
    ];
    if names.is_empty() {
        return table.numeric(
            metrics.map(|(label, _)| label.to_string()),
            &[metrics.map(|(_, metric)| metric.value)],
        );
    }
    table.columns(
        COLUMNS
            .into_iter()
            .chain(["positive_index", "negative_index"])
            .map(String::from),
    )?;
    for (label, metric) in metrics {
        for (i, culprit) in metric.culprits.iter().enumerate() {
            let index = culprit.parameter_index;
            for branch in metric.gradient.branches() {
                let pair = match branch.active {
                    Active::Height { one_ui, zero_ui } => [one_ui, zero_ui].map(|x| Some(x as f64)),
                    Active::Timing { latest, earliest } => {
                        [latest, earliest].map(|x| Some(x as f64))
                    }
                    Active::AllCrossings => [None; 2],
                };
                let p = branch.parameters[index];
                let impact = p.nominal * p.derivative;
                table.screening_row(
                    format_args!(r#""{label}",{},{},"{}""#, metric.value, i + 1, names[index]),
                    [
                        Some(p.nominal),
                        Some(p.derivative),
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
