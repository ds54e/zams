//! Free-running oscillator shooting and its phase-pinned frequency adjoint.
use crate::{
    deck::{self, LoadedDeck, Probe},
    expr::scalar,
    outcome, parse_flags_with_inputs, periodic, quoted, Exit, Result,
};
use std::{collections::BTreeSet, io::Write, path::Path};
use zams_solve::{
    floquet::{AutonomousOrbit, PhaseDiffusion},
    ppv_adjoint::PpvAdjoint,
    Circuit, Method, Simulator,
};

const HELP: &str = "Usage: zams osc --netlist FILE --probe 'v(out)' [--period GUESS] [--start SEC]
       zams osc FILE --probe 'v(out)' --sens [NAME,...] [--frequency DF[,DF...]] [--json]
Without --sens, run pss --autonomous and print one period of the waveform.
Use a .tran startup. A startup pulse must finish before shooting. With --sens,
.tran UIC may seed the oscillation from initial conditions. Both meshes must
close on a nonzero rising-crossing orbit.
  --sens             Rank R, L, C, DC sources and MOS1 W/L by |(p/f0) df0/dp|.
  --sens NAME,...    Select flattened names, e.g. C1,L1,Rloss,Vdd,Mn.w,Mn.l,Mn.kp.
                     Derivatives use native units and a fixed phase section.
  --frequency DF,... Add nominal white SSB phase noise in dBc/Hz at offsets in Hz.
  --intervals N      With --sens, fix the two grids at N and 2N phase intervals.
                     By default N starts at 128 and doubles up to 8192 for
                     Newton failures, mesh disagreement or unresolved modes.
  --max-newton N     Limit shooting corrections per mesh (default 12).
  --threads N        Workers for independent parameter derivatives (1..256).
  --json             Print the analysis as zams.result/3.
With --sens, report frequency and period gradients and Floquet and PPV residuals.
White-only models also report nominal timing diffusion and one-period RMS jitter.
--frequency requires white-only models.";

pub(super) fn run(mut args: Vec<String>) -> Result<()> {
    if args == ["--help"] {
        writeln!(outcome::stdout(), "{HELP}")?;
        return Ok(());
    }
    let Some(i) = args.iter().position(|a| a == "--sens") else {
        args.push("--autonomous".into());
        return periodic::run("pss", args);
    };
    // Only osc accepts a bare --sens. Keep the operand mandatory in other modes.
    args.remove(i);
    let list = args
        .get(i)
        .is_some_and(|s| !s.starts_with('-') && !crate::deck_name(s))
        .then(|| args.remove(i));
    let Some(mut flags) = parse_flags_with_inputs(
        args,
        &[
            "--netlist",
            "--probe",
            "--period",
            "--start",
            "--max-newton",
            "--method",
            "--threads",
            "--frequency",
            "--intervals",
            "--format",
        ],
        |_, _| false,
        |_| Ok("--netlist"),
    )?
    else {
        return Ok(());
    };
    let json = match flags.get("--format").map(String::as_str) {
        Some("json") => true,
        None | Some("text") if !outcome::json() => false,
        _ => {
            return Err(
                "osc --sens expects --format text or json, with json required for --json".into(),
            )
        }
    };
    let offsets = flags.get("--frequency").map_or(Ok(Vec::new()), |s| {
        s.split(',')
            .map(|value| {
                let df = scalar(value.trim())?;
                if !df.is_finite() || df < 0. {
                    return Err("phase noise offsets must be nonnegative and finite".into());
                }
                Ok(df)
            })
            .collect::<Result<Vec<_>>>()
    })?;
    let workers = periodic::shooting_workers(&flags)?;
    // The orbit solve is serial. Parallelize only the parameter contractions
    // of the shared adjoint, so solver provenance is independent of the budget.
    flags.remove("--threads");
    if outcome::json() {
        outcome::report().threads = Some(1);
    }
    let mut options = periodic::autonomous::Options::parse(&flags)?;
    let intervals = flags
        .get("--intervals")
        .map_or(Ok(128), |n| crate::integer(n))?;
    if intervals < 2 {
        return Err("--intervals must be at least 2".into());
    }
    options.intervals = Some(intervals);
    if !flags.contains_key("--intervals") {
        options.refine_to = 8192;
    }
    if !matches!(options.probe, Probe::Voltage(_)) {
        return Err("osc --sens requires a voltage probe".into());
    }
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    outcome::phase(Exit::Input);
    let mut deck = deck::load_transient_deck(path, &flags)?;
    // The front end resolves .tran startup separately from the solver deck.
    // Use that same choice for both the seed transient and the PPV replay.
    deck.base.tran_uic = deck.uic;
    let circuit = deck.circuit()?;
    let names = parameters(&deck, &circuit, list.as_deref())?;
    let axes: Vec<_> = names.iter().map(String::as_str).collect();
    let (orbit, mut result, mesh_error) = differentiate(
        &deck,
        circuit.clone(),
        options,
        workers,
        &axes,
        !offsets.is_empty(),
    )?;
    let mut table = crate::analysis::Table::default();
    // MOS1 has a native PPV noise projection but is unsupported by the
    // periodic device-noise sampler used for the bias correction.
    let response = if !result.has_diffusion {
        table.phase_warning = Some("White timing diffusion and jitter omitted because the model noise declarations are not white-only.".into());
        None
    } else if circuit.transient_mos1_names().next().is_some() {
        table.phase_warning = Some("MOS1 phase noise and jitter use zero-offset diffusion. Bias filtering is unavailable and may change both results.".into());
        None
    } else {
        let response = circuit.shooting_phase_response(&orbit)?;
        table.warn_phase_band(result.f0_hz, orbit.transverse_radius()?, &offsets, None);
        if let Some(r) = &response {
            result.sigma_c = r.period_variance(false)?.0.sqrt();
        }
        response
    };
    table.emit_phase_warning()?;
    let diffusion = PhaseDiffusion {
        c: result.c,
        f0_hz: result.f0_hz * orbit.probe_harmonic as f64,
    };
    let noise = offsets
        .into_iter()
        .map(|df| match &response {
            Some(r) => r
                .white_noise_at(diffusion, df, false)
                .map(|(level, _)| (df, level)),
            None => diffusion.l_dbc_per_hz(df).map(|level| (df, level)),
        })
        .collect::<zams_solve::Result<Vec<_>>>()?;
    outcome::phase(Exit::Output);
    report(json, &orbit, &result, mesh_error, &names, &noise)
}

fn differentiate(
    deck: &LoadedDeck,
    circuit: Circuit,
    options: periodic::autonomous::Options,
    workers: usize,
    axes: &[&str],
    require_diffusion: bool,
) -> Result<(AutonomousOrbit, PpvAdjoint, f64)> {
    let mut config = deck.transient_config()?;
    config.method = Method::TrBdf2;
    config.adaptive = false;
    config.initial_step = config.max_step;
    outcome::phase(Exit::Exec);
    crate::soa::check_assertions(deck, crate::soa::Scope::Point(0))?;
    let stop = deck.tran.ok_or("missing .tran")?.1;
    let (mut orbit, probe) = options.shoot(deck)?;
    let swing = periodic::autonomous::swing(&orbit, probe);
    let checks = deck.resistances(&circuit)?;
    let mut sim = Simulator::new(circuit, config, vec![], false)?;
    loop {
        let intervals = orbit.samples().count() / 2;
        // Rebind the memoryless replay at the verified seam after startup.
        // The adjoint verifies closure on both meshes and each fine endpoint.
        let (time, state) = orbit.samples().next().ok_or("empty oscillator orbit")?;
        sim.circuit.settle_startup_pulses(time, stop);
        sim.time = time;
        sim.x = state.into();
        let cross = state[probe.0];
        let cfg = options.section(intervals, orbit.period, probe, cross, swing * 0.5);
        sim.config.osdi_workers = workers;
        match PpvAdjoint::sensitivities_checked(&sim, cfg, &orbit, axes, require_diffusion) {
            Ok((result, error)) => return Ok((orbit, result, error)),
            Err(zams_api::AmsError::FloquetUnresolved(_)) if intervals < options.refine_to => (),
            Err(zams_api::AmsError::FloquetUnresolved(message)) => {
                return Err(zams_api::AmsError::FloquetUnresolved(format!(
                    "{message}, try a finer mesh with --intervals"
                ))
                .into());
            }
            Err(e) => return Err(e.into()),
        }
        // The waveform can converge before the neutral mode, sensitivity
        // or diffusion. Reuse the closed orbit without repeating startup.
        sim.config.osdi_workers = 1;
        orbit = options.shoot_mesh(
            &sim,
            options.section(2 * intervals, orbit.period, probe, cross, swing * 0.5),
            orbit.crossings,
            false,
        )?;
        checks.check_orbit(orbit.samples())?;
    }
}

fn parameters(deck: &LoadedDeck, circuit: &Circuit, list: Option<&str>) -> Result<Vec<String>> {
    let names = if let Some(list) = list {
        let mut seen = BTreeSet::new();
        let mut names = Vec::new();
        for name in list.split(',').map(str::trim) {
            if name.is_empty() || !seen.insert(name.to_ascii_lowercase()) {
                return Err(Exit::Usage.error("expected distinct, nonempty --sens names"));
            }
            names.push(name.to_owned());
        }
        names
    } else {
        let mut names: Vec<_> = deck
            .elements()
            .iter()
            .filter(|e| {
                matches!(e.kind, 'r' | 'l' | 'c')
                    || matches!(e.kind, 'i' | 'v') && deck::dc_source_value(&e.args).is_some()
            })
            .map(|e| e.name.clone())
            .collect();
        for mos in circuit.transient_mos1_names() {
            names.extend([format!("{mos}.w"), format!("{mos}.l")]);
        }
        names
    };
    if names.is_empty() {
        return Err("no oscillator parameters for --sens".into());
    }
    Ok(names)
}

fn report(
    json: bool,
    orbit: &AutonomousOrbit,
    result: &PpvAdjoint,
    mesh_error: f64,
    names: &[String],
    noise: &[(f64, f64)],
) -> Result<()> {
    let mut out = outcome::stdout();
    let PpvAdjoint {
        period,
        f0_hz,
        c,
        sigma_c,
        phase_multiplier,
        floquet_residual,
        normalization_error,
        ..
    } = *result;
    let samples = result.ppv.len();
    let crossings = orbit.crossings;
    let probe_hz = f0_hz * orbit.probe_harmonic as f64;
    let closure = orbit.closure_error;
    let iterations = orbit.newton_iterations;
    let noise_field = |v: f64| {
        if result.has_diffusion {
            format!("{v:e}")
        } else if json {
            "null".into()
        } else {
            "unavailable".into()
        }
    };
    let c = noise_field(c);
    let sigma_c = noise_field(sigma_c);
    if json {
        write!(
            out,
            r#"{{"f0_hz":{f0_hz:e},"period_s":{period:e},"crossings":{crossings},"probe_hz":{probe_hz:e},"diffusion_s":{c},"sigma_dT_s":{sigma_c},"certificate":{{"converged":true,"ppv_samples":{samples},"newton_iterations":{iterations},"scaled_closure":{closure:e},"mesh_relative_error":{mesh_error:e},"phase_multiplier":{phase_multiplier:e},"floquet_residual":{floquet_residual:e},"normalization_error":{normalization_error:e}}},"phase_noise":["#
        )?;
        for (i, &(df, level)) in noise.iter().enumerate() {
            let sep = if i == 0 { "" } else { "," };
            write!(
                out,
                r#"{sep}{{"offset_hz":{df:e},"l_dbc_per_hz":{}}}"#,
                crate::json_number(Some(level))
            )?;
        }
        write!(out, r#"],"sensitivities":["#)?;
    } else {
        writeln!(
            out,
            "f0_hz={f0_hz:e} period_s={period:e} diffusion_s={c} sigma_dT_s={sigma_c} crossings={crossings} probe_hz={probe_hz:e}"
        )?;
        writeln!(out, "PPV converged  samples={samples} newton_iterations={iterations} scaled_closure={closure:e} mesh_relative_error={mesh_error:e}")?;
        writeln!(out, "phase_multiplier={phase_multiplier:e} floquet_residual={floquet_residual:e} normalization_error={normalization_error:e}")?;
        for (df, level) in noise {
            writeln!(out, "offset_hz={df:e} l_dbc_per_hz={level:e}")?;
        }
        writeln!(
            out,
            "rank  parameter          nominal          df0_dp           normalized       dt_dp"
        )?;
    }
    for (index, &i) in result.ranking.iter().enumerate() {
        let rank = index + 1;
        let name = &names[i];
        let g = result.gradients[i];
        let (p, df, dt) = (g.nominal, g.df_dp, g.dt_dp);
        let normalized = p * (df / f0_hz);
        if json {
            let sep = if index == 0 { "" } else { "," };
            write!(
                out,
                r#"{sep}{{"rank":{rank},"parameter":{},"nominal":{p:e},"df0_dp":{df:e},"normalized":{normalized:e},"dt_dp":{dt:e}}}"#,
                quoted(name)
            )?;
        } else {
            writeln!(
                out,
                "{rank:>4}  {name:<17}  {p:<15.7e}  {df:<15.7e}  {normalized:<15.7e}  {dt:.7e}"
            )?;
        }
    }
    if json {
        writeln!(out, "]}}")?;
    }
    Ok(())
}
