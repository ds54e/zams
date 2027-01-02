//! Free-running HB, phase-referenced reconstruction and independent time-domain checks.
use super::{differential, parse_signal, prepare, Flags, LoadedDeck, Result};
use std::{f64::consts::TAU, io::Write};
use zams_api::AmsError;
use zams_solve::{
    floquet::{AutonomousOrbit, AutonomousShooting, Boundary, PeriodicOrbit, Shooting, WarmStart},
    AutoHb, AutoHbDiagnostic, Circuit, Complex64, Config, HarmonicBalance, Method, Node, Simulator,
    GROUND,
};

type Probe = (Node, Node);
const SHOOT_ATOL: f64 = 1e-12;
const SHOOT_RTOL: f64 = 1e-7;

fn is_autonomous_hb_retryable(error: &AmsError) -> bool {
    matches!(error, AmsError::ProtocolViolation(s) if
        s.starts_with("autonomous HB Newton")
            || s.starts_with("amplitude ladder failed")
            || s == "periodic GMRES failed to converge")
}

#[derive(Clone, Copy)]
enum ModeSearch<'a> {
    FirstActive,
    Targeted,
    Startup(&'a HarmonicBalance, &'a AutonomousOrbit),
}

fn find_mode(
    circuit: &Circuit,
    options: AutoHb,
    fund: f64,
    search: ModeSearch<'_>,
) -> zams_solve::Result<HarmonicBalance> {
    let solve_target = |options| match search {
        ModeSearch::Startup(primary, shot) => {
            circuit.harmonic_balance_auto_from_shooting(options, fund, primary, shot)
        }
        _ => circuit.harmonic_balance_auto_mode(options, fund),
    };
    let first_active = matches!(search, ModeSearch::FirstActive);
    let result = if first_active {
        circuit.harmonic_balance_auto(options)
    } else {
        solve_target(options)
    };
    let Err(error) = result else { return result };
    let no_start = AutoHbDiagnostic::from_error(&error) == Some(AutoHbDiagnostic::NoStart);
    if matches!(search, ModeSearch::Targeted) && no_start && options.probe.1 == GROUND {
        // A passive single-ended port can still see an active differential
        // mode. The ordinary solver retries its peer and restores probe phase.
        return circuit.harmonic_balance_auto(options);
    }
    // WrongMode also denotes competing resonances. Never relax that guard.
    let outside = matches!(&error, AmsError::ProtocolViolation(s)
        if s.starts_with("active resonance outside requested band")
            || s.ends_with("oscillation frequency left the search band"));
    if !(outside || first_active && no_start) {
        return Err(error);
    }

    // The small-signal zero can be far from the saturated frequency. Use
    // the solver's wider diagnostic range for seeding, retaining its guard
    // against competing resonances and the requested band for acceptance.
    let (lo, hi) = options.frequency_band_hz;
    let wide = AutoHb {
        frequency_band_hz: (lo / 4., hi * 4.),
        ..options
    };
    let orbit = solve_target(wide)?;
    if !(lo..=hi).contains(&orbit.frequency_hz) {
        return Err(AmsError::ProtocolViolation(format!(
            "oscillation frequency {} Hz outside requested band [{lo}, {hi}] Hz [auto_hb reason=WrongMode]",
            orbit.frequency_hz
        )));
    }
    Ok(orbit)
}

pub(crate) fn solve(
    deck: &LoadedDeck,
    circuit: &Circuit,
    flags: &Flags,
    workers: usize,
    diagnostics: &mut impl Write,
) -> Result<(String, HarmonicBalance, Probe)> {
    solve_checked(deck, circuit, flags, workers, diagnostics, None)
}

pub(crate) fn solve_mc(
    deck: &LoadedDeck,
    circuit: &Circuit,
    flags: &Flags,
    reference: f64,
) -> Result<(HarmonicBalance, Probe, f64)> {
    let (label, options, mut orbit) = solve_orbit(deck, circuit, flags, 1)?;
    let resistances = deck.resistances(circuit)?;
    resistances.check_auto_hb(&orbit)?;
    let adj = match circuit.hb_auto_adjoint(&orbit) {
        Err(e)
            if deck.tran.is_some()
                && AutoHbDiagnostic::from_error(&e) == Some(AutoHbDiagnostic::Squegging) =>
        {
            let startup = crate::periodic::autonomous::Options::parse(&Flags::from([
                ("--probe".into(), label),
                ("--threads".into(), "1".into()),
            ]))?;
            let (shot, _) = startup.shoot_circuit(deck, circuit.clone(), false)?;
            orbit = find_mode(
                circuit,
                options,
                reference,
                ModeSearch::Startup(&orbit, &shot),
            )?;
            resistances.check_auto_hb(&orbit)?;
            circuit.hb_auto_adjoint(&orbit)?
        }
        other => other?,
    };
    adj.check_frequency()?;
    Ok((orbit, options.probe, adj.df_unc_hz))
}

pub(super) fn solve_checked(
    deck: &LoadedDeck,
    circuit: &Circuit,
    flags: &Flags,
    workers: usize,
    diagnostics: &mut impl Write,
    noise_tolerance: Option<f64>,
) -> Result<(String, HarmonicBalance, Probe)> {
    let (label, options, hb) = solve_orbit(deck, circuit, flags, workers)?;
    // A converged orbit can have a much wider conversion spectrum at a
    // quiet input. Verify the noise band before check can publish the PPV.
    if let Some(tolerance) = noise_tolerance {
        super::noise::check_conversion_energy(circuit, &hb, tolerance, "noise")?;
    }
    check(deck, circuit, flags, diagnostics, &hb, options.probe)?;
    Ok((label, hb, options.probe))
}

fn solve_orbit(
    deck: &LoadedDeck,
    circuit: &Circuit,
    flags: &Flags,
    workers: usize,
) -> Result<(String, AutoHb, HarmonicBalance)> {
    let (label, mut options, fund) =
        setup(deck, circuit, flags, workers).map_err(crate::outcome::input_source)?;
    let probe = options.probe;
    let hb = if flags.contains_key("--resonator") {
        resonator(deck, circuit, options, flags, workers, false)?.orbit
    } else {
        let search = if flags.contains_key("--trim")
            || flags.contains_key("--runs")
            || flags.contains_key("--band")
        {
            ModeSearch::Targeted
        } else {
            ModeSearch::FirstActive
        };
        let attempt = |options| find_mode(circuit, options, fund, search);
        let mut result = attempt(options);
        // Without a requested order the default is a starting grid. A
        // differential mode may need more harmonics on either terminal.
        // Publish the verified order, never project an excessive tail.
        if !flags.contains_key("--harmonics")
            && deck.rf.hb.is_none()
            && matches!(&result, Err(AmsError::ProtocolViolation(s))
                if s.starts_with("autonomous harmonic truncation"))
        {
            options.harmonics = 31;
            result = attempt(options);
        }
        // Changing the starting point shifts the doubling ladder and hence its
        // Newton brackets. This matters near very narrow crystal resonances.
        let mut eighths = 0;
        for _ in 0..16 {
            let Err(e) = &result else { break };
            if AutoHbDiagnostic::from_error(e) == Some(AutoHbDiagnostic::InitialAmplitude) {
                eighths += 8;
            } else if !flags.contains_key("--initial-amplitude") && is_autonomous_hb_retryable(e) {
                eighths += 1;
            } else {
                break;
            }
            result = attempt(AutoHb {
                initial_amplitude: options.initial_amplitude * 2_f64.powf(-f64::from(eighths) / 8.),
                ..options
            });
        }
        match result {
            Err(e)
                if probe.1 == GROUND
                    && options.harmonics < 31
                    && AutoHbDiagnostic::from_error(&e) == Some(AutoHbDiagnostic::NoStart) =>
            {
                // A failed differential retry can also surface as NoStart.
                // Check at maximum order before counting a non-starting die.
                // Never publish the higher-order waveform for a request at K.
                let witness = circuit.harmonic_balance_auto(AutoHb {
                    harmonics: 31,
                    ..options
                })?;
                return Err(format!(
                    "unresolved autonomous HB at K={}: a higher-order solve found an orbit at {} Hz, try a differential probe or more harmonics",
                    options.harmonics, witness.frequency_hz
                ).into());
            }
            other => other?,
        }
    };
    Ok((label, options, hb))
}

fn setup(
    deck: &LoadedDeck,
    circuit: &Circuit,
    flags: &Flags,
    workers: usize,
) -> Result<(String, AutoHb, f64)> {
    let label = flags
        .get("--probe")
        .or(deck.rf.osc_probe.as_ref())
        .or_else(|| deck.rf.hb_readouts.get("hbnoise")?.probe.as_ref())
        .ok_or("missing --probe")?
        .to_ascii_lowercase();
    crate::rf::voltage_nodes(&label)?;
    if flags.contains_key("--band") && flags.contains_key("--fund-band") {
        return Err("choose one of --band or --fund-band".into());
    }
    let search = if flags.contains_key("--band") {
        "--band"
    } else {
        "--fund-band"
    };
    let band = flags
        .get(search)
        .map(|value| -> Result<_> {
            let (a, b) = value
                .split_once(',')
                .ok_or_else(|| format!("{search} requires LO,HI"))?;
            let (lo, hi) = (super::scalar(a.trim())?, super::scalar(b.trim())?);
            if !(lo > 0. && lo < hi && hi.is_finite()) {
                return Err(format!("{search} requires finite 0 < LO < HI").into());
            }
            Ok((lo, hi))
        })
        .transpose()?;
    // Mode selection keeps the card's nominal frequency. A crystal search
    // uses the geometric center of the requested interval by default.
    let mut grid = flags.clone();
    if let Some((lo, hi)) = band {
        if search == "--fund-band" {
            grid.entry("--fund".into())
                .or_insert_with(|| (lo.sqrt() * hi.sqrt()).to_string());
        } else if deck.rf.hb.is_none() {
            grid.entry("--fund".into())
                .or_insert_with(|| (lo + 0.5 * (hi - lo)).to_string());
        }
    }
    let (fund, harmonics) = prepare(deck, &grid)?;
    if search == "--fund-band"
        && flags.contains_key("--fund")
        && band.is_some_and(|(lo, hi)| !(lo..=hi).contains(&fund))
    {
        return Err("explicit --fund must lie inside --fund-band LO,HI".into());
    }
    let probe = parse_signal(deck, &label)?.nodes(circuit)?;
    circuit.set_osdi_workers(workers);
    let options = AutoHb {
        probe,
        frequency_band_hz: band.unwrap_or((0.9 * fund, 1.1 * fund)),
        harmonics,
        initial_amplitude: flags
            .get("--initial-amplitude")
            .map_or(Ok(0.02), |s| crate::expr::scalar(s))?,
    };
    Ok((label, options, fund))
}

fn check(
    deck: &LoadedDeck,
    circuit: &Circuit,
    flags: &Flags,
    diagnostics: &mut impl Write,
    hb: &HarmonicBalance,
    probe: Probe,
) -> Result<()> {
    deck.resistances(circuit)?.check_auto_hb(hb)?;
    if flags.contains_key("--cross-check") {
        // The historical shooting tolerance is wider than the full
        // amplitude margin of a high-Q mode. Require the independent HB
        // certificate as well when cross-checking a named motional arm.
        if flags.contains_key("--resonator") {
            circuit.hb_auto_adjoint(hb)?;
        }
        let strict = flags.contains_key("--resonator") || flags.contains_key("--fund-band");
        writeln!(
            diagnostics,
            "{}",
            cross_check(deck, circuit.clone(), hb, probe, strict)?
        )?;
    } else if !flags.contains_key("--resonator") {
        // The HB adjoint checks transverse stability and is cached for
        // phase noise. Its additional residual and timing normalization
        // tests can be unresolved for a spectrum that passed the HB solve.
        if let Err(e) = circuit.hb_auto_adjoint(hb) {
            if !matches!(&e, AmsError::ProtocolViolation(s)
                if s.starts_with("unresolved autonomous HB orbit residual")
                    || s.starts_with("unresolved autonomous HB PPV normalization"))
            {
                return Err(e.into());
            }
            writeln!(
                diagnostics,
                "warning: autonomous HB stability unverified ({e})"
            )?;
        }
    }
    if let Some(path) = flags.get("--ppv-out") {
        let dest = zams_cli::publish::regular_output_path(std::path::Path::new(path))
            .map_err(crate::outcome::output)?;
        if !deck.coordinates.is_empty() || deck.inputs.contains(&dest) {
            return Err("--ppv-out requires one deck point and a distinct output".into());
        }
        if let Some(raw) = super::super::raw_output(deck, flags)? {
            if crate::output_path(raw.path)? == dest {
                return Err("duplicate RAW and PPV output".into());
            }
        }
        let adj = circuit.hb_auto_adjoint(hb)?;
        let mut bytes = Vec::new();
        writeln!(bytes, "theta_rad,row,ppv,omega0_ppv")?;
        let n = hb.pnoise_sample_count();
        for i in 0..n {
            let t = i as f64 / n as f64;
            let mut values: Vec<_> = adj.harmonics[0].iter().map(|v| v.re).collect();
            for (k, block) in adj.harmonics.iter().enumerate().skip(1) {
                let (s, c) = (TAU * k as f64 * t).sin_cos();
                for (v, z) in values.iter_mut().zip(block) {
                    *v += 2. * (c * z.re - s * z.im)
                }
            }
            for (row, v) in values.into_iter().enumerate() {
                let omega_v = TAU * hb.frequency_hz * v;
                if !omega_v.is_finite() {
                    return Err("non-finite PPV".into());
                }
                writeln!(bytes, "{},{row},{v},{omega_v}", TAU * t)?;
            }
        }
        zams_cli::publish::write_atomic_synced(&dest, &bytes).map_err(crate::outcome::output)?;
        crate::outcome::artifact(&dest, &dest, true).map_err(crate::outcome::output)?;
    }
    Ok(())
}

fn resonator(
    deck: &LoadedDeck,
    full: &Circuit,
    options: AutoHb,
    flags: &Flags,
    workers: usize,
    report: bool,
) -> Result<zams_solve::ResonatorPoint> {
    if flags.contains_key("--initial-amplitude") {
        return Err(
            "--resonator uses a thermal current seed, incompatible with --initial-amplitude".into(),
        );
    }
    let names: Vec<_> = flags["--resonator"]
        .split(',')
        .map(|s| deck.element_name(s.trim()))
        .collect::<Result<_>>()?;
    if names.len() != 3 {
        return Err("--resonator requires three element names Lm,Rm,Cm".into());
    }
    let mut pins = [[GROUND; 2]; 3];
    for ((pair, &name), kind) in pins.iter_mut().zip(&names).zip(['l', 'r', 'c']) {
        let e = deck
            .elements()
            .iter()
            .find(|e| e.name.eq_ignore_ascii_case(name) && e.kind == kind)
            .ok_or_else(|| format!("--resonator expected a {kind} element named {name}"))?;
        for (v, s) in pair.iter_mut().zip(&e.nodes) {
            *v = full
                .node(s)
                .ok_or_else(|| format!("unknown resonator terminal {s}"))?;
        }
    }
    let base = deck.without_elements(&names);
    let open = deck.finish_circuit(deck.builder_from(&base)?)?;
    open.set_osdi_workers(workers);
    Ok(full.harmonic_balance_resonator(&open, options, pins, report)?)
}

pub(super) fn report(
    deck: &LoadedDeck,
    flags: &Flags,
    workers: usize,
    table: &mut super::Table,
) -> Result<()> {
    let circuit = deck.circuit()?;
    let (_, options, _) = setup(deck, &circuit, flags, workers)?;
    let point = resonator(deck, &circuit, options, flags, workers, true)?;
    check(
        deck,
        &circuit,
        flags,
        &mut table.diagnostics,
        &point.orbit,
        options.probe,
    )?;
    let r = point.report.unwrap();
    writeln!(
        table.diagnostics,
        "thermal_seed_a={:.15e} impedance_residual_ohm={:.15e}",
        r.seed_a, r.defect_ohm
    )?;
    let f = point.orbit.frequency_hz;
    let a = r.arm_current_a;
    let esr = r.esr_ohm;
    let sf = -r.neg_r_start_ohm / esr;
    let power = 0.5 * a * a * esr * 1e6;
    let mode = if r.coupled { "coupled" } else { "quasistatic" };
    let mode = if table.json {
        crate::quoted(mode)
    } else {
        mode.to_owned()
    };
    table.columns(
        [
            "f0_hz",
            "detuning_ppm",
            "arm_current_a",
            "neg_r_start_ohm",
            "neg_r_ohm",
            "esr_ohm",
            "sf",
            "p_xtal_uw",
            "pull_ppm_per_pf",
            "t_start_s",
            "t_90_s",
            "envelope",
            "mu2_abs",
            "one_minus_mu2",
        ]
        .into_iter()
        .map(str::to_owned),
    )?;
    table.row(&format!(
        "{f},{},{a},{},{},{esr},{sf},{power},{},{},{},{mode},{},{}",
        r.detuning_ppm,
        r.neg_r_start_ohm,
        r.neg_r_ohm,
        r.pull_ppm_per_pf,
        r.t_start_s,
        r.t_90_s,
        r.mu2_abs,
        r.one_minus_mu2
    ));
    Ok(())
}

pub(super) fn pxf(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut super::Table,
    workers: usize,
) -> Result<()> {
    if ["--sideband", "--top-k", "--noise-truncation-tol"]
        .iter()
        .any(|k| flags.contains_key(*k))
    {
        return Err("autonomous PXF uses the carrier pair only".into());
    }
    let source = flags
        .get("--source")
        .or_else(|| deck.rf.hb_readouts.get("hbxf")?.source.as_ref())
        .map(|s| deck.element_name(s))
        .transpose()?;
    if !deck
        .independent_sources()
        .map(|(name, _, _)| name)
        .chain(deck.rf.ports.iter().map(|p| p.name.as_str()))
        .any(|name| source.is_none_or(|s| s.eq_ignore_ascii_case(name)))
    {
        return Err("unknown autonomous PXF source".into());
    }
    let circuit = deck.circuit()?;
    let (_, hb, probe) = solve(deck, &circuit, flags, workers, &mut table.diagnostics)?;
    table.columns(
        [
            "offset_hz",
            "f0_hz",
            "source",
            "input_unit",
            "am_real",
            "am_imag",
            "am_mag",
            "pm_real",
            "pm_imag",
            "pm_mag",
            "fm_pm_hz",
        ]
        .map(String::from),
    )?;
    let f0 = hb.frequency_hz;
    let offset = |fm: f64, table: &mut super::Table| -> Result<()> {
        let gains = circuit
            .hb_auto_modulation(&hb, fm, probe)
            .map_err(super::driven_error)?;
        for (s, am, pm) in gains {
            if source.is_some_and(|v| !super::source_matches(deck, &s, v)) {
                continue;
            }
            let (name, unit) = super::source_name(deck, &s);
            let name = super::quoted(name, table.json);
            if !am.abs().is_finite() || !(fm * pm.abs()).is_finite() {
                return Err(crate::outcome::execution("non-finite autonomous PXF"));
            }
            table.row(&format!(
                "{fm},{f0},{name},\"{unit}\",{},{},{},{},{},{},{}",
                am.re,
                am.im,
                am.abs(),
                pm.re,
                pm.im,
                pm.abs(),
                fm * pm.abs()
            ));
        }
        Ok(())
    };
    let mut failures = Vec::new();
    let mut code = None;
    for fm in super::frequencies(deck, flags, "--pxf", "hbxf")? {
        let start = table.rows.len();
        let count = table.row_count;
        if let Err(e) = offset(fm, table) {
            code.get_or_insert_with(|| crate::outcome::classify(e.as_ref()));
            // Commit a complete carrier pair for every requested source or
            // no rows at this offset. Continue with the remaining offsets.
            table.rows.truncate(start);
            table.row_count = count;
            failures.push(format!("offset {fm} Hz: {e}"));
        }
    }
    if let Some(code) = code {
        // Earlier sweep points may have rows even if every offset here failed.
        table.keep_partial_rows = true;
        return Err(code.error(failures.join("; ")));
    }
    Ok(())
}

fn series(bins: &[Complex64], phase: f64) -> f64 {
    bins.iter()
        .enumerate()
        .skip(1)
        .fold(bins[0].re, |sum, (h, z)| {
            let (s, c) = (TAU * h as f64 * phase).sin_cos();
            sum + 2. * (c * z.re - s * z.im)
        })
}

pub(crate) fn amplitude(hb: &HarmonicBalance, probe: Probe) -> f64 {
    let bins = coefficients(hb, probe);
    let n = (16 * hb.fft_size).max(256);
    0.5 * crate::probe_core::peak_to_peak((0..n).map(|i| series(&bins, i as f64 / n as f64)))
}

fn coefficients(hb: &HarmonicBalance, (p, n): Probe) -> Vec<Complex64> {
    hb.harmonics
        .iter()
        .map(|block| differential(block, p, n))
        .collect()
}

pub(crate) fn period_estimate(flags: &mut Flags) -> Result<()> {
    if let Some(value) = flags.get("--period") {
        let period = crate::expr::scalar(value)?;
        if !period.is_finite() || period <= 0. || flags.contains_key("--fund") {
            return Err("use one positive --period or --fund frequency estimate".into());
        }
        flags.insert("--fund".into(), period.recip().to_string());
    }
    Ok(())
}

pub(crate) fn pss(deck: &LoadedDeck, mut flags: Flags, out: impl std::io::Write) -> Result<()> {
    period_estimate(&mut flags)?;
    let workers = crate::analysis::threads(&flags)?;
    let (label, hb, probe) = solve(
        deck,
        &deck.circuit()?,
        &flags,
        workers,
        &mut std::io::stderr().lock(),
    )?;
    let bins = coefficients(&hb, probe);
    let period = hb.frequency_hz.recip();
    let n = (16 * hb.fft_size).max(256);
    let values: Vec<_> = (0..n).map(|i| series(&bins, i as f64 / n as f64)).collect();
    let swing = crate::probe_core::peak_to_peak(values.iter().copied());
    let _ = writeln!(
        std::io::stderr(),
        "period_s={period:.15e} f0_hz={:.15e} swing_pp={swing:.15e} amplitude={:.15e}",
        hb.frequency_hz,
        swing / 2.
    );
    crate::periodic::write_pss(
        out,
        &flags,
        label,
        values
            .iter()
            .chain(&values[..1])
            .enumerate()
            .map(|(i, &x)| (period * (i as f64 / n as f64), x)),
    )
}

fn shoot(
    circuit: &Circuit,
    hb: &HarmonicBalance,
    section: Node,
    count: usize,
) -> Result<(AutonomousOrbit, Shooting)> {
    let section_bins = coefficients(hb, (section, GROUND));
    let wave: Vec<_> = (0..count)
        .map(|i| series(&section_bins, i as f64 / count as f64))
        .collect();
    let low = crate::probe_core::minimum(wave.iter().copied());
    let high = crate::probe_core::maximum(wave.iter().copied());
    // An off-center section avoids scaling every in-phase voltage at a zero crossing.
    let mid = low + 0.75 * (high - low);
    let i = (0..count)
        .find(|&i| wave[i] <= mid && wave[(i + 1) % count] > mid)
        .ok_or("unresolved HB shooting section")?;
    let phase = (i as f64 + (mid - wave[i]) / (wave[(i + 1) % count] - wave[i])) / count as f64;
    let period = hb.frequency_hz.recip();
    let config = Config {
        method: Method::TrBdf2,
        adaptive: false,
        initial_step: period / count as f64,
        max_step: period / count as f64,
        ..Config::default()
    };
    let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
    sim.x = (0..hb.harmonics[0].len())
        .map(|j| series(&coefficients(hb, (Node(j), GROUND)), phase))
        .collect();
    let mut options = AutonomousShooting {
        shooting: Shooting {
            period,
            max_newton: 12,
            atol: SHOOT_ATOL,
            rtol: SHOOT_RTOL,
        },
        probe: section,
        v_cross: sim.x[section.0],
        min_swing: (high - low) / 4.,
        intervals: count / 2,
        mesh_rtol: 1e-3,
    };
    let mut shot = AutonomousOrbit::shoot(&sim, options);
    // I - Phi becomes ill-conditioned for a slow amplitude mode. On the
    // refined mesh, preserve the row equilibration and use the tightest
    // converged correction tolerance. Replay and spectral limits still apply.
    for factor in [4., 16., 64.] {
        if count <= 1024
            || !matches!(&shot, Err(AmsError::ProtocolViolation(s))
            if s.starts_with("autonomous shooting did not close"))
        {
            break;
        }
        options.shooting.atol = SHOOT_ATOL * factor;
        options.shooting.rtol = SHOOT_RTOL * factor;
        shot = AutonomousOrbit::shoot(&sim, options);
    }
    let orbit = shot?;
    Ok((orbit, options.shooting))
}

fn cross_check(
    deck: &LoadedDeck,
    circuit: Circuit,
    hb: &HarmonicBalance,
    probe: Probe,
    strict: bool,
) -> Result<String> {
    // The shooting section constrains one voltage. The spectral comparison
    // always uses the requested differential voltage.
    let (p, n) = probe;
    let amplitude = |node: Node| hb.harmonics[1][node.0].abs();
    let section = if n != GROUND && amplitude(n) > amplitude(p) {
        n
    } else {
        p
    };
    let largest = deck
        .elements()
        .iter()
        .flat_map(|e| &e.nodes)
        .filter_map(|name| circuit.probe_node(name))
        .filter(|&node| node != GROUND)
        .chain([section])
        .max_by(|&a, &b| amplitude(a).total_cmp(&amplitude(b)))
        .unwrap();
    let mut shot = shoot(&circuit, hb, section, 1024);
    if shot.is_err() {
        // Weakly damped modes amplify integration error in the Newton
        // correction. Refine the mesh and use a well-resolved phase section.
        for anchor in [largest, section] {
            let recoverable = shot
                .as_ref()
                .err()
                .and_then(|e| e.downcast_ref::<zams_api::AmsError>());
            if !matches!(recoverable, Some(zams_api::AmsError::ProtocolViolation(s))
                if s == "periodic GMRES failed to converge" || s.starts_with("autonomous N/2N")
                || s.starts_with("autonomous shooting did not close") || s == "autonomous Newton line search failed")
            {
                break;
            }
            shot = shoot(&circuit, hb, anchor, 4096);
            if largest == section {
                break;
            }
        }
    }
    let (mut orbit, mut tolerance) = shot.map_err(|e| format!("HB cross-check shooting: {e}"))?;
    // Recompute both meshes and the return map when the estimated
    // linewidth demands finer time resolution than the initial shot.
    let (phase_mu, radius, q_eff, limit, richardson, relative, mesh) = loop {
        deck.resistances(&circuit)?.check_orbit(orbit.samples())?;
        let (phase_mu, radius) = floquet(circuit.clone(), &orbit, strict)?;
        let fine = orbit.period.recip();
        let correction = (fine - orbit.coarse_period.recip()) / 3.;
        let richardson = fine + correction;
        let relative = (hb.frequency_hz / richardson - 1.).abs();
        let mesh = correction.abs() / hb.frequency_hz;
        let q_eff = std::f64::consts::PI / -radius.ln();
        let limit = 1e-3_f64.min(0.1 / q_eff);
        if relative <= limit && mesh <= limit {
            break (phase_mu, radius, q_eff, limit, richardson, relative, mesh);
        }
        let count = orbit.samples().count() - 1;
        if mesh <= limit || count >= 32768 || radius >= 1. {
            return Err(format!("unresolved HB/shooting frequency: Richardson error {relative:e}, mesh error {mesh:e}, limit {limit:e}").into());
        }
        (orbit, tolerance) = shoot(&circuit, hb, largest, (4 * count).min(32768))?;
    };
    let (freq_error, fundamental_error, worst_db) =
        compare_spectrum(hb, &orbit, probe, amplitude(largest), tolerance)?;
    Ok(format!("shooting_f0_hz={:.15e} relative_frequency_error={freq_error:e} relative_fundamental_error={fundamental_error:e} max_harmonic_error_db={worst_db:e} floquet_phase_re={:e} floquet_phase_im={:e} floquet_transverse_radius={radius:e} richardson_f0_hz={richardson:e} richardson_relative_error={relative:e} mesh_relative_error={mesh:e} q_eff={q_eff:e} frequency_limit={limit:e}",orbit.period.recip(),phase_mu.re,phase_mu.im))
}

fn compare_spectrum(
    hb: &HarmonicBalance,
    orbit: &AutonomousOrbit,
    (p, n): Probe,
    voltage_scale: f64,
    tolerance: Shooting,
) -> Result<(f64, f64, f64)> {
    let count = orbit.samples().count() - 1;
    let freq_error = (hb.frequency_hz * orbit.period - 1.).abs();
    if freq_error > 1e-3 {
        return Err(
            format!("HB/shooting relative frequency error {freq_error:e} exceeds 0.1%").into(),
        );
    }
    let mut samples: Vec<_> = orbit
        .samples()
        .take(count)
        .map(|(_, x)| Complex64::new(x[p.0] - x.get(n.0).copied().unwrap_or(0.), 0.))
        .collect();
    crate::four::fft(&mut samples);
    let bins = coefficients(hb, (p, n));
    let reference = samples[1].abs() / count as f64;
    let fundamental_error = (bins[1].abs() / reference - 1.).abs();
    if !fundamental_error.is_finite() || fundamental_error > 0.01 {
        return Err(format!(
            "HB/shooting relative fundamental error {fundamental_error:e} exceeds 1%"
        )
        .into());
    }
    let hb_floor = 2e-13 * voltage_scale + 64. * f64::EPSILON * bins[0].abs();
    let shooting_floor = tolerance.atol + tolerance.rtol * (bins[0].abs() + reference);
    let mut worst_db = 0.0_f64;
    for (h, z) in bins.iter().enumerate().skip(2) {
        let other = samples[h].abs() / count as f64;
        worst_db = worst_db.max(harmonic_error_db(
            h,
            z.abs(),
            other,
            hb_floor,
            shooting_floor,
        )?);
    }
    Ok((freq_error, fundamental_error, worst_db))
}

fn harmonic_error_db(
    h: usize,
    hb: f64,
    shooting: f64,
    hb_floor: f64,
    shooting_floor: f64,
) -> Result<f64> {
    // Shooting cannot verify an HB coefficient buried below its truncation floor.
    if hb <= hb_floor.max(shooting_floor) && shooting <= shooting_floor {
        return Ok(0.);
    }
    let db = (20. * (hb / shooting).log10()).abs();
    if !db.is_finite() || db > 0.5 {
        return Err(format!(
            "HB/shooting harmonic {h} differs by {db:.4} dB (limit 0.5 dB): HB {hb:e}, shooting {shooting:e}"
        )
        .into());
    }
    Ok(db)
}

fn floquet(circuit: Circuit, orbit: &AutonomousOrbit, strict: bool) -> Result<(Complex64, f64)> {
    let count = orbit.samples().count() - 1;
    // Record the return map on the converged shooting orbit, at its refined
    // period and step. Exactly one multiplier represents free phase.
    // Start a fresh step controller at the refined spacing. A stale first
    // step can leave a tiny final interval, ill-conditioning the DAE tangent.
    let h = orbit.period / count as f64;
    let config = Config {
        method: Method::TrBdf2,
        adaptive: false,
        initial_step: h,
        // Replay the uniform mesh over up to two periods, including
        // roundoff in the last interval at each period boundary.
        max_step: h + 1024. * f64::EPSILON * (2. * orbit.period),
        ..Config::default()
    };
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    sim.x = orbit.samples().next().unwrap().1.into();
    let replay = PeriodicOrbit::settle(
        &mut sim,
        WarmStart {
            period: orbit.period,
            max_periods: 2,
            atol: 1e-8,
            rtol: 1e-6,
        },
    )?;
    let map = replay.monodromy(Boundary::Periodic)?;
    let mut multipliers = map.top_multipliers(map.dimension())?;
    let distance = |z: Complex64| (z - Complex64::new(1., 0.)).abs();
    let neutral = multipliers
        .iter()
        .enumerate()
        .min_by(|a, b| distance(*a.1).total_cmp(&distance(*b.1)))
        .ok_or("empty Floquet spectrum")?
        .0;
    let phase_mu = multipliers.remove(neutral);
    let radius = multipliers.iter().map(|z| z.abs()).fold(0., f64::max);
    if distance(phase_mu) > 1e-3
        || radius >= if strict { 1. } else { 1. + 1e-6 }
        || !phase_mu.is_finite()
        || multipliers.iter().any(|z| !z.is_finite())
    {
        let check = if strict {
            "autonomous transverse Floquet"
        } else {
            "autonomous Floquet"
        };
        return Err(format!(
            "{check} check failed: phase multiplier {phase_mu:?}, transverse radius {radius:e}"
        )
        .into());
    }
    Ok((phase_mu, radius))
}

#[test]
fn autonomous_hb_retries_only_selected_solver_failures() {
    for message in [
        "autonomous HB Newton failed",
        "amplitude ladder failed near 0.1 V",
        "periodic GMRES failed to converge",
    ] {
        assert!(is_autonomous_hb_retryable(&AmsError::ProtocolViolation(
            message.into()
        )));
    }
    assert!(!is_autonomous_hb_retryable(&AmsError::ProtocolViolation(
        "periodic GMRES failed to converge: unrelated context".into()
    )));
    assert!(!is_autonomous_hb_retryable(&AmsError::InvalidTime(
        "autonomous HB Newton failed"
    )));
}

#[test]
fn rejects_mismatch_when_either_harmonic_exceeds_shooting_floor() {
    let floor = SHOOT_RTOL;
    for (hb, shooting) in [(2. * floor, floor), (floor, 2. * floor)] {
        let err = harmonic_error_db(15, hb, shooting, 2e-13, floor).unwrap_err();
        assert!(err.to_string().contains("harmonic 15 differs"), "{err}");
    }
}
