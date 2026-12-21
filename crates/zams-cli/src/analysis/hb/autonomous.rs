//! Free-running HB, phase-referenced reconstruction and independent time-domain checks.
use super::{differential, parse_signal, prepare, Flags, LoadedDeck, Result};
use std::{f64::consts::TAU, io::Write};
use zams_api::AmsError;
use zams_solve::{
    floquet::{AutonomousOrbit, AutonomousShooting, Boundary, PeriodicOrbit, Shooting, WarmStart},
    AutoHb, Circuit, Complex64, Config, HarmonicBalance, Method, Node, Simulator, GROUND,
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

pub(super) fn solve(
    deck: &LoadedDeck,
    circuit: &Circuit,
    flags: &Flags,
    workers: usize,
    diagnostics: &mut impl Write,
) -> Result<(String, HarmonicBalance, Probe)> {
    let label = flags
        .get("--probe")
        .or(deck.rf.osc_probe.as_ref())
        .or_else(|| deck.rf.hb_readouts.get("hbnoise")?.probe.as_ref())
        .ok_or("missing --probe")?
        .to_ascii_lowercase();
    crate::rf::voltage_nodes(&label)?;
    let (fund, harmonics) = prepare(deck, flags)?;
    let probe = parse_signal(deck, &label)?.nodes(circuit)?;
    circuit.set_osdi_workers(workers);
    let options = AutoHb {
        probe,
        frequency_band_hz: (0.9 * fund, 1.1 * fund),
        harmonics,
        initial_amplitude: flags
            .get("--initial-amplitude")
            .map_or(Ok(0.02), |s| crate::expr::scalar(s))?,
    };
    let mut result = circuit.harmonic_balance_auto(options);
    // Changing the starting point shifts the doubling ladder and hence its
    // Newton brackets. This matters near very narrow crystal resonances.
    if !flags.contains_key("--initial-amplitude") {
        for step in 1..=16 {
            if !result.as_ref().is_err_and(is_autonomous_hb_retryable) {
                break;
            }
            result = circuit.harmonic_balance_auto(AutoHb {
                initial_amplitude: options.initial_amplitude * 2_f64.powf(-f64::from(step) / 8.),
                ..options
            });
        }
    }
    let hb = result?;
    deck.resistances(circuit)?.check_auto_hb(&hb)?;
    if flags.contains_key("--cross-check") {
        writeln!(
            diagnostics,
            "{}",
            cross_check(deck, circuit.clone(), &hb, probe)?
        )?;
    }
    Ok((label, hb, probe))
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

pub(crate) fn pss(deck: &LoadedDeck, mut flags: Flags) -> Result<()> {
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
    let swing = values.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        - values.iter().copied().fold(f64::INFINITY, f64::min);
    eprintln!(
        "period_s={period:.15e} f0_hz={:.15e} swing_pp={swing:.15e} amplitude={:.15e}",
        hb.frequency_hz,
        swing / 2.
    );
    crate::periodic::write_pss(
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
    let low = wave.iter().copied().fold(f64::INFINITY, f64::min);
    let high = wave.iter().copied().fold(f64::NEG_INFINITY, f64::max);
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
    let (orbit, tolerance) = shot.map_err(|e| format!("HB cross-check shooting: {e}"))?;
    deck.resistances(&circuit)?.check_orbit(orbit.samples())?;
    let (freq_error, fundamental_error, worst_db) =
        compare_spectrum(hb, &orbit, probe, amplitude(largest), tolerance)?;
    let (phase_mu, radius) = floquet(circuit, &orbit)?;
    Ok(format!("shooting_f0_hz={:.15e} relative_frequency_error={freq_error:e} relative_fundamental_error={fundamental_error:e} max_harmonic_error_db={worst_db:e} floquet_phase_re={:e} floquet_phase_im={:e} floquet_transverse_radius={radius:e}",orbit.period.recip(),phase_mu.re,phase_mu.im))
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

fn floquet(circuit: Circuit, orbit: &AutonomousOrbit) -> Result<(Complex64, f64)> {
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
        || radius >= 1. + 1e-6
        || !phase_mu.is_finite()
        || multipliers.iter().any(|z| !z.is_finite())
    {
        return Err(format!("autonomous Floquet check failed: phase multiplier {phase_mu:?}, transverse radius {radius:e}").into());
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
