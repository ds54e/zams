use super::*;
use zams_solve::{Method, Simulator};

// Independent time-domain oracle. Start every seed from the same settled
// deterministic SpiceTrap snapshot. Measure elapsed time between rising zero
// crossings, so deterministic integrator phase drift drops out of the variance.
#[test]
fn white_phase_diffusion_matches_512_spicetrap_seeds() -> Result<()> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/analysis/leeson_rlc.sp");
    let flags = BTreeMap::from([
        ("--netlist".into(), path.display().to_string()),
        ("--probe".into(), "v(tank)".into()),
        ("--frequency".into(), "10k".into()),
    ]);
    let mut report = Vec::new();
    run(&flags, &autonomous::Options::parse(&flags)?, &mut report)?;
    let report = String::from_utf8(report)?;
    let row: Vec<_> = report.lines().nth(1).unwrap().split(',').collect();
    let sigma: f64 = row[4].parse()?;
    let period = std::f64::consts::TAU * (50e-9_f64 * 200e-12).sqrt();
    let deck = load_analysis_deck(&path, &flags, true)?;
    let mut config = deck.transient_config()?;
    config.method = Method::SpiceTrap;
    config.adaptive = false;
    config.max_step = period / 48.;
    config.initial_step = config.max_step;
    let c = deck.circuit()?;
    let probe = c.node("tank").unwrap();
    let mut sim = Simulator::new(c, config, vec![], true)?;
    sim.advance(10. * period)?;
    let settled = sim.snapshot()?;
    const CYCLES: usize = 2;
    let stop = sim.time + (CYCLES + 2) as f64 * period;
    let mut spans = Vec::with_capacity(512);
    for seed in 0..512 {
        sim.restore(&settled)?;
        sim.config.white_noise_seed = Some(seed);
        let mut crossings = Vec::new();
        while crossings.len() <= CYCLES {
            let (step, _) = sim.step(stop)?;
            let (a, b) = (step.first[probe.0], step.last[probe.0]);
            if a < 0. && b >= 0. {
                crossings.push(step.time_at(-a / (b - a)));
            }
        }
        spans.push(crossings[CYCLES] - crossings[0]);
    }
    let mean = spans.iter().sum::<f64>() / spans.len() as f64;
    let variance = spans.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (spans.len() - 1) as f64;
    let predicted = CYCLES as f64 * sigma.powi(2);
    let error_db = 10. * (variance / predicted).log10();
    eprintln!("512 SpiceTrap seeds, {CYCLES}-period variance: measured {variance:e} s², predicted {predicted:e} s², error {error_db:.4} dB");
    assert!(error_db.abs() <= 1.);
    Ok(())
}

#[test]
fn totals_only_skips_attribution_setup() -> Result<()> {
    let (rows, coverage, others) = rank(0, 2., || panic!("loading device models"))?;
    assert!(rows.is_empty());
    assert_eq!((coverage, others), (0., 2.));
    Ok(())
}

#[test]
fn variance_consistency_uses_all_devices_and_solver_total() {
    for (total, accepted) in [
        (3., true),
        (3.002, true),
        (3.004, false),
        (2.996, false),
        (0., false),
    ] {
        let result = rank(1, total, || Ok(vec![("a".into(), 1.), ("b".into(), 2.)]));
        assert_eq!(result.is_ok(), accepted);
        if let Ok((rows, coverage, others)) = result {
            assert_eq!(rows, [("b".into(), 2.)]);
            assert_eq!((coverage, others), (2. / 3., 1.));
        }
    }
}

#[test]
fn tiny_gain_preserves_representable_variance() {
    let actual = interval_variance(2_f64.powi(600), -2_f64.powi(-600), 0.5);
    assert_eq!(actual, 2_f64.powi(-600));
    let tiny = f64::from_bits(1);
    assert_eq!(
        interval_variance(2_f64.powi(1000), tiny, tiny),
        2_f64.powi(-75)
    );
}
