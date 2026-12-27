use super::*;
use crate::deck::{DeckPlan, LoadedDeck, Probe};
use zams_solve::{linear::Backend, Circuit, Config, Simulator, GROUND};

const LADDER: &str = "Itest 0 out 0 AC 1
R1 out tap 400
R2 tap 0 600
Ctap tap 0 0.1f
Cload out 0 1p";
const NOISE: &str = ".trannoise fmax=5G seed=5461";
const OPT_IN: &str = ".options trannoise_ticer=1";
const FMAX: f64 = 5e9;
const KT_C: f64 = 1.380649e-23 * 300.15 / 1e-12;

fn point(
    body: &str,
    workers: usize,
    rc_fmax: Option<f64>,
    cli_noise: bool,
) -> Result<(LoadedDeck, OptimizationStats)> {
    point_with_inputs(body, workers, rc_fmax, cli_noise.then_some(FMAX), None)
}

fn point_with_inputs(
    body: &str,
    workers: usize,
    rc_fmax: Option<f64>,
    cli_fmax: Option<f64>,
    extraction: Option<Arc<crate::rc::Network>>,
) -> Result<(LoadedDeck, OptimizationStats)> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("noise.sp");
    std::fs::write(
        &path,
        format!("thermal ladder\n{body}\n.options method=trbdf2\n.tran 100p 12n\n.end\n"),
    )?;
    let cards = Cards::load_for_analysis(&path, false, Some("tran"), false, None)?;
    let mut flags = BTreeMap::new();
    if let Some(hz) = rc_fmax {
        flags.insert("--rc-fmax".into(), hz.to_string());
    }
    if let Some(hz) = cli_fmax {
        flags.insert("--noise-fmax".into(), hz.to_string());
    }
    let mut plan = DeckPlan::new(&cards, &flags, extraction.clone())?;
    // Exercise every topology switch, including the implicit mx cutoff.
    let mut opts = TransientOptions::new(true, rc_fmax.or(Some(1e10)), workers, extraction);
    opts.enable_mx_lumping(true, false);
    opts.configure_noise(&flags);
    opts.protect_outputs(&[Probe::parse("v(out)")?], false);
    plan.template.enable_optimizations(opts)?;
    let mut deck = plan.point(0, &plan.models)?;
    let mut stats = plan.template.take_optimizations(0)?;
    if let Some(rc) = stats.network.take() {
        deck.parasitics = Some(rc.into());
    }
    Ok((deck, stats))
}

fn ladder(setting: &str, extra: &str, workers: usize) -> Result<(Circuit, Config, usize)> {
    let (deck, stats) = point(
        &format!("{LADDER}\n{NOISE}\n{setting}\n{extra}"),
        workers,
        Some(1e9),
        false,
    )?;
    let c = deck.circuit()?;
    let mut config = deck.noise_config(&c, &BTreeMap::new(), deck.tran.unwrap().1)?;
    config.osdi_workers = workers;
    assert_eq!(config.noise_fmax, Some(FMAX));
    assert_eq!(c.node("tap").is_none(), stats.eliminated == 1);
    Ok((c, config, stats.eliminated))
}

#[test]
fn integrated_ac_noise_matches_over_the_transient_band() -> Result<()> {
    // Use the .noise solver on the actual installed stamps. Midpoint bins
    // cover [0, fmax] without asking the AC solver to evaluate at zero.
    let bins = 1024;
    let df = FMAX / f64::from(bins);
    let hz: Vec<_> = (0..bins).map(|i| (f64::from(i) + 0.5) * df).collect();
    let power = |setting, expected| -> Result<f64> {
        let (c, _, count) = ladder(setting, "", 1)?;
        assert_eq!(count, expected);
        let rows = c.noise_sweep(
            &hz,
            (c.node("out").unwrap(), GROUND),
            "itest",
            &Backend::Auto,
        )?;
        Ok(df * rows.iter().map(|p| p.output_psd).sum::<f64>())
    };
    let full = power("", 0)?;
    let reduced = power(OPT_IN, 1)?;
    let ratio = reduced / full;
    eprintln!("integrated .noise [0, {FMAX:e}] Hz full={full:e} reduced={reduced:e} ratio={ratio}");
    assert!((full / KT_C - 1.).abs() < 0.03);
    assert!((ratio - 1.).abs() <= 0.01 && (10. * ratio.log10()).abs() <= 0.1);
    Ok(())
}

#[test]
fn ensemble_64_seeds_agrees_with_full_and_kt_over_c() -> Result<()> {
    let variance = |setting, expected| -> Result<f64> {
        let (c, config, count) = ladder(setting, "", 1)?;
        assert_eq!(count, expected);
        let out = c.node("out").unwrap();
        let mut samples = [0.; 64];
        // One independent endpoint per run, after twelve RC time constants.
        // The hold width is 0.1 RC, giving <0.1% variance loss at cell edges.
        for (i, sample) in samples.iter_mut().enumerate() {
            let mut cfg = config.clone();
            cfg.white_noise_seed = Some(crate::sim::noise::trial_seed(5461, i as u64));
            let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
            sim.advance(config.noise_stop.unwrap())?;
            *sample = sim.x[out.0];
        }
        let mean = samples.iter().sum::<f64>() / 64.;
        Ok(samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / 63.)
    };
    let full = variance("", 0)?;
    let reduced = variance(OPT_IN, 1)?;
    let ratio = reduced / full;
    eprintln!(
        "64 seeds full/kT/C={} reduced/kT/C={} ratio={ratio}",
        full / KT_C,
        reduced / KT_C
    );
    // Two-sided 99% quantiles for F(63, 63) and chi-square(63) / 63.
    assert!(0.518204988206 < ratio && ratio < 1.929738274928);
    for v in [full, reduced] {
        assert!(0.600606178725 < v / KT_C && v / KT_C < 1.518242817151);
    }
    Ok(())
}

fn waveform<const N: usize>(c: Circuit, cfg: Config, names: [&str; N]) -> Result<Vec<u64>> {
    let nodes = names.map(|name| c.node(name).unwrap());
    let stop = cfg.noise_stop.unwrap();
    let mut sim = Simulator::new(c, cfg, vec![], true)?;
    let mut bits = Vec::new();
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        bits.push(sim.time.to_bits());
        bits.extend(nodes.map(|p| sim.x[p.0].to_bits()));
        sim.recycle_step(step);
    }
    Ok(bits)
}

#[test]
fn noise_waveforms_replay_bitwise_and_preserve_saved_nodes() -> Result<()> {
    let trace = |setting, extra, workers, expected| {
        let (c, cfg, count) = ladder(setting, extra, workers)?;
        assert_eq!(count, expected);
        waveform(c, cfg, ["out"])
    };
    let reduced = trace(OPT_IN, "", 1, 1)?;
    assert_eq!(reduced, trace(OPT_IN, "", 1, 1)?);
    assert_eq!(reduced, trace(OPT_IN, "", 4, 1)?);
    let full = trace("", "", 1, 0)?;
    assert_eq!(full, trace(".options trannoise_ticer=0", "", 1, 0)?);
    assert_eq!(full, trace(OPT_IN, ".save v(tap)", 1, 0)?);
    assert_eq!(full, trace(OPT_IN, ".save all", 4, 0)?);
    Ok(())
}

#[test]
fn reduced_flicker_replays_across_workers_and_resistor_order() -> Result<()> {
    // Both models have nonzero bias. Separate rows keep summation order
    // fixed while reversing the two resistor laws in the flicker bank.
    let trace = |workers, reverse, kf| {
        let cards = if reverse {
            "Rb aux 0 film\nRa out 0 film"
        } else {
            "Ra out 0 film\nRb aux 0 film"
        };
        let body = format!(
            "{LADDER}\n{OPT_IN}\n{NOISE} flicker=yes
Ibias 0 out 1m
Iaux 0 aux 2m
Caux aux 0 1p
.model film r(res=1k kf={kf:e} af=1)
{cards}"
        );
        let (deck, stats) = point(&body, workers, Some(1e9), false)?;
        assert_eq!(stats.eliminated, 1);
        assert_eq!(stats.noise.unwrap().protected_flicker, 2);
        let c = deck.circuit()?;
        assert!(c.node("tap").is_none());
        let mut cfg = deck.noise_config(&c, &BTreeMap::new(), deck.tran.unwrap().1)?;
        cfg.osdi_workers = workers;
        waveform(c, cfg, ["out", "aux"])
    };
    let reference = trace(1, false, 1e-14)?;
    assert_eq!(reference, trace(4, false, 1e-14)?);
    assert_eq!(reference, trace(1, true, 1e-14)?);
    assert_eq!(reference, trace(4, true, 1e-14)?);
    assert_ne!(reference, trace(1, false, 2e-14)?);
    Ok(())
}

#[test]
fn parallel_noise_mesh_preserves_a_selected_interior_waveform() -> Result<()> {
    // Cross both the solver's block cut and the frontend's concurrent reparse
    // threshold. The saved tap must survive even with all its cards moved.
    let arms = PARALLEL_LAYOUT_MIN / 2 + 1;
    let mut body = format!("{OPT_IN}\n{NOISE}\n.save v(t123)\nItest 0 out 0\nCload out 0 1p\n");
    for i in 0..arms {
        writeln!(body, "Ra{i} out t{i} 4Meg\nRb{i} t{i} 0 6Meg")?;
    }
    let trace = |workers| {
        let (deck, stats) = point(&body, workers, Some(1e9), false)?;
        assert_eq!(stats.eliminated, arms - 1);
        let c = deck.circuit()?;
        let stop = deck.tran.unwrap().1;
        let mut cfg = deck.noise_config(&c, &BTreeMap::new(), stop)?;
        cfg.osdi_workers = workers;
        waveform(c, cfg, ["out", "t123"])
    };
    assert_eq!(trace(1)?, trace(4)?);
    Ok(())
}

#[test]
fn noise_cutoff_requires_explicit_rc_and_reaches_the_pivot_test() -> Result<()> {
    let body = format!("{LADDER}\n{OPT_IN}");
    // mx's implicit 10 GHz alone must leave the deck untouched.
    let (_, stats) = point(&body, 1, None, true)?;
    assert!(stats.noise.is_none() && stats.eliminated == 0);
    let (_, stats) = point(LADDER, 1, Some(1e9), true)?;
    assert!(stats.noise.is_none() && stats.eliminated == 0);
    for (hz, guard, cutoff) in [(1e9, "raised_cutoff", 5e10), (6e10, "rc_fmax", 6e10)] {
        let (_, stats) = point(&body, 1, Some(hz), true)?;
        let noise = stats.noise.unwrap();
        assert_eq!((noise.noise_guard, noise.noise_f_cut), (guard, cutoff));
        assert_eq!(stats.eliminated, 1);
    }
    // With a larger tap C, omega*tau is below 0.1 at 1 GHz but above it at 50 GHz.
    let slow = body.replace("0.1f", "5f");
    assert_eq!(point(&slow, 1, Some(1e9), false)?.1.eliminated, 1);
    assert_eq!(point(&slow, 1, Some(1e9), true)?.1.eliminated, 0);
    let invalid = format!("{body}\n.options trannoise_ticer=maybe");
    assert!(point(&invalid, 1, Some(1e9), true).is_err());
    Ok(())
}

#[test]
fn noise_cutoff_agrees_with_cli_and_deck_validation() -> Result<()> {
    let body = format!("{LADDER}\n{OPT_IN}\n.options trannoise_fmax=5000meg");
    for cli in [
        None,
        Some(FMAX),
        Some(1e9),
        Some(8e9),
        Some(f64::NAN),
        Some(f64::INFINITY),
    ] {
        let (deck, stats) = point_with_inputs(&body, 1, Some(1e9), cli, None)?;
        let mut flags = BTreeMap::new();
        if let Some(hz) = cli {
            flags.insert("--noise-fmax".into(), hz.to_string());
        }
        let c = deck.circuit()?;
        let config = deck.noise_config(&c, &flags, deck.tran.unwrap().1);
        if cli.is_none() || cli == Some(FMAX) {
            assert_eq!(config?.noise_fmax, Some(FMAX));
            assert_eq!(stats.noise.unwrap().noise_f_cut, 10. * FMAX);
            assert_eq!(stats.eliminated, 1);
        } else {
            assert!(stats.noise.is_none() && stats.eliminated == 0);
            assert!(c.node("tap").is_some());
            let err = config.err().unwrap().to_string();
            if cli.is_some_and(f64::is_finite) {
                assert!(err.contains("--noise-fmax conflicts"), "{err}");
            }
        }
    }
    Ok(())
}

#[test]
fn noise_extraction_preserves_wire_pullback_and_refuses_clipping() -> Result<()> {
    use zams_solve::ticer::Branch;
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("wire.dspf");
    std::fs::write(
        &path,
        ".subckt rc out saved
R1 out mid 100
R2 mid 0 100
R3 out tap 10
R4 tap saved 10
Ct tap 0 0.1f
.ends",
    )?;
    let extraction = Arc::new(crate::rc::Network::load_wires(&path)?);
    let body = format!("{OPT_IN}\n{NOISE}\n.save v(saved)\nRload saved 0 1k\nCload out 0 1p");
    let (deck, stats) = point_with_inputs(&body, 4, Some(1e9), None, Some(extraction.clone()))?;
    assert_eq!(stats.eliminated, 1);
    assert_eq!(stats.noise.unwrap().rejected_clamps, 1);
    let c = deck.circuit()?;
    assert!(c.node("mid").is_none() && c.node("tap").is_some());
    let out = c.node("out").unwrap();
    let rc = deck.parasitics.as_ref().unwrap();
    let map = rc.wires.as_ref().unwrap();
    assert!(map.reduction.is_some());
    assert!(extraction.wires.as_ref().unwrap().reduction.is_none());
    // d(G1 G2 / (G1 + G2)) / dGi = 1/4 for equal series arms.
    let seeds = rc
        .wire_nodes(&c)?
        .into_iter()
        .map(|(p, n)| Branch {
            g: f64::from((p, n) == (out, GROUND) || (p, n) == (GROUND, out)),
            c: 0.,
        })
        .collect();
    let gradients = map.pullback(seeds);
    assert_eq!(
        gradients.iter().map(|b| b.g).collect::<Vec<_>>(),
        [0.25, 0.25, 0., 0., 0.]
    );
    Ok(())
}

#[test]
fn noise_exclusions_keep_both_terminals_while_an_independent_pivot_runs() -> Result<()> {
    for (guard, reasons) in [
        ("Rguard a b 100 noisy=0", [0, 1, 1, 0, 0]),
        (
            "Rguard a b film\n.model film r(res=100 isnoisy=0)",
            [0, 1, 1, 0, 0],
        ),
        ("Rguard a b 100 dtemp=+50", [1, 0, 0, 0, 0]),
        ("Rguard a b 100 temp=77", [1, 0, 0, 0, 0]),
        (
            "Rguard a b film\n.model film r(res=100 kf=1e-23 af=1.5)",
            [0, 1, 0, 1, 0],
        ),
        ("Rguard a b 200 m=2", [0, 0, 0, 0, 1]),
        ("Rguard a b 200 dtemp=50 noisy=0 m=2", [1, 1, 1, 0, 1]),
    ] {
        let arm = format!("Rleft out a 10\n{guard}\nRright b 0 10");
        // Keep a and b internal to the cell so neither is a protected port.
        let subckt = format!(".subckt guarded out\n{arm}\n.ends\nX1 out guarded");
        for (prefix, arm) in [("", &arm), ("x1.", &subckt)] {
            let body =
                format!("{OPT_IN}\n{NOISE}\n{arm}\nR3 out free 50\nR4 free 0 50\nC1 out 0 1p");
            let (deck, stats) = point(&body, 1, Some(1e9), false)?;
            let n = stats.noise.unwrap();
            assert_eq!(
                [
                    n.protected_temperature,
                    n.protected_noise,
                    n.protected_disabled,
                    n.protected_flicker,
                    n.protected_nominal
                ],
                reasons,
                "{guard}"
            );
            assert_eq!(stats.eliminated, 1, "{guard}");
            let name = format!("{prefix}rguard");
            assert!(deck.elements().iter().any(|e| e.name == name));
            let c = deck.circuit()?;
            for node in ["a", "b"] {
                assert!(c.node(&format!("{prefix}{node}")).is_some(), "{arm}");
            }
            assert!(c.node("free").is_none());
            let (_, (_, _, density)) = c
                .named_resistor_noise()
                .find(|(key, _)| *key == name)
                .unwrap();
            let kelvin = if n.protected_temperature == 1 {
                350.15
            } else {
                300.15
            };
            let expected = if n.protected_disabled == 1 {
                0.
            } else {
                4. * 1.380649e-23 * kelvin / 100.
            };
            assert!(
                (density - expected).abs() <= 1e-14 * expected,
                "{guard}: {density:e}"
            );
        }
    }
    Ok(())
}

#[test]
fn noise_mode_reports_clamps_and_disables_other_topology_passes() -> Result<()> {
    let body = format!(
        "{OPT_IN}\n.trannoise fmax=100Meg
R1 out tap 10
R2 tap saved 10
Ct tap 0 1f
R3 saved 0 1k
.save v(saved)
Ca out 0 1p
Cb out 0 1p
Cstub out floating 1p"
    );
    let (deck, stats) = point(&body, 4, Some(1e9), false)?;
    assert_eq!(stats.noise.unwrap().rejected_clamps, 1);
    assert_eq!(stats.eliminated, 0);
    assert_eq!(
        (
            stats.caps,
            stats.parallel_caps,
            stats.mos,
            stats.floating_stubs,
            stats.lumped_caps
        ),
        (0, 0, 0, 0, 0)
    );
    assert_eq!(deck.elements().len(), 7);
    Ok(())
}
