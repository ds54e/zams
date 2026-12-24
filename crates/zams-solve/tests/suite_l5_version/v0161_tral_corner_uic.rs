//! OSDI corner projections and terminal bias at startup.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::sync::Arc;
use zams_solve::{parse_spice_str, Method, Result, Simulator, SpiceDeck};

macro_rules! deck {
    ($name:literal) => {
        include_str!(concat!("../support/v0161/", $name, ".sp"))
    };
}

// IHP decks use the bundle's flattened mos_tt model because the library
// parser does not expand the PDK's nested RF conditionals. For ng=1,
// AS = AD = W * 0.34 µm and PS = PD = 2 * (W + 0.34 µm).
fn model(cards: &str) -> Result<Option<SpiceDeck>> {
    let dir = osdi_dir::osdi_dir();
    for line in cards.lines() {
        let mut words = line.split_whitespace();
        if matches!(words.next(), Some("pre_osdi" | ".include" | ".lib")) {
            let path = dir.join(words.next().unwrap());
            if !path.is_file() {
                eprintln!("skipping optional model, missing {}", path.display());
                return Ok(None);
            }
        }
    }
    // Mirror the CLI's extraction of capacitor ic= before parsing.
    let mut source = cards.to_owned();
    let mut ic = None;
    if let Some((_, rest)) = cards.split_once(" ic=") {
        let volts = rest.split_whitespace().next().unwrap();
        source = cards.replace(&format!(" ic={volts}"), "");
        ic = Some(volts.parse().unwrap());
    }
    let mut deck = parse_spice_str(&source, Some(&dir))?;
    if let Some(v) = ic {
        deck.capacitor_ic.insert("cl".into(), v);
    }
    Ok(Some(deck))
}

struct Trace {
    digest: u64,
    samples: Vec<f64>,
    warnings: Vec<(usize, &'static str)>,
}

#[derive(Clone, Copy)]
enum Start {
    Dc,
    Uic,
    Cold,
}

fn trace(
    deck: &SpiceDeck,
    probes: &[&str],
    method: Method,
    tral: bool,
    start: Start,
) -> Result<Trace> {
    let (interval, stop) = deck.tran.unwrap();
    let count = (stop / interval).round() as usize;
    let run = |workers| -> Result<Trace> {
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        config.method = method;
        config.tral = tral.then(Default::default);
        config.uic = matches!(start, Start::Uic);
        // SAFETY: only trusted model bundle libraries and in-tree fixtures.
        let mut sim = Simulator::new(
            unsafe { deck.build_circuit()? },
            config,
            vec![],
            matches!(start, Start::Dc),
        )?;
        let nodes: Vec<_> = probes
            .iter()
            .map(|name| sim.circuit.node(name).unwrap())
            .collect();
        let mut samples = Vec::new();
        let mut next = 1;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            while next <= count && (next as f64 * interval).min(stop) <= step.end {
                let t = (next as f64 * interval).min(stop);
                for &node in &nodes {
                    samples.push(step.node_at(node, (t - step.start) / (step.end - step.start)));
                }
                next += 1;
            }
        }
        assert_eq!(samples.len(), count * probes.len());
        assert!(samples.iter().all(|v| v.is_finite()));
        Ok(Trace {
            digest: sim.trajectory_digest().unwrap(),
            warnings: sim.uic_warnings,
            samples,
        })
    };
    let reference = run(1)?;
    for workers in [4, 8] {
        let other = run(workers)?;
        assert_eq!(reference.warnings, other.warnings);
        assert_eq!(reference.digest, other.digest, "{workers}T");
        assert!(reference
            .samples
            .iter()
            .zip(other.samples)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    Ok(reference)
}

fn compare(a: Trace, b: Trace, tol: f64) {
    assert_eq!(a.samples.len(), b.samples.len());
    let worst = a
        .samples
        .iter()
        .zip(b.samples)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max);
    eprintln!("peak difference {worst:e} V");
    assert!(worst <= tol, "{worst:e} V");
}

fn corner(cards: &str, nodes: &[&str]) -> Result<()> {
    if let Some(deck) = model(cards)? {
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            compare(
                trace(&deck, nodes, method, true, Start::Dc)?,
                trace(&deck, nodes, method, false, Start::Dc)?,
                1e-3,
            );
        }
    }
    Ok(())
}

#[test]
fn d1_corner_sram() -> Result<()> {
    corner(deck!("ihp_sram_wr"), &["q", "qb"])
}

#[test]
fn d1_corner_nand() -> Result<()> {
    corner(deck!("sky_nand"), &["y", "x"])
}

#[test]
fn d1_corner_chain() -> Result<()> {
    for cards in [deck!("sky_chain"), deck!("sky_chain_step")] {
        corner(cards, &["a1", "a2", "a3", "a4", "a5"])?;
    }
    Ok(())
}

#[test]
fn d2_wake_at_corner() -> Result<()> {
    let cards = deck!("ihp_r08");
    let Some(base) = model(cards)? else {
        return Ok(());
    };
    // The flat TT cards freeze IGINVLW at a single width. Restore the
    // mos_tt width dependence for this mixed-width wake regression.
    let mut source = cards.trim_end_matches(".end\n").to_owned();
    let mut models = Vec::new();
    for (kind, widths, gain, dl, dw) in [
        ("n", [1, 2, 4], 121290., 2.4761e-7, -2.1167e-8),
        ("p", [2, 4, 8], 4880.4, -5.803e-9, 5.1659e-8),
    ] {
        let name = format!("sg13g2_lv_{kind}mos_psp");
        for width in widths {
            let alias = format!("{name}_{width}");
            source = source.replace(
                &format!("{name} w={width}u"),
                &format!("{alias} w={width}u"),
            );
            source.push_str(&format!(".model {alias} psp103va\n"));
            let mut card = base.models[&name].clone();
            let (_, value) = card
                .numeric
                .iter_mut()
                .find(|(k, _)| k == "iginvlw")
                .unwrap();
            *value = gain * (1. + dl / 0.13e-6) * (1. + dw / (width as f64 * 1e-6));
            models.push((alias, card));
        }
    }
    source.push_str(".end\n");
    let mut deck = model(&source)?.unwrap();
    deck.models.extend(models);
    trace(&deck, &["o2_2"], Method::BackwardEuler, true, Start::Dc)?;
    Ok(())
}

#[test]
fn d3_switch_event() -> Result<()> {
    if let Some(deck) = model(deck!("ihp_sw2"))? {
        trace(&deck, &["h"], Method::BackwardEuler, true, Start::Dc)?;
    }
    Ok(())
}

fn mock(cards: &str, name: &str, flags: &[&str]) -> Result<SpiceDeck> {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("tests/support/mock_{name}.c"));
    let library = native::build_dir().join(format!("{name}.osdi"));
    native::compile(&source, &library, flags);
    let mut deck = parse_spice_str(cards, None)?;
    deck.libraries.push(library);
    Ok(deck)
}

#[test]
fn d3_foreign_seed_is_not_replaced() -> Result<()> {
    let deck = mock(
        "caller charge\n.model m quadratic\nN1 a 0 m\nV1 a 0 1\nCa a 0 1p\n.tran 1p 5p\n.end",
        "quadratic",
        &[],
    )?;
    let mut config = deck.transient_config()?;
    config.tral = Some(Default::default());
    // SAFETY: in-tree quadratic fixture.
    let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)?;
    let mut seed = sim.jump_seed()?;
    Arc::make_mut(&mut seed.q_minus).fill(0.);
    let err = sim.jump_from(&seed).unwrap_err().to_string();
    assert_eq!(err, "Newton iteration limit");
    sim.jump()?;
    Ok(())
}

#[test]
fn d3_edited_guess_preserves_accepted_charge() -> Result<()> {
    let deck = mock(
        "edited guess\n.model m quadratic\nN1 a 0 m\nCa a 0 1u\n.ic v(a)=1\n.tran 1p 5p\n.end",
        "quadratic",
        &[],
    )?;
    for tral in [false, true] {
        let mut config = deck.transient_config()?;
        config.tral = tral.then(Default::default);
        // SAFETY: in-tree quadratic fixture.
        let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], false)?;
        let mut seed = sim.jump_seed()?;
        Arc::make_mut(&mut seed.x_minus).fill(1e40);
        let err = sim.jump_from(&seed).unwrap_err();
        assert_eq!(err.to_string(), "Newton iteration limit");
        assert_eq!(sim.accepted_charge(), &*seed.q_minus);
    }
    Ok(())
}

// Captured on release/v0.16.0-rc2 (c8785767).
fn golden(run: Trace, expected: u64) {
    if cfg!(all(
        target_os = "linux",
        target_arch = "x86_64",
        target_env = "gnu"
    )) {
        assert_eq!(run.digest, expected);
    }
}

#[test]
fn d_trap_gear_unchanged() -> Result<()> {
    if let Some(deck) = model(deck!("sky_chain"))? {
        for (method, hash) in [
            (Method::SpiceTrap, 0x84ef_abad_8248_a9c8),
            (Method::Gear2, 0xaabc_77ff_143f_c23d),
        ] {
            golden(trace(&deck, &["a5"], method, true, Start::Dc)?, hash);
        }
    }
    Ok(())
}

#[test]
fn d1_split_stamp_keeps_latent_charge() -> Result<()> {
    // At the start of the ramp, differentiated KCL determines the
    // source current from the latent tangent C = 2^-19 * V.
    let deck = mock(
        "latent charge\n.model m quadratic\nN1 a 0 m\nV1 a 0 pulse(0.0625 0.063 4p 5p 5p 10p 40p)\n.tran 1p 8p\n.end",
        "quadratic", &[],
    )?;
    for workers in [1, 4, 8] {
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        config.method = Method::BackwardEuler;
        config.tral = Some(Default::default());
        // SAFETY: in-tree quadratic fixture.
        let mut sim = Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)?;
        sim.advance(4e-12)?;
        let (step, _) = sim.step(8e-12)?;
        let branch = sim.circuit.branch("v1").unwrap();
        let current = step.first[branch.0];
        let expected = -0.0625 * (2f64.powi(-26) + 2f64.powi(-19) * 1e8);
        assert!(sim.circuit.tral_stats().latent_hits > 0);
        assert!(
            (current - expected).abs() < 1e-10,
            "{current} vs {expected}"
        );
    }
    Ok(())
}

fn check_supply_ic(mut deck: SpiceDeck, nodes: &[&str], tral: bool) -> Result<Trace> {
    let run = |deck: &SpiceDeck| trace(deck, nodes, Method::SpiceTrap, tral, Start::Uic);
    let explicit = run(&deck)?;
    assert!(deck.ic.remove("dd").is_some());
    let implicit = run(&deck)?;
    assert_eq!(explicit.warnings, implicit.warnings);
    assert_eq!(explicit.digest, implicit.digest);
    assert_eq!(explicit.samples, implicit.samples);
    Ok(implicit)
}

#[test]
fn c3_uic_equals_dc_clamped() -> Result<()> {
    for cards in [deck!("sky_cap_uic"), deck!("ihp_cap_uic")] {
        if let Some(deck) = model(cards)? {
            let unloaded = cards.replace("C0 n0 0 5f\nC1 n1 0 5f\nC2 n2 0 5f\n", "");
            assert_ne!(unloaded, cards);
            for case in [deck, model(&unloaded)?.unwrap()] {
                let nodes = &["n0", "n1", "n2"];
                let dc = trace(&case, nodes, Method::SpiceTrap, false, Start::Dc)?;
                compare(check_supply_ic(case, nodes, false)?, dc, 1e-6);
            }
        }
    }
    Ok(())
}

#[test]
fn c3_sram_uic() -> Result<()> {
    if let Some(deck) = model(deck!("sky_sram"))? {
        let run = check_supply_ic(deck, &["q", "qb"], true)?;
        for pair in run.samples.as_chunks::<2>().0 {
            assert!(
                (pair[0] - 1.8).abs() < 1e-3 && pair[1].abs() < 1e-3,
                "{pair:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn c3_capacitor_ic_unchanged() -> Result<()> {
    for (cards, hash) in [
        (deck!("sky_capic"), 0x13cb_d694_05b0_266b),
        (deck!("ihp_capic"), 0xd51b_8100_bc2c_7de8),
        (deck!("ihp_zeroic"), 0x5559_1f40_7a06_517f),
    ] {
        if let Some(deck) = model(cards)? {
            golden(
                trace(&deck, &["out"], Method::SpiceTrap, false, Start::Uic)?,
                hash,
            );
        }
    }
    Ok(())
}

#[test]
fn c3_api_cold_start_unchanged() -> Result<()> {
    if let Some(deck) = model(deck!("ihp_cap_uic"))? {
        golden(
            trace(&deck, &["n1"], Method::SpiceTrap, false, Start::Cold)?,
            0xe4a3_7355_654f_cb2a,
        );
    }
    Ok(())
}

#[test]
fn c3_vbic_falls_back() -> Result<()> {
    if let Some(deck) = model(deck!("vbic4"))? {
        let run = trace(&deck, &["b", "c"], Method::SpiceTrap, false, Start::Uic)?;
        assert_eq!(run.warnings.len(), 1);
        assert_eq!(run.warnings[0].0, 0);
        assert!(run.warnings[0].1.contains("uic jump failed"));
        golden(run, 0x4f6f_376b_c55a_50d0);
    }
    Ok(())
}

fn bias_mock(flags: &[&str], ic: &str) -> Result<Simulator> {
    let deck = mock(&format!("internal bias\n.model m bias\nN1 p 0 m\nV1 p 0 1\n.ic v(p)=1 {ic}\n.tran 1p 5p uic\n.end"), "uic", flags)?;
    // SAFETY: in-tree internal bias fixture.
    Simulator::new(
        unsafe { deck.build_circuit()? },
        deck.transient_config()?,
        vec![],
        false,
    )
}

fn internal(sim: &Simulator, name: &str) -> f64 {
    sim.voltage(sim.circuit.osdi_node(0, name).unwrap())
}

#[test]
fn c3_grounded_source_chain() -> Result<()> {
    // The top source precedes its reversed ground reference. The waveform
    // starts at 0.75 V even though its DC value is different.
    let deck = mock(
        "stacked supply\n.model m bias\nN1 p 0 m\nVtop p mid dc 2 pulse(0.75 1 1n 1p 1p 1n 3n)\nVbase 0 mid -0.25\n.ic v(n1.aux)=0.125\n.tran 1p 5p uic\n.end",
        "uic",
        &[],
    )?;
    // SAFETY: in-tree internal bias fixture.
    let sim = Simulator::new(
        unsafe { deck.build_circuit()? },
        deck.transient_config()?,
        vec![],
        false,
    )?;
    assert!(sim.uic_warnings.is_empty());
    assert_eq!(internal(&sim, "inner"), 1.);
    Ok(())
}

#[test]
fn c3_explicit_internal_ic() -> Result<()> {
    for v in [0., 0.25] {
        let sim = bias_mock(&[], &format!("v(n1.inner)={v}"))?;
        assert!(sim.uic_warnings.is_empty());
        assert_eq!(internal(&sim, "inner"), v);
    }
    Ok(())
}

#[test]
fn c3_floating_island() -> Result<()> {
    let sim = bias_mock(&[], "")?;
    assert!(sim.uic_warnings.is_empty());
    assert_eq!(internal(&sim, "inner"), 1.);
    assert_eq!(internal(&sim, "aux"), 0.);
    Ok(())
}

#[test]
fn c3_thermal_held() -> Result<()> {
    let sim = bias_mock(&["-DTHERMAL"], "")?;
    assert!(sim.uic_warnings.is_empty());
    assert_eq!(internal(&sim, "inner"), 1.);
    assert_eq!(internal(&sim, "aux"), 0.);
    Ok(())
}

#[test]
fn c3_nonconvergent_internal() -> Result<()> {
    check_skipped_bias("-DSINGULAR")
}

#[test]
fn c3_nonfinite_internal() -> Result<()> {
    check_skipped_bias("-DNONFINITE")
}

#[test]
fn c3_model_abort_during_internal_bias() -> Result<()> {
    for flag in [
        "-DABORT_FLAG=EVAL_RET_FLAG_FATAL",
        "-DABORT_FLAG=EVAL_RET_FLAG_FINISH",
        "-DABORT_FLAG=EVAL_RET_FLAG_STOP",
    ] {
        check_skipped_bias(flag)?;
    }
    Ok(())
}

#[test]
fn c3_model_abort_during_biased_jump() -> Result<()> {
    let sim = bias_mock(&["-DABORT_JUMP"], "")?;
    assert_eq!(sim.uic_warnings.len(), 1);
    assert!(sim.uic_warnings[0].1.contains("uic jump failed"));
    assert_eq!(internal(&sim, "inner"), 0.);
    Ok(())
}

fn check_skipped_bias(flag: &str) -> Result<()> {
    let sim = bias_mock(&[flag], "")?;
    assert_eq!(sim.uic_warnings.len(), 1);
    assert_eq!(sim.uic_warnings[0].0, 0);
    assert!(sim.uic_warnings[0].1.contains("did not converge"));
    assert_eq!(internal(&sim, "inner"), 0.);
    assert_eq!(internal(&sim, "aux"), 0.);
    Ok(())
}
