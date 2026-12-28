// The SKY130 frontend and transient driver are siblings in the binary crate.
// Include its root so their crate-relative imports resolve exactly as in zams.
// This also registers the binary's unit tests. Select only the B01 run with
// cargo test --release -p zams-cli --test v015_b01_multirate_profile -- \
//     --ignored --exact real_b01_cli_multirate_go_nogo_report --nocapture
include!("../src/main.rs");

#[expect(
    clippy::duplicate_mod,
    reason = "The included CLI keeps its native OSDI fixture private to the emir module"
)]
#[path = "../../zams-osdi/tests/support/native.rs"]
mod fixture;

const WORKERS: usize = 12;
const B01_STOP: f64 = 976.5625e-9;

// Mirror the private MX defaults in sim::run. In particular, folding, TICER
// and coupling-cap lumping must happen before building the CCC plan.
fn mx_deck(path: &Path, osdi: &Path) -> Result<deck::LoadedDeck> {
    mx_deck_with_probes(path, osdi, &[])
}

fn mx_deck_with_probes(
    path: &Path,
    osdi: &Path,
    probes: &[deck::Probe],
) -> Result<deck::LoadedDeck> {
    let flags = BTreeMap::from([
        (
            "--osdi".into(),
            osdi.to_str().ok_or("non-UTF8 OSDI path")?.into(),
        ),
        ("--threads".into(), WORKERS.to_string()),
    ]);
    let (cards, parasitics) = deck::load_inputs(path, &flags, false, Some("tran"))?;
    let mut options = front::TransientOptions::new(true, Some(1e10), WORKERS, parasitics.clone());
    let mut plan = deck::DeckPlan::new(&cards, &flags, parasitics)?;
    assert_eq!(plan.template.point_count(), 1);
    let outputs = sim::control::requests(&cards, &flags)?;
    options.enable_mx_lumping(true, false);
    options.protect_outputs(probes, probes.is_empty() && !outputs.requests.is_empty());
    plan.template.enable_optimizations(options)?;
    let mut deck = plan.point(0, &plan.models)?;
    deck.options.insert("v_bypass".into(), "1e-4".into());
    deck.options.insert("method".into(), "trap".into());
    deck.options.insert("errpreset".into(), "liberal".into());
    let rtol = deck.base.transient_config()?.rtol;
    if !rtol.is_finite() || rtol <= 0. {
        return Err("invalid Newton tolerance".into());
    }
    deck.options
        .insert("reltol".into(), format!("{:e}", rtol.max(2.5e-4)));
    if let Some(network) = plan.template.take_optimizations(0)?.network {
        deck.parasitics = Some(std::sync::Arc::new(network));
    }
    Ok(deck)
}

// Keep the completed activity profile for reweighting without retaining the
// simulator or rerunning the transient for each wall-time baseline.
fn profile_mx(
    deck: &deck::LoadedDeck,
    model: &str,
) -> Result<impl Fn(f64, [f64; 5]) -> Result<String>> {
    let (_, stop) = deck.tran.ok_or("missing .tran")?;
    let builder = deck.builder_with_drives(&mut BTreeMap::new())?;
    let mut circuit = deck.finish_circuit(builder)?;
    assert_eq!(
        circuit.osdi_model_info(0).ok_or("no OSDI devices")?.name,
        model
    );
    circuit.tighten_initial_dc();
    let mut config = deck.noise_config(&circuit, &BTreeMap::new(), stop)?;
    config.reduced_newton = true;
    config.reduced_step_control = true;
    if config.adaptive && config.noise_fmax.is_none() && config.white_noise_seed.is_none() {
        circuit.set_reduced_preset(Some(zams_solve::ReducedPreset::Mx {
            reference_max_step: 4. * config.max_step,
        }));
        config.max_step *= zams_api::env::ZamsEnv::from_env()?.max_step;
    }
    if deck.measures.iter().any(|m| m.analysis == "tran") {
        sim::limit_measurement_step(&mut config, &circuit);
    }
    for request in &deck.four {
        four::Reading::start(
            request,
            four::DEFAULT_HARMONICS,
            false,
            deck,
            stop,
            &circuit,
            &mut config,
        )?;
    }
    config.step_ladder = true;
    config.chord_depth = 2;
    config.tral = None;
    config.osdi_workers = WORKERS;
    config.observe_trajectory_hash = false;

    let resistances = deck.resistances(&circuit)?;
    let mut sim = sim::start_transient(deck, circuit, config, &resistances)?;
    let mut profile = sim.circuit.ccc_plan()?.activity_profile(
        &sim.circuit,
        &sim.circuit.linear_capacitances(),
        1e-3,
    )?;
    profile.observe(sim.time, &sim.x)?;
    let mut readings = measure::start(&deck.measures, "tran", &sim.circuit)?;
    for reading in &mut readings {
        reading.sample(0., |n| sim.voltage(n));
    }
    let jumps = sim::prepare_transient(&mut sim, deck, &resistances)?;
    let mut observed = 0;
    sim.with_mx_defect_governor(|sim| {
        sim::advance(
            sim,
            deck,
            stop,
            &jumps,
            &resistances,
            &mut readings,
            |sim, _, _, landing| {
                // Measurement replay restores the accepted right limit afterwards.
                if landing != sim::Landing::Replay {
                    profile.observe(sim.time, &sim.x)?;
                    observed += 1;
                }
                Ok(())
            },
        )
    })?;
    assert_eq!(sim.time, stop);
    assert_eq!(observed, sim.stats.accepted);
    eprintln!("MX {WORKERS}T observed {observed} accepted steps through {stop:e} s");
    Ok(move |fixed, stages| {
        Ok(profile
            .evaluate_multirate_gate(fixed, stages)?
            .canonical_json())
    })
}

#[test]
fn synthetic_two_domain_cli_multirate_report() -> Result<()> {
    let dir = fixture::build_dir();
    let osdi = dir.join("mos4.osdi");
    let source =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    fixture::compile(&source, &osdi, &[]);
    let path = dir.join("two.sp");
    let run = |coupling: &str| -> Result<String> {
        fs::write(
            &path,
            format!(
                "Two channels with model-backed storage
.model nch mos4
.model plate C cox=1m
Vdrive in 0 pulse(0 1 1m 100u 100u 1m 2m)
Rfast in fast 1
Rslow slow 0 100k
Mfast fast 0 0 0 nch
Mslow slow 0 0 0 nch
Cfast fast 0 plate l=1 w=1
Cslow slow 0 plate l=1 w=1
Ccross fast slow {coupling}
.tran 50u 10m
.end
"
            ),
        )?;
        let deck = mx_deck(&path, &osdi)?;
        let report = profile_mx(&deck, "mos4")?;
        report(7., [12., 4., 6., 2., 4.])
    };
    // A strong crossing plate merges the domains and triggers the share veto.
    for (coupling, domains, verdict) in [("10n", 2, "Go"), ("1m", 1, "NoGo")] {
        let json = run(coupling)?;
        assert_eq!(json, run(coupling)?);
        assert!(
            json.starts_with(r#"{"raw_ccc_count":2,"nominal":{"tau_viol":0.01,"#),
            "{json}"
        );
        assert!(json.contains(r#""half":{"tau_viol":0.005,"#), "{json}");
        let count = format!(r#""clustered_domain_count":{domains},"#);
        assert_eq!(json.matches(&count).count(), 2, "{json}");
        assert!(
            json.ends_with(&format!(r#""verdict":"{verdict}"}}"#)),
            "{json}"
        );
    }
    Ok(())
}

#[test]
#[ignore = "requires third_party/osdi and the full B01 four-conversion SKY130 PEX deck"]
fn real_b01_cli_multirate_go_nogo_report() -> Result<()> {
    let path = env::var_os("ZAMS_B01_DECK")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("third_party/osdi/decks/b01_4conv.sp"));
    let osdi = env::var_os("ZAMS_BSIM4_OSDI")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            env_compat::OSDI_DIR
                .get()
                .map(PathBuf::from)
                .unwrap_or_else(|| {
                    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi")
                })
                .join("osdi/bsim4_ecl.osdi")
        });
    for input in [&path, &osdi] {
        if !input.is_file() {
            let msg = format!("missing B01 profile input {}", input.display());
            if env::var("ZAMS_REQUIRE_B01_PROFILE").as_deref() == Ok("1") {
                return Err(msg.into());
            }
            eprintln!("skipping {msg}");
            return Ok(());
        }
    }
    let deck = mx_deck(&path, &osdi)?;
    assert!(deck.tran.ok_or("B01 requires .tran")?.1 >= B01_STOP);

    // v0.11.0 EX44 wall times. As in zams-solve/tests/v015_ccc_activity.rs,
    // hold deck + DC fixed and normalize frozen 12T stage weights (e18fa24c850030c4).
    let report = profile_mx(&deck, "bsim4_ecl")?;
    let fixed = 0.579821942 + 3.864221706;
    let weights = [
        28.096787966,
        8.268143972 + 2.079781299,
        0.140271762 + 3.182294325 + 7.843304094,
        1.713822931,
        7.019311167,
    ];
    for (threads, t0) in [(6, 39.18), (12, 40.53)] {
        let scale = (t0 - fixed) / weights.iter().sum::<f64>();
        let stages = weights.map(|weight| weight * scale);
        eprintln!("B01 EX44 {threads}T T_0 = {t0} s");
        println!("{}", report(fixed, stages)?);
    }
    Ok(())
}
