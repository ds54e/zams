use super::*;
use crate::{outcome, Exit};
use zams_cli::cosim_config::reader::Json;

const RC: &str = "RC
V1 in 0 PWL(0 0 10p 1)
R1 in out 1k
C1 out 0 1p
.tran 10p 1n
.end";

#[test]
fn mfmc_argv_dispatch_and_rejections() -> Result<()> {
    crate::command_tests::isolated(&[], || {
        std::fs::write("rc.sp", RC)?;
        let dispatch = |analysis: &str, runs: &str, extra: &[&str]| {
            let args = [
                "mc",
                "--netlist",
                "rc.sp",
                "--analysis",
                analysis,
                "--runs",
                runs,
                "--mfmc-budget",
                "1000",
                "--threads",
                "2",
                "--format",
                "json",
            ];
            crate::dispatch(
                args.into_iter()
                    .chain(extra.iter().copied())
                    .map(str::to_owned)
                    .collect(),
            )
        };
        let incompatible = "cannot supply RAW, spec or full trial rows";
        for (analysis, runs, extra, reason) in [
            (
                "op",
                "4",
                &["--probe", "v(out)"][..],
                "requires --analysis tran",
            ),
            ("tran", "4", &["--raw-out", "out.raw"], incompatible),
            ("tran", "4", &["-o", "out.raw"], incompatible),
            ("tran", "4", &["--spec", "v(out) < 1"], incompatible),
            ("tran", "4", &["--report", "full"], incompatible),
            (
                "tran",
                "4",
                &["--mfmc-budget", "2"],
                "repeated option --mfmc-budget",
            ),
            (
                "tran",
                "0",
                &["--probe", "v(out)"],
                "--runs requires a positive",
            ),
            ("tran", "4", &[], "requires --probe or .meas tran"),
            (
                "tran",
                "4",
                &["--probe", "v(out),v(in)"],
                "requires exactly one",
            ),
            (
                "tran",
                "1",
                &["--probe", "v(out)"],
                "requires --runs of at least 2",
            ),
        ] {
            let error = dispatch(analysis, runs, extra).unwrap_err();
            assert!(error.to_string().contains(reason), "{extra:?}: {error}");
            assert!(outcome::report().body.is_empty());
        }
        assert!(!Path::new("out.raw").exists());
        dispatch("tran", "4", &["--probe", "v(out)", "--report", "summary"])?;
        let body = String::from_utf8(std::mem::take(&mut outcome::report().body))?;
        Json::new(&body, "MFMC table").skip_value(4)?;
        assert!(
            body.contains(r#"["v(out)","standard_mc_fallback","constant reference in pilot",4,"#),
            "{body}"
        );
        assert!(body.contains(r#""baseline_fidelity""#) && body.contains(r#""ordinary_mc""#));
        Ok(())
    })
}

#[test]
fn mfmc_trial_input_and_solver_exits_preserve_counters() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("rc.sp");
    for (text, extra, exit, reason) in [
        (
            RC.to_owned(),
            Some(("--noise-scale", "1")),
            Exit::Input,
            "require a noise fmax",
        ),
        (
            RC.to_owned(),
            Some(("--probe", "v(absent)")),
            Exit::Input,
            "unknown probe",
        ),
        (
            RC.replace(".end", "Vbad in 0 2\n.end"),
            None,
            Exit::Exec,
            "tier 0 sample 0",
        ),
        (
            RC.to_owned(),
            Some((BUDGET_FLAG, "1")),
            Exit::Exec,
            "two fresh oracle draws",
        ),
    ] {
        std::fs::write(&path, text)?;
        let mut flags = Flags::from([
            ("--analysis".into(), "tran".into()),
            ("--runs".into(), "4".into()),
            ("--probe".into(), "v(out)".into()),
            (BUDGET_FLAG.into(), "1000".into()),
        ]);
        if let Some((key, value)) = extra {
            flags.insert(key.into(), value.into());
        }
        let (cards, rc) = crate::deck::load_inputs(&path, &flags, false, Some("tran"))?;
        let plan = DeckPlan::new(&cards, &flags, rc)?;
        let initial = || PhaseCounters {
            lu_factorizations: 17,
            ..Default::default()
        };
        let mut table = Table {
            counters: Some(initial()),
            ..Default::default()
        };
        let error = run(
            &plan,
            0,
            plan.nominal_point(0, &plan.models)?,
            &flags,
            &mut table,
            &Spool::new(4, &flags)?,
        )
        .unwrap_err();
        assert_eq!(outcome::classify(error.as_ref()), exit, "{error}");
        assert!(error.to_string().contains(reason), "{error}");
        assert_eq!(table.counters, Some(initial()));
        assert!(table.rows.is_empty());
    }
    Ok(())
}

fn fields(table: &Table) -> Result<BTreeMap<&str, &str>> {
    let mut json = Json::new(&table.rows, "MFMC row");
    let cells = json.array(|j| {
        let start = j.rest();
        j.skip_value(1)?;
        Ok(&start[..start.len() - j.rest().len()])
    })?;
    assert!(json.rest().is_empty());
    assert_eq!(table.columns.len(), cells.len());
    Ok(table
        .columns
        .iter()
        .map(String::as_str)
        .zip(cells)
        .collect())
}

#[test]
fn mfmc_driver_replays_cli_pilot_and_fresh_deck_draws_exactly() -> Result<()> {
    const PILOT: usize = 8;
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("fall.sp");
    let mut text = String::from(
        "NMOS discharge
.param rel=0.0007 vt=agauss(0.4,0.02,1)
Vin in 0 PWL(0 0 80p 1.2)
Vdd vdd 0 1.2
Rload vdd out 100k
Mn out in 0 0 nch W=2u L=1u
.model nch nmos level=1 vto={vt} kp=100u lambda=0.02
Cload out 0 40f
.options reltol={rel} abstol=2e-14 vntol=4e-8 errpreset=liberal
.tran 4p 800p
.meas tran fall when v(out)=0.6 fall=1
",
    );
    // Load the supply enough to exercise ordinary MC's sparse solver.
    for i in 1..=34 {
        writeln!(text, "Rpad{i} vdd pad{i} 1k\nRtail{i} pad{i} 0 1k")?;
    }
    std::fs::write(&path, text + ".end")?;
    let flags = Flags::from([
        ("--analysis".into(), "tran".into()),
        ("--runs".into(), PILOT.to_string()),
        ("--param-seed".into(), "44".into()),
        ("--set".into(), "rel=3e-5".into()),
        ("--source".into(), "Vdd".into()),
        ("--mean".into(), "1.2".into()),
        ("--sigma".into(), "0.02".into()),
        ("--seed".into(), "77".into()),
        (BUDGET_FLAG.into(), "20000".into()),
    ]);
    let (cards, rc) = crate::deck::load_inputs(&path, &flags, false, Some("tran"))?;
    let plan = DeckPlan::new(&cards, &flags, rc)?;
    let mut table = Table {
        json: true,
        counters: Some(PhaseCounters::default()),
        ..Default::default()
    };
    run(
        &plan,
        0,
        plan.nominal_point(0, &plan.models)?,
        &flags,
        &mut table,
        &Spool::new(4, &flags)?,
    )?;
    let row = fields(&table)?;
    assert_eq!(row["mode"], r#""mfmc""#);
    assert_eq!(row["pilot_pairs"].parse::<usize>()?, PILOT);
    let m0 = row["high_samples"].parse::<usize>()?;
    let m1 = row["low_samples"].parse::<usize>()?;
    assert_eq!(m0, 4); // Student-t with three degrees of freedom below.
    assert!(m1 > m0);
    assert_eq!(row["baseline_fidelity"], r#""ordinary_mc""#);
    assert_eq!(row["baseline_errpreset"], r#""liberal""#);
    assert_eq!(row["baseline_method"], r#""SpiceTrap""#);
    for (name, value) in [
        ("baseline_reltol", 3e-5),
        ("baseline_abstol", 2e-14),
        ("baseline_vntol", 4e-8),
    ] {
        assert_eq!(row[name].parse::<f64>()?, value);
    }

    // Replay cold solves without the MFMC driver, its tier helpers or its
    // statistics. Advance the source RNG sequentially alongside keyed vt.
    let mut phases = PhaseCounters::default();
    let mut pilot_lu = 0;
    let mut total_lu = 0;
    let mut replay = |coarse: bool, count| -> Result<Vec<f64>> {
        let mut seed = 77;
        (0..PILOT + count)
            .map(|id| {
                let die = &mut plan.point_for_run(0, id as u64, &plan.models)?;
                die.set_dc_source("Vdd", 0.02_f64.mul_add(standard_normal(&mut seed), 1.2))?;
                let mut builder = die.builder()?;
                if coarse {
                    builder.set_newton_tolerances(10. * 3e-5, 10. * 2e-14, 10. * 4e-8)?;
                }
                let circuit = die.finish_circuit(builder)?;
                let mut readings = crate::measure::start(&die.measures, "tran", &circuit)?;
                let resistances = die.resistances(&circuit)?;
                let (_, stop) = die.tran.unwrap();
                let (mut config, _) = crate::sim::measurement_config(die, &circuit, &flags, stop)?;
                config.osdi_workers = 1;
                if coarse {
                    config.method = zams_solve::Method::BackwardEuler;
                    config.adaptive = false;
                    config.tral = None;
                    config.max_step *= 32.;
                    config.initial_step = config.max_step;
                    config.rtol *= 10.;
                    config.atol *= 10.;
                }
                let mut sim = crate::sim::start_transient(die, circuit, config, &resistances)?;
                crate::measure::sample_state(&mut readings, sim.time, &sim.x);
                let jumps = crate::sim::prepare_transient(&mut sim, die, &resistances)?;
                let start = crate::sim::TransientStart::capture(&sim);
                crate::sim::advance(
                    &mut sim,
                    die,
                    stop,
                    &jumps,
                    &resistances,
                    &mut readings,
                    |_, _, _, _| Ok(()),
                )?;
                assert_eq!(sim.time, stop);
                phases.merge(start.counts(&sim));
                let (factor, refactor) = sim.circuit.sparse_calls();
                total_lu += factor + refactor;
                if id < PILOT {
                    pilot_lu += factor + refactor;
                }
                Ok(readings[0].value().unwrap())
            })
            .collect()
    };
    let high = replay(false, m0)?;
    let low = replay(true, m1)?;
    assert_eq!(table.counters.as_ref(), Some(&phases));
    assert!(phases.lu_factorizations > 0 && phases.lu_refactorizations > 0);
    assert_eq!(row["pilot_lu"].parse::<u64>()?, pilot_lu);
    assert_eq!(row["total_lu"].parse::<u64>()?, total_lu);

    // The full ordinary MC report must give the same high-tier measurement
    // on every ID, including the pilot, under the CLI tolerance override.
    let mut plain = flags.clone();
    plain.remove(BUDGET_FLAG);
    plain.insert("--runs".into(), high.len().to_string());
    let spool = Spool::new(1, &plain)?;
    let files = run(
        &plan,
        0,
        plan.nominal_point(0, &plan.models)?,
        &plain,
        &mut Table::default(),
        &spool,
    )?;
    let rows = std::fs::read_to_string(&files[0])?;
    assert_eq!(rows.lines().count(), high.len());
    for (line, value) in rows.lines().zip(&high) {
        let (_, fall) = line.rsplit_once(",ok,").unwrap();
        assert_eq!(fall.parse::<f64>()?.to_bits(), value.to_bits());
    }

    // Preserve the first-sample shift for bitwise comparison. The shift in
    // the two low means cancels because both start at the same fresh ID.
    let (ph, h) = high.split_at(PILOT);
    let (pl, l) = low.split_at(PILOT);
    let mean = |x: &[f64]| x.iter().map(|v| v - x[0]).sum::<f64>() / x.len() as f64;
    let center = |x: &[f64]| {
        let m = mean(x);
        x.iter().map(|v| v - x[0] - m).collect::<Vec<_>>()
    };
    let cov = |x: &[f64], y: &[f64]| {
        center(x)
            .iter()
            .zip(center(y))
            .map(|(a, b)| a * b)
            .sum::<f64>()
            / (x.len() - 1) as f64
    };
    let sh = cov(ph, ph).sqrt();
    let sl = cov(pl, pl).sqrt();
    let rho = cov(ph, pl) / sh / sl;
    let alpha = rho * sh / sl;
    let estimate = h[0] + mean(h) + alpha * (mean(l) - mean(&l[..m0]));
    let residual = center(h)
        .iter()
        .zip(center(&l[..m0]))
        .map(|(a, b)| (a - alpha * b).powi(2))
        .sum::<f64>()
        / (m0 - 1) as f64;
    let se = (cov(h, h) / m1 as f64 + (1. / m0 as f64 - 1. / m1 as f64) * residual).sqrt();
    let radius = 3.1824463052837095 * se;
    for (name, expected) in [
        ("pilot_rho", rho),
        ("alpha", alpha),
        ("mean", estimate),
        ("standard_error", se),
        ("ci95_low", estimate - radius),
        ("ci95_high", estimate + radius),
    ] {
        assert_eq!(
            row[name].parse::<f64>()?.to_bits(),
            expected.to_bits(),
            "{name}"
        );
    }
    eprintln!("CLI replay seeds 44/77, 4 workers, {PILOT} pilot pairs, {m0}/{m1} fresh, {pilot_lu}/{total_lu} LU, mean {estimate} ± {radius}");
    Ok(())
}

#[test]
fn mfmc_constant_pilots_have_null_correlation_and_weight() -> Result<()> {
    for constant in [0, 1] {
        let mut report = MfmcConfig::new(4, 100.).estimate(2, &[], |tier, id, _| {
            Ok(zams_solve::mfmc::Evaluation {
                value: if tier == constant { 1. } else { id as f64 },
                cost: [4., 1.][tier],
            })
        })?;
        let reason = [
            FallbackReason::ConstantOracle,
            FallbackReason::ConstantControls,
        ][constant];
        assert_eq!(report.fallback_reason, Some(reason));
        for rho in [report.pilot[1].rho, f64::NAN] {
            report.pilot[1].rho = rho;
            let outcome = MfmcOutcome::StandardMcFallback {
                reason,
                report: report.clone(),
            };
            let mut table = Table {
                json: true,
                ..Default::default()
            };
            write_mfmc(&mut table, "out", 4, &outcome, None)?;
            let row = fields(&table)?;
            assert_eq!(row["pilot_rho"], "null");
            assert_eq!(row["alpha"], "null");
            assert_eq!(row["low_samples"], "0");
        }
    }
    Ok(())
}
