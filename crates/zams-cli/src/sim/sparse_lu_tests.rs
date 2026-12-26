use super::*;
use crate::machine::object;
use zams_cli::xwf2::Reader;

#[derive(Debug, PartialEq)]
struct Run {
    json: String,
    wave: Vec<u8>,
}

fn simulate(options: &str) -> Result<Run> {
    let dir = Scratch::new()?;
    let netlist = dir.0.join("bus.sp");
    let json = dir.0.join("run.json");
    let wave = dir.0.join("bus.zwf");
    let mut deck = String::from(
        "MOSFETs on an extracted RC bus
Vdd vdd 0 0.9
Vg gate 0 PWL(0 0.6 1.2n 1.15 2.4n 0.5)
Rload vdd n0 4k
.model nch nmos level=1 vto=0.4 kp=100u lambda=0.05
",
    );
    // Keep every tap nonlinear so ax cannot eliminate the bus as a passive chain.
    for i in 0..=48 {
        writeln!(deck, "M{i} n{i} gate 0 0 nch w=100n l=1u")?;
        if i > 0 {
            writeln!(deck, "R{i} n{} n{i} 23\nC{i} n{i} 0 2f", i - 1)?;
        }
    }
    fs::write(&netlist, deck + ".tran 100p 2.4n 0 10p\n.end\n")?;
    let mut args = vec![
        "--netlist".into(),
        netlist.display().to_string(),
        "--probe".into(),
        "v(n0),v(n48)".into(),
        "--wave-out".into(),
        wave.display().to_string(),
        "--json-out".into(),
        json.display().to_string(),
    ];
    args.extend(options.split_whitespace().map(str::to_owned));
    // The CLI's normal writer reserves stdout for the entire process.
    run_with_output(args, || Ok(Box::new(io::sink())))?;
    Ok(Run {
        json: fs::read_to_string(json)?,
        wave: fs::read(wave)?,
    })
}

#[test]
fn omitted_mode_preserves_cross_stage_output() -> Result<()> {
    let default = simulate("")?;
    // The per-run JSON emitted by sim at fbcaca1b4, including its final newline.
    assert_eq!(
        default.json,
        concat!(
            r#"{"schema_version":1,"tstop":2.4e-9,"t_last":2.4e-9,"#,
            r#""tral_enabled":true,"latent_hits":0,"active_evals":0}"#,
            "\n"
        )
    );
    assert_eq!(default, simulate("--sparse-lu-mode cross-stage")?);
    assert_eq!(
        simulate("--phase-counters")?,
        simulate("--sparse-lu-mode cross-stage --phase-counters")?
    );
    Ok(())
}

#[test]
fn stale_lu_matches_mos_pex_waveforms_with_fewer_numeric_factors() -> Result<()> {
    let samples = |run: &Run| -> Result<_> {
        let mut reader = Reader::open(io::Cursor::new(&run.wave))?;
        assert_eq!(reader.rows(), 25);
        Ok([
            reader.samples(0, 0..25)?,
            reader.samples(1, 0..25)?,
            reader.samples(2, 0..25)?,
        ])
    };
    let stale = simulate("--sparse-lu-mode stale-lu-gmres --phase-counters")?;
    let [time, near, far] = samples(&stale)?;
    assert!(far[0] - far[12] > 0.1);
    let report = object(&stale.json)?;
    assert_eq!(report["sparse_lu_mode"], r#""stale-lu-gmres""#);
    let hits = report["gmres_hits"].parse::<u64>()?;
    assert!(hits > 0 && report["gmres_iters"].parse::<u64>()? >= hits);
    let factors = report["factor_calls"].parse::<u64>()?;
    assert!(factors > 0 && report["gmres_fallbacks"].parse::<u64>()? <= factors);
    assert_eq!(
        report["factor_calls"],
        object(report["phase_counters"])?["lu_factorizations"]
    );
    for mode in ["cross-stage", "full"] {
        let reference = simulate(&format!("--phase-counters --sparse-lu-mode {mode}"))?;
        let [times, a, b] = samples(&reference)?;
        assert_eq!(time, times);
        for (x, y) in near.iter().chain(&far).zip(a.iter().chain(&b)) {
            assert!((x - y).abs() < 1e-9, "{mode}: {x} vs {y}");
        }
        let report = object(&reference.json)?;
        assert!(!report.contains_key("gmres_hits"));
        let counts = object(report["phase_counters"])?;
        let fresh = counts["lu_factorizations"].parse::<u64>()?;
        let updates = counts["lu_refactorizations"].parse::<u64>()?;
        assert!(factors < fresh + updates);
        if mode == "full" {
            assert!(factors < fresh);
        } else {
            assert!(updates > fresh);
        }
    }
    Ok(())
}

#[test]
fn ax_keeps_explicit_sparse_mode_in_either_order() -> Result<()> {
    let ax = simulate("--preset ax --sparse-lu-mode stale-lu-gmres")?;
    let report = object(&ax.json)?;
    assert_eq!(report["tral_enabled"], "false");
    assert_eq!(report["sparse_lu_mode"], r#""stale-lu-gmres""#);
    assert!(report["gmres_hits"].parse::<u64>()? > 0);
    assert_eq!(ax, simulate("--sparse-lu-mode stale-lu-gmres --preset ax")?);
    Ok(())
}

#[test]
fn invalid_sparse_mode_is_usage_before_deck_load() {
    for options in [
        "--sparse-lu-mode bogus",
        "--sparse-lu-mode",
        "--sparse-lu-mode full --sparse-lu-mode cross-stage",
    ] {
        let err = run(options.split_whitespace().map(str::to_owned).collect()).unwrap_err();
        assert_eq!(crate::outcome::classify(&*err), crate::Exit::Usage);
        assert!(err.to_string().contains("--sparse-lu-mode"), "{err}");
    }
}
