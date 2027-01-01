use super::{column, profile_ms, success, xezim, Bench};

#[test]
fn buck_ldo_pulse_skipping_regulates_through_a_load_step() {
    let fixture = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/cosim/pmic/buck_ldo");
    let b = Bench::new();
    let mut backends = vec![("icarus", "iverilog".into())];
    backends.extend(xezim::binary().map(|bin| ("xezim", bin)));
    for (backend, bin) in backends {
        let stdout = success(b.run(&[
            "cosim",
            "--netlist",
            &format!("{fixture}.sp"),
            "--sv",
            &format!("{fixture}.sv"),
            "--top",
            "buck_control",
            "--connect",
            &format!("{fixture}.json"),
            "--digital-backend",
            backend,
            "--digital-bin",
            bin.to_str().unwrap(),
            "--wave-grid",
            "uniform",
            "--threads",
            "1",
            "--max-step",
            "20n",
            "--errpreset",
            "liberal",
            "--profile",
            "--wave-out",
            &format!("{backend}.zwf"),
            "--event-log",
            &format!("{backend}.events"),
        ]));
        profile_ms(&stdout);
        for expected in [
            "ipc_exchanges=324",
            "mesh_evictions=0",
            "committed_trajectory_hash=9b9fa6b693c018fd",
            "event_log_hash=c499bf20395f7dfd",
        ] {
            assert!(stdout.lines().any(|line| line == expected), "{stdout}");
        }
        let waste: usize = stdout
            .lines()
            .find_map(|line| line.strip_prefix("wasted_steps="))
            .unwrap()
            .parse()
            .unwrap();
        assert!(waste <= 9_600, "{stdout}");
        println!("{backend}\n{stdout}");
        if backend == "xezim" {
            for ext in ["events", "zwf"] {
                assert!(
                    b.bytes(&format!("icarus.{ext}")) == b.bytes(&format!("xezim.{ext}")),
                    "{ext} differs between PMIC backends"
                );
            }
        }
    }

    let mut wave = b.wave("icarus.zwf");
    let times = column(&mut wave, "time_s");
    let buck = column(&mut wave, "v(buck)");
    let ldo = column(&mut wave, "v(ldo)");
    let sense = column(&mut wave, "d(above_target)");
    let gate = column(&mut wave, "d(high_side)");
    assert_eq!(times.len(), 2001);
    let mut skipped = 0;
    for (row, &t) in times.iter().enumerate() {
        // 50 ns recording grid. At 150 ns into each cycle the SV samples the
        // hysteretic receiver and either starts a pulse or skips the cycle.
        assert!((t - row as f64 * 50e-9).abs() < 1e-18);
        if row % 10 == 3 {
            assert_eq!(gate[row], 1. - sense[row], "pulse decision at {t:e}");
            skipped += usize::from(gate[row] == 0.);
        }
        if t >= 20e-6 {
            assert!(
                (1.40..1.70).contains(&buck[row]),
                "buck={} at {t:e}",
                buck[row]
            );
        }
        // In regulation the pass element's 1 A/V times (1.2 - Vout)
        // balances Vout / 240 ohms plus the switched current sink.
        let load = if (20e-6..39e-6).contains(&t) || t > 75e-6 {
            0.
        } else if (45e-6..69e-6).contains(&t) {
            0.020
        } else {
            continue;
        };
        let expected = (1.2 - load) / (1. + 1. / 240.);
        assert!(
            (ldo[row] - expected).abs() < 1e-3,
            "ldo={} at {t:e}",
            ldo[row]
        );
    }
    assert!(
        (1..200).contains(&skipped),
        "skipped {skipped} of 200 cycles"
    );
}

#[test]
fn adaptive_pmic_checks_behavioral_load_without_mesh_evictions() {
    let b = Bench::new();
    let fixture = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/cosim/pmic/buck_ldo");
    b.put(
        "load.sp",
        &include_str!("pmic/buck_ldo.sp")
            .replace("Rload ldo 0 240", "Rload ldo 0 r='240+abs(v(ldo)-1.2)'"),
    );
    b.put(
        "map.json",
        &include_str!("pmic/buck_ldo.json").replace("50000", "1"),
    );
    let stdout = success(b.run(&[
        "cosim",
        "--netlist",
        "load.sp",
        "--sv",
        &format!("{fixture}.sv"),
        "--top",
        "buck_control",
        "--connect",
        "map.json",
        "--threads",
        "1",
        "--max-step",
        "20n",
        "--errpreset",
        "liberal",
    ]));
    assert!(
        stdout.lines().any(|line| line == "mesh_evictions=0"),
        "{stdout}"
    );
    let peak: usize = stdout
        .lines()
        .find_map(|s| s.strip_prefix("peak_history="))
        .unwrap()
        .parse()
        .unwrap();
    // One reservation holds at most 256 accepted steps plus its seal anchors.
    assert!((2..=260).contains(&peak), "{stdout}");
    let mut wave = b.wave("cosim.zwf");
    let times = column(&mut wave, "time_s");
    assert!(times.len() < 100_000);
    assert_eq!(times[0], 0.);
    assert_eq!(*times.last().unwrap(), 100_000_000. * 1e-12);
    assert!((column(&mut wave, "v(ldo)").last().unwrap() - 1.2 / (1. + 1. / 240.)).abs() < 1e-3);
}
