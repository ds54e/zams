//! Public CLI checks against the sixteen-node Fourier solution and ideal loop gains.
use std::{
    f64::consts::TAU,
    process::{Command, Output},
};

fn cli(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("floquet")
        .args(args)
        .output()
        .unwrap()
}

fn report(run: Output) -> String {
    assert!(
        run.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    String::from_utf8(run.stdout).unwrap()
}

const CELL: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/examples/floquet_rc.sp");

#[test]
fn all_sixteen_rc_modes_match_the_expanded_ring() {
    let csv = report(cli(&[
        "--netlist",
        CELL,
        "--period",
        "1n",
        "--seam",
        "x3,x0",
    ]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 16);
    for j in 0..4 {
        let k = TAU * j as f64 / 4.;
        let mut rates = (0..4)
            .map(|i| (((TAU * i as f64 + k) / 4.).cos() - 2.) * 1e9)
            .collect::<Vec<_>>();
        rates.sort_by(|a, b| b.total_cmp(a));
        for (i, rate) in rates.into_iter().enumerate() {
            let fields: Vec<f64> = rows[4 * j + i]
                .split(',')
                .map(|s| s.parse().unwrap())
                .collect();
            assert_eq!((fields[0], fields[2]), (j as f64, (i + 1) as f64));
            assert!((fields[1] - k).abs() < 1e-10);
            assert!((fields[3] - (rate * 1e-9).exp()).abs() < 1e-4);
            assert!(fields[4].abs() < 1e-7);
            assert!((fields[5] / rate - 1.).abs() < 1e-4);
        }
    }
}

#[test]
fn rejects_invalid_cells_seams_and_sweeps() {
    for (seam, cells) in [
        ("x5,x0", "4"),
        ("x2,x0", "4"), // connected only through the other two nodes
        ("x0,0", "4"),
        ("x0,X0", "4"),
        ("x3,x0", "0"),
    ] {
        let run = cli(&[
            "--netlist",
            CELL,
            "--period",
            "1n",
            "--seam",
            seam,
            "--cells",
            cells,
        ]);
        assert!(!run.status.success() && run.stdout.is_empty());
    }
    for range in ["-1,250", "250,50", "0,NaN"] {
        assert!(!cli(&["dll", "--current-range", range]).status.success());
    }
}

#[test]
fn options_can_precede_the_floquet_mode() {
    let output = report(cli(&["--current-range", "50,250", "dll"]));
    assert!(output.contains("floquet_threshold_uA="), "{output}");
    // A mode spelling used as an option value is still an operand.
    let deck = cli(&["--netlist", "ring"]);
    assert!(String::from_utf8_lossy(&deck.stderr).contains("missing --period"));
}

#[test]
fn sv_loop_thresholds_match_transient_and_sampled_filter_theory() {
    // With g = I*T/C in V and normalized tuning slopes, the DLL multiplier
    // is 1-g. The PLL's characteristic polynomial at -1 is 4-3g.
    for (mode, expected) in [("cp-pll", 400. / 3.), ("dll", 200.)] {
        let report = report(cli(&[mode, "--current-range", "60,260"]));
        let field = |name: &str| -> f64 {
            report
                .split_whitespace()
                .find_map(|s| s.strip_prefix(name))
                .unwrap()
                .parse()
                .unwrap()
        };
        let predicted = field("floquet_threshold_uA=");
        let measured = field("transient_threshold_uA=");
        assert!(
            (predicted / expected - 1.).abs() < 0.005 && (predicted / measured - 1.).abs() <= 0.05
        );
        assert!(field("worst_relative_error=") <= 0.05);
        assert!(!cli(&[mode, "--current-range", "60,80"]).status.success());
    }
}

#[test]
#[ignore = "requires third_party/osdi for PSP103 and ngspice-47"]
fn full_ring_transient_resolves_decay_and_growth() {
    let csv = report(cli(&["ring"]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 8);
    for (i, row) in rows.iter().enumerate() {
        let f: Vec<_> = row.split(',').collect();
        assert_eq!(&f[1..3], ["4", "16"]);
        assert_eq!(f[3].parse::<usize>().unwrap(), i % 4);
        let measured: f64 = f[6].parse().unwrap();
        assert!((f[5].parse::<f64>().unwrap() / measured - 1.).abs() <= 0.05);
        if i < 4 {
            assert!(measured < 0.);
        }
        if i == 6 {
            assert!(measured > 0.);
        }
    }
}

#[test]
fn pll_escape_at_high_current_still_brackets_lock_loss() {
    // At 2 mA the second feedback period escapes. At 1 A even
    // the one-period finite difference can lose the feedback edge.
    for range in ["60,2000", "60,1000000"] {
        let text = report(cli(&["cp-pll", "--current-range", range]));
        assert!(text.contains("floquet_threshold_uA=133."), "{text}");
        assert!(text.contains("transient_threshold_uA="));
    }
}

#[test]
fn wide_current_brackets_converge_within_the_trial_limit() {
    // A linear bisection from this upper bound would still be above
    // 1e60 uA after 64 trials. The physical thresholds remain unchanged.
    for (mode, threshold) in [("cp-pll", 400. / 3.), ("dll", 200.)] {
        let text = report(cli(&[mode, "--current-range", "60,1e80"]));
        for field in ["floquet_threshold_uA=", "transient_threshold_uA="] {
            let value: f64 = text
                .split_whitespace()
                .find_map(|s| s.strip_prefix(field))
                .unwrap()
                .parse()
                .unwrap();
            assert!((value / threshold - 1.).abs() < 0.005, "{text}");
        }
        for range in ["1e6,1e80", "60,1e999", "60,NaN"] {
            let out = cli(&[mode, "--current-range", range]);
            assert_eq!(out.status.code(), Some(1), "{out:?}");
            assert!(out.stdout.is_empty());
            assert!(String::from_utf8_lossy(&out.stderr).contains("current"));
        }
    }
}
