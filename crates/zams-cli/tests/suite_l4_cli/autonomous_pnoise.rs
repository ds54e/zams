use std::{
    f64::consts::TAU,
    path::Path,
    process::{Command, Output},
};

fn run(deck: &str, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["pss", "--pnoise", "--autonomous", "--netlist"])
        .arg(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/analysis")
                .join(deck),
        )
        .args(["--probe", "v(tank)"])
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn leeson_rlc_and_ranked_period_variance() {
    let output = run(
        "leeson_rlc.sp",
        &["--frequency", "10k,100k,1meg", "--top-k", "2"],
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let csv = String::from_utf8(output.stdout).unwrap();
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some("offset_hz,l_dbc_per_hz,f0_hz,diffusion_s,sigma_dT_s,rank,device,period_variance_s2,coverage,others_variance_s2")
    );
    let kt = 1.380649e-23 * 300.15;
    let (c, r, a) = (200e-12_f64, 4e3, 0.7);
    let carrier = 1. / (TAU * (50e-9 * c).sqrt());
    for df in [1e4, 1e5, 1e6] {
        let exact = 10. * (kt / (r * (c * a * TAU * df).powi(2))).log10();
        for (rank, device, fraction) in [("1", "\"rloss\"", 2. / 3.), ("2", "\"rtrim\"", 1. / 3.)] {
            let row: Vec<_> = lines.next().unwrap().split(',').collect();
            let number = |i: usize| row[i].parse::<f64>().unwrap();
            assert_eq!(number(0), df);
            assert!(
                (number(1) - exact).abs() <= 0.1,
                "{} vs {exact} dBc/Hz",
                row[1]
            );
            assert!((number(2) / carrier - 1.).abs() < 0.001);
            assert!((number(4).powi(2) * number(2) / number(3) - 1.).abs() < 1e-12);
            assert_eq!((row[5], row[6]), (rank, device));
            assert!((number(7) / number(4).powi(2) - fraction).abs() < 1e-6);
            assert_eq!(number(9).to_bits(), 0.0_f64.to_bits());
        }
    }
    assert_eq!(lines.next(), None);
    let output = run("leeson_rlc.sp", &["--frequency", "0", "--top-k", "1"]);
    assert!(output.status.success());
    let csv = String::from_utf8(output.stdout).unwrap();
    assert_eq!(csv.lines().count(), 2);
    assert!(csv.contains("\"rloss\""));
    let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    let rate = row[2].parse::<f64>().unwrap().powi(2) * row[3].parse::<f64>().unwrap();
    assert!((row[8].parse::<f64>().unwrap() - 2. / 3.).abs() < 1e-6);
    assert!((row[9].parse::<f64>().unwrap() / row[7].parse::<f64>().unwrap() - 0.5).abs() < 1e-6);
    let peak = -10. * (std::f64::consts::PI.powi(2) * rate).log10();
    assert!((row[1].parse::<f64>().unwrap() - peak).abs() < 1e-10);
}

#[test]
fn zero_diffusion_has_zero_jitter_and_no_ranked_devices() {
    // Only the disconnected, clamped resistor remains noisy.
    let deck = include_str!("../analysis/leeson_rlc.sp")
        .lines()
        .filter(|line| {
            !line.starts_with("Rloss") && !line.starts_with("Rtrim") && !line.starts_with("Gcancel")
        })
        .collect::<Vec<_>>()
        .join("\n");
    let path =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("quiet-{}.sp", std::process::id()));
    std::fs::write(&path, deck).unwrap();
    let output = run(path.to_str().unwrap(), &["--frequency", "1k"]);
    std::fs::remove_file(path).unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let csv = String::from_utf8(output.stdout).unwrap();
    let row: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(row[1].parse::<f64>().unwrap(), f64::NEG_INFINITY);
    assert_eq!(row[4].parse::<f64>().unwrap(), 0.);
    assert_eq!(&row[5..8], &["", "", ""]);
    assert_eq!(row[8].parse::<f64>().unwrap(), 1.);
    assert_eq!(row[9].parse::<f64>().unwrap().to_bits(), 0.0_f64.to_bits());
}

#[test]
fn rejects_flicker_and_invalid_options() {
    for (args, reason) in [
        (vec!["--frequency", "1k", "--top-k", "0"], "1/f"),
        (
            vec!["--frequency", "1k", "--white-only"],
            "unknown option --white-only",
        ),
        (vec!["--frequency", "-1"], "nonnegative"),
        (
            vec!["--frequency", "1k", "--readout", "sampled"],
            "--readout",
        ),
    ] {
        let output = run("pnoise_flicker.sp", &args);
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(reason),
            "{output:?}"
        );
    }
}

#[test]
fn psp103_ranks_white_devices_and_rejects_nonzero_flicker() {
    use std::{fs, path::PathBuf};
    let explicit = zams_cli::env_compat::OSDI_DIR.get();
    let bundle = explicit
        .as_ref()
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi"));
    if explicit.is_none() && !bundle.try_exists().unwrap() {
        return;
    }
    let bundle = bundle.canonicalize().unwrap();
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("pnoise-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let stock = bundle.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod");
    let library = bundle.join("osdi/psp103.osdi");
    let deck = include_str!("../analysis/lc_vco.sp.in")
        .replace("@OSDI@", library.to_str().unwrap())
        .replace("@VCTRL@", "1.8")
        .replace("@CONTROL@", "");
    let run = |model: &Path, k| {
        let path = dir.join("lc.sp");
        fs::write(&path, deck.replace("@MODEL@", model.to_str().unwrap())).unwrap();
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["pss", "--pnoise", "--autonomous", "--netlist"])
            .arg(path)
            .args(["--probe", "v(x)", "--frequency", "1meg", "--top-k", k])
            .output()
            .unwrap()
    };
    let rejected = run(&stock, "0");
    assert!(!rejected.status.success());
    assert!(
        String::from_utf8_lossy(&rejected.stderr).contains("1/f"),
        "{rejected:?}"
    );
    // Leave the PSP103 descriptor and its white sources intact. Only the
    // geometry coefficients for number/mobility fluctuation noise change.
    let content = fs::read_to_string(stock).unwrap();
    let mut white = String::new();
    for line in content.lines() {
        for token in line.split_whitespace() {
            match token.split_once('=') {
                Some((
                    key @ ("nfalw" | "nfblw" | "nfclw" | "nfaedgelw" | "nfbedgelw" | "nfcedgelw"),
                    _,
                )) => {
                    white.push_str(key);
                    white.push_str("=0");
                }
                _ => white.push_str(token),
            }
            white.push(' ');
        }
        white.push('\n');
    }
    let model = dir.join("white.mod");
    fs::write(&model, white).unwrap();
    let output = run(&model, "20");
    fs::remove_dir_all(dir).unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let csv = String::from_utf8(output.stdout).unwrap();
    let mut total = 0.;
    let mut previous = f64::INFINITY;
    let mut sum = 0.;
    let mut names = std::collections::BTreeSet::new();
    for row in csv.lines().skip(1) {
        let cells: Vec<_> = row.split(',').collect();
        total = cells[4].parse::<f64>().unwrap().powi(2);
        assert!(names.insert(cells[6].trim_matches('"')));
        let value = cells[7].parse::<f64>().unwrap();
        assert!(value <= previous && value > 0.);
        previous = value;
        sum += value;
    }
    assert_eq!(
        names,
        ["dx", "dy", "nnx", "nny", "npx", "npy", "rloss"].into()
    );
    assert!((sum / total - 1.).abs() < 1e-5, "{sum:e} vs {total:e}");
}
