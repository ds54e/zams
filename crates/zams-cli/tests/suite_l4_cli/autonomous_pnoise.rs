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
fn ranked_shooting_noise_tracks_a_fast_input_pole() {
    // The input RC settles in 2 ps, over 200 times within one tank period.
    let deck = "LC oscillator with filtered feedback
Vdd vdd 0 1.2
L1 vdd tank 5n
L2 vdd n 5n
C1 tank 0 1p
C2 n 0 1p
R1 tank vdd 800
R2 n vdd 800
Ik 0 tank dc 0 pwl(0 0 10p 1m 100p 1m 120p 0)
R0 tank b 50
C0 b 0 40f
R3 n bn 50
C3 bn 0 40f
B1 tank n I={-3m*v(b,bn)+1m*v(b,bn)**3}
.tran 5p 60n
.end";
    let dir = crate::test_dir::create("ranked-osc");
    let file = dir.join("tank.sp");
    std::fs::write(&file, deck).unwrap();
    let solve = |args: &[&str]| {
        let out = run(
            file.to_str().unwrap(),
            &[&["--frequency", "1meg"][..], args].concat(),
        );
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let ranked = solve(&[]);
    let total = solve(&["--top-k", "0"]);
    std::fs::remove_dir_all(dir).unwrap();
    let reference: Vec<_> = total.lines().nth(1).unwrap().split(',').collect();
    // Independent 15-harmonic HB gives -128.34674 dBc/Hz.
    assert!((reference[1].parse::<f64>().unwrap() + 128.34674).abs() < 0.002);
    let mut parts = std::collections::BTreeMap::new();
    for line in ranked.lines().skip(1) {
        let row: Vec<_> = line.split(',').collect();
        assert_eq!(row[..5], reference[..5]);
        parts.insert(row[6].trim_matches('"'), row[7].parse::<f64>().unwrap());
    }
    assert_eq!(parts.len(), 4);
    let variance = reference[4].parse::<f64>().unwrap().powi(2);
    assert!((parts.values().sum::<f64>() / variance - 1.).abs() < 1e-12);
    for (a, b) in [("r1", "r2"), ("r0", "r3")] {
        assert!((parts[a] / parts[b] - 1.).abs() < 1e-5);
    }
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
    let bundle = zams_api::clean_canonicalize(&bundle).unwrap();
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

#[test]
fn bjt_shot_noise_crossings_preserve_phase_noise_and_rankings() {
    // At 3 kOhm the collector current reverses briefly, reaching -2.1 mA.
    // The reference is an independent time-domain phase sensitivity integral.
    let dir = crate::test_dir::create("colpitts");
    let file = dir.join("colpitts.sp");
    let solve = |rp: &str, k: &str| {
        let deck = format!(
            "BJT Colpitts oscillator
Vcc vcc 0 5
L1 vcc tank 50n
Rp vcc tank {rp}
C1 tank e 10p
C2 e 0 40p
Q1 tank b e qn
Vb b 0 1.6
Re e 0 1k
Ik 0 tank PWL(0 0 1n 1m 3n 1m 4n 0)
.model qn npn is=1e-16 bf=120 rb=30 re=1 rc=5 cje=0.2p cjc=0.1p tf=10p vaf=60
.tran 20p 2u
.end"
        );
        std::fs::write(&file, deck).unwrap();
        let out = run(
            file.to_str().unwrap(),
            &["--frequency", "100k", "--top-k", k],
        );
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let total = solve("3k", "0");
    let ranked = solve("3k", "3");
    let high = solve("5k", "0");
    std::fs::remove_dir_all(dir).unwrap();
    let reference: Vec<_> = total.lines().nth(1).unwrap().split(',').collect();
    assert!((reference[1].parse::<f64>().unwrap() + 127.25).abs() < 0.03);
    let mut parts = std::collections::BTreeMap::new();
    for line in ranked.lines().skip(1) {
        let cells: Vec<_> = line.split(',').collect();
        assert_eq!(cells[..5], reference[..5]);
        parts.insert(cells[6].trim_matches('"'), cells[7].parse::<f64>().unwrap());
    }
    let variance = reference[4].parse::<f64>().unwrap().powi(2);
    assert_eq!(parts.len(), 3);
    assert!(parts["q1"] / variance > 0.95);
    assert!((parts.values().sum::<f64>() / variance - 1.).abs() < 1e-12);
    // Deeper saturation needs another grid refinement. Compare with osc.
    let level = high.lines().nth(1).unwrap().split(',').nth(1).unwrap();
    assert!((level.parse::<f64>().unwrap() + 125.53).abs() < 0.05);
}

#[test]
fn high_impedance_tank_phase_noise_survives_mesh_refinement() {
    let path =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("hiz-{}.sp", std::process::id()));
    // A^2 = (6u - 1/R)/(0.75 * 3u), L = kT / (R * (C A 2pi df)^2).
    let r = 220e3;
    let amplitude = ((6e-6_f64 - 1. / r) / (0.75 * 3e-6)).sqrt();
    let expected =
        10. * (1.380649e-23 * 300.15 / (r * (22e-12 * amplitude * TAU * 1e3).powi(2))).log10();
    for step in ["2n", "1n"] {
        let deck = format!(
            "High impedance LC oscillator
L1 tank 0 1m
C1 tank 0 22p
R1 tank 0 220k
B1 tank 0 I='-6u*V(tank)+3u*V(tank)*V(tank)*V(tank)'
Ik tank 0 PWL(0 0 0.1u 10u 0.3u 10u 0.35u 0)
.tran {step} 200u
.end
"
        );
        std::fs::write(&path, deck).unwrap();
        let output = run(path.to_str().unwrap(), &["--frequency", "1k"]);
        std::fs::remove_file(&path).unwrap();
        assert!(output.status.success(), "{output:?}");
        let csv = String::from_utf8(output.stdout).unwrap();
        let level: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        assert!(
            (level - expected).abs() < 0.02,
            "{step}: {level} vs {expected}"
        );
    }
}

#[test]
fn phase_noise_resolves_the_comparator_even_when_the_tank_waveform_converges() {
    let path = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("comparator-{}.sp", std::process::id()));
    // A = 4 I R / pi. Integrating gm^2 over the two zero crossings
    // (integral of sech^4 = 4/3) gives about -122.6 dBc/Hz at 1 kHz.
    for (range, step, expected) in [
        ("10m", "2n", -122.6),
        ("10m", "1n", -122.6),
        ("100m", "1n", -132.1),
    ] {
        let deck = format!(
            "LC oscillator with noisy comparator
L1 tank 0 1u
C1 tank 0 1n
R1 tank 0 2k
Rn tank b 1k
B1 0 tank I='1m*tanh(v(b)/{range})'
I0 tank 0 PWL(0 0 1n 1m 50n 1m 51n 0)
.tran {step} 60u
.end
"
        );
        std::fs::write(&path, deck).unwrap();
        let output = run(
            path.to_str().unwrap(),
            &["--frequency", "1k", "--top-k", "0"],
        );
        std::fs::remove_file(&path).unwrap();
        assert!(output.status.success(), "{output:?}");
        let csv = String::from_utf8(output.stdout).unwrap();
        let level: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        assert!(
            (level - expected).abs() < 0.35,
            "{range}, {step}: {level} vs {expected}"
        );
    }
}
