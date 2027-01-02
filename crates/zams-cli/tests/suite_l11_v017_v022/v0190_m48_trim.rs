//! Cold oscillator sweeps, independent numerical oracles and output invariants.
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    f64::consts::{LN_2, TAU},
    fs,
    path::PathBuf,
    process::{Command, Output},
};
use zams_solve::{
    AutoHb, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node, GROUND,
};

struct Bench(PathBuf);
impl Bench {
    fn new(deck: &str) -> Self {
        let b = Self(test_dir::create("zams-m48"));
        b.write("case.sp", deck);
        b
    }
    fn write(&self, name: &str, contents: &str) {
        fs::write(self.0.join(name), contents).unwrap()
    }
    fn run(&self, args: &[&str], threads: &str) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .args(args)
            .args(["--threads", threads]);
        if args[0] != "study" {
            cmd.args(["--netlist", "case.sp"]);
        }
        cmd.output().unwrap()
    }
    fn ok(&self, args: &[&str]) -> String {
        success(self.run(args, "1"))
    }
    fn replay(&self, args: &[&str]) -> String {
        let reference = self.ok(args);
        for threads in ["2", "7", "20"] {
            assert_eq!(
                success(self.run(args, threads)),
                reference,
                "threads={threads}"
            )
        }
        reference
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn success(out: Output) -> String {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}
fn num(row: &str, i: usize) -> f64 {
    row.split(',').nth(i).unwrap().parse().unwrap()
}
fn close(x: f64, y: f64, tol: f64) {
    assert!((x / y - 1.).abs() <= tol, "{x:e} vs {y:e} (rtol {tol:e})")
}

fn field(csv: &str, name: &str) -> f64 {
    let mut lines = csv.lines();
    let index = lines
        .next()
        .unwrap()
        .split(',')
        .position(|s| s == name)
        .unwrap();
    num(lines.next().unwrap(), index)
}

fn oscillator_yield(b: &Bench, fund: &str, probe: &str, runs: usize) -> String {
    let report = b.ok(&[
        "mc",
        "--autonomous",
        "--fund",
        fund,
        "--harmonics",
        "15",
        "--probe",
        probe,
        "--runs",
        &runs.to_string(),
        "--seed",
        "1",
        "--report",
        "summary",
    ]);
    assert_eq!(field(&report, "osc_ok_count"), runs as f64, "{report}");
    assert_eq!(field(&report, "solver_failures"), 0.);
    assert_eq!(field(&report, "yield"), 1.);
    report
}

#[test]
fn wide_band_resolves_both_crystal_crossings_in_one_scan_step() {
    let deck = "10 MHz Pierce oscillator
.param k=400u c1={agauss(12p,2p,1)} c2={agauss(12p,2p,1)}
Vdd vdd 0 1.8
Rb vdd d 20k
B1 d 0 i='{k}*pow(0.1*ln(1+exp((v(g)-0.5)/0.1)),2)'
Rf d g 100k
C1 g 0 {c1}
C2 d 0 {c2}
Lm g m1 10m
Rm m1 m2 30
Cm m2 d 25.33f
C0 g d 2p
.end";
    let b = Bench::new(deck);
    let common = [
        "--autonomous",
        "--fund",
        "10meg",
        "--probe",
        "v(g,d)",
        "--harmonics",
        "31",
        "--report",
        "summary",
    ];
    let mut mc = vec!["mc", "--runs", "8", "--seed", "1"];
    mc.extend(common);
    let wide = b.ok(&mc);
    assert_eq!(field(&wide, "osc_ok_count"), 8.);
    assert_eq!(field(&wide, "yield"), 1.);
    let mut narrow = mc.clone();
    narrow.extend(["--band", "9.95meg,10.05meg"]);
    close(
        field(&wide, "f0_hz_mean"),
        field(&b.ok(&narrow), "f0_hz_mean"),
        1e-9,
    );

    let dead = Bench::new(&deck.replace("400u", "20u")).ok(&mc);
    assert_eq!(field(&dead, "osc_no_start_count"), 8.);
    assert_eq!(field(&dead, "yield"), 0.);

    let nominal = Bench::new(&deck.replace("{agauss(12p,2p,1)}", "12p"));
    // The wider interval needs more than one subdivision. Compare with
    // the independent motional-arm solve (--resonator Lm,Rm,Cm).
    for band in ["9meg,11meg", "8meg,12meg"] {
        let mut hb = vec!["hb", "--band", band];
        hb.extend(common);
        let report = nominal.ok(&hb);
        let (_, values) = report.split_once("\"v(g,d)\",").unwrap();
        close(num(values, 0), 10.015946e6, 1e-6);
    }
}

#[test]
fn targeted_oscillator_search_recovers_differential_startup() {
    let b = Bench::new(include_str!(
        "../../../../tests/fixtures/issues/1216/pair.sp"
    ));
    let hb = b.ok(&[
        "hb",
        "--autonomous",
        "--fund",
        "1.12g",
        "--band",
        "1g,1.25g",
        "--harmonics",
        "15",
        "--probe",
        "v(a)",
        "--report",
        "summary",
    ]);
    close(field(&hb, "fundamental_hz"), 1.124e9, 1e-5);
    close(field(&hb, "amplitude"), 1.4776, 1e-4);
    assert_eq!(field(&hb, "phase_deg"), 0.);
    let single = oscillator_yield(&b, "1.12g", "v(a)", 6);
    let pair = oscillator_yield(&b, "1.12g", "v(a,b)", 6);
    close(
        field(&single, "f0_hz_mean"),
        field(&pair, "f0_hz_mean"),
        1e-9,
    );
    close(
        2. * field(&single, "amplitude_v_mean"),
        field(&pair, "amplitude_v_mean"),
        0.01,
    );
}

#[test]
fn unresolved_differential_retry_is_not_a_nonstarting_die() {
    let deck =
        include_str!("../../../../tests/fixtures/issues/1216/pair.sp").replace("g=1.5m", "g=3m");
    let b = Bench::new(&deck);
    let args = ["--autonomous", "--fund", "1.12g", "--probe", "v(a)"];
    let too_few = b.run(
        &[
            &["mc"][..],
            &args,
            &[
                "--harmonics",
                "9",
                "--runs",
                "1",
                "--seed",
                "1",
                "--report",
                "summary",
            ],
        ]
        .concat(),
        "1",
    );
    assert!(!too_few.status.success());
    let report = String::from_utf8(too_few.stdout).unwrap();
    assert_eq!(field(&report, "osc_no_start_count"), 0.);
    assert_eq!(field(&report, "solver_failures"), 1.);
    let spectrum = b.ok(&[
        &["hb"][..],
        &args,
        &["--harmonics", "11", "--report", "summary"],
    ]
    .concat());
    close(field(&spectrum, "fundamental_hz"), 1.11673e9, 1e-5);
}

#[test]
fn ring_search_checks_the_saturated_frequency_against_the_band() {
    let b = Bench::new(include_str!(
        "../../../../tests/fixtures/issues/1217/ring.sp"
    ));
    let args = [
        "hb",
        "--autonomous",
        "--fund",
        "284.7meg",
        "--harmonics",
        "15",
        "--probe",
        "v(a)",
        "--report",
        "summary",
    ];
    for band in [
        &[][..],
        &["--band", "200meg,400meg"],
        &["--fund-band", "200meg,400meg"],
    ] {
        let report = b.ok(&[&args[..], band].concat());
        close(field(&report, "fundamental_hz"), 284.718e6, 1e-5);
        close(field(&report, "amplitude"), 0.4834, 1e-4);
    }
    let report = oscillator_yield(&b, "284.7meg", "v(a)", 4);
    close(field(&report, "f0_hz_mean"), 283.424e6, 1e-5);
    // Exclude the saturated orbit, with the small-signal zero respectively
    // outside and inside the requested band.
    for band in ["210meg,250meg", "380meg,420meg"] {
        let outside = b.run(&[&args[..], &["--band", band]].concat(), "1");
        assert!(!outside.status.success() && outside.stdout.is_empty());
        assert!(String::from_utf8_lossy(&outside.stderr).contains("WrongMode"));
    }
}

#[test]
fn high_q_frequency_uncertainty_bounds_true_error_and_rejects_loose_orbit() {
    // Butterworth–Van Dyke crystal. A gain of 2.1 times loss also
    // damps the slow common charge mode at the large-signal solution.
    struct Cubic(Node, f64);
    impl DeviceEval for Cubic {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.0)
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let x = p.x[0];
            s.f[0] = self.1 * x * (-2.1 + 4. / 3. * x * x);
            s.jf[0] = self.1 * (-2.1 + 4. * x * x);
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let j = b.node("j");
    let x = b.node("x");
    let i = b.node("i");
    let ws = TAU * 10e6;
    let cm = 20e-15;
    let c0 = 2e-12;
    let lm = 1. / (ws * ws * cm);
    let rm = ws * lm / 1e5;
    let wp = ws * (1_f64 + cm / c0).sqrt();
    let loss = rm / (rm * rm + (wp * lm - 1. / (wp * cm)).powi(2));
    b.capacitor(j, GROUND, cm);
    b.capacitor(x, GROUND, c0);
    b.resistor(i, j, rm);
    b.inductor(x, i, lm);
    b.device(Box::new(Cubic(x, loss)));
    let c = b.build().unwrap();
    let solve = |harmonics| {
        c.harmonic_balance_auto(AutoHb {
            probe: (x, GROUND),
            frequency_band_hz: (9e6, 11e6),
            harmonics,
            initial_amplitude: 0.02,
        })
        .unwrap()
    };
    let mut orbit = solve(7);
    let reference = solve(31);
    let adj = c.hb_auto_adjoint(&orbit).unwrap();
    adj.check_frequency().unwrap();
    assert!((reference.frequency_hz - orbit.frequency_hz).abs() <= adj.df_unc_hz);
    assert!(adj.df_unc_hz <= orbit.frequency_hz * 1e-9_f64.min(1e-3 / adj.q_eff()));
    orbit.frequency_hz *= 1. + 1e-7;
    assert!(c
        .hb_auto_adjoint(&orbit)
        .and_then(|a| a.check_frequency())
        .is_err());
}

#[test]
fn dco_scan_flags_single_nonmonotonic_major_carry() {
    let b = Bench::new(BANK);
    let args = [
        "study",
        "pss",
        "--corner",
        "tt=case.sp",
        "--engine",
        "hb",
        "--trim",
        "dco",
        "--bits",
        "10",
        "--code-param",
        "code",
        "--band",
        "40meg,60meg",
    ];
    let report = b.ok(&[&args[..], &["--major-carry-only", "--json"]].concat());
    assert!(report.contains(r#""schema":"zams.result/3""#));
    assert!(report.contains(r#""rows":[["tt",0,"#), "{report}");
    assert!(report.contains(",null,null,"));
    let full = b.replay(&args);
    let rows: Vec<_> = full.lines().skip(1).collect();
    assert_eq!(rows.len(), 1024);
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(num(row, 1), i as f64);
        assert_eq!(row.ends_with(",true,false"), i == 512);
        assert!(row.ends_with(",false"));
        if i > 0 {
            close(
                num(row, 6) + 1.,
                (num(row, 2) - num(rows[i - 1], 2)) / num(row, 4),
                1e-12,
            );
            assert_eq!(num(row, 6) <= -1., i == 512);
        }
    }
    assert_eq!(num(rows[0], 7), 0.);
    assert_eq!(num(rows[1023], 7), 0.);
    let sparse = b.ok(&[&args[..], &["--major-carry-only"]].concat());
    assert!(sparse.lines().count() < 1025);
    assert!(sparse.lines().skip(1).all(|r| r.ends_with(",null")));
    assert!(sparse
        .lines()
        .any(|r| r.starts_with("tt,512,") && r.ends_with(",true,null")));
}

const QUADRATURE: &str = "quadrature LC oscillator
R1 a 0 500
L1 a 0 1u
C1 a 0 1n
B1 a 0 I=-4m*v(a)+2m*v(a)^3
R2 b 0 500
L2 b 0 1u
C2 b 0 1n
B2 b 0 I=-4m*v(b)+2m*v(b)^3
G1 a 0 b 0 0.6m
G2 b 0 a 0 -0.6m
Ik 0 a PWL(0 0 1n 10m 20n 10m 21n 0)
.tran 0.5n 40u
.end";

fn quadrature_mc(fund: &str) -> [&str; 12] {
    [
        "mc",
        "--autonomous",
        "--fund",
        fund,
        "--harmonics",
        "9",
        "--probe",
        "v(a)",
        "--runs",
        "2",
        "--seed",
        "1",
    ]
}

#[test]
fn autonomous_mc_checks_the_startup_branch_of_quadrature_tanks() {
    let b = Bench::new(QUADRATURE);
    let args = quadrature_mc("5.08meg");
    let rows = b.ok(&args);
    for workers in ["4", "8"] {
        assert_eq!(success(b.run(&args, workers)), rows);
    }
    for row in rows.lines().skip(1) {
        // Independent startup integration and cubic conductance balance.
        close(num(row, 2), 5.0796e6, 1e-4);
        close(num(row, 4), (4.0_f64 / 3.).sqrt(), 1e-4);
        assert_eq!(num(row, 6), 0.);
    }
    let report = b.ok(&[&args[..], &["--report", "summary"]].concat());
    assert_eq!(field(&report, "osc_ok_count"), 2.);
    assert_eq!(field(&report, "osc_squegging_count"), 0.);
    assert_eq!(field(&report, "yield"), 1.);

    // A startup window shorter than a cycle supplies no evidence for a die state.
    b.write("case.sp", &QUADRATURE.replace("40u", "20n"));
    let failed = b.run(&args, "1");
    assert!(!failed.status.success());
    assert!(String::from_utf8(failed.stdout)
        .unwrap()
        .contains(",failed,"));
}

#[test]
fn autonomous_mc_rejects_startup_in_the_opposite_quadrature_mode() {
    // Both branches lie inside the default band. The same kick still
    // selects 5.0796 MHz when we request the lower quadrature mode.
    let args = quadrature_mc("4.985meg");
    let b = Bench::new(&QUADRATURE.replace(".tran 0.5n 40u\n", ""));
    assert_eq!(field(&b.ok(&args), "osc_state"), 4.);

    b.write("case.sp", QUADRATURE);
    let summary = [&args[..], &["--report", "summary"]].concat();
    let report = b.ok(&summary);
    assert_eq!(field(&report, "osc_ok_count"), 0.);
    assert_eq!(field(&report, "osc_wrong_mode_count"), 2.);
    assert_eq!(field(&report, "solver_failures"), 0.);
    assert_eq!(field(&report, "yield"), 0.);
    let rows = b.ok(&args);
    for row in rows.lines().skip(1) {
        assert!(row.ends_with(",,,,,2"), "{row}");
    }
    for workers in ["4", "8"] {
        assert_eq!(success(b.run(&args, workers)), rows);
    }
}

#[test]
fn autonomous_mc_never_counts_nonoscillating_or_squegging_die_as_pass() {
    // Seed 42 sets the gain, resonant frequency and an independent
    // unstable z mode. The last die cannot be resolved at K=5.
    let b = Bench::new(DIES);
    let args = [
        "mc",
        "--analysis",
        "hb",
        "--autonomous",
        "--runs",
        "6",
        "--seed",
        "42",
        "--source",
        "Vdie",
        "--mean",
        "0",
        "--sigma",
        "1",
        "--max-swing",
        "1.5",
    ];
    let failed = |a: &[&str], n: &str| {
        let out = b.run(a, n);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("truncation"),
            "{out:?}"
        );
        String::from_utf8(out.stdout).unwrap()
    };
    let rows = failed(&args, "1");
    let summary = [
        &args[..],
        &["--spec", "osc_state < 5", "--spec", "f0_hz > 0"],
    ]
    .concat();
    let report = failed(&summary, "1");
    for n in ["2", "7", "20"] {
        assert_eq!(failed(&args, n), rows);
        assert_eq!(failed(&summary, n), report);
    }
    assert_eq!(rows.lines().count(), 7);
    for (row, state) in rows.lines().skip(1).zip(["3", "0", "2", "4", "1", ""]) {
        let v: Vec<_> = row.split(',').collect();
        assert_eq!(v[7], state);
        if state != "0" {
            assert_eq!(&v[3..7], ["", "", "", ""])
        }
        assert_eq!(v[2] == "failed", state.is_empty());
    }
    let mut lines = report.lines();
    let header = lines.next().unwrap();
    let values = lines.next().unwrap();
    let get = |name: &str| num(values, header.split(',').position(|s| s == name).unwrap());
    for key in [
        "osc_ok_count",
        "osc_no_start_count",
        "osc_wrong_mode_count",
        "osc_overdrive_count",
        "osc_squegging_count",
        "solver_failures",
        "passed",
        "spec_1_passed",
        "spec_2_passed",
    ] {
        assert_eq!(get(key), 1., "{key}")
    }
    assert_eq!(get("yield"), 1. / 6.);
}

#[test]
fn autonomous_flicker_topk_conserves_total_with_phase_silent_sources() {
    let b = Bench::new(REVERSAL);
    b.write("noise.va", SOURCES);
    let args = [
        "hb",
        "--pnoise",
        "1m,2m",
        "--flicker",
        "--typed-vams",
        "noise.va",
        "--top-k",
    ];
    let plain = b.ok(&[&args[..], &["0"]].concat());
    let ranked = b.replay(&[&args[..], &["256", "--raw-out", "out.raw", "--raw-ascii"]].concat());
    let raw = fs::read_to_string(b.0.join("out.raw")).unwrap();
    // With just the reversing junction the same product integration is
    // needed for the total diffusion coefficient and the sideband powers.
    let white = b.ok(&["hb", "--pnoise", "1m", "--top-k", "3"]);
    let row = white.lines().nth(1).unwrap();
    let sum = white.lines().skip(1).map(|r| num(r, 12)).sum::<f64>() + num(row, 13);
    close(sum, 2. * 10_f64.powf(num(row, 1) / 10.), 1e-8);
    assert!(raw.lines().any(|s| s.trim_end() == "No. Points: 2"));
    for total in plain.lines().skip(1) {
        let rows: Vec<_> = ranked
            .lines()
            .skip(1)
            .filter(|r| num(r, 0) == num(total, 0))
            .collect();
        assert!(rows.iter().all(|r| r.starts_with(total)));
        let sum = rows.iter().map(|s| num(s, 9)).sum::<f64>() + num(rows[0], 10);
        close(sum, num(total, 3), 1e-8);
        let power = |label: &str| {
            rows.iter()
                .filter(|r| r.split(',').nth(6).unwrap().trim_matches('"') == label)
                .map(|r| num(r, 9))
                .sum::<f64>()
        };
        // PPV_y=cos(theta). Clipping gives <cos^6>/2 = 5/32.
        let gain = (num(total, 2) / num(total, 0)).powi(2);
        close(power("clipped"), gain * 1e-20 * 5. / 32., 1e-7);
        close(power("flat"), gain * 1e-20, 1e-7);
        close(power("beta"), 2. * power("alpha"), 1e-10);
        assert!(power("drev") > 0.);
    }
}

#[test]
fn allan_and_flicker_jitter_match_closed_forms_and_reject_dc_band() {
    let b = Bench::new(TUNED);
    let white = b.replay(&["hb", "--pnoise", "1k", "--allan", "1m,1,10", "--top-k", "1"]);
    for row in white.lines().skip(1) {
        close(num(row, 9), (num(row, 3) / num(row, 8)).sqrt(), 1e-9);
        close(
            num(row, 14) + num(row, 15),
            2. * 10_f64.powf(num(row, 1) / 10.),
            1e-8,
        );
    }
    b.write("case.sp", CIRCLE);
    b.write("noise.va", ONE);
    let args = [
        "hb",
        "--pnoise",
        "1m",
        "--flicker",
        "--typed-vams",
        "noise.va",
        "--allan",
        "1e10",
        "--jitter-band",
    ];
    let csv = b.replay(&[&args[..], &["1u,1m"]].concat());
    let row = csv.lines().nth(1).unwrap();
    // cos(theta)*(2+cos(theta)) has coefficients 1/2, 1, 1/4 at r=0,1,2.
    let h1 = 1e-20 / 4.;
    let f0 = 1. / TAU;
    let h0 = 2e-20 * (1. + 1. / 32.) / f0;
    close(num(row, 9), (2. * LN_2 * h1).sqrt(), 1e-6);
    let step = 1000_f64.ln() / 32768.;
    let variance: f64 = (0..32768)
        .map(|i| {
            let f = 1e-6 * ((i as f64 + 0.5) * step).exp();
            step * f
                * f0
                * f0
                * (h1 / f.powi(3)
                    + h0 / (f * f + (std::f64::consts::PI * f0 * f0 * h0 / 2.).powi(2)))
        })
        .sum();
    close(num(row, 7), variance.sqrt() / (TAU * f0), 1e-6);
    let bad = b.run(&[&args[..], &["0,1m"]].concat(), "1");
    assert!(!bad.status.success() && bad.stdout.is_empty());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("LO > 0"));
    let large = b.run(&[&args[..], &["1p,1m"]].concat(), "1");
    assert!(!large.status.success() && large.stdout.is_empty());
    assert!(String::from_utf8_lossy(&large.stderr).contains("0.1 rad^2"));
    let short = b.run(&[&args[..7], &["1"]].concat(), "1");
    assert!(!short.status.success() && short.stdout.is_empty());
    assert!(String::from_utf8_lossy(&short.stderr).contains("tau*f0"));
}

#[test]
fn vcxo_low_offset_pm_and_ppv_agree_with_adjoint() {
    let b = Bench::new(TUNED);
    let curve = b.replay(&[
        "study",
        "pss",
        "--corner",
        "tt=case.sp",
        "--engine",
        "hb",
        "--trim",
        "vcxo",
        "--source",
        "Vtune",
        "--vctrl",
        "0.03,0.04,0.05",
    ]);
    let center = curve.lines().nth(2).unwrap();
    close(num(center, 3), num(center, 5), 0.01);
    close(num(center, 4), 1e6 * num(center, 3) / num(center, 2), 1e-12);
    let xf = b.replay(&[
        "hb",
        "--pxf",
        "100k,10k,1k",
        "--source",
        "Vtune",
        "--ppv-out",
        "ppv.csv",
    ]);
    close(
        num(xf.lines().last().unwrap(), 10),
        num(center, 3).abs(),
        1e-3,
    );
    let ppv = fs::read_to_string(b.0.join("ppv.csv")).unwrap();
    assert_eq!(ppv.lines().next(), Some("theta_rad,row,ppv,omega0_ppv"));
    for row in ppv.lines().skip(1) {
        assert_eq!(num(row, 3), TAU * num(center, 2) * num(row, 2))
    }
}

#[test]
fn ppv_export_reports_artifact_and_output_errors() {
    let b = Bench::new(TUNED);
    let export = |path| b.run(&["hb", "--ppv-out", path, "--json"], "1");
    let report = success(export("ppv.csv"));
    assert!(report.contains(r#""schema":"zams.result/3""#));
    assert!(report.contains(r#""artifacts":[{"path":"#));
    assert!(report.contains("ppv.csv"));
    let failed = export(".");
    assert_eq!(failed.status.code(), Some(6), "{failed:?}");
    assert!(String::from_utf8_lossy(&failed.stdout).contains(r#""exit_code":6"#));
}

const BANK: &str = r#"tank
.param code=0
L1 x 0 50n
C1 x 0 {200p/(1+1e-5*(code-2*floor(code/512)))^2}
B1 x 0 I=-0.0001*v(x)+0.000133333333333333*v(x)^3
.hb auto 50meg 5 v(x)
.end
"#;

const DIES: &str = r#"osc
Vdie d 0 0
C1 x 0 1
L1 x fb 1
Bspring fb 0 V=-(0.01+0.5*(1+tanh(50*(v(d)-1))))*v(x)
B1 x 0 I=(-0.002*tanh(100*(v(d)+1))-0.1*(1-tanh(40*(v(d)+1.4))))*v(x)+0.00266666666666667*(0.625-0.375*tanh(50*v(d)))*v(x)^3
Cz z 0 1
Bz z 0 I=-0.1*tanh(100*(v(d)-0.48))*v(z)
.hb auto 0.16 5 v(x)
.end
"#;

const CIRCLE: &str = r#"circular
Cx x 0 1
Cy y 0 1
Bx x 0 I=0.2*v(x)*(v(x)*v(x)+v(y)*v(y)-1)+v(y)
By y 0 I=0.2*v(y)*(v(x)*v(x)+v(y)*v(y)-1)-v(x)
.hb auto 0.16 7 v(x)
.end
"#;

const TUNED: &str = r#"tank
Vtune tune 0 0.04
L1 tank fb 50n
Bspring fb 0 V=-v(tune)*v(tank)
C1 tank 0 200p
Rloss tank 0 1k
Blimit tank 0 I=-0.002*v(tank)+0.001333333333333*v(tank)^3
.hb auto 50meg 7 v(tank)
.end
"#;

const REVERSAL: &str = r#"circular
Cx x 0 1
Cy y 0 1
Bx x 0 I=0.2*v(x)*(v(x)*v(x)+v(y)*v(y)-1)+v(y)
By y 0 I=0.2*v(y)*(v(x)*v(x)+v(y)*v(y)-1)-v(x)
Drev x 0 rev
.model rev D(is=1e-10 n=50)
.hb auto 0.16 7 v(x)
.end
"#;

const SOURCES: &str = r#"module noisy(inout electrical x,y);
analog begin
 I(y) <+ white_noise(1e-20*pow(max(V(x),0),4),"clipped");
 I(y) <+ white_noise(2e-20,"flat");
 I(y) <+ flicker_noise(1e-23*(2+V(x))*(2+V(x)),1,"alpha");
 I(y) <+ flicker_noise(2e-23*(2+V(x))*(2+V(x)),1,"beta");
end endmodule
"#;

const ONE: &str = r#"module noisy(inout electrical x,y);
analog I(y) <+ flicker_noise(1e-20*(2+V(x))*(2+V(x)),1,"alpha");
endmodule
"#;

#[test]
fn tcxo_recovers_centered_fit_and_enforces_degrees_of_freedom() {
    let b = Bench::new(&BANK.replace("1e-5*(code-2*floor(code/512))", "1e-6*(temper-25)"));
    let args = [
        "study",
        "pss",
        "--corner",
        "tt=case.sp",
        "--engine",
        "hb",
        "--trim",
        "tcxo",
        "--ref-temp",
        "25",
        "--fit-order",
    ];
    let fit = |order, temps| [&args[..], &[order, "--temp", temps]].concat();
    let rows = b.replay(&fit("3", "-40,0,25,85,125"));
    assert_eq!(
        rows.lines().next(),
        Some("corner,temp_c,f0_hz,ppm,fit_ppm,residual_ppm,df_unc_hz")
    );
    for row in rows.lines().skip(1) {
        assert!((num(row, 3) - (num(row, 1) - 25.)).abs() < 1e-4);
        assert!(num(row, 5).abs() < 1e-7);
        assert!(num(row, 6) / num(row, 2) <= 1e-9);
    }
    for (order, temps) in [
        ("3", "-40,0,25,85"),
        ("2", "-40,25,25,125"),
        ("2", "-40,0,125,-0"),
    ] {
        let short = b.run(&fit(order, temps), "1");
        assert_eq!(short.status.code(), Some(2), "{short:?}");
        assert!(short.stdout.is_empty());
        assert!(String::from_utf8_lossy(&short.stderr).contains("order+2 distinct temperatures"));
    }
}

#[test]
fn autonomous_mc_separates_the_tank_search_from_the_output_probe() {
    let tank = "differential LC oscillator
.param mm=agauss(1,0.1,3)
Vcc vcc 0 2
L1 vcc a 1n
L2 b vcc 1n
R1 vcc a 300
R2 vcc b 300
Ca a b 200f
C1 a 0 1p
C2 b 0 1p
B1 a 0 I=1m*(1+tanh(v(b,a)*{4m*mm}/1m))
B2 b 0 I=1m*(1-tanh(v(b,a)*{4m*mm}/1m))
Ik a 0 PWL(0 0 10p 1m 50p 1m 60p 0)
.tran 2p 60n
.end";
    let check = |deck: &str, probe: &str, runs: &str, expected: f64| {
        let b = Bench::new(deck);
        let args = [
            "mc",
            "--autonomous",
            "--fund",
            "4.25g",
            "--harmonics",
            "31",
            "--probe",
            probe,
            "--runs",
            runs,
            "--seed",
            "42",
            "--report",
            "summary",
        ];
        let report = b.ok(&args);
        assert_eq!(success(b.run(&args, "4")), report);
        assert_eq!(field(&report, "solver_failures"), 0.);
        assert_eq!(field(&report, "unresolved"), 0.);
        assert_eq!(field(&report, "yield"), expected, "{report}");
        assert_eq!(
            field(&report, "osc_no_start_count"),
            (1. - expected) * field(&report, "trials")
        );
        report
    };
    let pair = check(tank, "v(a,b)", "6", 1.);
    for probe in ["v(a)", "v(b)"] {
        let side = check(tank, probe, "6", 1.);
        close(field(&side, "f0_hz_mean"), field(&pair, "f0_hz_mean"), 1e-9);
        close(
            2. * field(&side, "amplitude_v_mean"),
            field(&pair, "amplitude_v_mean"),
            1e-5,
        );
    }

    let buffered = tank.replace("4m*mm", "3m").replace(
        ".tran",
        "E1 bf 0 a 0 1\nRb bf obuf 50\nCb obuf 0 100f\n.tran",
    );
    let pin = check(&buffered, "v(obuf)", "3", 1.);
    close(field(&pin, "f0_hz_mean"), 4.25291e9, 1e-4);
    // Time-domain startup gives 0.666 V peak to peak after the buffer.
    close(field(&pin, "amplitude_v_mean"), 0.333, 0.005);
    // Below 1/(2R) the tank itself cannot start.
    check(&buffered.replace("{3m}", "{1m}"), "v(obuf)", "1", 0.);
}

#[test]
fn autonomous_mc_checks_the_buffered_output_tail_before_grading_swing() {
    // At K=9 the tank is resolved, but dropping the buffer's eleventh
    // harmonic lowers its swing from 4.83993 V to 4.83547 V.
    let b = Bench::new(
        "LC tank with nonlinear output buffer
R1 a 0 1k
L1 a 0 1n
C1 a 0 1p
B1 a 0 I=-2m*v(a)+1m*v(a)^3
Bbuf 0 out I=1m*v(a)^11
Rbuf out 0 1k
Cbuf out 0 1f
.end",
    );
    let run = |probe, order, threads| {
        b.run(
            &[
                "mc",
                "--autonomous",
                "--fund",
                "5.03g",
                "--harmonics",
                order,
                "--probe",
                probe,
                "--max-swing",
                "4.837",
                "--runs",
                "1",
                "--seed",
                "1",
                "--report",
                "summary",
            ],
            threads,
        )
    };
    let tank = success(run("v(a)", "9", "1"));
    assert_eq!(field(&tank, "yield"), 1.);
    let resolved = success(run("v(out)", "31", "1"));
    assert_eq!(field(&resolved, "osc_overdrive_count"), 1.);
    for threads in ["1", "4", "8"] {
        let coarse = run("v(out)", "9", threads);
        assert!(!coarse.status.success());
        let err = String::from_utf8_lossy(&coarse.stderr);
        assert!(err.contains("unresolved probe voltage tail"), "{err}");
        let report = String::from_utf8(coarse.stdout).unwrap();
        assert_eq!(field(&report, "solver_failures"), 1.);
        assert_eq!(field(&report, "amplitude_v_count"), 0.);
        assert_eq!(field(&report, "yield"), 0.);
    }
}
