use super::{json, Command, Deck};
use json::Json;

const MOS: &str = "Saturated MOS
.param vt=agauss(0.45,0.02,1)
Vgate gate 0 0.8
Vdd rail 0 1
R1 rail out 2k
.model nch nmos level=1 vto={vt} kp=100u lambda=0
M1 out gate 0 0 nch w=2u l=1u
.options gmin=1e-14 reltol=1e-9
.op
.end";

const INVERTER: &str = "Loaded CMOS inverter
.param vtn=agauss(0.4,0.025,1) vtp=agauss(-0.4,0.02,1)
Vdd vdd 0 1.2
Vin in 0 PWL(0 0 80p 1.2)
Mn out in 0 0 nch W=2u L=1u
Mp out in vdd vdd pch W=4u L=1u
.model nch nmos level=1 vto={vtn} kp=100u lambda=0.02
.model pch pmos level=1 vto={vtp} kp=50u lambda=0.02
Cload out 0 40f
.options method=trbdf2 reltol=1e-4 abstol=1e-12 vntol=1e-6
.tran 2p 450p
.end";

fn report(d: &Deck, method: &str, args: &[&str]) -> Json {
    let run = |threads| {
        d.run(
            "mc",
            &[
                &["--json", "--threads", threads, "--method", method][..],
                args,
            ]
            .concat(),
        )
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    let data = json::parse(&one);
    assert_eq!(data["exit_code"].number(), 0.);
    assert_eq!(cell(&data, "method").string(), method);
    data
}

fn cell<'a>(data: &'a Json, name: &str) -> &'a Json {
    let table = &data["runs"].array()[0]["table"];
    let cols = table["columns"].array();
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].array().len(), cols.len());
    &rows[0].array()[cols
        .iter()
        .position(|c| c["name"].string() == name)
        .unwrap()]
}

#[test]
fn sampling_methods_use_the_deck_seed_for_parameter_draws() {
    let divider = |resistance: &str| {
        let d = Deck::new();
        d.write(&format!(
            "Random divider
.param r={resistance}
V1 in 0 1
R1 in out {{r}}
R2 out 0 1k
.end"
        ));
        d
    };
    let fixed = divider("1k");
    let random = divider("agauss(1k,50,1)");
    let source = &["--source", "V1", "--mean", "1", "--sigma", ".05"][..];
    let mean = &["--runs", "64"][..];
    let tail = &["--runs", "200", "--spec", "v(out) > 0.48"][..];
    for (method, column, options) in [
        ("qmc", "mean", mean),
        ("mlmc", "mean", mean),
        ("ais", "p_fail", tail),
        ("sorm", "p_fail_adapted", tail),
    ] {
        let estimate = |deck: &Deck, variation: &[&str], seeds: &[&str]| {
            let args = [&["--probe", "v(out)"][..], options, variation, seeds].concat();
            let data = report(deck, method, &args);
            cell(&data, column).number().to_bits()
        };
        // A source alone follows --seed, even with a parameter seed override.
        let trial = |seeds: &[&str]| estimate(&fixed, source, seeds);
        let five = trial(&["--seed", "5"]);
        assert_ne!(five, trial(&["--seed", "6"]), "{method}");
        assert_eq!(
            five,
            trial(&["--seed", "5", "--param-seed", "6"]),
            "{method}"
        );

        // A random parameter makes the entire joint draw use the deck seed.
        for variation in [&[][..], source] {
            let draw = |seeds: &[&str]| estimate(&random, variation, seeds);
            let five = draw(&["--param-seed", "5"]);
            let six = draw(&["--param-seed", "6"]);
            assert_ne!(five, six, "{method} {variation:?}");
            assert_eq!(five, draw(&["--seed", "5"]), "{method} {variation:?}");
            assert_eq!(
                six,
                draw(&["--seed", "5", "--param-seed", "6"]),
                "{method} {variation:?}"
            );
        }
    }
}

#[test]
fn qmc_saturated_mos_mean_tail_and_equal_work_variance() {
    // All sampled MOS thresholds are in saturation, with the turn-off
    // boundary 17.5 sigma away. KCL gives Vout = 1 - 0.2 (0.8 - Vt)^2.
    let d = Deck::new();
    d.write(MOS);
    let exact = 1. - 0.2 * (0.35_f64.powi(2) + 0.02_f64.powi(2));
    let variance =
        0.2_f64.powi(2) * (4. * 0.35_f64.powi(2) * 0.02_f64.powi(2) + 2. * 0.02_f64.powi(4));
    let args = [
        "--runs",
        "512",
        "--replicates",
        "8",
        "--spec",
        "v(out) >= 0.9755",
        "--seed",
        "34",
    ];
    let data = report(&d, "qmc", &args);
    let q = |name| cell(&data, name).number();
    assert_eq!(q("spice_solves"), 512.);
    assert_eq!(q("replicates"), 8.);
    assert_eq!(q("points_per_replicate"), 64.);
    let se = q("standard_error");
    assert!((q("mean") - exact).abs() < se && se < 1e-5);
    assert!((q("mc_standard_error").powi(2) * 512. / variance - 1.).abs() < 0.05);
    assert!((q("vrf") * se.powi(2) / q("mc_standard_error").powi(2) - 1.).abs() < 1e-12);
    assert!(q("vrf") > 100.);
    assert!((q("p_fail") - 0.5).abs() < 1e-12 && q("p_fail_se") < 1e-12);
    assert!(q("p05") < q("p50") && q("p50") < q("p95") && q("p95") < q("p99"));
    assert!((q("p50") - 0.9755).abs() < 2e-5);

    // Check actual variation across seeds against ordinary MC at the same
    // total solve count, independently of the reported variance ratio.
    let mut means = [Vec::new(), Vec::new(), Vec::new()];
    for seed in 0..8 {
        for (i, (runs, mode, column)) in [
            ("32", ["--method", "qmc"], "mean"),
            ("256", ["--method", "qmc"], "mean"),
            ("256", ["--report", "summary"], "v(out)_mean"),
        ]
        .into_iter()
        .enumerate()
        {
            let text = d.run(
                "mc",
                &[
                    "--probe",
                    "v(out)",
                    "--seed",
                    &seed.to_string(),
                    "--runs",
                    runs,
                    "--threads",
                    "4",
                    "--json",
                    mode[0],
                    mode[1],
                ],
            );
            means[i].push(cell(&json::parse(&text), column).number());
        }
    }
    let [small, sobol, crude] = means.map(|v| {
        let mean = v.iter().sum::<f64>() / v.len() as f64;
        v.iter().map(|x| (x - mean).powi(2)).sum::<f64>()
    });
    assert!(small > 8. * sobol && crude > 20. * sobol);
}

// Product Gauss-Hermite quadrature on the two independent thresholds.
// Ordinary MC with explicit parameter overrides solves each fine deck once.
fn fine_mean(d: &Deck, rule: &[(f64, f64)]) -> f64 {
    let axis = |key: &str, center: f64, sigma: f64| {
        let values = rule
            .iter()
            .map(|(z, _)| (center + sigma * z).to_string())
            .collect::<Vec<_>>();
        format!("{key}={}", values.join(","))
    };
    let csv = d.run(
        "mc",
        &[
            "--analysis",
            "tran",
            "--probe",
            "v(out)",
            "--runs",
            "1",
            "--set",
            &axis("vtn", 0.4, 0.025),
            "--set",
            &axis("vtp", -0.4, 0.02),
        ],
    );
    let mut rows = csv.lines().skip(1);
    let mut mean = 0.;
    for &(_, a) in rule {
        for &(_, b) in rule {
            let row = rows.next().unwrap();
            let (_, value) = row.split_once(",ok,").unwrap();
            mean += a * b * value.parse::<f64>().unwrap();
        }
    }
    assert!(rows.next().is_none());
    mean
}

#[test]
fn mlmc_cmos_fine_reference_paired_variances_and_work() {
    let d = Deck::new();
    d.write(INVERTER);
    let x = 3_f64.sqrt();
    let three = fine_mean(&d, &[(-x, 1. / 6.), (0., 2. / 3.), (x, 1. / 6.)]);
    let t = 10_f64.sqrt();
    let (a, b) = ((5. - t).sqrt(), (5. + t).sqrt());
    let (wa, wb) = ((7. + 2. * t) / 60., (7. - 2. * t) / 60.);
    let fine = fine_mean(&d, &[(-b, wb), (-a, wa), (0., 8. / 15.), (a, wa), (b, wb)]);
    let args = [
        "--analysis",
        "tran",
        "--probe",
        "v(out)",
        "--runs",
        "192",
        "--levels",
        "3",
        "--pilot",
        "24",
        "--seed",
        "91",
    ];
    let data = report(&d, "mlmc", &args);
    let m = |name| cell(&data, name).number();
    let level = |name| std::array::from_fn::<_, 3, _>(|i| cell(&data, name).at(i));
    let se = m("standard_error");
    assert!((three - fine).abs() < 0.01 * se);
    assert!((m("mean") - fine).abs() < se && se < 0.0015);
    assert!(m("ci95_low") < fine && fine < m("ci95_high"));
    assert_eq!(level("level_max_steps"), [32e-12, 8e-12, 2e-12]);
    let counts = level("level_samples");
    let means = level("level_means");
    let variances = level("level_variances");
    assert_eq!(means.iter().sum::<f64>(), m("mean"));
    assert!(means[1] != 0. && means[2] != 0.);
    let variance = (0..3).map(|i| variances[i] / counts[i]).sum::<f64>();
    assert_eq!(variance.sqrt(), se);
    for [base, first, last] in [level("pilot_variances"), variances] {
        assert!(last > 0. && last < 0.1 * first);
        assert!(first < 0.001 * base && first < 0.001 * m("fine_variance"));
    }
    assert_eq!(m("weak_error"), means[2].abs());
    assert_eq!(m("weak_error_within_se"), 1.);
    assert_eq!(m("pilot_per_level"), 24.);
    assert_eq!(
        m("spice_solves"),
        1. + 5. * 24. + counts[0] + 2. * (counts[1] + counts[2])
    );
    assert_eq!(cell(&data, "cost_unit").string(), "accepted_steps");
    let work = m("calibration_cost") + m("pilot_cost") + level("level_costs").iter().sum::<f64>();
    assert_eq!(work, m("total_cost"));
    let speedup = m("fine_variance") * m("fine_mean_cost") / (work * variance);
    assert!(speedup > 3. && (m("estimated_speedup") - speedup).abs() < 1e-12);
}

#[test]
fn qmc_and_mlmc_measure_the_same_transient_crossing() {
    let d = Deck::new();
    d.write(
        "Transient crossing
.param r=agauss(1000,30,1)
Vin in 0 PWL(0 0 1p 1)
R1 in out {r}
C1 out 0 1p
.tran 40p 2n
.meas tran half when v(out)=0.5 rise=1
.end",
    );
    // The short ramp contributes half its duration to first order.
    let expected = 1e-9 * std::f64::consts::LN_2 + 0.5e-12;
    for method in ["qmc", "mlmc"] {
        let data = report(&d, method, &["--analysis", "tran", "--runs", "128"]);
        assert_eq!(cell(&data, "metric").string(), "half");
        let se = cell(&data, "standard_error").number();
        assert!((cell(&data, "mean").number() - expected).abs() < 3. * se);
    }
}

#[test]
fn qmc_and_mlmc_source_at_final_dc_bias_and_csv() {
    let d = Deck::new();
    d.write(
        "Divider
Vin in 0 0
Vref ref 0 0
R1 in out 1k
R2 out ref 1k
.dc Vref 0 0.2 0.1
.end",
    );
    let args = [
        "--analysis",
        "dc",
        "--source",
        "Vin",
        "--mean",
        "1",
        "--sigma",
        ".05",
        "--probe",
        "v(out,ref)",
        "--runs",
        "256",
    ];
    for method in ["qmc", "mlmc"] {
        let data = report(&d, method, &args);
        let x = |name| cell(&data, name).number();
        assert!((x("mean") - 0.4).abs() < 3. * x("standard_error"));
        let csv = d.run("mc", &[&["--method", method][..], &args].concat());
        assert!(csv.contains("standard_error") && csv.contains("\"v(out,ref)\""));
        if method == "mlmc" {
            assert_eq!(cell(&data, "level_reltols").at(2), 1e-4);
            assert!(
                csv.contains("level_variances") && csv.contains("\"[0.0016, 0.0004, 0.0001]\"")
            );
        } else {
            assert!(csv.contains("replicates") && csv.contains("vrf"));
        }
    }
}

#[test]
fn qmc_spectre_correlation_and_strict_limits() {
    let d = Deck::new();
    d.write(
        "simulator lang=spectre
parameters a=0 b=0
statistics {
 process { vary a dist=gauss std=1 vary b dist=gauss std=1 }
 correlate param=[a b] cc=0.5
}
Va (a 0) vsource dc=a
Vb (b 0) vsource dc=b
Ra (a 0) resistor r=1k
Rb (b 0) resistor r=1k",
    );
    let data = report(
        &d,
        "qmc",
        &[
            "--runs",
            "512",
            "--variation",
            "process",
            "--probe",
            "v(a,b)",
        ],
    );
    // Var(a-b) = 2 - 2*0.5.
    let var = cell(&data, "mc_standard_error").number().powi(2) * 512.;
    assert!((var - 1.).abs() < 0.05);
    d.write("Exact limit\nV1 in 0 {agauss(0,1,1)}\nVref out 0 1\n.end");
    for (spec, expected) in [
        ("v(out) < 1", 1.),
        ("v(out) <= 1", 0.),
        ("v(out) > 1", 1.),
        ("v(out) >= 1", 0.),
    ] {
        let data = report(&d, "qmc", &["--runs", "16", "--spec", spec]);
        assert_eq!(cell(&data, "p_fail").number(), expected);
        assert!(matches!(cell(&data, "vrf"), Json::Null));
    }
}

#[test]
fn qmc_and_mlmc_reject_bad_plans_and_never_drop_failed_draws() {
    let d = Deck::new();
    let reject = |method: &str, args: &[&str], reason: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args([
                "mc",
                "--netlist",
                "dut.sp",
                "--method",
                method,
                "--json",
                "--threads",
                "4",
            ])
            .args(args)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains(reason) && !err.contains("panicked"),
            "{method} {args:?}: {out:?}"
        );
        let data = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert!(data["runs"].array().is_empty());
        assert_eq!(
            data["exit_code"].number(),
            f64::from(out.status.code().unwrap())
        );
    };
    d.write(MOS);
    for method in ["qmc", "mlmc"] {
        for n in ["0", "-1", "1", "9007199254740993"] {
            reject(method, &["--runs", n], "--runs");
        }
    }
    for n in ["0", "1", "3", "64"] {
        reject("qmc", &["--runs", "64", "--replicates", n], "--replicates");
    }
    reject("qmc", &["--runs", "48"], "power-of-two");
    reject(
        "qmc",
        &["--runs", "64", "--levels", "3"],
        "requires --method mlmc",
    );
    reject(
        "mlmc",
        &["--runs", "64", "--replicates", "4"],
        "requires --method qmc",
    );
    for n in ["0", "1", "7", "2.5"] {
        reject("mlmc", &["--runs", "128", "--levels", n], "--levels");
    }
    reject("mlmc", &["--runs", "128", "--pilot", "3"], "--pilot");
    reject(
        "mlmc",
        &["--runs", "12", "--probe", "v(out)"],
        "two fresh draws",
    );
    d.write(&MOS.replace("reltol=1e-9", "reltol=0.1"));
    reject(
        "mlmc",
        &["--runs", "128", "--levels", "3", "--probe", "v(out)"],
        "invalid MLMC hierarchy",
    );

    // Seed zero reaches the singular branch after successful solves.
    // In particular, the entire MLMC pilot has already completed.
    d.write(
        "Conditional singularity
.param x=agauss(0,1,1)
V1 out 0 {x}
R1 out 0 1k
.if (x > 2)
Vbad out 0 -1
.endif
.end",
    );
    let probe = ["--runs", "256", "--probe", "v(out)"];
    reject("qmc", &probe, "RQMC evaluation 112: structurally singular");
    reject(
        "mlmc",
        &probe,
        "MLMC Main level 0 sample 139 model 0: structurally singular",
    );
    d.write(
        "Conditional extra draw
.param x=agauss(0,1,1)
V1 in 0 {x}
R1 in out 1k
.if (x > 0)
R2 out 0 {agauss(1000,50,1)}
.else
R2 out 0 1k
.endif
.end",
    );
    for method in ["qmc", "mlmc"] {
        reject(method, &probe, "changed active statistical sites");
    }
    d.write(
        "Unresolved crossing
V1 out 0 {agauss(1,.01,1)}
R1 out 0 1k
.tran 1n 20n
.meas tran delay when v(out)=2 rise=1
.end",
    );
    for method in ["qmc", "mlmc"] {
        reject(
            method,
            &["--analysis", "tran", "--runs", "128"],
            "unresolved MC measurement",
        );
    }
}
