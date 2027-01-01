use super::{json, Command, Deck};
use json::Json;

const DIODE: &str = "Diode-loaded divider
.option temp=27 tnom=27 reltol=1e-10 abstol=1e-15 vntol=1e-12
.param drive=agauss(0.9,0.05,1) mismatch=agauss(0,1,1)
Vin in 0 {drive}
Rtop in out {1000+6.25*mismatch*mismatch}
Rbot out 0 1k
Dload out 0 2.061153626686912e-13 0.025
.op
.end";

const PROCESS: &str = "simulator lang=spectre
parameters a=0 b=0
statistics {
 process { vary a dist=gauss std=1 vary b dist=gauss std=1 }
 correlate param=[a b] cc=0.5
}
Va (a 0) vsource dc=a
Vb (b 0) vsource dc=b
Ra (a 0) resistor r=1k
Rb (b 0) resistor r=1k";

fn report(deck: &Deck, method: &str, args: &[&str]) -> Json {
    let run = |threads| {
        let mut flags = vec![
            "--method",
            method,
            "--threads",
            threads,
            "--seed",
            "34",
            "--json",
        ];
        flags.extend_from_slice(args);
        deck.run("mc", &flags)
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    let data = json::parse(&serial);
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
    let index = cols
        .iter()
        .position(|col| col["name"].string() == name)
        .unwrap();
    &rows[0].array()[index]
}

#[test]
fn ais_and_sorm_certify_curved_diode_divider_tail() {
    // At 0.5 V the diode draws 100 uA (Is = 1e-4 / expm1(20)).
    // KCL gives Vin >= 0.5 + 0.0006 * Rtop, or X >= 4 + 0.075 Y²
    // for independent standard normals. Integrating phi(y) Q(4 + 0.075 y²)
    // on [-10,10] with 1024 and 2048 midpoint panels agrees to 15 digits.
    const PF: f64 = 2.470_416_692_829_813e-5;
    const SIGMA: f64 = 4.058_408_269_727_291;
    let d = Deck::new();
    d.write(DIODE);
    let probe = ["--probe", "v(out)", "--spec", "v(out) < 0.5"];
    let ais = report(&d, "ais", &[&probe[..], &["--runs", "8192"]].concat());
    let a = |name| cell(&ais, name).number();
    let p = a("p_fail");
    assert!(a("ci95_low") < PF && PF < a("ci95_high"));
    assert!((p - PF).abs() < 1.96 * a("se"));
    assert!((p / PF - 1.).abs() < 0.05);
    assert!((a("sigma") - SIGMA).abs() < 0.015);
    assert_eq!(a("samples"), 8192.);
    assert!((8193.0..=8217.0).contains(&a("spice_solves")));
    assert!(a("ess") > 500. && a("failure_ess") > 500.);
    assert_eq!(cell(&ais, "sha256").string().len(), 64);
    // Compare total SPICE work, including discovery, at the same standard error.
    let crude = PF * (1. - PF) / a("se").powi(2);
    assert!(crude > 5000. * a("spice_solves"));
    assert!((a("vrf") * a("samples") * a("se").powi(2) / (p * (1. - p)) - 1.).abs() < 1e-12);

    let sorm = report(&d, "sorm", &probe);
    let s = |name| cell(&sorm, name).number();
    assert!((s("beta_form") - 4.).abs() < 1e-6);
    assert!((s("p_fail_form") / PF - 1.).abs() > 0.25);
    assert!((s("p_fail_sorm") / PF - 1.).abs() < 0.005);
    assert!((s("sigma_sorm") - SIGMA).abs() < 0.001);
    let curvatures = cell(&sorm, "principal_curvatures");
    assert_eq!(curvatures.array().len(), 1);
    assert!((curvatures.at(0) - 0.15).abs() < 1e-6);
    let mpp = cell(&sorm, "mpp");
    assert_eq!(mpp.array().len(), 2);
    assert!((mpp.at(0) - 4.).abs() < 1e-6 && mpp.at(1).abs() < 1e-6);
    assert!(cell(&sorm, "draw_labels").array()[0]
        .string()
        .starts_with("drive"));
    assert!((10.0..100.0).contains(&s("spice_solves")));
    let checked = report(&d, "sorm", &["--spec", "v(out) < 0.5", "--runs", "16"]);
    assert_eq!(
        cell(&checked, "spice_solves").number(),
        s("spice_solves") + 32.
    );
    assert_eq!(cell(&checked, "p_fail_sorm").number(), s("p_fail_sorm"));
}

#[test]
fn correlated_process_six_sigma_uses_independent_mpp_coordinates() {
    // Var(a-b) = 1 + 1 - 2*0.5. After whitening, a-b = (u0 - sqrt(3)*u1)/2.
    let d = Deck::new();
    d.write(PROCESS);
    let args = [
        "--analysis",
        "dc",
        "--variation",
        "process",
        "--spec",
        "v(a,b) > -6",
    ];
    let ais = report(&d, "ais", &[&args[..], &["--runs", "2048"]].concat());
    let sorm = report(&d, "sorm", &args);
    let reference = 9.865_876_450_376_98e-10;
    assert!((cell(&sorm, "p_fail_sorm").number() / reference - 1.).abs() < 1e-8);
    assert!((cell(&sorm, "sigma_sorm").number() - 6.).abs() < 1e-9);
    let u = cell(&sorm, "mpp");
    assert!((u.at(0) + 3.).abs() < 1e-8);
    assert!((u.at(1) - 3. * 3_f64.sqrt()).abs() < 1e-8);
    assert!(cell(&ais, "ci95_low").number() < reference);
    assert!(cell(&ais, "ci95_high").number() > reference);
    assert!((cell(&ais, "sigma").number() - 6.).abs() < 0.03);
    assert_eq!(cell(&ais, "spice_solves").number(), 2050.);
}

#[test]
fn mos1_mismatch_counts_both_sides_of_each_dc_sensitivity() {
    // In saturation Vout = 1 - 0.2 (0.8 - Vt)^2. The limit corresponds
    // to Vt = 0.49 V, four standard deviations above its nominal value.
    let d = Deck::new();
    d.write(
        "simulator lang=spectre
parameters vt=.45
statistics { mismatch { vary vt dist=gauss std=.01 } }
source (gate 0) vsource dc=.8
supply (rail 0) vsource dc=1
load (rail out) resistor r=2k
model nch nmos vto=vt kp=.0001 lambda=0
device (out gate 0 0) nch w=2u l=1u",
    );
    let args = ["--variation", "mismatch", "--spec", "v(out) < 0.98078"];
    let ais = report(&d, "ais", &[&args[..], &["--runs", "2048"]].concat());
    let sorm = report(&d, "sorm", &args);
    let search = cell(&ais, "spice_solves").number() - 2048.;
    assert!((6.0..=75.0).contains(&search) && search % 3. == 0.);
    assert_eq!(cell(&sorm, "spice_solves").number() % 3., 0.);
    assert!((cell(&sorm, "beta_form").number() - 4.).abs() < 1e-5);
    let exact = 3.167_124_183_311_992_4e-5;
    assert!(cell(&ais, "ci95_low").number() < exact);
    assert!(cell(&ais, "ci95_high").number() > exact);
}

#[test]
fn source_draw_joint_ais_and_final_dc_bias_reports() {
    let d = Deck::new();
    d.write("Divider\nVin in 0 1\nVref ref 0 0\nRtop in out 1k\nRbot out ref 1k\n.dc Vref 0 0.2 0.1\n.end");
    let source = ["--source", "Vin", "--mean", "1", "--sigma", ".05"];
    let args = [
        &source[..],
        &[
            "--spec",
            "v(out) < 0.6",
            "--spec",
            "v(out) > 0.4",
            "--runs",
            "2048",
        ],
    ]
    .concat();
    let ais = report(&d, "ais", &args);
    let exact = 2. * 3.167_124_183_311_992_4e-5;
    assert!((cell(&ais, "p_fail").number() / exact - 1.).abs() < 0.12);
    // Both specs share every estimation solve, plus two linear search solves per side.
    assert_eq!(cell(&ais, "spice_solves").number(), 2052.);
    let csv = d.run("mc", &[&["--method", "ais"][..], &args].concat());
    assert!(csv.contains("p_fail,sigma,se,ci95_low,ci95_high,ess,failure_ess,spice_solves,vrf"));
    let args = [&source[..], &["--analysis", "dc", "--spec", "v(out) < 0.7"]].concat();
    let sorm = report(&d, "sorm", &args);
    assert!((cell(&sorm, "beta_form").number() - 4.).abs() < 1e-8);
    assert!(cell(&sorm, "principal_curvatures").array().is_empty());
    let csv = d.run("mc", &[&["--method", "sorm"][..], &args].concat());
    assert!(csv.contains("beta_form,p_fail_form,p_fail_sorm,sigma_sorm"));
    assert!(csv.contains("principal_curvatures,mpp,draw_labels,spice_solves"));
    d.write(DIODE);
    d.run(
        "mc",
        &[
            "--method",
            "sorm",
            "--spec",
            "v(out) < 0.5",
            "-o",
            "result.csv",
        ],
    );
    let csv = std::fs::read_to_string(d.0.join("result.csv")).unwrap();
    assert!(
        csv.contains(r#"]","[4."#) && csv.contains(r#"0.0]","[""drive."#),
        "{csv}"
    );
}

#[test]
fn ais_and_sorm_reject_invalid_inputs_without_partial_reports() {
    let d = Deck::new();
    let reject = |method: &str, args: &[&str], message: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args(["mc", "--netlist", "dut.sp", "--method", method, "--json"])
            .args(args)
            .output()
            .unwrap();
        assert!(!output.status.success(), "{method} {args:?}: {output:?}");
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(
            err.contains(message) && !err.contains("panicked"),
            "{method} {args:?}: {err}"
        );
        let data = json::parse(std::str::from_utf8(&output.stdout).unwrap());
        assert_eq!(
            data["exit_code"].number(),
            f64::from(output.status.code().unwrap())
        );
        assert!(data["runs"].array().is_empty());
    };
    let args = ["--runs", "32", "--spec", "v(out) < 0.5"];
    d.write(DIODE);
    reject("bogus", &args, "--method");
    reject("ais", &args[2..], "--runs");
    reject(
        "sorm",
        &[&args[..], &["--spec", "v(out) > 0.1"]].concat(),
        "one --spec",
    );
    for method in ["ais", "sorm"] {
        d.write(DIODE);
        reject(method, &args[..2], "--spec");
        for runs in ["-1", "0", "1"] {
            reject(
                method,
                &["--runs", runs, "--spec", "v(out) < 0.5"],
                if runs == "1" { "two draws" } else { "--runs" },
            );
        }
        reject(
            method,
            &[&args[..], &["--analysis", "tran"]].concat(),
            "--analysis",
        );
        reject(
            method,
            &[&args[..], &["--probe", "v(in)"]].concat(),
            "--probe",
        );
        for sigma in ["0", "-1", "NaN"] {
            let source = ["--source", "Vin", "--mean", "1", "--sigma", sigma];
            reject(method, &[&args[..], &source].concat(), "--sigma");
        }
        d.write(&DIODE.replace("0.05,1", "0.05,0"));
        reject(method, &args, "agauss");
        d.write(&PROCESS.replace("std=1", "std=0"));
        reject(
            method,
            &["--runs", "32", "--spec", "v(a,b) > -6"],
            "positive",
        );
        d.write(&PROCESS.replace("cc=0.5", "cc=1"));
        reject(
            method,
            &["--runs", "32", "--spec", "v(a,b) > -6"],
            "positive definite",
        );
        d.write(&PROCESS.replace("cc=0.5", "cc=1.1"));
        reject(
            method,
            &["--runs", "32", "--spec", "v(a,b) > -6"],
            "correlation",
        );
        d.write("No variation\nV1 out 0 0\n.end");
        reject(method, &args, "statistical draws");
        d.write("Failing nominal\nV1 out 0 {agauss(1,.01,1)}\n.end");
        reject(method, &args, "nominal");
        // All search and curvature points solve, but a proposal draw fails.
        d.write(
            "Singular tail
.param x=agauss(0,1,1)
V1 out 0 {x}
R1 out 0 1k
.if (x > 6.1)
Vbad out 0 -1
.endif
.end",
        );
        reject(
            method,
            &["--runs", "32", "--spec", "v(out) < 6"],
            "singular",
        );
    }
}

#[test]
fn ordinary_mc_still_accepts_disabled_variation_and_keeps_compact_rows() {
    let d = Deck::new();
    d.write("Unvaried\n.param width=0\nV1 out 0 {agauss(1,width,1)}\n.end");
    let args = ["--runs", "2", "--probe", "v(out)"];
    assert_eq!(d.run("mc", &args), "run,v(out)\n0,1\n1,1\n");
    let table = super::table(&d.run("mc", &[&args[..], &["--json"]].concat()));
    let names: Vec<_> = table["columns"]
        .array()
        .iter()
        .map(|c| c["name"].string())
        .collect();
    assert_eq!(names, ["run", "v(out)"]);
    let rows = table["rows"].array();
    assert_eq!(rows.len(), 2);
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.at(0), i as f64);
        assert_eq!(row.at(1), 1.);
    }
}

#[test]
fn issue_1568_sorm_finds_the_boundary_inside_a_truncated_tail() {
    let deck = Deck::new();
    // Invert the conditional CDF on [-tr,tr] at ln(1.5)/0.2 and 0.5/0.2.
    for (law, cut, beta) in [
        ("lnorm", "", 2.02791930),
        ("gauss", "truncate tr=4", 2.50178853),
        ("gauss", "truncate tr=5", 2.50001615),
    ] {
        deck.write(&format!(
            "simulator lang=spectre
parameters x=1
statistics {{ process {{ vary x dist={law} std=0.2 }} {cut} }}
V1 (a 0) vsource dc=x
R1 (a 0) resistor r=1k
op1 dc"
        ));
        let data = report(&deck, "sorm", &["--spec", "v(a) < 1.5"]);
        assert!((cell(&data, "beta_form").number() - beta).abs() < 1e-8);
        assert_eq!(
            cell(&data, "p_fail_sorm").number(),
            cell(&data, "p_fail_form").number()
        );
    }
}
