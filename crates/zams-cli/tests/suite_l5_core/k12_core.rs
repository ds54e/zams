#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;

use std::fs;
use std::path::Path;
use std::process::{Command, Output};

fn success(run: Output) -> String {
    assert!(
        run.status.code()
            == Some(i32::from(
                String::from_utf8_lossy(&run.stdout).contains(r#""violated":true"#)
            )),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    String::from_utf8(run.stdout).unwrap()
}

fn run(command: &str, path: &Path, args: &[&str]) -> String {
    success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(if command == "soa" {
                vec!["sim", "--soa"]
            } else {
                vec![command]
            })
            .arg("--netlist")
            .arg(path)
            .args(args)
            .output()
            .unwrap(),
    )
}

#[test]
fn soa_checks_terminal_voltage_and_branch_current_in_si_units() {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/analysis/ledger_rc.sp");
    for (probe, limit, violated) in [("v(0,QUIET)", "1.9", true), ("i(Vquiet)", "0.002", false)] {
        let output = run("soa", &deck, &["--probe", probe, "--limit", limit]);
        let report = json::parse(&output);
        assert_eq!(
            matches!(report["violated"], json::Json::True),
            violated,
            "{output}"
        );
        assert_eq!(report["time_s"].number(), 0.);
        assert_eq!(
            report["value"].number(),
            if violated { -2. } else { -0.002 }
        );
    }
}

#[test]
fn soa_cards_and_cli_pairs_match_single_probe_reports_in_order() {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/analysis/soa_batch.sp");
    let probes = [
        ("v(0,rail)", "2"),
        ("i(vrail)", "0.001"),
        ("v(0,rail)", "1.5"),
    ];
    let mut args = vec![];
    let mut single = vec![];
    for (probe, limit) in probes {
        let pair = ["--probe", probe, "--limit", limit];
        args.extend(pair);
        single.push(run("soa", &deck, &pair).trim_end().to_owned());
    }
    let batch = run("soa", &deck, &[]);
    assert_eq!(batch, format!("[{}]\n", single.join(",")));
    assert_eq!(run("soa", &deck, &args), batch);
    let parsed = json::parse(&batch);
    let rows = parsed.array();
    assert!(matches!(rows[0]["violated"], json::Json::False));
    assert!(matches!(rows[1]["violated"], json::Json::True));
    assert!(matches!(rows[2]["violated"], json::Json::True));
    for args in [
        vec!["--probe", "v(rail)"],
        vec![
            "--probe",
            "v(rail)",
            "--limit",
            "1",
            "--probe",
            "v(missing)",
            "--limit",
            "2",
        ],
        vec!["--probe", "i(vrail)", "--limit", "-1"],
    ] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["sim", "--soa", "--netlist"])
            .arg(&deck)
            .args(args)
            .output()
            .unwrap();
        assert!(!out.status.success());
        assert!(out.stdout.is_empty());
    }
}

#[test]
fn soa_resolves_short_damping_time() {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/analysis/k12_damped_sin.sp");
    let soa = json::parse(&run("soa", &deck, &["--probe", "v(out)", "--limit", "0.5"]));
    assert!(matches!(soa["violated"], json::Json::True));
    assert!((soa["peak_abs"].number() - 1.15572).abs() < 1e-4);
}

#[test]
fn soa_finds_first_step_interior_peak() {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/analysis/k12_first_peak.sp");
    let soa = json::parse(&run(
        "soa",
        &deck,
        &["--probe", "v(out)", "--limit", "0.99"],
    ));
    assert!(matches!(soa["violated"], json::Json::True));
    assert!((soa["peak_abs"].number() - 0.994411).abs() < 1e-5);
}

#[test]
fn coarse_transient_reports_sine_peak_and_rms() {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/analysis/k12_alias.sp");
    let soa = json::parse(&run("soa", &deck, &["--probe", "v(out)", "--limit", "0.5"]));
    assert!(matches!(soa["violated"], json::Json::True));
    assert!((soa["peak_abs"].number() - 1.).abs() < 1e-5);
    let report = json::parse(&run("sim", &deck, &["--json-out", "-"]));
    assert!(
        (report["runs"].array()[0]["measurements"]["rms_out"].number()
            - std::f64::consts::FRAC_1_SQRT_2)
            .abs()
            < 1e-4
    );
}

fn check_filter_bias(case: &str, options: &[&str]) {
    let deck = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/issues")
        .join(case);
    // Sample the original adaptive run. A .meas landing can hide the drift.
    let simulate = |threads| {
        let mut args = vec!["--probe", "v(out)", "--threads", threads];
        args.extend_from_slice(options);
        run("sim", &deck, &args)
    };
    let csv = simulate("1");
    assert!(csv == simulate("4"), "{case} differs between 1T and 4T");
    let (time, out) = csv.lines().last().unwrap().split_once(',').unwrap();
    assert_eq!(time.parse::<f64>().unwrap(), 1e-3);
    let out = out.parse::<f64>().unwrap();

    // Relative to 1.5 V, Vout/Iin = 1/(R1 Cp C1 (s + slow)(s + fast)).
    // Convolve each pole with the 20 mA sine at exactly 1000 cycles.
    let sum = 1e9_f64 + 1e7 + 1e3;
    let fast = 0.5 * (sum + (sum * sum - 4e12).sqrt());
    let slow = 1e12 / fast;
    let w = std::f64::consts::TAU * 1e6;
    let response = |rate: f64| w * (-rate * 1e-3).exp_m1() / (rate * rate + w * w);
    let exact = 1.5 + 2e15 * (response(slow) - response(fast)) / (fast - slow);
    assert!((out - exact).abs() < 1e-3, "{case} gave {out} vs {exact} V");
}

#[test]
fn gear_preserves_filter_bias_with_mos() {
    check_filter_bias("1246/mos.sp", &[]);
}

#[test]
fn trap_preserves_filter_bias_with_mos() {
    check_filter_bias("1246/mos.sp", &["--method", "trap"]);
}

#[test]
fn trap_preserves_filter_bias_with_static_diode() {
    check_filter_bias("1255/diode.sp", &[]);
    check_filter_bias("1255/diode_coarse.sp", &[]);
}

#[test]
fn trap_preserves_filter_bias_with_open_switch() {
    check_filter_bias("1348/switch.sp", &[]);
}

#[test]
fn trap_preserves_filter_bias_with_mutual_inductance() {
    check_filter_bias("1348/pair.sp", &[]);
}

#[test]
#[ignore = "Tier 2: requires third_party/osdi with the IHP PSP103 model, TT card and ngspice-47"]
fn psp103_tables_match_ngspice47() {
    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir()).unwrap();
    let ng = zams_cli::env_compat::executable_path(root.join("bin/ngspice"));
    assert!(success(Command::new(&ng).arg("--version").output().unwrap()).contains("ngspice-47"));
    let work = std::env::temp_dir().join(format!(
        "k12-psp103-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir(&work).unwrap();
    let deck = work.join("bias.sp");
    let cards = root.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod");
    let lib = root.join("osdi/psp103.osdi");
    let body = |gate| {
        format!(
            r#"PSP103 transfer
.include "{}"
.option temp=27 tnom=27 reltol=1e-7 abstol=1e-15 vntol=1e-9
Vg g 0 {gate}
Vrail rail 0 1.2
Vd d 0 0.15
Nn d g 0 0 sg13g2_lv_nmos_psp w=1u l=0.13u nf=1
Np d g rail rail sg13g2_lv_pmos_psp w=2u l=0.13u nf=1
"#,
            cards.display()
        )
    };
    fs::write(
        &deck,
        format!(
            "{}.op\n.dc Vg 0.2 1.0 0.2\n.control\npre_osdi {}\n.endc\n.end\n",
            body(0.6),
            lib.display()
        ),
    )
    .unwrap();
    let sweep = json::parse(&run("dc", &deck, &["--gm-id", "--format", "json"]));
    let op = json::parse(&run("op", &deck, &["--format", "json", "--instance", "NP"]));
    for report in [&op, &sweep] {
        assert_eq!(report["schema"].string(), "zams.result/2");
        assert_eq!(report["runs"].array().len(), 1);
    }
    let op = &op["runs"].array()[0]["table"];
    let sweep = &sweep["runs"].array()[0]["table"];
    assert_eq!(op["rows"].array().len(), 1);
    assert_eq!(sweep["rows"].array().len(), 10);
    let mut worst = 0_f64;
    let mut regions = std::collections::BTreeSet::new();
    for (i, gate) in [0.2, 0.4, 0.6, 0.8, 1.0].into_iter().enumerate() {
        let mut oracle = format!(
            "{}.control\npre_osdi {}\nop\nset numdgt=17\n",
            body(gate),
            lib.display()
        );
        for dev in ["nn", "np"] {
            for var in ["gm", "gds", "vth", "vdss", "cgg", "ide", "vgs", "vds"] {
                oracle.push_str(&format!("print @{dev}[{var}]\n"));
            }
        }
        oracle.push_str("quit\n.endc\n.end\n");
        fs::write(&deck, oracle).unwrap();
        let output = success(
            Command::new(&ng)
                .args(["-n", "-b"])
                .arg(&deck)
                .current_dir(&work)
                .output()
                .unwrap(),
        );
        let values: Vec<f64> = output
            .lines()
            .filter(|s| s.starts_with('@'))
            .map(|line| line.split_once(" = ").unwrap().1.parse().unwrap())
            .collect();
        assert_eq!(values.len(), 16, "{output}");
        for (j, dev) in ["nn", "np"].into_iter().enumerate() {
            let v = &values[j * 8..][..8];
            let region = if v[6] <= v[2] {
                0
            } else if v[7] < v[3] {
                1
            } else {
                2
            };
            regions.insert(region);
            let row = &sweep["rows"].array()[2 * i + j];
            assert!((row.at(0) - gate).abs() < 1e-15);
            assert_eq!(row.array()[1].string(), dev);
            let expected = [
                v[0],
                v[1],
                v[2],
                v[3],
                v[4],
                f64::from(region),
                v[5],
                v[0] / v[5].abs(),
            ];
            for (k, expected) in expected.into_iter().enumerate() {
                let mut check = |actual: f64| {
                    if expected == 0. {
                        assert_eq!(actual, expected);
                        return;
                    }
                    let relative = (actual / expected - 1.).abs();
                    assert!(
                        relative <= 1e-6,
                        "{dev} at {gate} V column {k}: {actual:e} vs {expected:e}"
                    );
                    worst = worst.max(relative);
                };
                check(row.at(k + 2));
                if i == 2 && j == 1 {
                    check(op["rows"].array()[0].at(k + 1));
                }
            }
        }
    }
    assert_eq!(regions.len(), 3);
    // A .op-only deck and a current below the solver's resolution.
    let low_current = body(0.0).replace("abstol=1e-15", "abstol=1e-9");
    fs::write(
        &deck,
        format!(
            "{low_current}.op\n.control\npre_osdi {}\n.endc\n.end",
            lib.display()
        ),
    )
    .unwrap();
    let csv = run("op", &deck, &[]);
    let row = csv.lines().nth(1).unwrap().split(',').collect::<Vec<_>>();
    assert_eq!(row[0], "\"nn\"");
    assert!(row[7].parse::<f64>().unwrap().abs() <= 1e-9);
    assert!(row[8].is_empty());
    eprintln!("Worst PSP103 table relative error vs ngspice-47: {worst:e}");
    fs::remove_dir_all(work).unwrap();
}
