//! Exercise model reduction through the pdk rc entry point.
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;
use json::Json;
use std::{f64::consts::TAU, fmt::Write};
use zams_solve::{
    linear::Matrix,
    prima_mor::{Mna, Response},
    Complex64,
};

fn certified(b: &Bench, args: &[&str]) -> Json {
    let run =
        |threads| b.ok(&[args, &["--threads", threads, "--json", "-o", "result.json"]].concat());
    let serial = run("1");
    assert_eq!(serial, run("4"));
    assert_eq!(serial, b.text("result.json"));
    let doc = json::parse(&serial);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["status"].string(), "PASS");
    assert_eq!(doc["exit_code"].number(), 0.);
    assert!(doc["diagnostics"].array().is_empty());
    assert!(doc["checks"]
        .array()
        .iter()
        .all(|c| c["status"].string() == "PASS"));
    let summary = &doc["summary"];
    let n = summary["original_order"].number();
    let q = summary["reduced_order"].number();
    assert!(q > 0. && q < n);
    assert_eq!(q, summary["requested_order"].number());
    assert_eq!(summary["compression_ratio"].number(), n / q);
    doc
}

fn ladder(inductive: bool) -> String {
    let mut deck = String::from(".param rseg=10\nR0 a0 0 90\nC0 a0 0 1p\n");
    for i in 1..=10 {
        let next = if inductive { 'b' } else { 'a' };
        writeln!(deck, "Rs{i} a{} {next}{i} {{rseg}}", i - 1).unwrap();
        if inductive {
            writeln!(deck, "Ls{i} b{i} a{i} 1n").unwrap();
        }
        writeln!(deck, "Cs{i} a{i} 0 {}e-13", 10 + i).unwrap();
    }
    deck.push_str("Cc a1 a9 0.4p\nRt a10 0 120\n");
    if inductive {
        deck.push_str("K12 Ls1 Ls2 0.1\n");
    }
    deck.push_str(".ac dec 20 1k 1G\n");
    deck
}

// Recheck PSD on the serialized pencil. For an RC ladder, both reduced
// operators must also be exactly symmetric.
fn reload(summary: &Json, inductive: bool) -> Mna {
    let q = summary["reduced_order"].number() as usize;
    let matrix = |key: &str| {
        let rows = summary[key].array();
        assert_eq!(rows.len(), q);
        let mut a = Matrix::new(q);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row.array().len(), q);
            for (j, other) in rows.iter().enumerate() {
                if key == "c_r" || !inductive {
                    assert_eq!(row.at(j), other.at(i));
                }
                a.add(i, j, row.at(j));
            }
        }
        a
    };
    let b = (0..2)
        .map(|p| summary["b_r"].array().iter().map(|row| row.at(p)).collect())
        .collect();
    Mna::new(matrix("g_r"), matrix("c_r"), b).unwrap()
}

#[test]
fn prima_reloaded_multiport_rc_and_mutual_rlc_match_spice_ac() {
    let b = Bench::new();
    for (inductive, order, dimension) in [(false, "8", 11.), (true, "18", 31.)] {
        let deck = ladder(inductive);
        b.deck(&deck);
        let args = [
            "pdk", "rc", "case.sp", "--method", "prima", "--order", order, "--ports", "a10,a0",
        ];
        let doc = certified(&b, &args);
        let summary = &doc["summary"];
        assert_eq!(summary["method"].string(), "prima");
        assert_eq!(summary["original_order"].number(), dimension);
        assert!(matches!(summary["passive"], Json::True));
        assert!(summary["min_passivity_margin"].number() >= -1e-12);
        assert_eq!(summary["samples"].number(), 121.);
        assert_eq!(summary["ports"].array()[0].string(), "a10");
        let text = b.ok(&args);
        assert!(text.contains("passive=true") && text.contains("max_transfer_error="));

        // Drive each port in isolation with 1 A. This reference includes
        // all mutual, coupling and parameter stamps from the SPICE frontend.
        b.deck(&format!("{deck}I1 0 a10 0\nI2 0 a0 0"));
        let mut z = vec![[Complex64::default(); 4]; 121];
        let mut omega = Vec::new();
        for (col, source) in ["I1", "I2"].iter().enumerate() {
            let ac = b.ok(&[
                "ac",
                "case.sp",
                "--source",
                source,
                "--probe",
                "v(a10),v(a0)",
                "--threads",
                "1",
            ]);
            assert_eq!(ac.lines().count(), z.len() + 1);
            for (i, line) in ac.lines().skip(1).enumerate() {
                let row: Vec<f64> = line.split(',').map(|x| x.parse().unwrap()).collect();
                if col == 0 {
                    omega.push(TAU * row[0]);
                }
                z[i][col] = Complex64::new(row[1], row[2]);
                z[i][2 + col] = Complex64::new(row[5], row[6]);
            }
        }
        let model = reload(summary, inductive);
        let samples = model.sweep(&omega, Response::Impedance, 1e-12, 1).unwrap();
        let mut peak = 0_f64;
        for (a, b) in z.iter().zip(samples) {
            let norm = a.iter().map(|x| x.abs().powi(2)).sum::<f64>();
            let diff = a
                .iter()
                .zip(&b.matrix)
                .map(|(x, y)| (*x - *y).abs().powi(2))
                .sum::<f64>();
            peak = peak.max((diff / norm).sqrt());
        }
        assert!(peak > 0. && peak <= 1e-4, "{peak:e}");
        assert!((peak - summary["max_transfer_error"].number()).abs() < 1e-11);
    }
}

fn diodes() -> String {
    let mut deck =
        String::from(".model clamp D(is=10p n=1.5)\nVin a0 0 PULSE(0 0.78 10n 10n 10n 70n 200n)\n");
    for i in 1..=20 {
        writeln!(
            deck,
            "Rs{i} a{} a{i} 100\nCs{i} a{i} 0 1p\nDs{i} a{i} 0 clamp",
            i - 1
        )
        .unwrap();
    }
    deck.push_str(".tran 1n 180n 0 1n\n");
    deck
}

fn inverter() -> String {
    let mut deck = String::from(
        ".model nm nmos level=1 vto=0.4 kp=300u lambda=0.08 cbd=1f
.model pm pmos level=1 vto=-0.4 kp=100u lambda=0.08 cbd=1f
Vdd dd 0 1.8
Vin src 0 PULSE(0 1.8 1n 0.5n 0.5n 2n 6n)
Mn a0 src 0 0 nm w=8u l=0.15u
Mp a0 src dd dd pm w=24u l=0.15u
Cload a0 0 25f
",
    );
    for i in 1..=8 {
        writeln!(deck, "Rs{i} a{} a{i} 50\nCs{i} a{i} 0 50f", i - 1).unwrap();
    }
    deck.push_str(".tran 20p 12n\n");
    deck
}

#[test]
fn pod_deim_replays_diode_and_mos1_transients_with_identical_worker_reports() {
    let b = Bench::new();
    for (deck, order, dimension) in [(diodes(), "6", 20.), (inverter(), "5", 9.)] {
        b.deck(&deck);
        let args = [
            "pdk",
            "rc",
            "--netlist",
            "case.sp",
            "--method",
            "pod-deim",
            "--order",
            order,
        ];
        let doc = certified(&b, &args);
        let summary = &doc["summary"];
        assert_eq!(summary["method"].string(), "pod-deim");
        assert_eq!(summary["original_order"].number(), dimension);
        assert!(summary["snapshots"].number() > 150.);
        let energy = summary["energy_captured"].number();
        let error = summary["trajectory_relative_error"].number();
        assert!((0.999..=1.).contains(&energy));
        // The orthogonal projection is a lower bound on any lifted replay.
        assert!(error > 0. && error < 1e-4 && error.powi(2) + 1e-13 >= 1. - energy);
        let nodes = summary["state_nodes"].array();
        let indices = summary["deim_indices"].array();
        assert!(!indices.is_empty() && indices.len() < nodes.len());
        let peak = summary["deim_interpolation_error_a"].number();
        assert!(summary["deim_relative_error"].number() < 5e-4);
        if deck.contains("Mn ") {
            // The inverter's two MOS devices contribute to one free KCL row.
            assert_eq!(indices.len(), 1);
            assert_eq!(nodes[indices[0].number() as usize].string(), "a0");
            assert!(peak < 1e-14);
        } else {
            assert!(indices.len() > 1 && peak > 0.);
        }
        let probes = nodes
            .iter()
            .map(|name| format!("v({})", name.string()))
            .collect::<Vec<_>>()
            .join(",");
        let csv = b.ok(&["sim", "case.sp", "--probe", &probes, "--threads", "1"]);
        let last = csv.lines().last().unwrap().split(',').skip(1);
        let mut endpoint_error = 0_f64;
        for (i, v) in last.enumerate() {
            let v: f64 = v.parse().unwrap();
            assert!((summary["reference_final_v"].at(i) - v).abs() < 1e-9);
            endpoint_error = endpoint_error.max((summary["reduced_final_v"].at(i) - v).abs());
        }
        assert!(endpoint_error <= summary["max_voltage_error_v"].number() + 1e-9);
        let text = b.ok(&args);
        assert!(text.contains("energy_captured=") && text.contains("deim_indices="));
    }
}

fn full_rank_replay(b: &Bench) -> Json {
    let run = |workers| {
        b.ok(&[
            "pdk",
            "rc",
            "case.sp",
            "--method",
            "pod-deim",
            "--order",
            "2",
            "--threads",
            workers,
            "--json",
        ])
    };
    let report = run("1");
    assert_eq!(report, run("4"));
    assert_eq!(report, run("8"));
    let doc = json::parse(&report);
    let s = &doc["summary"];
    assert_eq!(s["original_order"].number(), 2.);
    assert_eq!(s["reduced_order"].number(), 2.);
    assert!(s["max_voltage_error_v"].number() < 1e-9, "{report}");
    assert!(s["trajectory_relative_error"].number() < 1e-9, "{report}");
    doc
}

fn check_half_volt_jump(network: &str) {
    let b = Bench::new();
    b.deck(&format!(
        "Vin in 0 PWL(0 0 10u 0 10u 1 50u 1)
{network}
D1 b 0 dd
.model dd d is=1e-14
.tran 0.5u 50u"
    ));
    let run = |workers| b.ok(&["sim", "case.sp", "--probe", "v(a)", "--threads", workers]);
    let csv = run("1");
    assert_eq!(csv, run("4"));
    assert_eq!(csv, run("8"));
    // Check the right limit in the full trajectory. The replay certificate
    // bounds the lifted error at every accepted point, including this edge.
    let mut samples = csv.lines().skip(1).map(|row| {
        let (t, v) = row.split_once(',').unwrap();
        (t.parse::<f64>().unwrap(), v.parse::<f64>().unwrap())
    });
    let (t, before) = samples.nth(18).unwrap();
    assert!((t - 9.5e-6).abs() < 1e-18 && before.abs() < 1e-9);
    let (t, edge) = samples.next().unwrap();
    assert!(
        (t - 10e-6).abs() < 1e-18 && (edge - 0.5).abs() < 1e-9,
        "{t} {edge}"
    );
    full_rank_replay(&b);
}

#[test]
fn pod_deim_conserves_charge_across_a_capacitively_coupled_step() {
    check_half_volt_jump("C1 in a 1n\nC2 a 0 1n\nR1 a 0 1k\nR2 a b 1k\nC3 b 0 1n");
}

#[test]
fn pod_deim_updates_resistive_nodes_at_the_step() {
    // A capacitor at b mixes the dynamic and algebraic rows in POD coordinates.
    check_half_volt_jump("R1 in a 1k\nR2 a b 1k\nC3 b 0 1n");
    // Purely resistive divider with an independent, biased diode branch.
    check_half_volt_jump("R1 in a 1k\nR2 a 0 1k\nVbias bias 0 1\nR3 bias b 1k");
}

#[test]
fn pod_deim_replays_a_mains_rectifier_at_full_rank() {
    let b = Bench::new();
    for peak in [48, 325] {
        b.deck(&format!(
            "Vin in 0 sin(0 {peak} 50)
Rs in a 1
D1 a out dd
C1 out 0 100u
RL out 0 1k
.model dd d is=1n n=1.8
.tran 100u 40m"
        ));
        let doc = json::parse(&b.ok(&[
            "pdk",
            "rc",
            "case.sp",
            "--method",
            "pod-deim",
            "--order",
            "2",
            "--threads",
            "1",
            "--json",
        ]));
        let s = &doc["summary"];
        assert!(s["trajectory_relative_error"].number() < 1e-7, "{s:?}");
        assert!(s["max_voltage_error_v"].number() < 1e-6, "{s:?}");
    }
}

#[test]
fn pod_deim_full_rank_lands_on_the_incoming_pwl_step() {
    let b = Bench::new();
    let voltage = "Vin in 0 PWL(0 0 10u 0 10u 1 50u 1)\nR1 in a 1k";
    let current = "Iin 0 a PWL(0 0 10u 0 10u 1m 50u 1m)\nR1 a 0 1k";
    for (source, stop) in [(voltage, "10.2u"), (voltage, "50u"), (current, "50u")] {
        b.deck(&format!(
            "{source}
C1 a 0 1n
R2 a b 1k
C2 b 0 1n
D1 b 0 dd
.model dd d is=1e-14
.tran 0.5u {stop}"
        ));
        let doc = full_rank_replay(&b);
        let s = &doc["summary"];
        if stop == "10.2u" {
            // Independent tight-tolerance transient, 0.2 us into the step.
            assert!((s["reduced_final_v"].at(0) - 0.1659).abs() < 1e-4);
            assert!((s["reduced_final_v"].at(1) - 0.0165).abs() < 1e-4);
        }
    }
}

#[test]
fn pod_deim_current_drive_and_junction_charge_replay_at_full_rank() {
    let b = Bench::new();
    for method in ["be", "gear", "trap", "trbdf2"] {
        b.deck(&format!(
            ".model clamp d(is=1p n=1.5 cjo=10p)
I1 0 x SIN(0.1m 0.9m 2Meg)
R1 x 0 1k
D1 x 0 clamp
C1 x 0 10p
.options method={method}
.tran 1n 1u"
        ));
        let args = [
            "pdk", "rc", "--method", "pod-deim", "--order", "1", "case.sp", "--json",
        ];
        let doc = json::parse(&b.ok(&args));
        let summary = &doc["summary"];
        assert_eq!(summary["energy_captured"].number(), 1.);
        assert_eq!(summary["deim_interpolation_error_a"].number(), 0.);
        assert!(
            summary["max_voltage_error_v"].number() < 1e-7,
            "{method} {summary:?}"
        );
    }
}

#[test]
fn methods_fail_closed_on_invalid_requests_and_inadequate_reductions() {
    let b = Bench::new();
    let reject = |deck: &str, method: &str, order: &str, code: i32, reason: &str| {
        b.deck(deck);
        let mut args = vec![
            "pdk",
            "rc",
            "--netlist",
            "case.sp",
            "--method",
            method,
            "--order",
            order,
            "--json",
        ];
        if method == "prima" {
            args.extend(["--ports", "a0,a10"]);
        }
        let out = b.run(&args, false);
        let text = String::from_utf8(out.stdout).unwrap();
        let doc = json::parse(&text);
        assert_eq!(out.status.code(), Some(code), "{text}");
        assert_eq!(
            doc["status"].string(),
            if code == 1 { "FAIL" } else { "ERROR" }
        );
        assert!(text.contains(reason), "{text}");
        assert!(!text.contains("\"g_r\""));
        assert!(doc["artifacts"].array().is_empty());
    };
    let rc = ladder(false);
    let nonlinear = diodes();
    for (method, deck) in [("prima", &rc), ("pod-deim", &nonlinear)] {
        reject(deck, method, "0", 2, "--order");
        reject(deck, method, "21", 3, "exceeds circuit dimension");
    }
    reject(&nonlinear, "prima", "3", 3, "passive");
    reject(
        "R1 a0 a10 -100\nR2 a0 a10 50\nC1 a10 0 1p",
        "prima",
        "2",
        3,
        "positive resistance",
    );
    reject(
        "R1 a0 a10 50\nC1 a10 0 1p\nC2 a10 0 -0.5p",
        "prima",
        "2",
        3,
        "nonnegative",
    );
    reject(&rc, "pod-deim", "3", 3, "diodes or MOS1");
    reject(
        "V1 a b 1\nR1 a 0 1k\nD1 b 0\n.tran 1n 1u",
        "pod-deim",
        "1",
        3,
        "grounded voltage",
    );
    reject("V1 in 0 1\nR1 in x 1k\nD1 x 0", "pod-deim", "1", 3, ".tran");
    reject(&rc, "prima", "2", 1, "max_transfer_error");
    reject(&nonlinear, "pod-deim", "1", 1, "energy_captured");
}

#[test]
fn aliases_keep_default_rc_export_and_document_both_methods() {
    let b = Bench::new();
    b.deck("R1 pin mid 20\nR2 mid 0 80\nC1 0 mid 10p");
    let flags = [
        "--netlist",
        "case.sp",
        "--ports",
        "pin",
        "--subckt-out",
        "model.subckt",
    ];
    b.ok(&[&["pdk", "rc"][..], &flags].concat());
    let model = b.text("model.subckt");
    let help = b.ok(&["pdk", "rc", "--help"]);
    for cmd in ["rom", "reduce"] {
        assert!(b.error(&[cmd, "--help"]).contains("replaced_by pdk rc"));
        assert!(b
            .error(&[&[cmd][..], &flags].concat())
            .contains("replaced_by pdk rc"));
        assert_eq!(model, b.text("model.subckt"));
    }
    assert!(help.contains("--method prima|pod-deim"));
    assert!(b
        .error(&["pdk", "rc", "case.sp", "--method", "unknown", "--order", "1"])
        .contains("--method"));
}

#[test]
fn prima_preserves_a_dc_open_line_next_to_a_loaded_line() {
    let b = Bench::new();
    let mut deck = String::new();
    for (s, a, b) in [("x", "a", "b"), ("y", "c", "d")] {
        let mut p = a.to_owned();
        for i in 0..20 {
            let q = if i == 19 {
                b.to_owned()
            } else {
                format!("{s}{}", i + 1)
            };
            writeln!(deck, "R{s}{i} {p} {q} 5\nC{s}{i} {q} 0 2f").unwrap();
            p = q;
        }
    }
    for i in 1..20 {
        writeln!(deck, "Cc{i} x{i} y{i} 2f").unwrap();
    }
    for load in ["10k", "2.2k"] {
        b.deck(&format!("{deck}Rload b 0 {load}"));
        for order in ["8", "12", "16"] {
            let run = |workers| {
                let report = b.ok(&[
                    "pdk",
                    "rc",
                    "case.sp",
                    "--ports",
                    "a,b,c,d",
                    "--fmax",
                    "20G",
                    "--method",
                    "prima",
                    "--order",
                    order,
                    "--threads",
                    workers,
                    "--json",
                ]);
                let doc = json::parse(&report);
                assert!(matches!(doc["summary"]["passive"], Json::True));
                assert!(doc["summary"]["max_transfer_error"].number() <= 1e-4);
                // The serialized pencil uses round-trip precision.
                report.split_once("\"summary\":").unwrap().1.to_owned()
            };
            let one = run("1");
            assert_eq!(one, run("4"));
            assert_eq!(one, run("8"));
        }
    }
}
