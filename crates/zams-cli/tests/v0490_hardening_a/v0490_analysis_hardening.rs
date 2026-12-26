//! Public CLI regressions for sweep validation, probe binding and ordered output.
#[path = "../support/variation.rs"]
mod support;

use std::process::Command;
use support::{
    json::{parse, Json},
    Fixture,
};

const DIVIDER: &str = "Vin in 0 DC 2 AC 1
R1 in out 1k
R2 out 0 1k";
const RC: &str = "Vin in 0 DC 2 AC 1
R1 in out 1k
R2 out 0 1k
C1 out 0 1u";
const LOOP: &str = "Rp p 0 1k
Rn n 0 1k
Cp p 0 1u
G1 p 0 n 0 8m
Vprobe p n 0";
const PORTS: &str = "P1 a 0 port=1
P2 b 0 port=2
R1 a b 50
C1 b 0 1p";

fn deck(circuit: &str, cards: &str) -> Fixture {
    Fixture::new(&format!("Analysis regression\n{circuit}\n{cards}\n.end\n"))
}

fn reject(f: &Fixture, args: &[&str], code: i32, reason: &str) {
    for json in [false, true] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args(args)
            .args(["--netlist", "test.sp"])
            .args(json.then_some("--json"))
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            err.contains(reason) && !err.contains("panicked"),
            "{args:?} {err}"
        );
        let stdout = String::from_utf8(out.stdout).unwrap();
        if json {
            let doc = parse(&stdout);
            assert_eq!(doc["exit_code"].number(), f64::from(code));
            assert!(doc["runs"].array().is_empty(), "{stdout}");
            assert!(doc["artifacts"].array().is_empty(), "{stdout}");
            assert!(
                doc["diagnostics"].array().iter().any(|d| {
                    d["severity"].string() == "error" && d["message"].string().contains(reason)
                }),
                "{stdout}"
            );
        } else {
            assert!(stdout.is_empty(), "{stdout}");
        }
    }
}

const GRIDS: &[(&str, &str, &[&str])] = &[
    (RC, ".ac", &["ac", "--probe", "v(out)"]),
    (RC, ".noise V(out) Vin", &["noise"]),
    (LOOP, ".stb Vprobe", &["stb"]),
    (PORTS, ".sp", &["sp"]),
    (RC, ".sens V(out) AC", &["sens"]),
];

#[test]
fn malformed_frequency_cards_and_overrides_fail_before_output() {
    for &(circuit, card, args) in GRIDS {
        for (grid, reason) in [
            ("lin 0 1 10", "positive integer"),
            ("dec 2 0 10", "positive"),
            ("oct 1 -1 10", "positive"),
            ("lin 2 10 1", "below start"),
        ] {
            reject(&deck(circuit, &format!("{card} {grid}")), args, 3, reason);
        }
        let f = deck(circuit, &format!("{card} lin 1 10 10"));
        for (start, stop, count, reason) in [
            ("1", "10", "0", "--points"),
            ("1", "1", "2", "point"),
            ("1", "10", "1", "point"),
            ("1", "10", "1000001", "point limit"),
            ("1", "1.0000000000000002", "3", "spacing"),
            ("NaN", "1", "2", "finite number"),
            ("1", "Inf", "2", "finite number"),
        ] {
            let grid = ["--start", start, "--stop", stop, "--points", count];
            reject(&f, &[args, &grid].concat(), 3, reason);
        }
        reject(&f, &[args, &["--start", "1e-310"]].concat(), 3, "subnormal");
        // Native LIN counts are samples, and equal endpoints collapse to one.
        let one = f.run(&[args, &["--netlist", "test.sp"]].concat(), 0);
        let equal = deck(circuit, &format!("{card} lin 7 10 10"));
        assert_eq!(
            one,
            equal.run(&[args, &["--netlist", "test.sp"]].concat(), 0)
        );
        assert!(one.lines().count() > 1);
    }
}

#[test]
fn log_ac_rejects_nonpositive_bounds_and_lin_keeps_dc() {
    let f = deck(RC, ".ac lin 2 0 10");
    let ac = ["ac", "--probe", "v(out)"];
    for (lo, hi) in [
        ("0", "10"),
        ("-1", "10"),
        ("0", "0"),
        ("1", "-1"),
        ("10", "1"),
    ] {
        let grid = [
            "--start", lo, "--stop", hi, "--points", "2", "--scale", "log",
        ];
        reject(
            &f,
            &[ac.as_slice(), &grid].concat(),
            3,
            "positive frequencies",
        );
    }
    let args = ["ac", "test.sp", "--probe", "v(out)"];
    let csv = f.run(&args, 0);
    assert_eq!(csv.lines().nth(1), Some("0,0.5,0,0.5,0"));
    let grid = [
        "--start", "0", "--stop", "10", "--points", "2", "--scale", "lin",
    ];
    assert_eq!(csv, f.run(&[args.as_slice(), &grid].concat(), 0));
}

#[test]
fn spectre_noise_checks_the_merged_grid() {
    let circuit = "simulator lang=spectre
vin (in 0) vsource dc=2 mag=1
r1 (in out) resistor r=1k
r2 (out 0) resistor r=1k
n (out 0) noise iprobe=vin start=1 stop=10 dec=1";
    let bad = Fixture::new(&format!("{circuit} values=[0 1 2 10]\n"));
    for args in [&["noise"][..], &["sens", "--analysis", "noise"]] {
        reject(&bad, args, 3, "positive finite frequencies");
    }
    let valid = Fixture::new(&format!("{circuit} values=[1 2 5 10]\n"));
    compare_threads(&valid, &["noise"], 4);
    let csv = valid.run(&["noise", "test.sp"], 0);
    let hz: Vec<_> = csv
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap().0)
        .collect();
    assert_eq!(hz, ["1", "2", "5", "10"]);
}

#[test]
fn dc_step_direction_singletons_and_list_repeats() {
    for (range, reason) in [
        ("0 1 0", "nonzero"),
        ("1 1 -0", "nonzero"),
        ("1 0 1", "negative"),
        ("0 1 -1", "positive"),
        ("list", "at least one"),
        ("0 1 1 Vin 0 1 1", "distinct"),
    ] {
        reject(
            &deck(RC, &format!(".dc Vin {range}")),
            &["dc", "--probe", "v(out)"],
            3,
            reason,
        );
    }
    let f = deck(RC, ".dc Vin 2 2 1");
    for (start, stop, step) in [("0", "1", "0"), ("1", "0", "-0")] {
        reject(
            &f,
            &[
                "dc", "--probe", "v(out)", "--source", "Vin", "--start", start, "--stop", stop,
                "--step", step,
            ],
            3,
            "nonzero",
        );
    }
    let args = ["dc", "test.sp", "--probe", "v(out)"];
    assert_eq!(f.run(&args, 0), "source_value,v(out)\n2,1\n");
    let list = deck(RC, ".dc Vin list 2 0 2 2");
    assert_eq!(
        list.run(&args, 0),
        "source_value,v(out)\n2,1\n0,0\n2,1\n2,1\n"
    );
}

#[test]
fn bad_probes_and_sources_do_not_publish_any_columns() {
    let f = deck(
        RC,
        ".op\n.ac lin 2 1 10\n.noise V(out) Vin lin 1 1 1\n.sens V(out)",
    );
    for cmd in ["ac", "dc", "op"] {
        for (list, reason) in [
            ("v(in),v(missing)", "missing"),
            ("v(out),i(missing)", "missing"),
            ("v(out),V(OUT)", "duplicate probe"),
            ("i(Vin),v(out),I(VIN)", "duplicate probe"),
        ] {
            let mut args = vec![cmd, "--probe", list];
            if cmd != "op" {
                reject(&f, &args, 3, reason);
            }
            args.extend(["--raw-out", "invalid.raw"]);
            let reason = if reason == "duplicate probe" {
                "ambiguous RAW variable name"
            } else {
                reason
            };
            reject(&f, &args, 3, reason);
            assert!(!f.0.join("invalid.raw").exists());
        }
    }
    for args in [
        &["noise", "--probe", "v(out,missing)"][..],
        &["sens", "--probe", "v(missing)"],
        &["ac", "--pz", "--probe", "v(missing)"],
        &["ac", "--probe", "v(out)", "--source", "missing"],
        &["noise", "--source", "missing"],
    ] {
        reject(&f, args, 3, "missing");
    }
    let loop_deck = deck(LOOP, ".stb Vprobe dec 1 1 10");
    reject(&loop_deck, &["stb", "--probe", "missing"], 3, "missing");
    for mode in ["--periodic", "--loops"] {
        reject(&loop_deck, &["stb", "--fra", mode], 2, "cannot be combined");
    }
    reject(
        &loop_deck,
        &["stb", "--fra", "--start", "0"],
        3,
        "positive tones",
    );
    reject(
        &loop_deck,
        &["stb", "--diff-probes", "Vprobe,vprobe"],
        3,
        "distinct",
    );
    reject(&f, &["ac", "--probe", "v(in),"], 3, "invalid --probe");
    reject(
        &f,
        &["ac", "--probe", "v(in)", "--probe", "v(out)"],
        2,
        "repeated option",
    );
}

#[test]
fn missing_readouts_and_degenerate_transfers() {
    let f = deck(RC, "");
    for args in [
        &["ac", "--start", "1"][..],
        &["noise", "--start", "1", "--source", "Vin"],
        &["stb", "--start", "1"],
        &["sens"],
        &["ac", "--pz", "--source", "Vin"],
    ] {
        reject(&f, args, 3, "probe");
    }
    reject(&f, &["sp", "--start", "1"], 3, "RF port");
    reject(
        &deck(RC, ".pz in in out 0 vol pz"),
        &["ac", "--pz"],
        3,
        "distinct input",
    );
    reject(
        &deck(RC, ".pz v(out,out) Vin"),
        &["ac", "--pz"],
        4,
        "zero transfer",
    );
    let flat = deck(DIVIDER, ".pz v(out) Vin");
    let doc = parse(&flat.run(&["ac", "--pz", "test.sp", "--format", "json"], 0));
    let rows = doc["rows"].array();
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].array()[0].string(), "summary");
    assert_eq!(rows[0].at(4), 0.5);
}

#[test]
fn design_ac_accepts_an_explicit_source() {
    let circuit = format!(".param r=1k\n{}", DIVIDER.replacen("1k", "{r}", 1));
    let f = deck(&circuit, "");
    let args = [
        "sens",
        "test.sp",
        "--design",
        "r",
        "--probe",
        "v(out)",
        "--analysis",
        "ac",
        "--source",
        "Vin",
        "--start",
        "1meg",
    ];
    let report = parse(&f.run(&args, 0));
    assert_eq!(report["payload"]["values"].at(0), 0.5);
}

#[test]
fn design_noise_checks_source_for_adjoint_and_values() {
    let circuit = format!(".param r=1k\n{}", RC.replace("1k", "{r}"));
    let f = deck(&circuit, "");
    let args = [
        "sens",
        "--design",
        "r",
        "--analysis",
        "noise",
        "--start",
        "10",
        "--source",
        "missing",
        "--probe",
        "v(out)",
    ];
    reject(&f, &args, 3, "missing");
    reject(&f, &[args.as_slice(), &["--values"]].concat(), 3, "missing");
    for pair in ["v(out);V(OUT)", "v(out);V( OUT )"] {
        reject(
            &f,
            &["sens", "--design", "r", "--probe", pair],
            3,
            "duplicate probe",
        );
    }
    for (flag, value) in [("--start", "10"), ("--source", "Vin")] {
        reject(
            &f,
            &["sens", "--design", "r", "--probe", "v(out)", flag, value],
            2,
            flag,
        );
    }
    let mut valid = args;
    valid[8] = "Vin";
    let point = |mode: &[&str]| {
        let output = f.run(&[valid.as_slice(), mode, &["test.sp"]].concat(), 0);
        parse(&output)
    };
    for (mode, method) in [(&[][..], "adjoint"), (&["--values"][..], "values")] {
        let report = point(mode);
        let payload = &report["payload"];
        assert!(payload["values"].array()[0].number() > 0.);
        assert_eq!(payload["parameters"].array()[0]["method"].string(), method);
    }
}

#[test]
fn invalid_late_corner_preserves_the_previous_artifact() {
    let f = deck(RC, ".step param f list 2 3 0 5\n.ac dec 1 {f} 100");
    let raw = f.0.join("old.raw");
    std::fs::write(&raw, "previous").unwrap();
    for threads in ["1", "4"] {
        reject(
            &f,
            &[
                "ac",
                "--probe",
                "v(out)",
                "--raw-out",
                "old.raw",
                "--threads",
                threads,
            ],
            3,
            "logarithmic start",
        );
        assert_eq!(f.bytes("old.raw"), b"previous");
    }
}

#[test]
fn overflow_is_an_error_but_undefined_port_metrics_keep_their_slots() {
    let huge = deck("I1 0 out AC 1e308\nR1 out 0 4", ".ac lin 2 1 10");
    reject(&huge, &["ac", "--probe", "v(out)"], 4, "non-finite");
    let isolated = deck(
        "P1 a 0 port=1\nP2 b 0 port=2\nRa a 0 50\nRb b 0 50",
        ".sp lin 1 1 1",
    );
    let json = parse(&isolated.run(&["sp", "test.sp", "--format", "json"], 0));
    let row = json["rows"].array()[0].array();
    assert_eq!(row.len(), json["columns"].array().len());
    assert!(row[..9].iter().all(|n| n.number().is_finite()));
    assert!(row[9..14].iter().all(|v| matches!(v, Json::Null)));
    // The SP CLI explicitly documents CSV NaN for undefined noise parameters.
    let csv = isolated.run(&["sp", "test.sp"], 0);
    let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(fields.len(), row.len());
    assert_eq!(fields[9..14], ["NaN"; 5]);
}

fn compare_report(f: &Fixture, args: &[&str]) -> Json {
    let run = |threads| {
        f.run(
            &[
                args,
                &["--netlist", "test.sp", "--threads", threads, "--json"],
            ]
            .concat(),
            0,
        )
    };
    let one = run("1");
    let four = run("4");
    let doc = parse(&one);
    // zams.result/2 must identify the actual worker count. Compare all
    // remaining bytes, including check order, summaries and diagnostics.
    assert_eq!(doc["provenance"]["threads"].number(), 1.);
    assert_eq!(parse(&four)["provenance"]["threads"].number(), 4.);
    assert_eq!(
        one.replacen(r#""threads":1"#, r#""threads":4"#, 1),
        four,
        "{args:?}"
    );
    doc
}

fn compare_threads(f: &Fixture, args: &[&str], rows: usize) {
    let run = |threads, format| {
        f.run(
            &[
                args,
                &[
                    "--netlist",
                    "test.sp",
                    "--threads",
                    threads,
                    "--format",
                    format,
                ],
            ]
            .concat(),
            0,
        )
    };
    let csv = run("1", "csv");
    assert_eq!(csv, run("4", "csv"), "{args:?}");
    assert_eq!(csv.lines().count(), rows + 1, "{args:?}");
    let width = csv.lines().next().unwrap().split(',').count();
    for line in csv.lines().skip(1) {
        assert_eq!(line.split(',').count(), width, "{line}");
        for field in line
            .split(',')
            .filter(|s| !s.is_empty() && !s.starts_with('"'))
        {
            assert!(field.parse::<f64>().unwrap().is_finite(), "{line}");
        }
    }
    let doc = compare_report(f, args);
    let table = &doc["runs"].array()[0]["table"];
    assert_eq!(table["total_rows"].number(), rows as f64);
    assert_eq!(matches!(table["truncated"], Json::True), rows > 20);
    assert_eq!(table["rows"].array().len(), rows.min(20));
    // OP and DC alias --format json to the full report.
    let native;
    let table = if matches!(args[0], "dc" | "op") {
        table
    } else {
        let one = run("1", "json");
        assert_eq!(one, run("4", "json"), "{args:?}");
        native = parse(&one);
        &native
    };
    assert_eq!(table["columns"].array().len(), width);
    assert_eq!(table["rows"].array().len(), rows);
    for row in table["rows"].array() {
        assert_eq!(row.array().len(), width);
        assert!(row
            .array()
            .iter()
            .all(|v| !matches!(v, Json::Number(n) if !n.is_finite())));
    }
}

#[test]
fn equal_frequency_fra_checks_and_pole_zero_doublets_follow_deck_order() {
    let nonlinear = format!(
        ".param r=1k\n{}\nD1 p 0 dmod\n.model dmod d(is=1u)",
        LOOP.replace("Rp p 0 1k", "Rp p 0 {r}")
    );
    let f = deck(&nonlinear, ".stb Vprobe lin 1 1k 1k");
    let report = compare_report(&f, &["stb", "--fra", "--set", "r=1k,2k,3k,4k"]);
    let rows = report["runs"].array()[0]["table"]["rows"].array();
    let checks = report["checks"].array();
    assert_eq!(checks.len(), 4);
    assert_eq!(rows.len(), 4);
    for (row, check) in rows.iter().zip(checks) {
        assert_eq!(check["value"].number(), row.at(8));
    }

    let f = deck(RC, "R3 in x 1k\nC2 x 0 1u\n.pz V(out) Vin");
    let report = compare_report(&f, &["ac", "--pz", "--temp", "20,10,40,30"]);
    let doublets = report["summary"]["doublets"].array();
    assert_eq!(doublets.len(), 4);
    for (i, entry) in doublets.iter().enumerate() {
        assert_eq!(entry["point"].number(), i as f64);
        assert_eq!(entry["pairs"].array()[0]["kind"].string(), "cancelled");
    }
}

#[test]
fn frequency_workers_and_outer_sweep_workers_preserve_every_row() {
    for (circuit, card, args, rows) in [
        (RC, ".op", &["op"][..], 1),
        (
            RC,
            ".dc Vin 2 0 -0.5",
            &["dc", "--probe", "v(out),i(Vin)"],
            5,
        ),
        (
            RC,
            ".ac dec 3 1 1k",
            &["ac", "--probe", "v(out),i(Vin)"],
            10,
        ),
        (
            RC,
            ".noise V(out) Vin dec 3 1 1k",
            &["noise", "--top-k", "2"],
            20,
        ),
        (LOOP, ".stb Vprobe dec 3 1 1k", &["stb"], 10),
        (PORTS, ".sp dec 3 1 1k", &["sp", "--mixed-mode"], 10),
        (RC, ".pz V(out) Vin", &["ac", "--pz"], 1),
        (
            RC,
            ".sens V(out) AC dec 3 1 1k",
            &["sens", "--top-k", "2"],
            20,
        ),
    ] {
        let f = deck(circuit, card);
        compare_threads(&f, args, rows);
        compare_threads(&f, &[args, &["--temp", "40,10,30,20"]].concat(), 4 * rows);
    }
}

#[test]
fn reversed_stb_warnings_follow_the_requested_point_order() {
    let reversed = LOOP.replace("Vprobe p n", "Vprobe n p");
    let f = deck(&reversed, ".param f=1\n.stb Vprobe lin 1 {f} {f}");
    let run = |workers| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "stb",
                "test.sp",
                "--set",
                "f=100,10,1k,20",
                "--threads",
                workers,
            ])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stderr).unwrap()
    };
    let serial = run("1");
    assert_eq!(serial.matches("negative real loop gain").count(), 4);
    assert_eq!(serial, run("4"));
    let batch = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .arg("test.sp")
        .output()
        .unwrap();
    assert!(batch.status.success(), "{batch:?}");
    assert_eq!(
        String::from_utf8_lossy(&batch.stderr)
            .matches("negative real loop gain")
            .count(),
        1
    );
}

#[test]
fn lut_requires_distinct_axes_and_preserves_binary_and_json_order() {
    let mos = ".param len=1u body=0
VD d 0 1
VG g 0 1
VB 0 b {body}
.model dut nmos level=1 vto=0.55 kp=100u cgso=2.3e-10 cgdo=1.1e-10
M1 d g 0 b dut w=2u l={len}";
    let args = [
        "dc",
        "--gm-id",
        "--set",
        "len=1u,500n",
        "--set",
        "body=0.2,0",
        "--lut-axes",
        "L=len,VGS=VG,VDS=VD,VSB=body",
        "-o",
        "grid.npy",
    ];
    let flat = deck(mos, ".dc VG 1 1 0.3 VD 0.4 0.8 0.4");
    reject(&flat, &args, 2, "at least two finite values");
    for file in ["grid.npy", "grid.axes.json"] {
        assert!(!flat.0.join(file).exists());
    }
    let f = deck(mos, ".dc VG 0.6 1.2 0.3 VD 0.4 0.8 0.4");
    for duplicate in ["L=len,VSB=LEN", "VGS=VG,VDS=vg"] {
        let mut bad = args;
        bad[7] = duplicate;
        reject(&f, &bad, 2, "distinct");
    }
    reject(
        &f,
        &[args.as_slice(), &["--format", "yaml"]].concat(),
        2,
        "--format",
    );
    assert!(!f.0.join("grid.npy").exists());
    assert!(!f.0.join("grid.axes.json").exists());
    let export = |threads| {
        f.run(
            &[
                args.as_slice(),
                &["--netlist", "test.sp", "--threads", threads],
            ]
            .concat(),
            0,
        );
        (f.bytes("grid.npy"), f.bytes("grid.axes.json"))
    };
    let data = export("1");
    assert_eq!(data, export("4"));
    assert!(data.0.starts_with(b"\x93NUMPY"));
    assert_eq!(
        parse(std::str::from_utf8(&data.1).unwrap())["VGS"]
            .array()
            .len(),
        3
    );
}
