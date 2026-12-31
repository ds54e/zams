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
    // zams.result/3 must identify the actual worker count. Compare all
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

#[test]
fn zero_design_offsets_use_device_and_model_scales() {
    let offsets = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/0962/offset.sp"
    ));
    let doc = parse(&offsets.run(
        &[
            "sens",
            "test.sp",
            "--design",
            "dr,dtmp,drs",
            "--probe",
            "v(a);v(b);v(c)",
        ],
        0,
    ));
    let data = &doc["payload"];
    let columns = data["parameters"].array();
    assert_eq!(columns[0]["method"].string(), "adjoint");
    assert_eq!(columns[2]["method"].string(), "central_fd");
    let current = (1. - data["values"].at(2)) / 1000.;
    let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
    let drs = current * 1000. / (1010. + vt / current);
    for (i, expected) in [-2.5e-6, -2.5e-4, drs].into_iter().enumerate() {
        let d = &columns[i]["derivatives"];
        assert!((d.at(i) / expected - 1.).abs() < 1e-5, "{d:?}");
        assert_eq!(d.at((i + 1) % 3), 0.);
        assert_eq!(d.at((i + 2) % 3), 0.);
    }

    for (r, offset) in [(1e5, "sin(x)"), (1e20, "x")] {
        let f = deck(
            &format!(".param x=0\nV1 in 0 1\nR1 in a {{{r:e}+{offset}}}\nR2 a 0 {r:e}"),
            ".op",
        );
        let doc = parse(&f.run(&["sens", "test.sp", "--design", "x", "--probe", "v(a)"], 0));
        let d = doc["payload"]["parameters"].array()[0]["derivatives"].at(0);
        assert!((d * (-4. * r) - 1.).abs() < 1e-6, "{r}: {d}");
    }

    let cjo = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/0962/cjo.sp"
    ));
    let doc = parse(&cjo.run(
        &[
            "sens",
            "test.sp",
            "--design",
            "dcj",
            "--analysis",
            "ac",
            "--source",
            "V1",
            "--start",
            "1g",
            "--probe",
            "v(c)",
        ],
        0,
    ));
    // At zero bias, |H| = 1 / hypot(1 + R g, omega R C).
    let gain = doc["payload"]["values"].at(0);
    let expected = -(std::f64::consts::TAU * 1e9 * 1000.).powi(2) * 20e-15 * gain.powi(3);
    let d = doc["payload"]["parameters"].array()[0]["derivatives"].at(0);
    assert!((d / expected - 1.).abs() < 1e-6, "{d} vs {expected}");
}

#[test]
fn design_perturbs_table_columns_and_preserves_other_bindings() {
    let src = include_str!("../../../../tests/fixtures/issues/1058/table.sp");
    let table = Fixture::new(src);
    let args = ["sens", "test.sp", "--design", "rr", "--probe", "v(out)"];
    for analysis in ["dc", "ac", "tran", "noise"] {
        let mut cmd = args.to_vec();
        cmd.extend(["--analysis", analysis]);
        let noise = analysis == "noise";
        if noise || analysis == "ac" {
            cmd.extend(["--start", "1k", "--source", "V1"]);
        }
        let doc = parse(&table.run(&cmd, 0));
        let p = &doc["payload"]["parameters"].array()[0];
        assert_eq!(p["value"].number(), 3000.);
        let expected = if noise {
            // Output PSD is 4 k T times the parallel resistance.
            4. * 1.380649e-23 * 300.15 / 16.
        } else {
            assert_eq!(doc["payload"]["values"].at(0), 0.25);
            -1. / 16000.
        };
        let d = p["derivatives"].at(0);
        assert!((d / expected - 1.).abs() < 1e-7, "{analysis}: {d}");
    }
    let multi = Fixture::new(&src.replace("3k 1k", "3k 1k\n4k 2k"));
    let csv = multi.run(&["dc", "test.sp", "--set", "RR=2k", "--probe", "v(out)"], 0);
    assert_eq!(
        csv,
        "cases,rr,load,v(out)\n0,2000,1000,0.3333333333333333\n1,2000,2000,0.5\n"
    );
    multi.run(&args, 2);
    let columns = src
        .replace("cases rr load", "cases rr load spare")
        .replace("3k 1k", "3k 1k 0");
    let design = [
        "sens",
        "test.sp",
        "--design",
        "rr,load,spare",
        "--probe",
        "v(out)",
    ];
    // Each column must bind a parameter. Referencing spare in a separate
    // expression keeps it free without changing the divider or its gradient.
    let unbound = Fixture::new(&columns.replace(".param rr=1k load=2k", ""));
    unbound.run(&design, 2);
    let undeclared =
        Fixture::new(&columns.replace(".param rr=1k load=2k", ".param monitor={spare}"));
    let doc = parse(&undeclared.run(&design, 0));
    let p = doc["payload"]["parameters"].array();
    assert_eq!(p[0]["derivatives"].at(0), -0.0000625);
    assert_eq!(p[1]["derivatives"].at(0), 0.0001875);
    assert_eq!(p[2]["value"].number(), 0.);
    assert_eq!(p[2]["derivatives"].at(0), 0.);
    table.run(
        &["dc", "test.sp", "--set", "rr=2k,5k", "--probe", "v(out)"],
        3,
    );
}

#[test]
fn ac_sensitivity_selects_ac_sweeps_and_alter_epochs() {
    let src = include_str!("../../../../tests/fixtures/issues/1074/ac.scs");
    let ac = |net: &str| {
        Fixture::new(net).run(
            &["sens", "test.sp", "--probe", "v(out)", "--start", "1k"],
            0,
        )
    };
    let swept = ac(src);
    assert!(swept.starts_with("gg,frequency_hz,"));
    let explicit = Fixture::new(&format!(
        "{src}simulator lang=spice\n.sens v(out) AC LIN 1 1k 1k\n"
    ));
    assert_eq!(explicit.run(&["sens", "test.sp"], 0), swept);
    let rows = |csv: &str| {
        csv.lines()
            .filter(|l| l.contains("\"r2\""))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        rows(&swept),
        [
            "1,1000,\"r2\",1000,0.00025,0",
            "2,1000,\"r2\",2000,0.0001111111111111111,0",
        ]
    );
    let dc = ac(&src.replace("ac start=1k stop=1k dec=1", "dc"));
    assert!(dc.starts_with("frequency_hz,"));
    assert_eq!(rows(&dc), ["1000,\"r2\",1000,0.00025,0"]);
    let base = src.split_once("s1 sweep").unwrap().0;
    let alter = ac(&format!(
        "{base}n1 ac freq=1k\na1 alter param=gg value=2\nn2 ac freq=1k\n"
    ));
    assert!(alter.starts_with("alter,frequency_hz,"));
    assert_eq!(
        rows(&alter),
        [
            "0,1000,\"r2\",1000,0.00025,0",
            "1,1000,\"r2\",2000,0.0001111111111111111,0",
        ]
    );
}

#[test]
fn short_steps_preserve_ramp_crossing_and_mismatch() {
    let clock = include_str!("../../../../tests/fixtures/issues/1022/clk.sp");
    let ramp = clock
        .lines()
        .filter(|l| !l.contains("ck "))
        .collect::<Vec<_>>()
        .join("\n");
    for net in [clock.to_owned(), ramp.replace("100n", "16n")] {
        let doc = parse(&Fixture::new(&net).run(
            &[
                "mismatch",
                "tran",
                "test.sp",
                "--probe",
                "v(o)",
                "--threshold",
                "0.5",
                "--format",
                "json",
            ],
            0,
        ));
        let row = &doc["rows"].array()[0];
        // At 51 time constants the ramp lags by RC. The draw moves
        // the crossing by C * sigma_R = 10 nF * 50 ohm.
        assert!((row.at(1) / 510e-6 - 1.).abs() < 1e-8, "{row:?}");
        assert!((row.at(3) / 0.5e-6 - 1.).abs() < 1e-6, "{row:?}");
    }
}

#[test]
fn zero_drop_resistor_ac_sensitivity_and_mismatch() {
    let rc = include_str!("../../../../tests/fixtures/issues/1173/rc.sp");
    let control = "0.02*abs(v(out,z))";
    // -Z/(R0+Z)^2 with Z = 2300 + 1/(j omega C).
    let expected = [-1.994643209098649e-4, -6.026931996769678e-5];
    let sens =
        |net: &str| parse(&Fixture::new(net).run(&["sens", "test.sp", "--format", "json"], 0));
    for law in [
        control,
        "1u*abs(v(out,z))",
        "0.02*(1-exp(-abs(v(out,z))))",
        "-0.02*abs(v(out,z))",
    ] {
        let doc = sens(&rc.replace(control, law));
        let row = doc["rows"]
            .array()
            .iter()
            .find(|r| r.array()[1].string() == "r0")
            .unwrap();
        for (i, d) in expected.iter().enumerate() {
            assert!((row.at(3 + i) / d - 1.).abs() < 1e-9, "{row:?}");
        }
    }
    let draws = rc
        .replace("out 1k", "out {agauss(1000,10,1)}")
        .replace(".sens v(out) ac", ".ac");
    let doc = parse(&Fixture::new(&draws).run(
        &[
            "mismatch", "ac", "test.sp", "--probe", "v(out)", "--format", "json",
        ],
        0,
    ));
    let row = &doc["rows"].array()[0];
    for (i, d) in expected.iter().enumerate() {
        assert!((row.at(4 + i) / (10. * d) - 1.).abs() < 1e-9, "{row:?}");
    }
    // Zero DC drop does not erase the mixed derivative of a smooth control.
    let doc = sens(
        &rc.replace(control, "0.02*v(ctrl)")
            .replace("Cc z", "Vctrl ctrl 0 0\nCc z"),
    );
    let axis = |key| {
        doc["rows"]
            .array()
            .iter()
            .find(|r| r.array()[1].string() == key)
            .unwrap()
    };
    for col in [3, 4] {
        assert!((axis("vctrl.dc").at(col) / axis("ra").at(col) - 40.).abs() < 1e-8);
    }
}

#[test]
fn unresolved_design_and_mismatch_metrics_are_inconclusive() {
    let rc = Fixture::new(include_str!("../../../../tests/fixtures/issues/1208/rc.sp"));
    let loop_deck = Fixture::new(include_str!(
        "../../../../tests/fixtures/issues/1208/loop.sp"
    ));
    let missing = |f: &Fixture, args: &[&str]| {
        let doc = parse(&f.run(&[args, &["--json"]].concat(), 5));
        assert_eq!(doc["status"].string(), "INCONCLUSIVE");
        assert_eq!(doc["exit_code"].number(), 5.);
        assert_eq!(
            doc["diagnostics"].array()[0]["code"].string(),
            "INCONCLUSIVE"
        );
        assert!(doc["runs"].array().is_empty());
    };
    let design = |parameter, analysis, name| {
        [
            "sens",
            "test.sp",
            "--design",
            parameter,
            "--analysis",
            analysis,
            "--probe",
            name,
        ]
    };
    for extra in [&["--values"][..], &[]] {
        missing(
            &rc,
            &[&design("r", "tran", "rise(b,5)")[..], extra].concat(),
        );
        rc.run(
            &[&design("r", "tran", "rise(b,0.5)")[..], extra].concat(),
            0,
        );
        for metric in ["ugbw", "pm", "gm"] {
            missing(
                &loop_deck,
                &[&design("g", "stb", metric)[..], extra].concat(),
            );
        }
    }
    let timing = [
        "mismatch",
        "tran",
        "test.sp",
        "--probe",
        "v(b)",
        "--threshold",
    ];
    missing(&rc, &[&timing[..], &["5"]].concat());
    missing(
        &rc,
        &[
            &timing[..],
            &["0.5", "--trigger", "v(a)", "--trigger-threshold", "5"],
        ]
        .concat(),
    );
    rc.run(&[&timing[..], &["0.5"]].concat(), 0);
    // A separate DC bias and waveform require paired draw solves. Their
    // worker diagnostic must preserve the missing crossing status too.
    let paired = deck(
        "V1 a 0 DC 0 SIN(0 1 1meg)\nR1 a b {agauss(1k,50,1)}\nC1 b 0 1n",
        ".tran 10n 10u",
    );
    missing(&paired, &[&timing[..], &["5"]].concat());
    loop_deck.run(&design("g", "stb", "bogus"), 2);
}

#[test]
fn forced_winding_mismatch_starts_at_outgoing_voltage() {
    let source = include_str!("../../../../tests/fixtures/issues/1231/choke.sp");
    let coefficient = "L='100u*(1+0*i(L1))'";
    let w = std::f64::consts::TAU * 1e6;
    let a = 1e-3 * w * 100e-6;
    let args = [
        "mismatch",
        "tran",
        "test.sp",
        "--probe",
        "v(b)",
        "--threshold",
    ];
    for (law, k) in [
        (coefficient, 0.),
        ("flux='100u*x'", 0.),
        ("100u", 0.),
        ("L='100u*(1+0.5*i(L1))'", 0.5e-3),
    ] {
        let net = source.replace(coefficient, law);
        for step in ["1n", "5n"] {
            let f = Fixture::new(&net.replace("1n 2u", &format!("{step} 2u")));
            for edge in ["rising", "falling"] {
                let doc = parse(&f.run(
                    &[&args[..], &["1", "--direction", edge, "--json"]].concat(),
                    5,
                ));
                assert!(doc["diagnostics"].array()[0]["message"]
                    .string()
                    .contains("crossing not found"));
            }
        }

        // At 1 kohm the first rising crossing satisfies
        // sin(theta) + a (1 + k sin(theta)) cos(theta) = 0.8.
        // Differentiate that equation for a 10 ohm standard deviation.
        let slope = |t: f64| t.cos() - a * t.sin() + a * k * (2. * t).cos();
        let mut theta = (0.8 / a.hypot(1.)).asin() - a.atan();
        for _ in 0..3 {
            theta -= (theta.sin() + a * (1. + k * theta.sin()) * theta.cos() - 0.8) / slope(theta);
        }
        let sensitivity = -0.01 * theta.sin() / (w * slope(theta));
        let f = Fixture::new(&net.replace("50,3,3", "1k,30,3"));
        let doc = parse(
            &f.run(
                &[
                    &args[..],
                    &["0.8", "--direction", "rising", "--format", "json"],
                ]
                .concat(),
                0,
            ),
        );
        let row = &doc["rows"].array()[0];
        assert!(
            (row.at(1) / (theta / w) - 1.).abs() < 1e-5,
            "{law}: {row:?}"
        );
        assert!(
            (row.at(4) / sensitivity - 1.).abs() < 2e-3,
            "{law}: {row:?}"
        );
    }
}
