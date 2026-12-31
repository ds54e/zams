//! Exercise the real CLI and independently read each deck's .measure result.
#[allow(dead_code)]
#[path = "support/oracle.rs"]
mod oracle;
#[path = "support/result.rs"]
mod result;
#[path = "support/variation.rs"]
mod support;

use std::{fs, path::Path, process::Command};
use support::{
    json::{parse, Json},
    Fixture,
};

fn comparable(mut output: std::process::Output) -> std::process::Output {
    output.stdout =
        result::serial_provenance(std::str::from_utf8(&output.stdout).unwrap()).into_bytes();
    output
}

const RC: &str = "* two-pole ramp response
.param drive=700
Vin in 0 PWL(0 0 2n 1)
R1 in mid {drive}
C1 mid 0 0.4p
R2 mid out 1.2k
C2 out 0 0.6p
.tran 2p 2n
.options method=trap reltol=1e-8 vntol=1e-12
.sens V(out)
.end
";

const MOS: &str = "* PMOS gain stage with a shared model
Vbias vdd 0 PWL(0 1.2 2n 1.2)
Vsig gate 0 PWL(0 .64 2n .44)
Rload 0 out 2k
M1 out gate vdd vdd p1 w=10u l=1u
Cload out 0 .4p
M2 sibling gate vdd vdd p1 w=5u l=1u
R2 0 sibling 2k
.model p1 pmos(level=1 vto=-.42 kp=120u lambda=.02)
.tran 2p 2n
.options method=trap reltol=1e-8 vntol=1e-12
.end
";

const FILES: [&str; 4] = [
    "01_nominal.sp",
    "02_top1_plus.sp",
    "03_top1_minus.sp",
    "04_top2_plus.sp",
];

fn measure(dir: &Path, file: &str, engine: &Path, mode: &str) -> f64 {
    let output = Command::new(engine)
        .current_dir(dir)
        .args([mode, file])
        .output()
        .unwrap();
    assert!(output.status.success(), "{file} {output:?}");
    // sim writes .measure reports to stderr. Batch ngspice uses stdout.
    let log = String::from_utf8([output.stdout, output.stderr].concat()).unwrap();
    let value = log.lines().find_map(|line| {
        let (key, value) = line.split_once('=')?;
        (key.trim() == "target").then(|| value.trim().parse::<f64>().unwrap())
    });
    value.unwrap_or_else(|| panic!("no measurement for {file}: {log}"))
}

fn verify(src: &str, stop: f64, expected: [&str; 2]) -> Fixture {
    let f = Fixture::new(src);
    let run = |threads| {
        fs::create_dir(f.0.join(threads)).unwrap();
        f.run(
            &[
                "sens",
                "test.sp",
                "--probe",
                "tran(v(out))",
                "--json",
                "--threads",
                threads,
                "--top-k",
                "2",
                "--emit-ngspice",
                threads,
            ],
            0,
        )
    };
    let report = run("1");
    let parallel = result::serial_provenance(&run("4"));
    // Artifact names are identical under separate export directories.
    assert_eq!(
        report,
        parallel
            .replace(r#""path":"4/"#, r#""path":"1/"#)
            .replace(r#""path":"4\\"#, r#""path":"1\\"#)
    );
    let manifest = cross_check(&f, stop, expected);
    check_primitive_work(&manifest);
    let params = manifest["parameters"].array();
    let table = parse(&report);
    let rows = table.table()["rows"].array();
    assert_eq!((params.len(), rows.len()), (2, 2));
    for (i, name) in expected.iter().enumerate() {
        let p = &params[i];
        assert_eq!(rows[i].array()[0].string(), *name);
        assert_eq!(rows[i].at(1), p["nominal"].number());
        assert_eq!(rows[i].at(2), p["derivative"].number());
        assert_eq!(
            p["contribution"].number(),
            (rows[i].at(1) * rows[i].at(2)).abs()
        );
        assert_eq!(p["delta"].number(), 0.01 * rows[i].at(1).abs());
        assert_eq!(
            p["delta_m_pred"].number(),
            rows[i].at(2) * p["delta"].number()
        );
    }
    f
}

fn check_primitive_work(manifest: &Json) {
    assert_eq!(manifest["axes"].string(), "primitive");
    let steps = manifest["forward_steps"].number();
    let stages = manifest["reverse_stages"].number();
    assert!(steps > 1.);
    assert_eq!(stages, steps);
    assert_eq!(manifest["reverse_passes"].number(), stages / steps);
}

fn cross_check(f: &Fixture, stop: f64, expected: [&str; 2]) -> Json {
    for file in FILES.into_iter().chain(["manifest.json"]) {
        assert_eq!(
            f.bytes(&format!("1/{file}")),
            f.bytes(&format!("4/{file}")),
            "{file}"
        );
    }
    let dir = f.0.join("1");
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 5);
    let manifest = parse(&fs::read_to_string(dir.join("manifest.json")).unwrap());
    assert_eq!(manifest["probe"].string(), "v(out)");
    assert_eq!(manifest["time_s"].number(), stop);
    assert_eq!(manifest["reverse_passes"].number(), 1.);
    let params = manifest["parameters"].array();
    for (i, name) in expected.iter().enumerate() {
        assert_eq!(params[i]["name"].string(), *name);
    }
    assert_eq!(
        manifest["top1_minus_delta_m_pred"].number(),
        -params[0]["delta_m_pred"].number()
    );
    assert_eq!(manifest["commands"].array().len(), 4);
    for (cmd, file) in manifest["commands"].array().iter().zip(FILES) {
        assert_eq!(cmd.string(), format!("ngspice -b {file}"));
    }
    let check = |engine: &Path, mode: &str| {
        let values = FILES.map(|file| measure(&dir, file, engine, mode));
        let [base, plus, minus, second] = values;
        let fd = (plus - minus) / (2. * params[0]["delta"].number());
        let adjoint = params[0]["derivative"].number();
        let error = ((fd - adjoint) / adjoint).abs();
        eprintln!("{engine:?} {expected:?} {values:?} adjoint={adjoint:e} fd={fd:e} relative_error={error:e}");
        assert!(error < 1e-3);
        assert!((plus - base).abs() > (second - base).abs());
        for (shift, param) in [plus - base, second - base].into_iter().zip(params) {
            assert!((shift / param["delta_m_pred"].number() - 1.).abs() < 0.02);
        }
        base
    };
    let zams = check(Path::new(env!("CARGO_BIN_EXE_zams")), "sim");
    if let Some(ngspice) = oracle::ngspice() {
        let independent = check(&ngspice, "-b");
        assert!((zams - independent).abs() < 1e-5);
    }
    manifest
}

#[test]
fn normalized_rc_ranking_and_independent_fd() {
    let f = verify(RC, 2e-9, ["c2", "r2"]);
    // The raw derivative for c1 exceeds that for r2 by many orders of magnitude.
    let ranked = f.run(
        &["sens", "test.sp", "--analysis", "tran", "--top-k", "4"],
        0,
    );
    let names: Vec<_> = ranked
        .lines()
        .skip(1)
        .map(|s| s.split(',').next().unwrap())
        .collect();
    assert_eq!(names, [r#""c2""#, r#""r2""#, r#""r1""#, r#""c1""#]);
}

fn transient_report(f: &Fixture, extra: &[&str]) -> Json {
    let args = ["sens", "test.sp", "--analysis", "tran", "--json"];
    parse(&f.run(&[&args[..], extra].concat(), 0))
}

fn score(row: &Json) -> f64 {
    (row.at(1) * row.at(2)).abs()
}

#[test]
fn top_k_alone_only_reorders_transient_sensitivities() {
    let f = Fixture::new(RC);
    let plain = transient_report(&f, &[]);
    let ranked = transient_report(&f, &["--top-k", "4"]);
    let mut expected: Vec<_> = plain.table()["rows"].array().iter().collect();
    expected.sort_by(|a, b| score(b).total_cmp(&score(a)));
    let rows = ranked.table()["rows"].array();
    assert_eq!((expected.len(), rows.len()), (4, 4));
    for (before, after) in expected.into_iter().zip(rows) {
        let name = before.array()[0].string();
        assert_eq!(after.array()[0].string(), name);
        assert_eq!(after.at(1), before.at(1), "{name}");
        // The two adjoints accumulate the same terms in opposite orders.
        for (a, b) in [(before.at(2), after.at(2)), (score(before), score(after))] {
            assert!((a - b).abs() <= 1e-13 * a.abs(), "{name}: {a} vs {b}");
        }
    }
}

#[test]
fn top_k_respects_the_checkpoint_budget() {
    let f = Fixture::new(RC);
    let report = transient_report(&f, &["--checkpoints", "4", "--top-k", "2"]);
    assert_eq!(
        report.table()["columns"].array()[3]["name"].string(),
        "checkpoints_used"
    );
    let rows = report.table()["rows"].array();
    assert_eq!(rows.len(), 2);
    for row in rows {
        let peak_checkpoints = row.at(3);
        assert!(peak_checkpoints > 0. && peak_checkpoints <= 4., "{row:?}");
    }
}

#[test]
fn top_k_without_export_keeps_fixed_switch_support() {
    let f = Fixture::new(
        "* closed switch\nV1 in 0 2\nS1 in out in 0 sw1\nR1 out 0 1\n.model sw1 sw(ron=1 vt=.5)\n.sens v(out)\n.tran 1n 10n\n.end",
    );
    let ranked = f.run(
        &["sens", "test.sp", "--analysis", "tran", "--top-k", "1"],
        0,
    );
    assert_eq!(ranked.lines().nth(1), Some(r#""v1.dc",2,0.5"#));
}

#[test]
fn pulse_drives_an_rlc_network_with_ground_aliases() {
    let src = RC
        .replace(
            "0 PWL(0 0 2n 1)",
            "Gnd PULSE(0 1 200p 150p 120p 1200p 2500p)",
        )
        .replace("R1 in", "L1 in pre 100n\nR1 pre");
    let f = verify(&src, 2e-9, ["c2", "r1"]);
    let nominal = fs::read_to_string(f.0.join("1").join(FILES[0])).unwrap();
    assert!(nominal.contains("vin in 0 pulse("));
    assert!(!nominal.contains("gnd"));
}

#[test]
fn gear_sinusoid_perturbs_only_the_offset() {
    let src = RC
        .replace("PWL(0 0 2n 1)", "SIN(.8 .4 150meg 200p 1meg 30)")
        .replace("method=trap", "method=gear");
    let f = verify(&src, 2e-9, ["vin.offset", "c2"]);
    let read = |file: &str| fs::read_to_string(f.0.join("1").join(file)).unwrap();
    let nominal = read(FILES[0]);
    assert!(nominal.contains(".options method=gear"));
    for (file, offset) in [(FILES[1], 0.808), (FILES[2], 0.792)] {
        assert_eq!(
            read(file),
            nominal.replace("sin(8e-1 ", &format!("sin({offset:e} "))
        );
    }
}

#[test]
fn backward_euler_exports_first_order_gear() {
    let src = RC
        .replace(
            "method=trap reltol=1e-8 vntol=1e-12",
            "method=be maxord=2 reltol=1e-5 vntol=1e-8",
        )
        .replace(".tran 2p", ".tran .5p");
    let f = verify(&src, 2e-9, ["c2", "r2"]);
    let nominal = fs::read_to_string(f.0.join("1").join(FILES[0])).unwrap();
    assert!(nominal.contains(".options method=gear maxord=1\n"));
    assert_eq!(nominal.matches("maxord=").count(), 1);
}

#[test]
fn mos1_temperature_geometry_junctions_and_series_resistances() {
    let src = "* NMOS with explicit temperature and diffusion geometry
Vdd vdd 0 PWL(0 1.2 4n 1.2)
Vsig gate 0 PWL(0 .56 4n .96)
Rload vdd out 2k
M1 out gate 0 0 n1 w=10u l=1u m=2 ad=5p as=6p pd=12u ps=13u nrd=2 nrs=3
Cload out 0 .4p
.model n1 nmos(level=1 vt0=.42 kp=120u lambda=.02 gamma=.4 phi=.6 is=2e-14 js=1e-8
+ tox=15n cgso=2e-10 cgdo=1e-10 cgbo=2e-11 cj=1e-4 cjsw=1e-10 mj=.4 mjsw=.35
+ pb=.8 fc=.45 rsh=3 tnom=45 kf=2e-26 af=1.1)
.temp 45
.tran 2p 2n
.options method=trap reltol=1e-8 vntol=1e-12
.end
";
    let f = verify(src, 2e-9, ["m1.vto", "m1.l"]);
    let nominal = fs::read_to_string(f.0.join("1").join(FILES[0])).unwrap();
    assert!(nominal.contains(".temp 4.5e1\n"));
    assert!(nominal.contains(" vto=4.2e-1"));

    // Explicit side resistances and capacitances override RSH and CJ.
    let overrides = src
        .replace("rsh=3", "rd=5 rs=4 cbd=3f cbs=4f")
        .replace("nrs=3", "nrs=3 temp=45")
        .replace(".temp 45", ".temp 68");
    let f = verify(&overrides, 2e-9, ["m1.vto", "m1.l"]);
    let nominal = fs::read_to_string(f.0.join("1").join(FILES[0])).unwrap();
    assert!(nominal.contains(" temp=4.5e1"));
    assert!(nominal.contains(".temp 6.8e1\n"));
}

#[test]
fn dual_ldo_measures_the_exact_terminal_time_after_many_small_steps() {
    // At 320 ps ngspice can finish a few ulps early and exit successfully
    // without printing a result for a FIND exactly at the analysis endpoint.
    verify(
        include_str!("../examples/dual_ldo/linear.sp"),
        320e-12,
        ["iss.dc", "rss"],
    );
}

#[test]
fn signed_mos_threshold_changes_only_the_ranked_instance() {
    let f = verify(MOS, 2e-9, ["m1.vto", "m1.m"]);
    let models = |file: &str| {
        fs::read_to_string(f.0.join("1").join(file))
            .unwrap()
            .lines()
            .filter(|s| s.starts_with(".model"))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let before = models(FILES[0]);
    let after = models(FILES[1]);
    assert_eq!(before.len(), 2);
    assert_ne!(before[0], after[0]);
    assert_eq!(before[1], after[1]);
}

#[test]
fn name_breaks_exact_ties_even_when_display_truncates() {
    let f = Fixture::new(
        "* divider\nVd in 0 1\nRz in out 1k\nRa out 0 1k\n.tran 20p 2n\n.sens v(out)\n.end",
    );
    let ranked = transient_report(&f, &["--checkpoints", "4", "--top-k", "3"]);
    let rows = ranked.table()["rows"].array();
    assert_eq!(score(&rows[1]).to_bits(), score(&rows[2]).to_bits());
    assert_eq!(rows[1].array()[0].string(), "ra");
    assert_eq!(rows[2].array()[0].string(), "rz");
    let csv = f.run(
        &[
            "sens",
            "test.sp",
            "--analysis",
            "tran",
            "--checkpoints",
            "4",
            "--top-k",
            "1",
            "--emit-ngspice",
            ".",
        ],
        0,
    );
    assert_eq!(csv.lines().count(), 2);
    assert!(csv.contains("\"vd.dc\""));
    let manifest = parse(&fs::read_to_string(f.0.join("manifest.json")).unwrap());
    check_primitive_work(&manifest);
    assert_eq!(manifest["parameters"].array()[1]["name"].string(), "ra");
    assert_eq!(
        manifest["parameters"].array()[1]["contribution"].number(),
        score(&rows[1])
    );
}

fn rejected(f: &Fixture, dir: &str, extra: &[&str], code: i32, reason: &str) {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args(["sens", "test.sp", "--emit-ngspice", dir])
        .args(extra)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(code), "{output:?}");
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(reason),
        "{output:?}"
    );
    assert!(output.stdout.is_empty(), "{output:?}");
}

#[test]
fn export_rejects_initial_conditions_and_unmodeled_temperatures() {
    for (src, reason) in [
        (RC.replace(".tran", ".ic V(out)=0\n.tran"), ".ic"),
        (RC.replace(".tran 2p 2n", ".tran 2p 2n UIC"), "UIC"),
        (RC.replace("1.2k", "1.2k temp=47"), "temperature"),
        (
            RC.replace(".tran", ".step temp list 40\n.tran"),
            "temperature",
        ),
    ] {
        let f = Fixture::new(&src);
        rejected(&f, ".", &["--analysis", "tran"], 3, reason);
        assert_eq!(fs::read_dir(&f.0).unwrap().count(), 1);
    }
}

#[test]
fn export_requires_a_single_ended_voltage_and_no_sweep_or_ax() {
    let f = Fixture::new(RC);
    for expr in ["v(out,mid)", "V(out,0)", "I(Vin)", "tran(v(out,mid))"] {
        rejected(
            &f,
            ".",
            &["--analysis", "tran", "--probe", expr],
            3,
            "single-ended V(node)",
        );
    }
    for expr in ["v(out,mid)", "i(vin)"] {
        let card = Fixture::new(&RC.replace(".sens V(out)", &format!(".sens {expr}")));
        rejected(
            &card,
            ".",
            &["--analysis", "tran"],
            3,
            "single-ended V(node)",
        );
    }
    for (flag, value) in [
        ("--start", "1"),
        ("--stop", "2"),
        ("--points", "1"),
        ("--scale", "lin"),
        ("--preset", "ax"),
    ] {
        rejected(&f, ".", &["--analysis", "tran", flag, value], 2, flag);
    }
    assert_eq!(fs::read_dir(&f.0).unwrap().count(), 1);
}

#[test]
fn mismatch_distinguishes_inductor_jumps_from_smooth_crossings() {
    for limit in ["", " 0 0.5n"] {
        let f = Fixture::new(&format!(
            "* Forced winding current
.option method=trbdf2
I1 0 e PULSE(0 1m 1u .1u .1u 2u 10u)
L1 e x 10u
Re x 0 {{agauss(1k,10,1)}}
.tran 50n 10u{limit}
.end"
        ));
        let crossing = |probe| {
            let run = |threads| {
                f.run(
                    &[
                        "mismatch",
                        "tran",
                        "test.sp",
                        "--probe",
                        probe,
                        "--threshold",
                        "950m",
                        "--direction",
                        "falling",
                        "--json",
                        "--threads",
                        threads,
                    ],
                    0,
                )
            };
            let one = run("1");
            assert_eq!(one, result::serial_provenance(&run("4")));
            assert_eq!(one, result::serial_provenance(&run("8")));
            let table = parse(&one);
            let row = &table.table()["rows"].array()[0];
            (row.at(1), row.at(3))
        };
        // The fall in L di/dt crosses 950 mV only when the pulse starts falling.
        let (time, sigma) = crossing("v(e)");
        assert!((time - 3.1e-6).abs() < 1e-18, "{time:e}");
        assert_eq!(sigma, 0.);
        let (time, sigma) = crossing("v(x)");
        assert!((time - 3.105e-6).abs() < 1e-18, "{time:e}");
        assert!((sigma - 0.95e-9).abs() < 1e-17, "{sigma:e}");
        // The jump is 1.0 -> 0.9 V. Each limit moves by 10 mV rms.
        // A 5 mV margin at either end cannot support zero timing spread.
        for (threshold, reason) in [
            ("0.9", "grazing"),
            ("0.905", "voltage margin"),
            ("0.995", "voltage margin"),
        ] {
            let [one, four, eight] = ["1", "4", "8"].map(|workers| {
                Command::new(env!("CARGO_BIN_EXE_zams"))
                    .current_dir(&f.0)
                    .args([
                        "mismatch",
                        "tran",
                        "test.sp",
                        "--probe",
                        "v(e)",
                        "--threshold",
                        threshold,
                        "--direction",
                        "falling",
                        "--json",
                        "--threads",
                        workers,
                    ])
                    .output()
                    .unwrap()
            });
            assert_eq!(one, comparable(four));
            assert_eq!(one, comparable(eight));
            assert_eq!(one.status.code(), Some(5), "{threshold} {one:?}");
            assert!(parse(std::str::from_utf8(&one.stdout).unwrap())["runs"]
                .array()
                .is_empty());
            assert!(
                String::from_utf8_lossy(&one.stderr).contains(reason),
                "{one:?}"
            );
        }
    }
}

#[test]
fn mismatch_rejects_a_threshold_touch_before_a_later_edge() {
    for (peak, resistance, threshold, code) in [
        ("0.5", "1k", 0.25, 5),
        ("0.5 500n 0.5", "1k", 0.25, 5),
        ("0.52", "1k", 0.25, 0),
        // The 2:1 divider peaks at 0.3 V. Exercise a near miss and
        // a pair of steep roots, independent of solve roundoff.
        ("0.9", "2k", 0.3 + 1e-10, 5),
        ("0.9", "2k", 0.3 - 1e-10, 5),
        ("0.9", "2k", 0.3_f64.next_up(), 5),
        ("0.9", "2k", 0.3_f64.next_down(), 5),
    ] {
        let f = Fixture::new(&format!(
            "* A peak at 400 ns precedes a second rising edge at 1 us
V1 in 0 pwl(0 0 100n 0 400n {peak} 900n 0 1200n 1.5)
R1 in d {{agauss({resistance},30,3)}}
R2 d 0 {{agauss(1k,30,3)}}
.tran 10n 1300n
.end"
        ));
        let run = |threads| {
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&f.0)
                .args([
                    "mismatch",
                    "tran",
                    "test.sp",
                    "--probe",
                    "v(d)",
                    "--threshold",
                    &threshold.to_string(),
                    "--direction",
                    "rising",
                    "--json",
                    "--threads",
                    threads,
                ])
                .output()
                .unwrap()
        };
        let one = run("1");
        for parallel in [run("4"), run("8")] {
            assert_eq!(one, comparable(parallel));
        }
        assert_eq!(one.status.code(), Some(code), "{peak} {one:?}");
        if code == 5 {
            assert!(parse(std::str::from_utf8(&one.stdout).unwrap())["runs"]
                .array()
                .is_empty());
            assert!(String::from_utf8_lossy(&one.stderr).contains("grazing"));
        } else {
            let table = parse(std::str::from_utf8(&one.stdout).unwrap());
            let time = table.table()["rows"].array()[0].at(1);
            assert!((time - (100e-9 + 300e-9 * 0.5 / 0.52)).abs() < 1e-18);
        }
    }
}

#[test]
fn documented_non_sens_commands_accept_top_k() {
    let ranked = |command: &str, deck: &str| {
        let mut args: Vec<_> = command.split_whitespace().collect();
        args.extend(["--netlist", "test.sp", "--json", "--top-k", "1"]);
        parse(&Fixture::new(deck).run(&args, 0))
    };
    let op = ranked("op --info captab", RC);
    assert_eq!(op["summary"]["pairs"].array().len(), 1);

    let mixer = "* two-port mixer
P1 in 0 port=1
P2 out 0 port=2
Vlo lo 0 SIN(0 1 1meg)
Bmix mid 0 V=v(in)*v(lo)
R1 mid out 50
.hb 1meg 2
.end";
    let divider = include_str!("schema_v1/divider.sp");
    for (command, deck, points) in [
        ("noise", include_str!("schema_v1/linear.sp"), 1),
        ("hb --pnoise 100k --probe v(out)", mixer, 1),
        (
            "pss --pnoise --engine hb --frequency 100k --probe v(out)",
            mixer,
            1,
        ),
        (
            "rf --nf ssb --engine hb --frequency 100k --ref-sideband -1",
            mixer,
            1,
        ),
        ("mismatch dc --probe v(out)", divider, 1),
        ("mismatch ac", include_str!("../examples/acmatch.scs"), 3),
        ("mismatch tran --probe v(out) --threshold .125", divider, 1),
        ("mismatch stb", include_str!("schema_v1/feedback.sp"), 3),
        ("mismatch hb", include_str!("../examples/hbmatch.scs"), 3),
    ] {
        let report = ranked(command, deck);
        assert_eq!(report.table()["rows"].array().len(), points, "{command}");
    }
}

#[test]
fn sensitivity_flags_do_not_leak_to_other_analyses() {
    let f = Fixture::new(RC);
    let unknown = |command: &str, flag: &str, value: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args(command.split_whitespace())
            .args(["test.sp", flag, value])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{command} {flag} {out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(&format!("unknown option {flag}")),
            "{command} {out:?}"
        );
        assert!(out.stdout.is_empty());
    };
    for command in [
        "sim",
        "sim --netlist",
        "ac",
        "ac --xf",
        "ac --pz",
        "dc",
        "dc --gm-id",
        "dc --tf",
        "stb",
        "sp",
        "mc",
        "wave four",
        "wave fft",
    ] {
        unknown(command, "--emit-ngspice", ".");
        unknown(command, "--top-k", "2");
    }
    for command in [
        "op",
        "noise",
        "hb",
        "rf",
        "pss",
        "mismatch dc",
        "mismatch ac",
        "mismatch tran",
        "mismatch stb",
        "mismatch hb",
    ] {
        unknown(command, "--emit-ngspice", ".");
    }
    assert_eq!(fs::read_dir(&f.0).unwrap().count(), 1);
}

#[test]
fn rejects_missing_unwritable_and_occupied_destinations() {
    let f = Fixture::new(RC);
    let args = ["--analysis", "tran"];
    rejected(&f, "missing", &args, 6, "--emit-ngspice");
    assert!(!f.0.join("missing").exists());
    rejected(&f, "test.sp", &args, 6, "directory");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let locked = f.0.join("locked");
        fs::create_dir(&locked).unwrap();
        fs::set_permissions(&locked, fs::Permissions::from_mode(0o555)).unwrap();
        rejected(&f, "locked", &args, 6, "--emit-ngspice");
        fs::set_permissions(&locked, fs::Permissions::from_mode(0o755)).unwrap();
        assert_eq!(fs::read_dir(locked).unwrap().count(), 0);
    }
    fs::write(f.0.join("manifest.json"), "preserve").unwrap();
    rejected(&f, ".", &args, 6, "already exists");
    assert_eq!(f.bytes("manifest.json"), b"preserve");
    assert_eq!(f.bytes("test.sp"), RC.as_bytes());
    assert!(FILES.iter().all(|file| !f.0.join(file).exists()));
}

#[test]
fn no_export_for_unsupported_or_incomplete_screens() {
    rejected(&Fixture::new(RC), ".", &[], 2, "transient sensitivity");
    for (circuit, reason) in [
        ("V1 out 0 PWL(0 0 2n 1)", "no supported"),
        ("V1 out 0 1", "at least two"),
        ("V1 out 0 1\nI1 out 0 0", "nonzero"),
        (
            "V1 a 0 1\nB1 in 0 V=V(a)*2\nR1 in out 1k\nR2 out 0 2k",
            "unsupported",
        ),
        (
            "V1 in 0 1\nR1 in out 1k\nR2 out 0 2k\n.step temp list 20 30",
            "single",
        ),
        (
            "V1 in 0 1\nR1 in out 1k\nR2 out 0 2k\n.control\nrun\n.endc",
            ".control",
        ),
    ] {
        let f = Fixture::new(&format!(
            "* rejected\n{circuit}\n.tran 20p 2n\n.sens v(out)\n.end"
        ));
        rejected(&f, ".", &["--analysis", "tran"], 3, reason);
        assert_eq!(fs::read_dir(&f.0).unwrap().count(), 1);
    }
}

#[test]
fn shared_design_parameter_moves_every_bound_card_with_one_reverse_pass() {
    let src = RC
        .replace("drive=700", "drive=700 load=0.6p")
        .replace("1.2k", "{drive*1.5}")
        .replace("out 0 0.6p", "out 0 {load}");
    let f = Fixture::new(&src);
    for dir in ["1", "4"] {
        fs::create_dir(f.0.join(dir)).unwrap();
        let report = parse(&f.run(
            &[
                "sens",
                "test.sp",
                "--design",
                "load,drive",
                "--analysis",
                "tran",
                "--probe",
                "v(out)",
                "--threads",
                dir,
                "--top-k",
                "1",
                "--emit-ngspice",
                dir,
            ],
            0,
        ));
        let work = &report["payload"]["work"];
        assert_eq!(work["taped"].number(), 1.);
        assert_eq!(work["adjoints"].number(), 1.);
        let manifest = parse(&fs::read_to_string(f.0.join(dir).join("manifest.json")).unwrap());
        assert_eq!(
            manifest["reverse_passes"].number(),
            work["adjoints"].number()
        );
        assert_eq!(work["plain"].number(), 0.);
        assert_eq!(work["fd"].number(), 0.);
        let displayed = report["payload"]["parameters"].array();
        assert_eq!(displayed.len(), 1);
        assert_eq!(displayed[0]["name"].string(), "drive");
    }
    let manifest = cross_check(&f, 2e-9, ["drive", "load"]);
    assert_eq!(manifest["axes"].string(), "design");
}

#[test]
fn no_design_fallback_and_no_nonstandard_mos_model_export() {
    let bad_model = Fixture::new(&MOS.replace("lambda=.02", "lambda=.02 cox=3m"));
    rejected(
        &bad_model,
        ".",
        &["--analysis", "tran", "--probe", "v(out)"],
        3,
        "cox",
    );
    assert_eq!(fs::read_dir(&bad_model.0).unwrap().count(), 1);
    let inactive = Fixture::new(&RC.replace("drive=700", "drive=700 unused=4"));
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&inactive.0)
        .args([
            "sens",
            "test.sp",
            "--design",
            "drive,unused",
            "--analysis",
            "tran",
            "--probe",
            "v(out)",
            "--emit-ngspice",
            ".",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("adjoint axis for unused"),
        "{out:?}"
    );
    assert_eq!(fs::read_dir(&inactive.0).unwrap().count(), 1);
}

#[test]
fn standalone_nominal_resolves_include_and_cli_override() {
    let f = Fixture::new(&RC.replace("R1 in mid {drive}", ".include arm.inc\n.temp 30"));
    fs::write(f.0.join("arm.inc"), "R1 in mid {drive}\n").unwrap();
    fs::create_dir(f.0.join("independent")).unwrap();
    let csv = f.run(
        &[
            "sens",
            "test.sp",
            "--analysis",
            "tran",
            "--set",
            "drive=800",
            "--temp",
            "65",
            "--emit-ngspice",
            "independent",
        ],
        0,
    );
    assert_eq!(csv.lines().count(), 5);
    let dir = f.0.join("independent");
    let nominal = fs::read_to_string(dir.join(FILES[0])).unwrap();
    assert!(nominal.contains("r1 in mid 8e2"));
    assert!(nominal.contains(".temp 6.5e1\n"));
    assert_eq!(nominal.matches(".temp ").count(), 1);
    assert!(!nominal.contains(".include") && !nominal.contains(".param"));
    let adjoint = f.run(
        &[
            "sens",
            "test.sp",
            "--analysis",
            "tran",
            "--set",
            "drive=800",
            "--temp",
            "65",
            "--top-k",
            "4",
        ],
        0,
    );
    assert_eq!(csv, adjoint);
    measure(&dir, FILES[0], Path::new(env!("CARGO_BIN_EXE_zams")), "sim");
}

#[test]
fn sens_hot_mos1_exports_card_vto_with_operating_temperature_step() {
    let src = "* NMOS stage
V1 in 0 pulse(0 1.5 0 1u 1u 5u 20u)
Vd s 0 2
R1 s out 10k
C1 out 0 1n
.model nm nmos vto=0.9 kp=100u lambda=0.05
M1 out in 0 0 nm w=2u l=1u
.temp 100
.tran 20n 4u 0 20n
.end";
    let f = verify(src, 4e-6, ["vd.dc", "m1.vto"]);
    let token = |file: &str| {
        let text = fs::read_to_string(f.0.join("1").join(file)).unwrap();
        text.split_once("vto=")
            .unwrap()
            .1
            .split_whitespace()
            .next()
            .unwrap()
            .trim_end_matches(')')
            .parse::<f64>()
            .unwrap()
    };
    let manifest = parse(&fs::read_to_string(f.0.join("1/manifest.json")).unwrap());
    let vto = &manifest["parameters"].array()[1];
    assert!(vto["nominal"].number() < 0.9);
    assert_eq!(token(FILES[0]), 0.9);
    assert_eq!(token(FILES[3]), 0.9 + vto["delta"].number());
}
