#[cfg(unix)]
use super::executable;
use super::{expect_code, json, success, xezim, Bench};
use std::process::Output;

const DECK: &str = "noisy randomized die
.param offset=agauss(0.5,0.2,1)
Vdie die 0 {offset}
Vdd vdd 0 1
Rpad pad out 1k
Cout out 0 10f
.tran 0.5p 80p
.meas tran peak max v(out)
.end";
const SV: &str = "`timescale 1ps/1fs
module dut(input sense, output reg drive);
initial begin drive=0; #17 drive=1; #39 drive=0; end
endmodule";
const INPUT: &[&str] = &[
    "--netlist",
    "dut.sp",
    "--sv",
    "dut.sv",
    "--top",
    "dut",
    "--connect",
    "map.json",
];
const PROBES: &str = "v(die),v(out),d(drive),d(sense)";
const NOISE: &[&str] = &[
    "--noise-fmax",
    "50g",
    "--noise-seed",
    "18446744073709551615",
    "--param-seed",
    "137",
];

fn bench() -> Bench {
    let b = Bench::new();
    b.put("dut.sp", DECK);
    b.put("dut.sv", SV);
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"drive","node":"pad"}],"a2d":[{"port":"sense","node":"die"}]}}}"#,
    );
    b
}

pub(super) fn mc(b: &Bench, runs: &str, threads: &str, flags: &[&str]) -> Output {
    b.run(
        &[
            &[
                "mc",
                "--analysis",
                "cosim",
                "--runs",
                runs,
                "--threads",
                threads,
            ],
            INPUT,
            flags,
        ]
        .concat(),
    )
}

pub(super) fn backends() -> Vec<(&'static str, String)> {
    let mut bins = vec![("icarus", "iverilog".into())];
    if let Some(bin) = xezim::binary() {
        bins.push(("xezim", bin.to_str().unwrap().into()));
    }
    bins
}

#[test]
fn issue_1004_failing_dut_assertion_is_visible_in_cosim_and_mc() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "assertion\nVdd vdd 0 1\nVd d 0 pwl(0 0 5p 0 7p 1)\nR1 q 0 1k\n.tran 1p 20p",
    );
    let dut = include_str!("../../../../tests/fixtures/issues/1004/dut.sv");
    b.put("dut.sv", dut);
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "a2d":[{"port":"d","node":"d"}],"d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    let mut peers = backends();
    if super::verilator::available() {
        peers.push(("verilator", "verilator".into()));
    }
    if let Some(bin) = std::env::var_os("ZAMS_CELOX_RUNNER").filter(|p| !p.is_empty()) {
        let path = zams_api::clean_canonicalize(std::path::Path::new(&bin)).unwrap();
        peers.push(("celox", path.to_str().unwrap().into()));
    }
    for (backend, bin) in peers {
        let flags = [
            "--digital-backend",
            backend,
            "--digital-bin",
            &bin,
            "--probe",
            "v(q)",
        ];
        let live = b.cosim_top(
            "dut.sp",
            "dut",
            &[&flags[..], &["--no-wave", "--json"]].concat(),
        );
        let stderr = String::from_utf8_lossy(&live.stderr).into_owned();
        let output = expect_code(live, 4);
        assert_eq!(json::parse(&output)["status"].string(), "ERROR");
        assert!(
            output.contains("q is wrong") || stderr.contains("q is wrong"),
            "{backend}: {output} {stderr}"
        );
        let trial = mc(&b, "1", "1", &flags);
        assert!(
            String::from_utf8_lossy(&trial.stderr).contains("q is wrong"),
            "{backend}: {trial:?}"
        );
        assert!(success(trial).ends_with("0,failed,,,\n"));
    }
    #[cfg(unix)]
    {
        let flags = [
            "--digital-backend",
            "icarus",
            "--sync",
            "vpi",
            "--probe",
            "v(q)",
        ];
        let trial = mc(&b, "1", "1", &flags);
        assert!(String::from_utf8_lossy(&trial.stderr).contains("q is wrong"));
        assert!(success(trial).ends_with("0,failed,,,\n"));
    }
    // A warning and a display that resembles an error must stay nonfatal.
    b.put(
        "dut.sv",
        &dut.replace("q == 0", "q == 1")
            .replace("\"edge ", "\"ERROR: dut.sv:7: "),
    );
    let clean = success(b.cosim_top(
        "dut.sp",
        "dut",
        &["--digital-backend", "icarus", "--no-wave"],
    ));
    assert!(clean.contains("ERROR: dut.sv:7: seen") && clean.contains("checking q"));
}

#[test]
fn issue_1020_map_verdicts_preserve_measurements_and_bind_separately_from_yield() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(input iso, output q); assign q=1; endmodule",
    );
    let deck = "isolation
.param cosim_power_vdd__v_off=0.4 cosim_power_vdd__v_on=0.8
Vdd vdd 0 PWL(0 1 40p 1 41p 0 90p 0 91p 1)
Viso iso 0 0
R1 q 0 10k
.tran 1p 200p";
    let map = r#"{"schema_version":4,
        "power_domains":[{"rail":"vdd","isolation":[{"port":"q","iso_en":"iso","clamp":0}]}],
        "structure":{"settings":{"vdd":1,"x_policy":"x"},"ports":{
          "a2d":[{"port":"iso","node":"iso"}],"d2a":[{"port":"q","node":"q"}]}}}"#;
    b.put("map.json", map);
    let flags = &["--digital-backend", "icarus", "--probe", "v(q)"][..];
    for (iso, code, status, verdict, failures, unknown) in [
        ("0", 1, "failed", "FAIL", 2., 0.),
        ("0.5", 5, "unresolved", "INCONCLUSIVE", 0., 2.),
    ] {
        b.put(
            "dut.sp",
            &deck.replace("Viso iso 0 0", &format!("Viso iso 0 {iso}")),
        );
        let output = mc(&b, "2", "2", flags);
        let diagnostic = format!("isolation[q] {verdict}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr)
                .matches(&diagnostic)
                .count(),
            2
        );
        let csv = expect_code(output, code);
        for row in csv.lines().skip(1) {
            let fields = row.split(',').collect::<Vec<_>>();
            assert_eq!(fields[1], status);
            assert!(fields[2].parse::<f64>().unwrap().is_finite());
            assert_eq!((fields[3].len(), fields[4].len()), (16, 16));
        }
        let args = [flags, &["--json"]].concat();
        let text = expect_code(mc(&b, "2", "1", &args), code);
        assert_eq!(text, expect_code(mc(&b, "2", "2", &args), code));
        let doc = json::parse(&text);
        assert_eq!(doc["status"].string(), verdict);
        assert_eq!(doc["summary"]["map_violations"].number(), failures);
        assert_eq!(doc["summary"]["map_inconclusive"].number(), unknown);
        let points = doc["checks"]
            .array()
            .iter()
            .filter(|c| c["kind"].string() == "isolation" && c["status"].string() == verdict)
            .map(|c| c["point"].number())
            .collect::<Vec<_>>();
        assert_eq!(points, [0., 1.]);
    }
    b.put("dut.sp", deck);
    let args = [
        flags,
        &["--spec", "v(q) > 0.9", "--min-yield", "90", "--json"],
    ]
    .concat();
    let doc = json::parse(&expect_code(mc(&b, "2", "2", &args), 1));
    assert!(doc["checks"]
        .array()
        .iter()
        .any(|c| c["kind"].string() == "min_yield" && c["status"].string() == "PASS"));

    b.put(
        "dut.sp",
        &deck.replace(
            "v_on=0.8",
            "v_on=0.8 cosim_power_vdd__v_rec=0.65 cosim_power_vdd__max_brownouts=0",
        ),
    );
    let brownout = map.replace(
        r#","isolation":[{"port":"q","iso_en":"iso","clamp":0}]"#,
        "",
    );
    let args = [flags, &["--mode", "sampled"]].concat();
    for (only, code, status) in [(false, 1, "failed"), (true, 0, "ok")] {
        b.put(
            "map.json",
            &brownout.replacen('{', &format!(r#"{{"report":{{"report_only":{only}}},"#), 1),
        );
        let output = mc(&b, "2", "2", &args);
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(err.contains("brownout[vdd] FAIL"), "{err}");
        assert_eq!(err.contains("(report only)"), only);
        assert_eq!(
            expect_code(output, code)
                .matches(&format!(",{status},"))
                .count(),
            2
        );
    }
}

#[test]
fn issue_1020_unused_timing_columns_do_not_override_the_pulse_verdict() {
    let b = bench();
    b.put(
        "dut.sp",
        &DECK.replace("{offset}", "PWL(0 0 1p 0 2p 1 4p 1 5p 0)"),
    );
    let map = r#"{"schema_version":3,"structure":{"ports":{
        "d2a":[{"port":"drive","node":"pad"}],"a2d":[{"port":"sense","node":"die"}]}},
        "checks":{"pulse":[{"name":"width","signal":"sense","high_ps":LIMIT}]}}"#;
    for (limit, code, status) in [(1, 0, "ok"), (5, 1, "failed")] {
        b.put("map.json", &map.replace("LIMIT", &limit.to_string()));
        let csv = expect_code(mc(&b, "1", "1", &["--digital-backend", "icarus"]), code);
        let row = csv.lines().nth(1).unwrap();
        assert!(
            row.starts_with(&format!("0,{status},")) && row.contains(",,"),
            "{csv}"
        );
    }
}

#[test]
fn issue_1075_sampled_inline_waveforms_match_dc_for_the_whole_trial() {
    let b = bench();
    let flags = [
        "--digital-backend",
        "icarus",
        "--source",
        "Vdie",
        "--mean",
        "0.7",
        "--sigma",
        "0.1",
        "--seed",
        "1",
        "--probe",
        "v(die)",
    ];
    let mut reference = None;
    for wave in [
        "DC 0.5",
        "PWL(0 0.5 40p 1 80p 0.5)",
        "PULSE(0.5 1 10p 1p 1p 15p 40p)",
        "SIN(0.5 0.1 10g)",
        "DC 0.5 SIN(0.5 0.1 10g)",
    ] {
        b.put(
            "dut.sp",
            &DECK
                .replace("Vdie die 0 {offset}", &format!("Vdie die 0 {wave}"))
                .replace("peak max v(out)", "average avg v(die)"),
        );
        let csv = success(mc(&b, "3", "2", &flags));
        for row in csv.lines().skip(1) {
            let fields = row.split(',').collect::<Vec<_>>();
            assert_eq!(fields[2], "ok");
            let draw = fields[1].parse::<f64>().unwrap();
            for value in &fields[3..5] {
                assert!(
                    (value.parse::<f64>().unwrap() - draw).abs() < 1e-12,
                    "{wave}: {row}"
                );
            }
        }
        assert_eq!(reference.get_or_insert_with(|| csv.clone()), &csv, "{wave}");
    }
    let args = [&flags[..], &["--spec", "v(die) < 0.6", "--min-yield", "99"]].concat();
    let summary = expect_code(mc(&b, "20", "2", &args), 1);
    assert!(summary.ends_with(",4,0.2,4,0.2,99\n"), "{summary}");
}

#[test]
fn issue_1075_spectre_waveform_uses_the_public_source_name() {
    let b = bench();
    b.put(
        "dut.sp",
        "simulator lang=spectre
Supply (vdd 0) vsource dc=1
Bias (die 0) vsource type=sine sinedc=0.5 ampl=0.1 freq=100M
Load (pad 0) resistor r=1k
t1 tran stop=80p maxstep=1p",
    );
    let flags = [
        "--digital-backend",
        "icarus",
        "--source",
        "Bias",
        "--mean",
        "0.7",
        "--sigma",
        "0.1",
        "--seed",
        "1",
        "--probe",
        "v(die)",
    ];
    let csv = success(mc(&b, "3", "2", &flags));
    for row in csv.lines().skip(1) {
        let fields = row.split(',').collect::<Vec<_>>();
        assert_eq!(fields[2], "ok");
        assert_eq!(fields[1], fields[3], "{row}");
    }
}

#[test]
fn issue_1075_island_prefix_can_also_name_a_subcircuit() {
    let b = bench();
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"x1":"dut.sp"},
        "ports":{"d2a":[{"port":"drive","node":"pad"}],"a2d":[{"port":"sense","node":"die"}]}}}"#,
    );
    let flags = [
        "--digital-backend",
        "icarus",
        "--source",
        "x1.Ibias",
        "--mean",
        "0.0004",
        "--sigma",
        "0",
        "--probe",
        "v(die)",
    ];
    for source in [
        "Ibias 0 die PULSE(0 1m 10p 1p 1p 20p 40p) m=2",
        ".subckt cell p\nIbias 0 p PWL(0 0 80p 0.1m) m=2\n.ends\nX1 die cell",
    ] {
        b.put(
            "dut.sp",
            &DECK.replace("Vdie die 0 {offset}", &format!("Rdie die 0 1k\n{source}")),
        );
        let csv = success(mc(&b, "1", "1", &flags));
        let row = csv.lines().nth(1).unwrap().split(',').collect::<Vec<_>>();
        assert_eq!(row[2], "ok");
        assert!(
            (row[3].parse::<f64>().unwrap() - 0.8).abs() < 1e-10,
            "{csv}"
        );
    }
}

#[test]
fn embedded_ie_inherits_external_defaults_in_standalone_sweep_and_mc() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "simulator lang=spectre
Rpad (pad 0) resistor r=1k
amsd { ie scope=top vsup=1.2 }
run tran stop=10p",
    );
    b.put("config.json", r#"{"ie_cards":{"*":{"rhi":200}}}"#);
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"instance":"top","ports":{"d2a":[{"port":"drive","node":"pad"}]}}}"#,
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(output wire drive); assign drive = 1'b1; endmodule",
    );
    let flags = &["--config", "config.json", "--probe", "v(pad)"][..];
    let cold = success(b.run(&[&["cosim"][..], INPUT, flags].concat()));
    let pad = cold
        .lines()
        .find_map(|line| line.strip_prefix("v(pad) = "))
        .unwrap();
    // No vdd node exists. The embedded 1.2 V supply drives 1 kOhm through 200 Ohm.
    assert!((pad.parse::<f64>().unwrap() - 1.).abs() < 1e-6, "{cold}");
    for csv in [
        success(b.run(&[&["cosim", "--sweep"][..], INPUT, flags].concat())),
        success(mc(&b, "1", "1", flags)),
    ] {
        let mut lines = csv.lines();
        let index = lines
            .next()
            .unwrap()
            .split(',')
            .position(|s| s == "v(pad)")
            .unwrap();
        let value = lines.next().unwrap().split(',').nth(index).unwrap();
        assert_eq!(
            value.parse::<f64>().unwrap(),
            pad.parse::<f64>().unwrap(),
            "{csv}"
        );
    }
}

#[test]
fn conditional_embedded_ie_sweep_is_rejected_instead_of_reusing_nominal_supply() {
    let b = Bench::new();
    b.put("ie12.scs", "amsd { ie scope=top vsup=1.2 }\n");
    b.put("ie18.scs", "amsd { ie scope=top vsup=1.8 }\n");
    b.put(
        "dut.sp",
        "simulator lang=spectre
parameters mode=0
Rpad (pad 0) resistor r=1k
if (mode == 0) { include \"ie12.scs\" }
else { include \"ie18.scs\" }
simulator lang=spice
.step param mode list 0 1
simulator lang=spectre
run tran stop=10p",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"instance":"top","ports":{"d2a":[{"port":"drive","node":"pad"}]}}}"#,
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule dut(output wire drive); assign drive = 1'b1; endmodule",
    );
    let out = b.run(&[&["cosim", "--sweep"][..], INPUT, &["--probe", "v(pad)"]].concat());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && stderr.contains("embedded amsd IE settings"),
        "expected conditional amsd IE sweep rejection, got {out:?}"
    );
    // Absent amsd (None) vs explicit global vsup=auto also differ in auto-domain behavior.
    b.put("ie_none.scs", "\n");
    b.put("ie_auto.scs", "amsd { ie vsup=auto }\n");
    b.put(
        "dut.sp",
        "simulator lang=spectre
parameters mode=0
Rpad (pad 0) resistor r=1k
if (mode == 0) { include \"ie_none.scs\" }
else { include \"ie_auto.scs\" }
simulator lang=spice
.step param mode list 0 1
simulator lang=spectre
run tran stop=10p",
    );
    let out = b.run(&[&["cosim", "--sweep"][..], INPUT, &["--probe", "v(pad)"]].concat());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && stderr.contains("embedded amsd IE settings"),
        "expected absent vs vsup=auto amsd sweep rejection, got {out:?}"
    );
}

#[test]
fn run_zero_matches_standalone_and_batch_bytes_match_across_backends() {
    let b = bench();
    let mut baseline = None;
    for (backend, bin) in backends() {
        let flags = [
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                &bin,
                "--probe",
                PROBES,
            ][..],
            NOISE,
        ]
        .concat();
        let standalone = success(
            b.run(
                &[
                    &["cosim"][..],
                    INPUT,
                    &flags,
                    &[
                        "--wave-out",
                        &format!("{backend}.zwf"),
                        "--event-log",
                        &format!("{backend}.events"),
                    ],
                ]
                .concat(),
            ),
        );
        let csv = success(mc(&b, "1", "1", &flags));
        let mut lines = csv.lines();
        let columns = lines.next().unwrap().split(',').collect::<Vec<_>>();
        let row = lines.next().unwrap().split(',').collect::<Vec<_>>();
        assert_eq!(lines.next(), None);
        assert_eq!(
            columns,
            [
                "run",
                "status",
                "v(die)",
                "v(out)",
                "d(drive)",
                "d(sense)",
                "peak",
                "committed_trajectory_hash",
                "event_log_hash"
            ]
        );
        assert_eq!(row.len(), columns.len());
        assert_eq!(&row[..2], ["0", "ok"]);
        for (&label, &v) in columns[2..].iter().zip(&row[2..]) {
            let (_, reference) = standalone
                .lines()
                .filter_map(|line| line.split_once('='))
                .find(|(name, _)| name.trim() == label)
                .unwrap();
            if label.ends_with("_hash") {
                assert_eq!(v, reference, "{label}");
            } else {
                assert_eq!(
                    v.parse::<f64>().unwrap().to_bits(),
                    reference.trim().parse::<f64>().unwrap().to_bits(),
                    "{label}"
                );
            }
        }
        let csv = success(mc(&b, "24", "1", &flags));
        let json_flags = [&flags[..], &["-o", "trials.json"]].concat();
        let full = |workers| {
            success(mc(&b, "24", workers, &json_flags));
            String::from_utf8(b.bytes("trials.json")).unwrap()
        };
        let json = full("1");
        assert_eq!(csv, success(mc(&b, "24", "20", &flags)));
        assert_eq!(json, full("20"));
        let rows = csv
            .lines()
            .skip(1)
            .map(|r| r.split(',').collect::<Vec<_>>())
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), 24);
        assert_eq!(rows[0], row);
        assert_ne!(rows[0][2], rows[1][2]);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row[0], i.to_string());
            assert_eq!(row[1], "ok");
            // Check string hashes and numeric fields in the JSON rendering.
            assert!(json.contains(&format!(
                r#"[{},"ok",{},"{}","{}"]"#,
                row[0],
                row[2..7].join(","),
                row[7],
                row[8]
            )));
        }
        if let Some(expected) = baseline.replace((csv.clone(), json.clone())) {
            assert_eq!(expected, (csv, json));
        }
    }
    assert!(!b.0.join("cosim.zwf").exists() && !b.0.join("cosim.events").exists());
}

#[test]
fn default_noise_draws_distinguish_trial_and_cell() {
    let b = bench();
    // A resistor to ground has no memory. Sample the middle of each 10 ps
    // noise cell so the voltage directly measures that cell's held current.
    b.put(
        "dut.sp",
        "noise matrix
Rnoise out 0 1k
Cpad pad 0 10f
Vdd vdd 0 1
Vdie die 0 1
.tran 1p 40p
.meas tran c0 find v(out) at=5p
.meas tran c1 find v(out) at=15p
.meas tran c2 find v(out) at=25p
.meas tran c3 find v(out) at=35p
.end",
    );
    let flags = ["--noise-fmax", "50g", "--probe", "v(out)"];
    let csv = success(mc(&b, "4", "2", &flags));
    let draws: Vec<Vec<f64>> = csv
        .lines()
        .skip(1)
        .map(|row| {
            row.split(',')
                .skip(3)
                .take(4)
                .map(|v| v.parse().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(draws.len(), 4);
    for i in 1..4 {
        for j in 0..i {
            assert_ne!(draws[i][j], draws[j][i], "{csv}");
            assert_ne!(draws[i][i], draws[j][j], "{csv}");
        }
    }
}

#[test]
fn deck_noise_stream_is_independent_of_parameter_draws() {
    let b = bench();
    b.put(
        "dut.sp",
        &DECK.replace(
            ".end",
            ".trannoise fmax=50g seed=18446744073709551615\n.end",
        ),
    );
    let run = |param| {
        success(mc(
            &b,
            "4",
            "2",
            &["--param-seed", param, "--probe", "v(die),v(out)"],
        ))
    };
    let first = run("1");
    let second = run("2");
    let fields = |s: &str, column| {
        s.lines()
            .skip(1)
            .map(|r| r.split(',').nth(column).unwrap().to_owned())
            .collect::<Vec<_>>()
    };
    assert_ne!(fields(&first, 2), fields(&second, 2));
    assert_eq!(fields(&first, 3), fields(&second, 3));
    assert_ne!(fields(&first, 3)[0], fields(&first, 3)[1]);
    b.put(
        "dut.sp",
        &DECK.replace(".end", ".trannoise fmax=50g seed=1\n.end"),
    );
    let other_noise = run("1");
    assert_eq!(fields(&first, 2), fields(&other_noise, 2));
    assert_ne!(fields(&first, 3), fields(&other_noise, 3));
}

#[test]
fn fatal_dies_keep_their_row_and_schema_errors_leave_stdout_empty() {
    let b = bench();
    b.put(
        "dut.sv",
        &SV.replace(
            "#17 drive=1;",
            "#2 if (sense === 1'b1) $fatal(1, \"bad die\"); #15 drive=1;",
        ),
    );
    let flags = [
        "--source", "Vdie", "--mean", "0.5", "--sigma", "0.5", "--seed", "123", "--probe",
        "v(die)", "--json",
    ];
    let mut baseline = None;
    for (backend, bin) in backends() {
        let flags = [
            &flags[..],
            &["--digital-backend", backend, "--digital-bin", &bin],
        ]
        .concat();
        let out = mc(&b, "24", "20", &flags);
        let errors = String::from_utf8_lossy(&out.stderr).into_owned();
        let json = success(out);
        let failed = json.matches(r#""failed",null,null,null,null"#).count();
        assert!(failed > 0 && failed < 24, "{json}");
        assert_eq!(failed, errors.matches("MC run ").count());
        assert_eq!(json, success(mc(&b, "24", "1", &flags)));
        if let Some(expected) = baseline.replace(json.clone()) {
            assert_eq!(expected, json);
        }
    }
    for (flag, value) in [("--probe", "d(absent)"), ("--errpreset", "invalid")] {
        let out = mc(&b, "4", "4", &[flag, value]);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
    }
    b.put("dut.sp", &DECK.replace(".end", ".options reltol=-1\n.end"));
    let invalid = mc(&b, "4", "4", &[]);
    assert!(
        !invalid.status.success() && invalid.stdout.is_empty(),
        "{invalid:?}"
    );
    b.put("dut.sp", DECK);
    b.put("dut.sv", &SV.replace("drive=1", "drive=invalid_expr"));
    let out = mc(&b, "4", "4", &[]);
    assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
}

#[test]
fn cosim_startup_and_protocol_failures_are_trial_local() {
    let b = bench();
    b.put("dut.sp", "capacitive load\nCload gate 0 1p\n.tran 1p 4p");
    b.put(
        "dut.sv",
        "module dut(output [63:0] v); assign v=$realtobits(1.0); endmodule",
    );
    // Only the floating node fails the analog solve. A peer mismatch is trial-local.
    for (dc, code, solver_failure) in [
        ("", "COSIM-FLOATING-DC-NODE", true),
        (r#","dc_v":0"#, "COSIM-DC-MISMATCH", false),
    ] {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,"structure":{{"ports":{{"d2a_real":[{{"port":"v","node":"gate","r_ohm":1{dc}}}]}}}}}}"#),
        );
        let output = mc(&b, "4", "4", &["--probe", "r(v)"]);
        let errors = String::from_utf8_lossy(&output.stderr);
        if solver_failure {
            assert!(!output.status.success(), "{output:?}");
            assert!(errors.contains("MC solver failures: 4"), "{errors}");
        } else {
            assert!(output.status.success(), "{output:?}");
            assert!(!errors.contains("MC solver failures:"), "{errors}");
        }
        assert_eq!(errors.matches(code).count(), 4, "{errors}");
        let csv = String::from_utf8(output.stdout).unwrap();
        let mut rows = csv.lines();
        assert_eq!(
            rows.next(),
            Some("run,status,r(v),committed_trajectory_hash,event_log_hash")
        );
        for i in 0..4 {
            assert!(errors.contains(&format!("MC run {i}:")), "{errors}");
            assert_eq!(rows.next().unwrap(), format!("{i},failed,,,"));
        }
        assert_eq!(rows.next(), None);
        let invalid = mc(&b, "4", "4", &["--probe", "r(absent)"]);
        assert!(!invalid.status.success() && invalid.stdout.is_empty());
    }
}

#[cfg(unix)]
#[test]
fn vpi_peer_exit_before_banner_aborts_the_entire_mc_job() {
    let b = bench();
    executable::write(&b.0.join("compiler"), "#!/bin/sh\nexec iverilog \"$@\"\n").unwrap();
    executable::write(&b.0.join("vvp"), "#!/bin/sh\nexit 1\n").unwrap();
    let out = mc(
        &b,
        "2",
        "1",
        &[
            "--sync",
            "vpi",
            "--digital-backend",
            "icarus",
            "--digital-bin",
            "./compiler",
        ],
    );
    assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("VPI startup failed"),
        "{out:?}"
    );
}

#[cfg(target_os = "linux")]
#[test]
fn one_compile_and_bounded_parent_rss_through_256_isolated_trials() {
    use std::{
        collections::BTreeSet,
        fs,
        os::unix::fs::{symlink, PermissionsExt},
    };

    for (backend, bin) in backends() {
        let b = bench();
        // Only trial launches count toward the parent RSS samples.
        // A wrapper delegates to the real compiled simulator for all 256 dies.
        let compile = r#"echo compile >> "$here/builds""#;
        let sample = r#"awk -v dir="$TMPDIR" '/^VmHWM:/ {print $2, dir}' "/proc/$PPID/status" >> "$here/starts""#;
        let script = |name, body: &str| {
            b.put(
                name,
                &format!("#!/bin/sh\nset -eu\nhere=$(dirname \"$0\")\n{body}\n"),
            );
            fs::set_permissions(b.0.join(name), fs::Permissions::from_mode(0o755)).unwrap();
        };
        if backend == "icarus" {
            script("compiler", &format!("{compile}\nexec iverilog \"$@\""));
            script("vvp", &format!("{sample}\nexec vvp \"$@\""));
        } else {
            symlink(bin, b.0.join("xezim")).unwrap();
            script(
                "compiler",
                &format!(
                    r#"case "$1" in
  -V|--no-cache) ;;
  --compile) {compile} ;;
  *) {sample} ;;
esac
exec "$here/xezim" "$@""#
                ),
            );
        }
        let flags = [
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                "./compiler",
                "--probe",
                PROBES,
            ][..],
            NOISE,
        ]
        .concat();
        let csv = success(mc(&b, "256", "4", &flags));
        assert_eq!(csv.lines().count(), 257);
        assert_eq!(csv.matches(",ok,").count(), 256);
        assert_eq!(b.bytes("builds"), b"compile\n");
        let starts = String::from_utf8(b.bytes("starts")).unwrap();
        let rows: Vec<_> = starts
            .lines()
            .map(|line| line.split_once(' ').unwrap())
            .collect();
        assert_eq!(rows.len(), 256);
        assert_eq!(
            rows.iter()
                .map(|(_, dir)| dir)
                .collect::<BTreeSet<_>>()
                .len(),
            256
        );
        let rss = |range: std::ops::Range<usize>| {
            rows[range]
                .iter()
                .map(|(kb, _)| kb.parse::<usize>().unwrap())
                .max()
                .unwrap()
        };
        let warm = rss(0..64);
        let final_peak = rss(192..256);
        eprintln!("{backend} 4 workers, 256 trials: parent peak {warm} KiB by launch 64, {final_peak} KiB by launch 256");
        assert!(
            final_peak <= warm + 2048,
            "{backend} parent RSS grew {warm} -> {final_peak} KiB"
        );
    }
}

#[test]
fn named_islands_split_local_draws_and_share_process_variation() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        "module dut(output qa, output qb); assign qa=0; assign qb=0; endmodule",
    );
    b.put(
        "lane.sp",
        include_str!("../../../../tests/fixtures/issues/1313/lane.sp"),
    );
    b.put(
        "lane.scs",
        include_str!("../../../../tests/fixtures/issues/1313/lane.scs"),
    );
    for (deck, probes) in [
        ("lane.sp", "v(a.local),v(b.local)"),
        ("lane.scs", "v(a.local),v(b.local),v(a.shared),v(b.shared)"),
    ] {
        b.put(
            "map.json",
            &r#"{"schema_version":3,"structure":{
            "islands":{"a":"DECK","b":"DECK"},"settings":{"vdd":1},
            "ports":{"d2a":[{"port":"qa","node":"a.q"},{"port":"qb","node":"b.q"}]}}}"#
                .replace("DECK", deck),
        );
        let run = |threads| {
            success(b.run(&[
                "mc",
                "--analysis",
                "cosim",
                "--runs",
                "4",
                "--seed",
                "1",
                "--threads",
                threads,
                "--digital-backend",
                "icarus",
                "--sv",
                "dut.sv",
                "--top",
                "dut",
                "--connect",
                "map.json",
                "--probe",
                probes,
            ]))
        };
        let csv = run("1");
        assert_eq!(csv, run("4"));
        let rows: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|row| row.split(',').collect::<Vec<_>>())
            .collect();
        assert_eq!(rows.len(), 4);
        for row in &rows {
            assert_eq!(row[1], "ok");
            assert_ne!(row[2], row[3], "{deck} {row:?}");
            if deck == "lane.scs" {
                assert_eq!(row[4], row[5], "{row:?}");
            }
        }
        assert_ne!(rows[0][2], rows[1][2]);
        if deck == "lane.scs" {
            assert_ne!(rows[0][4], rows[1][4]);
        }
    }
}

#[test]
fn named_spectre_dies_and_unresolved_measures_match_standalone() {
    let b = bench();
    b.put(
        "source.scs",
        "simulator lang=spectre
parameters p=0.5
statistics { process { vary p dist=gauss std=0.2 } }
Bias (die 0) vsource dc=p
Supply (vdd 0) vsource dc=1
",
    );
    b.put("load.sp", "load island\nVdd vdd 0 1\nR1 pad out 1k\nC1 out 0 10f\n.tran 1p 80p\n.meas tran miss when v(out)=2 rise=1");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"src":"source.scs","load":"load.sp"},"sample_ps":3,"ports":{
        "d2a":[{"port":"drive","node":"load.pad"}],"a2d":[{"port":"sense","node":"src.die"}]}}}"#,
    );
    let flags = &[
        "--sv",
        "dut.sv",
        "--top",
        "dut",
        "--connect",
        "map.json",
        "--mode",
        "sampled",
        "--probe",
        "v(src.die),v(load.out)",
        "--param-seed",
        "12",
    ];
    let cold = success(b.run(&[&["cosim"][..], flags].concat()));
    let csv = super::expect_code(
        b.run(&[&["mc", "--analysis", "cosim", "--runs", "8"][..], flags].concat()),
        5,
    );
    let rows = csv
        .lines()
        .skip(1)
        .map(|s| s.split(',').collect::<Vec<_>>())
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 8);
    assert_ne!(rows[0][2], rows[1][2]);
    assert!(rows.iter().all(|r| r[1] == "unresolved" && r[4].is_empty()));
    assert!(cold.contains("load.miss = unresolved"));
    for (i, name) in [(2, "v(src.die)"), (3, "v(load.out)")] {
        let reference = cold
            .lines()
            .find_map(|l| l.strip_prefix(&format!("{name} = ")))
            .unwrap();
        assert_eq!(
            rows[0][i].parse::<f64>().unwrap().to_bits(),
            reference.parse::<f64>().unwrap().to_bits()
        );
    }
    assert!(cold.contains(&format!("committed_trajectory_hash={}", rows[0][5])));
    assert!(cold.contains(&format!("event_log_hash={}", rows[0][6])));
}

#[test]
fn swept_stops_and_relative_rom_reads_follow_each_point() {
    let b = bench();
    b.put("rom.hex", "1\n");
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(input sense, output reg drive);
reg rom[0:0];
initial begin $readmemh(\"rom.hex\", rom); drive=rom[0]; #15 drive=0; end
endmodule",
    );
    b.put(
        "dut.sp",
        &DECK.replace(".tran 0.5p 80p", ".step param k list 1 2\n.tran 1p {k*10p}"),
    );
    for mode in ["event", "sampled"] {
        let csv = success(mc(&b, "2", "2", &["--mode", mode, "--probe", "d(drive)"]));
        let rows: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|s| s.split(',').take(4).collect::<Vec<_>>())
            .collect();
        assert_eq!(
            rows,
            [
                ["1", "0", "ok", "1"],
                ["1", "1", "ok", "1"],
                ["2", "0", "ok", "0"],
                ["2", "1", "ok", "0"]
            ]
        );
    }
}

#[test]
fn sampled_stops_retime_each_peer_and_invalid_stops_fail_only_their_row() {
    let b = bench();
    // drive rises at 17 ps, so its final value distinguishes the two valid stops.
    b.put(
        "dut.sp",
        &DECK.replace("80p", "{if(offset<0.4,10p,if(offset>0.6,10.5p,20p))}"),
    );
    for mode in ["event", "sampled"] {
        let flags = [
            "--mode",
            mode,
            "--probe",
            "v(die),d(drive)",
            "--param-seed",
            "2",
        ];
        let out = mc(&b, "24", "4", &flags);
        let errors = String::from_utf8_lossy(&out.stderr).into_owned();
        let csv = success(out);
        assert_eq!(csv, success(mc(&b, "24", "1", &flags)));
        assert!(csv.lines().nth(1).unwrap().starts_with("0,failed,"));
        assert!(csv.lines().nth(2).unwrap().starts_with("1,ok,"));
        let mut counts = [0; 3];
        for (run, line) in csv.lines().skip(1).enumerate() {
            let row: Vec<_> = line.split(',').collect();
            assert_eq!(row[0], run.to_string());
            if row[1] == "failed" {
                assert!(row[2..].iter().all(|field| field.is_empty()), "{line}");
                assert!(
                    errors.contains(&format!(
                        "MC run {run}: transient stop must be a whole number"
                    )),
                    "{errors}"
                );
                counts[2] += 1;
            } else {
                assert_eq!(row[1], "ok");
                let offset: f64 = row[2].parse().unwrap();
                assert!(offset <= 0.6);
                let high = usize::from(offset >= 0.4);
                assert_eq!(row[3], high.to_string());
                counts[high] += 1;
            }
        }
        assert_eq!(counts.iter().sum::<usize>(), 24);
        assert!(counts.iter().all(|n| *n > 0), "{counts:?}");
    }
}

#[test]
fn failed_first_deck_elaboration_still_publishes_later_draws() {
    let b = bench();
    b.put(
        "dut.sp",
        &DECK.replace("Vdie die 0 {offset}", "Vdie die 0 {sqrt(0.6-offset)}"),
    );
    let out = mc(&b, "2", "2", &["--param-seed", "2", "--probe", "v(die)"]);
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("MC run 0:"),
        "{out:?}"
    );
    let csv = success(out);
    assert!(csv.lines().nth(1).unwrap().starts_with("0,failed,"));
    assert!(csv.lines().nth(2).unwrap().starts_with("1,ok,"));
}

#[test]
fn sampled_measurement_binding_failure_keeps_cosim_rows_and_hash_columns() {
    let b = bench();
    b.put(
        "dut.sp",
        &DECK.replace(
            ".meas tran peak max v(out)",
            ".if offset <= 0.6\nVtap tap 0 2\n.endif\n.meas tran peak max v(tap)",
        ),
    );
    let flags = ["--param-seed", "2"];
    let output = mc(&b, "2", "2", &flags);
    let errors = String::from_utf8_lossy(&output.stderr);
    assert!(
        errors.contains("MC run 0:") && errors.contains("tap"),
        "{errors}"
    );
    let csv = success(output);
    assert_eq!(csv, success(mc(&b, "2", "1", &flags)));
    let mut rows = csv.lines();
    assert_eq!(
        rows.next(),
        Some("run,status,peak,committed_trajectory_hash,event_log_hash")
    );
    assert_eq!(rows.next(), Some("0,failed,,,"));
    assert!(rows.next().unwrap().starts_with("1,ok,2,"));
    assert_eq!(rows.next(), None);
}

#[test]
fn invalid_sampled_diode_model_fails_only_its_trial() {
    let b = bench();
    b.put(
        "dut.sp",
        "sampled diode
Vdd vdd 0 1
Vdie die 0 0.5
Rpad pad 0 1k
Dsample 0 die md
.param x=agauss(1u,1u,1)
.model md D(bv=5 ibv={x})
.tran 1p 5p",
    );
    let out = mc(&b, "32", "4", &[]);
    let errors = String::from_utf8_lossy(&out.stderr).into_owned();
    let csv = success(out);
    assert_eq!(csv.lines().count(), 33);
    let failed = csv.matches(",failed,").count();
    assert!(failed > 0 && failed < 32, "{csv}");
    assert_eq!(
        errors
            .matches("diode IBV must be finite and positive")
            .count(),
        failed,
        "{errors}"
    );
}

#[test]
fn qualified_source_checks_hierarchical_and_island_owners() {
    let b = bench();
    b.put(
        "dut.sp",
        &DECK.replace(
            ".end",
            ".subckt cell p\nVbias p 0 0.25\n.ends\nX1 voltage cell\n.end",
        ),
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"islands":{"x1":"die.sp"},"ports":{"d2a":[{"port":"drive","node":"pad"}],"a2d":[{"port":"sense","node":"die"}]}}}"#);
    let flags = [
        "--source",
        "x1.vbias",
        "--mean",
        "0.75",
        "--sigma",
        "0",
        "--probe",
        "v(voltage)",
    ];
    b.put("die.sp", "second die\nVbias vdd 0 1");
    let out = mc(&b, "1", "1", &flags);
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("ambiguous"),
        "{out:?}"
    );
    b.put("die.sp", "second die\nVdd vdd 0 1");
    let csv = success(mc(&b, "1", "1", &flags));
    assert!(csv.contains("0,0.75,ok,0.75,"), "{csv}");
}

#[test]
fn final_voltage_probes_preserve_case_and_differential_columns() {
    let b = bench();
    let flags = [
        "--digital-backend",
        "icarus",
        "--probe",
        "V(VDD),v(die),v(VDD,die),d(drive)",
    ];
    let output = success(b.run(&[&["cosim"][..], INPUT, &flags].concat()));
    let value = |label| {
        output
            .lines()
            .filter_map(|s| s.split_once(" = "))
            .find(|(name, _)| *name == label)
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    assert_eq!(value("V(VDD)"), 1.);
    assert_eq!(value("v(VDD,die)"), 1. - value("v(die)"));
    let csv = success(mc(&b, "1", "1", &flags));
    assert!(
        csv.starts_with("run,status,V(VDD),v(die),\"v(VDD,die)\",d(drive),peak,"),
        "{csv}"
    );
}

#[test]
fn phase_counters_preserve_cosim_rows_across_worker_counts() {
    let b = bench();
    let flags = &["--probe", PROBES, "--json"][..];
    let plain = success(mc(&b, "3", "1", flags));
    let counted = [flags, &["--phase-counters"]].concat();
    let serial = success(mc(&b, "3", "1", &counted));
    assert_eq!(serial, success(mc(&b, "3", "3", &counted)));
    let (rows, counters) = serial.split_once(r#","phase_counters":"#).unwrap();
    let (counters, suffix) = counters.split_once(r#"}],"total_rows":"#).unwrap();
    assert_eq!(format!(r#"{rows}}}],"total_rows":{suffix}"#), plain);
    let log = format!("phase_counters={counters}");
    zams_cli::phase_counters::PhaseCounters::from_stderr(&log).unwrap();
}

#[test]
fn issue_966_quiet_slacks_are_empty_without_invalidating_mc_trials() {
    let b = Bench::new();
    let deck = "Quiet hold
Vdd vdd 0 1
Vck ck 0 pulse(0 1 2n 10p 10p 0.5n 2n)
Vd d 0 pwl(0 0 1.5n 0 1.51n 1)
Rq q 0 1k
.tran 10p 5n
.meas tran qf find v(q) at=3n
.end";
    b.put("dut.sp", deck);
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs
module dut(input ck,d, output reg q); initial q=0; always @(posedge ck) q<=d; endmodule",
    );
    let map = r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd","tr_ps":7},
"ports":{"a2d":[{"port":"ck","node":"ck"},{"port":"d","node":"d"}],"d2a":[{"port":"q","node":"q"}]}},
"checks":{"setup_hold":[{"name":"c","data":"d","clock":"ck","setup_ps":200,"hold_ps":20}]}}"#;
    let flags = ["--digital-backend", "icarus", "--probe", "qf"];
    let with_spec = |spec: &str| {
        mc(
            &b,
            "2",
            "1",
            &[&flags[..], &["--spec", spec, "--min-yield", "90"]].concat(),
        )
    };
    let report_only = map.replace(r#""hold_ps":20"#, r#""hold_ps":20,"report_only":true"#);
    let setup_only = map.replace(r#","hold_ps":20"#, "");
    for config in [map, &report_only, &setup_only] {
        b.put("map.json", config);
        let csv = success(mc(&b, "2", "2", &flags));
        let rows = csv.lines().skip(1).collect::<Vec<_>>();
        assert_eq!(rows.len(), 2);
        for row in rows {
            let cells = row.split(',').collect::<Vec<_>>();
            assert_eq!((cells[1], cells[4], cells[6]), ("ok", "", ""), "{csv}");
        }
        let summary = success(with_spec("qf > 0.5"));
        let mut lines = summary.lines();
        let fields = lines
            .next()
            .unwrap()
            .split(',')
            .zip(lines.next().unwrap().split(','))
            .collect::<std::collections::BTreeMap<_, _>>();
        assert_eq!(fields["unresolved"], "0");
        assert_eq!(fields["yield"], "1");
        assert_eq!(fields["timing_c_wire_hold_slack_s_count"], "0");
    }
    // A quiet check cannot satisfy an explicit numeric spec on its slack.
    b.put("map.json", map);
    super::expect_code(with_spec("timing_c_wire_hold_slack_s >= 0"), 1);
    // A real missing measurement and a clock with no capture still bind.
    let no_clock = deck.replace("pulse(0 1 2n 10p 10p 0.5n 2n)", "0");
    let missing = deck.replace(".end", ".meas tran missing when v(q)=2 rise=1\n.end");
    for invalid in [&missing, &no_clock] {
        b.put("dut.sp", invalid);
        let csv = super::expect_code(mc(&b, "1", "1", &flags), 5);
        assert!(csv.contains("0,unresolved,"), "{csv}");
    }
    b.put("dut.sp", &no_clock);
    b.put("map.json", &report_only);
    let csv = success(mc(&b, "1", "1", &flags));
    assert!(csv.contains("0,ok,"), "{csv}");
}
