use super::{column, edges, success, xezim, Bench};
use std::{fs, path::Path};

const MAP: &str = include_str!("../../examples/cosim-vams/map.json");
const FLAGS: &[&str] = &[
    "--connect",
    "models/map.json",
    "--sv",
    "pulse.sv",
    "--top",
    "pulse",
    "--probe",
    "v(filter.out),v(detector.flag)",
];

fn bench() -> Bench {
    let b = Bench::new();
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/cosim-vams");
    fs::create_dir(b.0.join("models")).unwrap();
    for file in ["map.json", "island.sp", "filter.va", "detect.vams"] {
        fs::copy(examples.join(file), b.0.join("models").join(file)).unwrap();
    }
    fs::copy(examples.join("pulse.sv"), b.0.join("pulse.sv")).unwrap();
    b
}

fn result<'a>(stdout: &'a str, label: &str) -> &'a str {
    stdout
        .lines()
        .filter_map(|line| line.split_once('='))
        .find(|(k, _)| k.trim() == label)
        .unwrap()
        .1
        .trim()
}

fn oracle(b: &Bench, wave: &str, log: &str) {
    let events = b.bytes(log);
    let actual = edges(&events, "sense");
    let peak = 0.8 * (1. - (-82.0_f64 / 40.).exp());
    let rise = 23. - 40. * (1.0_f64 - 0.5 / 0.8).ln();
    let fall = 105. + 40. * (peak / 0.25).ln();
    assert_eq!(actual.len(), 2, "{actual:?}");
    for ((time, bit), (expected, level)) in actual.into_iter().zip([(rise, 1), (fall, 0)]) {
        assert_eq!(bit, level);
        assert!((time - expected).abs() < 0.1, "{time} vs {expected} ps");
    }
    let flag = edges(&events, "flag");
    assert_eq!(flag.len(), 1, "{flag:?}");
    assert_eq!(flag[0].1, 1);
    assert!((flag[0].0 - 121.).abs() < 0.01, "{flag:?}");
    let mut w = b.wave(wave);
    for label in ["v(filter.flag)", "v(detector.out)"] {
        assert!(column(&mut w, label).iter().all(|v| *v == 0.), "{label}");
    }
}

#[test]
fn one_pole_crossings_rollback_and_restore() {
    let b = bench();
    let mut backends = vec![("icarus", "iverilog".into())];
    backends.extend(xezim::binary().map(|exe| ("xezim", exe)));
    for (backend, bin) in backends {
        let args = [
            FLAGS,
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                bin.to_str().unwrap(),
            ],
        ]
        .concat();
        let state = format!("{backend}.ckpt");
        let run = |suffix: &str, opts: &[&str]| {
            let wave = format!("{backend}-{suffix}.zwf");
            let log = format!("{backend}-{suffix}.events");
            let stdout = success(
                b.run(
                    &[
                        &["cosim"],
                        args.as_slice(),
                        &["--wave-out", &wave, "--event-log", &log],
                        opts,
                    ]
                    .concat(),
                ),
            );
            assert!(
                result(&stdout, "island[filter].rollback_count")
                    .parse::<usize>()
                    .unwrap()
                    > 0
            );
            oracle(&b, &wave, &log);
            for (name, ext) in [(wave, "zwf"), (log, "events")] {
                assert!(
                    b.bytes(&name) == b.bytes(&format!("icarus-cold.{ext}")),
                    "{name}"
                );
            }
            stdout
        };
        let cold = run("cold", &[]);
        for replay in [
            run("save", &["--save-at", "105ps", "--save-state", &state]),
            run("restore", &["--restart", &state]),
        ] {
            for key in ["committed_trajectory_hash", "event_log_hash"] {
                assert_eq!(result(&replay, key), result(&cold, key));
            }
        }
        for command in [
            &["cosim", "--sweep"][..],
            &["mc", "--analysis", "cosim", "--runs", "2"],
        ] {
            let csv = success(b.run(&[command, &args].concat()));
            let mut lines = csv.lines();
            let cols: Vec<_> = lines.next().unwrap().split(',').collect();
            let rows: Vec<_> = lines.collect();
            assert_eq!(rows.len(), if command[0] == "mc" { 2 } else { 1 });
            for row in rows {
                for (label, value) in cols.iter().copied().zip(row.split(',')) {
                    match label {
                        "point" | "run" => (),
                        "status" => assert_eq!(value, "ok"),
                        s if s.ends_with("_hash") => assert_eq!(value, result(&cold, s)),
                        s => assert_eq!(
                            value.parse::<f64>().unwrap().to_bits(),
                            result(&cold, s).parse::<f64>().unwrap().to_bits()
                        ),
                    }
                }
            }
        }
    }
}

#[test]
fn checkpoint_rejects_edited_sources_and_unsupported_laws_before_sv_startup() {
    let b = bench();
    let run = |args: &[&str]| b.run(&[&["cosim"], FLAGS, args].concat());
    success(run(&["--save-at", "105ps", "--save-state", "state"]));
    let fail = |args: &[&str], message: &str| {
        let out = run(&[
            &[
                "--digital-bin",
                "missing-simulator",
                "--wave-out",
                "failed.zwf",
                "--event-log",
                "failed.events",
            ][..],
            args,
        ]
        .concat());
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(message),
            "{out:?}"
        );
        assert!(!b.0.join("failed.zwf").exists() && !b.0.join("failed.events").exists());
    };
    for path in ["models/filter.va", "models/detect.vams"] {
        let contents = String::from_utf8(b.bytes(path)).unwrap();
        b.put(path, &format!("{contents}\n// updated\n"));
        fail(&["--restart", "state"], "COSIM-RESTORE-DIVERGED");
        b.put(path, &contents);
    }
    for body in [
        "if (V(pad)>0) I(out) <+ V(pad); else I(out) <+ 0;",
        "I(out) <+ idt(V(out));",
    ] {
        b.put(
            "models/filter.va",
            &format!("module lowpass(inout electrical pad,out); analog begin {body} end endmodule"),
        );
        fail(
            &["--save-at", "105ps", "--save-state", "failed.ckpt"],
            "typed device checkpoint support",
        );
        assert!(!b.0.join("failed.ckpt").exists());
    }
}

#[test]
fn vams_map_rejects_conditional_branches_before_loading_islands() {
    for path in ["models/detect.vams", "models/filter.va"] {
        let b = bench();
        let source = String::from_utf8(b.bytes(path)).unwrap();
        b.put(
            path,
            &format!(
                "`include \"disciplines.vams\"\n  `ifdef ALT\n{source}\n`else\n{source}\n`endif\n"
            ),
        );
        fs::remove_file(b.0.join("models/island.sp")).unwrap();
        let out = b.run(&[&["cosim"], FLAGS, &["--digital-bin", "missing"]].concat());
        assert!(!out.status.success());
        let err = String::from_utf8(out.stderr).unwrap();
        let norm = err.replace('\\', "/");
        assert!(
            norm.contains(&format!(
                "{path}:2:3: unsupported preprocessor directive `ifdef ALT"
            )),
            "{err}"
        );
    }
}

#[test]
fn vams_requires_explicit_owners_and_matching_selectors() {
    let b = bench();
    for (from, to, error) in [
        ("\"island\": \"filter\",", "", "requires island"),
        (
            "\"island\": \"filter\"",
            "\"island\": \"absent\"",
            "unknown island",
        ),
        ("\"top\":", "\"module\":", "requires typed and top"),
        ("\"driver\":", "\"typed\":", "requires typed and top"),
        (
            "\"module\":",
            "\"top\": \"pulse\", \"module\":",
            "requires typed and top",
        ),
    ] {
        b.put("models/map.json", &MAP.replace(from, to));
        let out = b.run(&[&["cosim"], FLAGS].concat());
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(error),
            "{out:?}"
        );
    }
}

#[test]
fn local_guard_zero_on_a_later_island_preserves_sv_sense_zero() {
    let b = bench();
    b.put(
        "models/map.json",
        r#"{"schema_version":3,"structure":{
        "islands": {"a": "island.sp", "z": "island.sp"},
        "vams": [{"island": "z", "driver": "detect.vams", "module": "threshold"}],"ports":{
        "a2d": [{"port": "sense", "node": "a.vdd"}]}},"observe":{ "probes": ["z.flag"]
    }}"#,
    );
    b.put(
        "pulse.sv",
        "`timescale 1ps/1fs\nmodule pulse(input sense); endmodule",
    );
    let args = [
        "cosim",
        "--connect",
        "models/map.json",
        "--sv",
        "pulse.sv",
        "--top",
        "pulse",
        "--mode",
        "sampled",
    ];
    success(b.run(&args));
    let mut wave = b.wave("cosim.zwf");
    assert!(column(&mut wave, "d(sense)").iter().all(|s| *s == 1.));
    let flag = column(&mut wave, "v(z.flag)");
    assert_eq!(flag[0], 0.);
    assert_eq!(*flag.last().unwrap(), 1.);
}

#[test]
fn island_typed_law_can_read_driver_port_missing_from_spice() {
    let b = bench();
    b.put(
        "models/map.json",
        &MAP.replace(
            r#"{"island": "detector", "driver""#,
            r#"{"island": "detector", "typed": "read.va", "top": "read_flag"},
           {"island": "detector", "driver""#,
        ),
    );
    b.put(
        "models/read.va",
        "module read_flag(inout electrical ctrl, out);
  analog I(out) <+ -1e-3 * V(ctrl);
endmodule",
    );
    let driver = String::from_utf8(b.bytes("models/detect.vams")).unwrap();
    b.put("models/detect.vams", &driver.replace("flag", "ctrl"));
    success(b.run(&[&["cosim"], FLAGS, &["--wave-out", "shared.zwf"]].concat()));
    let mut wave = b.wave("shared.zwf");
    let out = column(&mut wave, "v(detector.out)");
    assert!(out[0].abs() < 1e-9 && (out.last().unwrap() - 1.).abs() < 1e-8);
}
