//! Inputs must be regular files. Eager readers also enforce size limits.
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output, Stdio},
    time::{Duration, Instant},
};
#[cfg(target_os = "linux")]
#[path = "../support/write_lease.rs"]
mod write_lease;

struct Case(PathBuf);

impl Case {
    fn new(name: &str) -> Self {
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("bounded-{name}-{}", std::process::id()));
        fs::create_dir_all(dir.join("study")).unwrap();
        fs::write(
            dir.join("d.sp"),
            "* deck\nV1 pad 0 1\nR1 pad out 10\nR2 out 0 1k\n.tran 1n 5n\n.end\n",
        )
        .unwrap();
        fs::write(dir.join("dut.sv"), "module dut; endmodule\n").unwrap();
        fs::write(dir.join("map.json"), "{}").unwrap();
        Self(dir)
    }

    /// Run with a deadline, so a blocked open fails instead of hanging the suite.
    fn run(&self, args: &[&str]) -> Output {
        let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let deadline = Instant::now() + Duration::from_secs(30);
        while child.try_wait().unwrap().is_none() {
            if Instant::now() > deadline {
                child.kill().unwrap();
                child.wait().unwrap();
                panic!("{args:?} blocked");
            }
            std::thread::sleep(Duration::from_millis(5));
        }
        child.wait_with_output().unwrap()
    }

    fn rejects(&self, reason: &str) {
        for args in LOADERS {
            let out = self.run(args);
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(3), "{args:?}: {err}");
            // check and study center keep their own established wording.
            let reason = match (args[0], args[1], reason) {
                ("check", "si" | "--manifest", "expected a regular file") => "not a regular file",
                ("study", "center", "file exceeds ") => "center plan exceeds 64 MiB",
                _ => reason,
            };
            assert!(err.contains(reason), "{args:?}: {err}");
            assert!(
                err.contains("input.json") || err.contains("study.lock.json"),
                "{args:?} does not name the file: {err}"
            );
        }
    }

    fn rejects_source(&self, args: &[&str], path: &str, reason: &str) {
        let out = self.run(args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{args:?}: {err}");
        assert!(
            err.contains(path) && err.contains(reason),
            "{args:?}: {err}"
        );
    }

    fn rejects_eager_sources(&self, path: &str, reason: &str) {
        fs::write(
            self.0.join("auto.json"),
            r#"{"schema_version":3,"structure":{"auto_connect":true,"settings":{"vdd":"pad"}}}"#,
        )
        .unwrap();
        for args in [
            &["pdk", "compile", path][..],
            &["sim", "--netlist", "d.sp", "--typed-vams", path],
            &[
                "cosim",
                "--ie-report",
                "--connect",
                "auto.json",
                "--netlist",
                "d.sp",
                "--top",
                "dut",
                "--sv",
                path,
            ],
        ] {
            self.rejects_source(args, path, reason);
        }
    }

    fn rejects_special_source(&self, path: &str) {
        fs::write(
            self.0.join("deck.scs"),
            format!("simulator lang=spectre\ninclude \"{path}\"\n"),
        )
        .unwrap();
        // The dump reader hashes referenced files before parsing the cells.
        fs::write(
            self.0.join("paths.json"),
            r#"{"schema":"opensta.paths/1","window_version":2,"sta_version":"3.1.0","mode":"max",
            "top":"dut","section":"tt","hashes":{},"corner":{},"launch_data":{},
            "pins":[],"unannotated":0,"paths":[{"endpoint":"out","points":[],
            "window_origin":0,"required":0}],"files":{"cells":"INPUT","liberty":"INPUT",
            "dump":"INPUT","sta":"INPUT","models":"INPUT","verilog":"INPUT",
            "sdc":"INPUT","spef":"INPUT"}}"#
                .replace("INPUT", path),
        )
        .unwrap();
        for args in [
            &["sim", "--netlist", path][..],
            &["sim", "--netlist", "deck.scs"],
            &["sim", "--netlist", "d.sp", "--parasitics", path],
            &["sim", "--netlist", "d.sp", "--dspf", path],
            &["check", "--sta-paths", "paths.json", "--min-paths", "1"],
            &[
                "sim",
                "--netlist",
                "d.sp",
                "--restart",
                path,
                "--probe",
                "v(out)",
            ],
        ] {
            self.rejects_source(args, path, "expected a regular file");
        }
        self.rejects_eager_sources(path, "expected a regular file");
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// Every command reads `input.json`, or the `study.lock.json` beside it.
const LOADERS: &[&[&str]] = &[
    &["check", "si", "input.json"],
    &["check", "--manifest", "input.json"],
    &["check", "--sta-paths", "input.json"],
    &["study", "center", "input.json"],
    &["study", "run", "input.json", "--out", "out"],
    &["study", "pmic", "input.json"],
    &["study", "branches", "input.json", "--out", "out"],
    &["study", "report", "study"],
    &["char", "--liberty", "input.json", "--out", "c.lib"],
    &["rf", "--pll-noise", "input.json"],
    &[
        "cosim",
        "--connect",
        "input.json",
        "--netlist",
        "d.sp",
        "--sv",
        "dut.sv",
    ],
    &[
        "cosim",
        "--connect",
        "map.json",
        "--config",
        "input.json",
        "--netlist",
        "d.sp",
        "--sv",
        "dut.sv",
    ],
    &["cosim", "--ie-report", "input.json"],
    &[
        "sim",
        "--soa",
        "--netlist",
        "d.sp",
        "--probe",
        "v(out)",
        "--limit",
        "2",
        "--aging",
        "input.json",
        "--thermal-history",
        "input.json",
    ],
];

#[cfg(unix)]
fn pipe(path: &std::path::Path) {
    assert!(Command::new("mkfifo").arg(path).status().unwrap().success());
}

#[cfg(target_os = "linux")]
#[test]
fn retry_rejects_a_pipe_swapped_in_during_a_lease_break() {
    let case = Case::new("lease-pipe");
    let input = case.0.join("d.sp");
    let replacement = case.0.join("pipe");
    pipe(&replacement);
    write_lease::with_lease(&input, Some((&replacement, &input)), || {
        case.rejects_source(
            &["sim", "--netlist", "d.sp"],
            "d.sp",
            "expected a regular file",
        );
    });
}

#[cfg(unix)]
#[test]
fn vector_and_wave_inputs_reject_named_pipes_without_blocking() {
    let case = Case::new("vector-wave");
    pipe(&case.0.join("p"));
    fs::write(
        case.0.join("vec.sp"),
        "vectors\n.vec \"p\"\nR1 out 0 1k\n.tran 1n 5n\n.end\n",
    )
    .unwrap();
    fs::write(case.0.join("log"), "#tick_fs=1\n").unwrap();
    let wave = fs::File::create(case.0.join("good.zwf")).unwrap();
    let mut writer =
        zams_cli::xwf2::Writer::new(wave, &["time_s".into(), "v(out)".into()]).unwrap();
    writer.row(&[0., 1.]).unwrap();
    writer.finish().unwrap();
    for args in [
        &["sim", "--netlist", "vec.sp"][..],
        &["wave", "summary", "p"],
        &["wave", "query", "p", "--probe", "v(out)"],
        &["wave", "diff", "good.zwf", "p"],
        &[
            "wave", "zoom", "p", "--probe", "v(out)", "--start", "0", "--end", "1",
        ],
        &["wave", "eye", "p", "--probe", "v(out)", "--ui", "1n"],
        &["wave", "soa", "p", "--probe", "v(out)", "--limit", "1"],
        &["wave", "import", "p", "--out", "import.zwf"],
        &["wave", "query", "--events", "p"],
        &["wave", "query", "--events", "log", "--observe", "p"],
    ] {
        case.rejects_source(args, "p: ", "expected a regular file");
    }
}

#[cfg(unix)]
#[test]
fn sources_reject_unconnected_pipes_and_devices() {
    let case = Case::new("source-pipe");
    pipe(&case.0.join("pipe.sp"));
    case.rejects_special_source("pipe.sp");
    case.rejects_special_source("/dev/zero");
}

#[test]
fn sources_reject_directories() {
    let case = Case::new("source-dir");
    fs::create_dir(case.0.join("dir.sp")).unwrap();
    case.rejects_special_source("dir.sp");
}

#[cfg(unix)]
#[test]
fn loaders_reject_named_pipes_without_blocking() {
    let case = Case::new("pipe");
    pipe(&case.0.join("input.json"));
    pipe(&case.0.join("study/study.lock.json"));
    case.rejects("expected a regular file");
    // A link must not hide the pipe from the type check.
    std::os::unix::fs::symlink("input.json", case.0.join("link.json")).unwrap();
    for args in [
        ["check", "si", "link.json"],
        ["study", "center", "link.json"],
    ] {
        let out = case.run(&args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{err}");
        assert!(err.contains("regular file"), "{err}");
    }
}

#[test]
fn loaders_reject_directories() {
    let case = Case::new("dir");
    fs::create_dir(case.0.join("input.json")).unwrap();
    fs::create_dir(case.0.join("study/study.lock.json")).unwrap();
    case.rejects("expected a regular file");
}

#[test]
fn loaders_reject_oversized_files() {
    let case = Case::new("large");
    // Sparse, so the limit is checked without writing the data.
    let sparse = |name: &str, len| {
        let file = fs::File::create(case.0.join(name)).unwrap();
        file.set_len(len).unwrap();
    };
    sparse("study/study.lock.json", (256 << 20) + 1);
    sparse("input.json", (256 << 20) + 1);
    case.rejects("file exceeds ");
    case.rejects_eager_sources("input.json", "file exceeds ");
    fs::write(
        case.0.join("vec.sp"),
        "vectors\n.vec \"input.json\"\n.tran 1n 5n\n",
    )
    .unwrap();
    case.rejects_source(
        &["sim", "--netlist", "vec.sp"],
        "input.json",
        "file exceeds 268435456 bytes",
    );
    // One byte over the smaller limit for hand-written inputs.
    sparse("input.json", (64 << 20) + 1);
    for args in LOADERS {
        if matches!(args[1], "--sta-paths" | "report") {
            continue;
        }
        let out = case.run(args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{args:?}: {err}");
        assert!(
            err.contains("file exceeds 67108864 bytes") || err.contains("exceeds 64 MiB"),
            "{args:?}: {err}"
        );
    }
}

/// Inputs reached only after another valid input has been read.
#[cfg(unix)]
#[test]
fn nested_inputs_reject_named_pipes_without_blocking() {
    let case = Case::new("nested");
    let put = |name: &str, text: &str| fs::write(case.0.join(name), text).unwrap();
    pipe(&case.0.join("input.json"));
    put(
        "r.spef",
        "*SPEF \"IEEE 1481\"\n*T_UNIT 1 NS\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n*L_UNIT 1 HENRY\n\
         *D_NET out 0\n*CONN\n*RES\n1 pad out 10 // W=2u L=3u layer=M1\n*END\n",
    );
    put(
        "aging.txt",
        "device=M1\nmechanism=BTI\npolarity=nmos\nA=0.2 V/s^n\nEa=0.02 eV\ngamma=1 1/V\n\
         n=0.5 1\nVmin=0 V\nVmax=2 V\nTmin=250 K\nTmax=400 K\nlifetime=1 s",
    );
    put(
        "mos.sp",
        "stress\nVdd dd 0 1\nVg g 0 1\nRload dd d 10k\nM1 d g 0 0 nm w=1u l=1u\n\
         .model nm nmos level=1 kp=100u vto=0.4 lambda=0\n.tran 1n 10n\n.assert v(d) 0.99\n.end\n",
    );
    put(
        "modules.json",
        r#"{"schema_version":3,"structure":{"connectmodules":["input.json"],"ports":{
        "a2d":[{"port":"sense","node":"out","connectmodule":"rx"}]}}}"#,
    );
    put(
        "vams.json",
        r#"{"schema_version":3,"structure":{"islands":{"a":"d.sp"},
        "vams":[{"island":"a","driver":"input.json","module":"m"}],"ports":{
        "a2d":[{"port":"sense","node":"a.out"}]}}}"#,
    );
    put(
        "plain.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"pad"},"ports":{"a2d":[{"port":"sense","node":"out"}]}}}"#,
    );
    for args in [
        &[
            "emir",
            "d.sp",
            "--parasitics",
            "r.spef",
            "--limits",
            "input.json",
            "--pad",
            "pad",
            "--json",
        ][..],
        &[
            "sim",
            "--soa",
            "--netlist",
            "mos.sp",
            "--aging",
            "aging.txt",
            "--thermal-history",
            "input.json",
        ],
        &["cosim", "--ie-report", "--connect", "modules.json"],
        &["cosim", "--connect", "vams.json", "--sv", "dut.sv"],
        &[
            "cosim",
            "--connect",
            "plain.json",
            "--netlist",
            "d.sp",
            "-f",
            "input.json",
            "--top",
            "dut",
        ],
    ] {
        let out = case.run(args);
        let text = [out.stdout, out.stderr].concat();
        let text = String::from_utf8_lossy(&text);
        assert_eq!(out.status.code(), Some(3), "{args:?}: {text}");
        assert!(
            text.contains("input.json: expected a regular file"),
            "{args:?}: {text}"
        );
    }
}

#[cfg(unix)]
#[test]
fn symlinked_regular_files_are_accepted() {
    let case = Case::new("link");
    fs::write(
        case.0.join("si.json"),
        r#"{"schema_version":1,"measurements":[{"name":"rx","metric":"eye_height","interval":[0.21,0.24],"mask":{"lower":0.2}}]}"#,
    )
    .unwrap();
    fs::write(case.0.join("ie.json"), r#"{"ie_cards":{"*":{"vsup":1}}}"#).unwrap();
    for (target, args) in [
        ("si.json", &["check", "si", "link.json"][..]),
        ("ie.json", &["cosim", "--ie-report", "link.json"]),
    ] {
        let _ = fs::remove_file(case.0.join("link.json"));
        std::os::unix::fs::symlink(target, case.0.join("link.json")).unwrap();
        let out = case.run(args);
        assert_eq!(out.status.code(), Some(0), "{args:?}: {out:?}");
    }
}
