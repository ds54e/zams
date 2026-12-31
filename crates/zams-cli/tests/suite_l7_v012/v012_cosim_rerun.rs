use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

#[path = "../support/test_dir.rs"]
mod test_dir;

struct Bench(PathBuf);

const INPUTS: &[&str] = &["deck.sp", "dut.sv", "--top", "sar", "--connect", "map.json"];
const TRACES: &[&str] = &["--vcd", "out.vcd", "--fst", "out.fst"];
const FILES: [&str; 4] = ["cosim.zwf", "cosim.events", "out.vcd", "out.fst"];

impl Bench {
    fn new() -> Self {
        let b = Self(test_dir::create("cosim rerun"));
        b.put(
            "deck.sp",
            include_str!("../cosim/sar.cir").replace(".end", ".meas tran peak max v(cmp)\n.end"),
        );
        b.put("dut.sv", include_str!("../cosim/sar.sv"));
        b.put("map.json", include_str!("../cosim/map.json"));
        b
    }

    fn put(&self, name: &str, data: impl AsRef<[u8]>) {
        fs::write(self.0.join(name), data).unwrap();
    }

    fn read(&self, name: &str) -> Vec<u8> {
        fs::read(self.0.join(name)).unwrap()
    }

    fn command(&self, args: &[&str]) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        for key in [
            "ZAMS_DIGITAL_BIN",
            "ZAMS_SV_BIN",
            "XEZIM_SV_BIN",
            "SV_BIN",
            "ZAMS_SV_BACKEND",
            "XEZIM_SV_BACKEND",
        ] {
            cmd.env_remove(key);
        }
        cmd.current_dir(&self.0).arg("cosim").args(args);
        cmd
    }

    fn run(&self, args: &[&str]) -> Output {
        self.command(args).output().unwrap()
    }

    fn success(&self, args: &[&str]) -> String {
        let out = self.run(args);
        assert!(out.status.success(), "{args:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }

    fn reject(&self, args: &[&str], reason: &str) {
        let out = self.run(args);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(reason),
            "{args:?} {out:?}"
        );
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn identical_rerun_replaces_each_file_atomically() {
    let b = Bench::new();
    let args = [INPUTS, TRACES].concat();
    let stdout = b.success(&args);
    for name in FILES {
        fs::hard_link(b.0.join(name), b.0.join(format!("old-{name}"))).unwrap();
    }
    assert_eq!(b.success(&args), stdout);
    for name in FILES {
        let old = format!("old-{name}");
        let expected = b.read(&old);
        assert!(!expected.is_empty());
        b.put(&old, b"old inode");
        assert_eq!(b.read(name), expected, "{name} was modified in place");
    }
    let before = FILES.map(|name| b.read(name));
    b.reject(&[&args[..], &["--no-clobber"]].concat(), "conflicting");
    b.reject(&[&args[..], &["--min-pulse-ps", "100"]].concat(), "pulse");
    assert_eq!(FILES.map(|name| b.read(name)), before);
    b.put(
        "dut.sv",
        include_str!("../cosim/sar.sv").replace("#10;", "#10 $fatal(1);"),
    );
    assert!(!b.run(&args).status.success());
    assert_eq!(FILES.map(|name| b.read(name)), before);
}

#[test]
fn no_clobber_protects_results_and_sweep_tables_before_recording() {
    let b = Bench::new();
    for (mode, file) in [
        ("--no-wave", "report.json"),
        ("--sweep", "table.csv"),
        ("--sweep", "table.json"),
    ] {
        let args = [INPUTS, &[mode, "--no-clobber", "-o", file]].concat();
        b.put(file, "GOLDEN");
        let out = b.run(&args);
        assert_eq!(out.status.code(), Some(6), "{out:?}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("--no-clobber") && err.contains(file), "{err}");
        assert_eq!(b.read(file), b"GOLDEN");
        let fresh = |threads: &str| {
            fs::remove_file(b.0.join(file)).unwrap();
            let out = b
                .command(&args)
                .args(["--threads", threads])
                .env("RAYON_NUM_THREADS", threads)
                .output()
                .unwrap();
            assert!(out.status.success(), "{out:?}");
            let result = String::from_utf8(b.read(file)).unwrap();
            assert!(result.contains("committed_trajectory_hash"));
            result.replacen(r#""threads":4}"#, r#""threads":1}"#, 1)
        };
        assert_eq!(fresh("1"), fresh("4"));
    }
    b.put("report.json", "GOLDEN");
    b.reject(
        &[INPUTS, &["--out", "report.json", "--no-clobber"]].concat(),
        "--no-clobber",
    );
    assert_eq!(b.read("report.json"), b"GOLDEN");
    assert!(!b.0.join("cosim.zwf").exists());
    assert!(!b.0.join("cosim.events").exists());
    // Even usage errors can trigger publication of a JSON error report.
    b.reject(
        &["--json", "--json", "--no-clobber", "-o", "report.json"],
        "--no-clobber",
    );
    assert_eq!(b.read("report.json"), b"GOLDEN");
}

#[test]
fn no_wave_preserves_measurements_probes_peer_stdout_and_hashes() {
    let b = Bench::new();
    let args = [INPUTS, &["--probe", "v(cmp),d(ready)"]].concat();
    let quiet = b.success(&[&args[..], &["--no-wave"]].concat());
    for label in [
        "SAR code 101",
        "peak = ",
        "v(cmp) = ",
        "d(ready) = ",
        "committed_trajectory_hash=",
        "event_log_hash=",
    ] {
        assert!(quiet.contains(label), "{quiet}");
    }
    assert_eq!(fs::read_dir(&b.0).unwrap().count(), 3);
    assert_eq!(b.success(&args), quiet);
    for flag in [
        "--wave-out",
        "--wave-out",
        "--event-log",
        "--wave-grid",
        "--vcd",
        "--vcd-out",
        "--fst",
        "--fst-out",
        "--min-pulse-ps",
    ] {
        b.reject(&["--no-wave", flag, "value"], "--no-wave");
    }
    b.reject(
        &["--no-wave", "--save-at", "1ps", "--save-state", "state"],
        "--no-wave",
    );
}

#[test]
fn positional_and_explicit_inputs_share_semantics() {
    let b = Bench::new();
    let expected = b.success(&[
        "--netlist",
        "deck.sp",
        "--sv",
        "dut.sv",
        "--top",
        "sar",
        "--connect",
        "map.json",
    ]);
    let original = FILES[..2]
        .iter()
        .map(|name| b.read(name))
        .collect::<Vec<_>>();
    b.put("project.f", "dut.sv\n");
    for args in [
        INPUTS,
        &[
            "--sv",
            "dut.sv",
            "--top",
            "sar",
            "deck.sp",
            "--connect",
            "map.json",
        ],
        &[
            "project.f",
            "--top",
            "sar",
            "--connect",
            "map.json",
            "deck.sp",
        ],
    ] {
        assert_eq!(b.success(args), expected);
        assert_eq!(b.read("cosim.zwf"), original[0]);
        assert_eq!(b.read("cosim.events"), original[1]);
    }
    for (first, second, role) in [
        ("a.scs", "b.spice", "--netlist"),
        ("a.cir", "b.sp", "--netlist"),
        ("a.sv", "b.v", "--sv"),
        ("a.veryl", "src/Veryl.toml", "--veryl"),
        ("a.f", "b.f", "-f"),
    ] {
        b.reject(&[first, second], &format!("duplicate input for {role}"));
        b.reject(&[role, first, second], role);
        b.reject(&[first, role, second], role);
    }
    b.reject(&["unknown.txt"], "extension");
    let report = ["--ie-report", "--format", "json"];
    assert_eq!(
        b.success(&[INPUTS, &report].concat()),
        b.success(
            &[
                &report[..],
                &["--netlist", "deck.sp", "--sv", "dut.sv"],
                &INPUTS[2..],
            ]
            .concat()
        )
    );
}

#[test]
fn measurement_only_reruns_distinguish_event_logs_from_empty_files() {
    let b = Bench::new();
    b.put("dut.sv", "module sar; endmodule");
    b.put(
        "deck.sp",
        "power\nVs rail 0 2\nRload rail 0 1k\n.tran 1p 8p\n.end\n",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"power_rails":[{"name":"load","node":"rail","branch":"Vs"}]}}"#,
    );
    let no_wave = [INPUTS, &["--no-wave"]].concat();
    let report = b.success(&no_wave);
    assert!(report.contains("rail_load_avg_power_w = "));
    b.put("cosim.events", b"");
    b.reject(INPUTS, "conflicting");
    assert_eq!(b.success(&no_wave), report);
    assert_eq!(
        b.success(&[INPUTS, &["--event-log", "power.events"]].concat()),
        report
    );
    assert!(b.read("cosim.events").is_empty());
    assert!(b.read("power.events").is_empty());
}

#[test]
fn malformed_recording_headers_fail_closed() {
    let b = Bench::new();
    for (flag, bytes) in [
        ("--wave-out", &b"XEZIMWF1"[..]),
        ("--wave-out", b"XEZIMWF2"),
        ("--wave-out", b"XWF2"),
        ("--wave-out", b"ZAMSWF2"),
        ("--event-log", b"oops\ta2d\tcmp\t0\n"),
        ("--event-log", b"0.0000000000000000\tdebug\tcmp\t0\n"),
        ("--vcd", b"$readmemh(\"rom.hex\", mem);"),
        ("--fst", &[0; 16]),
    ] {
        b.put("target", bytes);
        b.reject(&[INPUTS, &[flag, "target"]].concat(), "conflicting");
        assert_eq!(b.read("target"), bytes);
    }
    assert!(!b.0.join("cosim.zwf").exists());
    assert!(!b.0.join("cosim.events").exists());
}

#[test]
fn protects_non_recordings_inputs_and_checkpoint_images() {
    let b = Bench::new();
    b.success(&[INPUTS, &["--save-at", "19ps", "--save-state", "image"]].concat());
    let wave = b.read("cosim.zwf");
    assert!(wave.starts_with(b"ZAMSWF2\0"));
    let events = b.read("cosim.events");
    b.put("rom.hex", &wave);
    b.put("inner.svh", b"$timescale 1fs $end\n");
    b.put("logic.inc", &events);
    b.put("unrelated.zwf", "ordinary data");
    b.put("wrong-format", &wave);
    fs::create_dir(b.0.join("dir")).unwrap();
    for (flag, name) in [
        ("--wave-out", "rom.hex"),
        ("--vcd-out", "inner.svh"),
        ("--event-log", "logic.inc"),
        ("--wave-out", "unrelated.zwf"),
        ("--fst-out", "wrong-format"),
        ("--wave-out", "image"),
        ("--wave-out", "deck.sp"),
        ("--event-log", "dut.sv"),
    ] {
        let bytes = b.read(name);
        b.reject(&[INPUTS, &[flag, name]].concat(), "conflicting");
        assert_eq!(b.read(name), bytes);
    }
    b.reject(&[INPUTS, &["--wave-out", "dir"]].concat(), "conflicting");
    b.reject(
        &[INPUTS, &["--save-at", "19ps", "--save-state", "image"]].concat(),
        "conflicting",
    );
    b.reject(
        &[INPUTS, &["--wave-out", "trace", "--fst", "./trace"]].concat(),
        "conflicting",
    );
    b.reject(
        &[
            INPUTS,
            &[
                "--save-at",
                "1ps",
                "--save-state",
                "trace",
                "--vcd",
                "trace",
            ],
        ]
        .concat(),
        "conflicting",
    );
    let restored = b.success(&[INPUTS, &["--restart", "image", "--no-wave"]].concat());
    assert!(restored.contains("event_log_hash="));
    assert_eq!(b.read("cosim.zwf"), wave);
    assert_eq!(b.read("cosim.events"), events);
}

#[test]
fn active_inputs_are_protected_even_with_recording_signatures() {
    let b = Bench::new();
    let deck = format!(
        "ZAMSWF2\0 title\n{}",
        include_str!("../cosim/sar.cir").split_once('\n').unwrap().1
    );
    b.put("deck.sp", &deck);
    b.reject(
        &[INPUTS, &["--wave-out", "deck.sp"]].concat(),
        "conflicting",
    );
    #[cfg(unix)]
    {
        fs::hard_link(b.0.join("deck.sp"), b.0.join("deck-alias")).unwrap();
        b.reject(
            &[INPUTS, &["--wave-out", "deck-alias"]].concat(),
            "conflicting",
        );
    }
    assert_eq!(b.read("deck.sp"), deck.as_bytes());
    b.put("dut.sv", "`include \"outer.svh\"");
    b.put("outer.svh", "`include \"source.data\"");
    b.put("source.data", "$timescale 1fs $end\n");
    b.reject(&[INPUTS, &["--vcd", "source.data"]].concat(), "conflicting");
    b.put(
        "outer.svh",
        "module sar; initial $readmemh(\"memory.data\", mem); endmodule",
    );
    b.put("memory.data", "0.0000000000000000\td2a\tq\t1\n");
    b.reject(
        &[INPUTS, &["--event-log", "memory.data"]].concat(),
        "conflicting",
    );
    assert!(!b.0.join("cosim.zwf").exists());
}

#[test]
fn sub_ps_headers_and_mixed_output_policies() {
    let b = Bench::new();
    b.put(
        "dut.sv",
        include_str!("../cosim/sar.sv").replace("1ps/1ps", "1ps/1fs"),
    );
    let args = [INPUTS, &["--tick", "100fs", "--vcd", "out.vcd"]].concat();
    b.success(&args);
    assert!(b.read("cosim.events").starts_with(b"#tick_fs=100\n"));
    b.success(&args);
    b.reject(
        &[
            INPUTS,
            &[
                "--wave-out",
                "new",
                "--event-log",
                "other",
                "--vcd",
                "out.vcd",
                "--no-clobber",
            ],
        ]
        .concat(),
        "--no-clobber",
    );
    assert!(!b.0.join("new").exists());
    b.success(
        &[
            INPUTS,
            &["--wave-out", "new", "--event-log", "other", "--no-clobber"],
        ]
        .concat(),
    );
}

#[cfg(unix)]
#[test]
fn no_clobber_rejects_dangling_result_links_before_recording() {
    let b = Bench::new();
    for file in ["report.json", "table.csv"] {
        let link = b.0.join(file);
        std::os::unix::fs::symlink("missing", &link).unwrap();
        let out = b.run(&[INPUTS, &["--sweep", "--no-clobber", "-o", file]].concat());
        assert_eq!(out.status.code(), Some(6), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(file),
            "{out:?}"
        );
        assert_eq!(fs::read_link(link).unwrap(), PathBuf::from("missing"));
        assert!(!b.0.join("missing").exists());
        assert!(!b.0.join("cosim.zwf").exists());
        assert!(!b.0.join("cosim.events").exists());
    }
}

#[cfg(unix)]
#[test]
fn rejects_symlinks_including_dangling_links() {
    let b = Bench::new();
    b.success(INPUTS);
    for name in ["cosim.zwf", "missing"] {
        let link = format!("{name}-link");
        std::os::unix::fs::symlink(name, b.0.join(&link)).unwrap();
        b.reject(&[INPUTS, &["--wave-out", &link]].concat(), "conflicting");
        assert!(b.0.join(link).is_symlink());
    }
}

#[test]
fn overview_and_map_reference_are_separate() {
    let b = Bench::new();
    let usage = b.success(&["--help"]);
    let schema = b.success(&["--help", "map"]);
    for flag in ["--no-wave", "--no-clobber", "--help map"] {
        assert!(usage.contains(flag));
    }
    for field in [
        "schema_version",
        "acmi",
        "d2a_real",
        "io_udn",
        "adc_spectrum",
        "setup_hold",
    ] {
        assert!(!usage.contains(field));
        assert!(schema.contains(field));
    }
    b.reject(&["--help", "other"], "--help");
}
