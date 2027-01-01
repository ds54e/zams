//! Gemini Neon round 5. Exercise the public binary and its real file formats.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    env,
    fmt::Write,
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

struct Case(PathBuf);

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

impl Case {
    fn new(deck: &str) -> Self {
        let case = Self(test_dir::create("gemini-r5"));
        case.write("case.sp", deck);
        case
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .env_remove("ZAMS_OSDI_DIR")
            .env("XDG_DATA_HOME", &self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn ok(&self, args: &[&str]) -> String {
        let out = self.run(args);
        assert!(out.status.success(), "{args:?}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    }

    fn record(&self, probe: &str) {
        self.ok(&[
            "sim",
            "--netlist",
            "case.sp",
            "--probe",
            probe,
            "--wave-out",
            "trace.zwf",
        ]);
    }

    fn manifest(&self, analysis: &str, extra: &str) {
        self.write("cases.json", &format!(r#"{{"schema_version":2,"cases":[{{"name":"dut","netlist":"case.sp","analysis":"{analysis}","golden_csv":"golden.csv"{extra}}}]}}"#));
    }
}

#[test]
fn fft_checks_adaptive_timestamps_and_requested_rate_before_emitting_bins() {
    let c = Case::new(
        "Pure 125 kHz sine + fast RC edge
V1 a 0 SIN(0 1 125k)
R1 a 0 1k
V2 p 0 PULSE(0 1 1u 10n 10n 1u 10u)
R2 p q 1k
C2 q 0 100p
.tran 1u 64u
.end\n",
    );
    c.record("v(a)");
    c.ok(&[
        "sim",
        "--netlist",
        "case.sp",
        "--probe",
        "v(a)",
        "--wave-out",
        "acc.zwf",
        "--wave-grid",
        "accepted",
    ]);
    let fft = |file, rate, end: Option<&str>| {
        let mut args = vec![
            "wave",
            "fft",
            file,
            "--probe",
            "v(a)",
            "--sample-rate",
            rate,
        ];
        if let Some(end) = end {
            args.extend(["--start", "0", "--end", end]);
        }
        c.run(&args)
    };
    let slice = c.ok(&[
        "wave", "query", "acc.zwf", "--probe", "v(a)", "--format", "csv",
    ]);
    let t64 = slice.lines().nth(64).unwrap().split_once(',').unwrap().0;
    for out in [
        fft("trace.zwf", "1e9", None),
        fft("trace.zwf", "1e9", Some("63u")),
        fft("acc.zwf", "1e6", Some(t64)),
    ] {
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            err.contains("uniform") && err.contains("--sample-rate"),
            "{err}"
        );
    }
    let out = fft("trace.zwf", "1e6", Some("63u"));
    assert!(out.status.success(), "{out:?}");
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let peak = report["bins"]
        .array()
        .iter()
        .max_by(|a, b| a["amplitude"].number().total_cmp(&b["amplitude"].number()))
        .unwrap();
    assert_eq!(peak["frequency_hz"].number(), 125000.);
    assert!((peak["amplitude"].number() - 1.).abs() < 0.001);

    // At a large epoch an absolute ULP allowance alone can exceed a
    // whole sample interval, even for a factor-of-two rate mismatch.
    let mut trace = zams_cli::xwf2::Writer::new(
        fs::File::create(c.0.join("late.zwf")).unwrap(),
        &["time_s".into(), "v(a)".into()],
    )
    .unwrap();
    for i in 0..8 {
        trace.row(&[1e15 + f64::from(i), f64::from(i % 2)]).unwrap();
    }
    trace.finish().unwrap();
    assert!(fft("late.zwf", "1", None).status.success());
    assert!(!fft("late.zwf", "2", None).status.success());
}

fn ringing() -> Case {
    let mut deck = String::from("Ringing eye\nVp p 0 PWL(0 0");
    for i in 1..200 {
        let t = i * 1000;
        if i % 2 == 1 {
            write!(
                deck,
                " {}p 0 {}p 0.8 {t}p 0.2 {}p 1",
                t - 40,
                t - 20,
                t + 20
            )
            .unwrap();
        } else {
            write!(deck, " {}p 1 {}p 0", t - 10, t + 10).unwrap();
        }
    }
    deck.push_str(" 201n 1)\nRp p 0 1k\n.tran 10p 201n\n.end\n");
    let c = Case::new(&deck);
    c.record("v(p)");
    c
}

const EYE: &[&str] = &[
    "wave",
    "eye",
    "trace.zwf",
    "--probe",
    "v(p)",
    "--ui",
    "1e-9",
];
const BER: &[&str] = &["--target-ber", "1e-12"];

fn bounded(r: &json::Json) {
    assert!(r["tj_at_ber"].number() >= r["jitter_pp"].number());
    assert!(r["eye_width_at_ber"].number() <= r["eye_width"].number());
    assert!(
        (r["tj_at_ber"].number() + r["eye_width_at_ber"].number() - r["ui_hat"].number()).abs()
            < 1e-22
    );
}

#[test]
fn ringing_bounds_the_dual_dirac_opening() {
    let r = json::parse(&ringing().ok(&[EYE, BER].concat()));
    assert_eq!(r["crossings"].number(), 399.);
    assert_eq!(r["locked_transitions"].number(), 199.);
    assert_eq!(r["repeat_crossings"].number(), 200.);
    assert!((r["jitter_pp"].number() - 35e-12).abs() < 1e-20);
    assert!((r["eye_width"].number() - 965e-12).abs() < 1e-20);
    bounded(&r);
}

#[test]
fn ringing_does_not_restart_pll_acquisition() {
    let c = ringing();
    let pll = ["--cdr", "pll", "--cdr-lock-ui", "64"];
    for extra in [&[][..], BER] {
        let r = json::parse(&c.ok(&[EYE, &pll, extra].concat()));
        assert_eq!(r["lock_losses"].number(), 0.);
        assert_eq!(r["lock_segments"].number(), 1.);
        assert_eq!(r["locked_transitions"].number(), 134.);
        assert_eq!(r["rho_t"].number(), 1.);
        assert!((r["ui_hat"].number() - 1e-9).abs() < 1e-13);
        assert!((r["eye_width"].number() - 965e-12).abs() < 2e-12);
        if !extra.is_empty() {
            bounded(&r);
        }
    }
}

#[test]
fn zoom_accepts_positional_recording() {
    let c = Case::new(
        "RC\nV1 in 0 PULSE(0 1 0 1n 1n 5n 10n)\nR1 in out 1k\nC1 out 0 1p\n.tran 1n 10n\n.end\n",
    );
    c.record("v(out)");
    let args = [
        "trace.zwf",
        "--probe",
        "v(out)",
        "--start",
        "0",
        "--end",
        "10n",
    ];
    let zoom = c.ok(&[&["wave", "zoom"][..], &args].concat());
    assert!(zoom.starts_with("samples,min,max\n"));
    assert_eq!(
        zoom,
        c.ok(&[&["wave", "zoom", "--wave-in"][..], &args].concat())
    );
}

const CHECK: &[&str] = &["check", "--manifest", "cases.json", "--json"];

#[test]
fn check_native_multi_probe_ac_matches_each_complex_and_polar_pair() {
    let c = Case::new("Multi-probe AC\nV1 in 0 AC 1\nR1 in out 1k\nC1 out 0 1u\n.ac dec 5 10 10k\n.print ac v(in) v(out)\n.end\n");
    let csv = c.ok(&["ac", "--netlist", "case.sp"]);
    assert!(csv.contains("magnitude(v(in)),phase_deg(v(in)),real(v(out))"));
    c.write("golden.csv", &csv);
    c.manifest("ac", "");
    let result = c.ok(CHECK);
    assert!(
        result.contains(r#""max_error_by_unit":{"dB":0e0,"deg":0e0}"#),
        "{result}"
    );
    // Change only one representation of the second signal.
    let mut rows: Vec<_> = csv.lines().map(str::to_owned).collect();
    let original = rows[1].clone();
    for column in 5..=8 {
        let mut row: Vec<_> = original.split(',').collect();
        row[column] = "10";
        rows[1] = row.join(",");
        c.write("golden.csv", &rows.join("\n"));
        let out = c.run(CHECK);
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stdout).contains(r#""status":"FAIL""#),
            "{out:?}"
        );
    }
}

#[test]
fn check_quoted_differential_transient_probe_explicit_and_inferred() {
    let c = Case::new("Diff probe tran\nV1 in 0 PULSE(0 2 0 1n 1n 4n 10n)\nR1 in out 1k\nR2 out 0 1k\n.print tran v(in,out)\n.tran 0.5n 10n\n.end\n");
    let csv = c.ok(&["sim", "--netlist", "case.sp"]);
    assert!(csv.starts_with("time_s,\"v(in,out)\""));
    for header in [r#"time_s,"v(in,out)""#, r#" "time_s" , "v(in,out)"  "#] {
        c.write(
            "golden.csv",
            &csv.replacen(r#"time_s,"v(in,out)""#, header, 1),
        );
        for extra in ["", r#","probe":"v(in,out)""#] {
            c.manifest("tran", extra);
            let result = c.ok(CHECK);
            assert!(
                result.contains(r#""max_error_by_unit":{"V":0e0}"#),
                "{result}"
            );
        }
    }
    for malformed in [r#""v(in,out)"#, r#" "v(in,out)" junk"#] {
        c.write("golden.csv", &csv.replacen(r#""v(in,out)""#, malformed, 1));
        assert!(!c.run(CHECK).status.success());
    }
}

const WHY: &[&str] = &["why", "--netlist", "case.sp"];
const JUMP: &[&str] = &["--analysis", "jump"];

#[test]
fn why_projects_uic_without_requiring_a_dc_path() {
    let c = Case::new("UIC startup\nV1 in 0 PULSE(0 1 0 1n 1n 5n 10n)\nC1 in mid 1p\nC2 mid 0 1p\n.tran 1n 10n uic\n.end\n");
    for extra in [
        &[][..],
        JUMP,
        &["--analysis", "jump", "--live"],
        &["--live"],
        &["--analysis", "tran", "--live"],
    ] {
        let report = c.ok(&[WHY, extra].concat());
        assert!(
            !report.contains("singular") && !report.contains("i(v1)"),
            "{report}"
        );
        if extra.contains(&"--live") {
            assert!(report.contains("solve completed"));
        }
    }
    c.write("case.scs", "simulator lang=spectre\nR1 (x 0) resistor r=1k\nC1 (x 0) capacitor c=1n ic=2\ntr tran step=1n stop=10n skipdc=yes\n");
    c.ok(&[
        "why",
        "--netlist",
        "case.scs",
        "--analysis",
        "jump",
        "--live",
    ]);
    c.ok(&["why", "--netlist", "case.scs", "--live"]);
}

#[test]
fn jump_checks_startup_and_does_not_blame_recovered_source_current() {
    let c = Case::new("Floating cap with .ic\nV1 in 0 1\nC1 in mid 1p\nC2 mid 0 1p\n.ic v(in)=1\n.tran 1n 10n\n.end\n");
    let report = c.ok(&[WHY, JUMP].concat());
    assert!(
        report.contains("no DC path to ground at mid") && !report.contains("i(v1)"),
        "{report}"
    );
    let live = c.run(&[WHY, JUMP, &["--live"]].concat());
    assert!(
        !live.status.success()
            && String::from_utf8_lossy(&live.stderr).contains("no DC path to ground at mid"),
        "{live:?}"
    );
    c.write(
        "case.sp",
        "Clamped\nV1 in 0 1\nC1 in mid 1p\nC2 mid 0 1p\n.ic v(mid)=0.5\n.tran 1n 10n\n.end\n",
    );
    assert!(!c.ok(&[WHY, JUMP].concat()).contains("singular"));
    c.ok(&[WHY, JUMP, &["--live"]].concat());
}

#[test]
fn static_why_names_the_whole_floating_resistor_island() {
    let c = Case::new("Floating resistive island\nV1 in 0 1\nR1 in 0 1k\nR2 a b 1k\n.op\n.end\n");
    let report = c.ok(WHY);
    assert!(
        report.contains("no DC path to ground at a, b") && !report.contains("No structural"),
        "{report}"
    );
    let live = c.run(&[WHY, &["--live"]].concat());
    assert!(
        !live.status.success()
            && String::from_utf8_lossy(&live.stderr).contains("no DC path to ground at a, b")
    );
}

#[test]
fn static_why_distinguishes_floating_and_capacitively_referenced_transient_islands() {
    let c = Case::new("");
    for (tran, flags) in [
        (".tran 1n 10n uic", &[][..]),
        (".tran 1n 10n uic", &["--analysis", "tran"]),
        (".tran 1n 10n", &["--analysis", "tran"]),
    ] {
        c.write(
            "case.sp",
            &format!("Islands\nV1 in 0 1\nR1 a b 1k\nR2 c d 1k\nC1 c in 1p\n{tran}\n.end\n"),
        );
        let report = c.ok(&[WHY, flags].concat());
        assert!(
            report
                .lines()
                .any(|line| line.ends_with("no DC path to ground at a, b")),
            "{report}"
        );
        assert!(!c.run(&[WHY, flags, &["--live"]].concat()).status.success());
    }
}

#[test]
fn doctor_diagnoses_current_and_trims_trailing_whitespace() {
    let c = Case::new("");
    let root = c.0.join("zams/osdi");
    fs::create_dir_all(&root).unwrap();
    let current = root.join("current");
    let digest = "0123456789abcdef".repeat(4);
    let generation = root.join(&digest);
    let doctor = |reason: &str| {
        let report = c.ok(&["pdk", "doctor", "--json"]);
        // The CLI reader handles escaped paths and quoted schema names.
        let mut parser = zams_cli::cosim_config::reader::Json::new(&report, "doctor");
        let mut found = false;
        parser
            .object(|key, j| {
                match key {
                    "schema" => assert_eq!(j.string()?, "zams.result/3"),
                    "summary" => j.object(|key, j| {
                        match key {
                            "current" => j.object(|field, v| {
                                match field {
                                    "ok" => assert!(!v.boolean()?),
                                    "path" => assert_eq!(Path::new(&v.string()?), current),
                                    "error" => {
                                        assert!(v.string()?.contains(reason), "{report}");
                                        found = true;
                                    }
                                    _ => panic!("{report}"),
                                }
                                Ok(())
                            })?,
                            "tools" | "pdks" => j.object(|_, _| panic!("{report}"))?,
                            _ => {
                                j.string()?;
                            }
                        }
                        Ok(())
                    })?,
                    _ => j.skip_value(32)?,
                }
                Ok(())
            })
            .unwrap();
        assert!(found && parser.rest().is_empty());
        assert!(c.ok(&["pdk", "doctor"]).contains(reason));
    };
    fs::write(&current, "invalid\n").unwrap();
    doctor("64 hexadecimal");
    fs::write(&current, &digest).unwrap();
    doctor("generation");
    fs::create_dir(&generation).unwrap();
    fs::write(&current, format!("{digest} \r\n")).unwrap();
    assert_eq!(
        zams_cli::pdk_install::current_bundle_dir(&root).unwrap(),
        generation
    );
    doctor("manifest.json");
    fs::write(
        generation.join("manifest.json"),
        r#"{"schema":"zams.osdi-bundle/99"}"#,
    )
    .unwrap();
    doctor("unsupported OSDI schema");
    #[cfg(unix)]
    {
        fs::remove_file(&current).unwrap();
        std::os::unix::fs::symlink("missing", &current).unwrap();
        doctor("symlink");
    }
}

// Companions are separate Cargo workspaces. Prefer the runner just built
// from this checkout over any older release installed on PATH.
fn companion(name: &str, setting: &str) -> Option<PathBuf> {
    let local = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tools")
        .join(format!("zams-cosim-{}", name.trim_end_matches("-cosim")));
    let sibling = Path::new(env!("CARGO_BIN_EXE_zams")).parent().unwrap();
    let path = env::var_os(setting).map(PathBuf::from).or_else(|| {
        [
            local.join("target/debug"),
            local.join("target/release"),
            sibling.to_owned(),
        ]
        .into_iter()
        .chain(env::split_paths(&env::var_os("PATH").unwrap_or_default()))
        .flat_map(|dir| {
            [format!("zams-{name}"), name.to_owned()]
                .map(|file| zams_cli::env_compat::executable_path(dir.join(file)))
        })
        .find(|path| path.is_file())
    });
    if path.is_none() {
        eprintln!("Skipping {name} integration because the companion is unavailable");
    }
    path.map(|p| zams_api::clean_canonicalize(&p).unwrap())
}

#[test]
fn four_state_clock_edges_match_icarus_on_celox_and_veryl() {
    let clock = "4-state clock edge
Vdd vdd 0 1.2
Vrst rst_n 0 PULSE(0 1.2 4p 0.2p 0.2p 200p 300p)
Vclk clk 0 PWL(0 0 9.8p 0 10.2p 0.6 19.8p 0.6 20.2p 1.2 30p 1.2)
R0 q0 0 1k
R1 q1 0 1k
.tran 0.5p 30p
.end\n";
    let c = Case::new(clock);
    c.write(
        "e4s.sv",
        "module e4s(input logic clk, input logic rst_n, output logic [1:0] q);
  always_ff @(posedge clk or negedge rst_n)
    if (!rst_n) q <= 2'd0; else q <= q + 2'd1;
endmodule\n",
    );
    c.write(
        "e4s.veryl",
        "module e4s (clk: input clock, rst_n: input reset, q: output logic<2>) {
  always_ff (clk, rst_n) { if_reset { q = 2'd0; } else { q = q + 2'd1; } }
}\n",
    );
    c.write("pins.json",r#"{"schema_version":3,"structure":{"sample_ps":1,"settings":{"vdd":"vdd"},"ports":{"a2d":[{"port":"clk","node":"clk","x_policy":"x"},{"port":"rst_n","node":"rst_n","x_policy":"x"}],"d2a":[{"port":"q","nodes":["q0","q1"]}]}},"observe":{"probes":["clk","q0","q1"]}}"#);
    let reset = "4-state asynchronous reset
Vdd vdd 0 1.2
Vrst rst_n 0 PWL(0 0 3.8p 0 4.2p 1.2 14.8p 1.2 15.2p 0.6 24.8p 0.6 25.2p 0 30p 0)
Vclk clk 0 PULSE(0 1.2 10p 0.2p 0.2p 3p 10p)
R0 q0 0 1k
R1 q1 0 1k
.tran 0.5p 30p
.end\n";
    for deck in [clock, reset] {
        c.write("case.sp", deck);
        compare_four_state_runners(&c, None);
    }
}

#[test]
fn unknown_reset_does_not_clock_an_unrelated_register() {
    let c = reset_case(false);
    c.write(
        "e4s.sv",
        "module e4s(input logic clk, rst_n, output logic q, p);
  always_ff @(posedge clk or negedge rst_n)
    if (!rst_n) q <= 0; else q <= !q;
  always_ff @(posedge clk) p <= q;
endmodule\n",
    );
    c.write(
        "e4s.veryl",
        "module e4s (clk: input clock, rst_n: input reset, q: output logic, p: output logic) {
  always_ff (clk, rst_n) { if_reset { q = 0; } else { q = !q; } }
  always_ff (clk) { p = q; }
}\n",
    );
    compare_four_state_runners(&c, Some("unsupported X/Z edge on asynchronous reset rst_n: clock clk also drives registers without this reset"));

    // The topology is safe for ordinary two-state reset edges.
    let pins = fs::read_to_string(c.0.join("pins.json")).unwrap();
    c.write(
        "pins.json",
        &pins.replace(r#""x_policy":"x""#, r#""x_policy":"snap""#),
    );
    compare_four_state_runners(&c, None);
}

#[test]
fn unknown_reset_wakes_both_clock_domains() {
    let c = reset_case(true);
    c.write(
        "e4s.sv",
        "module e4s(input logic clk, clk2, rst_n, output logic q, p);
  always_ff @(posedge clk or negedge rst_n)
    if (!rst_n) q <= 0; else q <= !q;
  always_ff @(posedge clk2 or negedge rst_n)
    if (!rst_n) p <= 0; else p <= !p;
endmodule\n",
    );
    c.write("e4s.veryl", "module e4s (clk: input 'd clock, clk2: input 'd clock, rst_n: input 'd reset, q: output 'd logic, p: output 'd logic) {
  always_ff (clk, rst_n) { if_reset { q = 0; } else { q = !q; } }
  always_ff (clk2, rst_n) { if_reset { p = 0; } else { p = !p; } }
}\n");
    compare_four_state_runners(&c, None);
}

fn reset_case(second_clock: bool) -> Case {
    // q is high and p is low when rst_n falls into X between clock edges.
    // Only a block sensitive to rst_n may toggle at that instant.
    let c = Case::new(
        "4-state reset domains
Vdd vdd 0 1.2
Vrst rst_n 0 PWL(0 0 3.8p 0 4.2p 1.2 14.8p 1.2 15.2p 0.6 24.8p 0.6 25.2p 0 30p 0)
Vclk clk 0 PULSE(0 1.2 10p 0.2p 0.2p 3p 10p)
Vclk2 clk2 0 0
Rq q 0 1k
Rp p 0 1k
.tran 0.5p 30p
.end\n",
    );
    let clk2 = if second_clock {
        r#"{"port":"clk2","node":"clk2"},"#
    } else {
        ""
    };
    c.write("pins.json", &format!(r#"{{"schema_version":3,"structure":{{"sample_ps":1,"settings":{{"vdd":"vdd"}},"ports":{{"a2d":[{{"port":"clk","node":"clk"}},{clk2}{{"port":"rst_n","node":"rst_n","x_policy":"x"}}],"d2a":[{{"port":"q","node":"q"}},{{"port":"p","node":"p"}}]}}}},"observe":{{"probes":["clk","q","p"]}}}}"#));
    c
}

fn compare_four_state_runners(c: &Case, veryl_error: Option<&str>) {
    let run = |lang: &str, backend: &str, options: &[&str]| {
        c.run(
            &[
                &[
                    "cosim",
                    "--netlist",
                    "case.sp",
                    &format!("--{lang}"),
                    &format!("e4s.{lang}"),
                    "--top",
                    "e4s",
                    "--connect",
                    "pins.json",
                    "--no-wave",
                    "--digital-backend",
                    backend,
                ][..],
                options,
            ]
            .concat(),
        )
    };
    let hashes = |out: Output| {
        assert!(out.status.success(), "{out:?}");
        let output = String::from_utf8(out.stdout).unwrap();
        let rows: Vec<_> = output
            .lines()
            .filter(|line| line.contains("_hash="))
            .map(str::to_owned)
            .collect();
        assert_eq!(rows.len(), 2, "{output}");
        rows
    };
    if Command::new("iverilog").arg("-V").output().is_err() {
        return;
    }
    let reference = hashes(run("sv", "icarus", &[]));
    for (backend, setting) in [
        ("celox", "ZAMS_CELOX_RUNNER"),
        ("veryl", "ZAMS_VERYL_RUNNER"),
    ] {
        let Some(bin) = companion(&format!("{backend}-cosim"), setting) else {
            continue;
        };
        for lang in ["veryl", "sv"] {
            if backend == "veryl" && lang == "sv" {
                continue;
            }
            for engine in ["interp", "jit"] {
                if engine == "jit"
                    && !cfg!(all(
                        target_arch = "x86_64",
                        any(target_os = "linux", target_os = "windows")
                    ))
                {
                    continue;
                }
                let actual = run(
                    lang,
                    backend,
                    &[
                        "--digital-bin",
                        bin.to_str().unwrap(),
                        "--digital-engine",
                        engine,
                    ],
                );
                if let Some(reason) = veryl_error.filter(|_| backend == "veryl") {
                    assert!(
                        !actual.status.success()
                            && String::from_utf8_lossy(&actual.stderr).contains(reason),
                        "{actual:?}"
                    );
                } else {
                    assert_eq!(hashes(actual), reference, "{backend} {lang} {engine}");
                }
            }
        }
    }
}

#[test]
fn xezim_stdout_is_metrics_only_in_both_modes_and_transports() {
    let Some(bin) = companion("xezim", "XEZIM_BIN") else {
        return;
    };
    let c = Case::new("Simple cosim\nVdd vdd 0 1.2\nVa a 0 1.2\nRy y 0 1k\n.tran 1p 5p\n.end\n");
    c.write(
        "d.sv",
        "module d(input logic a, output logic y); assign y = a; endmodule\n",
    );
    c.write("pins.json",r#"{"schema_version":3,"structure":{"sample_ps":1,"settings":{"vdd":"vdd"},"ports":{"a2d":[{"port":"a","node":"a"}],"d2a":[{"port":"y","node":"y"}]}},"observe":{"probes":["a","y"]}}"#);
    for sync in ["sv", "vpi"] {
        if sync == "vpi" && !cfg!(unix) {
            continue;
        }
        for mode in ["event", "sampled"] {
            let out = c.ok(&[
                "cosim",
                "case.sp",
                "d.sv",
                "--top",
                "d",
                "--connect",
                "pins.json",
                "--digital-backend",
                "xezim",
                "--digital-bin",
                bin.to_str().unwrap(),
                "--no-wave",
                "--sync",
                sync,
                "--mode",
                mode,
            ]);
            assert!(out.contains("committed_trajectory_hash="), "{out}");
            for line in out.lines() {
                let (key, value) = line
                    .split_once('=')
                    .unwrap_or_else(|| panic!("{line:?} in {out}"));
                assert!(
                    !key.is_empty()
                        && !value.is_empty()
                        && key.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'),
                    "{line}"
                );
            }
        }
    }
}
