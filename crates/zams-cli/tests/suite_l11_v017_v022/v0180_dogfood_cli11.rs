//! Stage B CLI regressions from the v0.17.0 dogfood decks.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

struct Bench(PathBuf);

impl Bench {
    fn new() -> Self {
        Self(test_dir::create("zams cli11"))
    }
    fn write(&self, name: &str, data: &str) {
        fs::write(self.0.join(name), data).unwrap();
    }
    fn read(&self, name: &str) -> String {
        fs::read_to_string(self.0.join(name)).unwrap()
    }
    fn command(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0).env_remove("ZAMS_NGSPICE_COMPAT");
        cmd
    }
    fn run(&self, args: &[&str], code: i32) -> (String, String) {
        let out = self.command().args(args).output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{args:?}: {out:?}");
        (
            String::from_utf8(out.stdout).unwrap(),
            String::from_utf8(out.stderr).unwrap(),
        )
    }
    fn json(&self, args: &[&str], code: i32) -> json::Json {
        json::parse(&self.run(args, code).0)
    }
    fn compat_and_run(&self, deck: &str) -> json::Json {
        self.write("case.sp", deck);
        let report = self.json(&["compat", "case.sp", "--json"], 0);
        assert_eq!(report["summary"]["unsupported_count"].number(), 0.);
        assert_eq!(report["summary"]["silent_ignores"].number(), 0.);
        assert!(report["runs"].array().is_empty());

        // Compare every round-trip number in the full reports, including
        // samples beyond the stdout preview. Only thread provenance differs.
        let [one, four] = ["1", "4"].map(|workers| {
            let out = self
                .command()
                .env("RAYON_NUM_THREADS", workers)
                .args(["case.sp", "--threads", workers, "-o", "full.json"])
                .output()
                .unwrap();
            assert!(out.status.success(), "{deck}\n{out:?}");
            self.read("full.json")
                .replacen(&format!("\"threads\":{workers}"), "\"threads\":1", 1)
        });
        assert_eq!(one, four, "{deck}");
        json::parse(&one)
    }
    fn record(&self, deck: &str, probes: &str, grid: &str, file: &str) -> json::Json {
        self.run(
            &[
                "sim",
                "--netlist",
                deck,
                "--probe",
                probes,
                "--wave-grid",
                grid,
                "--wave-out",
                file,
            ],
            0,
        );
        self.json(&["wave", "summary", file], 0)
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn issue_780_rms_matches_measurement_on_both_grids() {
    let b = Bench::new();
    b.write(
        "pulse_rms.sp",
        r#"* 1% duty-cycle 1V pulse (10us high out of 1ms => exact time-weighted RMS = 0.1 V)
V1 in 0 PULSE(0 1 10u 1n 1n 10u 1m)
R1 in out 1k
C1 out 0 1p
.tran 10u 1m
.end
"#,
    );
    for grid in ["accepted", "print"] {
        let report = b.record("pulse_rms.sp", "v(in),v(out)", grid, "pulse.zwf");
        let signals = report["signals"].array();
        assert_eq!(signals.len(), 2);
        for signal in signals {
            let name = signal["name"].string();
            let measurement = b.json(
                &[
                    "wave",
                    "meas",
                    "pulse.zwf",
                    "--meas",
                    &format!(".meas tran true_rms RMS {name} FROM=0 TO=1m"),
                ],
                0,
            );
            let rms = signal["rms"].number();
            // The print grid records one high sample with two linear ramps.
            let expected = if grid == "print" {
                (2. / 300_f64).sqrt()
            } else {
                0.1
            };
            assert!((rms - expected).abs() < 1e-5, "{grid} {signal:?}");
            // Summary rounds to six significant digits.
            assert!((rms - measurement["measurements"]["true_rms"].number()).abs() < 5e-7);
        }
    }
    // A unit plateau followed by a three-second linear ramp to zero.
    // The entire ramp straddles a recording block boundary.
    let mut writer = zams_cli::xwf2::Writer::new(
        fs::File::create(b.0.join("ramp.zwf")).unwrap(),
        &["time_s".into(), "v(out)".into()],
    )
    .unwrap();
    for i in 0..8192 {
        writer.row(&[f64::from(i) / 8191., 1.]).unwrap();
    }
    writer.row(&[4., 0.]).unwrap();
    writer.finish().unwrap();
    let ramp = b.json(&["wave", "summary", "ramp.zwf"], 0);
    let signal = &ramp["signals"].array()[0];
    assert!((signal["rms"].number() - 0.5_f64.sqrt()).abs() < 5e-7);
    assert_eq!(signal["transitions"].number(), 1.);
}

#[test]
fn issue_782_statistical_eye_tracks_delayed_edges() {
    let b = Bench::new();
    b.write(
        "eye.sp",
        r#"* 10 Gb/s 1010 NRZ, 0.8 V, 20 ps edges, launched after a pure delay td
.param td=0
V1 out 0 PULSE(0 0.8 {td} 20p 20p 80p 200p)
R1 out 0 50
.tran 1p 20n
.end
"#,
    );
    for (td, edge) in [("0", 10e-12), ("40p", 50e-12), ("90p", 0.)] {
        b.run(
            &[
                "sim",
                "eye.sp",
                "--set",
                &format!("td={td}"),
                "--probe",
                "v(out)",
                "--wave-out",
                "e.zwf",
            ],
            0,
        );
        let mut args = vec!["wave", "eye", "e.zwf", "--probe", "v(out)", "--ui", "100p"];
        let fixed = b.json(&args, 0);
        args.extend(["--mode", "statistical"]);
        let stats = b.json(&args, 0);
        let phase = stats["phase"].number();
        let ui = 100e-12;
        assert!((0.0..ui).contains(&phase));
        assert!(((phase - edge + ui / 2.).rem_euclid(ui) - ui / 2.).abs() < 1e-15);
        for eye in [&fixed, &stats["eyes"].array()[0]] {
            assert!(
                (eye["eye_height"].number() - 0.8).abs() < 1e-6,
                "{td}: {eye:?}"
            );
            assert!(
                (eye["eye_width"].number() - ui).abs() <= ui / 128. + 1e-20,
                "{td}: {eye:?}"
            );
        }
    }
}

#[test]
fn issue_785_count_edges_on_both_grids() {
    let b = Bench::new();
    b.write(
        "bug2_transitions.sp",
        r#"* 1-period 1kHz sine (2 zero crossings) + 1 monotonic pulse (2 edges)
Vsine s 0 SIN(0 1 1k)
Rs s 0 1k
Vpulse p 0 PULSE(0 1 10u 1n 1n 10u 1m)
Rp p out 1k
Cp out 0 1p
.tran 10u 1m
.end
"#,
    );
    for grid in ["accepted", "print"] {
        let r = b.record("bug2_transitions.sp", "v(s),v(p),v(out)", grid, "bug2.zwf");
        assert_eq!(r["signals"].array().len(), 3);
        for s in r["signals"].array() {
            assert_eq!(s["transitions"].number(), 2., "{grid}: {s:?}");
        }
    }
}

#[test]
fn issue_790_spectre_dc_sweep_stays_local() {
    let b = Bench::new();
    b.write(
        "spectre_dc_leak.scs",
        r#"simulator lang=spectre
parameters rval=1k
V1 (in 0) vsource dc=1 mag=1 type=sine sinedc=1 ampl=0.1 freq=1M
R1 (in out) resistor r=rval
R2 (out 0) resistor r=1k
dc1 dc param=rval start=1k stop=3k step=1k
ac1 ac start=1k stop=10k dec=1
hb1 hb fund=1M harms=3
"#,
    );
    let file = "spectre_dc_leak.scs";
    let (dc, _) = b.run(&["dc", "--netlist", file, "--probe", "v(out)"], 0);
    assert!(dc.starts_with("rval,v(out)\n1000,0.5\n") && dc.contains("3000,0.25"));
    for invalid in [false, true] {
        if invalid {
            b.write(file, &b.read(file).replace("param=rval", "param=dc"));
            b.run(&["dc", "--netlist", file], 3);
        }
        for (args, lines) in [
            (&["ac", "--netlist", file, "--probe", "v(out)"][..], 3),
            (
                &[
                    "hb",
                    "--netlist",
                    file,
                    "--probe",
                    "v(out)",
                    "--report",
                    "summary",
                ],
                2,
            ),
            (&["op", "--netlist", file], 2),
        ] {
            let (csv, err) = b.run(args, 0);
            assert!(
                !csv.contains("rval") && !err.contains("sweep "),
                "{csv} {err}"
            );
            assert_eq!(csv.lines().count(), lines, "{csv}");
            assert!(csv.contains("0.5"), "{csv}");
        }
    }
    // Only the explicit sweep should bind, even beside an invalid inline scan.
    b.write(
        file,
        &format!(
            "{}save out\nsw sweep param=rval values=[1k 3k] {{\n bias dc\n}}\n",
            b.read(file)
        ),
    );
    let (op, _) = b.run(&["op", file], 0);
    assert_eq!(op, "rval,v(out)\n1000,0.5\n3000,0.25\n");
}

#[test]
fn issue_791_each_failed_check_explains_its_result() {
    let b = Bench::new();
    b.write(
        "rc.sp",
        r#"* rc
V1 in 0 PULSE(0 1 0 1n 1n 5n 10n)
R1 in out 1k
C1 out 0 1p
.tran 0.1n 10n
.meas tran vm MAX v(out)
.end
"#,
    );
    b.write(
        "bad.sp",
        r#"* undefined parameter
R1 in 0 foo
.tran 1n 10n
.end
"#,
    );
    b.write(
        "m.json",
        r#"{"schema_version":2,"cases":[
 {"name":"limit","netlist":"rc.sp","meas":[{"name":"vm","min":2}]},
 {"name":"broken","netlist":"bad.sp"},
 {"name":"nogold","netlist":"rc.sp","golden_csv":"nope.csv"},
 {"name":"nomeas","netlist":"rc.sp","meas":[{"name":"typo","min":0}]}
]}
"#,
    );
    let result = b.json(&["check", "--manifest", "m.json", "--json"], 3);
    let cases = result["summary"]["cases"].array();
    assert_eq!(cases.len(), 4);
    for (case, (status, reason)) in cases.iter().zip([
        ("FAIL", ".meas vm = "),
        ("INCONCLUSIVE", "undefined parameter foo"),
        ("INCONCLUSIVE", "nope.csv"),
        ("INCONCLUSIVE", "missing .meas result typo"),
    ]) {
        assert_eq!(case["status"].string(), status);
        assert!(
            case["diagnostics"].array()[0].string().contains(reason),
            "{case:?}"
        );
    }
    let failure = &cases[0]["failed_measurement"];
    assert_eq!(failure["name"].string(), "vm");
    assert_eq!(failure["min"].number(), 2.);
    assert!((0.99..1.).contains(&failure["value"].number()));
    assert!(cases[0]["diagnostics"].array()[0]
        .string()
        .contains("outside [2e0,"));
}

#[test]
fn issue_792_fourier_readout_preserves_transient_plot() {
    let b = Bench::new();
    b.write(
        "four_ctrl_write.sp",
        r#"* .tran + .four + .control write
V1 in 0 DC 0 SIN(0 1 1k)
R1 in out 1k
C1 out 0 100n
.tran 10u 2m
.four 1k v(out)
.control
set filetype=ascii
write out.raw v(out)
.endc
.end
"#,
    );
    b.run(&["sim", "--netlist", "four_ctrl_write.sp"], 0);
    assert!(b.read("out.raw").contains("Plotname: Transient Analysis"));
    fs::remove_file(b.0.join("out.raw")).unwrap();
    let (text, _) = b.run(&["four_ctrl_write.sp"], 0);
    assert!(text.contains("thd_percent(v(out))"));
    let raw = b.read("out.raw");
    assert!(raw.contains("Plotname: Transient Analysis") && raw.contains("v(out)"));
    assert!(raw.contains("No. Points: 201"));
    // Compare the same batch solver with and without the Fourier readout.
    b.write(
        "tran.sp",
        &b.read("four_ctrl_write.sp")
            .replace(".four 1k v(out)\n", ""),
    );
    fs::remove_file(b.0.join("out.raw")).unwrap();
    b.run(&["tran.sp"], 0);
    assert_eq!(raw, b.read("out.raw"));
}

#[test]
fn issue_793_missing_files_are_json_input_errors() {
    let b = Bench::new();
    for (args, file, code) in [
        (&["compat", "nofile.sp", "--json"][..], "nofile.sp", 3),
        (
            &["check", "--manifest", "nofile.json", "--json"],
            "nofile.json",
            3,
        ),
        (&["nofile.sp", "--json"], "nofile.sp", 3),
    ] {
        let r = b.json(args, code);
        assert_eq!(r["schema"].string(), "zams.result/2");
        assert!(r["diagnostics"].array()[0]["message"]
            .string()
            .contains(file));
        assert!(r["runs"].array().is_empty());
    }
}

#[test]
fn issue_795_compat_matches_analysis_refusals() {
    let b = Bench::new();
    b.write(
        "bjt_kf_noise.sp",
        r#"* BJT with KF/AF and .noise
.model QMOD NPN(IS=1e-15 BF=100 RB=100 KF=1e-12 AF=1)
Vcc vcc 0 DC 5
Vbb vbb 0 DC 0.75 AC 1
Rb vbb b 1k
Rc vcc c 1k
Q1 c b 0 QMOD
.noise V(c) Vbb dec 2 1k 10k
.end
"#,
    );
    b.write(
        "mos1_pnoise.sp",
        r#"* MOS1 with .pnoise
.model NMOD NMOS(LEVEL=1 VTO=0.7 KP=100u LAMBDA=0.02)
Vcc vcc 0 DC 5
Vgs vg 0 DC 1.5 SIN(1.5 0.1 1meg)
Rd vcc d 2k
C1 d 0 10p
M1 d vg 0 0 NMOD W=10u L=1u
.tran 10n 5u
.pnoise V(d) DEC 2 10k 100k
.end
"#,
    );
    b.write(
        "spectre_stat.scs",
        r#"simulator lang=spectre
parameters r1=1k r2=1k
statistics {
  process {
    vary r1 dist=gauss std=50
    vary r2 dist=gauss std=50
  }
  mismatch {
    vary r1 dist=gauss std=10
    vary r2 dist=gauss std=10
  }
  correlate dev=[r1 r2] cc=0.8
}
V1 (in 0) vsource dc=1 mag=1
R1 (in out) resistor r=r1
R2 (out 0) resistor r=r2
dcop dc
"#,
    );
    b.write(
        "mos1_trannoise.sp",
        &b.read("mos1_pnoise.sp")
            .replace(".pnoise V(d) DEC 2 10k 100k", ".trannoise fmax=1meg"),
    );
    for (file, reason, args) in [
        (
            "mos1_trannoise.sp",
            "MOS1) does not support periodic or transient noise",
            &["sim", "--netlist", "mos1_trannoise.sp", "--probe", "v(d)"][..],
        ),
        (
            "mos1_pnoise.sp",
            "MOS1) does not support periodic or transient noise",
            &[
                "pss",
                "--pnoise",
                "--netlist",
                "mos1_pnoise.sp",
                "--period",
                "1u",
            ],
        ),
        (
            "spectre_stat.scs",
            "correlate dev=r1 has no bound mismatch parameter",
            &[
                "mc",
                "--netlist",
                "spectre_stat.scs",
                "--runs",
                "1",
                "--probe",
                "v(out)",
            ],
        ),
    ] {
        assert!(b.run(args, 3).1.contains(reason));
        assert!(b.run(&["compat", file], 3).0.contains(reason));
        let r = b.json(&["compat", file, "--json"], 3);
        assert_eq!(r["summary"]["status"].string(), "unsupported");
        assert!(r["summary"]["cards"]
            .array()
            .iter()
            .any(|c| c["diagnostic"].string().contains(reason)));
    }
    b.run(&["noise", "--netlist", "bjt_kf_noise.sp"], 0);
    b.run(&["compat", "bjt_kf_noise.sp"], 0);
    for (file, card) in [
        ("bjt_kf_noise.sp", ".noise"),
        ("mos1_pnoise.sp", ".pnoise"),
        ("mos1_trannoise.sp", ".trannoise"),
        ("spectre_stat.scs", "correlate dev="),
    ] {
        b.write(
            file,
            &b.read(file)
                .lines()
                .filter(|line| !line.trim_start().starts_with(card))
                .collect::<Vec<_>>()
                .join("\n"),
        );
        b.run(&["compat", file], 0);
    }
}

#[cfg(unix)]
#[test]
fn issue_797_closed_pipe_and_full_device_do_not_panic() {
    let b = Bench::new();
    b.write(
        "sweep.sp",
        r#"* divider sweep
.param r=1k
V1 in 0 DC 1
R1 in out {r}
R2 out 0 1k
.op
.end
"#,
    );
    let points = (1..=3000)
        .map(|n| n.to_string())
        .collect::<Vec<_>>()
        .join(",");
    let output = Command::new("bash")
        .current_dir(&b.0)
        .args([
            "-c",
            r#""$1" op sweep.sp --set "r=$2" 2>&1 | head -1; exit "${PIPESTATUS[0]}""#,
            "pipe",
            env!("CARGO_BIN_EXE_zams"),
            &points,
        ])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(6), "{output:?}");
    assert!(String::from_utf8(output.stdout)
        .unwrap()
        .contains("sweep 0"));
    // Close the reader before launch so even a single buffered write fails.
    for args in [&["compat", "sweep.sp"][..], &["demo", "--json"]] {
        let (reader, writer) = std::io::pipe().unwrap();
        drop(reader);
        let out = b.command().args(args).stdout(writer).output().unwrap();
        assert_eq!(out.status.code(), Some(6), "{out:?}");
        assert!(out.stderr.is_empty(), "{out:?}");
    }
    b.write("warning.sp", "* warnings\n.option savecurrent\nV1 in 0 1\nR1 in out 1k\nC1 out 0 1p ic=0.2\n.tran 1n 2n\n.end\n");
    let args = ["sim", "warning.sp", "--probe", "v(out)"];
    let (csv, warnings) = b.run(&args, 0);
    assert!(
        warnings.contains("savecurrent") && warnings.contains("capacitor ic="),
        "{warnings}"
    );
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let out = b.command().args(args).stderr(writer).output().unwrap();
    assert!(
        out.status.success() && out.stdout == csv.as_bytes(),
        "{out:?}"
    );
    if std::path::Path::new("/dev/full").exists() {
        let full = fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .unwrap();
        let out = b.command().args(args).stderr(full).output().unwrap();
        assert!(
            out.status.success() && out.stdout == csv.as_bytes(),
            "{out:?}"
        );
        for args in [
            &["demo", "--json"][..],
            &["compat", "sweep.sp", "--json"],
            &["compat", "sweep.sp"],
            &["op", "sweep.sp"],
        ] {
            let full = fs::OpenOptions::new()
                .write(true)
                .open("/dev/full")
                .unwrap();
            let out = b.command().args(args).stdout(full).output().unwrap();
            let err = String::from_utf8(out.stderr).unwrap();
            assert_eq!(out.status.code(), Some(6), "{args:?}: {err}");
            assert!(
                err.contains("zams: ") && err.contains("os error 28") && !err.contains("panicked"),
                "{err}"
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn issue_797_early_reader_cannot_mask_a_failed_command() {
    let b = Bench::new();
    b.write(
        "rc.sp",
        "* rc\nV1 in 0 1\nR1 in 0 1k\n.tran 1n 2n\n.meas tran vm MAX v(in)\n.end\n",
    );
    b.write(
        "m.json",
        r#"{"schema_version":2,"cases":[
        {"name":"good","netlist":"rc.sp","meas":[{"name":"vm","min":0}]},
        {"name":"bad","netlist":"rc.sp","meas":[{"name":"vm","min":2}]}
    ]}"#,
    );
    b.write("bad.sp", "* bad\n.unsupported\n.end\n");
    b.write(
        "soa.sp",
        "* violation\nV1 out 0 2\n.tran 1n 2n\n.assert v(out) 1\n.end\n",
    );
    b.write("float.sp", "* floating\nV1 in 0 2\nR1 x y 1k\n.end\n");
    let (report, _) = b.run(&["check", "--manifest", "m.json"], 1);
    assert!(
        report.contains("PASS good") && report.contains("FAIL bad"),
        "{report}"
    );
    let out = Command::new("bash")
        .current_dir(&b.0)
        .args([
            "-o",
            "pipefail",
            "-c",
            r#""$1" check --manifest m.json | grep -q PASS"#,
            "pipe",
            env!("CARGO_BIN_EXE_zams"),
        ])
        .output()
        .unwrap();
    // The writer can finish before grep closes the pipe, or observe EPIPE.
    assert!(matches!(out.status.code(), Some(1 | 6)), "{out:?}");
    for args in [
        &["check", "--manifest", "m.json"][..],
        &["compat", "bad.sp"],
        &["sim", "--soa", "--netlist", "soa.sp"],
        &["why", "float.sp", "--live", "--json"],
        &[
            "sim",
            "rc.sp",
            "--wave-out",
            "missing/path.zwf",
            "--probe",
            "v(in)",
        ],
    ] {
        let (reader, writer) = std::io::pipe().unwrap();
        drop(reader);
        let out = b.command().args(args).stdout(writer).output().unwrap();
        assert_eq!(out.status.code(), Some(6), "{out:?}");
        assert!(!String::from_utf8_lossy(&out.stderr).contains("panicked"));
    }
}

#[test]
fn issue_1966_compat_binds_device_measurements() {
    let b = Bench::new();
    let deck = "* device currents
.model nm nmos(level=1 vto=0.5 kp=100u)
VG g 0 PULSE(0 1.5 0 1n 1n 5n 20n)
VD s 0 1
R1 s d 1
M1 d g 0 0 nm w=10u l=1u
.tran 0.1n 20n
.meas tran a find @r1[i] at=5n
.meas tran b find @m1[id] at=5n
.meas tran c find i(m1) at=5n
.meas tran supply find i(VD) at=5n
.end";
    let report = b.compat_and_run(deck);
    let m = &report["runs"].array()[0]["measurements"];
    for key in ["a", "b", "c"] {
        assert!((m[key].number() - 0.5e-3).abs() < 1e-6);
        assert!((m[key].number() + m["supply"].number()).abs() < 1e-12);
    }
    b.write("bad.sp", &deck.replace("@r1[i]", "@r1[bogus]"));
    let bad = b.run(&["compat", "bad.sp"], 3).0;
    assert!(
        bad.contains("bad.sp:8: .meas a:") && bad.contains("1 unsupported"),
        "{bad}"
    );
}

#[test]
fn issue_1968_compat_accepts_zero_series_resistance_in_a_sweep() {
    let b = Bench::new();
    let deck = "* stepped series resistances
.param q=0
V1 in 0 3 Rser={q}
R1 in n 1k
L1 n out 1u Rser={q}
C1 out 0 1u Rser={q}
R2 out 0 1k
.step param q list 0 10
.save v(out)
.op
.end";
    let report = b.compat_and_run(deck);
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 2);
    for (run, q) in runs.iter().zip([0., 10.]) {
        let out = run["table"]["rows"].array()[0].at(0);
        assert!((out - 3000. / (2000. + 2. * q)).abs() < 1e-12);
    }
    b.write(
        "bad.sp",
        &deck.replace("1u Rser={q}\nR2", "1u Rser={q} Rpar={q}\nR2"),
    );
    assert!(b.run(&["compat", "bad.sp"], 3).0.contains("Rpar requires"));
}

#[test]
fn issue_1969_compat_preserves_the_transient_after_fourier() {
    let b = Bench::new();
    let deck = "* measure after Fourier
V1 in 0 sin(0 1 1k)
R1 in out 1k
R2 out 0 1k
.control
tran 10u 2m
fourier 1k v(out)
meas tran pk max v(out)
.endc
.end";
    let report = b.compat_and_run(deck);
    let runs = report["runs"].array();
    assert_eq!(runs[1]["analysis"].string(), "four");
    assert!((runs[0]["measurements"]["pk"].number() - 0.5).abs() < 1e-12);
    for bad in [
        deck.replace("meas tran", "meas ac"),
        deck.replace("fourier 1k", "fourier 0"),
    ] {
        b.write("bad.sp", &bad);
        b.run(&["compat", "bad.sp"], 3);
        b.run(&["bad.sp"], 3);
    }
}

#[test]
fn issue_1970_compat_steps_waveform_bias_only_outside_transient() {
    let b = Bench::new();
    let deck = "* stepped waveform bias
Vin in 0 2 ac 1
I1 out 0 PWL(0 0.5m 1 0.5m)
R1 in out 1k
R2 out 0 1k
.step I1 list 0 1m 2m
.save v(out)
.op
.end";
    let report = b.compat_and_run(deck);
    let voltages: Vec<_> = report["runs"]
        .array()
        .iter()
        .map(|r| r["table"]["rows"].array()[0].at(0))
        .collect();
    assert_eq!(voltages, [1., 0.5, 0.]);
    for analysis in [
        "",
        ".dc Vin 0 2 1",
        ".ac lin 1 1k 1k",
        ".control\nop\n.endc",
    ] {
        b.compat_and_run(&deck.replace(".op", analysis));
    }
    let voltage = deck
        .replace("2 ac 1", "PULSE(0 2 0 1u 1u 2u 10u)")
        .replace("I1 list 0 1m 2m", "Vin list 1 2");
    b.compat_and_run(&voltage);
    for src in [deck, &voltage] {
        b.write("tran.sp", &src.replace(".op", ".tran 1u 10u"));
        let bad = b.run(&["compat", "tran.sp"], 3).0;
        assert!(bad.contains("cannot .step waveform source"), "{bad}");
        b.run(&["tran.sp"], 3);
        b.run(&["compat", "tran.sp", "--analysis", "op"], 0);
    }
}

#[test]
fn issue_799_compat_accepts_executable_control_programs() {
    let b = Bench::new();
    b.write(
        "ctrl_alter_let.sp",
        r#"* .control let + write (executes cleanly in direct mode, rejected by compat)
V1 in 0 DC 1
R1 in out 1k
R2 out 0 1k
.tran 500n 1u
.control
set filetype=ascii
run
let x = v(out) * 2
write let_out.raw x
.endc
.end
"#,
    );
    b.write(
        "ctrl_alter_verify.sp",
        r#"* .control alter (executes cleanly in direct mode, rejected by compat)
V1 in 0 DC 1
R1 in out 1k
R2 out 0 1k
.control
set filetype=ascii
op
write alter_op1.raw v(out)
alter r1 = 3k
op
write alter_op2.raw v(out)
.endc
.end
"#,
    );
    for file in ["ctrl_alter_let.sp", "ctrl_alter_verify.sp"] {
        assert!(b
            .run(&["compat", file], 0)
            .0
            .contains("0 unsupported, 0 silent ignores"));
    }
    assert!(!b.0.join("let_out.raw").exists() && !b.0.join("alter_op1.raw").exists());
    for (file, old, new, missing) in [
        ("ctrl_alter_verify.sp", "r1 = 3k", "r9=3k", "r9"),
        ("ctrl_alter_let.sp", "v(out) * 2", "v(nosuch)*2", "nosuch"),
        (
            "ctrl_alter_let.sp",
            "v(out) * 2",
            "abs(v(in,out)) + i(v9)",
            "v9",
        ),
        (
            "ctrl_alter_let.sp",
            "v(out) * 2",
            "unknown * 2",
            "unknown vector unknown",
        ),
        ("ctrl_alter_let.sp", "v(out) * 2", "@r1[bogus]", "bogus"),
    ] {
        b.write("invalid.sp", &b.read(file).replace(old, new));
        let r = b.json(&["compat", "invalid.sp", "--json"], 3);
        assert!(
            r["summary"]["cards"]
                .array()
                .iter()
                .any(|c| c["diagnostic"].string().contains(missing)),
            "{r:?}"
        );
    }
    b.write(
        "derived.sp",
        &b.read("ctrl_alter_let.sp").replace(
            "let x = v(out) * 2",
            "let y = v(in,out) + i(V1)\nlet x = abs(y)*2",
        ),
    );
    b.run(&["compat", "derived.sp"], 0);
    assert!(!b.0.join("let_out.raw").exists() && !b.0.join("alter_op1.raw").exists());
    b.run(&["ctrl_alter_let.sp"], 0);
    b.run(&["ctrl_alter_verify.sp"], 0);
    assert_eq!(
        b.read("let_out.raw")
            .matches("\t1.0000000000000000e0")
            .count(),
        3
    );
    assert!(b.read("alter_op1.raw").contains("5.0000000000000000e-1"));
    assert!(b.read("alter_op2.raw").contains("2.5000000000000000e-1"));
}

#[test]
fn issue_800_transient_thread_budget_matches_help_and_profile() {
    let b = Bench::new();
    b.write(
        "ok.sp",
        r#"* RC sweep
.param bias=1
V1 in 0 {bias}
R1 in out 1k
R2 out 0 1k
.step param bias list 1 2
.tran 1n 2n
.dc V1 0 1 0.5
.print tran v(out)
.print dc v(out)
.end
"#,
    );
    let help = b.run(&["sim", "--help"], 0).0;
    assert!(help.contains("--threads auto|N") && help.contains("1 through 256 (default 1)"));
    for n in ["21", "256", "auto", "257"] {
        let (_, err) = b.run(
            &[
                "sim",
                "ok.sp",
                "--step-ladder",
                "sqrt2",
                "--threads",
                n,
                "--profile",
            ],
            if n == "257" { 2 } else { 0 },
        );
        if n == "257" {
            assert!(err.contains("--threads requires an integer from 1 through 256 or auto"));
        } else {
            let workers = if n == "auto" {
                std::thread::available_parallelism().map_or(1, |p| p.get().min(8))
            } else {
                n.parse().unwrap()
            };
            assert_eq!(err.matches(&format!("sim threads={workers} ")).count(), 2);
            assert_eq!(err.matches("step_ladder=sqrt2").count(), 2);
        }
    }
}
