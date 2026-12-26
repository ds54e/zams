//! CLI contracts for Fourier projections, binary traces and analog drivers.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;
use std::{
    fs,
    io::{self, Cursor, Seek, SeekFrom, Write},
    path::Path,
};
use zams_cli::{
    fst::{Decl, Kind, Writer},
    vams::{bind_driver, DriverEvents},
    xwf2,
};
use zams_solve::CircuitBuilder;

fn diagnostic(b: &Bench, args: &[&str], exit: i32) -> String {
    let out = b.command(args).arg("--json").output().unwrap();
    assert_eq!(out.status.code(), Some(exit), "{args:?} {out:?}");
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(doc["exit_code"].number(), f64::from(exit));
    assert_eq!(doc["status"].string(), "ERROR");
    assert!(doc["artifacts"].array().is_empty());
    let msg = doc["diagnostics"].array()[0]["message"].string();
    assert!(
        String::from_utf8_lossy(&out.stderr).contains(msg),
        "{out:?}"
    );
    msg.to_owned()
}

#[test]
fn four_rejects_bad_frequencies_and_short_windows_at_the_card() {
    let b = Bench::new();
    for (hz, times, reason) in [
        ("0", "1m", "positive and finite"),
        ("-1k", "1m", "got -1000 Hz"),
        ("NaN", "1m", "nan"),
        ("1e309", "1m", "non-finite"),
        ("1e-320", "1m", "unrepresentable period"),
        ("1e308", "1m", "non-finite harmonic frequency"),
        ("1k", "500u", "complete fundamental period"),
        ("1k", "2m 1.5m", "tstart 1.5e-3 s"),
    ] {
        b.deck(&format!(
            "V1 a 0 SIN(0 1 1k)\n.tran 10u {times}\n.four {hz} v(a)"
        ));
        let msg = diagnostic(&b, &["sim", "--netlist", "case.sp"], 3);
        assert!(msg.contains("case.sp:4:") && msg.contains(reason), "{msg}");
    }
}

#[test]
fn recorded_four_rejects_bad_rates_short_windows_and_nonfinite_samples() {
    let b = Bench::new();
    let mut w = xwf2::Writer::new(
        fs::File::create(b.0.join("samples.zwf")).unwrap(),
        &["time_s".into(), "v(a)".into()],
    )
    .unwrap();
    for i in 0..=32 {
        let value = if i == 16 { f64::NAN } else { i as f64 };
        w.row(&[i as f64 / 32., value]).unwrap();
    }
    w.finish().unwrap();
    for (hz, reason) in [
        ("0", "positive and finite"),
        ("-1", "positive and finite"),
        ("NaN", "finite number"),
        ("1e308", "non-finite harmonic frequency"),
        ("0.5", "complete fundamental period"),
        ("1", "non-finite Fourier result"),
    ] {
        let args = [
            "wave",
            "four",
            "samples.zwf",
            "--probe",
            "v(a)",
            "--fundamental",
            hz,
        ];
        let msg = diagnostic(&b, &args, 3);
        assert!(msg.contains(reason), "{msg}");
    }
}

#[test]
fn flat_and_missing_carriers_have_distinct_thd_contracts() {
    let b = Bench::new();
    b.deck("V1 a 0 2\n.tran 10u 1m\n.four 1k v(a)");
    let sim = ["sim", "--netlist", "case.sp"];
    let msg = diagnostic(&b, &sim, 4);
    assert!(msg.contains("undefined THD") && msg.contains("zero fundamental"));

    b.deck("V1 a 0 SIN(2 1 2k)\n.tran 10u 1m\n.four 1k v(a)");
    let out = b.run(&[&sim[..], &["--json-out", "-"]].concat(), true);
    assert!(String::from_utf8_lossy(&out.stderr).contains("THD = NaN%"));
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let four = &doc["runs"].array()[0]["four"].array()[0];
    assert!(matches!(four["thd_percent"], json::Json::Null));
    let bins = four["harmonics"].array();
    assert!(bins[1]["amplitude"].number() < 1e-13);
    assert!((bins[2]["amplitude"].number() - 1.).abs() < 1e-8);
    for method in ["four", "fft"] {
        let msg = diagnostic(&b, &["wave", method, "--netlist", "case.sp"], 3);
        assert!(msg.contains("zero fundamental"), "{msg}");
    }
}

#[test]
fn typed_law_fourier_and_fst_bytes_match_at_one_and_four_threads() {
    let b = Bench::new();
    b.deck("V1 in 0 SIN(0 1 1k)\nR1 in out 1k\nR2 out 0 1k\n.tran 10u 2m\n.four 1k v(out) i(v1)");
    fs::write(
        b.0.join("load.va"),
        "module load(input electrical out); analog I(out) <+ 1e-3*V(out); endmodule",
    )
    .unwrap();
    let run = |threads: &str| {
        let out = b.run(
            &[
                "sim",
                "--netlist",
                "case.sp",
                "--typed-vams",
                "load.va",
                "--top",
                "load",
                "--probe",
                "v(out),i(v1)",
                "--wave-out",
                "tone.zwf",
                "--threads",
                threads,
            ],
            true,
        );
        let log = std::str::from_utf8(&out.stderr).unwrap();
        let probes: Vec<_> = log
            .lines()
            .filter_map(|line| line.strip_prefix(".four "))
            .map(|line| line.split_whitespace().next().unwrap())
            .collect();
        assert_eq!(probes, ["v(out)", "i(v1)"]);
        let report = b.ok(&[
            "wave",
            "four",
            "tone.zwf",
            "--probe",
            "v(out)",
            "--fundamental",
            "1k",
        ]);
        let doc = json::parse(&report);
        let bins = doc["harmonics"].array();
        assert_eq!(bins.len(), 10);
        for (k, bin) in bins.iter().enumerate() {
            assert_eq!(bin["harmonic"].number(), k as f64);
            assert_eq!(bin["frequency_hz"].number(), k as f64 * 1000.);
        }
        // The extra 1 kOhm shunt gives 1/3 peak, with linear interpolation droop.
        assert!((bins[1]["amplitude"].number() - 1. / 3.).abs() < 2e-4);
        assert!(doc["thd_percent"].number() < 1e-6);
        b.ok(&[
            "wave", "export", "tone.zwf", "--format", "fst", "--out", "tone.fst",
        ]);
        let fst = fs::read(b.0.join("tone.fst")).unwrap();
        check_blocks(&fst, 0, 2_000_000_000_000);
        let wave = fs::read(b.0.join("tone.zwf")).unwrap();
        for path in ["tone.fst", "tone.zwf"] {
            fs::remove_file(b.0.join(path)).unwrap();
        }
        (out.stdout, out.stderr, wave, report, fst)
    };
    assert_eq!(run("1"), run("4"));
}

fn check_blocks(bytes: &[u8], first: u64, last: u64) {
    let word = |at| u64::from_be_bytes(bytes[at..at + 8].try_into().unwrap());
    assert_eq!((word(1), word(9), word(17)), (329, first, last));
    assert_eq!(word(65), 1);
    assert_eq!(bytes[73] as i8, -15);
    let mut at = 0;
    for tag in [0, 6, 3, 8] {
        assert_eq!(bytes[at], tag);
        let len = usize::try_from(word(at + 1)).unwrap();
        assert!(len >= 8);
        at += 1 + len;
    }
    assert_eq!(at, bytes.len());
}

#[test]
fn malformed_recordings_and_empty_selections_preserve_destinations() {
    let b = Bench::new();
    let src = b.0.join("wave.zwf");
    let dst = b.0.join("saved.fst");
    let labels = ["time_s".to_owned(), "d(q)".to_owned()];
    let mut wave = Vec::new();
    let mut writer = xwf2::Writer::new(&mut wave, &labels).unwrap();
    writer.row(&[0., 0.]).unwrap();
    writer.row(&[1e-12, 1.]).unwrap();
    writer.finish().unwrap();
    fs::write(&src, &wave).unwrap();
    let export = ["wave", "export", "wave.zwf", "--format", "fst", "--out"];
    let args = [&export[..], &["saved.fst"]].concat();
    b.ok(&args);
    let good = fs::read(&dst).unwrap();
    check_blocks(&good, 0, 1000);
    let reject = |extra: &[&str], reason: &str| {
        let msg = diagnostic(&b, &[&args, extra].concat(), 3);
        assert!(msg.contains(reason), "{msg}");
        assert_eq!(fs::read(&dst).unwrap(), good);
    };
    reject(&["--probe", "time_s"], "at least one signal");
    reject(&["--start", "1"], "empty FST trace");
    let msg = diagnostic(&b, &[&export[..], &["./wave.zwf"]].concat(), 3);
    assert!(msg.contains("overwrite input waveform"), "{msg}");
    assert_eq!(fs::read(&src).unwrap(), wave);

    // Import accepts RAW/PSF. A damaged FST header or block must never be
    // mistaken for one of those formats and replace a usable recording.
    for at in [1, 331] {
        let mut bad = good.clone();
        bad[at..at + 8].fill(0xff);
        fs::write(b.0.join("broken.fst"), bad).unwrap();
        diagnostic(
            &b,
            &["wave", "import", "broken.fst", "--out", "wave.zwf"],
            2,
        );
        assert_eq!(fs::read(&src).unwrap(), wave);
    }

    let payload = 16 + labels.iter().map(|l| 4 + l.len()).sum::<usize>();
    for at in [0, payload + 1, wave.len() - 1] {
        let mut bad = wave.clone();
        bad[at] ^= 1;
        fs::write(&src, bad).unwrap();
        reject(&[], if at == 0 { "waveform header" } else { "XWF2" });
    }
    let mut writer = xwf2::Writer::new(fs::File::create(&src).unwrap(), &labels).unwrap();
    writer.row(&[0., 1.]).unwrap();
    writer.row(&[1e-12, f64::NAN]).unwrap();
    writer.finish().unwrap();
    reject(&[], "invalid FST wire value");
}

#[test]
fn fst_rejects_nonempty_streams_and_invalid_declarations_before_writing() {
    let vars = [("a", Kind::Real)];
    for position in [0, 2] {
        let mut out = Cursor::new(b"existing recording".to_vec());
        out.set_position(position);
        let original = out.clone();
        assert!(Writer::new(&mut out, &vars).is_err());
        assert_eq!(out, original);
    }
    let mut out = Cursor::new(Vec::new());
    assert!(Writer::new(&mut out, &[]).is_err());
    assert!(Writer::new_scoped(&mut out, [Decl::Upscope]).is_err());
    assert!(Writer::new(&mut out, &[("bad\0name", Kind::Wire)]).is_err());
    assert!(Writer::new(&mut out, &[("bus", Kind::Vector(0))]).is_err());
    assert!(out.get_ref().is_empty());
    assert!(Writer::new(&mut out, &vars).unwrap().finish().is_err());
}

#[test]
fn fst_rejects_reversals_without_losing_equal_ticks_or_real_bits() {
    let trace = |inject| {
        let mut out = Cursor::new(Vec::new());
        let mut w = Writer::new(&mut out, &[("a", Kind::Real), ("q", Kind::Wire)]).unwrap();
        w.row(7, &[-0., 0.]).unwrap();
        if inject {
            assert!(w.row(6, &[1., 1.]).is_err());
            assert!(w.row(8, &[1.]).is_err());
            assert!(w.row(8, &[1., 4.]).is_err());
            assert!(w.change_at(9, 0, 1.).is_err());
        }
        w.row(7, &[0., 3.]).unwrap();
        w.row(17, &[f64::from_bits(0x7ff8_1234_5678_9abc), 2.])
            .unwrap();
        w.finish().unwrap();
        out.into_inner()
    };
    let bytes = trace(true);
    assert_eq!(bytes, trace(false));
    check_blocks(&bytes, 7, 17);
    assert!(bytes
        .windows(8)
        .any(|s| s == 0x7ff8_1234_5678_9abc_u64.to_le_bytes()));

    let mut out = Cursor::new(Vec::new());
    let mut w = Writer::new(&mut out, &[("b", Kind::Vector(2))]).unwrap();
    w.change_vector_at(8, 0, b"0x").unwrap();
    assert!(w.time(7).is_err());
    assert!(w.change_vector_at(7, 0, b"10").is_err());
    assert!(w.change_vector_at(9, 0, b"0?").is_err());
    w.change_vector_at(8, 0, b"1z").unwrap();
    w.finish().unwrap();
    check_blocks(out.get_ref(), 8, 8);
}

#[test]
fn fst_does_not_finalize_after_a_partial_value_block_write() {
    // Fail once during the first value section. Further writes would succeed.
    struct Sink(Cursor<Vec<u8>>, bool);
    impl Write for Sink {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if self.1 && buf.len() > 1024 {
                self.1 = false;
                return Err(io::Error::other("injected block failure"));
            }
            self.0.write(buf)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    impl Seek for Sink {
        fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
            self.0.seek(pos)
        }
    }
    let mut sink = Sink(Cursor::new(Vec::new()), true);
    let mut w = Writer::new(&mut sink, &[("bus", Kind::Vector(8192))]).unwrap();
    for _ in 0..1024 {
        w.change_vector_at(0, 0, &[b'x'; 8192]).unwrap();
    }
    assert!(w.time(1).unwrap_err().to_string().contains("injected"));
    assert!(w.time(2).is_err());
    assert!(w.finish().is_err());
    assert_eq!(&sink.0.get_ref()[..330], &[0; 330]);
}

#[test]
fn fst_detects_an_append_only_header_rewrite() {
    let b = Bench::new();
    let out = fs::OpenOptions::new()
        .append(true)
        .create_new(true)
        .open(b.0.join("append.fst"))
        .unwrap();
    let mut w = Writer::new(out, &[("q", Kind::Wire)]).unwrap();
    w.row(0, &[1.]).unwrap();
    assert!(w.finish().is_err());
}

#[test]
fn vams_diagnostics_keep_the_physical_path_and_offending_token() {
    let b = Bench::new();
    b.deck("V1 clk 0 1\nR1 out 0 1k\n.tran 1p 5p");
    let path = "driver β.va";
    let why = [
        "why",
        "--netlist",
        "case.sp",
        "--driver-vams",
        path,
        "--module",
        "drive",
    ];
    for (body, token, reason) in [
        ("V(out) <+ ;", ";", "VAMS-PAR014"),
        (
            "V(out) <+ transition();",
            "transition",
            "one to four arguments",
        ),
        ("V(out) <+ transition(0,0,-1);", "-", "transition rise"),
        (
            "@(cross(V(clk)-1e308-1e308)) x=1;",
            "-1e308)",
            "non-finite event threshold",
        ),
        ("@(timer(0)) x=1;", "@", "cross/above event"),
        ("x=1;", "x", "cross/above event"),
        ("@(cross(V(clk))) if (1) x=1;", "if", "event assignment"),
    ] {
        let src = format!("module drive(input electrical clk, output electrical out);\r\nreal x;\r\nanalog {body}\r\nendmodule");
        fs::write(b.0.join(path), src).unwrap();
        let msg = diagnostic(&b, &why, 3);
        let col = "analog ".len() + body.find(token).unwrap() + 1;
        assert!(
            msg.contains(&format!("{path}:3:{col}:")) && msg.contains(reason),
            "{msg}"
        );
    }
    fs::write(
        b.0.join(path),
        "module law(input electrical out);\n analog I(out) <+ ;\nendmodule",
    )
    .unwrap();
    let msg = diagnostic(
        &b,
        &[
            "sim",
            "--netlist",
            "case.sp",
            "--typed-vams",
            path,
            "--top",
            "law",
        ],
        3,
    );
    assert!(
        msg.contains(&format!("{path}:2:19:")) && msg.contains("VAMS-PAR014"),
        "{msg}"
    );
}

#[test]
fn flat_drivers_reject_missing_hierarchical_and_multibit_bindings() {
    for (src, reason) in [
        ("", "named drive"),
        ("module drive(); endmodule\nconnectmodule drive(output electrical out); endconnectmodule", "ambiguous"),
        (
            "module child(); endmodule\nmodule drive(); child u(); endmodule",
            "instance",
        ),
        (
            "module drive(output electrical [1:0] out); analog V(out) <+ transition(1); endmodule",
            "scalar",
        ),
        (
            "module drive(); electrical [0:2] bus; analog @(above(V(bus))) ; endmodule",
            "scalar",
        ),
    ] {
        let err = bind_driver(
            &mut CircuitBuilder::new(),
            src,
            Path::new("models/drive.va"),
            "drive",
            0,
            &mut DriverEvents::default(),
        )
        .unwrap_err()
        .to_string();
        assert!(
            err.contains("models/drive.va:") && err.contains(reason),
            "{err}"
        );
    }
}

#[test]
fn a_bad_late_assignment_leaves_no_driver_nodes_guards_or_couplings() {
    let mut builder = CircuitBuilder::new();
    let mut events = DriverEvents::default();
    let src = "module drive(input electrical clk, output electrical out);
        real x;
        analog begin
          @(cross(V(clk)-0.25,1)) x=1;
          @(cross(V(clk)-0.75,1)) x=sqrt(-1);
          V(out) <+ transition(x,0,1p);
        end endmodule";
    let path = Path::new("check.va");
    let err = bind_driver(&mut builder, src, path, "drive", 0, &mut events)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains("check.va:5:") && err.contains("non-finite"),
        "{err}"
    );
    assert!(events.guards.is_empty() && events.couplings.is_empty());
    assert!(builder.probe_node("out").is_none());
    assert!(builder.probe_node("clk").is_none());
    bind_driver(
        &mut builder,
        &src.replace("sqrt(-1)", "0"),
        path,
        "drive",
        0,
        &mut events,
    )
    .unwrap();
    assert_eq!((events.guards.len(), events.couplings.len()), (2, 2));
    let clk = builder.node("clk");
    let out = builder.node("out");
    builder.voltage(
        clk,
        zams_solve::GROUND,
        zams_solve::Source::Pwl(vec![(0., 0.), (1e-9, 1.)]),
    );
    let mut sim = zams_solve::Simulator::new(
        builder.build().unwrap(),
        Default::default(),
        events.guards,
        true,
    )
    .unwrap();
    for (time, value) in [(0.5e-9, 1.), (1e-9, 0.)] {
        assert_eq!(sim.advance(time).unwrap().len(), 1);
        assert_eq!(sim.voltage(out), value);
    }
}
