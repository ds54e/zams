use std::fs::{self, File};
use std::io::{BufRead, Cursor, Read};
use std::path::PathBuf;
use std::process::{Command, Output};
use zams_cli::xwf2::Writer;

#[path = "../support/result.rs"]
mod result;
#[path = "../support/test_dir.rs"]
mod test_dir;

type Fixture = WaveFixture<false>;
struct WaveFixture<const FLAT: bool>(PathBuf);
impl<const FLAT: bool> WaveFixture<FLAT> {
    fn new() -> Self {
        // The GTKWave compiler runs in a different working directory.
        Self(std::path::absolute(test_dir::create("xwf2 wave")).unwrap())
    }
    fn writer(&self, name: &str, labels: &[&str]) -> Writer<File> {
        Writer::new(
            File::create(self.0.join(name)).unwrap(),
            &labels.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        )
        .unwrap()
    }
    fn run(&self, args: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.arg("wave").args(args);
        if FLAT
            && args
                .windows(2)
                .any(|p| matches!(p, ["--format", "fst" | "vcd"]))
        {
            cmd.args(["--trace-layout", "flat"]);
        }
        cmd.current_dir(&self.0).output().unwrap()
    }
    fn success(&self, args: &[&str]) -> Vec<u8> {
        let o = self.run(args);
        let status = if args[0] == "soa"
            && String::from_utf8_lossy(&o.stdout).contains("\"violated\":true")
        {
            1
        } else {
            0
        };
        assert_eq!(o.status.code(), Some(status), "{args:?} {o:?}");
        o.stdout
    }
}
impl<const FLAT: bool> Drop for WaveFixture<FLAT> {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn invalid_wave_inputs_fail_with_a_single_diagnostic_and_no_report() {
    let f = Fixture::new();
    let mut w = f.writer("flat", &["time_s", "rail"]);
    for i in 0..4 {
        w.row(&[f64::from(i), 1.]).unwrap();
    }
    w.finish().unwrap();
    f.writer("empty", &["time_s", "rail"]).finish().unwrap();
    fs::write(f.0.join("zero"), []).unwrap();
    fs::write(f.0.join("legacy1"), b"XEZIMWF1").unwrap();
    fs::write(f.0.join("legacy2"), b"XEZIMWF2").unwrap();
    for (cmd, options) in [
        ("eye", &["--ui", "1"][..]),
        ("fft", &["--sample-rate", "1"]),
        ("query", &[]),
    ] {
        let check = |file, flags: &[&str], reason: &str| {
            let out = f.run(&[&[cmd, file][..], flags].concat());
            let err = String::from_utf8(out.stderr).unwrap();
            let code = if reason == "missing --probe" { 2 } else { 3 };
            assert_eq!(out.status.code(), Some(code), "{err}");
            assert!(out.stdout.is_empty());
            assert_eq!(err.lines().count(), 1, "{err}");
            assert!(err.starts_with(&format!("zams: [wave {cmd}] ")), "{err}");
            assert!(err.contains(reason), "{err}");
        };
        let flags = [options, &["--probe", "rail"]].concat();
        check("empty", &flags, "empty waveform");
        check("zero", &flags, "empty or truncated");
        check("legacy1", &flags, "expected ZAMSWF2");
        check("legacy2", &flags, "expected ZAMSWF2");
        check("flat", options, "missing --probe");
        check(
            "flat",
            &[options, &["--probe", "absent"]].concat(),
            "absent",
        );
        if let Some(&clock) = options.first() {
            check("flat", &flags, "flat trace");
            check("flat", &[clock, "-1", "--probe", "rail"], "positive");
        }
    }
}

#[test]
fn issue_1601_wave_meas_resolves_recorded_device_columns() {
    let f = Fixture::new();
    let mut w = f.writer(
        "dev",
        &["time_s", "i(@r1[i])", "v(@m1[vgs])", "@r1[p]", "@m1[id]"],
    );
    w.row(&[0., 1., 2., 3., 4.]).unwrap();
    w.row(&[1., 5., 0., 0., 0.]).unwrap();
    w.finish().unwrap();
    for (probe, expected) in [
        ("i(@r1[i])", 5.),
        ("@r1[i]", 5.),
        ("v(@m1[vgs])", 2.),
        ("@m1[vgs]", 2.),
        ("@r1[p]", 3.),
        ("@m1[id]", 4.),
    ] {
        let card = format!(".meas tran m max {probe}");
        let report = f.post(&["meas", "dev", "--meas", &card]);
        assert_eq!(report["measurements"]["m"].number(), expected, "{probe}");
    }
}

#[test]
fn valid_wave_measurements_and_query_keep_exact_values() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "rail", "v(out)"]);
    for row in [[0.5, -1., 3.], [1.5, 1., 0.], [2.5, -1., 1.], [3.5, 1., 0.]] {
        w.row(&row).unwrap();
    }
    w.finish().unwrap();
    assert_eq!(
        f.success(&["query", "a", "--probe", "V(OUT)"]),
        f.success(&["query", "a", "--probe", "v(out)"])
    );
    assert_eq!(
        f.success(&["eye", "a", "--probe", "rail", "--ui", "1"]),
        b"{\"schema_version\":1,\"probe\":\"rail\",\"ui\":1,\"phase\":0,\"threshold\":0,\"crossings\":3,\"eye_width\":1,\"eye_height\":2,\"jitter_pp\":0,\"jitter_rms\":0}\n"
    );
    let out = f.success(&["fft", "a", "--probe", "v(out)", "--sample-rate", "1"]);
    let report = json::parse(std::str::from_utf8(&out).unwrap());
    let bins = report["bins"].array();
    assert_eq!(bins.len(), 3);
    for (bin, hz) in bins.iter().zip([0., 0.25, 0.5]) {
        assert_eq!(bin["frequency_hz"].number(), hz);
        assert_eq!(bin["amplitude"].number().to_bits(), 1_f64.to_bits());
        assert_eq!(bin["phase_deg"].number(), 0.);
    }
}

#[test]
fn eye_resolves_bare_nodes_after_exact_waveform_columns() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "v(outp)", "v(outn)", "v(Bias)", "Bias"]);
    for (t, x) in [(0.5, -0.5), (1.5, 0.5), (2.5, -0.5)] {
        w.row(&[t, x, -x, 3. * x, 4. * x]).unwrap();
    }
    w.finish().unwrap();
    for (probe, height) in [
        ("outp", 1.),
        ("outp,0", 1.),
        ("outp,outn", 2.),
        ("v(outp),v(outn)", 2.),
        ("Bias", 4.),
        ("OUTP,Bias", 3.),
        ("v(Bias)", 3.),
    ] {
        let report = f.post(&["eye", "eye", "--probe", probe, "--ui", "1"]);
        assert_eq!(report["probe"].string(), probe);
        assert_eq!(report["crossings"].number(), 2., "{probe}");
        assert_eq!(report["eye_height"].number(), height, "{probe}");
        assert_eq!(report["eye_width"].number(), 1., "{probe}");
    }
}

#[test]
fn eye_bare_nodes_reject_ambiguous_islands_and_never_infer_current() {
    let f = Fixture::new();
    let mut w = f.writer("eye", &["time_s", "v(Plant.out)", "v(plant.out)", "i(src)"]);
    for (t, x) in [(0.5, -1.), (1.5, 1.)] {
        w.row(&[t, x, x, x]).unwrap();
    }
    w.finish().unwrap();
    for (probe, reason) in [
        ("PLANT.OUT", "ambiguous waveform column"),
        ("src", "unknown waveform column \"src\""),
        ("Plant.out,Missing", "unknown waveform column \"Missing\""),
    ] {
        let out = f.run(&["eye", "eye", "--probe", probe, "--ui", "1"]);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{out:?}"
        );
    }
}

#[test]
fn wave_and_zoom_resolve_spice_probes_case_insensitively() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "v(out)", "i(Vsrc)", "v(a,b)", "Bias"]);
    w.start_run();
    w.row(&[0., 0., 2., 3., 4.]).unwrap();
    w.row(&[1., 1., 0., 2., 4.]).unwrap();
    w.finish().unwrap();
    let zoom = |probe| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "wave",
                "zoom",
                "--wave-in",
                "a",
                "--start",
                "0",
                "--end",
                "1",
                "--probe",
                probe,
            ])
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        output.stdout
    };
    assert_eq!(zoom("V(OUT)"), zoom("v(out)"));
    assert_eq!(
        f.success(&["find", "a", "--probe", "V(OUT)", "--cross", "0.5"]),
        f.success(&["find", "a", "--probe", "v(out)", "--cross", "0.5"])
    );
    let expected = b"time_s,v(out),i(Vsrc)\n0,0,2\n1,1,0\n";
    assert_eq!(
        f.success(&["query", "a", "--probe", "V(OUT),I(VSRC)"]),
        expected
    );
    assert_eq!(
        f.success(&[
            "export",
            "a",
            "--format",
            "csv",
            "--probe",
            "V(Out),I(vsrc)"
        ]),
        expected
    );
    assert_eq!(
        f.success(&["query", "a", "--probe", "V(A,B)"]),
        b"time_s,\"v(a,b)\"\n0,3\n1,2\n"
    );
    assert!(!f.run(&["query", "a", "--probe", "bias"]).status.success());
}

#[test]
fn wave_soa_replays_a_hierarchical_spice_probe_with_its_original_case() {
    let f = Fixture::new();
    let deck = "hierarchical divider
.subckt sub a
R1 a mid 1k
R2 mid 0 1k
.ends
V1 in 0 PWL(0 0 1n 2)
X1 in sub
.tran 100p 1n
.end";
    let probe = "V(X1.MID)";
    f.record_accepted(deck, probe);
    let report = f.post_exit(&["soa", "a.zwf", "--probe", probe, "--limit", "0.5"], 1);
    assert_eq!(report["probe"].string(), "v(x1.mid)");
    assert!((report["peak_abs"].number() - 1.).abs() < 1e-9);
    assert!(matches!(report["violated"], json::Json::True));
    assert_eq!(
        f.success(&["query", "a.zwf", "--probe", probe]),
        f.success(&["query", "a.zwf", "--probe", "v(x1.mid)"])
    );
}

#[test]
fn wave_keeps_case_distinct_island_probes_separate() {
    let f = Fixture::new();
    let mut w = f.writer(
        "a",
        &["time_s", "v(Plant.out)", "v(plant.out)", "v(Plant.ref)"],
    );
    w.start_run();
    w.row(&[0., 2., 5., 0.]).unwrap();
    w.row(&[1., 3., 7., 0.]).unwrap();
    w.finish().unwrap();
    for (probe, peak) in [("v(plant.out)", 7.), ("V(Plant.OUT)", 3.)] {
        let report = f.post_exit(
            &["soa", "a", "--probe", probe, "--limit", "4"],
            i32::from(peak > 4.),
        );
        assert_eq!(report["value"].number(), peak);
    }
    let ambiguous = f.run(&["soa", "a", "--probe", "V(PLANT.OUT)", "--limit", "4"]);
    assert!(!ambiguous.status.success());
    assert!(String::from_utf8_lossy(&ambiguous.stderr).contains("ambiguous waveform column"));
    assert!(!f
        .run(&["query", "a", "--probe", "V(plant.ref)"])
        .status
        .success());
    let card = ".MEAS tran delta FIND V(plant.out, Plant.out) AT=1";
    let report = f.post(&["meas", "a", "--meas", card]);
    assert_eq!(report["measurements"]["delta"].number(), 4.);
    assert_eq!(
        f.success(&["query", "a", "--probe", "V(plant.out),V(Plant.out)"]),
        b"time_s,v(plant.out),v(Plant.out)\n0,5,2\n1,7,3\n"
    );
}

#[test]
fn slice_and_export_preserve_window_endpoints_and_runs() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["step", "time_s", "v(out)", "x,y"]);
    for step in [1., 2.] {
        w.start_run();
        for (i, t) in [0., 1., 1., 2.].into_iter().enumerate() {
            w.row(&[step, t, i as f64, 4.]).unwrap();
        }
    }
    w.finish().unwrap();
    assert_eq!(
        f.success(&["export", "a", "--format", "csv", "--run", "1", "--start", "1", "--end", "1"]),
        b"step,time_s,v(out),\"x,y\"\n2,1,1,4\n2,1,2,4\n"
    );
    assert_eq!(
        f.success(&[
            "export",
            "--format",
            "csv",
            "--wave-in",
            "a",
            "--run",
            "0",
            "--start",
            "3",
            "--probe",
            "v(out)"
        ]),
        b"time_s,v(out)\n"
    );
    assert_eq!(
        f.success(&[
            "export",
            "a",
            "--format",
            "csv",
            "--start",
            "2",
            "--probe",
            "v(out),step",
            "--out",
            "b.csv"
        ]),
        b""
    );
    assert_eq!(
        fs::read(f.0.join("b.csv")).unwrap(),
        b"run,step,time_s,v(out)\n0,1,2,3\n1,2,2,3\n"
    );
    for args in [
        vec!["export", "a", "--format", "csv", "--out", "a"],
        vec!["export", "a", "--format", "csv", "--run", "2"],
        vec!["export", "a", "--format", "csv", "--end", "NaN"],
        vec!["query", "a", "--probe", "absent"],
        vec!["export", "a", "--format", "vcd"],
    ] {
        assert!(!f.run(&args).status.success(), "{args:?}");
    }
}

#[test]
fn export_selects_each_physical_column_once_across_runs() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["step", "time_s", "v(A.out)", "v(a.out)", "v(x,y)"]);
    for step in [1., 2.] {
        w.start_run();
        for value in [3., 4.] {
            w.row(&[step, 0., value, 5., 6.]).unwrap();
        }
    }
    w.finish().unwrap();
    let probes = "V(X,Y),time_s,V(A.OUT),step,v(x,y),step,v(a.out),v(A.out),time_s";
    let csv = f.success(&["export", "a", "--format", "csv", "--probe", probes]);
    assert_eq!(
        csv,
        b"run,step,time_s,\"v(x,y)\",v(A.out),v(a.out)\n0,1,0,6,3,5\n0,1,0,6,4,5\n1,2,0,6,3,5\n1,2,0,6,4,5\n"
    );
    let fst = |selection| {
        f.success(&[
            "export", "a", "--run", "1", "--format", "fst", "--probe", selection, "--out",
            "out.fst",
        ]);
        fs::read(f.0.join("out.fst")).unwrap()
    };
    assert_eq!(fst(probes), fst("v(x,y),v(A.out),step,v(a.out)"));
}

#[test]
fn export_includes_decimal_tick_bounds_without_rounding_neighboring_cuts() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "v(out)"]);
    // The recorder's products straddle their decimal representations.
    let first = 11. * 1e-12;
    let last = 210. * 1e-13;
    assert!(first < 11e-12 && last > 21e-12);
    // Prefer exact matches, including repeated rows, when both forms exist.
    for row in [
        [first, 0.],
        [11e-12, 1.],
        [21e-12, 2.],
        [21e-12, 3.],
        [last, 4.],
    ] {
        w.row(&row).unwrap();
    }
    w.start_run();
    w.row(&[first, 5.]).unwrap();
    w.row(&[last, 6.]).unwrap();
    w.finish().unwrap();
    let csv = |start, end| {
        f.success(&[
            "export", "a", "--format", "csv", "--start", start, "--end", end,
        ])
    };
    assert_eq!(
        csv("11ps", "21ps"),
        format!(
            "run,time_s,v(out)\n0,{0},1\n0,{1},2\n0,{1},3\n1,{first},5\n1,{last},6\n",
            11e-12, 21e-12
        )
        .as_bytes()
    );
    assert_eq!(
        csv("1.1000000000000002e-11", "2.0999999999999996e-11"),
        b"run,time_s,v(out)\n"
    );
    f.success(&[
        "export", "a", "--format", "fst", "--run", "1", "--start", "11ps", "--end", "21ps",
        "--out", "a.fst",
    ]);
    let bytes = fs::read(f.0.join("a.fst")).unwrap();
    assert_eq!(u64::from_be_bytes(bytes[9..17].try_into().unwrap()), 11000);
    assert_eq!(u64::from_be_bytes(bytes[17..25].try_into().unwrap()), 21000);
}

#[test]
fn multi_plot_import_requires_selection_before_publishing() {
    let f = Fixture::new();
    let mut w = f.writer("both.zwf", &["time_s", "v(in)"]);
    for peak in [1., 3.] {
        if peak == 3. {
            w.start_run();
        }
        for row in [[0., 0.], [1., peak], [2., 0.]] {
            w.row(&row).unwrap();
        }
    }
    w.finish().unwrap();
    let import = ["import", "plots", "--out", "selected.zwf"];
    for format in ["raw", "psfascii"] {
        f.success(&["export", "both.zwf", "--format", format, "--out", "plots"]);
        fs::write(f.0.join("selected.zwf"), b"previous").unwrap();
        let out = f.run(&[&import[..], &["--json"]].concat());
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let message = doc["diagnostics"].array()[0]["message"].string();
        assert!(
            message.contains("2 plots") && message.contains("--plot"),
            "{message}"
        );
        assert!(doc["artifacts"].array().is_empty());
        assert_eq!(fs::read(f.0.join("selected.zwf")).unwrap(), b"previous");
        for (plot, peak, status) in [("0", 1., 0), ("1", 3., 1)] {
            f.success(&[&import[..], &["--plot", plot]].concat());
            let soa = f.post_exit(
                &["soa", "selected.zwf", "--probe", "v(in)", "--limit", "2"],
                status,
            );
            assert_eq!(soa["peak_abs"].number(), peak);
        }
    }
}

#[test]
fn issue_1958_raw_export_round_trips_ac_and_dc_words_and_projects_whole_probes() {
    let f = Fixture::new();
    for (plot, flags, axis, stride) in [
        ("AC Analysis", "complex", "frequency\tfrequency", 2),
        (
            "DC transfer characteristic",
            "real",
            "v(v-sweep)\tvoltage",
            1,
        ),
    ] {
        let header = format!(
            "Plotname: {plot}\nFlags: {flags}\nNo. Variables: 3\nNo. Points: 2\n\
            Variables:\n\t0\t{axis}\n\t1\tv(out)\tvoltage\n\t2\ti(v1)\tcurrent\nBinary:\n"
        );
        let mut input = format!("Title: original\n{header}").into_bytes();
        // Include nonzero imaginary frequency, signed zero, and adjacent doubles.
        let words = [
            1_f64,
            -0.5,
            1.,
            1_f64.next_up(),
            -0.,
            4.,
            2.,
            0.,
            5.,
            -6.,
            7.,
            -8.,
        ];
        let payload: Vec<_> = words[..6 * stride]
            .iter()
            .flat_map(|x| x.to_le_bytes())
            .collect();
        input.extend(&payload);
        fs::write(f.0.join("input.raw"), input).unwrap();
        f.success(&["import", "input.raw", "--out", "a.zwf"]);
        let args = ["wave", "export", "a.zwf", "--format", "raw"];
        let raw = super::deterministic_cli(&f.0, &args, 0);
        assert_eq!(
            raw,
            [format!("Title: XWF2 run 0\n{header}").as_bytes(), &payload].concat()
        );
        let projected = f.success(&[&args[1..], &["--probe", "i(v1)", "--end", "1"]].concat());
        let mut expected = format!("Title: XWF2 run 0\nPlotname: {plot}\nFlags: {flags}\n\
            No. Variables: 2\nNo. Points: 1\nVariables:\n\t0\t{axis}\n\t1\ti(v1)\tcurrent\nBinary:\n").into_bytes();
        expected.extend(&payload[..stride * 8]);
        expected.extend(&payload[2 * stride * 8..3 * stride * 8]);
        assert_eq!(projected, expected);
    }
}

#[test]
fn issue_1958_raw_export_rejects_mismatched_complex_pairs_before_writing() {
    let f = Fixture::new();
    let mut w = f.writer(
        "a",
        &["frequency", "imag(frequency)", "real(v(a))", "imag(v(b))"],
    );
    w.row(&[1., 0., 2., 3.]).unwrap();
    w.finish().unwrap();
    let out = f.run(&["export", "a", "--format", "raw"]);
    assert_eq!(out.status.code(), Some(3), "{out:?}");
    assert!(out.stdout.is_empty());
}

#[test]
fn raw_round_trip_reads_each_plot_as_binary64() {
    let f = Fixture::new();
    let bits = [
        0,
        1 << 63,
        1,
        f64::MAX.to_bits(),
        f64::INFINITY.to_bits(),
        f64::NEG_INFINITY.to_bits(),
        0x7ff0000000000123,
        0xfff8000000000456,
    ];
    let mut w = f.writer("a", &["step", "time_s", "v(sig)", "i(src)"]);
    for step in [1., 2.] {
        w.start_run();
        for (i, &v) in bits.iter().enumerate() {
            w.row(&[step, i as f64, f64::from_bits(v), f64::from_bits(!v)])
                .unwrap();
        }
    }
    w.finish().unwrap();
    let mut raw = Cursor::new(f.success(&["export", "a", "--format", "raw"]));
    for run in 0..2 {
        let mut header = String::new();
        while !header.ends_with("Binary:\n") {
            assert!(raw.read_line(&mut header).unwrap() > 0);
        }
        assert!(header.contains(&format!("Title: XWF2 run {run}\n")));
        assert!(header.contains("Flags: real\nNo. Variables: 4\nNo. Points: 8\nVariables:\n\t0\ttime\ttime\n\t1\tsweep_step\tnotype\n\t2\tv(sig)\tvoltage\n\t3\ti(src)\tcurrent\n"));
        for (i, &v) in bits.iter().enumerate() {
            for word in [(i as f64).to_bits(), ((run + 1) as f64).to_bits(), v, !v] {
                let mut bytes = [0; 8];
                raw.read_exact(&mut bytes).unwrap();
                assert_eq!(u64::from_le_bytes(bytes), word);
            }
        }
    }
    assert_eq!(raw.position(), raw.get_ref().len() as u64);
}

#[test]
fn find_handles_pruned_subtrees_boundaries_plateaus_and_gaps() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "v(x)"]);
    // Five leaves, with a jump between two constant leaves.
    for i in 0..32770 {
        let v = match i {
            0..8192 => -1.,
            8192..16384 => 1.,
            16384..16390 => 0.,
            16390..32764 => -1.,
            32764 => f64::NAN,
            32765 => 1.,
            _ => -3.,
        };
        w.row(&[i as f64, v]).unwrap();
    }
    w.start_run();
    w.row(&[0., 1.]).unwrap();
    w.finish().unwrap();
    let args = ["find", "a", "--probe", "v(x)", "--cross", "0"];
    assert_eq!(
        f.success(&args),
        b"row,time_s,direction\n8192,8191.5,rise\n16384,16384,fall\n32766,32765.25,fall\n"
    );
    assert_eq!(
        f.success(&[&args[..], &["--start", "8192", "--end", "16383"]].concat()),
        b"row,time_s,direction\n"
    );
    assert_eq!(
        f.success(&[&args[..], &["--run", "1"]].concat()),
        b"row,time_s,direction\n"
    );
}

#[test]
fn diff_detects_one_ulp_at_the_correct_duplicate_timestamp() {
    let f = Fixture::new();
    let ulp = f64::from_bits(1f64.to_bits() + 1);
    for (name, value, final_time) in [("a", 1., 2.), ("b", ulp, 2.), ("c", ulp, 3.)] {
        let mut w = f.writer(name, &["time_s", "x"]);
        for (t, x) in [(0., -0.), (1., 1.), (1., value), (final_time, f64::NAN)] {
            w.row(&[t, x]).unwrap();
        }
        w.finish().unwrap();
    }
    let args = ["diff", "a", "b", "--probe", "x"];
    let exact = f.run(&args);
    assert!(!exact.status.success());
    let summary = String::from_utf8(exact.stdout).unwrap();
    let fields: Vec<&str> = summary.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(&fields[..3], &["x", "4", "1"]);
    assert_eq!(fields[3].parse::<f64>().unwrap(), f64::EPSILON);
    assert_eq!(fields[4].parse::<f64>().unwrap(), f64::EPSILON / 2.);
    assert_eq!(fields[5], "1");
    f.success(&[&args[..], &["--rtol", "1e-15"]].concat());
    assert_eq!(
        f.success(&["diff", "a", "a"]),
        b"probe,samples,mismatches,max_abs,rms,time_s\nx,4,0,0,0,\n"
    );
    let err = f.run(&["diff", "a", "c"]);
    assert!(!err.status.success());
    assert!(String::from_utf8(err.stderr)
        .unwrap()
        .contains("time grids differ"));
}

#[test]
fn diff_checks_every_run_and_requires_matching_run_counts() {
    let f = Fixture::new();
    for (name, values) in [("a", &[1., 2.][..]), ("b", &[1., 3.]), ("c", &[1.])] {
        let mut w = f.writer(name, &["time_s", "x"]);
        for value in values {
            w.start_run();
            w.row(&[0., *value]).unwrap();
        }
        w.finish().unwrap();
    }
    assert!(!f.run(&["diff", "a", "b"]).status.success());
    assert!(!f.run(&["diff", "a", "c"]).status.success());
    f.success(&["diff", "a", "b", "--run", "0"]);
    f.writer("empty", &["time_s", "x"]).finish().unwrap();
    assert!(!f.run(&["diff", "empty", "empty"]).status.success());
}

#[test]
fn diff_extreme_opposite_values_can_have_finite_rms() {
    let f = Fixture::new();
    for (name, x) in [("a", 1e308), ("b", -1e308)] {
        let mut w = f.writer(name, &["time_s", "x"]);
        for i in 0..4 {
            w.row(&[f64::from(i), if i == 0 { x } else { 0. }]).unwrap();
        }
        w.finish().unwrap();
    }
    let csv = String::from_utf8(f.success(&["diff", "a", "b", "--rtol", "2"])).unwrap();
    let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(fields[3], "inf");
    assert_eq!(fields[4].parse::<f64>().unwrap(), 1e308);
    let run = f.run(&["diff", "a", "b", "--start", "10"]);
    assert!(!run.status.success() && String::from_utf8_lossy(&run.stderr).contains("empty"));
}

impl Fixture {
    fn diff_json(&self, args: &[&str], code: i32) -> json::Json {
        let out = self.run(&[&["diff"][..], args, &["--json"]].concat());
        assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
        let json::Json::Object(mut report) = json::parse(std::str::from_utf8(&out.stdout).unwrap())
        else {
            panic!("missing diff report")
        };
        assert_eq!(report["schema"].string(), "zams.result/3");
        assert_eq!(report["exit_code"].number(), f64::from(code));
        report.remove("summary").unwrap()
    }

    fn trace(&self, name: &str, samples: &[[f64; 2]]) {
        let mut w = self.writer(name, &["time_s", "v(x)"]);
        for row in samples {
            w.row(row).unwrap();
        }
        w.finish().unwrap();
    }
}

#[test]
fn aligned_diff_on_accepted_rc_grids_discriminates_five_picoseconds() {
    let f = Fixture::new();
    let simulate = |name: &str, delay: u32, maxstep: u32, threads: &str| {
        // The RC load controls adaptive stepping. Its PWL driver gives an
        // exact independent edge time even on two different accepted grids.
        let deck = format!(
            "RC edge\nVdrive in 0 PWL(0 0 {delay}p 0 {}p 1 300p 1)\n\
             R1 in out 1k\nC1 out 0 15f\n.tran 1p 300p 0 {maxstep}p\n\
             .meas tran arrival WHEN v(in)=0.5 rise=1\n.end\n",
            delay + 20
        );
        let netlist = format!("{name}.sp");
        fs::write(f.0.join(&netlist), deck).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "sim",
                "--netlist",
                &netlist,
                "--probe",
                "v(in),v(out)",
                "--wave-grid",
                "accepted",
                "--wave-out",
                name,
                "--threads",
                threads,
                "--json",
            ])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let hit = report["runs"].array()[0]["measurements"]["arrival"].number();
        assert!((hit - f64::from(delay + 10) * 1e-12).abs() < 1e-24);
        hit
    };
    let original = simulate("a.zwf", 100, 7, "1");
    assert_eq!(original, simulate("a4.zwf", 100, 7, "4"));
    f.success(&["diff", "a.zwf", "a4.zwf"]);
    simulate("b.zwf", 100, 11, "4");
    let shifted = simulate("c.zwf", 105, 11, "4");
    let strict = f.run(&["diff", "a.zwf", "b.zwf", "--probe", "v(in)"]);
    assert_eq!(strict.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&strict.stderr).contains("time grids differ"));
    let same = f.diff_json(&["a.zwf", "b.zwf", "--align", "--atol", "50u"], 0);
    let load = &same["probes"].array()[1];
    assert_eq!(load["probe"].string(), "v(out)");
    assert!(load["max_abs_err"].number() < 50e-6);
    assert!(load["rms_err"].number() < 10e-6);
    let probe = &same["probes"].array()[0];
    assert!(probe["aligned_points"].number() > 2.);
    assert!(probe["max_abs_err"].number() < 1e-14);
    assert!(probe["rms_err"].number() < 1e-14);
    assert!(probe["crossing_delta_s"].number() < 1e-24);
    for (tol, seconds, code) in [("10p", 1e-11, 0), ("1p", 1e-12, 1)] {
        let result = f.diff_json(
            &[
                "a.zwf", "c.zwf", "--probe", "v(in)", "--align", "--ttol", tol, "--cross", "500m",
            ],
            code,
        );
        assert_eq!(result["ttol_s"].number(), seconds);
        let load = f.diff_json(
            &[
                "a.zwf", "c.zwf", "--probe", "v(out)", "--ttol", tol, "--atol", "10u", "--cross",
                "500m",
            ],
            code,
        );
        let load_edge = &load["probes"].array()[0];
        assert!((load_edge["crossing_delta_s"].number() - 5e-12).abs() < 1e-15);
        assert_eq!(load_edge["mismatches"].number() > 0., code == 1);
        let edge = &result["probes"].array()[0];
        let delta = edge["crossing_delta_s"].number();
        assert_eq!(delta, shifted - original);
        assert!((delta - 5e-12).abs() < 1e-24);
        assert_eq!(edge["crossings_left"].number(), 1.);
        assert_eq!(edge["crossings_right"].number(), 1.);
        assert_eq!(
            matches!(edge["timing_mismatch"], json::Json::True),
            code == 1
        );
        assert_eq!(edge["mismatches"].number() > 0., code == 1);
        if code == 0 {
            assert_eq!(edge["max_abs_err"].number(), 0.);
        } else {
            assert!((edge["max_abs_err"].number() - 0.2).abs() < 1e-12);
        }
    }
}

#[test]
fn issue_1892_aligned_diff_accepts_absent_steps_only_in_sweep_columns() {
    let f = Fixture::new();
    fs::write(
        f.0.join("alter.sp"),
        "step in one case\n.param k=1\nV1 x 0 PULSE(0 {k} 1n 1n 1n 5n 20n)\n\
         R1 x y 1k\nC1 y 0 1p\n.tran 0.1n 10n\n.alter\n.step param k list 2 3\n.end\n",
    )
    .unwrap();
    for (threads, file) in [("1", "one.zwf"), ("4", "four.zwf")] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .env("RAYON_NUM_THREADS", threads)
            .args(["alter.sp", "--threads", threads, "-o", file])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
    }
    assert_eq!(
        fs::read(f.0.join("one.zwf")).unwrap(),
        fs::read(f.0.join("four.zwf")).unwrap()
    );
    for flags in [&["--align"][..], &["--ttol", "1p"]] {
        let report = f.diff_json(&[&["one.zwf", "four.zwf"][..], flags].concat(), 0);
        let probes = report["probes"].array();
        assert!(probes.iter().any(|p| p["probe"].string() == "k"));
        assert!(probes.iter().all(|p| p["mismatches"].number() == 0.));
    }

    for (name, steps) in [
        ("blank", [f64::NAN; 2]),
        ("set", [2.; 2]),
        ("partial", [f64::NAN, 2.]),
    ] {
        let mut w = f.writer(name, &["alter", "k", "time_s", "v(x)"]);
        w.row(&[0., steps[0], 0., 0.]).unwrap();
        w.row(&[0., steps[1], 1., 1.]).unwrap();
        w.finish().unwrap();
    }
    let report = f.diff_json(&["blank", "set", "--ttol", "1"], 1);
    assert_eq!(report["probes"].array()[1]["mismatches"].number(), 2.);
    f.trace("bad", &[[0., f64::NAN], [1., f64::NAN]]);
    for file in ["partial", "bad"] {
        let out = f.run(&["diff", file, file, "--align"]);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("non-finite sample"));
    }
}

#[test]
fn aligned_diff_interpolates_clipped_union_and_searches_continuous_windows() {
    let f = Fixture::new();
    f.trace("a", &[[0., 0.], [2., 2.], [4., 4.]]);
    f.trace("b", &[[1., 1.], [3., 3.], [5., 5.]]);
    for (lo, hi, n) in [("0", "5", 4.), ("1.5", "3.5", 4.), ("2.25", "2.75", 2.)] {
        let report = f.diff_json(&["a", "b", "--align", "--start", lo, "--end", hi], 0);
        let probe = &report["probes"].array()[0];
        assert_eq!(probe["aligned_points"].number(), n);
        assert_eq!(probe["max_abs_err"].number(), 0.);
        assert_eq!(probe["crossing_delta_s"].number(), 0.);
    }
    // A flat top slides by one second. A match at an interpolated window
    // cut must succeed even if there is no recorded sample there.
    f.trace("c", &[[0., 0.], [1., 1.], [2., 2.], [5., 2.]]);
    f.trace("d", &[[0., 0.], [1., 0.], [3., 2.], [5., 2.]]);
    let csv = f.success(&["diff", "c", "d", "--ttol", "1"]);
    assert_eq!(String::from_utf8(csv).unwrap(),
        "probe,aligned_points,mismatches,max_abs_err,max_rel_err,rms_err,worst_time,ttol_s,crossings_left,crossings_right,crossing_delta_s,timing_mismatch\nv(x),5,0,0,0,0,,1,1,1,1,false\n");
    let report = f.diff_json(&["c", "d", "--ttol", "0.5", "--atol", "2"], 1);
    let probe = &report["probes"].array()[0];
    assert_eq!(probe["mismatches"].number(), 0.);
    assert!(matches!(probe["timing_mismatch"], json::Json::True));
}

#[test]
fn aligned_diff_retains_amplitude_and_unmatched_edges_in_either_direction() {
    let f = Fixture::new();
    f.trace("a", &[[0., 0.], [1., 1.], [2., 0.]]);
    f.trace("b", &[[0., 0.], [0.5, 0.], [1., 2.], [1.5, 0.], [2., 0.]]);
    for (a, b) in [("a", "b"), ("b", "a")] {
        let report = f.diff_json(&[a, b, "--align", "--ttol", "2", "--cross", "0.5"], 1);
        let probe = &report["probes"].array()[0];
        assert_eq!(probe["mismatches"].number(), 1.);
        assert_eq!(probe["max_abs_err"].number(), 1.);
        assert_eq!(probe["max_rel_err"].number(), 0.5);
        assert_eq!(probe["rms_err"].number(), 0.2_f64.sqrt());
        assert_eq!(probe["worst_time"].number(), 1.);
        assert!(matches!(probe["timing_mismatch"], json::Json::False));
        f.success(&[
            "diff", a, b, "--ttol", "2", "--cross", "0.5", "--rtol", "0.5",
        ]);
    }
    // The automatic level is 1 V. The first pulse only touches it. The
    // second arrives twice, so amplitude tolerance alone cannot pass it.
    let hit = f.diff_json(&["a", "b", "--ttol", "2", "--rtol", "0.5"], 1);
    let probe = &hit["probes"].array()[0];
    assert_eq!(probe["mismatches"].number(), 0.);
    assert_eq!(probe["crossings_left"].number(), 1.);
    assert_eq!(probe["crossings_right"].number(), 2.);
    assert!(matches!(probe["timing_mismatch"], json::Json::True));
    f.trace("flat", &[[0., 0.], [2., 0.]]);
    let report = f.diff_json(&["flat", "a", "--ttol", "2", "--atol", "1"], 1);
    let probe = &report["probes"].array()[0];
    assert!(matches!(probe["crossing_delta_s"], json::Json::Null));
    assert!(matches!(probe["timing_mismatch"], json::Json::True));
    let report = f.diff_json(&["flat", "flat", "--align"], 0);
    assert!(matches!(
        report["probes"].array()[0]["crossing_delta_s"],
        json::Json::Null
    ));
}

#[test]
fn aligned_diff_ignores_roundoff_only_for_automatic_crossings() {
    let f = Fixture::new();
    let bias = 0.600272_f64;
    let ripple = 4. * (bias.next_up() - bias);
    for (name, initial, delta) in [("a", 0., ripple), ("b", bias, 0.)] {
        let mut w = f.writer(name, &["time_s", "v(clk)", "v(ref)"]);
        for row in [
            [0., 0., initial],
            [1., 0., bias],
            [2., 1e-12, bias + delta],
            [3., 0., bias],
        ] {
            w.row(&row).unwrap();
        }
        w.finish().unwrap();
    }
    // The bias is quiet over the overlap, including the first knot.
    // The small clock still has two real edges despite the loose --atol.
    let args = ["a", "b", "--start", "1", "--ttol", "20p"];
    let report = f.diff_json(&[&args[..], &["--atol", "1m"]].concat(), 0);
    let probes = report["probes"].array();
    for key in ["crossings_left", "crossings_right"] {
        assert_eq!(probes[0][key].number(), 2.);
        assert_eq!(probes[1][key].number(), 0.);
    }
    assert_eq!(probes[1]["max_abs_err"].number(), ripple);
    assert!(matches!(probes[1]["timing_mismatch"], json::Json::False));

    // Zero amplitude tolerance still detects the ripple. A requested
    // threshold still sees the arrival at the inclusive window boundary.
    let strict = f.diff_json(&args, 1);
    assert_eq!(strict["probes"].array()[1]["mismatches"].number(), 1.);
    let fixed = f.diff_json(
        &[&args[..], &["--atol", "1m", "--cross", "0.600272"]].concat(),
        1,
    );
    let reference = &fixed["probes"].array()[1];
    assert_eq!(reference["crossings_left"].number(), 1.);
    assert!(matches!(reference["timing_mismatch"], json::Json::True));
}

#[test]
fn aligned_diff_pairs_only_like_directions_within_the_selected_run() {
    let f = Fixture::new();
    for (name, sign) in [("a", 1.), ("b", -1.)] {
        let mut w = f.writer(name, &["time_s", "v(x)"]);
        for slope in [1., sign, -sign] {
            w.start_run();
            w.row(&[0., -slope]).unwrap();
            w.row(&[1., slope]).unwrap();
        }
        w.finish().unwrap();
    }
    let report = f.diff_json(&["a", "b", "--ttol", "1"], 1);
    let probe = &report["probes"].array()[0];
    assert_eq!(probe["aligned_points"].number(), 6.);
    assert_eq!(probe["mismatches"].number(), 0.);
    assert_eq!(probe["crossings_left"].number(), 3.);
    assert_eq!(probe["crossings_right"].number(), 3.);
    assert!(matches!(probe["crossing_delta_s"], json::Json::Null));
    assert!(matches!(probe["timing_mismatch"], json::Json::True));
    let report = f.diff_json(&["a", "b", "--ttol", "0", "--run", "0"], 0);
    let probe = &report["probes"].array()[0];
    assert_eq!(probe["aligned_points"].number(), 2.);
    assert_eq!(probe["crossing_delta_s"].number(), 0.);
}

#[test]
fn find_meas_and_aligned_diff_share_an_underflowing_interpolation_weight() {
    let f = Fixture::new();
    // The true weight is about 1e-600, but the hit at 1e-300 is representable.
    f.trace("a", &[[0., -1e-300], [1e300, 1e300]]);
    f.trace("b", &[[0., -2e-300], [1e300, 1e300]]);
    let time = |name| {
        let find = f.success(&["find", name, "--probe", "v(x)", "--cross", "0"]);
        let find = std::str::from_utf8(&find).unwrap().lines().nth(1).unwrap();
        let time: f64 = find.split(',').nth(1).unwrap().parse().unwrap();
        let meas = f.post(&["meas", name, "--meas", "tran edge when v(x)=0 rise=1"]);
        assert_eq!(time, meas["measurements"]["edge"].number());
        time
    };
    let (a, b) = (time("a"), time("b"));
    assert!(a > 0. && b > a);
    let report = f.diff_json(
        &["a", "b", "--align", "--cross", "0", "--atol", "1e-290"],
        0,
    );
    assert_eq!(
        report["probes"].array()[0]["crossing_delta_s"].number(),
        b - a
    );
}

#[test]
fn aligned_diff_preserves_both_sides_of_instantaneous_edges() {
    let f = Fixture::new();
    f.trace("a", &[[0., 0.], [1., 0.], [1., 1.], [3., 1.], [3., 0.]]);
    f.trace(
        "dense",
        &[
            [0., 0.],
            [0.5, 0.],
            [1., 0.],
            [1., 1.],
            [2., 1.],
            [3., 1.],
            [3., 0.],
        ],
    );
    for (a, b, points) in [("a", "a", 5.), ("a", "dense", 7.), ("dense", "a", 7.)] {
        let report = f.diff_json(&[a, b, "--align"], 0);
        assert_eq!(report["aligned_points"].number(), points);
        let probe = &report["probes"].array()[0];
        assert_eq!(probe["max_abs_err"].number(), 0.);
        assert_eq!(probe["crossings_left"].number(), 2.);
        assert_eq!(probe["crossings_right"].number(), 2.);
        assert_eq!(probe["crossing_delta_s"].number(), 0.);
    }

    // Both cuts are inclusive. A difference confined to either side
    // of a jump must survive alignment, even at the last timestamp.
    f.trace("edited", &[[1., 0.25], [1., 1.], [3., 1.], [3., 0.5]]);
    let report = f.diff_json(&["a", "edited", "--ttol", "0"], 1);
    let probe = &report["probes"].array()[0];
    assert_eq!(probe["aligned_points"].number(), 4.);
    assert_eq!(probe["mismatches"].number(), 2.);
    assert_eq!(probe["max_abs_err"].number(), 0.5);
    assert_eq!(probe["worst_time"].number(), 3.);
}

#[test]
fn aligned_diff_times_jumps_without_interpolating_across_them() {
    let f = Fixture::new();
    f.trace("a", &[[0., 0.], [1., 0.], [1., 1.], [3., 1.]]);
    f.trace("b", &[[0., 0.], [2., 0.], [2., 1.], [3., 1.]]);
    for (a, b) in [("a", "b"), ("b", "a")] {
        // The post-jump value is at the right cut of the first window
        // and the pre-jump value is at the left cut of the second.
        let report = f.diff_json(&[a, b, "--ttol", "1"], 0);
        let probe = &report["probes"].array()[0];
        assert_eq!(probe["aligned_points"].number(), 6.);
        assert_eq!(probe["max_abs_err"].number(), 0.);
        assert_eq!(probe["crossing_delta_s"].number(), 1.);
        let late = f.diff_json(&[a, b, "--ttol", "0.5", "--atol", "1"], 1);
        assert!(matches!(
            late["probes"].array()[0]["timing_mismatch"],
            json::Json::True
        ));
    }

    // Three rows at one time contain an intermediate voltage that the
    // single ideal jump never visits, even with a wide timing tolerance.
    f.trace(
        "extra",
        &[[0., 0.], [1., 0.], [1., 0.5], [1., 1.], [3., 1.]],
    );
    let report = f.diff_json(&["a", "extra", "--ttol", "2"], 1);
    let probe = &report["probes"].array()[0];
    assert_eq!(probe["aligned_points"].number(), 5.);
    assert_eq!(probe["mismatches"].number(), 1.);
    assert_eq!(probe["max_abs_err"].number(), 0.5);
    assert_eq!(probe["crossing_delta_s"].number(), 0.);
}

#[test]
fn aligned_diff_rejects_bad_tolerance_time_support_and_nonfinite_data() {
    let f = Fixture::new();
    f.trace("ok", &[[0., 0.], [1., 1.]]);
    for tol in ["-1p", "-1e-500", "NaN", "inf", "-inf", "1e308k", "10oops"] {
        let out = f.run(&["diff", "ok", "ok", "--align", "--ttol", tol]);
        assert_eq!(out.status.code(), Some(2), "{tol} {out:?}");
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("--ttol"));
    }
    for (samples, diagnostic) in [
        ([[0., 0.], [0., 1.]], "strictly increasing"),
        ([[1., 0.], [2., 1.]], "overlap"),
        ([[2., 0.], [3., 1.]], "overlap"),
        ([[0., 0.], [1., f64::NAN]], "non-finite"),
        ([[0., f64::INFINITY], [1., 1.]], "non-finite"),
    ] {
        f.trace("bad", &samples);
        let out = f.run(&["diff", "ok", "bad", "--align", "--ttol", "10"]);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(diagnostic),
            "{out:?}"
        );
    }
}

#[path = "../../../zams-solve/tests/support/json.rs"]
#[allow(dead_code)]
mod json;

impl Fixture {
    fn record_accepted(&self, deck: &str, probes: &str) -> json::Json {
        self.record_grid(deck, probes, "accepted")
    }

    fn record_grid(&self, deck: &str, probes: &str, grid: &str) -> json::Json {
        self.record_with_threads(deck, probes, grid, "1")
    }

    fn record_with_threads(
        &self,
        deck: &str,
        probes: &str,
        grid: &str,
        threads: &str,
    ) -> json::Json {
        fs::write(self.0.join("a.sp"), deck).unwrap();
        let sim = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .env("RAYON_NUM_THREADS", threads)
            .args([
                "sim",
                "--netlist",
                "a.sp",
                "--probe",
                probes,
                "--wave-out",
                "a.zwf",
                "--threads",
                threads,
                "--wave-grid",
                grid,
                "--json",
            ])
            .output()
            .unwrap();
        assert!(
            sim.status.success(),
            "{}",
            String::from_utf8_lossy(&sim.stderr)
        );
        fs::remove_file(self.0.join("a.sp")).unwrap();
        json::parse(std::str::from_utf8(&sim.stdout).unwrap())
    }

    /// Compare the complete round-trippable report, including signed zeros.
    fn post(&self, args: &[&str]) -> json::Json {
        self.post_exit(args, 0)
    }
    fn post_exit(&self, args: &[&str], code: i32) -> json::Json {
        let run = |args: &[&str]| {
            let output = self.run(args);
            assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
            output.stdout
        };
        let pruned = run(args);
        let mut scan = args.to_vec();
        scan.push("--no-prune");
        assert_eq!(pruned, run(&scan), "{args:?}");
        let report = json::parse(std::str::from_utf8(&pruned).unwrap());
        assert_eq!(report["schema_version"].number(), 1.);
        report
    }
}

#[test]
fn find_when_defaults_to_the_first_crossing_online_and_in_replay() {
    let f = Fixture::new();
    let card = ".meas tran captured FIND V(out) WHEN V(clk)=500m";
    let deck = format!(
        "capture
Vclk clk 0 PWL(0 1 1u 0 2u 1)
Vout out 0 PWL(0 2 2u 10)
.tran 0.3u 2u
{card}
.end"
    );
    let online = f.record_accepted(&deck, "v(out),v(clk)");
    let replay = f.post(&["meas", "a.zwf", "--meas", card]);
    for report in [&online["runs"].array()[0], &replay] {
        assert!((report["measurements"]["captured"].number() - 4.).abs() < 1e-12);
    }
}

#[test]
fn meas_binds_temper_to_the_selected_temperature_run() {
    let f = Fixture::new();
    f.record_accepted(
        "temperature sweep
V1 out 0 pwl(0 0 1 1)
R1 out 0 1k
.temp 25 85
.tran .01 1",
        "v(out)",
    );
    for (run, expected) in [("0", 0.25), ("1", 0.85)] {
        for name in ["temper", "TEMP"] {
            let card = format!("tran x find v(out) at={{{name}/100}}");
            let post = f.post(&["meas", "a.zwf", "--run", run, "--meas", &card]);
            assert!((post["measurements"]["x"].number() - expected).abs() < 1e-12);
        }
    }
    // An ordinary data column named temp is not a sweep coordinate.
    let mut w = f.writer("single", &["time_s", "temp", "v(out)"]);
    w.row(&[0., 85., 0.]).unwrap();
    w.row(&[1., 85., 1.]).unwrap();
    w.finish().unwrap();
    let post = f.post(&[
        "meas",
        "single",
        "--meas",
        "tran x find v(out) at={temper/100}",
    ]);
    assert_eq!(post["measurements"]["x"].number(), 0.27);
}

#[test]
fn measurement_units_and_clipped_edges_agree_online_and_in_replay() {
    let cards = [
        ("hit", "WHEN V(out)=1V RISE=1 TD=1e-9s", 1e-9),
        (
            "delay",
            "TRIG V(out) VAL=5e2mV RISE=1 TARG V(out) VAL=500MV FALL=1",
            4e-9,
        ),
        ("mean", "AVG V(out) FROM=500PS TO={4.5ns + 0s}", 1.4375),
        ("area", "INTEG V(out) FROM=5e-1NS TO=4500pS", 5.75e-9),
    ];
    let deck = "ramp with a flat top\nV1 out 0 PWL(0 0 2n 2 3n 2 5n 0)\n.tran 0.7n 5n\n";
    check_accepted_measurements(deck, "v(out)", &cards);
}

fn check_accepted_measurements(deck: &str, probes: &str, cards: &[(&str, &str, f64)]) {
    let f = Fixture::new();
    let mut deck = deck.to_owned();
    for &(name, op, _) in cards {
        deck.push_str(&format!(".meas tran {name} {op}\n"));
    }
    let online = f.record_accepted(&deck, probes);
    let online = &online["runs"].array()[0];
    for &(name, op, expected) in cards {
        let card = format!(".measure tran {name} {op}");
        let replay = f.post(&["meas", "a.zwf", "--meas", &card]);
        let value = online["measurements"][name].number();
        assert!((value / expected - 1.).abs() < 1e-12, "{card}: {value}");
        assert_eq!(
            value.to_bits(),
            replay["measurements"][name].number().to_bits()
        );
    }
}

#[test]
fn trap_current_integrals_clip_the_outgoing_pwl_ramp() {
    let deck = "Across two ramps
V1 hi 0 PWL(0 0 1u 1 2u 1)
V2 lo 0 PWL(0 0 2u 2)
R1 hi mid 1k
R2 mid lo 1k
C1 hi 0 1p
.tran 10n 1.02u 0 100n\n";
    // C1 stops drawing current at 1 us. The divider current then ramps
    // from 2.5 to 10 uA over the clipped 15 ns window.
    let cards = [
        ("q1", "integ i(v1) from=1.005u to=1.02u", 93.75e-15),
        ("q2", "integ i(v2) from=1.005u to=1.02u", -93.75e-15),
        ("mean", "avg i(v1) from=1.005u to=1.02u", 6.25e-6),
    ];
    check_accepted_measurements(deck, "i(v1),i(v2)", &cards);
}

#[test]
fn measurement_rejects_malformed_suffixes_including_in_expressions() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(a)"]);
    w.row(&[0., 0.]).unwrap();
    w.row(&[1., 1.]).unwrap();
    w.finish().unwrap();
    for op in [
        "when v(a)=500mVV",
        "trig at=1nonsense targ at=1",
        "avg v(a) from={1nSfoo + 0} to=1",
        "integ v(a) to=1e-n",
    ] {
        let card = format!("tran m {op}");
        let result = f.run(&["meas", "wave", "--meas", &card]);
        assert!(!result.status.success(), "{card}");
        assert!(!String::from_utf8_lossy(&result.stderr).contains("did not resolve"));
    }
}

#[test]
fn offline_matches_online_measurements_on_accepted_endpoints() {
    let f = Fixture::new();
    let cards = [
        "tran trajectory find v(out,ref) at={123u + .45u}",
        "tran slope deriv v(out) at=555.55u",
        "tran crossing when v(out)=0.25 rise=last td=1m",
        "tran edge_slope deriv i(vin) when v(out)=0 fall=2",
        "tran delay trig v(out) val=0.2 rise=1 targ v(out) val=-0.2 fall=2",
        "tran clock trig at=0 targ at=1.25m",
        "tran minimum min v(out) from=1.33u to=2.4m",
        "tran maximum max v(out) from=99u to=888u",
        "tran average avg i(vin) from=33.333u to=2.4m",
        "tran energy integ v(out,ref) from=13u to={1.75m * cos(2*pi)}",
        "tran rms rms v(0,out)",
    ];
    let mut deck = String::from("measurement grid\nVin out 0 sin(0 1 1k)\nVref ref 0 1.3\nRload out 0 1k\n.tran 125u 2.5m\n");
    for card in cards {
        deck.push_str(&format!(".meas {card}\n"));
    }
    deck.push_str(".end\n");
    let online = f.record_accepted(&deck, "v(out),v(ref),i(vin)");
    let online = &online["runs"].array()[0];
    for card in cards {
        let name = card.split_whitespace().nth(1).unwrap();
        let post = f.post(&["meas", "a.zwf", "--meas", &format!(".meas {card}")]);
        assert_eq!(
            post["measurements"][name].number().to_bits(),
            online["measurements"][name].number().to_bits(),
            "{card}"
        );
    }
}

#[test]
fn nonlinear_power_replays_products_of_linear_terminals() {
    // Two equal print intervals give 13/12 of the exact energy. On the
    // accepted grid, current curvature drives the error below RELTOL.
    let coarse = power_replay_ratio("print");
    let refined = power_replay_ratio("accepted");
    assert!((coarse - 13. / 12.).abs() < 1e-14, "{coarse}");
    assert!((refined - 1.).abs() < 1e-4, "{refined}");
}

fn power_replay_ratio(grid: &str) -> f64 {
    let f = Fixture::new();
    let deck = "ramp with quadratic load
V1 in 0 PWL(0 0 1u 1)
Bload in 0 I=1m*v(in)^2
.tran 500n 1u 0 500n
.meas tran energy integ p(in,v1)
.meas tran power avg p(in,v1)
.end";
    let online = f.record_grid(deck, "v(in),i(v1)", grid);
    let online = &online["runs"].array()[0];
    let csv = String::from_utf8(f.success(&["export", "a.zwf", "--format", "csv"])).unwrap();
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some("time_s,v(in),i(v1)"));
    let rows: Vec<[f64; 3]> = lines
        .map(|line| {
            let mut fields = line.split(',');
            std::array::from_fn(|_| fields.next().unwrap().parse().unwrap())
        })
        .collect();
    // Integrate -V*I in closed form with independent linear V and I on each segment.
    let replay_energy: f64 = rows
        .windows(2)
        .map(|w| {
            let [t0, v0, i0] = w[0];
            let [t1, v1, i1] = w[1];
            -(t1 - t0) * (v0 * (2. * i0 + i1) + v1 * (i0 + 2. * i1)) / 6.
        })
        .sum();
    let analytic = 1e-3 * 1e-6 / 4.; // P(t) = 1 mW * (t / 1 us)^3
    for (name, op, divisor) in [("energy", "integ", 1.), ("power", "avg", 1e-6)] {
        let card = format!("tran {name} {op} p(in,v1)");
        let post = f.post(&["meas", "a.zwf", "--meas", &card]);
        assert!((online["measurements"][name].number() * divisor / analytic - 1.).abs() < 1e-12);
        assert!((post["measurements"][name].number() * divisor / replay_energy - 1.).abs() < 1e-14);
    }
    replay_energy / analytic
}

#[test]
fn issue_395_deriv_at_keeps_the_incoming_block_one_ulp_below_at() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)"]);
    // The ramp ends on the last row of the first XWF2 block. Pruning
    // must retain that block even when AT falls just inside the next one.
    for i in 0..8192 {
        w.row(&[i as f64, i as f64]).unwrap();
    }
    w.row(&[8192., 8191.]).unwrap();
    w.finish().unwrap();
    let at = 8191_f64.next_up();
    for (time, expected) in [(at, 1.), (at.next_up(), 0.)] {
        let card = format!("tran slope deriv v(out) at={time}");
        let result = f.post(&["meas", "wave", "--meas", &card]);
        assert_eq!(result["measurements"]["slope"].number(), expected);
    }
}

#[test]
fn derivative_replay_snaps_a_smooth_zero_across_recording_blocks() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)"]);
    for i in 0..8191 {
        w.row(&[i as f64, i as f64 - 8191.]).unwrap();
    }
    w.row(&[8191., -f64::EPSILON]).unwrap();
    w.row(&[8191., 0.]).unwrap();
    w.row(&[8192., 2.]).unwrap();
    w.finish().unwrap();
    for clause in ["at=8191", "when v(out)=0"] {
        let card = format!("tran slope deriv v(out) {clause}");
        let result = f.post(&["meas", "wave", "--meas", &card]);
        assert_eq!(result["measurements"]["slope"].number(), 1.);
    }
}

#[test]
fn derivative_replay_keeps_the_steep_edge_before_a_pruned_block_boundary() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)"]);
    let td = 1e-6_f64;
    for i in 0..8190 {
        w.row(&[i as f64 * 1e-10, 0.]).unwrap();
    }
    w.row(&[td - 0.5e-9, 0.]).unwrap();
    // The incoming limit ends the first block just below the trigger.
    let edge = |t: f64| 2.5 + 5e9 * (t - td);
    w.row(&[td, edge(td.next_down())]).unwrap();
    w.row(&[td, 2.5]).unwrap();
    w.finish().unwrap();
    let card = "tran slope deriv v(out) when v(out)=2.5";
    let result = f.post(&["meas", "wave", "--meas", card]);
    assert!((result["measurements"]["slope"].number() / 5e9 - 1.).abs() < 1e-12);
}

#[test]
fn sampled_peaks_and_edges_across_pruned_subtrees() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(p)", "v(n)"]);
    w.row(&[99999., -1000., 0.]).unwrap();
    w.start_run();
    // Non-power-of-two tree, partial end blocks, two arrivals precisely on
    // storage boundaries and an equal-magnitude negative peak later.
    let boundary = 8192 * 3 - 1;
    for i in 0..8192 * 8 + 13 {
        let v = if i < boundary {
            -1.
        } else if i < boundary + 8192 * 3 {
            5.
        } else {
            -5.
        };
        w.row(&[i as f64, v + 1., 1.]).unwrap();
    }
    w.finish().unwrap();
    let report = f.post(&[
        "soa", "wave", "--probe", "v(p,n)", "--limit", "5", "--run", "1",
    ]);
    assert!(matches!(report["sampled_grid"], json::Json::True));
    assert!(matches!(report["violated"], json::Json::False));
    assert_eq!(report["value"].number(), 5.);
    assert_eq!(report["time_s"].number(), boundary as f64);
    for (op, expected) in [
        ("when v(p,n)=0 rise=1", boundary as f64 - 1. + 1. / 6.),
        (
            "when v(p,n)=0 cross=last",
            (boundary + 8192 * 3) as f64 - 0.5,
        ),
        (
            "trig v(p,n) val=0 rise=1 targ at=17.5",
            17.5 - (boundary as f64 - 1. + 1. / 6.),
        ),
        ("avg v(p,n) from=53000.25 to=60000.75", -5.),
    ] {
        let value = f.post(&[
            "meas",
            "wave",
            "--meas",
            &format!("tran m {op}"),
            "--run",
            "1",
        ]);
        assert_eq!(
            value["measurements"]["m"].number().to_bits(),
            expected.to_bits()
        );
    }
    assert!(!f
        .run(&[
            "meas",
            "wave",
            "--run",
            "1",
            "--start",
            &boundary.to_string(),
            "--meas",
            "tran m when v(p,n)=0 rise=1"
        ])
        .status
        .success());
}

#[test]
fn four_rejects_a_missing_fundamental_in_a_recorded_second_harmonic() {
    let f = Fixture::new();
    f.record_grid(
        "second harmonic
V1 out 0 sin(0 1 2k)
R1 out 0 1k
.tran 100n 2m",
        "v(out)",
        "print",
    );
    let args = ["four", "a.zwf", "--probe", "v(out)", "--fundamental", "1k"];
    for extra in [&[][..], &["--no-prune"]] {
        let run = f.run(&[&args[..], extra].concat());
        assert!(!run.status.success() && run.stdout.is_empty());
        assert!(String::from_utf8_lossy(&run.stderr).contains("zero fundamental"));
    }
}

#[test]
fn four_distinguishes_accepted_grid_leakage_from_a_weak_tone() {
    let f = Fixture::new();
    for tone in ["0", "1n", "1u"] {
        let deck = format!(
            "doubler
V1 a 0 SIN(0 1 10k)
V2 c 0 SIN(0 {tone} 10k)
B1 b 0 V=v(a)*v(a)+v(c)
R1 b 0 1k
.tran 1u 500u
.four 10k v(b)
.end"
        );
        let run = |threads: &str| {
            let sim = f.record_with_threads(&deck, "v(b)", "accepted", threads);
            let out = f.run(&[
                "four",
                "a.zwf",
                "--probe",
                "v(b)",
                "--fundamental",
                "10k",
                "--harmonics",
                "2",
            ]);
            if tone == "0" {
                let four = &sim["runs"].array()[0]["four"].array()[0];
                assert!(matches!(four["thd_percent"], json::Json::Null));
            }
            if tone != "1u" {
                assert_eq!(out.status.code(), Some(3), "{out:?}");
                assert!(out.stdout.is_empty());
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(err.contains("undefined THD"), "{err}");
                if tone == "1n" {
                    assert!(err.contains("interpolation error"), "{err}");
                }
            } else {
                assert!(out.status.success(), "{out:?}");
                let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
                assert!((doc["harmonics"].array()[1]["amplitude"].number() - 1e-6).abs() < 1e-11);
                assert!((doc["thd_percent"].number() / 5e7 - 1.).abs() < 1e-5);
            }
            (out.stdout, out.stderr, fs::read(f.0.join("a.zwf")).unwrap())
        };
        assert_eq!(run("1"), run("4"));
    }
}

#[test]
fn four_keeps_sharp_edges_next_to_long_plateaus() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)"]);
    for i in 0..=100 {
        let t = f64::from(i) / 100.;
        let y = f64::from(i > 0 && i <= 50);
        w.row(&[t, y]).unwrap();
        if i == 0 || i == 50 {
            w.row(&[t + 1e-8, 1. - y]).unwrap();
        }
    }
    w.finish().unwrap();
    let doc = f.post(&["four", "wave", "--probe", "v(out)", "--fundamental", "1"]);
    assert!(
        (doc["harmonics"].array()[1]["amplitude"].number() - std::f64::consts::FRAC_2_PI).abs()
            < 1e-12
    );
}

#[test]
fn four_keeps_a_coarsely_sampled_trapezoid() {
    let f = Fixture::new();
    f.trace(
        "wave",
        &[[0., 0.], [0.1, 1.], [0.5, 1.], [0.6, 0.], [1., 0.]],
    );
    let doc = f.post(&[
        "four",
        "wave",
        "--probe",
        "v(x)",
        "--fundamental",
        "1",
        "--harmonics",
        "1",
    ]);
    // Ramps of width 0.1 attenuate the square wave by sinc(pi / 10).
    let z = std::f64::consts::PI / 10.;
    let expected = std::f64::consts::FRAC_2_PI * z.sin() / z;
    assert!((doc["harmonics"].array()[1]["amplitude"].number() - expected).abs() < 1e-12);
}

#[test]
fn four_keeps_a_weak_tone_when_the_window_starts_just_before_a_sample() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)", "v(sine)"]);
    for i in 0..=200 {
        let t = f64::from(i) / 100.;
        let phase = std::f64::consts::TAU * t;
        let tone = 1e-6 * phase.sin();
        w.row(&[
            t,
            0.5 - 0.5 * (2. * phase).cos() + tone,
            0.5 * (2. * phase).sin() + tone,
        ])
        .unwrap();
    }
    w.finish().unwrap();
    for (probe, hz) in [
        ("v(out)", "1"),
        ("v(out)", "0.999999999"),
        ("v(out)", "1.000000001"),
        // The sine changes curvature across the leading chord. Keep the
        // frequency offsets small enough to isolate the window boundary.
        ("v(sine)", "1"),
        ("v(sine)", "0.999999999999"),
        ("v(sine)", "1.000000000001"),
    ] {
        let doc = f.post(&["four", "wave", "--probe", probe, "--fundamental", hz]);
        // Linear interpolation on this grid attenuates the second harmonic
        // by about 0.13% and the fundamental by about 0.03%.
        assert!((doc["harmonics"].array()[1]["amplitude"].number() - 1e-6).abs() < 5e-10);
        assert!((doc["thd_percent"].number() / 5e7 - 1.).abs() < 0.002);
    }
}

#[test]
fn four_keeps_a_resolved_small_fundamental_beside_a_large_harmonic() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)"]);
    for i in 0..=1024 {
        let t = f64::from(i) / 1024.;
        let phase = std::f64::consts::TAU * t;
        w.row(&[t, (2. * phase).sin() + 1e-10 * phase.sin()])
            .unwrap();
    }
    w.finish().unwrap();
    let report = f.post(&["four", "wave", "--probe", "v(out)", "--fundamental", "1"]);
    assert!((report["thd_percent"].number() / 1e12 - 1.).abs() < 1e-4);
}

#[test]
fn four_integrates_irregular_linear_segments_and_clips_the_final_period() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "signal"]);
    // Early history lies outside the Fourier window. The final second is a
    // symmetric triangle of amplitude 1, with its positive peak at phase 1/4.
    for i in 0..25000 {
        w.row(&[i as f64 / 30000., 10.]).unwrap();
    }
    let mut last = (0.875, 9.5);
    for (t, y) in [
        last,
        (1.125, 10.5),
        (1.25, 11.),
        (1.37, 10.52),
        (1.75, 9.),
        (1.75, 9.),
        (2., 10.),
    ] {
        for i in 1..=4 {
            let u = f64::from(i) / 4.;
            w.row(&[last.0 + (t - last.0) * u, last.1 + (y - last.1) * u])
                .unwrap();
        }
        last = (t, y);
    }
    w.finish().unwrap();
    let report = f.post(&[
        "four",
        "wave",
        "--probe",
        "signal",
        "--fundamental",
        "1",
        "--harmonics",
        "3",
    ]);
    let bins = report["harmonics"].array();
    let fundamental = 8. / std::f64::consts::PI.powi(2);
    for (k, expected) in [10., fundamental, 0., fundamental / 9.]
        .into_iter()
        .enumerate()
    {
        assert!((bins[k]["amplitude"].number() - expected).abs() < 1e-13);
    }
    assert!((bins[1]["phase_deg"].number() + 90.).abs() < 1e-12);
    assert!((report["thd_percent"].number() - 100. / 9.).abs() < 1e-12);
    for (flag, value) in [("--harmonics", "0"), ("--start", "1.1")] {
        assert!(!f
            .run(&[
                "four",
                "wave",
                "--probe",
                "signal",
                "--fundamental",
                "1",
                flag,
                value
            ])
            .status
            .success());
    }
}

#[test]
fn post_pruning_skips_payload_io() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)"]);
    const BLOCK: usize = 8192;
    for i in 0..8 * BLOCK {
        let value = match i {
            0 => -10.,
            i if i >= 7 * BLOCK => (i % 100) as f64 / 100.,
            _ => -1.,
        };
        w.row(&[i as f64, value]).unwrap();
    }
    w.finish().unwrap();
    // Break only the payload checksum of the fourth signal block. The index
    // remains valid, so reading this payload is observable even on a warm cache.
    let path = f.0.join("wave");
    let mut bytes = fs::read(&path).unwrap();
    let footer = bytes.len() - 32;
    let tree = u64::from_le_bytes(bytes[footer..footer + 8].try_into().unwrap()) as usize;
    let leaf_entry = tree + 36 * (15 + 10);
    let offset = u64::from_le_bytes(bytes[leaf_entry..leaf_entry + 8].try_into().unwrap()) as usize;
    bytes[offset + 1] ^= 1;
    fs::write(path, bytes).unwrap();
    for args in [
        vec![
            "eye",
            "wave",
            "--probe",
            "v(out)",
            "--ui",
            "2",
            "--threshold",
            "-0.5",
        ],
        vec!["soa", "wave", "--probe", "v(out)", "--limit", "9"],
        vec!["meas", "wave", "--meas", "tran hit when v(out)=0.5 rise=1"],
        vec!["meas", "wave", "--meas", "tran trough min v(out)"],
        vec!["four", "wave", "--probe", "v(out)", "--fundamental", "0.01"],
    ] {
        assert_eq!(
            f.run(&args).status.code(),
            Some(i32::from(args[0] == "soa"))
        );
        let mut scan = args.clone();
        scan.push("--no-prune");
        assert!(!f.run(&scan).status.success(), "{args:?}");
    }
}

#[test]
fn extrema_preserve_sampled_endpoints() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(out)"]);
    for i in 0..5 * 8192 {
        let value = if i == 0 {
            0.5
        } else if i < 4 * 8192 {
            1e16
        } else {
            1.
        };
        w.row(&[i as f64, value]).unwrap();
    }
    w.finish().unwrap();
    // The falling segment ends at 1. The first sample remains the true minimum.
    let result = f.post(&["meas", "wave", "--meas", "tran trough min v(out)"]);
    assert_eq!(
        result["measurements"]["trough"].number().to_bits(),
        0.5_f64.to_bits()
    );
}

#[test]
fn find_preserves_extreme_endpoints_and_interpolates_opposite_signs() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(x)"]);
    w.row(&[0., f64::MAX]).unwrap();
    w.row(&[1., -f64::MAX]).unwrap();
    w.row(&[2., -1.]).unwrap();
    w.finish().unwrap();
    for (at, expected) in [(0., f64::MAX), (0.5, 0.), (1., -f64::MAX), (2., -1.)] {
        let r = f.post(&[
            "meas",
            "wave",
            "--meas",
            &format!("tran x find v(x) at={at}"),
        ]);
        assert_eq!(r["measurements"]["x"].number(), expected);
    }
    let crossing = f.post(&["meas", "wave", "--meas", "tran edge when v(x)=0 fall=1"]);
    assert_eq!(crossing["measurements"]["edge"].number(), 0.5);
}

#[test]
fn soa_checks_every_selected_sample_for_nonfinite_values() {
    let f = Fixture::new();
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut w = f.writer("wave", &["time_s", "v(x)"]);
        for i in 0..(4 * 8192) {
            let value = match i {
                0 => 9.,
                25000 => bad,
                _ => 1.,
            };
            w.row(&[i as f64, value]).unwrap();
        }
        w.finish().unwrap();
        let args = ["soa", "wave", "--probe", "V(X)", "--limit", "10"];
        for extra in [&[][..], &["--no-prune"]] {
            let r = f.run(&[&args[..], extra].concat());
            assert!(!r.status.success() && r.stdout.is_empty());
            assert!(String::from_utf8_lossy(&r.stderr).contains("non-finite SOA sample"));
        }
        assert_eq!(
            f.post(&[&args[..], &["--end", "24999"]].concat())["value"].number(),
            9.
        );
    }
}

#[test]
fn post_queries_require_a_run_and_canonicalize_differential_probe_names() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "V(p, N)"]);
    for gain in [1., 2.] {
        w.start_run();
        for i in 0..=16 {
            w.row(&[i as f64, gain * i as f64]).unwrap();
        }
    }
    w.finish().unwrap();
    for (args, key, expected) in [
        (
            vec!["soa", "wave", "--probe", " V(P, N) ", "--limit", "20"],
            "value",
            32.,
        ),
        (
            vec![
                "four",
                "wave",
                "--probe",
                " V(P, N) ",
                "--fundamental",
                "0.0625",
                "--harmonics",
                "2",
            ],
            "harmonics",
            16.,
        ),
        (
            vec!["meas", "wave", "--meas", "tran hi max v(p,n)"],
            "measurements",
            32.,
        ),
    ] {
        let r = f.run(&args);
        assert!(!r.status.success() && String::from_utf8_lossy(&r.stderr).contains("--run"));
        let r = f.post_exit(
            &[&args[..], &["--run", "1"]].concat(),
            i32::from(args[0] == "soa"),
        );
        if key != "measurements" {
            assert_eq!(r["probe"].string(), "v(p,n)");
        }
        let val = match key {
            "measurements" => r[key]["hi"].number(),
            "harmonics" => r[key].array()[0]["amplitude"].number(),
            _ => r[key].number(),
        };
        assert_eq!(val, expected);
    }
}

#[test]
fn four_accepts_a_complete_millisecond_at_a_large_time_offset() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "x"]);
    for i in 0..=16 {
        let u = f64::from(i) / 16.;
        w.row(&[1000. + u * 1e-3, u]).unwrap();
    }
    w.finish().unwrap();
    let args = [
        "four",
        "wave",
        "--probe",
        "x",
        "--harmonics",
        "1",
        "--fundamental",
    ];
    let report = f.post(&[&args[..], &["1000"]].concat());
    let bins = report["harmonics"].array();
    assert!((bins[0]["amplitude"].number() - 0.5).abs() < 1e-10);
    assert!((bins[1]["amplitude"].number() - 1. / std::f64::consts::PI).abs() < 1e-10);

    let short = f.run(&[&args[..], &["999.999"]].concat());
    assert!(!short.status.success());
    assert!(String::from_utf8_lossy(&short.stderr).contains("complete fundamental period"));
}

#[test]
fn four_rejects_a_recording_one_timestamp_tick_short_of_a_period() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "x"]);
    for i in 0..8 {
        let t = f64::from(i);
        w.row(&[2_f64.powi(52) + t, t]).unwrap();
    }
    w.finish().unwrap();
    let output = f.run(&[
        "four",
        "wave",
        "--probe",
        "x",
        "--fundamental",
        "0.125",
        "--harmonics",
        "1",
    ]);
    assert!(!output.status.success() && output.stdout.is_empty());
    let err = String::from_utf8_lossy(&output.stderr);
    assert!(
        err.contains("complete fundamental period (8e0 s at 0.125 Hz)"),
        "{err}"
    );
    assert!(err.contains("waveform span is 7e0 s"), "{err}");
}

#[test]
fn four_uses_requested_period_at_large_absolute_times_and_rejects_sparse_samples() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "x"]);
    for i in 0..=16 {
        let t = f64::from(i);
        w.row(&[2_f64.powi(52) + t, t]).unwrap();
    }
    // Duplicate timestamps cannot increase the sampling resolution.
    for _ in 0..32 {
        w.row(&[2_f64.powi(52) + 16., 16.]).unwrap();
    }
    w.finish().unwrap();
    let hz = (1_f64 / 8.5).to_string();
    let args = [
        "four",
        "wave",
        "--probe",
        "x",
        "--fundamental",
        &hz,
        "--harmonics",
    ];
    let r = f.post(&[&args[..], &["1"]].concat());
    assert!((r["harmonics"].array()[0]["amplitude"].number() - 11.75).abs() < 1e-13);
    let r = f.run(&[&args[..], &["5"]].concat());
    assert!(
        !r.status.success() && String::from_utf8_lossy(&r.stderr).contains("samples per period")
    );
}

#[test]
fn four_checks_only_the_part_of_a_segment_inside_the_period() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "x"]);
    w.row(&[0., 0.]).unwrap();
    // The long gap ends before the window. The next, adequately sampled
    // interval straddles the boundary and contributes only its second half.
    w.row(&[15. / 16., 15. / 16.]).unwrap();
    for i in 17..=32 {
        let t = f64::from(i) / 16.;
        w.row(&[t, t]).unwrap();
    }
    w.finish().unwrap();
    let report = f.post(&[
        "four",
        "wave",
        "--probe",
        "x",
        "--fundamental",
        "1",
        "--harmonics",
        "2",
    ]);
    assert!((report["harmonics"].array()[0]["amplitude"].number() - 1.5).abs() < 1e-14);
}

#[test]
fn four_rejects_sparse_interval_straddling_the_final_period() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "x"]);
    // Only 0.12 us of the first 1.72 us gap lies in the final microsecond.
    for t in [0., 1.72, 1.9, 2.1, 2.3, 2.6] {
        w.row(&[t * 1e-6, t]).unwrap();
    }
    w.finish().unwrap();
    let args = [
        "four",
        "wave",
        "--probe",
        "x",
        "--fundamental",
        "1e6",
        "--harmonics",
        "1",
    ];
    for extra in [&[][..], &["--no-prune"]] {
        let output = f.run(&[&args[..], extra].concat());
        assert!(!output.status.success() && output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr).contains("samples per period"));
    }
}

#[test]
fn find_retains_the_small_weight_near_the_right_endpoint() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(x)"]);
    let span = 2_f64.powi(60);
    w.row(&[-span, span]).unwrap();
    w.row(&[1., 0.]).unwrap();
    w.finish().unwrap();
    let result = f.post(&["meas", "wave", "--meas", "tran x find v(x) at=0"]);
    assert_eq!(result["measurements"]["x"].number(), 1.);
}

#[test]
fn soa_uses_recorded_ground_samples_including_differential_probes() {
    let f = Fixture::new();
    let mut w = f.writer("wave", &["time_s", "v(x)", "v(0)"]);
    w.row(&[0., 1., f64::NAN]).unwrap();
    w.finish().unwrap();
    for probe in ["V(0)", "v(x,0)", "v(0,x)"] {
        for extra in [&[][..], &["--no-prune"]] {
            let r = f.run(
                &[
                    &["soa", "wave", "--probe", probe, "--limit", "3"][..],
                    extra,
                ]
                .concat(),
            );
            assert!(!r.status.success());
            assert!(
                String::from_utf8_lossy(&r.stderr).contains("non-finite SOA sample NaN at row 0")
            );
        }
    }
    let mut implicit = f.writer("implicit", &["time_s", "v(x)"]);
    implicit.row(&[0., 1.]).unwrap();
    implicit.finish().unwrap();
    assert_eq!(
        f.post(&["soa", "implicit", "--probe", "v(0)", "--limit", "1"])["value"].number(),
        0.
    );
}

#[path = "../wave/cdr.rs"]
mod cdr;
#[path = "../wave/eye.rs"]
mod eye;
mod fst {
    // The binary oracles use the legacy zams.* names and wire-first handles.
    type Fixture = super::WaveFixture<true>;
    include!("../wave/fst.rs");
}
#[path = "../wave/raw.rs"]
mod raw;

#[test]
fn unified_vcd_preserves_sub_fs_event_order_and_checks_q64_edges() {
    let f = Fixture::new();
    let mut w = f.writer("trace", &["time_s", "d(pin[1])", "v(mid)"]);
    // At this magnitude binary64 ps cannot resolve sub-fs edge separations.
    let ps = 1u64 << 40;
    for (tick, bit, voltage) in [(0, 2., 0.125), (ps + 1, 3., -0.25), (ps + 2, 1., 0.5)] {
        w.row(&[tick as f64 * 1e-12, bit, voltage]).unwrap();
    }
    w.finish().unwrap();
    let log = format!(
        "0.0000000000000000\ta2d\tpin[1]\tx\n\
         {ps}.2000000000000000\ta2d\tpin[1]\t0\n\
         {ps}.8000000000000000\ta2d\tpin[1]\t1\n\
         {ps}.8010000000000000\ta2d\tpin[1]\t0\n\
         {ps}.8010000000000001\ta2d\tpin[1]\tz\n\
         {}.0000000000000000\ta2d\tpin[1]\t1\n",
        ps + 2
    );
    let events = f.0.join("edges");
    fs::write(&events, &log).unwrap();
    let base = ["export", "trace", "--format", "vcd", "--events", "edges"];
    let run = |extra: &[&str]| f.run(&[&base[..], extra].concat());
    // The high pulse is exactly 1/4096 ps. Two transitions and the
    // interruption by Z all round to the same fs.
    let out = run(&["--min-pulse-ps", "0.000244140625"]);
    assert!(out.status.success(), "{out:?}");
    let vcd = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        vcd,
        format!(
            "$timescale 1fs $end\n$scope module cosim $end\n\
         $scope module analog $end\n$var real 64 s2 \\v(mid) $end\n$upscope $end\n\
         $scope module digital $end\n$var wire 1 s1 \\pin[1] $end\n$upscope $end\n\
         $upscope $end\n$enddefinitions $end\n#0\nxs1\nr1.25e-1 s2\n\
         #{}\n0s1\n#{}\n1s1\n0s1\nzs1\n#{}\nr-2.5e-1 s2\n#{}\n1s1\nr5e-1 s2\n",
            ps * 1000 + 125,
            ps * 1000 + 500,
            (ps + 1) * 1000,
            (ps + 2) * 1000
        )
    );
    let flat = run(&["--trace-layout", "flat"]);
    assert!(flat.status.success());
    assert_eq!(
        String::from_utf8(flat.stdout).unwrap(),
        format!(
            "$timescale 1fs $end\n$scope module cosim $end\n\
             $var wire 1 s1 \\d(pin[1]) $end\n$var real 64 s2 \\v(mid) $end\n\
             $upscope $end\n$enddefinitions $end\n{}",
            vcd.split_once("$enddefinitions $end\n").unwrap().1
        )
    );
    // Removing one fixed-point LSB leaves the VCD projection identical.
    fs::write(
        &events,
        log.replace(".8010000000000000", ".800fffffffffffff"),
    )
    .unwrap();
    let out = run(&["--min-pulse-ps", "0.000244140625", "--out", "failed.vcd"]);
    assert!(!out.status.success());
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(
        err.contains("d(pin[1]) high pulse")
            && err.contains(&format!("from {ps}.5 to {ps}.50024414062499999994")),
        "{err}"
    );
    assert_eq!(out.status.code(), Some(1));
    assert_eq!(fs::read_to_string(f.0.join("failed.vcd")).unwrap(), vcd);
    assert_eq!(String::from_utf8(run(&[]).stdout).unwrap(), vcd);

    for invalid in [
        log.replace("a2d", "bogus"),
        log.replace("pin[1]", "unknown"),
        log.replace(".2000000000000000", ".9000000000000000"),
        log.replace(".8000000000000000", ".8"),
        log.replace("\tz\n", "\t1\n"),
        format!("{log}{}.0000000000000000\ta2d\tpin[1]\t0\n", ps + 3),
    ] {
        fs::write(&events, invalid).unwrap();
        fs::write(f.0.join("dest"), b"original").unwrap();
        assert!(!run(&["--out", "dest"]).status.success());
        assert_eq!(fs::read(f.0.join("dest")).unwrap(), b"original");
    }
    fs::write(&events, &log).unwrap();
    assert!(!run(&["--out", "edges"]).status.success());
    assert_eq!(fs::read_to_string(events).unwrap(), log);
}

#[test]
fn vcd_pulse_limit_accepts_long_picosecond_units() {
    let f = Fixture::new();
    let mut w = f.writer("trace", &["time_s", "d(q)"]);
    w.row(&[0., 0.]).unwrap();
    w.row(&[100e-12, 0.]).unwrap();
    w.finish().unwrap();
    fs::write(f.0.join("edges"), "0.0000000000000000\ta2d\tq\t0\n10.0000000000000000\ta2d\tq\t1\n20.0000000000000000\ta2d\tq\t0\n").unwrap();
    let args = [
        "export",
        "trace",
        "--format",
        "vcd",
        "--events",
        "edges",
        "--min-pulse-ps",
    ];
    f.success(&[&args[..], &["10psec"]].concat());
    for limit in ["50ps", "50psec", "0.05NSEC", "50p", "0.05n"] {
        let run = f.run(&[&args[..], &[limit]].concat());
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("pulse below"),
            "{limit}"
        );
    }
}

#[test]
fn vcd_clip_seeds_the_selected_pin_and_rounds_half_fs_to_even() {
    let f = Fixture::new();
    let mut w = f.writer("trace", &["time_s", "d(q)", "v(q)"]);
    w.row(&[0., 1., 1.]).unwrap();
    w.row(&[1e-12, 1., 1.]).unwrap();
    w.finish().unwrap();
    fs::write(
        f.0.join("edges"),
        "0.0000000000000000\ta2d\tq\t1\n\
        0.1000000000000000\ta2d\tq\t0\n\
        0.3000000000000000\ta2d\tq\t1\n",
    )
    .unwrap();
    let args = [
        "export", "trace", "--format", "vcd", "--events", "edges", "--probe", "d(q)",
    ];
    let vcd = f.success(
        &[
            &args[..],
            &[
                "--start",
                "1e-15",
                "--end",
                "2e-13",
                "--min-pulse-ps",
                ".125",
            ],
        ]
        .concat(),
    );
    let text = String::from_utf8(vcd).unwrap();
    assert!(!text.contains("$var real"));
    assert!(
        text.ends_with("#1\n1s1\n#62\n0s1\n#188\n1s1\n#200\n"),
        "{text}"
    );
    let bad = f.run(&[&args[..], &["--min-pulse-ps", ".126"]].concat());
    assert!(
        !bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("d(q) low pulse")
    );
}

#[test]
fn export_escapes_trace_names_and_quotes_original_csv_labels() {
    let f = Fixture::new();
    let label = "v(a b\\\t%λ,\"x\"\r\n)";
    let mut w = f.writer("a", &["time_s", label, "v(a%20b)", "v(a b)"]);
    w.row(&[0., 1., 2., 3.]).unwrap();
    w.finish().unwrap();
    fs::write(f.0.join("edges"), "").unwrap();
    let csv = f.success(&["export", "a", "--format", "csv"]);
    assert_eq!(
        csv,
        "time_s,\"v(a b\\\t%λ,\"\"x\"\"\r\n)\",v(a%20b),v(a b)\n0,1,2,3\n".as_bytes()
    );
    let encoded = [
        "v(a%20b%5C%09%25%CE%BB,\"x\"%0D%0A)",
        "v(a%2520b)",
        "v(a%20b)",
    ];
    let vcd =
        String::from_utf8(f.success(&["export", "a", "--format", "vcd", "--events", "edges"]))
            .unwrap();
    for (i, name) in encoded.iter().enumerate() {
        assert!(
            vcd.contains(&format!("$var real 64 s{} \\{name} $end\n", i + 1)),
            "{vcd}"
        );
    }
    use zams_cli::fst::{Decl::*, Kind::Real, Writer as Fst};
    for layout in [&[][..], &["--trace-layout", "flat"]] {
        let mut expected = Cursor::new(Vec::new());
        let mut writer = if layout.is_empty() {
            Fst::new_scoped(
                &mut expected,
                [Scope("cosim"), Scope("analog")]
                    .into_iter()
                    .chain(encoded.map(|name| Var(name, Real)))
                    .chain([Upscope, Upscope]),
            )
        } else {
            Fst::new(&mut expected, &encoded.map(|name| (name, Real)))
        }
        .unwrap();
        writer.row(0, &[1., 2., 3.]).unwrap();
        writer.finish().unwrap();
        for extra in [&[][..], &["--events", "edges"]] {
            let args = ["export", "a", "--format", "fst", "--out", "a.fst"];
            f.success(&[&args[..], extra, layout].concat());
            assert_eq!(
                fs::read(f.0.join("a.fst")).unwrap(),
                expected.get_ref().as_slice()
            );
        }
    }
}

#[test]
fn export_event_merge_keeps_sub_tick_cuts_and_decimal_samples_distinct() {
    let f = Fixture::new();
    let mut w = f.writer("trace", &["time_s", "d(q)"]);
    for row in [[0., 0.], [1.7e-12, 1.], [2.7e-12, 0.]] {
        w.row(&row).unwrap();
    }
    w.finish().unwrap();
    fs::write(
        f.0.join("edges"),
        "#tick_fs=100\n0.0000000000000000\td2a\tq\t0\n\
         17.0000000000000000\td2a\tq\t1\n27.0000000000000000\td2a\tq\t0\n",
    )
    .unwrap();
    let export = |end| {
        String::from_utf8(f.success(&[
            "export", "trace", "--format", "vcd", "--events", "edges", "--end", end,
        ]))
        .unwrap()
    };
    // Multiplication by 10^13 rounds this earlier cut to exactly 17.
    assert!(export("1.6999999999999998e-12").ends_with("#0\n0s1\n#1700\n"));
    assert!(export("2.7ps").ends_with("#1700\n1s1\n#2700\n0s1\n"));
}

#[test]
fn vcd_decimal_end_includes_exact_tick_edge_and_pad() {
    let f = Fixture::new();
    let mut wave = f.writer("trace", &["time_s", "d(q)", "v(pad)"]);
    wave.row(&[0., 0., 0.]).unwrap();
    wave.row(&[210. * 1e-13, 1., 1.]).unwrap();
    wave.row(&[211. * 1e-13, 1., 2.]).unwrap();
    wave.finish().unwrap();
    fs::write(
        f.0.join("edges"),
        "#tick_fs=100\n0.0000000000000000\td2a\tq\t0\n210.0000000000000000\td2a\tq\t1\n",
    )
    .unwrap();
    let export = |end| {
        String::from_utf8(f.success(&[
            "export", "trace", "--format", "vcd", "--events", "edges", "--end", end,
        ]))
        .unwrap()
    };
    let text = export("2.1e-11");
    assert!(text.ends_with("#21000\n1s1\nr1e0 s2\n"), "{text}");
    assert!(!export("2.0999999999999996e-11").contains("1s1"));
}

#[test]
fn sub_ps_event_header_scales_vcd_and_decimal_pulse_checks() {
    let f = Fixture::new();
    let mut wave = f.writer("trace", &["time_s", "d(q)"]);
    wave.row(&[0., 0.]).unwrap();
    wave.row(&[5. * 1e-14, 0.]).unwrap();
    wave.finish().unwrap();
    let log = "#tick_fs=10\n0.0000000000000000\ta2d\tq\t0\n\
               1.0000000000000000\ta2d\tq\t1\n\
               3.8000000000000000\ta2d\tq\t0\n";
    let path = f.0.join("edges");
    fs::write(&path, log).unwrap();
    let cmd = |width| {
        f.run(&[
            "export",
            "trace",
            "--format",
            "vcd",
            "--events",
            "edges",
            "--min-pulse-ps",
            width,
        ])
    };
    let out = cmd("0.025");
    assert!(out.status.success(), "{out:?}");
    assert!(String::from_utf8(out.stdout)
        .unwrap()
        .ends_with("#10\n1s1\n#35\n0s1\n#50\n"));
    let out = cmd("0.0250000000000000000001");
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("high pulse"));
    fs::write(&path, log.replace("tick_fs=10", "tick_fs=1")).unwrap();
    let out = cmd("0.0025");
    assert!(out.status.success(), "{out:?}");
    assert!(String::from_utf8(out.stdout)
        .unwrap()
        .ends_with("#1\n1s1\n#4\n0s1\n#50\n"));
    assert!(String::from_utf8_lossy(&cmd("0.0026").stderr).contains("high pulse"));
    fs::write(&path, log.replace("tick_fs=10", "tick_fs=2")).unwrap();
    assert!(String::from_utf8_lossy(&cmd("0.025").stderr).contains("tick_fs header"));
}

#[test]
fn delayed_carriers_record_both_limits_on_and_between_print_points() {
    let f = Fixture::new();
    for td in [0.25, 0.27, 0.5] {
        let deck = format!(
            "burst\nVfm fm 0 SFFM(0 1 5 0 1 {td} 0 90)\n\
             Iam 0 am AM(0 2 0 1 5 {td} 0 90)\nRfm fm 0 1\nRam am 0 1\n.tran .125 .5"
        );
        for grid in ["print", "accepted"] {
            f.record_grid(&deck, "v(fm),v(am)", grid);
            let csv =
                String::from_utf8(f.success(&["export", "a.zwf", "--format", "csv"])).unwrap();
            let rows: Vec<Vec<f64>> = csv
                .lines()
                .skip(1)
                .map(|s| s.split(',').map(|v| v.parse().unwrap()).collect())
                .collect();
            let edge: Vec<_> = rows
                .iter()
                .filter(|r| r[0] == td)
                .map(|r| [r[1], r[2]])
                .collect();
            assert_eq!(edge, [[0., 0.], [1., 2.]], "{grid}: {csv}");
            if grid == "print" {
                let times: Vec<_> = rows.iter().map(|r| r[0]).filter(|&t| t != td).collect();
                let expected: Vec<_> = [0., 0.125, 0.25, 0.375, 0.5]
                    .into_iter()
                    .filter(|&t| t != td)
                    .collect();
                assert_eq!(times, expected);
            }
        }
    }
}

#[test]
fn accepted_switch_records_incoming_and_settled_values_at_the_same_time() {
    let f = Fixture::new();
    let cards = [
        "tran incoming find v(out) at=1",
        "tran hit when v(out)=0.25 rise=1",
        "tran delay trig at=0.25 targ v(out) val=0.4 rise=1",
        "tran area integ v(out)",
        "tran peak max v(out)",
    ];
    for stop in [1, 2] {
        let mut deck = format!(
            "switch
V1 rail 0 1
V2 gate 0 pwl(0 0 2 2)
S1 rail out gate 0 sw1
.model sw1 sw(ron=1k roff=1meg vt=0.75 vh=0.25)
R1 out 0 1k
.tran 0.125 {stop}\n"
        );
        for card in cards {
            deck.push_str(&format!(".meas {card}\n"));
        }
        fs::write(f.0.join("switch.sp"), deck).unwrap();
        let sim = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "sim",
                "--netlist",
                "switch.sp",
                "--probe",
                "v(out)",
                "--wave-out",
                "wave",
                "--wave-grid",
                "accepted",
                "--json",
            ])
            .output()
            .unwrap();
        assert!(
            sim.status.success(),
            "{}",
            String::from_utf8_lossy(&sim.stderr)
        );
        let online = json::parse(std::str::from_utf8(&sim.stdout).unwrap());
        let online = &online["runs"].array()[0];
        assert!((online["measurements"]["hit"].number() - 1.).abs() < 1e-12);
        for card in cards {
            let name = card.split_whitespace().nth(1).unwrap();
            let post = f.post(&["meas", "wave", "--meas", card]);
            assert_eq!(
                post["measurements"][name].number(),
                online["measurements"][name].number(),
                "{card}"
            );
        }
    }
}

#[test]
fn voltage_only_vcd_preserves_clipped_samples_and_validates_events() {
    let f = Fixture::new();
    let mut w = f.writer("trace", &["time_s", "v(a)", "v(b)"]);
    for (ps, value) in [(0., 1.25), (2., -0.5), (4., 0.)] {
        w.row(&[ps * 1e-12, 3., value]).unwrap();
    }
    w.finish().unwrap();
    let events = f.0.join("edges");
    let base = [
        "export", "trace", "--format", "vcd", "--events", "edges", "--probe",
    ];
    for log in ["", "#tick_fs=10\n"] {
        fs::write(&events, log).unwrap();
        let out = f.success(&[&base[..], &["v(b)", "--start", "1e-12", "--end", "3e-12"]].concat());
        let text = String::from_utf8(out).unwrap();
        assert!(!text.contains("v(a)") && text.contains("$var real 64 s2 \\v(b) $end"));
        assert!(
            text.ends_with("#1000\nr1.25e0 s2\n#2000\nr-5e-1 s2\n#3000\n"),
            "{text}"
        );
        assert!(!f.run(&[&base[..], &["time_s"]].concat()).status.success());
    }
    fs::write(events, "#tick_fs=10\n0.0000000000000000\ta2d\tb\t1\n").unwrap();
    let bad = f.run(&[&base[..], &["v(b)"]].concat());
    assert!(
        !bad.status.success()
            && String::from_utf8_lossy(&bad.stderr).contains("unknown boundary pin")
    );
}

#[test]
fn raw_sweep_names_reserve_time_and_ngspice_voltage_aliases() {
    let f = Fixture::new();
    let labels = [
        "vdd",
        "time",
        "time_s",
        "time_s",
        "v(vdd)",
        "v(SWEEP_VDD)",
        "sweep_time",
        "i(src)",
    ];
    let mut w = f.writer("step", &labels);
    let rows = [
        [1., 7., 9., 0., 0.9, 0.2, 4., -0.001],
        [2., 8., 10., 0., 1.8, 0.4, 5., -0.002],
    ];
    for row in rows {
        w.start_run();
        w.row(&row).unwrap();
    }
    w.finish().unwrap();
    let csv = f.success(&["export", "step", "--format", "csv", "--run", "0"]);
    assert_eq!(
        csv,
        format!("{}\n1,7,9,0,0.9,0.2,4,-0.001\n", labels.join(",")).as_bytes()
    );
    let check = |filter: &[&str], expected: &[(&str, &str, usize)]| {
        let mut args = vec!["export", "step", "--format", "raw"];
        args.extend_from_slice(filter);
        let mut raw = Cursor::new(f.success(&args));
        for (run, row) in rows.iter().enumerate() {
            let mut header = String::new();
            while !header.ends_with("Binary:\n") {
                assert!(raw.read_line(&mut header).unwrap() > 0);
            }
            assert!(header.contains(&format!("Title: XWF2 run {run}\n")));
            assert!(header.contains(&format!(
                "No. Variables: {}\nNo. Points: 1\n",
                expected.len()
            )));
            for (index, &(name, kind, col)) in expected.iter().enumerate() {
                assert!(
                    header.contains(&format!("\t{index}\t{name}\t{kind}\n")),
                    "{header}"
                );
                let mut bytes = [0; 8];
                raw.read_exact(&mut bytes).unwrap();
                assert_eq!(bytes, row[col].to_le_bytes());
            }
        }
        assert_eq!(raw.position(), raw.get_ref().len() as u64);
    };
    let time = ("time", "time", 3);
    let voltage = ("v(vdd)", "voltage", 4);
    check(
        &[],
        &[
            time,
            ("sweep_vdd_2", "notype", 0),
            ("sweep_time_2", "notype", 1),
            ("sweep_time_s", "notype", 2),
            voltage,
            ("v(SWEEP_VDD)", "voltage", 5),
            ("sweep_time", "notype", 6),
            ("i(src)", "current", 7),
        ],
    );
    check(&["--probe", "v(vdd)"], &[time, voltage]);
    check(
        &["--probe", "v(vdd),time,vdd"],
        &[
            time,
            voltage,
            ("sweep_time", "notype", 1),
            ("sweep_vdd", "notype", 0),
        ],
    );
    let err = f.run(&[
        "export",
        "step",
        "--format",
        "raw",
        "--probe",
        "v(vdd),v(vdd)",
    ]);
    assert!(!err.status.success() && err.stdout.is_empty());
    assert!(String::from_utf8_lossy(&err.stderr).contains("ambiguous RAW"));
}

#[test]
fn four_validates_gaps_even_one_fractional_ulp_inside_the_period() {
    let f = Fixture::new();
    let args = [
        "four",
        "wave",
        "--probe",
        "x",
        "--fundamental",
        "1000m",
        "--harmonics",
        "1",
    ];
    for end in [0., 2_f64.powi(-56)] {
        let mut w = f.writer("wave", &["time_s", "x"]);
        for t in [-1., end, 0.25, 0.5, 0.75, 1.] {
            w.row(&[t, t]).unwrap();
        }
        w.finish().unwrap();
        if end == 0. {
            f.post(&args);
        } else {
            for extra in [&[][..], &["--no-prune"]] {
                let out = f.run(&[&args[..], extra].concat());
                assert!(!out.status.success() && out.stdout.is_empty());
                assert!(String::from_utf8_lossy(&out.stderr).contains("samples per period"));
            }
        }
    }
}

#[test]
fn four_records_the_public_spectre_source_and_replays_identically_across_threads() {
    let f = Fixture::new();
    fs::write(
        f.0.join("alias.scs"),
        "simulator lang=spectre
supply (out 0) vsource type=sine ampl=1 freq=1k mag=1
load (out 0) resistor r=1k
simulator lang=spice
.tran 10u 2m
.four 1k I(supply)
.meas tran branch find I(supply) at=250u
.meas tran hit when I(supply)=-500u fall=1
.meas tran voltage find v(out) when I(supply)=-500u fall=1
.meas tran slope deriv I(supply) when v(out)=0.5 rise=1",
    )
    .unwrap();
    let run = |threads, probe| {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args([
                "sim",
                "--netlist",
                "alias.scs",
                "--threads",
                threads,
                "--wave-out",
                "trace.zwf",
                "--probe",
                probe,
                "--json",
            ])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        fs::rename(f.0.join("trace.zwf"), f.0.join(threads)).unwrap();
        let report = &doc["runs"].array()[0];
        assert_eq!(report["four"].array()[0]["probe"].string(), "i(supply)");
        assert!((report["measurements"]["branch"].number() + 0.001).abs() < 1e-8);
        assert!((report["measurements"]["voltage"].number() - 0.5).abs() < 1e-10);
        let spectrum = f.post(&[
            "four",
            threads,
            "--probe",
            "I(SuPpLy)",
            "--fundamental",
            "1kHz",
            "--harmonics",
            "1000m",
        ]);
        assert_eq!(spectrum["probe"].string(), "i(supply)");
        assert!((spectrum["harmonics"].array()[1]["amplitude"].number() - 0.001).abs() < 1e-6);
        let stdout = result::serial_provenance(std::str::from_utf8(&out.stdout).unwrap());
        (stdout, out.stderr, fs::read(f.0.join(threads)).unwrap())
    };
    assert_eq!(run("1", "i(v__supply)"), run("20", "i(supply)"));
    f.success(&["diff", "1", "20"]);
}

#[test]
fn diff_locates_ambiguous_tolerance_suffixes() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "v(out)"]);
    w.row(&[0., 1.]).unwrap();
    w.finish().unwrap();
    for flag in ["--atol", "--rtol"] {
        for literal in ["1a", ".5A", "1e-3a"] {
            let out = f.run(&["diff", "a", "a", flag, literal]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
            for hint in [flag, literal, "ambiguous", "1e-18"] {
                assert!(err.contains(hint), "{err}");
            }
        }
        for literal in ["1e-18", "1mA", "1amp"] {
            f.success(&["diff", "a", "a", flag, literal]);
        }
    }
}

#[test]
fn diff_keeps_differential_columns_together_and_validates_scaled_tolerances() {
    let f = Fixture::new();
    for (name, voltage, branch, y) in [
        ("a", "V(P, N)", "i(V1)", 0.),
        ("b", "v(p,n)", "I(v1)", 0.001),
    ] {
        let mut w = f.writer(name, &["time_s", voltage, branch]);
        for t in [0., 1e-9, 1e-9, 2e-9] {
            w.row(&[t, 1., y]).unwrap();
        }
        w.finish().unwrap();
    }
    let base = ["diff", "a", "b", "--start", "1000p", "--end", "1ns"];
    let expected = f.success(&[&base[..], &["--atol", "1m"]].concat());
    let args = [&base[..], &["--probe", "V(P,N),I(V1)", "--atol"]].concat();
    assert_eq!(expected, f.success(&[&args[..], &["0.001"]].concat()));
    assert_eq!(String::from_utf8(expected).unwrap(),
        "probe,samples,mismatches,max_abs,rms,time_s\n\"V(P, N)\",2,0,0,0,\ni(V1),2,0,0.001,0.001,0.000000001\n");
    for bad in ["999u", "-1n", "1e308k", "NaN"] {
        assert!(!f.run(&[&args[..], &[bad]].concat()).status.success());
    }
}

fn sar_recording() -> (Fixture, [f64; 256]) {
    let f = Fixture::new();
    let mut w = f.writer("sar.zwf", &["d(clk)", "time_s", "code", "bias"]);
    // Split the aperture evenly across two 8192-row XWF2 groups. A different
    // run and two out-of-window samples must stay out of both reports.
    for i in 0..8063 {
        w.row(&[0., f64::from(i) * 1e-6, -1., 42.]).unwrap();
    }
    w.start_run();
    w.row(&[0., 0., -2., 42.]).unwrap();
    let codes = std::array::from_fn(|i| {
        // Coherent 11-bit SAR stimulus at 31/256 of the conversion rate,
        // with an alternating one-code offset at Nyquist.
        let phase = std::f64::consts::TAU * 31. * i as f64 / 256. + 0.3;
        let code = (1024. + 921.6 * phase.sin()).floor() + if i % 2 == 0 { 1. } else { -1. };
        w.row(&[(i % 2) as f64, (i + 1) as f64 * 1e-6, code, 42.])
            .unwrap();
        code
    });
    w.row(&[0., 257e-6, -3., 42.]).unwrap();
    w.finish().unwrap();
    (f, codes)
}

#[test]
fn sar_fft_256_preserves_phase_and_one_sided_power_across_xwf2_blocks() {
    let (f, codes) = sar_recording();
    let args = [
        "fft",
        "sar.zwf",
        "--run",
        "1",
        "--probe",
        "code",
        "--sample-rate",
        "1e6",
        "--start",
        "0.5u",
        "--end",
        "256.5u",
    ];
    let out = f.success(&args);
    let report = json::parse(std::str::from_utf8(&out).unwrap());
    let bins = report["bins"].array();
    assert_eq!(bins.len(), 129);
    let amplitude = |k: usize| bins[k]["amplitude"].number();
    assert_eq!(amplitude(0), 1023.5);
    assert_eq!(amplitude(128), 1.);
    assert!((amplitude(31) - 921.6).abs() < 0.2);
    let phase = bins[31]["phase_deg"].number();
    assert!(
        (phase - (0.3_f64.to_degrees() - 90.)).abs() < 0.01,
        "{phase}"
    );
    let mut power = 0.;
    for (k, bin) in bins.iter().enumerate() {
        assert_eq!(bin["frequency_hz"].number(), k as f64 * 1e6 / 256.);
        power += amplitude(k).powi(2) * if k == 0 || k == 128 { 1. } else { 0.5 };
    }
    let mean_square = codes.iter().map(|x| x * x).sum::<f64>() / 256.;
    assert!(
        (power - mean_square).abs() < 1e-8,
        "{power} vs {mean_square}"
    );

    let mut short = args;
    *short.last_mut().unwrap() = "255.5u";
    let failed = f.run(&short);
    assert!(!failed.status.success() && failed.stdout.is_empty());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("power-of-two"));
}

#[test]
fn xwf2_fst_export_preserves_sar_codes_and_clock_across_blocks() {
    use zams_cli::fst::{Decl::*, Kind::*, Writer as Fst};
    let (f, codes) = sar_recording();
    let args = [
        "export",
        "sar.zwf",
        "--run",
        "1",
        "--probe",
        "code,d(clk)",
        "--start",
        "0.5u",
        "--end",
        "256.5u",
        "--format",
        "fst",
        "--out",
        "sar.fst",
    ];
    for layout in [&[][..], &["--trace-layout", "flat"]] {
        assert!(f.success(&[&args[..], layout].concat()).is_empty());
        let mut expected = Cursor::new(Vec::new());
        let mut writer = if layout.is_empty() {
            Fst::new_scoped(
                &mut expected,
                [
                    Scope("cosim"),
                    Scope("analog"),
                    Var("code", Real),
                    Upscope,
                    Scope("digital"),
                    Var("clk", Wire),
                    Upscope,
                    Upscope,
                ],
            )
        } else {
            Fst::new(&mut expected, &[("code", Real), ("d(clk)", Wire)])
        }
        .unwrap();
        for (i, &code) in codes.iter().enumerate() {
            writer
                .row((i as u64 + 1) * 1_000_000_000, &[code, (i % 2) as f64])
                .unwrap();
        }
        writer.finish().unwrap();
        let actual = fs::read(f.0.join("sar.fst")).unwrap();
        assert_eq!(actual.len(), expected.get_ref().len());
        assert!(actual == expected.into_inner());
    }
}

#[test]
fn meas_counts_plateau_arrival_once_and_includes_a_jump_at_td() {
    let f = Fixture::new();
    let mut w = f.writer("edges", &["time_s", "v(clk)"]);
    for i in 0..8191 {
        w.row(&[f64::from(i), -1.]).unwrap();
    }
    // The plateau straddles a block boundary. Its departure is not a rise.
    for row in [
        [8191., 0.],
        [8192., 0.],
        [8193., 1.],
        [8194., 1.],
        [8194., -1.],
        [8197., 1.],
    ] {
        w.row(&row).unwrap();
    }
    w.finish().unwrap();
    for (op, expected) in [
        ("when v(clk)=0 rise=2", 8195.5),
        ("when v(clk)=0 cross=1 td=8194", 8194.),
        ("trig v(clk) val=0 rise=last targ v(clk) val=0 fall=1", -1.5),
    ] {
        let card = format!(".meas tran edge {op}");
        let report = f.post(&["meas", "edges", "--meas", &card]);
        assert_eq!(report["measurements"]["edge"].number(), expected, "{card}");
    }
}

#[test]
fn meas_pruning_retains_arrivals_just_below_a_plateau() {
    let f = Fixture::new();
    let mut w = f.writer("plateau", &["time_s", "v(clk)"]);
    for (i, v) in [
        0.,
        1_f64.next_down(),
        1_f64.next_down().next_down(),
        0.,
        1_f64.next_down(),
    ]
    .into_iter()
    .enumerate()
    {
        w.row(&[i as f64, v]).unwrap();
    }
    w.finish().unwrap();
    let args = [
        "meas",
        "plateau",
        "--meas",
        ".meas tran edge when v(clk)=1 rise=2",
    ];
    let report = f.post(&args);
    assert_eq!(report["measurements"]["edge"].number(), 4.);
}

#[test]
fn sar_fft_256_matches_direct_dft_including_quantization_spurs() {
    let (f, codes) = sar_recording();
    let out = f.success(&[
        "fft",
        "sar.zwf",
        "--run",
        "1",
        "--probe",
        "code",
        "--sample-rate",
        "1Meg",
        "--start",
        "0.5u",
        "--end",
        "256.5u",
    ]);
    let report = json::parse(std::str::from_utf8(&out).unwrap());
    assert_eq!(report["probe"].string(), "code");
    assert_eq!(report["sample_rate_hz"].number(), 1e6);
    let bins = report["bins"].array();
    let n = codes.len();
    assert_eq!(bins.len(), n / 2 + 1);
    for (k, bin) in bins.iter().enumerate() {
        // Compare Cartesian components so phase wrapping and near-zero bins
        // don't mask a sign error or require a phase tolerance at zero.
        let mut re = 0.;
        let mut im = 0.;
        for (i, code) in codes.iter().enumerate() {
            let angle = -std::f64::consts::TAU * ((i * k) % n) as f64 / n as f64;
            re += code * angle.cos();
            im += code * angle.sin();
        }
        let scale = if k == 0 || k == n / 2 { 1. } else { 2. } / n as f64;
        let phase = bin["phase_deg"].number().to_radians();
        let amp = bin["amplitude"].number();
        let error = (amp * phase.cos() - scale * re).hypot(amp * phase.sin() - scale * im);
        assert!(error < 1e-9, "bin {k}: complex error {error}");
    }
}

#[test]
fn issue_948_find_and_deriv_use_the_signal_difference_online_and_in_replay() {
    check_accepted_measurements(
        "moving threshold
Va a 0 PWL(0 0 10n 2)
Vb b 0 PWL(0 2 10n 0)
Vc c 0 PWL(0 2 10n 6)
.tran 100p 10n\n",
        "v(a),v(b),v(c)",
        &[
            ("sample", "FIND v(a) WHEN v(a)=v(b)", 1.),
            ("third", "FIND v(c) WHEN v(a)=v(b) RISE=1", 4.),
            ("slope", "DERIV v(c) WHEN v(b)=v(a) FALL=LAST", 4e8),
            ("scaled", "FIND v(c) WHEN v(a)='3*v(b)'", 5.),
        ],
    );
}

#[test]
fn issue_983_meas_replays_fixed_temperature_per_run() {
    let f = Fixture::new();
    let card = ".meas tran trip when v(out)={temper/100}";
    for (temperature, first) in [
        (".temp 60", 600e-9),
        (".options temp=60", 600e-9),
        (".temp 60\n.alter\n.temp 85", 600e-9),
        (".alter\n.temp 85", 270e-9),
    ] {
        let deck = format!("trip point\nV1 out 0 PWL(0 0 1u 1)\nR1 out 0 1k\n.tran 10n 1u\n.save v(out)\n{card}\n{temperature}\n.end");
        let online = f.record_grid(&deck, "v(out)", "print");
        fs::write(f.0.join("batch.sp"), &deck).unwrap();
        let batch = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&f.0)
            .args(["batch.sp", "-o", "batch.zwf"])
            .output()
            .unwrap();
        assert!(batch.status.success(), "{batch:?}");
        let runs = online["runs"].array();
        assert_eq!(
            runs.len(),
            if temperature.contains(".alter") { 2 } else { 1 }
        );
        for (i, run) in runs.iter().enumerate() {
            let post = f.post(&["meas", "a.zwf", "--run", &i.to_string(), "--meas", card]);
            let batch = f.post(&["meas", "batch.zwf", "--run", &i.to_string(), "--meas", card]);
            let expected = [first, 850e-9][i];
            for result in [run, &post, &batch] {
                assert!((result["measurements"]["trip"].number() - expected).abs() < 1e-18);
            }
        }
    }
}
