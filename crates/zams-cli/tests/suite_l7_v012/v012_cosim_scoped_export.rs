use std::{
    fs::{self, File},
    io::Cursor,
    path::PathBuf,
    process::{Command, Output},
};
use zams_cli::{
    fst::{
        Decl::{Scope, Upscope, Var},
        Kind::{Real, Vector, Wire},
        Writer as Fst,
    },
    xwf2::Writer,
};

#[path = "../support/test_dir.rs"]
mod test_dir;

struct Recording(PathBuf);

impl Recording {
    fn new() -> Self {
        Self(test_dir::create("scoped wave"))
    }

    fn writer(&self, labels: &[&str]) -> Writer<File> {
        Writer::new(
            File::create(self.0.join("trace")).unwrap(),
            &labels.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        )
        .unwrap()
    }

    fn bus() -> Self {
        let r = Self::new();
        // Interleave probes and shuffle the bit indices. Only the sidecar
        // records the pulse whose edges both round to 500 fs.
        let mut w = r.writer(&[
            "time_s",
            "d(trial[0])",
            "v(out)",
            "d(trial[2])",
            "d(ready)",
            "d(trial[1])",
        ]);
        w.row(&[0., 1., 1.25, 0., 0., 0.]).unwrap();
        w.row(&[1e-12, 3., 1.25, 0., 1., 2.]).unwrap();
        w.row(&[2e-12, 3., -0.5, 0., 1., 2.]).unwrap();
        w.finish().unwrap();
        fs::write(
            r.0.join("edges"),
            concat!(
                "0.0000000000000000\ta2d\ttrial[0]\t1\n",
                "0.0000000000000000\ta2d\ttrial[2]\t0\n",
                "0.0000000000000000\ta2d\ttrial[1]\t0\n",
                "0.0000000000000000\td2a\tready\t0\n",
                "0.2000000000000000\ta2d\ttrial[1]\tx\n",
                "0.4000000000000000\ta2d\ttrial[0]\tz\n",
                "0.8000000000000000\ta2d\ttrial[2]\t1\n",
                "0.8010000000000000\ta2d\ttrial[2]\t0\n",
                "1.0000000000000000\td2a\tready\t1\n",
            ),
        )
        .unwrap();
        r
    }

    fn run(&self, format: &str, extra: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(["wave", "export", "trace", "--format", format])
            .args(extra)
            .output()
            .unwrap()
    }

    fn export(&self, format: &str, extra: &[&str]) -> Vec<u8> {
        let out = self.run(format, extra);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        out.stdout
    }

    fn vcd(&self, extra: &[&str]) -> String {
        String::from_utf8(self.export("vcd", &[&["--events", "edges"][..], extra].concat()))
            .unwrap()
    }

    fn fst(&self, extra: &[&str]) -> Vec<u8> {
        self.export("fst", &[&["--out", "out.fst"][..], extra].concat());
        fs::read(self.0.join("out.fst")).unwrap()
    }
}

impl Drop for Recording {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn default_scoped_vcd_packs_msb_first_and_keeps_each_event() {
    let r = Recording::bus();
    let trace = r.vcd(&[]);
    assert_eq!(trace, r.vcd(&["--trace-layout", "scoped"]));
    assert_eq!(
        trace,
        "$timescale 1fs $end\n$scope module cosim $end\n\
        $scope module analog $end\n$var real 64 s2 \\v(out) $end\n$upscope $end\n\
        $scope module digital $end\n$var wire 3 s1 \\trial[2:0] $end\n\
        $var wire 1 s4 \\ready $end\n$upscope $end\n$upscope $end\n$enddefinitions $end\n\
        #0\n0s4\nr1.25e0 s2\nb001 s1\n#125\nb0x1 s1\n#250\nb0xz s1\n\
        #500\nb1xz s1\nb0xz s1\n#1000\n1s4\n#2000\nr-5e-1 s2\n"
    );
    let clip = r.vcd(&[
        "--start",
        "200fs",
        "--end",
        "600fs",
        "--probe",
        "d(trial[2]),d(trial[1])",
    ]);
    assert!(clip.contains("$var wire 2 s3 \\trial[2:1] $end"));
    assert!(
        clip.ends_with("#200\nb0x s3\n#500\nb1x s3\nb0x s3\n#600\n"),
        "{clip}"
    );
    let gap = r.vcd(&["--probe", "d(trial[0]),d(trial[2])"]);
    assert!(gap.contains("wire 1 s1 \\trial[0]") && gap.contains("wire 1 s3 \\trial[2]"));
    let fail = r.run("vcd", &["--events", "edges", "--min-pulse-ps", ".001"]);
    assert!(!fail.status.success());
    assert!(String::from_utf8_lossy(&fail.stderr).contains("d(trial[2]) high pulse"));
}

#[test]
fn default_scoped_fst_preserves_vectors_and_voltage_anchors_with_or_without_events() {
    let r = Recording::bus();
    for events in [&["--events", "edges"][..], &[]] {
        let mut expected = Cursor::new(Vec::new());
        let mut w = Fst::new_scoped(
            &mut expected,
            [
                Scope("cosim"),
                Scope("analog"),
                Var("v(out)", Real),
                Upscope,
                Scope("digital"),
                Var("trial[2:0]", Vector(3)),
                Var("ready", Wire),
                Upscope,
                Upscope,
            ],
        )
        .unwrap();
        w.change_at(0, 0, 1.25).unwrap();
        w.change_vector_at(0, 1, b"001").unwrap();
        w.change_at(0, 2, 0.).unwrap();
        if events.is_empty() {
            w.change_vector_at(1000, 1, b"0xz").unwrap();
        } else {
            for (fs, bits) in [(125, b"0x1"), (250, b"0xz"), (500, b"1xz"), (500, b"0xz")] {
                w.change_vector_at(fs, 1, bits).unwrap();
            }
        }
        w.change_at(1000, 2, 1.).unwrap();
        w.change_at(1000, 0, 1.25).unwrap();
        w.change_at(2000, 0, -0.5).unwrap();
        w.finish().unwrap();
        let actual = r.fst(events);
        assert_eq!(actual, expected.into_inner());
        assert_eq!(
            actual,
            r.fst(&[events, &["--trace-layout", "scoped"]].concat())
        );
    }
}

#[test]
fn flat_keeps_legacy_scopes_names_and_scalar_changes_byte_for_byte() {
    let r = Recording::bus();
    let flat = ["--trace-layout", "flat"];
    assert_eq!(
        r.vcd(&flat),
        "$timescale 1fs $end\n$scope module cosim $end\n\
        $var wire 1 s1 \\d(trial[0]) $end\n$var real 64 s2 \\v(out) $end\n\
        $var wire 1 s3 \\d(trial[2]) $end\n$var wire 1 s4 \\d(ready) $end\n\
        $var wire 1 s5 \\d(trial[1]) $end\n$upscope $end\n$enddefinitions $end\n\
        #0\n1s1\n0s3\n0s5\n0s4\nr1.25e0 s2\n#125\nxs5\n#250\nzs1\n\
        #500\n1s3\n0s3\n#1000\n1s4\n#2000\nr-5e-1 s2\n"
    );
    for events in [&["--events", "edges"][..], &[]] {
        let mut expected = Cursor::new(Vec::new());
        let mut w = Fst::new(
            &mut expected,
            &[
                ("d(trial[0])", Wire),
                ("v(out)", Real),
                ("d(trial[2])", Wire),
                ("d(ready)", Wire),
                ("d(trial[1])", Wire),
            ],
        )
        .unwrap();
        if events.is_empty() {
            w.row(0, &[1., 1.25, 0., 0., 0.]).unwrap();
            w.row(1000, &[3., 1.25, 0., 1., 2.]).unwrap();
            w.row(2000, &[3., -0.5, 0., 1., 2.]).unwrap();
        } else {
            for (handle, value) in [1., 1.25, 0., 0., 0.].into_iter().enumerate() {
                w.change_at(0, handle, value).unwrap();
            }
            for (fs, handle, value) in [
                (125, 4, 2.),
                (250, 0, 3.),
                (500, 2, 1.),
                (500, 2, 0.),
                (1000, 3, 1.),
                (1000, 1, 1.25),
                (2000, 1, -0.5),
            ] {
                w.change_at(fs, handle, value).unwrap();
            }
        }
        w.finish().unwrap();
        assert_eq!(r.fst(&[&flat[..], events].concat()), expected.into_inner());
    }
}

#[test]
fn csv_keeps_original_run_numbers_and_sweep_axes_under_projection() {
    let r = Recording::new();
    let mut w = r.writer(&["temp", "vdd", "time_s", "v(out)", "v(other)"]);
    for (temp, vdd, end) in [(25., 1., 0.), (25., 1., 1.), (40., 1.2, 1.)] {
        w.start_run();
        w.row(&[temp, vdd, end, 3., 4.]).unwrap();
    }
    w.finish().unwrap();
    assert_eq!(
        r.export("csv", &[]),
        b"run,temp,vdd,time_s,v(out),v(other)\n0,25,1,0,3,4\n1,25,1,1,3,4\n2,40,1.2,1,3,4\n"
    );
    assert_eq!(
        r.export("csv", &["--start", "1", "--probe", "v(out)"]),
        b"run,temp,vdd,time_s,v(out)\n1,25,1,1,3\n2,40,1.2,1,3\n"
    );
    assert!(!r.run("csv", &["--trace-layout", "flat"]).status.success());
    assert!(!r
        .run(
            "fst",
            &["--trace-layout", "invalid", "--run", "0", "--out", "bad"]
        )
        .status
        .success());
}

#[test]
fn a_repeated_pin_before_the_last_initial_bit_preserves_startup_edges() {
    let r = Recording::bus();
    let path = r.0.join("edges");
    let events = fs::read_to_string(&path).unwrap();
    fs::write(
        path,
        format!("0.0000000000000000\ta2d\ttrial[0]\t0\n{events}"),
    )
    .unwrap();
    let vcd = r.vcd(&[]);
    // Scalar events retain both edges. The packed bus has one settled code.
    let flat = r.vcd(&["--trace-layout", "flat"]);
    assert!(flat.contains("#0\n0s1\n1s1\n"), "{flat}");
    assert!(vcd.contains("#0\n0s4\nr1.25e0 s2\nb001 s1\n#125"), "{vcd}");
}

#[test]
fn wide_sampled_buses_sort_by_numeric_index_and_keep_leading_zeros() {
    let r = Recording::new();
    let mut labels = vec![String::from("time_s")];
    labels.extend((0..129).map(|i| format!("d(data[{i}])")));
    let mut w = Writer::new(File::create(r.0.join("trace")).unwrap(), &labels).unwrap();
    let mut row = vec![0.; 130];
    row[1] = 1.;
    row[101] = 3.;
    w.row(&row).unwrap();
    w.finish().unwrap();

    let mut expected = Cursor::new(Vec::new());
    let mut fst = Fst::new_scoped(
        &mut expected,
        [
            Scope("cosim"),
            Scope("digital"),
            Var("data[128:0]", Vector(129)),
            Upscope,
            Upscope,
        ],
    )
    .unwrap();
    let mut bits = [b'0'; 129];
    bits[28] = b'z';
    bits[128] = b'1';
    fst.change_vector_at(0, 0, &bits).unwrap();
    fst.finish().unwrap();
    assert_eq!(r.fst(&[]), expected.into_inner());
}
