//! Exercise the published CLI and compare exact samples, file bytes and error paths.

use crate::wave_a::{json, Bench};
use std::fs::{self, File};
use zams_cli::xwf2::{Reader, Writer};

const HEADER: &str = "Title: XWF2 run 0\nPlotname: Transient Analysis\nFlags: real\n\
    No. Variables: 2\nNo. Points: 2\nVariables:\n\t0\ttime\ttime\n\t1\tv(out)\tvoltage\n";
const IMPORT: &[&str] = &["wave", "import", "test.raw", "--out", "test.zwf"];
const VCD: &[&str] = &[
    "wave",
    "export",
    "test.zwf",
    "--format",
    "vcd",
    "--events",
    "pins.events",
];

fn binary(values: &[f64]) -> Vec<u8> {
    let mut bytes = format!("{HEADER}Binary:\n").into_bytes();
    bytes.extend(values.iter().flat_map(|x| x.to_le_bytes()));
    bytes
}

fn record<const N: usize>(b: &Bench, labels: [&str; N], rows: &[[f64; N]]) {
    let file = File::create(b.0.join("test.zwf")).unwrap();
    let mut w = Writer::new(file, &labels.map(String::from)).unwrap();
    for row in rows {
        w.row(row).unwrap();
    }
    w.finish().unwrap();
}

fn reject(b: &Bench, args: &[&str], code: i32) {
    let out = b.run(args, code);
    assert!(out.stdout.is_empty(), "partial output for {args:?}");
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(
        !err.is_empty() && !err.contains("panicked"),
        "{args:?}: {err}"
    );
}

fn bad_raw(b: &Bench, bytes: &[u8], plot: &str) {
    fs::write(b.0.join("test.raw"), bytes).unwrap();
    b.put("test.zwf", "previous");
    reject(b, &[IMPORT, &["--plot", plot]].concat(), 3);
    assert_eq!(b.read("test.zwf"), b"previous");
}

#[test]
fn device_voltages_and_currents_round_trip_through_raw() {
    let b = Bench::new();
    b.put(
        "dev.sp",
        "device vectors
V1 in 0 SIN(0 1 1meg)
R1 in out 1k
M1 out in 0 0 mm w=10u l=1u
.model mm nmos level=1 vto=0.5 kp=100u
.save v(out) @r1[i] @m1[vgs]
.option savecurrents
.tran 0.1u 0.5u
.end",
    );
    b.run(&["dev.sp", "-o", "test.zwf", "-o", "direct.raw"], 0);
    let export = ["wave", "export", "test.zwf", "--format", "raw"];
    let raw = b.run(&export, 0).stdout;
    let header = String::from_utf8_lossy(&raw);
    for token in [
        "i(@m1[id])\tcurrent",
        "i(@r1[i])\tcurrent",
        "v(@m1[vgs])\tvoltage",
    ] {
        assert!(header.contains(token), "{header}");
    }
    b.run(&["wave", "import", "direct.raw", "--out", "test.zwf"], 0);
    assert_eq!(b.run(&export, 0).stdout, raw);
    for bad in ["i(@m1[])", "v(@[vgs])", "i(@m1[id],x)"] {
        record(&b, ["time_s", bad], &[[0., 1.]]);
        reject(&b, &export, 3);
    }
}

#[test]
fn complex_raw_frequency_is_the_sweep_for_binary_and_ascii() {
    let b = Bench::new();
    b.put(
        "ac.sp",
        "filter\nV1 in 0 AC 1\nR1 in o 1k\nC1 o 0 1n\n.ac lin 3 1k 3k\n.end",
    );
    let mut args = vec!["ac", "ac.sp", "--probe", "v(o)", "--raw-out", "test.raw"];
    for ascii in [false, true] {
        if ascii {
            args.push("--raw-ascii");
        }
        b.run(&args, 0);
        b.run(IMPORT, 0);
        let out = b.run(&["wave", "summary", "test.zwf", "--from", "2k"], 0);
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["analysis"].string(), "ac");
        assert_eq!(doc["points"].number(), 2.);
        assert_eq!(doc["t_start"].number(), 2000.);
        assert_eq!(doc["t_end"].number(), 3000.);
        let signals = doc["signals"].array();
        assert_eq!(signals.len(), 2);
        assert_eq!(signals[0]["name"].string(), "real(v(o))");
        assert_eq!(signals[1]["name"].string(), "imag(v(o))");
        let csv = b.run(&["wave", "export", "test.zwf", "--format", "csv"], 0);
        assert!(csv.stdout.starts_with(b"frequency,real(v(o)),imag(v(o))\n"));
    }
}

#[test]
fn raw_header_counts_flags_and_ascii_rows_fail_before_publication() {
    let b = Bench::new();
    let ascii = format!("{HEADER}Values:\n0 0\n -0\n1 1\n 2\n");
    for (from, to) in [
        ("Title:", "Untitled:"),
        ("Flags: real", "Flags:"),
        ("Flags: real", "Flags: real complex"),
        ("Flags: real", "Flags: real\nFlags: complex"),
        ("Flags: real", "Flags: real fastaccess"),
        ("Variables: 2", "Variables: 0"),
        ("Variables: 2", "Variables: 65536"),
        ("Variables: 2", "Variables: 18446744073709551615"),
        ("Points: 2", "Points: 18446744073709551616"),
        ("Points: 2", "Points: 9223372036854775808"),
        ("Points: 2", "Points: 1152921504606846976"),
        ("Points: 2", "Points: 0"),
        ("Points: 2", "Points: -2"),
        ("Points: 2", "Points: 1"),
        ("Points: 2", "Points: 3"),
        ("1\tv(out)", "0\tv(out)"),
        ("v(out)", "time_s"),
        ("v(out)", "v(\0out)"),
        ("Values:", "Data:"),
        ("0 0", "0"),
        ("1 1", "2 1"),
        ("1 1", "1 NaN"),
        ("1 1", "1 -Inf"),
        ("1 1", "1 -1"),
        ("1 1", "1 1,,"),
        (" 2\n", " 2 3\n"),
        (" 2\n", " junk\n"),
        (" 2\n", ""),
    ] {
        let bad = ascii.replace(from, to);
        assert_ne!(bad, ascii);
        bad_raw(&b, bad.as_bytes(), "0");
    }
    let complex = HEADER.replace("Flags: real", "Flags: complex");
    for values in ["0 0,0\n1,2\n1 1,0\n3\n", "0 0,,0\n1,2\n1 1,0\n3,4\n"] {
        bad_raw(&b, format!("{complex}Values:\n{values}").as_bytes(), "0");
    }
    let mut short = format!("{complex}Binary:\n").into_bytes();
    short.extend([0; 63]);
    bad_raw(&b, &short, "0");
}

#[test]
fn raw_binary_truncation_and_invalid_skipped_times_are_atomic() {
    let b = Bench::new();
    let valid = binary(&[
        0.,
        f64::from_le_bytes(*b"Title: x"),
        1.,
        f64::from_le_bytes(*b"Binary:\n"),
    ]);
    for cut in 1..=32 {
        bad_raw(&b, &valid[..valid.len() - cut], "0");
    }
    bad_raw(&b, &[&valid[..], b"!"].concat(), "0");
    bad_raw(&b, &valid, "1");
    for t in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.] {
        let bad = binary(&[0., 1., t, 3.]);
        let text = format!("{HEADER}Values:\n0 0 1\n1 {t} 3\n");
        for plot in [bad.as_slice(), text.as_bytes()] {
            bad_raw(&b, plot, "0");
            bad_raw(&b, &[&valid[..], plot].concat(), "0");
            bad_raw(&b, &[plot, &valid[..]].concat(), "1");
        }
    }
    let text = format!("{HEADER}Values:\n0 0 -0\n1 1 5e-324\n");
    fs::write(b.0.join("test.raw"), [&valid[..], text.as_bytes()].concat()).unwrap();
    reject(&b, IMPORT, 3);
    assert_eq!(b.read("test.zwf"), b"previous");
    b.run(&[IMPORT, &["--plot", "0"]].concat(), 0);
    let export = ["wave", "export", "test.zwf", "--format", "raw"];
    assert_eq!(b.run(&export, 0).stdout, valid);
    b.run(&[IMPORT, &["--plot", "1"]].concat(), 0);
    assert_eq!(
        b.run(&export, 0).stdout,
        binary(&[0., -0., 1., f64::from_bits(1)])
    );
}

#[test]
fn raw_time_validation_follows_the_declared_column_across_plot_formats() {
    let b = Bench::new();
    let psf = "HEADER\nTYPE\n\"r\" FLOAT DOUBLE\nSWEEP\n\"time\" \"r\"\nTRACE\n\
               \"v(out)\" \"r\"\nVALUE\n\"time\" 0\n\"v(out)\" 1\nEND\n";
    let swapped = HEADER
        .replace("time\ttime", "a\tvoltage")
        .replace("v(out)", "time_s");
    let text = format!("{swapped}Values:\n0 NaN 0\n1 -Inf 0\n");
    let valid = binary(&[0., 1., 1., 2.]);
    let mixed = [psf.as_bytes(), text.as_bytes(), &valid, b"  \t"].concat();
    fs::write(b.0.join("test.raw"), mixed).unwrap();
    b.run(&[IMPORT, &["--plot", "2"]].concat(), 0);
    assert_eq!(
        b.run(&["wave", "export", "test.zwf", "--format", "raw"], 0)
            .stdout,
        valid
    );
    bad_raw(
        &b,
        format!("{psf}{swapped}Values:\n0 0 1\n1 1 0\n").as_bytes(),
        "0",
    );
    let complex = HEADER.replace("Flags: real", "Flags: complex");
    let mut tail = format!("{psf}{complex}Binary:\n").into_bytes();
    tail.extend(
        [0., -0., 1., 1., f64::NAN, 1., 2., 2.]
            .into_iter()
            .flat_map(f64::to_le_bytes),
    );
    bad_raw(&b, &tail, "0");
}

#[test]
fn nonfinite_raw_signal_bits_survive_and_json_uses_null() {
    let b = Bench::new();
    let raw = binary(&[
        0.,
        f64::from_bits(0x7ff8_0000_0a00_0001),
        1.,
        f64::NEG_INFINITY,
    ]);
    fs::write(b.0.join("test.raw"), &raw).unwrap();
    b.run(IMPORT, 0);
    let output = b.run(&["wave", "export", "test.zwf", "--format", "raw"], 0);
    assert_eq!(output.stdout, raw);
    let out = b.run(
        &[
            "wave", "query", "test.zwf", "--probe", "v(out)", "--format", "json",
        ],
        0,
    );
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let rows = doc["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows.len(), 2);
    for row in rows {
        assert!(matches!(row.array()[1], json::Json::Null));
    }
}

#[test]
fn late_block_error_does_not_leak_a_partial_raw_plot() {
    let b = Bench::new();
    let rows: Vec<_> = (0..8193).map(|i| [f64::from(i), 1., 2.]).collect();
    record(&b, ["time_s", "v(a)", "v(b)"], &rows);
    let mut bytes = b.read("test.zwf");
    // The final sample block ends immediately before the segment tree.
    let footer = bytes.len() - 32;
    let index = u64::from_le_bytes(bytes[footer..footer + 8].try_into().unwrap()) as usize;
    bytes[index - 1] ^= 1;
    fs::write(b.0.join("test.zwf"), bytes).unwrap();
    let args = ["wave", "export", "test.zwf", "--format", "raw"];
    reject(&b, &args, 3);
    b.put("out.raw", "previous");
    reject(&b, &[&args[..], &["--out", "out.raw"]].concat(), 3);
    assert_eq!(b.read("out.raw"), b"previous");
}

#[test]
fn query_and_summary_require_named_signals_and_nonempty_inclusive_windows() {
    let b = Bench::new();
    record(
        &b,
        ["time_s", "v(p,n)", "i(src)", ""],
        &[
            [0., 1., 2., 0.],
            [1., -0., 3., 0.],
            [1., 4., 5., 0.],
            [2., 6., 7., 0.],
        ],
    );
    for (cmd, select, start, end) in [
        ("query", "--probe", "--start", "--end"),
        ("summary", "--signals", "--from", "--to"),
    ] {
        let base = ["wave", cmd, "test.zwf", select, "v(p,n)"];
        for args in [
            vec![start, "2", end, "1"],
            vec![start, "3"],
            vec![end, "-1"],
            vec![start, "1.1", end, "1.9"],
        ] {
            reject(&b, &[&base[..], &args].concat(), 3);
        }
        for bound in [start, end] {
            for bad in ["NaN", "inf", "-Inf", "1e309"] {
                reject(&b, &[&base[..], &[bound, bad]].concat(), 2);
            }
        }
        for bad in [
            "missing",
            "v(p,n),unknown",
            "v(p,n),",
            ",i(src)",
            "i(src), ,v(p,n)",
        ] {
            reject(&b, &[&base[..4], &[bad]].concat(), 3);
        }
        reject(&b, &[&base[..], &["--run", "1"]].concat(), 3);
    }
    let query = ["wave", "query", "test.zwf"];
    reject(&b, &query, 2);
    reject(&b, &[&query[..], &["--probe", " "]].concat(), 2);
    let cut = [
        &query[..],
        &[
            "--probe",
            "I(SRC),v(p,n),i(src)",
            "--start",
            "1",
            "--end",
            "1",
        ],
    ]
    .concat();
    assert_eq!(
        b.run(&cut, 0).stdout,
        b"time_s,i(src),\"v(p,n)\"\n1,3,-0\n1,5,4\n"
    );
    b.put("old.csv", "previous");
    reject(
        &b,
        &[
            &query[..],
            &["--probe", "i(src)", "--start", "3", "--out", "old.csv"],
        ]
        .concat(),
        3,
    );
    assert_eq!(b.read("old.csv"), b"previous");
    let summary = b.run(
        &[
            "wave",
            "summary",
            "test.zwf",
            "--signals",
            "v(p,n)",
            "--from",
            "1",
            "--to",
            "1",
        ],
        0,
    );
    assert!(String::from_utf8(summary.stdout)
        .unwrap()
        .contains("\"points\":2"));
}

fn bad_vcd(b: &Bench, events: &str) {
    b.put("pins.events", events);
    b.put("out.vcd", "previous");
    reject(b, VCD, 3);
    reject(b, &[VCD, &["--out", "out.vcd"]].concat(), 3);
    assert_eq!(b.read("out.vcd"), b"previous");
}

#[test]
fn vcd_rejects_bad_timebases_edges_and_four_state_values() {
    let b = Bench::new();
    record(&b, ["time_s", "d(q)"], &[[0., 0.], [2e-12, 1.]]);
    let first = "0.0000000000000000\ta2d\tq\t0\n";
    let last = "2.0000000000000000\ta2d\tq\t1\n";
    for header in [
        "#tick_fs=0\n",
        "#tick_fs=3\n",
        "#tick_fs=1000\r\r\n",
        "#tick_fs=1000\n#tick_fs=1\n",
        "#tick_fs=184467440737095516161234567890\n",
    ] {
        bad_vcd(&b, &format!("{header}{first}{last}"));
    }
    for middle in [
        "-1.0000000000000000\ta2d\tq\t1\n",
        "18446744073709551616.0000000000000000\ta2d\tq\t1\n",
        "1.000000000000000g\ta2d\tq\t0\n",
        "1.0000000000000000\ta2d\tq\t?\n",
        "1.0000000000000000\ta2d\tq\t10\n",
        "1.0000000000000000\ta2d\tq\t2\n",
        "1.0000000000000000\ta2d\tq\t0\r\r\n",
        "1.0000000000000000\ta2d\t\t0\n",
        "1.0000000000000000\ta2d\tunknown\t1\n",
        "1.0000000000000000\ta2d_real\tq\t7ff0000000000000\n",
        "1.0000000000000000\td2a\tq\t1\n",
        "1.0000000000000001\ta2d\tq\tx\n1.0000000000000000\ta2d\tq\t0\n",
    ] {
        bad_vcd(&b, &format!("{first}{middle}{last}"));
    }
    bad_vcd(&b, last);
    bad_vcd(&b, &format!("{first}{last}3.0000000000000000\ta2d\tq\t0\n"));
    let ok = format!("\u{feff}#tick_fs=1000\r\n{first}{last}");
    b.put("pins.events", &ok);
    let out = b.run(VCD, 0).stdout;
    assert!(out.ends_with(b"#0\n0s1\n#2000\n1s1\n"));
    reject(&b, &[VCD, &["--probe", "time_s"]].concat(), 3);
    record(&b, ["time_s", "d(q)"], &[[0., 0.], [0., 0.], [2e-12, 1.]]);
    bad_vcd(&b, &ok);
}

#[test]
fn vcd_requires_unique_nonempty_declarations_and_finite_voltages() {
    let b = Bench::new();
    record(&b, ["time_s"], &[[0.]]);
    bad_vcd(&b, "");
    record(&b, ["time_s", "v()"], &[[0., 1.]]);
    bad_vcd(&b, "");
    record(&b, ["time_s", "d()"], &[[0., 0.]]);
    bad_vcd(&b, "0.0000000000000000\ta2d\t\t0\n");
    record(&b, ["time_s", "v(a)", "v(a)"], &[[0., 1., 2.]]);
    bad_vcd(&b, "");
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        record(&b, ["time_s", "v(a)"], &[[0., 0.], [1e-12, value]]);
        bad_vcd(&b, "");
    }
    record(
        &b,
        ["time_s", "d(q[0])", "d(q[1])", "d(q[1:0])"],
        &[[0., 0., 0., 1.]],
    );
    bad_vcd(
        &b,
        "0.0000000000000000\ta2d\tq[0]\t0\n\
                 0.0000000000000000\ta2d\tq[1]\t0\n\
                 0.0000000000000000\ta2d\tq[1:0]\t1\n",
    );
    // Without packing, all three scalar names remain distinct.
    b.run(&[VCD, &["--trace-layout", "flat"]].concat(), 0);
}

#[test]
fn oversized_unterminated_event_is_bounded() {
    let b = Bench::new();
    record(&b, ["time_s", "v(a)"], &[[0., 1.]]);
    File::create(b.0.join("pins.events"))
        .unwrap()
        .set_len(17 << 20)
        .unwrap();
    let out = b.run(VCD, 3);
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8(out.stderr)
        .unwrap()
        .contains("oversized cosim event"));
}

#[test]
fn event_query_keeps_strict_record_framing_and_preserves_prior_csv() {
    let b = Bench::new();
    let log = "#tick_fs=1000\n0.0000000000000000\ta2d\tq\t0\n1.0000000000000000\ta2d\tq\t1\n";
    let base = [
        "wave",
        "query",
        "--events",
        "pins.events",
        "--out",
        "pins.csv",
    ];
    b.put("pins.events", log);
    b.run(
        &[
            &base[..],
            &["--signal", "q", "--start", "1p", "--end", "1p"],
        ]
        .concat(),
        0,
    );
    let previous = b.read("pins.csv");
    assert_eq!(
        previous,
        b"time_s,source,signal,old,new\n9.99999999999999980e-13,a2d,q,0,1\n"
    );
    reject(&b, &[&base[..], &["--signal", "missing"]].concat(), 3);
    for bad in [
        log.trim_end().to_owned(),
        log.replace('\n', "\r\n"),
        log.replace("q\t1", "q\0\t1"),
        log.replace("q\t1", "q\tZ"),
    ] {
        b.put("pins.events", &bad);
        reject(&b, &base, 3);
        assert_eq!(b.read("pins.csv"), previous);
    }
}

// Zams imports RAW and PSF. Independently decode the VCD emitted for this
// fixture, checking the full scope tree and carrying unchanged signals forward.
const DECLARATIONS: &str = "$timescale 1fs $end\n$scope module cosim $end\n\
    $scope module analog $end\n$var real 64 s1 \\v(out) $end\n$upscope $end\n\
    $scope module digital $end\n$var wire 2 s2 \\q[1:0] $end\n$upscope $end\n\
    $upscope $end\n$enddefinitions $end\n";

fn decode_vcd(text: &str) -> Option<Vec<[f64; 4]>> {
    let mut rows = Vec::new();
    let mut row = [f64::NAN; 4];
    let mut previous = None;
    for block in text
        .strip_prefix(DECLARATIONS)?
        .strip_prefix('#')?
        .split('#')
    {
        let mut lines = block.lines();
        let fs: u64 = lines.next()?.parse().ok()?;
        if previous.replace(fs).is_some_and(|last| last >= fs) {
            return None;
        }
        row[0] = fs as f64 / 1e15;
        for line in lines {
            if let Some(real) = line.strip_prefix('r') {
                row[1] = real.strip_suffix(" s1")?.parse().ok()?;
            } else {
                let bits = line.strip_prefix('b')?.strip_suffix(" s2")?;
                if bits.len() != 2 {
                    return None;
                }
                for (value, bit) in row[2..].iter_mut().zip(bits.bytes().rev()) {
                    *value = b"01xz".iter().position(|&b| b == bit)? as f64;
                }
            }
        }
        if row.iter().any(|v| !v.is_finite()) {
            return None;
        }
        rows.push(row);
    }
    Some(rows)
}

#[test]
fn scoped_vcd_round_trip_preserves_bus_order_and_four_states() {
    let b = Bench::new();
    let labels = ["time_s", "v(out)", "d(q[0])", "d(q[1])"];
    record(
        &b,
        labels,
        &[
            [0., -0., 0., 1.],
            [1e-12, 1.25, 2., 3.],
            [2e-12, 1.25, 3., 2.],
            [3e-12, -0.5, 1., 0.],
        ],
    );
    let original = b.read("test.zwf");
    let mut log = String::new();
    for (ps, bits) in ["01", "xz", "zx", "10"].iter().enumerate() {
        for (i, bit) in bits.chars().enumerate() {
            log.push_str(&format!("{ps}.0000000000000000\ta2d\tq[{i}]\t{bit}\n"));
        }
    }
    b.put("pins.events", &log);
    let vcd = String::from_utf8(b.run(VCD, 0).stdout).unwrap();
    assert_eq!(vcd, format!("{DECLARATIONS}#0\nr-0e0 s1\nb10 s2\n#1000\nr1.25e0 s1\nbzx s2\n#2000\nbxz s2\n#3000\nr-5e-1 s1\nb01 s2\n"));
    let rows = decode_vcd(&vcd).unwrap();
    record(&b, labels, &rows);
    assert_eq!(b.read("test.zwf"), original);
    assert_eq!(b.run(VCD, 0).stdout, vcd.as_bytes());
    for (from, to) in [
        ("1fs", "0ns"),
        ("$upscope $end\n", ""),
        ("wire 2", "wire 0"),
        ("s2 \\q", "s1 \\q"),
        ("#2000", "#900"),
        ("bzx", "bz?"),
    ] {
        let damaged = vcd.replacen(from, to, 1);
        assert!(decode_vcd(&damaged).is_none());
        // The CLI's RAW/PSF importer must also fail closed on these inputs.
        b.put("damaged.vcd", &damaged);
        reject(
            &b,
            &["wave", "import", "damaged.vcd", "--out", "test.zwf"],
            3,
        );
        assert_eq!(b.read("test.zwf"), original);
    }
}

#[test]
fn one_and_four_workers_match_across_raw_encodings_wave_queries_and_vcd() {
    let b = Bench::new();
    b.put(
        "rc.sp",
        "Filter\nV1 in 0 dc 0 ac 1 pulse(0 1 0 1p 1p 4p 10p)\n\
        R1 in out 1k\nC1 out 0 5f\n.tran 1p 8p\n.ac lin 33 1k 100k\n.end\n",
    );
    b.put("pins.events", "");
    let run = |threads| {
        let mut artifacts = Vec::new();
        for cmd in ["sim", "ac"] {
            let mut reference = None;
            for ascii in [false, true] {
                let mut args = vec![
                    cmd,
                    "--netlist",
                    "rc.sp",
                    "--probe",
                    "v(out),v(in)",
                    "--threads",
                    threads,
                    "--raw-out",
                    "test.raw",
                ];
                if cmd == "sim" {
                    args.extend(["--wave-out", "native.zwf"]);
                }
                if ascii {
                    args.push("--raw-ascii");
                }
                artifacts.push(b.run(&args, 0).stdout);
                artifacts.push(b.read("test.raw"));
                b.run(IMPORT, 0);
                let bytes = b.read("test.zwf");
                if let Some(first) = reference.replace(bytes.clone()) {
                    assert_eq!(first, bytes);
                }
                let reader = Reader::open(std::io::Cursor::new(&bytes)).unwrap();
                if cmd == "sim" {
                    assert_eq!(reader.rows(), 9);
                    assert_eq!(b.read("native.zwf"), bytes);
                    for args in [
                        VCD,
                        &["wave", "export", "test.zwf", "--format", "raw"],
                        &[
                            "wave",
                            "query",
                            "test.zwf",
                            "--probe",
                            "v(in),v(out)",
                            "--start",
                            "1p",
                            "--end",
                            "5p",
                        ],
                        &["wave", "summary", "test.zwf", "--from", "1p", "--to", "5p"],
                    ] {
                        let out = b.run(args, 0);
                        assert!(!out.stdout.is_empty());
                        artifacts.push(out.stdout);
                    }
                } else {
                    assert_eq!(reader.rows(), 33);
                    assert_eq!(&reader.labels()[2..4], ["real(v(out))", "imag(v(out))"]);
                }
                artifacts.push(bytes);
            }
        }
        artifacts
    };
    assert_eq!(run("1"), run("4"));
}
