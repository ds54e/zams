//! Independent SPICE3 reader. Compare both encodings by IEEE-754 bits so
//! signed zero, component order and the exact boundaries between plots matter.
use super::Fixture;
use std::fmt::Write;
use std::fs;
use std::io::{BufRead, Cursor, Read};
use std::process::{Command, Output};

#[derive(Debug, PartialEq)]
struct Plot {
    title: String,
    name: String,
    variables: Vec<(String, String)>,
    complex: bool,
    rows: Vec<Vec<u64>>,
}

fn read_plots(bytes: &[u8], ascii: bool) -> Vec<Plot> {
    let mut input = Cursor::new(bytes);
    let mut plots = Vec::new();
    while input.position() < bytes.len() as u64 {
        let mut line = String::new();
        let mut field = |key: &str| {
            line.clear();
            input.read_line(&mut line).unwrap();
            assert!(line.ends_with('\n') && line.is_ascii(), "{line:?}");
            line.strip_prefix(key)
                .unwrap_or_else(|| panic!("expected {key}, got {line}"))
                .trim_end()
                .to_owned()
        };
        let title = field("Title: ");
        assert!(!field("Date: ").is_empty());
        assert!(field("Command: ").contains("ngspice"));
        let name = field("Plotname: ");
        let complex = match field("Flags: ").as_str() {
            "real" => false,
            "complex" => true,
            flags => panic!("invalid flags {flags}"),
        };
        let width: usize = field("No. Variables: ").parse().unwrap();
        let count: usize = field("No. Points: ").parse().unwrap();
        assert_eq!(field("Variables:"), "");
        let variables = (0..width)
            .map(|i| {
                let var = field(&format!("\t{i}\t"));
                let (name, kind) = var.split_once('\t').unwrap();
                assert!(!name.is_empty() && !name.contains(char::is_whitespace));
                (name.to_owned(), kind.to_owned())
            })
            .collect();
        assert_eq!(field(""), if ascii { "Values:" } else { "Binary:" });
        let components = if complex { 2 } else { 1 };
        let mut rows = Vec::new();
        for point in 0..count {
            let mut row = Vec::new();
            if ascii {
                for col in 0..width {
                    line.clear();
                    input.read_line(&mut line).unwrap();
                    let (index, values) =
                        line.strip_suffix('\n').unwrap().split_once('\t').unwrap();
                    if col == 0 {
                        assert_eq!(index.parse::<usize>().unwrap(), point);
                    } else {
                        assert_eq!(index, "");
                    }
                    assert_eq!(values.split(',').count(), components);
                    row.extend(
                        values
                            .split(',')
                            .map(|v| v.parse::<f64>().unwrap().to_bits()),
                    );
                }
                let mut separator = [0];
                input.read_exact(&mut separator).unwrap();
                assert_eq!(separator, *b"\n");
            } else {
                for _ in 0..width * components {
                    let mut word = [0; 8];
                    input.read_exact(&mut word).unwrap();
                    row.push(u64::from_le_bytes(word));
                }
            }
            rows.push(row);
        }
        plots.push(Plot {
            title,
            name,
            variables,
            complex,
            rows,
        });
    }
    plots
}

fn invoke(f: &Fixture, cmd: &str, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args([cmd, "--netlist", "deck.sp"])
        .args(args)
        .output()
        .unwrap()
}

const RAW_FILES: [(bool, &str); 2] = [(false, "binary.raw"), (true, "ascii.raw")];

fn round_trip(f: &Fixture, cmd: &str, deck: &str, args: &[&str]) -> (Vec<Plot>, String) {
    fs::write(f.0.join("deck.sp"), deck).unwrap();
    let mut first = None;
    for (ascii, file) in RAW_FILES {
        let mut previous = None;
        for workers in ["1", "20"] {
            let mut flags = args.to_vec();
            flags.extend(["--threads", workers, "--raw-out", file]);
            if ascii {
                flags.push("--raw-ascii");
            }
            let output = invoke(f, cmd, &flags);
            assert!(output.status.success(), "{output:?}");
            let bytes = fs::read(f.0.join(file)).unwrap();
            if let Some(previous) = &previous {
                assert_eq!(previous, &bytes);
            }
            let actual = (
                read_plots(&bytes, ascii),
                String::from_utf8(output.stdout).unwrap(),
            );
            if let Some(expected) = &first {
                assert_eq!(expected, &actual);
            } else {
                first = Some(actual);
            }
            previous = Some(bytes);
        }
    }
    first.unwrap()
}

fn csv_bits(csv: &str) -> Vec<Vec<u64>> {
    csv.lines()
        .skip(1)
        .map(|line| {
            line.split(',')
                .map(|v| v.parse::<f64>().unwrap().to_bits())
                .collect()
        })
        .collect()
}

fn variables(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
    pairs
        .iter()
        .map(|&(label, unit)| (label.to_owned(), unit.to_owned()))
        .collect()
}

#[test]
fn transient_plots_follow_xwf_samples_on_both_grids() {
    let f = Fixture::new();
    for grid in ["print", "accepted"] {
        let (plots, stdout) = round_trip(&f, "sim",
            "steps\n.step param bias list 2 1\nVin in 0 {bias}\nR1 in out 2k\nR2 out 0 2k\n.tran 1u 4u\n.end",
            &["--wave-grid", grid, "--probe", "V(out),I(Vin)", "--wave-out", "trace"]);
        assert!(stdout.is_empty());
        assert_eq!(plots.len(), 2);
        for (run, plot) in plots.iter().enumerate() {
            assert_eq!(plot.name, "Transient Analysis");
            assert!(!plot.complex);
            assert!(plot.title.contains(&format!("bias={}", 2 - run)));
            assert_eq!(
                plot.variables,
                variables(&[
                    ("time", "time"),
                    ("v(out)", "voltage"),
                    ("i(vin)", "current")
                ])
            );
            let csv = String::from_utf8(f.success(&[
                "query",
                "trace",
                "--run",
                &run.to_string(),
                "--probe",
                "v(out),i(vin)",
            ]))
            .unwrap();
            assert_eq!(plot.rows, csv_bits(&csv));
            assert!(!plot.rows.is_empty());
            assert_eq!(plot.rows[0][0], 0, "{grid}");
        }
    }
}

#[test]
fn accepted_grid_clips_the_first_chord_at_tran_start() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "startup overshoot
V1 a 0 PWL(0 0 0.5u 1.8 1u 1.8 1.2u 1 2u 1)
V2 ramp 0 PWL(0 0 2u 2)
R1 a 0 1k
.tran 10n 2u 1.5u 10n
.meas tran pk max v(a)
.meas tran av avg v(a)
.end",
    )
    .unwrap();
    let record = |workers, extra: &[&str]| {
        let args = [
            "--probe",
            "v(a),v(ramp)",
            "--wave-grid",
            "accepted",
            "--wave-out",
            "a.xwf2",
            "--raw-out",
            "a.raw",
            "--threads",
            workers,
        ];
        let out = invoke(&f, "sim", &[args.as_slice(), extra].concat());
        assert!(out.status.success(), "{out:?}");
        let log = String::from_utf8_lossy(&out.stderr);
        if extra.contains(&"--verify-cold") {
            assert!(log.contains("cache_hit=true"), "{log}");
            assert!(log.contains("verify_cold_0_ulp=true"), "{log}");
        }
        for name in ["pk", "av"] {
            let prefix = format!("{name} = ");
            let value = log
                .lines()
                .find_map(|line| line.strip_prefix(&prefix))
                .unwrap();
            assert_eq!(value.parse::<f64>().unwrap(), 1.);
        }
        ["a.xwf2", "a.raw"].map(|file| fs::read(f.0.join(file)).unwrap())
    };
    let files = record("1", &[]);
    for workers in ["1", "4"] {
        let save = ["--save-state", "state", "--save-at", "1u"];
        assert_eq!(files, record(workers, &save));
        assert_eq!(files, record(workers, &["--restart", "state"]));
        let cache = ["--incremental", "--cache-dir", workers];
        assert_eq!(files, record(workers, &cache));
        assert_eq!(files, record(workers, &cache));
        assert_eq!(
            files,
            record(workers, &[&cache[..], &["--verify-cold"]].concat())
        );
    }
    let query = f.success(&["query", "a.xwf2", "--probe", "v(a),v(ramp)"]);
    let rows = csv_bits(std::str::from_utf8(&query).unwrap());
    assert_eq!(read_plots(&files[1], false)[0].rows, rows);
    assert_eq!(f64::from_bits(rows[0][0]), 1.5e-6);
    assert!((f64::from_bits(rows[0][2]) - 1.5).abs() < 1e-14);
    for (name, op) in [("pk", "max"), ("av", "avg")] {
        let card = format!("tran {name} {op} v(a)");
        let report = f.post(&["meas", "a.xwf2", "--meas", &card]);
        assert_eq!(report["measurements"][name].number(), 1.);
    }
    let report = f.post(&["soa", "a.xwf2", "--probe", "v(a)", "--limit", "1.2"]);
    assert!(matches!(report["violated"], super::json::Json::False));
}

#[test]
fn accepted_grid_keeps_both_limits_of_a_source_jump_at_tran_start() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "delayed carrier
Vfm fm 0 SFFM(0 1 5 0 1 .25 0 90)
Rfm fm 0 1
.tran .01 .5 .25
.end",
    )
    .unwrap();
    let record = |workers| {
        let out = invoke(
            &f,
            "sim",
            &[
                "--probe",
                "v(fm)",
                "--wave-grid",
                "accepted",
                "--wave-out",
                "jump.zwf",
                "--raw-out",
                "jump.raw",
                "--threads",
                workers,
            ],
        );
        assert!(out.status.success(), "{out:?}");
        ["jump.zwf", "jump.raw"].map(|file| fs::read(f.0.join(file)).unwrap())
    };
    let files = record("1");
    assert_eq!(files, record("4"));
    let query = f.success(&["query", "jump.zwf", "--probe", "v(fm)"]);
    let rows = csv_bits(std::str::from_utf8(&query).unwrap());
    assert_eq!(rows[0], [0.25_f64.to_bits(), 0.0_f64.to_bits()]);
    assert_eq!(rows[1], [0.25_f64.to_bits(), 1.0_f64.to_bits()]);
    assert!(f64::from_bits(rows[2][0]) > 0.25);
    // SPICE3 keeps the settled value where the native recording has both.
    assert_eq!(read_plots(&files[1], false)[0].rows, rows[1..]);
}

#[test]
fn transient_raw_defaults_follow_each_step_and_alter_topology() {
    let f = Fixture::new();
    let base = "vary topology\nV1 a 0 1\nR1 a 0 1k\n.tran 1n 2n";
    let extra = "V2 b 0 2\nR2 b 0 1k";
    for sweep in [
        format!(".step param enabled list 0 1 0\n.if enabled\n{extra}\n.endif"),
        format!(".alter expanded\n{extra}\n.alter original"),
    ] {
        for currents in [false, true] {
            let option = if currents { ".option savecurrents" } else { "" };
            let deck = format!("{base}\n{option}\n{sweep}\n.end");
            let (plots, stdout) = round_trip(&f, "sim", &deck, &[]);
            assert!(stdout.is_empty());
            assert_eq!(plots.len(), 3);
            for (i, plot) in plots.iter().enumerate() {
                let mut expected = vec![("time", "time"), ("v(a)", "voltage")];
                if i == 1 {
                    expected.push(("v(b)", "voltage"));
                }
                expected.push(("i(v1)", "current"));
                if i == 1 {
                    expected.push(("i(v2)", "current"));
                }
                assert_eq!(plot.variables, variables(&expected));
                assert_eq!(plot.rows.len(), 3);
                if i == 1 {
                    for row in &plot.rows {
                        assert_eq!(f64::from_bits(row[2]), 2.);
                        assert!((f64::from_bits(*row.last().unwrap()) + 0.002).abs() < 1e-12);
                    }
                }
            }
        }
    }
}

#[test]
fn combined_wave_and_raw_reject_changed_columns_before_publication() {
    let f = Fixture::new();
    let deck = "changed node\nV1 a 0 1\n.tran 1n 2n\n.alter other\nV1 b 0 2\n.end";
    fs::write(f.0.join("deck.sp"), deck).unwrap();
    let args = ["--raw-out", "trace.raw", "--wave-out", "trace.xwf"];
    let output = invoke(&f, "sim", &args);
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("inconsistent sweep output columns"),
        "{output:?}"
    );
    assert!(!f.0.join("trace.raw").exists() && !f.0.join("trace.xwf").exists());
    let (plots, _) = round_trip(
        &f,
        "sim",
        deck,
        &["--probe", "i(v1)", "--wave-out", "trace.xwf"],
    );
    assert_eq!(plots.len(), 2);
}

#[test]
fn dc_preserves_signed_zero_repeats_and_source_units() {
    let f = Fixture::new();
    for (src, axis, kind) in [
        ("V1", "v(v-sweep)", "voltage"),
        ("I1", "i(i-sweep)", "current"),
    ] {
        let (plots, csv) = round_trip(
            &f,
            "dc",
            &format!("list\n{src} a 0 0\nR1 a 0 1k\n.dc {src} LIST -0 0.1 0.1 -0.2\n.end"),
            &["--probe", "v(a)"],
        );
        assert_eq!(plots.len(), 1);
        let plot = &plots[0];
        assert_eq!(plot.name, "DC transfer characteristic");
        assert!(!plot.complex);
        assert_eq!(
            plot.variables,
            variables(&[(axis, kind), ("v(a)", "voltage")])
        );
        assert_eq!(plot.rows.len(), 4);
        assert_eq!(plot.rows[0][0], (-0.0f64).to_bits());
        assert_eq!(plot.rows, csv_bits(&csv));
    }
}

#[test]
fn rebuilt_dc_keeps_one_scale_per_inner_curve() {
    let f = Fixture::new();
    for (sweep, axis, unit, points, curves) in [
        ("temp 0 100 50", "temp-sweep", "temperature", 3, 1),
        ("temp list 50 0 50", "temp-sweep", "temperature", 3, 1),
        ("R1 1k 3k 1k", "res-sweep", "resistance", 3, 1),
        ("R1 1k 2k 1k V1 0 1 1", "res-sweep", "resistance", 2, 2),
    ] {
        let deck = format!(
            "divider\nV1 in 0 1\nR1 in out 1k tc1=1m\nR2 out 0 1k\n.dc {sweep}\n.save v(out)\n.end"
        );
        let (plots, csv) = round_trip(&f, "dc", &deck, &["--probe", "v(out)"]);
        let rows = csv_bits(&csv);
        assert_eq!(plots.len(), curves);
        assert_eq!(rows.len(), curves * points);
        for (i, plot) in plots.iter().enumerate() {
            assert_eq!(plot.name, "DC transfer characteristic");
            let outer = if curves > 1 {
                format!(" v1={i}")
            } else {
                String::new()
            };
            assert_eq!(plot.title, format!("Zams run {i}{outer}"));
            assert_eq!(
                plot.variables,
                variables(&[(axis, unit), ("v(out)", "voltage")])
            );
            assert_eq!(plot.rows.len(), points);
            for (j, row) in plot.rows.iter().enumerate() {
                assert_eq!(row, &rows[i * points + j][usize::from(curves > 1)..]);
            }
        }
    }
}

#[test]
fn rebuilt_dc_samples_device_saves_at_each_resistance() {
    let f = Fixture::new();
    let deck = "divider
V1 in 0 1
R1 in out 1k
R2 out 0 1k
.dc R1 list 2k 1k 3k
.save v(out) @r1[i]
.meas dc v.pk MAX v(out)
.end";
    let (plots, csv) = round_trip(&f, "dc", deck, &[]);
    assert!(csv.starts_with("r1,v(in),v(out),i(v1)\n"));
    assert_eq!(plots.len(), 1);
    assert_eq!(
        plots[0].variables,
        variables(&[
            ("res-sweep", "resistance"),
            ("v(out)", "voltage"),
            ("i(@r1[i])", "current"),
        ])
    );
    assert_eq!(plots[0].rows.len(), 3);
    for (row, r) in plots[0].rows.iter().zip([2000., 1000., 3000.]) {
        assert_eq!(f64::from_bits(row[0]), r);
        assert!((f64::from_bits(row[1]) - 1000. / (1000. + r)).abs() < 1e-14);
        assert!((f64::from_bits(row[2]) - 1. / (1000. + r)).abs() < 1e-16);
    }
}

#[test]
fn ac_writes_cartesian_pairs_including_frequency_in_deck_order() {
    let f = Fixture::new();
    let (plots, csv) = round_trip(&f, "ac",
        "filter\n.step param r list 2k 1k 3k\nVin in 0 dc 0 ac 1\nR1 in out {r}\nC1 out 0 1u\n.ac lin 5 10 1000\n.end",
        &["--probe", "v(out),i(vin)"]);
    assert_eq!(plots.len(), 3);
    let rows = csv_bits(&csv);
    for (run, plot) in plots.iter().enumerate() {
        assert_eq!(plot.name, "AC Analysis");
        assert!(plot.complex);
        assert_eq!(
            plot.variables,
            variables(&[
                ("frequency", "frequency"),
                ("v(out)", "voltage"),
                ("i(vin)", "current")
            ])
        );
        assert_eq!(plot.rows.len(), 5);
        assert!(f64::from_bits(plot.rows[0][3]) < 0.);
        for (i, row) in plot.rows.iter().enumerate() {
            let expected = &rows[run * 5 + i];
            assert_eq!(expected[0], [2000f64, 1000., 3000.][run].to_bits());
            assert_eq!(
                row,
                &[
                    expected[1],
                    0,
                    expected[2],
                    expected[3],
                    expected[6],
                    expected[7]
                ]
            );
        }
    }
}

#[test]
fn stepped_nested_dc_uses_inner_scale_and_default_signals() {
    let f = Fixture::new();
    let (plots, csv) = round_trip(&f, "dc",
        "grid\n.step param r list 2k 1k\nVin in 0 0\nI1 0 out 0\nR1 in out {r}\nR2 out 0 1k\n.dc Vin 0 1 0.5 I1 0 1m 1m\n.end", &[]);
    assert_eq!(plots.len(), 2);
    let rows = csv_bits(&csv);
    for (run, plot) in plots.iter().enumerate() {
        assert_eq!(
            plot.variables,
            variables(&[
                ("v(v-sweep)", "voltage"),
                ("i(i-outer)", "current"),
                ("v(in)", "voltage"),
                ("v(out)", "voltage"),
                ("i(vin)", "current")
            ])
        );
        assert_eq!(plot.rows.len(), 6);
        for (i, row) in plot.rows.iter().enumerate() {
            let expected = &rows[6 * run + i];
            assert_eq!(
                row,
                &[
                    expected[2],
                    expected[1],
                    expected[3],
                    expected[4],
                    expected[5]
                ]
            );
        }
    }
}

#[test]
fn single_ac_plot_preserves_parallel_frequency_order() {
    let f = Fixture::new();
    let (plots, csv) = round_trip(
        &f,
        "ac",
        "filter\nVin in 0 ac 1\nR1 in out 1k\nC1 out 0 1u\n.ac lin 101 1 10001\n.end",
        &["--probe", "v(out)"],
    );
    assert_eq!(plots.len(), 1);
    assert_eq!(plots[0].rows.len(), 101);
    for (row, expected) in plots[0].rows.iter().zip(csv_bits(&csv)) {
        assert_eq!(row, &[expected[0], 0, expected[1], expected[2]]);
    }
}

fn check_ngspice(f: &Fixture, file: &str, prefix: &str, scale: &str, plots: &[Plot]) {
    // Indexed print avoids table wrapping. Request enough digits to recover
    // every double, including negative imaginary components.
    let mut script = format!("readback\n.control\nset numdgt=18\nload {file}\n");
    for (run, plot) in plots.iter().enumerate() {
        writeln!(script, "setplot {prefix}{}", run + 1).unwrap();
        writeln!(script, "echo $curplot $curplotname $curplottitle").unwrap();
        writeln!(script, "print length({scale})").unwrap();
        for i in 0..plot.rows.len() {
            writeln!(script, "print {scale}[{i}] v(out)[{i}] i(vin)[{i}]").unwrap();
        }
    }
    script.push_str("quit\n.endc\n.end\n");
    fs::write(f.0.join("load.cir"), script).unwrap();
    let output = Command::new("ngspice")
        .current_dir(&f.0)
        .env("LC_ALL", "C")
        .args(["-n", "-b", "load.cir"])
        .output()
        .unwrap();
    // ngspice can exit successfully after a failed load or print.
    assert!(output.status.success(), "{output:?}");
    let stdout = String::from_utf8_lossy(&output.stdout);
    let mut values = stdout.lines().filter_map(|line| line.split_once(" = "));
    let mut printed = |expr: &str| {
        let (label, value) = values
            .next()
            .unwrap_or_else(|| panic!("missing {expr}: {output:?}"));
        assert_eq!(label, expr, "{output:?}");
        value
            .split(',')
            .map(|s| s.trim().parse::<f64>().unwrap().to_bits())
    };
    for (run, plot) in plots.iter().enumerate() {
        let header = format!("{prefix}{} {} {}", run + 1, plot.name, plot.title);
        assert!(
            stdout.lines().any(|line| line == header),
            "{header}: {output:?}"
        );
        assert!(printed(&format!("length({scale})")).eq([(plot.rows.len() as f64).to_bits()]));
        for (i, row) in plot.rows.iter().enumerate() {
            let mut bits = Vec::new();
            for name in [scale, "v(out)", "i(vin)"] {
                bits.extend(printed(&format!("{name}[{i}]")));
            }
            assert_eq!(&bits, row, "{file} {header} point {i}");
        }
    }
    assert_eq!(values.next(), None);
}

#[test]
fn ngspice_loads_binary_and_ascii_stepped_tran_dc_and_complex_ac() {
    match Command::new("ngspice").arg("--version").output() {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("skipping raw readback: ngspice is not on PATH");
            return;
        }
        result => {
            let version = result.unwrap();
            assert!(version.status.success(), "{version:?}");
            eprintln!("{}", String::from_utf8_lossy(&version.stdout));
        }
    }
    let f = Fixture::new();
    let deck = "stepped filter
.step param r list 2k 1k
Vin in 0 dc 0 ac 1 pulse(0 1 0 1u 1u 3u 8u)
R1 in out {r}
R2 out 0 1k
C1 out 0 1n
.tran 1u 4u
.dc Vin LIST -0 0.1 -0.2
.ac lin 3 10 100000
.end";
    for (cmd, prefix, scale, count) in [
        ("sim", "tran", "time", 5),
        ("dc", "dc", "v(v-sweep)", 3),
        ("ac", "ac", "frequency", 3),
    ] {
        let (plots, _) = round_trip(&f, cmd, deck, &["--probe", "v(out),i(vin)"]);
        assert_eq!(plots.len(), 2);
        for (run, plot) in plots.iter().enumerate() {
            assert_eq!(
                plot.title,
                format!("Zams run {run} r={}", [2000, 1000][run])
            );
            assert_eq!(plot.rows.len(), count);
            assert_eq!(plot.complex, cmd == "ac");
            if cmd == "dc" {
                assert_eq!(plot.rows[0][0], (-0.0f64).to_bits());
            }
        }
        for (_, file) in RAW_FILES {
            check_ngspice(&f, file, prefix, scale, &plots);
        }
    }
}

#[test]
fn control_run_write_matches_default_spice3_without_output_flags() {
    let f = Fixture::new();
    for (cmd, card) in [
        ("sim", ".tran 1u 5u"),
        ("dc", ".dc Vin LIST -0 0.1 0.1 -0.2"),
        ("ac", ".ac lin 101 10 10000"),
    ] {
        let deck = format!(
            "** sch_path: rc.sch
Vin in 0 dc 1 ac 1 pulse(0 1 0 1u 1u 3u 8u)
R1 in out 1k
C1 out 0 1n
{card}
.control
run
write out.raw
quit
.endc
.end"
        );
        fs::write(f.0.join("deck.sp"), deck).unwrap();
        let path = f.0.join("out.raw");
        let mut reference = None;
        for args in [&[][..], &["--threads", "1"], &["--threads", "20"]] {
            let output = invoke(&f, cmd, args);
            assert!(output.status.success(), "{output:?}");
            let bytes = fs::read(&path).unwrap();
            fs::remove_file(&path).unwrap();
            let plots = read_plots(&bytes, false);
            assert_eq!(plots.len(), 1);
            assert_eq!(plots[0].variables.len(), 4);
            assert!(!plots[0].rows.is_empty());
            assert_eq!(plots[0].complex, cmd == "ac");
            assert_eq!(reference.get_or_insert_with(|| bytes.clone()), &bytes);
        }
        let output = invoke(&f, cmd, &["--raw-out", "reference.raw"]);
        assert!(output.status.success(), "{output:?}");
        assert!(!path.exists());
        assert_eq!(
            reference.unwrap(),
            fs::read(f.0.join("reference.raw")).unwrap()
        );
    }
}

#[test]
fn control_write_and_wrdata_share_ordered_stepped_samples() {
    let f = Fixture::new();
    fs::write(
        f.0.join("outputs.inc"),
        r#".control
run
set filetype = ASCII wr_singlescale
write "Selected Result.raw" v(out) i(Vin)
set filetype=binary
write selected.raw v(out),i(Vin)
set wr_vecnames numdgt=17
wrdata "wave;form.dat" i(Vin)
+ v(out)
quit
write skipped.raw
.endc"#,
    )
    .unwrap();
    let deck = "stepped filter
.step param r list 2k 1k
Vin in 0 dc 0 ac 1 pulse(0 1 0 1u 1u 3u 8u)
R1 in out {r}
R2 out 0 1k
C1 out 0 1n
.tran 1u 4u
.dc Vin LIST -0 0.1 -0.2
.ac lin 3 10 100000
.include outputs.inc
.end";
    fs::write(f.0.join("deck.sp"), deck).unwrap();
    let ngspice = Command::new("ngspice")
        .arg("--version")
        .output()
        .is_ok_and(|o| String::from_utf8_lossy(&o.stdout).contains("ngspice-47"));
    for (cmd, prefix, scale, axis) in [
        ("sim", "tran", "time", "time"),
        ("dc", "dc", "v(v-sweep)", "v-sweep"),
        ("ac", "ac", "frequency", "frequency"),
    ] {
        let mut reference = None;
        for workers in ["1", "20"] {
            let output = invoke(&f, cmd, &["--threads", workers]);
            assert!(output.status.success(), "{output:?}");
            assert!(!f.0.join("skipped.raw").exists());
            let files = ["selected.raw", "Selected Result.raw", "wave;form.dat"];
            let bytes = files.map(|name| fs::read(f.0.join(name)).unwrap());
            assert_eq!(reference.get_or_insert_with(|| bytes.clone()), &bytes);
            let plots = read_plots(&bytes[0], false);
            assert_eq!(plots, read_plots(&bytes[1], true));
            assert_eq!(plots.len(), 2);
            let mut lines = std::str::from_utf8(&bytes[2]).unwrap().lines();
            for plot in &plots {
                let names = if plot.complex {
                    "i(Vin) i(Vin) v(out) v(out)"
                } else {
                    "i(Vin) v(out)"
                };
                assert_eq!(lines.next().unwrap(), format!("{axis} {names}"));
                for row in &plot.rows {
                    let data: Vec<_> = lines
                        .next()
                        .unwrap()
                        .split_whitespace()
                        .map(|x| x.parse::<f64>().unwrap().to_bits())
                        .collect();
                    if plot.complex {
                        assert_eq!(data, [row[0], row[4], row[5], row[2], row[3]]);
                    } else {
                        assert_eq!(data, [row[0], row[2], row[1]]);
                    }
                }
            }
            assert!(lines.next().is_none());
            if ngspice && workers == "20" {
                check_ngspice(&f, files[0], prefix, scale, &plots);
                fs::rename(f.0.join(files[1]), f.0.join("selected-ascii.raw")).unwrap();
                check_ngspice(&f, "selected-ascii.raw", prefix, scale, &plots);
            }
        }
    }
}

#[test]
fn control_files_follow_their_analysis_and_transient_window() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "multiple plots
Vin in 0 dc 1 ac 1
R1 in out 1k
R2 out 0 1k
.control
dc Vin 0 1 0.5
write bias.raw
ac lin 5 10 100
write response.raw
tran 1u 2u
write short.raw
tran 1u 4u
write long.raw
quit
.endc
.end",
    )
    .unwrap();
    for (cmd, outputs) in [
        ("dc", &[("bias.raw", 3)][..]),
        ("ac", &[("response.raw", 5)][..]),
        ("sim", &[("short.raw", 3), ("long.raw", 5)][..]),
    ] {
        let output = invoke(&f, cmd, &[]);
        assert!(output.status.success(), "{output:?}");
        for &(name, count) in outputs {
            let path = f.0.join(name);
            let plots = read_plots(&fs::read(&path).unwrap(), false);
            assert_eq!(plots.len(), 1);
            assert_eq!(plots[0].rows.len(), count);
            fs::remove_file(path).unwrap();
        }
        for name in ["bias.raw", "response.raw", "short.raw", "long.raw"] {
            assert!(!f.0.join(name).exists(), "{cmd} wrote {name}");
        }
    }
}

#[test]
fn control_single_transient_run_inherits_each_alter_case() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "cases
V1 out 0 1
R1 out 0 1k
.control
tran 1u 2u
write both.raw v(out)
.endc
.alter changed
V1 out 0 2
.end",
    )
    .unwrap();
    let output = invoke(&f, "sim", &[]);
    assert!(output.status.success(), "{output:?}");
    let plots = read_plots(&fs::read(f.0.join("both.raw")).unwrap(), false);
    assert_eq!(plots.len(), 2);
    for (plot, value) in plots.iter().zip([1., 2.]) {
        assert_eq!(plot.rows.len(), 3);
        assert!(plot.rows.iter().all(|row| f64::from_bits(row[1]) == value));
    }
}

#[test]
fn control_op_and_dc_write_distinct_bias_and_sweep_in_either_order() {
    let f = Fixture::new();
    let op = "op\nwrite op.raw v(out)\nwrdata op.dat i(V1)";
    let dc = "dc V1 0 1 0.5\nwrite dc.raw v(out)\nwrdata dc.dat v(out)";
    for (first, second) in [(op, dc), (dc, op)] {
        fs::write(
            f.0.join("deck.sp"),
            format!("bias\n.step param bias list 2 3\nV1 out 0 {{bias}}\nR1 out 0 1k\n.control\n{first}\n{second}\n.endc\n.end"),
        )
        .unwrap();
        let output = invoke(&f, "dc", &["--threads", "2"]);
        assert!(output.status.success(), "{output:?}");
        let raw = |name| read_plots(&fs::read(f.0.join(name)).unwrap(), false);
        let op_plots = raw("op.raw");
        let dc_plots = raw("dc.raw");
        assert_eq!((op_plots.len(), dc_plots.len()), (2, 2));
        for (i, bias) in [2.0_f64, 3.].into_iter().enumerate() {
            assert_eq!(op_plots[i].name, "Operating Point");
            assert_eq!(op_plots[i].rows, [vec![bias.to_bits()]]);
            assert_eq!(dc_plots[i].name, "DC transfer characteristic");
            assert_eq!(
                dc_plots[i].rows,
                [0.0_f64, 0.5, 1.].map(|v| vec![v.to_bits(); 2])
            );
        }
        let data = |name| {
            fs::read_to_string(f.0.join(name))
                .unwrap()
                .split_whitespace()
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        assert_eq!(data("op.dat"), [2., -0.002, 3., -0.003]);
        assert_eq!(data("dc.dat"), [0., 0., 0.5, 0.5, 1., 1.].repeat(2));
        for name in ["op.raw", "op.dat", "dc.raw", "dc.dat"] {
            fs::remove_file(f.0.join(name)).unwrap();
        }
    }
}

#[test]
fn dc_and_ac_default_raw_headers_follow_step_and_alter_topology() {
    let f = Fixture::new();
    let extra = "V2 b 0 2 ac 2\nR2 b 0 1k";
    for sweep in [
        format!(".step param enabled list 0 1 0\n.if enabled\n{extra}\n.endif"),
        format!(".alter expanded\n{extra}\n.alter original"),
    ] {
        let deck = format!(
            "vary topology\nV1 a 0 1 ac 1\nR1 a 0 1k\n.dc V1 0 1 1\n.ac lin 2 10 20\n{sweep}\n.end"
        );
        for cmd in ["dc", "ac"] {
            let (plots, csv) = round_trip(&f, cmd, &deck, &[]);
            assert_eq!(plots.len(), 3);
            let mut lines = csv.lines();
            let header = lines.next().unwrap().split(',').collect::<Vec<_>>();
            let column = |label| header.iter().position(|&s| s == label).unwrap();
            let b = column(if cmd == "dc" { "v(b)" } else { "real(v(b))" });
            let i1 = column(if cmd == "dc" { "i(v1)" } else { "real(i(v1))" });
            for (i, plot) in plots.iter().enumerate() {
                let mut expected = vec![
                    if cmd == "dc" {
                        ("v(v-sweep)", "voltage")
                    } else {
                        ("frequency", "frequency")
                    },
                    ("v(a)", "voltage"),
                ];
                if i == 1 {
                    expected.push(("v(b)", "voltage"));
                }
                expected.push(("i(v1)", "current"));
                if i == 1 {
                    expected.push(("i(v2)", "current"));
                }
                assert_eq!(plot.variables, variables(&expected));
                assert_eq!(plot.rows.len(), 2);
                let stride = if cmd == "dc" { 1 } else { 2 };
                for row in &plot.rows {
                    let fields = lines.next().unwrap().split(',').collect::<Vec<_>>();
                    assert_eq!(fields.len(), header.len());
                    assert_eq!(fields[b], if i == 1 { "2" } else { "" });
                    if i == 1 {
                        assert_eq!(f64::from_bits(row[2 * stride]), 2.);
                    }
                    let branch = if i == 1 { 3 } else { 2 };
                    assert_eq!(
                        fields[i1].parse::<f64>().unwrap().to_bits(),
                        row[branch * stride]
                    );
                }
            }
            assert!(lines.next().is_none());
        }
    }
}
