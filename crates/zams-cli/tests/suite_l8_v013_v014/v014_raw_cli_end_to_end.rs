//! Read the CLI's binary and ASCII SPICE3 files independently of wave::raw.
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    collections::HashSet,
    fs,
    io::{BufRead, Read},
    path::PathBuf,
    process::{Command, Output},
};

#[derive(Debug, PartialEq)]
struct Plot {
    name: String,
    flags: String,
    signals: Vec<String>,
    rows: Vec<Vec<f64>>,
}

fn line(input: &mut &[u8]) -> String {
    let mut text = String::new();
    input.read_line(&mut text).unwrap();
    assert_eq!(text.pop(), Some('\n'));
    text
}

fn field(input: &mut &[u8], key: &str) -> String {
    let text = line(input);
    let (label, value) = text.split_once(':').unwrap();
    assert_eq!(label, key);
    assert!(!value.trim().is_empty());
    value.trim().to_owned()
}

fn parse(mut input: &[u8], ascii: bool) -> Vec<Plot> {
    let mut plots = Vec::new();
    while !input.is_empty() {
        for key in ["Title", "Date", "Command"] {
            field(&mut input, key);
        }
        let name = field(&mut input, "Plotname");
        let flags = field(&mut input, "Flags");
        let components = match flags.as_str() {
            "real" => 1,
            "complex" => 2,
            _ => panic!("unknown RAW flags {flags}"),
        };
        let width: usize = field(&mut input, "No. Variables").parse().unwrap();
        let count: usize = field(&mut input, "No. Points").parse().unwrap();
        assert!(width > 0 && count > 0);
        assert_eq!(line(&mut input), "Variables:");
        let mut signals = Vec::new();
        let mut seen = HashSet::new();
        for index in 0..width {
            let text = line(&mut input);
            let fields: Vec<_> = text.split_whitespace().collect();
            assert_eq!(fields.len(), 3);
            assert_eq!(fields[0], index.to_string());
            assert_eq!(fields[1], fields[1].to_ascii_lowercase());
            assert!(seen.insert(fields[1].to_owned()), "duplicate {text}");
            signals.push(fields[1].to_owned());
        }
        assert_eq!(line(&mut input), if ascii { "Values:" } else { "Binary:" });
        // Consume the declared samples before reading the next plot header.
        let mut rows = Vec::new();
        for point in 0..count {
            let mut row = Vec::new();
            if ascii {
                for column in 0..width {
                    let text = line(&mut input);
                    let (index, value) = text.split_once('\t').unwrap();
                    if column == 0 {
                        assert_eq!(index, point.to_string());
                    } else {
                        assert!(index.is_empty());
                    }
                    let values = value.split(',').map(|v| v.parse::<f64>().unwrap());
                    row.extend(values);
                    assert_eq!(row.len(), (column + 1) * components);
                }
                assert!(line(&mut input).is_empty());
            } else {
                for _ in 0..width * components {
                    let mut word = [0; 8];
                    input.read_exact(&mut word).unwrap();
                    row.push(f64::from_le_bytes(word));
                }
            }
            rows.push(row);
        }
        plots.push(Plot {
            name,
            flags,
            signals,
            rows,
        });
    }
    assert!(!plots.is_empty());
    plots
}

struct Bench(PathBuf);

impl Bench {
    fn new(deck: &str) -> Self {
        let dir = test_dir::create("zams-raw-cli");
        fs::write(dir.join("test.sp"), deck).unwrap();
        Self(dir)
    }

    fn run(&self, cmd: &str, args: &[&str], options: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args([cmd, "--netlist", "test.sp"])
            .args(args)
            .args(options)
            .output()
            .unwrap()
    }

    fn export(&self, cmd: &str, args: &[&str]) -> (Vec<Plot>, String) {
        let baseline = self.run(cmd, args, &["--threads", "1"]);
        assert!(baseline.status.success(), "{baseline:?}");
        for (threads, file) in [("1", "serial.raw"), ("4", "parallel.raw")] {
            let out = self.run(cmd, args, &["--threads", threads, "--raw-out", file]);
            assert!(out.status.success(), "{out:?}");
            assert_eq!(out.stdout, baseline.stdout);
        }
        let bytes = fs::read(self.0.join("serial.raw")).unwrap();
        assert_eq!(bytes, fs::read(self.0.join("parallel.raw")).unwrap());
        (
            parse(&bytes, false),
            String::from_utf8(baseline.stdout).unwrap(),
        )
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

const DRIVEN: &str = "RC low pass
Vin in 0 SIN(0 1 1k)
R1 in out 1k
C1 out 0 100n
.hb 1k 3
.tran 10u 2m
.end
";

#[test]
fn all_nine_analyses_export_matching_binary_and_ascii_plots() {
    const RC: &str = "RC low pass
Vin in 0 DC 1 AC 1
R1 in out 1k
C1 out 0 1u
.op
.dc Vin 0 2 1
.ac lin 4 100 400
.noise V(out) Vin lin 4 100 400
.end
";
    const FEEDBACK: &str = "Buffered feedback
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a b 1k
C1 b 0 1u
Gforward p 0 b 0 8m
Vprobe p n 0
.stb Vprobe lin 4 100 400
.end
";
    const PORTS: &str = "Two port
P1 a 0 port=1 z0=50
P2 b 0 port=2 z0=50
R1 a b 10
C1 b 0 1n
.sp lin 4 1meg 4meg 0
.end
";
    for (cmd, deck, args, name) in [
        ("op", RC, &[][..], "Operating Point"),
        ("dc", RC, &[], "DC transfer characteristic"),
        ("sim", DRIVEN, &["--probe", "v(out)"], "Transient Analysis"),
        ("ac", RC, &[], "AC Analysis"),
        ("noise", RC, &[], "Noise Spectral Density Curves"),
        ("stb", FEEDBACK, &[], "Stability Analysis"),
        ("sp", PORTS, &[], "SP Analysis"),
        (
            "hb",
            DRIVEN,
            &["--probe", "v(out)"],
            "Harmonic Balance Analysis",
        ),
        (
            "mc",
            RC,
            &["--runs", "2", "--probe", "v(out)"],
            "Monte Carlo Operating Point Trial 0",
        ),
    ] {
        let bench = Bench::new(deck);
        let export = |ascii| {
            let mut options = vec!["--raw-out", if ascii { "text.raw" } else { "binary.raw" }];
            if ascii {
                options.push("--raw-ascii");
            }
            let out = bench.run(cmd, args, &options);
            assert_eq!(out.status.code(), Some(0), "{cmd} {options:?}: {out:?}");
            let bytes = fs::read(bench.0.join(options[1])).unwrap();
            let plots = parse(&bytes, ascii);
            assert_eq!(plots[0].name, name, "{cmd} {options:?}");
            assert_eq!(plots.len(), if cmd == "mc" { 2 } else { 1 });
            plots
        };
        assert_eq!(export(false), export(true), "{cmd}");
    }
}

#[test]
fn hb_exports_normalized_fourier_coefficients() {
    let bench = Bench::new(DRIVEN);
    let args = ["--probe", "V(Out)"];
    let (plots, _) = bench.export("hb", &args);
    assert_eq!(plots.len(), 1);
    let plot = &plots[0];
    assert_eq!(plot.name, "Harmonic Balance Analysis");
    assert_eq!(plot.flags, "complex");
    assert_eq!(plot.signals, ["frequency", "v(out)"]);
    assert_eq!(plot.rows.len(), 4);
    for (h, row) in plot.rows.iter().enumerate() {
        assert_eq!(row[..2], [1000. * h as f64, 0.]);
    }
    // Y1 = (-j/2) / (1 + j*omega*RC) for a unit sine.
    let x = std::f64::consts::TAU * 0.1;
    let im = -0.5 / (1. + x * x);
    assert!((plot.rows[1][2] - x * im).abs() < 1e-12);
    assert!((plot.rows[1][3] - im).abs() < 1e-12);
    let short = bench.run("hb", &args, &["-o", "short.raw"]);
    assert!(short.status.success(), "{short:?}");
    assert_eq!(
        fs::read(bench.0.join("short.raw")).unwrap(),
        fs::read(bench.0.join("serial.raw")).unwrap()
    );
}

#[test]
fn invalid_raw_output_preserves_existing_files() {
    let bench = Bench::new(DRIVEN);
    let args = ["--probe", "v(out)"];
    let dest = bench.0.join("previous.raw");
    fs::write(&dest, b"previous").unwrap();
    let stage = bench.0.join("previous.raw.zams-raw.tmp");
    fs::write(&stage, b"busy").unwrap();
    for options in [
        &["--raw-out", "previous.raw"][..],
        &["-o", "results.invalid"],
        &["--raw-out", "test.sp"],
        &["--raw-out", "one.raw", "-o", "two.raw"],
        &["--raw-out"],
    ] {
        let out = bench.run("hb", &args, options);
        assert!(!out.status.success(), "{out:?}");
        assert!(out.stdout.is_empty());
    }
    assert_eq!(fs::read(dest).unwrap(), b"previous");
    assert_eq!(fs::read(stage).unwrap(), b"busy");
    assert_eq!(fs::read_to_string(bench.0.join("test.sp")).unwrap(), DRIVEN);
}

#[test]
fn hb_phase_noise_exports_one_point_per_offset() {
    let bench = Bench::new(
        "Parallel LC oscillator
L1 tank 0 50n
C1 tank 0 200p
Rloss tank 0 1meg
Blimit tank 0 I=-2u*v(tank)+1.3333333333333333u*v(tank)*v(tank)*v(tank)
.hb auto 50meg 15 v(tank)
.end
",
    );
    let (plots, csv) = bench.export("hb", &["--pnoise", "10k,100k,1meg"]);
    assert_eq!(plots.len(), 1);
    let plot = &plots[0];
    assert_eq!(plot.name, "Periodic Noise Analysis");
    assert_eq!(plot.flags, "real");
    assert_eq!(plot.signals, ["frequency", "phase_psd", "l_dbc_per_hz"]);
    assert_eq!(plot.rows.len(), 3);
    for (row, line) in plot.rows.iter().zip(csv.lines().skip(1)) {
        let mut fields = line.split(',');
        let offset: f64 = fields.next().unwrap().parse().unwrap();
        let db: f64 = fields.next().unwrap().parse().unwrap();
        assert_eq!(row[0], offset);
        assert_eq!(row[2], db);
        assert!(row[1] > 0.);
        assert!((10. * (row[1] / 2.).log10() - db).abs() < 1e-12);
    }
}

#[test]
fn accepted_hysteresis_raw_times_increase_strictly() {
    let bench = Bench::new(
        "switch
V1 rail 0 1
V2 gate 0 pwl(0 0 2 2 4 0)
S1 rail out gate 0 sw1
.model sw1 sw(ron=1k roff=1meg vt=0.9 vh=0.05)
R1 out 0 1k
.tran 0.125 4
.end
",
    );
    let out = bench.run(
        "sim",
        &["--probe", "v(out)", "--wave-grid", "accepted"],
        &["--raw-out", "switch.raw"],
    );
    assert!(out.status.success(), "{out:?}");
    let plots = parse(&fs::read(bench.0.join("switch.raw")).unwrap(), false);
    let rows = &plots[0].rows;
    assert!(rows.windows(2).all(|pair| pair[1][0] > pair[0][0]));
    for (time, high) in [(0.95, true), (3.15, false)] {
        let row = rows.iter().find(|r| (r[0] - time).abs() < 1e-10).unwrap();
        assert_eq!(row[1] > 0.25, high);
    }
}
