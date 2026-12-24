//! SPICE3 file qualification independent of an installed waveform viewer.
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, io::BufRead, path::PathBuf, process::Command};
use zams_cli::env_compat::{bundled_ngspice, OSDI_DIR};

struct Case {
    command: &'static str,
    card: &'static str,
    plot: &'static str,
    scale: &'static str,
    rows: &'static [&'static [f64]],
}

// The divider halves the input. For OP the first voltage is the wrdata scale.
const OP: Case = Case {
    command: "dc",
    card: ".op",
    plot: "Operating Point",
    scale: "v(in)\tvoltage",
    rows: &[&[2., 1.]],
};
const DC: Case = Case {
    command: "dc",
    card: ".dc Vin 0 2 1",
    plot: "DC transfer characteristic",
    scale: "v(v-sweep)\tvoltage",
    rows: &[&[0., 0.], &[1., 0.5], &[2., 1.]],
};
const AC: Case = Case {
    command: "ac",
    card: ".ac lin 3 1k 3k",
    plot: "AC Analysis",
    scale: "frequency\tfrequency",
    // Real and imaginary parts for both frequency and the 90-degree response.
    rows: &[&[1e3, 0., 0., 1.], &[2e3, 0., 0., 1.], &[3e3, 0., 0., 1.]],
};
const TRAN: Case = Case {
    command: "sim",
    card: ".tran 1n 4n",
    plot: "Transient Analysis",
    scale: "time\ttime",
    rows: &[
        &[0., 0.],
        &[1e-9, 0.25],
        &[2e-9, 0.5],
        &[3e-9, 0.75],
        &[4e-9, 1.],
    ],
};

struct Fixture(PathBuf);

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn generate(case: &Case, ascii: bool) -> Fixture {
    eprintln!("{} (ascii={ascii})", case.plot);
    let dir = Fixture(test_dir::create("gui-raw"));
    let deck = format!(
        "Divider\nVin IN 0 DC 2 AC 2 90 PWL(0 0 4n 2)\nR1 IN OUT 1k\nR2 OUT 0 1k\n{}\n.end\n",
        case.card
    );
    fs::write(dir.0.join("divider.sp"), deck).unwrap();
    let probes = if case.card == ".op" {
        "V(IN),V(OUT)"
    } else {
        "V(OUT)"
    };
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&dir.0)
        .args([case.command, "--netlist", "divider.sp", "--probe", probes])
        .args(["--threads", "1", "--raw-out", "plot.raw"]);
    if ascii {
        cmd.arg("--raw-ascii");
    }
    let output = cmd.output().unwrap();
    assert!(output.status.success(), "{cmd:?}: {output:?}");
    dir
}

fn check_row(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len());
    for (&a, &b) in actual.iter().zip(expected) {
        assert!(
            (a - b).abs() <= 1e-15 + 1e-10 * b.abs(),
            "{actual:?} vs {expected:?}"
        );
    }
}

fn check_plot(case: &Case, ascii: bool, mut data: &[u8]) {
    let mut line = || {
        let mut s = String::new();
        data.read_line(&mut s).unwrap();
        assert_eq!(s.pop(), Some('\n'));
        s
    };
    for field in ["Title: ", "Date: ", "Command: "] {
        assert!(line().starts_with(field));
    }
    let complex = case.command == "ac";
    assert_eq!(line(), format!("Plotname: {}", case.plot));
    let flags = if complex { "complex" } else { "real" };
    assert_eq!(line(), format!("Flags: {flags}"));
    assert_eq!(line(), "No. Variables: 2");
    assert_eq!(
        line().trim_end(),
        format!("No. Points: {}", case.rows.len())
    );
    assert_eq!(line(), "Variables:");
    assert_eq!(line(), format!("\t0\t{}", case.scale));
    assert_eq!(line(), "\t1\tv(out)\tvoltage");
    assert_eq!(line(), if ascii { "Values:" } else { "Binary:" });

    let components = if complex { 2 } else { 1 };
    if ascii {
        for (i, expected) in case.rows.iter().enumerate() {
            let mut row = Vec::new();
            for index in [i.to_string(), String::new()] {
                let entry = line();
                let (prefix, value) = entry.split_once('\t').unwrap();
                assert_eq!(prefix, index);
                assert_eq!(value.split(',').count(), components);
                row.extend(value.split(',').map(|v| v.parse::<f64>().unwrap()));
            }
            assert_eq!(line(), "");
            check_row(&row, expected);
        }
        assert!(data.is_empty(), "extra ASCII data");
    } else {
        let stride = 2 * components * 8;
        assert_eq!(data.len(), case.rows.len() * stride);
        for (bytes, expected) in data.chunks_exact(stride).zip(case.rows) {
            let row: Vec<_> = bytes
                .as_chunks::<8>()
                .0
                .iter()
                .map(|&b| f64::from_le_bytes(b))
                .collect();
            check_row(&row, expected);
        }
    }
}

#[test]
fn layer_a_spice3_ascii_and_binary() {
    for case in [OP, DC, AC, TRAN] {
        for ascii in [false, true] {
            let dir = generate(&case, ascii);
            let bytes = fs::read(dir.0.join("plot.raw")).unwrap();
            check_plot(&case, ascii, &bytes);
        }
    }
}

fn ngspice47() -> Option<PathBuf> {
    let bundle = OSDI_DIR
        .get()
        .map(|dir| bundled_ngspice(&std::path::absolute(dir).unwrap()));
    let mut versions = Vec::new();
    for binary in [PathBuf::from("ngspice")].into_iter().chain(bundle) {
        let version = match Command::new(&binary).arg("--version").output() {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
            result => result.unwrap(),
        };
        assert!(version.status.success(), "{binary:?}: {version:?}");
        let banner = String::from_utf8_lossy(&version.stdout);
        if banner.split_whitespace().any(|word| word == "ngspice-47") {
            return Some(binary);
        }
        versions.push(format!("{binary:?}: {banner}"));
    }
    assert!(
        versions.is_empty(),
        "expected ngspice-47, found {versions:?}"
    );
    None
}

#[test]
fn ngspice47_load_and_wrdata_op_and_tran() {
    let Some(binary) = ngspice47() else {
        eprintln!("skipping readback: ngspice absent from PATH and ZAMS_OSDI_DIR/local/bin");
        return;
    };
    for case in [OP, TRAN] {
        for ascii in [false, true] {
            let dir = generate(&case, ascii);
            fs::write(
                dir.0.join("load.cir"),
                "Readback only
.control
set numdgt=17
load plot.raw
wrdata voltage.dat v(out)
quit
.endc
.end
",
            )
            .unwrap();
            let output = Command::new(&binary)
                .current_dir(&dir.0)
                .env("LC_ALL", "C")
                .args(["-b", "-n", "load.cir"])
                .output()
                .unwrap();
            assert!(output.status.success(), "{output:?}");
            // ngspice can exit successfully even when a control command failed.
            let table = fs::read_to_string(dir.0.join("voltage.dat"))
                .unwrap_or_else(|e| panic!("{} ascii={ascii}: {e}: {output:?}", case.plot));
            assert_eq!(table.lines().count(), case.rows.len(), "{output:?}");
            for (line, expected) in table.lines().zip(case.rows) {
                let row: Vec<_> = line
                    .split_whitespace()
                    .map(|v| v.parse::<f64>().unwrap())
                    .collect();
                check_row(&row, expected);
            }
        }
    }
}
