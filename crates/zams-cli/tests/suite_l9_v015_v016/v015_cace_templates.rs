//! Offline CACE datasheet and batch export checks.
#![forbid(unsafe_code)]

#[path = "../support/cace_limits.rs"]
mod cace_limits;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{collections::BTreeMap, fs, path::Path, process::Command};

const CACE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../integrations/cace");
const ZAMS: &str = env!("CARGO_BIN_EXE_zams");

// These fixtures use only block mappings, plain scalars and inline lists of
// names. Reject other YAML constructs so the offline check needs no packages.
fn datasheet(source: &str) -> BTreeMap<String, &str> {
    let mut fields = BTreeMap::new();
    let mut parents = Vec::new();
    let identifier =
        |s: &str| !s.is_empty() && s.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_');
    for line in source.lines() {
        let text = line.trim_start_matches(' ');
        if text.is_empty() || text.starts_with('#') {
            continue;
        }
        let indent = line.len() - text.len();
        assert!(
            indent.is_multiple_of(2) && indent / 2 <= parents.len(),
            "{line}"
        );
        parents.truncate(indent / 2);
        let (key, rest) = text.split_once(':').expect("expected YAML mapping");
        assert!(identifier(key), "{line}");
        parents.push(key);
        let value = rest.trim();
        assert!(
            fields.insert(parents.join("."), value).is_none(),
            "duplicate {line}"
        );
        if rest.is_empty() {
            continue;
        }
        parents.pop();
        assert!(rest.starts_with(' ') && !value.is_empty(), "{line}");
        if let Some(list) = value.strip_prefix('[') {
            let list = list.strip_suffix(']').expect("unterminated YAML list");
            assert!(list.split(',').all(|s| identifier(s.trim())), "{line}");
        } else {
            assert!(
                value
                    .chars()
                    .all(|c| c.is_alphanumeric() || " ._/-°".contains(c)),
                "{line}"
            );
        }
    }
    fields
}

#[test]
fn cace_datasheets_define_limits_and_result_columns() {
    let root = Path::new(CACE);
    let guide = fs::read_to_string(root.join("README.md")).unwrap();
    assert!(guide.contains("zams-ngspice -b") && guide.contains("wrdata"));
    for (name, pdk, parameter, results) in [
        (
            "sky130_ota",
            "sky130A",
            "ota",
            &[
                ("dc_gain", "dB", "minimum"),
                ("phase_margin", "°", "minimum"),
                ("gbw", "Hz", "minimum"),
                ("quiescent_current", "A", "maximum"),
            ][..],
        ),
        (
            "ihp_sg13g2_bandgap",
            "ihp-sg13g2",
            "bandgap",
            &[
                ("vref_tempco", "ppm/°C", "maximum"),
                ("line_regulation", "V/V", "maximum"),
            ][..],
        ),
    ] {
        let filename = format!("{name}_cace.yaml");
        assert!(guide.contains(&filename));
        let source = fs::read_to_string(root.join(filename)).unwrap();
        let sheet = datasheet(&source);
        assert_eq!(sheet["name"], name);
        assert_eq!(sheet["PDK"], pdk);
        assert_eq!(sheet["cace_format"], "5.2");
        let prefix = format!("parameters.{parameter}");
        let tool = format!("{prefix}.tool.ngspice");
        assert_eq!(sheet[&format!("{tool}.format")], "ascii");
        let columns = results.iter().map(|r| r.0).collect::<Vec<_>>().join(", ");
        assert_eq!(sheet[&format!("{tool}.variables")], format!("[{columns}]"));
        for (metric, unit, bound) in results {
            let spec = format!("{prefix}.spec.{metric}");
            assert_eq!(sheet[&format!("{spec}.unit")], *unit);
            let limit = sheet[&format!("{spec}.{bound}.value")]
                .parse::<f64>()
                .unwrap();
            assert!(limit.is_finite() && limit > 0.0, "{spec}");
        }
        if parameter == "ota" {
            assert_eq!(
                sheet["parameters.ota.conditions.corner.enumerate"],
                "[tt, ss, ff]"
            );
        } else {
            for axis in ["temperature", "vdd"] {
                let [low, nominal, high] = ["minimum", "typical", "maximum"].map(|key| {
                    sheet[&format!("{prefix}.conditions.{axis}.{key}")]
                        .parse::<f64>()
                        .unwrap()
                });
                assert!(low < nominal && nominal < high);
            }
        }
    }
}

fn run(command: &mut Command) -> (String, String, Vec<u8>) {
    let dir = test_dir::create("cace-ota");
    let output = command
        .current_dir(&dir)
        .arg(Path::new(CACE).join("ota_tb.spice"))
        .output()
        .unwrap();
    assert!(output.status.success(), "{command:?}: {output:?}");
    let table = fs::read_to_string(dir.join("ota.dat")).unwrap();
    fs::remove_dir_all(dir).unwrap();
    (
        table,
        String::from_utf8(output.stderr).unwrap(),
        output.stdout,
    )
}

fn measurement(log: &str, name: &str) -> f64 {
    let prefix = format!("{name} = ");
    log.lines()
        .find_map(|line| line.strip_prefix(&prefix))
        .unwrap_or_else(|| panic!("missing {name} in {log}"))
        .parse()
        .unwrap()
}

#[cfg(unix)]
#[test]
fn batch_launcher_reproduces_the_transient_export() {
    use std::fmt::Write;

    let dir = test_dir::create("cace batch");
    let launcher = dir.join("zams-ngspice");
    std::os::unix::fs::symlink(ZAMS, &launcher).unwrap();
    let batch = run(Command::new(launcher).arg("-b"));
    fs::remove_dir_all(dir).unwrap();
    let direct = run(Command::new(ZAMS).args(["sim", "--netlist"]));
    // The control block exports .tran before running AC.
    assert_eq!(batch.0, direct.0, "transient wrdata must match at 0 ULP");
    assert!(batch.1.is_empty(), "{}", batch.1);
    assert!(direct.2.is_empty());

    // Batch stdout summarizes the full-precision measurements logged by each command.
    let (_, ac_log, _) = run(Command::new(ZAMS).args(["ac", "--netlist"]));
    let settled = measurement(&direct.1, "settled");
    let mut expected =
        format!("op  1 point\ntran  61 points\n  .meas settled = {settled:.8e}\nac  161 points\n");
    assert!((measurement(&ac_log, "phase") + 1.56980).abs() < 1e-5);
    assert!((measurement(&ac_log, "phase_margin") - 90.0573).abs() < 1e-4);
    for name in ["dc_gain", "gbw", "phase", "phase_margin"] {
        let value = measurement(&ac_log, name);
        writeln!(expected, "  .meas {name} = {value:.8e}").unwrap();
    }
    assert_eq!(String::from_utf8(batch.2).unwrap(), expected);
}

#[test]
fn ota_wrdata_and_measurements_match_at_zero_ulp() {
    for (mode, rows, width) in [("dc", 1, 3), ("ac", 161, 5), ("sim", 61, 3)] {
        let simulate =
            |threads| run(Command::new(ZAMS).args([mode, "--threads", threads, "--netlist"]));
        let (table, log, stdout) = simulate("1");
        let (parallel, parallel_log, parallel_stdout) = simulate("4");
        // Exact text equality also checks the scale, column order and precision.
        assert_eq!(table, parallel, "{mode} wrdata must match at 0 ULP");
        assert_eq!(log, parallel_log, "{mode} measurements");
        assert_eq!(stdout, parallel_stdout, "{mode} stdout");
        let samples: Vec<Vec<f64>> = table
            .lines()
            .map(|line| {
                let row: Vec<f64> = line
                    .split_whitespace()
                    .map(|v| v.parse().unwrap())
                    .collect();
                assert_eq!(row.len(), width, "{mode}: {line}");
                assert!(row.iter().all(|v| v.is_finite()), "{mode}: {line}");
                row
            })
            .collect();
        assert_eq!(samples.len(), rows, "{mode}");
        assert!(samples.windows(2).all(|pair| pair[0][0] < pair[1][0]));
        let measure = |name: &str| measurement(&log, name);
        match mode {
            "dc" => assert_eq!(samples[0], [1.8, 0.0, -50e-6]),
            "ac" => {
                assert_eq!(samples[0][0], 1.0);
                assert_eq!(samples[rows - 1][0], 1e8);
                assert!((samples[0][1] - 1000.0).abs() < 0.01);
                assert!(cace_limits::gain_ok(measure("dc_gain")));
                assert!((measure("phase_margin") - 90.0).abs() < 0.1);
                assert!(cace_limits::gbw_ok(measure("gbw")));
            }
            "sim" => {
                let last = &samples[rows - 1];
                assert_eq!(samples[0][1], 0.0);
                assert!((last[0] - 60e-6).abs() < 1e-15);
                assert!(cace_limits::settled_ok(last[1]));
                assert_eq!(last[1].to_bits(), measure("settled").to_bits());
                assert!(samples.iter().all(|row| row[2] == -50e-6));
            }
            _ => unreachable!(),
        }
    }
}
