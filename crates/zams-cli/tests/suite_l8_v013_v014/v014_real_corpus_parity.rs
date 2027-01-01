//! Standalone corpus parity, independent of the optional foundry model runs.
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};
use zams_cli::env_compat::{bundled_ngspice, osdi_dir};

const ROOT: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/real_circuits");
type Trace = Vec<Vec<f64>>;

struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn corpus(mut test: impl FnMut(&Path, &Json, &str)) {
    let root = Path::new(ROOT);
    let manifest = json::parse(&fs::read_to_string(root.join("manifest.json")).unwrap());
    assert_eq!(manifest["schema"].string(), "zams.real-corpus/1");
    let mut seen = BTreeSet::new();
    for case in manifest["circuits"].array() {
        let id = case["id"].string();
        assert!(seen.insert(id), "duplicate {id}");
        let deck = fs::read_to_string(root.join(id).join("circuit.sp")).unwrap();
        let bench = Bench(test_dir::create("corpus-parity"));
        test(&bench.0, case, &deck);
    }
    assert_eq!(seen.len(), 12);
}

fn zams(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .args(args)
        .args(["--netlist", "circuit.sp"])
        .output()
        .unwrap()
}

fn parse<'a>(id: &str, lines: impl Iterator<Item = &'a str>, width: usize, csv: bool) -> Trace {
    let mut rows = Vec::new();
    for line in lines {
        let number = |s: &str| s.parse::<f64>().unwrap_or_else(|_| panic!("{id}: {line}"));
        let row: Vec<_> = if csv {
            line.split(',').map(number).collect()
        } else {
            line.split_whitespace().map(number).collect()
        };
        assert_eq!(row.len(), width, "{id}: {line}");
        assert!(row.iter().all(|v| v.is_finite()), "{id}: {line}");
        rows.push(row);
    }
    assert!(!rows.is_empty(), "{id}: empty trace");
    assert!(rows.windows(2).all(|p| p[0][0] < p[1][0]), "{id}: bad axis");
    rows
}

fn native(dir: &Path, case: &Json, mode: &str) -> Trace {
    let id = case["id"].string();
    let probes = case["probes"].string();
    let run = |threads| {
        let command = match mode {
            "op" => "dc",
            "tran" => "sim",
            _ => mode,
        };
        let mut args = vec![command, "--threads", threads, "--probe", probes];
        if mode == "dc" {
            args.extend(["--raw-out", "sweep.raw"]);
        }
        let out = zams(dir, &args);
        assert!(out.status.success(), "{id} {args:?}: {out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let csv = run("1");
    // Round-trip decimals preserve every bit including the sign of zero.
    assert!(
        csv == run("4"),
        "{id} {mode}: expected 0 ULP between 1T and 4T"
    );
    let header = match mode {
        "op" => probes.to_owned(),
        "dc" if id == "sky130_bandgap" => format!("temp,{probes}"),
        "dc" => format!("source_value,{probes}"),
        "ac" => format!("frequency_hz,real({probes}),imag({probes}),magnitude,phase_deg"),
        "tran" => format!("time_s,{probes}"),
        _ => panic!("{id}: unsupported analysis {mode}"),
    };
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some(header.as_str()), "{id}");
    let rows = parse(id, lines, header.split(',').count(), true);
    let count = if mode == "op" {
        1.
    } else {
        case["points"].number()
    };
    assert_eq!(rows.len() as f64, count, "{id} {mode}");
    rows
}

fn ngspice47() -> Option<PathBuf> {
    let ng = bundled_ngspice(&osdi_dir(None).unwrap());
    if !ng.try_exists().unwrap() {
        eprintln!("{} absent, running native checks only", ng.display());
        return None;
    }
    let version = Command::new(&ng).arg("-v").output().unwrap();
    assert!(
        version.status.success()
            && String::from_utf8_lossy(&version.stdout)
                .split_whitespace()
                .any(|s| s == "ngspice-47"),
        "expected bundled ngspice-47: {version:?}"
    );
    Some(ng)
}

fn reference(ng: &Path, dir: &Path, case: &Json, mode: &str, deck: &str) -> Trace {
    let id = case["id"].string();
    let probes = case["probes"].string().replace(',', " ");
    let mut input = String::new();
    for line in deck.lines() {
        match line {
            ".end" => break,
            ".op" if mode == "ac" => continue,
            _ if mode == "op" && line.starts_with(".ac ") => continue,
            // ngspice expects a single .temp. Sweep the same twelve temperatures.
            _ if line.starts_with(".temp ") => input.push_str(".dc temp -40 125 15"),
            _ => input.push_str(line),
        }
        input.push('\n');
    }
    // Resolve fast switching edges accurately enough for linear interpolation.
    input.push_str(&format!(
        ".options reltol=1e-8 abstol=1e-15 vntol=1e-10
.control
set numdgt=17
set wr_singlescale
save {probes}
run
wrdata {mode}.dat {probes}
quit
.endc
.end
"
    ));
    fs::write(dir.join("oracle.sp"), input).unwrap();
    let out = Command::new(ng)
        .current_dir(dir)
        .env("LC_ALL", "C")
        .args(["-n", "-b", "oracle.sp"])
        .output()
        .unwrap();
    // Batch control failures can return success. Each analysis has a fresh file.
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    let lower = log.to_ascii_lowercase();
    let path = dir.join(format!("{mode}.dat"));
    assert!(
        out.status.success()
            && path.is_file()
            && !lower.contains("error")
            && !lower.contains("aborted"),
        "{id} {mode}: {log}"
    );
    let width = if mode == "ac" {
        3
    } else {
        1 + probes.split_whitespace().count()
    };
    parse(id, fs::read_to_string(path).unwrap().lines(), width, false)
}

fn close(id: &str, metric: &str, actual: f64, expected: f64, tolerance: f64) {
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
        "{id} {metric}: zams {actual:e}, ngspice-47 {expected:e}, tolerance {tolerance:e}"
    );
}

fn compare_sweep(case: &Json, mode: &str, rows: &Trace, oracle: &Trace) {
    let id = case["id"].string();
    assert_eq!(rows.len(), oracle.len(), "{id} {mode}");
    for (r, o) in rows.iter().zip(oracle) {
        if mode == "op" {
            // wrdata prepends a scale even for the single bias point.
            close(id, "bias V", r[0], o[1], 5e-6);
            continue;
        }
        close(id, "axis", r[0], o[0], 1e-10 * o[0].abs().max(1.));
        if mode == "ac" {
            let gain = o[1].hypot(o[2]);
            let phase = o[2].atan2(o[1]).to_degrees();
            let label = format!("at {} Hz", r[0]);
            close(
                id,
                &format!("complex error {label}"),
                (r[1] - o[1]).hypot(r[2] - o[2]),
                0.,
                gain * 1e-4,
            );
            close(
                id,
                &format!("gain dB {label}"),
                20. * r[3].log10(),
                20. * gain.log10(),
                0.01,
            );
            close(id, &format!("phase degrees {label}"), r[4], phase, 0.05);
        } else {
            for (i, probe) in case["probes"].string().split(',').enumerate() {
                let target = o[i + 1];
                let limit = if probe.starts_with("i(") {
                    1e-12 + target.abs() * 1e-4
                } else {
                    5e-6
                };
                close(id, &format!("{probe} at {}", r[0]), r[i + 1], target, limit);
            }
        }
    }
}

fn range(rows: &[Vec<f64>], col: usize) -> (f64, f64) {
    assert!(!rows.is_empty());
    rows.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), r| {
            (lo.min(r[col]), hi.max(r[col]))
        })
}

fn crossings(rows: &Trace, col: usize, level: f64, rising: bool) -> Vec<f64> {
    rows.windows(2)
        .filter_map(|pair| {
            let (a, b) = (&pair[0], &pair[1]);
            ((a[col] < level) == rising && (b[col] < level) != rising)
                .then(|| a[0] + (b[0] - a[0]) * (level - a[col]) / (b[col] - a[col]))
        })
        .collect()
}

fn sample(rows: &Trace, t: f64, col: usize) -> f64 {
    let i = rows.partition_point(|r| r[0] < t).clamp(1, rows.len() - 1);
    let (a, b) = (&rows[i - 1], &rows[i]);
    a[col] + (b[col] - a[col]) * (t - a[0]) / (b[0] - a[0])
}

// Compare timing on each solver's own grid. In particular, a small frequency
// difference accumulates phase in free-running oscillators.
fn features(id: &str, rows: &Trace) -> Vec<(&'static str, f64)> {
    let last = rows.last().unwrap();
    let (lo, hi) = range(rows, 1);
    match id {
        "gf180_ring" | "sg13g2_vco" | "openrule1um_timer" => {
            let level = if id == "sg13g2_vco" { 1.2 } else { 1.65 };
            let edges = crossings(rows, 1, level, true);
            let [start, _, end] = edges
                .last_chunk::<3>()
                .unwrap_or_else(|| panic!("{id}: missing cycles"));
            let period = (end - start) / 2.;
            assert!(last[0] - end < period, "{id}: oscillation stopped");
            let tail = &rows[rows.partition_point(|r| r[0] < *start)..];
            let (low, high) = range(tail, 1);
            let mut values = vec![("frequency_Hz", period.recip()), ("swing_V", high - low)];
            if id == "openrule1um_timer" {
                let (min, max) = range(tail, 2);
                values.extend([("lower_trip_V", min), ("upper_trip_V", max)]);
            } else if id == "sg13g2_vco" {
                let (min, max) = range(&rows[..rows.partition_point(|r| r[0] < 2e-9)], 1);
                let error = tail
                    .iter()
                    .map(|r| ((r[1] + r[2]) / 2. - level).abs())
                    .fold(0., f64::max);
                values.extend([
                    ("startup_growth", (high - low) / (max - min)),
                    ("common_mode_error_V", error),
                ]);
            }
            values
        }
        "openrule1um_chain" | "pex_chain" => {
            let level = if id == "pex_chain" { 0.9 } else { 1.65 };
            let delay = |rising| {
                crossings(rows, 1, level, rising)[0] - crossings(rows, 2, level, rising)[0]
            };
            vec![
                ("rise_delay_s", delay(true)),
                ("fall_delay_s", delay(false)),
                ("swing_V", hi - lo),
            ]
        }
        "sky130_ldo" => vec![
            ("initial_V", rows[0][1]),
            ("droop_V", rows[0][1] - lo),
            ("loaded_V", sample(rows, 250e-9, 1)),
            ("recovery_error_V", (last[1] - rows[0][1]).abs()),
        ],
        "pex_dac" => {
            let full_scale = 1.8 * 15. / 16.;
            let outside = rows
                .iter()
                .rposition(|r| (r[1] - full_scale).abs() > full_scale * 0.001)
                .unwrap();
            vec![
                ("code7_V", sample(rows, 21e-9, 1)),
                ("code8_V", sample(rows, 41e-9, 1)),
                ("settling_s", rows[outside + 1][0] - 42e-9),
                ("code15_V", last[1]),
            ]
        }
        "pex_hold" => vec![
            ("sample_V", sample(rows, 4e-9, 1)),
            (
                "kickback_V",
                sample(rows, 5.8e-9, 1) - sample(rows, 8e-9, 1),
            ),
            ("held_V", sample(rows, 11e-9, 1)),
            ("decision_V", sample(rows, 11e-9, 2)),
            ("reacquired_V", last[1]),
        ],
        _ => panic!("{id}: missing transient comparison"),
    }
}

fn transient(case: &Json, rows: &Trace, oracle: Option<&Trace>) {
    let id = case["id"].string();
    let actual = features(id, rows);
    let Json::Object(metrics) = &case["metrics"] else {
        panic!("{id}: missing transient metrics");
    };
    assert_eq!(actual.len(), metrics.len(), "{id}: incomplete measurements");
    for &(name, value) in &actual {
        let bounds = &metrics[name];
        assert!(
            (bounds.at(0)..=bounds.at(1)).contains(&value),
            "{id} {name}: {value}"
        );
    }
    let Some(oracle) = oracle else { return };
    let stop = rows.last().unwrap()[0];
    close(
        id,
        "stop time",
        stop,
        oracle.last().unwrap()[0],
        stop * 1e-10,
    );
    assert_eq!(oracle[0][0], 0., "{id}: missing initial state");
    for ((name, value), (reference_name, target)) in actual.into_iter().zip(features(id, oracle)) {
        assert_eq!(name, reference_name, "{id}");
        // 1 mV for voltage, 0.5% for timing and ratios (including DAC settling
        // quantized to the first in-band sample on the 50 ps output grid).
        let limit = match name {
            "recovery_error_V" | "common_mode_error_V" => 5e-6,
            _ if name.ends_with("_V") => 1e-3,
            _ => target.abs() * 0.005,
        };
        close(id, name, value, target, limit);
    }
    if !matches!(id, "gf180_ring" | "sg13g2_vco" | "openrule1um_timer") {
        // Driven traces share a time origin. Check every probe at every print time.
        for r in rows {
            for (col, &value) in r.iter().enumerate().skip(1) {
                close(
                    id,
                    &format!("probe {col} at {} s", r[0]),
                    value,
                    sample(oracle, r[0], col),
                    1e-3,
                );
            }
        }
    }
}

#[test]
fn standalone_1t_4t_and_ngspice47_parity() {
    let ng = ngspice47();
    corpus(|dir, case, deck| {
        fs::write(dir.join("circuit.sp"), deck).unwrap();
        for mode in case["analysis"].string().split('+') {
            let rows = native(dir, case, mode);
            let oracle = ng.as_ref().map(|ng| reference(ng, dir, case, mode, deck));
            if mode == "tran" {
                transient(case, &rows, oracle.as_ref());
            } else if let Some(oracle) = oracle {
                compare_sweep(case, mode, &rows, &oracle);
            }
        }
    });
}

fn check_diagnostic(id: &str, deck: &str, text: &str, node: &str, card: &str) {
    // Tie each terminal or branch to its own physical card line, including
    // the gate inside the flattened PEX instance.
    let origin = |label: &str, card: &str| {
        let line = deck
            .lines()
            .position(|s| s.starts_with(card))
            .unwrap_or_else(|| panic!("{id}: missing {card}"))
            + 1;
        let reported = text
            .split_once(label)
            .and_then(|(_, rest)| rest.split_once("circuit.sp:"))
            .and_then(|(_, rest)| rest.split(|c: char| !c.is_ascii_digit()).next())
            .and_then(|s| s.parse::<usize>().ok());
        assert_eq!(reported, Some(line), "{id} {label}: {text}");
    };
    origin(&format!("{node} (terminal at "), card);
    if node == "dd" {
        origin("i(vdd) at ", "Vdd ");
        origin("i(vpad) at ", "Vpad ");
        assert!(text.contains("ideal constraint conflict"), "{id}: {text}");
    } else {
        assert!(!text.contains("ideal constraint conflict"), "{id}: {text}");
    }
    // Reject leaked implementation names and debug dumps throughout the report.
    let lower = text.to_ascii_lowercase();
    for jargon in [
        "zams_solve",
        "zams_cli",
        "sparse_lu",
        "sparselu",
        "jacobian",
        "hall witness",
        "node(",
        "nodeid(",
        "constraintanalysis",
        ".rs:",
        "panicked",
        "backtrace",
        "unwrap()",
        "internal error",
        "solve completed",
        "no structural or ideal-conflict witness",
    ] {
        assert!(
            !lower.contains(jargon),
            "{id}: unexpected {jargon:?} in {text}"
        );
    }
}

#[test]
fn why_locates_corpus_faults_and_repaired_decks_solve() {
    corpus(|dir, case, deck| {
        let id = case["id"].string();
        let good = match id {
            // Put the extracted route and its receivers inside a real instance.
            "pex_chain" => deck
                .replace("Mn1 src", ".subckt buffer in out dd\nMn1 src")
                .replace(".tran ", ".ends\nXbuf in out dd buffer\n.tran "),
            // Static inspection takes a single operating point.
            "sky130_bandgap" => {
                deck.replace(".temp -40 -25 -10 5 20 35 50 65 80 95 110 125", ".temp 20")
            }
            _ => deck.to_owned(),
        };
        let (bad, node, card, cause) = match id {
            "pex_chain" => (
                good.replace("Rmain fork gate 75", ""),
                "xbuf.gate",
                "Cgate ",
                "floating or weakly grounded at xbuf.gate",
            ),
            "sky130_ldo" => (
                good.replace("Rgate drive gate 1k", ""),
                "gate",
                "Cgate ",
                "floating or weakly grounded at gate",
            ),
            // An open via leaves only the receiver and feedthrough capacitances on out.
            "pex_dac" => (
                good.replace("d3 out 20k", "d3 tap 20k")
                    .replace("c out 10k", "c tap 10k"),
                "out",
                "Co ",
                "no DC path to ground at out",
            ),
            // A second ideal supply at the pad fights the on-chip rail.
            _ => (
                format!(
                    "{}Vpad dd 0 1.6\n.end\n",
                    good.trim_end().strip_suffix(".end").unwrap()
                ),
                "dd",
                "Vdd ",
                "ideal constraint conflict",
            ),
        };
        assert_ne!(good, bad, "{id}: fault was not injected");
        let file = dir.join("circuit.sp");
        fs::write(&file, &bad).unwrap();

        // Static inspection reports findings successfully. A live DC audit
        // and strict analysis must fail without printing a plausible CSV.
        let inspection = zams(dir, &["why"]);
        assert!(inspection.status.success(), "{id}: {inspection:?}");
        assert!(inspection.stderr.is_empty(), "{id}: {inspection:?}");
        check_diagnostic(
            id,
            &bad,
            &String::from_utf8(inspection.stdout).unwrap(),
            node,
            card,
        );
        let command = if case["analysis"].string() == "tran" {
            "sim"
        } else {
            "dc"
        };
        let probe = case["probes"].string().split(',').next().unwrap();
        let mut analysis = vec![command, "--probe", probe];
        if matches!(id, "pex_chain" | "sky130_ldo" | "pex_dac") {
            // Removing the gate feed or probing a passive island leaves a
            // charge-conserving startup intact. Require strict DC to diagnose
            // the broken wire, as the automatic live audit does.
            let closed = zams(dir, &analysis);
            assert!(closed.status.success(), "{id}: {closed:?}");
            let diagnostic = String::from_utf8(closed.stderr).unwrap();
            assert!(
                diagnostic.contains("passive charge closure"),
                "{id}: {diagnostic}"
            );
            if id == "pex_dac" {
                assert!(
                    diagnostic.contains("passive charge closure at out"),
                    "{diagnostic}"
                );
                assert!(
                    diagnostic.contains("artificial shunt 0.0 S"),
                    "{diagnostic}"
                );
            }
            analysis.push("--strict-dc-float");
        }
        for args in [&["why", "--live"][..], &analysis] {
            let failure = zams(dir, args);
            assert_eq!(failure.status.code(), Some(4), "{id} {args:?}: {failure:?}");
            assert!(failure.stdout.is_empty(), "{id} {args:?}: {failure:?}");
            let message = String::from_utf8(failure.stderr).unwrap();
            assert!(message.contains(cause), "{id} {args:?}: {message}");
            check_diagnostic(id, &bad, &message, node, card);
        }
        fs::write(file, good).unwrap();
        let fixed = zams(dir, &["why", "--live"]);
        assert!(
            fixed.status.success()
                && String::from_utf8_lossy(&fixed.stdout).contains("solve completed"),
            "{id}: {fixed:?}"
        );
    });
}
