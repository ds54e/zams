//! Public real-circuit corpus. The native pass is unconditional.
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;

use json::Json;
use std::{
    collections::BTreeMap,
    env, fs,
    path::{Path, PathBuf},
    process::Command,
};

const SKY: &str = "SKY130";
const GF: &str = "GF180MCU";
const IHP: &str = "IHP SG13G2";
const ISHI: &str = "ISHI-kai OpenRule1um";
const PEX: &str = "Tiny Tapeout / Post-Layout PEX";

const EXPECTED: [(&str, &str, &str, &str); 12] = [
    ("sky130_ota", SKY, "BSIM4", "op+ac"),
    ("sky130_bandgap", SKY, "BSIM4", "dc"),
    ("sky130_ldo", SKY, "BSIM4", "tran"),
    ("gf180_folded_ota", GF, "BSIM3v3/4", "op+ac"),
    ("gf180_ring", GF, "BSIM3v3/4", "tran"),
    ("sg13g2_gmid", IHP, "PSP103", "dc"),
    ("sg13g2_vco", IHP, "PSP103", "tran"),
    ("openrule1um_timer", ISHI, "LEVEL=8 BSIM3v3", "tran"),
    ("openrule1um_chain", ISHI, "LEVEL=8 BSIM3v3", "tran"),
    ("pex_chain", PEX, "MOS1 + RC", "tran"),
    ("pex_dac", PEX, "R-2R + RC", "tran"),
    ("pex_hold", PEX, "MOS1 + RC", "tran"),
];

struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

type Rows = Vec<Vec<f64>>;
type Metrics = BTreeMap<&'static str, f64>;

fn row<'a>(id: &str, fields: impl Iterator<Item = &'a str>, width: usize) -> Vec<f64> {
    let values: Vec<f64> = fields.map(|s| s.parse().unwrap()).collect();
    assert_eq!(values.len(), width, "{id}: malformed row {values:?}");
    assert!(values.iter().all(|v| v.is_finite()), "{id}: {values:?}");
    values
}

fn simulate(dir: &Path, case: &Json, mode: &str, osdi: Option<&str>) -> Rows {
    let id = case["id"].string();
    let probes = case["probes"].string();
    let run = |threads: &str| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        // A DC solve without a source sweep returns the node operating point.
        cmd.current_dir(dir)
            .args([
                match mode {
                    "op" => "dc",
                    "tran" => "sim",
                    _ => mode,
                },
                "--netlist",
                "circuit.sp",
            ])
            .args(["--threads", threads, "--probe", probes]);
        if let Some(model) = osdi {
            cmd.args(["--osdi", model]);
        }
        if mode == "dc" && probes.contains(',') {
            cmd.args(["--raw-out", "probes.raw"]);
        }
        let result = cmd.output().unwrap();
        assert!(
            result.status.success(),
            "{id} {mode} {threads}T: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        String::from_utf8(result.stdout).unwrap()
    };
    let csv = run("1");
    let parallel = run("4");
    // The CLI prints round-trip decimals. Byte equality includes every axis,
    // sample and signed zero, before reducing the trace to physical metrics.
    assert!(
        csv == parallel,
        "{id} {mode}: expected 0 ULP between 1T and 4T"
    );
    let header = match mode {
        "op" => "v(out)".to_owned(),
        "ac" => "frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg".to_owned(),
        "dc" if id == "sky130_bandgap" => format!("temp,{probes}"),
        "dc" => format!("source_value,{probes}"),
        "tran" => format!("time_s,{probes}"),
        _ => unreachable!(),
    };
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some(header.as_str()), "{id}");
    let width = header.split(',').count();
    let rows: Rows = lines.map(|line| row(id, line.split(','), width)).collect();
    let count = if mode == "op" {
        1.
    } else {
        case["points"].number()
    };
    assert_eq!(rows.len() as f64, count, "{id} {mode}: incomplete output");
    for (i, r) in rows.iter().enumerate() {
        let x = i as f64;
        let expected = match mode {
            "op" => continue,
            "ac" => 1e3 * 10_f64.powf(x / 10.),
            "dc" if id == "sky130_bandgap" => -40. + x * 15.,
            "dc" => 0.5 + x * 0.025,
            _ => (x + 1.) * rows[0][0],
        };
        assert!(
            (r[0] - expected).abs() <= 1e-10 * expected.abs(),
            "{id}: grid at {i}"
        );
    }
    rows
}

fn range(rows: &[Vec<f64>], col: usize) -> (f64, f64) {
    assert!(!rows.is_empty());
    rows.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), r| {
            (lo.min(r[col]), hi.max(r[col]))
        })
}

fn edges(rows: &[Vec<f64>], col: usize, level: f64, rising: bool) -> Vec<f64> {
    rows.windows(2)
        .filter_map(|pair| {
            let (a, b) = (&pair[0], &pair[1]);
            let (x, y) = (a[col], b[col]);
            ((x < level) == rising && (y < level) != rising)
                .then(|| a[0] + (b[0] - a[0]) * (level - x) / (y - x))
        })
        .collect()
}

fn measurements(id: &str, rows: &[Vec<f64>], bias: Option<f64>) -> Metrics {
    let first = &rows[0];
    let last = rows.last().unwrap();
    let (lo, hi) = range(rows, 1);
    let at = |t: f64| &rows[rows.partition_point(|r| r[0] < t * (1. - 1e-10))];
    match id {
        "sky130_ota" | "gf180_folded_ota" => {
            let pair = rows
                .windows(2)
                .find(|p| p[0][3] >= 1. && p[1][3] < 1.)
                .unwrap_or_else(|| panic!("{id}: missing unity crossing"));
            let (a, b) = (&pair[0], &pair[1]);
            // Interpolate dB and phase on the logarithmic frequency grid.
            let frac = a[3].ln() / (a[3] / b[3]).ln();
            Metrics::from([
                ("bias_V", bias.unwrap()),
                ("gain_dB", 20. * first[3].log10()),
                ("unity_Hz", a[0] * (b[0] / a[0]).powf(frac)),
                ("phase_margin_deg", 180. + a[4] + frac * (b[4] - a[4])),
            ])
        }
        "sky130_bandgap" => Metrics::from([
            ("minimum_V", lo),
            ("maximum_V", hi),
            ("span_V", hi - lo),
            ("ptat_rise_V", (last[2] - last[3]) - (first[2] - first[3])),
        ]),
        "sky130_ldo" => Metrics::from([
            ("initial_V", first[1]),
            ("loaded_V", at(250e-9)[1]),
            ("droop_V", first[1] - lo),
            ("recovery_error_V", (last[1] - first[1]).abs()),
        ]),
        "sg13g2_gmid" => {
            assert!(rows.iter().all(|r| r[1] < 0. && r[2] > 0.));
            // Vg sweeps both |Vgs| values. The current sign cancels in gm/Id.
            let efficiency = |i: usize, c: usize| {
                let (a, b) = (&rows[i - 1], &rows[i + 1]);
                (b[c] - a[c]) / (b[0] - a[0]) / rows[i][c]
            };
            Metrics::from([
                ("n_0.6V_per_V", efficiency(4, 1)),
                ("p_0.6V_per_V", efficiency(4, 2)),
                ("n_1V_per_V", efficiency(20, 1)),
                ("p_1V_per_V", efficiency(20, 2)),
                ("n_max_A", -lo),
                ("p_max_A", range(rows, 2).1),
            ])
        }
        "gf180_ring" | "sg13g2_vco" | "openrule1um_timer" => {
            let vco = id == "sg13g2_vco";
            let rises = edges(rows, 1, if vco { 1.2 } else { 1.65 }, true);
            assert!(rises.len() >= 3, "{id}: no sustained oscillation");
            let recent = rises.last_chunk::<3>().unwrap();
            let period = (recent[2] - recent[0]) / 2.;
            assert!(last[0] - recent[2] < period, "{id}: oscillation stopped");
            let tail = &rows[rows.partition_point(|r| r[0] < recent[0])..];
            let (low, high) = range(tail, 1);
            let mut m = Metrics::from([("frequency_Hz", period.recip()), ("swing_V", high - low)]);
            if vco {
                let (start_lo, start_hi) = range(&rows[..rows.partition_point(|r| r[0] < 2e-9)], 1);
                m.insert("startup_growth", (high - low) / (start_hi - start_lo));
                let error = tail
                    .iter()
                    .map(|r| ((r[1] + r[2]) / 2. - 1.2).abs())
                    .fold(0., f64::max);
                m.insert("common_mode_error_V", error);
            } else if id == "openrule1um_timer" {
                let (low, high) = range(tail, 2);
                m.insert("lower_trip_V", low);
                m.insert("upper_trip_V", high);
            }
            m
        }
        "openrule1um_chain" | "pex_chain" => {
            let level = if id == "pex_chain" { 0.9 } else { 1.65 };
            let delay =
                |rising| edges(rows, 1, level, rising)[0] - edges(rows, 2, level, rising)[0];
            Metrics::from([
                ("rise_delay_s", delay(true)),
                ("fall_delay_s", delay(false)),
                ("swing_V", hi - lo),
            ])
        }
        "pex_dac" => {
            let full_scale = 1.8 * 15. / 16.;
            let outside = rows
                .iter()
                .rposition(|r| (r[1] - full_scale).abs() > full_scale * 0.001)
                .unwrap();
            Metrics::from([
                ("code7_V", at(21e-9)[1]),
                ("code8_V", at(41e-9)[1]),
                ("code15_V", last[1]),
                ("settling_s", rows[outside + 1][0] - 42e-9),
            ])
        }
        "pex_hold" => Metrics::from([
            ("sample_V", at(4e-9)[1]),
            ("kickback_V", at(5.8e-9)[1] - at(8e-9)[1]),
            ("held_V", at(11e-9)[1]),
            ("decision_V", at(11e-9)[2]),
            ("reacquired_V", last[1]),
        ]),
        _ => panic!("unknown circuit {id}"),
    }
}

fn check_metrics(case: &Json, actual: &Metrics, pdk: bool) {
    let id = case["id"].string();
    let Json::Object(fields) = case else {
        unreachable!()
    };
    let key = if pdk && fields.contains_key("pdk_metrics") {
        "pdk_metrics"
    } else {
        "metrics"
    };
    let Json::Object(bounds) = &case[key] else {
        panic!("{id}: missing bounds")
    };
    assert_eq!(bounds.len(), actual.len(), "{id}: incomplete {key}");
    for (&name, &value) in actual {
        let limits = &bounds[name];
        assert_eq!(limits.array().len(), 2);
        let (min, max) = (limits.at(0), limits.at(1));
        assert!(
            min.is_finite() && max.is_finite() && min < max && (min..=max).contains(&value),
            "{id} {key} {name}: {value} outside [{min}, {max}]"
        );
    }
    println!("{id} {key} {actual:?}");
}

const BSIM: &str = "osdi/bsim4_ecl.osdi";
const PSP: &str = "osdi/psp103.osdi";
const BSIM3: &str = "osdi/bsim3v3.osdi";

fn install_inputs(dir: &Path) -> PathBuf {
    #[cfg(unix)]
    use std::os::unix::fs::symlink as link;
    #[cfg(windows)]
    use std::os::windows::fs::symlink_dir as link;

    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    let home = if cfg!(windows) { "USERPROFILE" } else { "HOME" };
    let tier3 = env::var_os("ZAMS_TIER3_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env::var_os(home).unwrap()).join("zams-tier3"));
    for (base, name) in [(&bundle, "osdi"), (&tier3, "pdks")] {
        let path = base.join(name);
        assert!(
            path.is_dir(),
            "ZAMS_REQUIRE_PDK_BUNDLES=1 missing {}",
            path.display()
        );
        link(zams_api::clean_canonicalize(&path).unwrap(), dir.join(name)).unwrap();
    }
    for model in [BSIM, PSP] {
        assert!(dir.join(model).is_file(), "missing required model {model}");
    }
    let bundled = zams_cli::env_compat::bundled_ngspice(&bundle);
    let ng = if bundled.is_file() {
        bundled
    } else {
        PathBuf::from("ngspice")
    };
    let version = Command::new(&ng)
        .arg("-v")
        .output()
        .expect("ngspice-47 required");
    assert!(
        version.status.success()
            && String::from_utf8_lossy(&version.stdout).contains("ngspice-47 "),
        "ngspice-47 required"
    );
    ng
}

// Replace just the generic MOS cards, retaining all terminals, dimensions,
// stimuli, loads and probes. Both simulators see the same typical-corner deck.
fn foundry_deck(source: &str, deck: &str) -> (String, &'static str) {
    let (libraries, n, p, model) = match source {
        SKY => (
            ".include pdks/sky130A-models/models/parameters/lod.spice
.include pdks/sky130A-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice
.include pdks/sky130A-models/cells/nfet_01v8/sky130_fd_pr__nfet_01v8__mismatch.corner.spice
.include pdks/sky130A-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__tt.corner.spice
.include pdks/sky130A-models/cells/pfet_01v8/sky130_fd_pr__pfet_01v8__mismatch.corner.spice",
            "sky130_fd_pr__nfet_01v8",
            "sky130_fd_pr__pfet_01v8",
            BSIM,
        ),
        GF => (
            ".param sw_stat_global=0 sw_stat_mismatch=0 mc_skew=3 fnoicor=0
.lib pdks/gf180mcu-models/models/ngspice/sm141064.ngspice typical",
            "nmos_3p3",
            "pmos_3p3",
            BSIM,
        ),
        IHP => (
            ".lib pdks/ihp-sg13g2-local/models/cornerMOSlv.lib mos_tt",
            "sg13_lv_nmos",
            "sg13_lv_pmos",
            PSP,
        ),
        _ => unreachable!(),
    };
    let (title, body) = deck.split_once('\n').unwrap();
    let mut result = format!("{title}\n{libraries}\n.option reltol=1e-6 abstol=1e-14 vntol=1e-9\n");
    let mut count = 0;
    for line in body.lines() {
        if line.starts_with(".model nch ") || line.starts_with(".model pch ") {
            continue;
        }
        if line.starts_with('M') {
            let mut fields: Vec<_> = line.split_whitespace().collect();
            fields[5] = match fields[5] {
                "nch" => n,
                "pch" => p,
                _ => panic!("unexpected MOS card {line}"),
            };
            if source == IHP {
                fields.extend(["ng=1", "m=1"]);
            }
            let mut device = fields.join(" ");
            if source != GF {
                device.replace_range(..1, "X");
            }
            result.push_str(&device);
            count += 1;
        } else {
            result.push_str(line);
        }
        result.push('\n');
    }
    assert!(count > 0);
    (result, model)
}

fn reference(dir: &Path, ng: &Path, case: &Json, mode: &str, deck: &str) -> Rows {
    let id = case["id"].string();
    let probes = case["probes"].string().replace(',', " ");
    let mut input = String::new();
    for line in deck.lines() {
        match line {
            ".end" => break,
            ".op" if mode == "ac" => continue,
            _ if mode == "op" && line.starts_with(".ac ") => continue,
            // ngspice accepts a single .temp; request the same grid via .dc.
            _ if line.starts_with(".temp ") => input.push_str(".dc temp -40 125 15"),
            _ => input.push_str(line),
        }
        input.push('\n');
    }
    input.push_str(".control\n");
    if case["source"].string() == IHP {
        input.push_str("pre_osdi ./osdi/psp103.osdi\n");
    }
    input.push_str(&format!("set numdgt=17\nset wr_singlescale\nsave {probes}\nrun\nwrdata {id}-{mode}.dat {probes}\nquit\n.endc\n.end\n"));
    fs::write(dir.join("oracle.sp"), input).unwrap();
    let output = Command::new(ng)
        .current_dir(dir)
        .args(["-n", "-b", "oracle.sp"])
        .output()
        .unwrap();
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    // A failed ngspice control block can still return zero.
    let path = dir.join(format!("{id}-{mode}.dat"));
    let lower = log.to_lowercase();
    assert!(
        output.status.success()
            && path.is_file()
            && !lower.contains("error")
            && !lower.contains("aborted"),
        "{id} {mode}: {log}"
    );
    let data = fs::read_to_string(&path).unwrap();
    fs::remove_file(path).unwrap();
    let width = if mode == "ac" {
        3
    } else {
        1 + probes.split_whitespace().count()
    };
    let rows: Rows = data
        .lines()
        .map(|line| {
            let mut r = row(id, line.split_whitespace(), width);
            if mode == "ac" {
                r.push(r[1].hypot(r[2]));
                r.push(r[2].atan2(r[1]).to_degrees());
            } else if mode == "op" {
                r.remove(0);
            }
            r
        })
        .collect();
    assert!(!rows.is_empty(), "{id}: empty reference");
    rows
}

fn compare(id: &str, mode: &str, rows: &Rows, oracle: &Rows) {
    let check = |what: &str, error: f64, limit: f64| {
        assert!(
            error.abs() <= limit,
            "{id} {mode} {what}: error {error} exceeds {limit}"
        );
    };
    if mode == "tran" {
        // Independent adaptive grids and free-running oscillators: compare
        // timing and amplitude on each simulator's own trace.
        check(
            "stop time",
            rows.last().unwrap()[0] / oracle.last().unwrap()[0] - 1.,
            1e-9,
        );
        let expected = measurements(id, oracle, None);
        for (name, value) in measurements(id, rows, None) {
            let target = expected[name];
            let tolerance = if name.ends_with("_V") {
                2e-3
            } else {
                target.abs() * 0.01
            };
            check(name, value - target, tolerance);
        }
        return;
    }
    assert_eq!(rows.len(), oracle.len(), "{id} {mode}");
    for (r, o) in rows.iter().zip(oracle) {
        if mode == "op" {
            check("bias V", r[0] - o[0], 2e-3);
            continue;
        }
        check("grid", r[0] - o[0], 1e-10 * o[0].abs().max(1.));
        if mode == "ac" {
            check("gain dB", 20. * (r[3] / o[3]).log10(), 0.1);
            check(
                "phase degrees",
                (r[4] - o[4] + 180.).rem_euclid(360.) - 180.,
                1.,
            );
        } else {
            for (&v, &target) in r[1..].iter().zip(&o[1..]) {
                if id == "sg13g2_gmid" {
                    check("current", v / target - 1., 0.01);
                } else {
                    check("voltage", v - target, 2e-3);
                }
            }
        }
    }
}

fn replay(dir: &Path, case: &Json, deck: &str, osdi: Option<&str>, ng: Option<&Path>) {
    fs::write(dir.join("circuit.sp"), deck).unwrap();
    let id = case["id"].string();
    let mut bias = None;
    for mode in case["analysis"].string().split('+') {
        let rows = simulate(dir, case, mode, osdi);
        if mode == "op" {
            bias = Some(rows[0][0]);
        } else {
            check_metrics(case, &measurements(id, &rows, bias), osdi.is_some());
        }
        if let Some(ng) = ng {
            let oracle = reference(dir, ng, case, mode, deck);
            compare(id, mode, &rows, &oracle);
        }
    }
}

#[test]
fn real_corpus() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/real_circuits");
    let data = json::parse(&fs::read_to_string(root.join("manifest.json")).unwrap());
    assert_eq!(data["schema"].string(), "zams.real-corpus/1");
    let cases = data["circuits"].array();
    assert_eq!(cases.len(), EXPECTED.len());
    let dir =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("real-corpus-{}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let bench = Bench(dir);
    let dir = &bench.0;
    let live = env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() == Ok("1");
    let ng = live.then(|| install_inputs(dir));
    for (id, source, family, analysis) in EXPECTED {
        let case = cases
            .iter()
            .find(|c| c["id"].string() == id)
            .unwrap_or_else(|| panic!("missing {id}"));
        assert_eq!(case["source"].string(), source, "{id}");
        assert_eq!(case["model_family"].string(), family, "{id}");
        assert_eq!(case["analysis"].string(), analysis, "{id}");
        assert_eq!(case["license"].string(), "Apache-2.0", "{id}");
        assert!(
            case["provenance"].string().starts_with("Original Zams "),
            "{id}"
        );
        assert!(!case["limitations"].string().trim().is_empty(), "{id}");
        let deck = fs::read_to_string(root.join(id).join("circuit.sp")).unwrap();
        // REUSE-IgnoreStart
        assert!(
            deck.contains("* SPDX-License-Identifier: Apache-2.0"),
            "{id}"
        );
        // REUSE-IgnoreEnd
        assert!(deck.trim_end().ends_with(".end"), "{id}");
        for line in deck.lines() {
            let card = line
                .split_whitespace()
                .next()
                .unwrap_or_default()
                .to_ascii_lowercase();
            assert!(
                !matches!(card.as_str(), ".include" | ".inc" | ".lib" | ".osdi"),
                "{id}: external dependency in standalone deck: {line}"
            );
        }
        if source == ISHI {
            assert!(deck.contains(".param use_bsim3=0"), "{id}");
            for kind in ["nmos", "pmos"] {
                assert!(
                    deck.contains(&format!("{kind} level=8 version=3.3.0")),
                    "{id}"
                );
            }
        }
        replay(
            dir,
            case,
            &deck,
            None,
            ng.as_deref().filter(|_| source == ISHI),
        );
        if let Some(ng) = &ng {
            match source {
                SKY | GF | IHP => {
                    let (foundry, model) = foundry_deck(source, &deck);
                    replay(dir, case, &foundry, Some(model), Some(ng));
                }
                ISHI => {
                    // The standard bundle has no BSIM3v3 descriptor. Always
                    // exercise LEVEL=8 in ngspice in addition to MOS1 parity.
                    let level8 = deck.replace("use_bsim3=0", "use_bsim3=1");
                    if dir.join(BSIM3).is_file() {
                        replay(dir, case, &level8, Some(BSIM3), Some(ng));
                    } else {
                        let rows = reference(dir, ng, case, "tran", &level8);
                        check_metrics(case, &measurements(id, &rows, None), true);
                    }
                }
                PEX => (),
                _ => unreachable!(),
            }
        }
    }
}
