//! Public CLI gates against independent ngspice long transients of PSP103 VCOs.
#[cfg(unix)]
use std::os::unix::fs::symlink as symlink_dir;
#[cfg(windows)]
use std::os::windows::fs::symlink_dir;
use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    sync::Mutex,
    thread,
};

const CORNERS: [&str; 3] = ["TT", "SS", "FF"];
const DV: f64 = 0.002;

struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn success(out: Output) -> String {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn cli(dir: &Path) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(dir);
    cmd
}

fn reference(dir: &Path, deck: &str, v: f64, mesh: (f64, f64)) -> (f64, f64) {
    let (h, stop) = mesh;
    // ngspice integrates from t=0 but only writes the settled half of the run.
    // Read full-precision samples to avoid rounding measured periods before df/dV.
    let controls = format!(
        "set numdgt=16\ntran {h:e} {stop:e} {:e} {h:e}\nwrdata wave.dat v(x)\nquit",
        stop / 2.
    );
    fs::write(
        dir.join("ref.sp"),
        deck.replace("@CONTROL@", &controls)
            .replace("@VCTRL@", &v.to_string()),
    )
    .unwrap();
    let mut command = Command::new(zams_cli::env_compat::executable_path(
        dir.join("bundle/bin/ngspice"),
    ));
    zams_cli::env_compat::set_child_temp_dir(&mut command, dir);
    let out = command
        .current_dir(dir)
        .args(["-b", "ref.sp"])
        .output()
        .unwrap();
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(out.status.success() && !log.contains("aborted"), "{log}");
    let mut hits = Vec::new();
    let mut previous = None;
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for line in fs::read_to_string(dir.join("wave.dat")).unwrap().lines() {
        let mut fields = line.split_whitespace();
        let t: f64 = fields.next().unwrap().parse().unwrap();
        let x: f64 = fields.next().unwrap().parse().unwrap();
        low = low.min(x);
        high = high.max(x);
        if let Some((last_t, last_x)) = previous {
            if last_x < 0.6 && x >= 0.6 {
                hits.push(last_t + (t - last_t) * ((0.6 - last_x) / (x - last_x)));
            }
        }
        previous = Some((t, x));
    }
    assert!(hits.len() >= 17, "too few settled ngspice crossings: {log}");
    let last = hits.len() - 1;
    let early: f64 = hits[last - 8] - hits[last - 16];
    let late = hits[last] - hits[last - 8];
    assert!(
        (early / late - 1.).abs() < 1e-5,
        "ngspice reference still settling"
    );
    (16. / (early + late), high - low)
}

fn references(
    root: &Path,
    decks: &[String],
    volts: [f64; 3],
    mesh: (f64, f64),
) -> Vec<[(f64, f64); 3]> {
    // Reserve each row's center and narrow derivative stencil in CLI order.
    // Workers take one simulation at a time and write directly to its slot.
    let mut results = vec![[(0., 0.); 3]; decks.len() * volts.len()];
    let mut jobs = Vec::new();
    for (deck, rows) in decks.iter().zip(results.chunks_mut(volts.len())) {
        for (v, row) in volts.into_iter().zip(rows) {
            for (bias, slot) in [v, v + DV, v - DV].into_iter().zip(row) {
                jobs.push((deck, bias, slot));
            }
        }
    }
    let queue = Mutex::new(jobs.into_iter().enumerate());
    let cpus = thread::available_parallelism().map_or(1, usize::from);
    thread::scope(|scope| {
        for _ in 0..(cpus / 2).clamp(1, 9) {
            scope.spawn(|| loop {
                let job = queue.lock().unwrap().next();
                let Some((id, (deck, bias, slot))) = job else {
                    break;
                };
                let dir = root.join(format!("ref-{id}"));
                fs::create_dir(&dir).unwrap();
                symlink_dir("../bundle", dir.join("bundle")).unwrap();
                *slot = reference(&dir, deck, bias, mesh);
            });
        }
    });
    results
}

fn gate(template: &str, name: &str, volts: [f64; 3], source: &str, mesh: (f64, f64)) {
    let explicit = zams_cli::env_compat::OSDI_DIR.get();
    let bundle = explicit
        .as_ref()
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi"));
    if explicit.is_none() && !bundle.try_exists().unwrap() {
        eprintln!("Skipping PSP103 {name}: OSDI bundle unavailable");
        return;
    }
    let dir = Bench(
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("pss-{name}-{}", std::process::id())),
    );
    fs::create_dir(&dir.0).unwrap();
    symlink_dir(
        zams_api::clean_canonicalize(&bundle).unwrap(),
        dir.0.join("bundle"),
    )
    .unwrap();
    fs::write(dir.0.join("x.spef"), "*SPEF \"IEEE 1481-1998\"\n*C_UNIT 1 FF\n*R_UNIT 1 OHM\n*D_NET x 1e-12\n*CAP\n1 x 1e-12\n*END\n").unwrap();
    let mut cmd = cli(&dir.0);
    cmd.args([
        "study",
        "pss",
        "--osdi",
        "bundle/osdi/psp103.osdi",
        "--parasitics",
        "x.spef",
        "--probe",
        "v(x)",
        "--jobs",
        "3",
        "--source",
        source,
        "--vctrl",
        &volts.map(|v| v.to_string()).join(","),
    ]);
    if name == "ring" {
        cmd.args(["--period", "510p"]);
    }
    let decks = CORNERS.map(|corner| {
        let file = format!("{corner}.sp");
        let deck = template
            .replace(
                "@MODEL@",
                &format!(
                    "bundle/oracle/models/ihp_sg13g2_lv_flat_{}.mod",
                    corner.to_lowercase()
                ),
            )
            .replace("@OSDI@", "./bundle/osdi/psp103.osdi");
        fs::write(
            dir.0.join(&file),
            deck.replace("pre_osdi ./bundle/osdi/psp103.osdi", "")
                .replace("@VCTRL@", &volts[1].to_string())
                .replace("@CONTROL@", ""),
        )
        .unwrap();
        cmd.args(["--corner", &format!("{corner}={file}")]);
        deck
    });
    let result = success(cmd.output().unwrap());
    let mut rows = result.lines();
    assert_eq!(
        rows.next(),
        Some("corner,vctrl_v,f0_hz,swing_vpp,amplitude_v,kvco_hz_per_v")
    );
    let mut refs = references(&dir.0, &decks, volts, mesh).into_iter();
    for corner in &CORNERS {
        for v in volts {
            let mut row = rows.next().unwrap().split(',');
            assert_eq!(row.next(), Some(*corner));
            let fields = row.map(|s| s.parse::<f64>().unwrap()).collect::<Vec<_>>();
            let [bias, hz, swing, amplitude, gain]: [f64; 5] = fields.try_into().unwrap();
            assert_eq!(bias, v);
            let [(ref_hz, ref_swing), (hi, _), (lo, _)] = refs.next().unwrap();
            let ref_gain = (hi - lo) / (2. * DV);
            let freq_err = (hz / ref_hz - 1.).abs();
            let gain_err = (gain / ref_gain - 1.).abs();
            eprintln!("{name} {corner} {v} V: f0={hz:.9e} Hz ref={ref_hz:.9e}, K_VCO={gain:.9e} Hz/V ref={ref_gain:.9e}, relative_errors={freq_err:.5e},{gain_err:.5e}");
            assert!(freq_err <= 0.002 && gain_err <= 0.02);
            assert!(
                (swing / ref_swing - 1.).abs() < 0.005
                    && (amplitude / (0.5 * swing) - 1.).abs() < 1e-12
            );

            if *corner == "TT" && v == volts[1] {
                let mut cmd = cli(&dir.0);
                cmd.args([
                    "pss",
                    "--autonomous",
                    "--osdi",
                    "bundle/osdi/psp103.osdi",
                    "--parasitics",
                    "x.spef",
                    "--netlist",
                    "TT.sp",
                    "--probe",
                    "v(x)",
                ]);
                if name == "ring" {
                    cmd.args(["--period", &format!("{:e}", 1.02 / ref_hz)]);
                }
                let wave = success(cmd.output().unwrap());
                let mut samples = wave.lines();
                assert_eq!(samples.next(), Some("time_s,v(x)"));
                let samples: Vec<(f64, f64)> = samples
                    .map(|r| {
                        let (t, x) = r.split_once(',').unwrap();
                        (t.parse().unwrap(), x.parse().unwrap())
                    })
                    .collect();
                let (start, first) = samples[0];
                let (end, last) = *samples.last().unwrap();
                assert!((first - last).abs() < 1e-6 && samples[1].1 > first);
                assert!((1. / ((end - start) * ref_hz) - 1.).abs() < 0.002);
            }
        }
    }
    assert!(rows.next().is_none());
}

#[test]
fn psp103_ring_tuning() {
    gate(
        include_str!("../analysis/ring_vco.sp.in"),
        "ring",
        [1.18, 1.2, 1.22],
        "Vctrl",
        (0.5e-12, 40e-9),
    );
}

#[test]
fn psp103_lc_tuning() {
    gate(
        include_str!("../analysis/lc_vco.sp.in"),
        "lc",
        [1.82, 1.8, 1.78],
        "Vtune",
        (0.2e-12, 24e-9),
    );
}

#[test]
fn rejects_unresolved_oscillation_and_duplicate_voltages() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"));
    let path = dir.join(format!("pss-dc-{}.sp", std::process::id()));
    fs::write(&path, "Static bias\nVctrl out 0 1\n.tran 1n 1u\n.end\n").unwrap();
    let out = cli(dir)
        .args(["pss", "--autonomous", "--probe", "v(out)", "--netlist"])
        .arg(&path)
        .output()
        .unwrap();
    fs::remove_file(&path).unwrap();
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("no resolved periodic")
    );
    let out = cli(dir)
        .args([
            "study",
            "pss",
            "--probe",
            "v(out)",
            "--corner",
            "TT=missing.sp",
            "--vctrl",
            "1,1.0",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("monotone"));
}

#[test]
fn issue_974_pss_corner_diagnostics_preserve_input_solver_and_usage_codes() {
    let dir = Bench(crate::test_dir::create("pss-exit"));
    for (name, body) in [
        ("bad", "R1 c"),
        ("sing", "V2 c 0 2\nR1 c 0 1k"),
        ("dead", "Rc c 0 1k\nL1 t 0 1u\nC1 t 0 1n\nR1 t 0 1k"),
    ] {
        fs::write(
            dir.0.join(format!("{name}.sp")),
            format!("corner\nVctrl c 0 1\n{body}\n.tran 1n 10u\n.end\n"),
        )
        .unwrap();
    }
    for engine in [&[][..], &["--engine", "hb", "--trim", "vcxo"]] {
        for (name, volts, code, diagnostic) in [
            ("absent", "1,1", 2, "USAGE"),
            ("absent", "1,2", 3, "INPUT"),
            ("bad", "1,2", 3, "INPUT"),
            ("sing", "1,2", 4, "EXECUTION"),
            ("dead", "1,2", 4, "EXECUTION"),
        ] {
            let out = cli(&dir.0)
                .args([
                    "study",
                    "pss",
                    "--corner",
                    &format!("a={name}.sp"),
                    "--probe",
                    if name == "dead" { "v(t)" } else { "v(c)" },
                    "--vctrl",
                    volts,
                    "--period",
                    "200n",
                    "--json",
                ])
                .args(engine)
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(code), "{out:?}");
            let json = crate::json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert_eq!(json["exit_code"].number(), f64::from(code));
            let error = &json["diagnostics"].array()[0];
            assert_eq!(error["code"].string(), diagnostic);
            let message = error["message"].string();
            assert!(message.contains("corner a"), "{message}");
            if code == 4 {
                assert!(message.contains("Vctrl=1 V"), "{message}");
            }
        }
    }
}
