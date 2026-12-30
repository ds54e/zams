use std::{
    f64::consts::TAU,
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Bench {
    fn new() -> Self {
        Self(crate::test_dir::create("m49"))
    }
    fn deck(&self, s: &str) {
        fs::write(self.0.join("test.sp"), s).unwrap();
    }
    fn run(&self, cmd: &str, args: &[&str], workers: usize) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(if cmd == "pnoise" {
                &["pss", "--pnoise"][..]
            } else {
                std::slice::from_ref(&cmd)
            })
            .args([
                "--netlist",
                "test.sp",
                "--autonomous",
                "--threads",
                &workers.to_string(),
            ])
            .args(args)
            .output()
            .unwrap()
    }
    fn replay(&self, cmd: &str, args: &[&str]) -> String {
        let mut reference = None;
        for workers in [1, 2, 4, 8, 12, 20] {
            let out = self.run(cmd, args, workers);
            assert!(
                out.status.success(),
                "{args:?} {}",
                String::from_utf8_lossy(&out.stderr)
            );
            let bytes = (out.stdout, out.stderr);
            assert_eq!(reference.get_or_insert_with(|| bytes.clone()), &bytes);
        }
        String::from_utf8(reference.unwrap().0).unwrap()
    }
}

#[test]
fn switched_threshold_tables() {
    let b = Bench::new();
    b.deck(RC);
    let args = [
        "--poincare",
        "--period",
        "1u",
        "--threshold-noise",
        "S1=10u@100meg",
    ];
    let guards = b.replay("pss", &args);
    assert_eq!(guards.lines().count(), 3);
    let noise = b.replay("pnoise", &[&args[..], &["--frequency", "1k"]].concat());
    assert!(noise
        .starts_with("offset_hz,l_dbc_per_hz,f0_hz,diffusion_s,sigma_dT_s,threshold_diffusion_s"));
    let row: Vec<f64> = noise
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    assert!(row[5] > 0. && row[3] > row[5]);
    for sample in ["S1=10u", "S1=10u@1", "S1=10u@1/f", "S2=10u@100meg"] {
        assert!(!b
            .run("pss", &[&args[..4], &[sample]].concat(), 1)
            .status
            .success());
    }
}

#[test]
fn event_shooting_rejects_hb_only_readouts_and_search_options() {
    let b = Bench::new();
    b.deck(RC);
    for (flag, value) in [
        ("--band", "1meg,2meg"),
        ("--fund-band", "1meg,2meg"),
        ("--resonator", "L1,R1,C1"),
        ("--ppv-out", "phase.csv"),
        ("--allan", "1m"),
    ] {
        let out = b.run(
            "pnoise",
            &[
                "--poincare",
                "--period",
                "1u",
                "--frequency",
                "1k",
                flag,
                value,
            ],
            1,
        );
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("harmonic balance options"));
    }
}

const HB: &[&str] = &[
    "--engine",
    "hb",
    "--fund",
    "0.159",
    "--harmonics",
    "7",
    "--probe",
    "v(x)",
];
const OSC: &str = "nonlinear resonator
C1 x 0 1
B1 x 0 I=-0.06*v(x)+v(x)*v(x)*v(x)/300
";

const LOAD: &str = "L1 x 0 1\nR1 x 0 20\nP1 x 0 port=1 z0=1000\n.end";

#[test]
fn vswr_rejects_ppv_before_overwriting_a_single_orbit() {
    let export = [HB, &["--ppv-out", "phase.csv"]].concat();
    let sweep = [
        &export[..],
        &["--vswr", "2", "--load-port", "P1", "--points", "4"],
    ]
    .concat();
    let [one, four] = [1, 4].map(|workers| {
        let b = Bench::new();
        b.deck(&format!("{OSC}{LOAD}"));
        let path = b.0.join("phase.csv");
        let out = b.run("pss", &export, workers);
        assert!(out.status.success(), "{out:?}");
        let matched = fs::read(&path).unwrap();
        assert!(matched.starts_with(b"theta_rad,row,ppv,omega0_ppv\n"));
        let out = b.run("pss", &sweep, workers);
        assert_eq!(out.status.code(), Some(2), "{out:?}");
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            error.contains("--ppv-out") && error.contains("--vswr"),
            "{error}"
        );
        assert_eq!(fs::read(&path).unwrap(), matched);
        matched
    });
    assert_eq!(one, four);
}

#[test]
fn vswr_ac_coupled_port_tracks_the_four_load_angles() {
    let b = Bench::new();
    b.deck(
        "AC-coupled oscillator
R1 t 0 1k
L1 t 0 1u
C1 t 0 1n
B1 t 0 I=-6m*v(t)+2m*v(t)*v(t)*v(t)
Cc t out 50p
P1 out 0 port=1 Z0=200
.end",
    );
    let sweep = b.replay(
        "pss",
        &[
            "--engine",
            "hb",
            "--fund",
            "5meg",
            "--harmonics",
            "9",
            "--probe",
            "v(t)",
            "--vswr",
            "2",
            "--load-port",
            "P1",
            "--points",
            "4",
        ],
    );
    // Frequencies to the nearest Hz from the same deck with a 1 Gohm DC return.
    let reference = [4_938_648., 4_890_915., 4_907_087., 4_927_472.];
    assert_eq!(sweep.lines().count(), 5);
    for (line, hz) in sweep.lines().skip(1).zip(reference) {
        let row: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
        let (sin, cos) = row[0].to_radians().sin_cos();
        assert!((row[1] - cos / 3.).hypot(row[2] - sin / 3.) <= 1e-9);
        assert!((row[3] - hz).abs() < 1., "{line}");
        assert!(row[5] > 0.);
    }
}

#[test]
fn load_and_injection_tables() {
    let b = Bench::new();
    b.deck(&format!("{OSC}{LOAD}"));
    let sweep = b.replay(
        "pss",
        &[HB, &["--vswr", "2", "--load-port", "P1", "--points", "4"]].concat(),
    );
    assert_eq!(sweep.lines().count(), 5);
    for line in sweep.lines().skip(1) {
        let data: Vec<f64> = line.split(',').map(|s| s.parse().unwrap()).collect();
        assert!((data[1].hypot(data[2]) - 1. / 3.).abs() <= 1e-9);
        assert!(data[5] > 0.);
    }
    let injection = b.replay(
        "pss",
        &[
            HB,
            &[
                "--inject",
                "x,0",
                "--inject-amps",
                "100u",
                "--inject-hz",
                "0.1591",
            ],
        ]
        .concat(),
    );
    assert!(injection.lines().count() > 2);
}

#[test]
fn touchstone_series_rl_matches_native_and_rejects_delay_and_short_band() {
    let b = Bench::new();
    let options = [HB, &["--frequency", "1e-6"]].concat();
    let read = |output: Output| {
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .skip(2)
            .take(2)
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    b.deck(&format!("{OSC}L1 x y 1\nR1 y 0 0.05\n.end"));
    let native = read(b.run("pnoise", &options, 1));
    b.deck(&format!(
        "{OSC}Vref ref 0 0\nY1 x 0 ref 0 nport file=\"ind.s2p\"\n.end"
    ));
    for (count, delay) in [(80, false), (40, false), (80, true)] {
        let mut data = String::from("# Hz S RI R 1\n");
        for k in 0..=count {
            let f = k as f64 / 40.;
            let w = TAU * f;
            let (r, i, t, u) = if delay {
                (0., 0., 0.999 * (w * 0.05).cos(), -0.999 * (w * 0.05).sin())
            } else {
                let d = 2.05 * 2.05 + w * w;
                (1. - 4.1 / d, 2. * w / d, 4.1 / d, -2. * w / d)
            };
            if delay {
                data.push_str(&format!("{f} 0 0 {t:.8} {u:.8} {t:.8} {u:.8} 0 0\n"));
            } else {
                data.push_str(&format!("{f} {r} {i} {t} {u} {t} {u} {r} {i}\n"));
            }
        }
        fs::write(b.0.join("ind.s2p"), data).unwrap();
        let out = b.run("pnoise", &options, 1);
        if count == 80 && !delay {
            let em = read(out);
            assert!((em[0] / native[0] - 1.).abs() < 1e-6);
            assert!((em[1] / native[1] - 1.).abs() < 1e-3);
            b.replay("pnoise", &options);
            b.replay("pss", HB);
        } else {
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && err.contains(if delay { "delay" } else { "out-of-band" }),
                "{err}"
            );
        }
    }
}

// Pin the original GNU/Linux smooth path independently of switched replay.
#[cfg(all(target_os = "linux", target_env = "gnu", target_arch = "x86_64"))]
#[test]
fn smooth_oscillator_keeps_pss_and_pnoise_rounding() {
    let b = Bench::new();
    b.deck(&format!("{OSC}L1 x 0 1\nR1 x 0 20\n.end"));
    let pss = b.replay("pss", HB);
    let wave: Vec<_> = pss.lines().collect();
    assert_eq!(wave.len(), 514);
    assert_eq!(wave[1], "0.000000000000000e0,1.999986979537508e0");
    assert_eq!(wave[129], "1.570806144246372e0,2.499995442874212e-3");
    assert_eq!(wave[513], "6.283224576985488e0,1.999986979537508e0");
    let noise = b.replay("pnoise", &[HB, &["--frequency", "1e-6"]].concat());
    assert_eq!(noise.lines().nth(1).unwrap(),
        "0.000001,-118.82018593600755,0.15915394838230842,0.000000000000000000000051802005274156037,0.000000000018041164947854922,,,");
}

#[test]
fn threshold_jitter_separates_start_and_end_samples_on_both_sections() {
    let b = Bench::new();
    b.deck(RC);
    // d(t_b - t_a) = db/v'(b) - da/v'(a). At the interior crossing the
    // same displacement enters both arcs. The two endpoints are independent.
    let slopes = |v: f64| [1e-6 / (1. - 1.01 * v), 1e-6 / (1. - 5. * v)];
    let hi = slopes(0.7);
    let lo = slopes(0.4);
    let shared = |[a, b]: [f64; 2]| (a - b).powi(2);
    let sigma = 1e-5_f64;
    for (edge, [start, end], interior) in [("0,high", hi, lo), ("0,low", lo, hi)] {
        let out = b.run(
            "pnoise",
            &[
                "--poincare",
                "--period",
                "1u",
                "--frequency",
                "1k",
                "--section",
                edge,
                "--threshold-noise",
                "S1=10u@100meg",
            ],
            1,
        );
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let row: Vec<f64> = std::str::from_utf8(&out.stdout)
            .unwrap()
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect();
        let white = (row[3] - row[5]) / row[2];
        let single = white + sigma.powi(2) * (start * start + end * end + shared(interior));
        let accumulated = sigma.powi(2) * (shared(hi) + shared(lo));
        assert!(
            (row[4].powi(2) / single - 1.).abs() < 1e-4,
            "{edge}: {row:?}"
        );
        assert!((row[5] / row[2] / accumulated - 1.).abs() < 1e-4);
    }
}

#[test]
fn poincare_refuses_missing_fold_even_when_carrier_is_measured() {
    let b = Bench::new();
    b.deck(&RC.replace("R1 rail x 1", r#"Y1 rail x nport file="r.s1p""#));
    fs::write(b.0.join("r.s1p"), "# Hz S RI R 1\n0 0 0\n1300000 0 0\n").unwrap();
    let args = ["--poincare", "--period", "1u"];
    assert!(b.run("pss", &args, 1).status.success());
    let out = b.run("pnoise", &[&args[..], &["--frequency", "1k"]].concat(), 1);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && err.contains("fmax"), "{err}");
}

#[test]
fn shooting_requires_full_diffusion_band_and_reserves_flicker_offset() {
    let b = Bench::new();
    b.deck(
        &include_str!("../analysis/leeson_rlc.sp")
            .replace("Rloss tank 0 6k", r#"Yloss tank 0 nport file="loss.s1p""#),
    );
    let band = |max| {
        fs::write(
            b.0.join("loss.s1p"),
            format!("# Hz S RI R 6000\n0 0 0\n{max} 0 0\n"),
        )
        .unwrap()
    };
    let run = |extra: &[&str]| {
        b.run(
            "pnoise",
            &[
                &[
                    "--period",
                    "20n",
                    "--probe",
                    "v(tank)",
                    "--frequency",
                    "1meg",
                ],
                extra,
            ]
            .concat(),
            1,
        )
    };
    // f0 ~ 50.328 MHz. 3 f0 fits, but 3 f0 + 1 MHz does not.
    band(151_500_000);
    let out = run(&["--top-k", "0"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && err.contains("fmax"), "{err}");
    let flicker = run(&["--flicker"]);
    assert!(
        flicker.status.success(),
        "{}",
        String::from_utf8_lossy(&flicker.stderr)
    );
    // Both files contain the same two complete sideband pairs.
    band(140_000_000);
    assert_eq!(flicker.stdout, run(&["--flicker"]).stdout);
    band(51_000_000);
    let out = run(&["--flicker"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success() && err.contains("fmax"), "{err}");
}

#[test]
fn touchstone_fundamental_below_first_sample_despite_in_band_seventh_harmonic() {
    let b = Bench::new();
    b.deck(&format!(
        "{OSC}L1 x 0 1\nVref ref 0 0\nY1 x 0 ref 0 nport file=\"loss.s2p\"\n.end"
    ));
    // The same matched resistors have an exact zero-order fit on both grids.
    // The carrier is at 0.159 Hz, the highest HB harmonic at 1.114 Hz.
    for first in [0.1, 0.2] {
        fs::write(
            b.0.join("loss.s2p"),
            format!("# Hz S RI R 20\n{first} 0 0 0 0 0 0 0 0\n2 0 0 0 0 0 0 0 0\n"),
        )
        .unwrap();
        let out = b.run("pss", HB, 1);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.success(), first < 0.159, "{err}");
        if !out.status.success() {
            assert!(err.contains("fmin"), "{err}");
        }
    }
}

const RC: &str = "relaxation
Vrail rail 0 1
R1 rail x 1
C1 x 0 1u
S1 x 0 x 0 sw
.model sw sw(ron=0.25 roff=100 vt=0.55 vh=0.15)
.ic v(x)=0.5
.tran 1n 4u uic
.end";
