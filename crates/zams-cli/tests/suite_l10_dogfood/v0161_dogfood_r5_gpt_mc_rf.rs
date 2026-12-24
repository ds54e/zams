//! Round 5 CLI regressions for Monte Carlo and periodic RF analyses.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Case(PathBuf);

impl Case {
    fn new(deck: &str) -> Self {
        let dir = test_dir::create("zams-r5");
        fs::write(dir.join("dut.sp"), deck).unwrap();
        Self(dir)
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn csv(&self, args: &[&str], exit: i32) -> String {
        let out = self.run(args);
        assert_eq!(out.status.code(), Some(exit), "{args:?} {out:?}");
        let csv = String::from_utf8(out.stdout).unwrap();
        if exit == 1 {
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(err.contains("joint yield below"), "{err}");
            assert_eq!(number(&csv, 0, "solver_failures"), 0.);
        }
        csv
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn cell<'a>(csv: &'a str, row: usize, column: &str) -> &'a str {
    let mut lines = csv.lines();
    let i = lines
        .next()
        .unwrap()
        .split(',')
        .position(|name| name == column)
        .unwrap_or_else(|| panic!("missing {column} in {csv}"));
    lines.nth(row).unwrap().split(',').nth(i).unwrap()
}

fn number(csv: &str, row: usize, column: &str) -> f64 {
    cell(csv, row, column).parse().unwrap()
}

fn close(x: f64, expected: f64, tolerance: f64) {
    assert!((x - expected).abs() <= tolerance, "{x:e} vs {expected:e}");
}

#[test]
fn mc_hb_source_erases_drive() {
    let deck = "* variable source\nV1 a 0 SIN(1 0.5 1meg)\nR1 a 0 1k\n.hb 1meg 5\n.end\n";
    let c = Case::new(deck);
    let common = [
        "mc",
        "--analysis",
        "hb",
        "--netlist",
        "dut.sp",
        "--runs",
        "2",
        "--probe",
        "v(a)",
    ];
    let draw = ["--source", "V1", "--mean", "1", "--sigma", "0"];
    for sample in [&[][..], &draw[..]] {
        let csv = c.csv(&[&common[..], sample, &["--harmonic", "0,1"]].concat(), 0);
        for row in 0..2 {
            assert_eq!(cell(&csv, row, "status"), "ok");
            close(number(&csv, row, "h0_real"), 1., 1e-14);
            close(number(&csv, row, "h1_imag"), -0.25, 1e-14);
            close(number(&csv, row, "h1_mag"), 0.25, 1e-14);
        }
    }
    let gate = c.csv(
        &[
            &common[..],
            &draw,
            &["--spec", "h1_mag < 0.1", "--min-yield", "100"],
        ]
        .concat(),
        1,
    );
    assert_eq!(number(&gate, 0, "converged"), 2.);
    assert_eq!(number(&gate, 0, "passed"), 0.);
    let dc = Case::new(&deck.replace("SIN(1 0.5 1meg)", "1"));
    for sample in [&[][..], &draw[..]] {
        let out = dc.run(&[&common[..], sample].concat());
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr).contains("EmptyExcitation"),
            "{out:?}"
        );
    }
}

#[test]
fn pnoise_average_resistor() {
    let johnson = 4. * 1.380649e-23 * 300.15 / 1000.;
    for dt in ["10n", "9.99n", "5n", "1n"] {
        let c = Case::new(&format!(
            "* resistor current noise\nV1 x 0 SIN(0 1 1meg)\nR1 x 0 1k\n.tran {dt} 2u\n.end\n"
        ));
        let csv = c.csv(
            &[
                "pss",
                "--pnoise",
                "--netlist",
                "dut.sp",
                "--period",
                "1u",
                "--probe",
                "i(v1)",
                "--readout",
                "average",
                "--frequency",
                "40meg",
            ],
            0,
        );
        close(number(&csv, 0, "output_psd"), johnson, johnson * 1e-11);
        if dt == "1n" {
            let hb = c.csv(
                &[
                    "hb",
                    "--netlist",
                    "dut.sp",
                    "--fund",
                    "1meg",
                    "--probe",
                    "i(v1)",
                    "--pnoise",
                    "40meg",
                ],
                0,
            );
            close(number(&hb, 0, "output_psd"), johnson, johnson * 1e-11);
        }
    }
}

#[test]
fn mc_hb_hd_null() {
    let c = Case::new(
        "* null carrier\nV1 x 0 SIN(0 1 1meg)\nB1 y 0 V=v(x)*v(x)\nR1 y 0 1k\n.hb 1meg 5\n.end\n",
    );
    for k in ["5", "9"] {
        let common = [
            "mc",
            "--analysis",
            "hb",
            "--netlist",
            "dut.sp",
            "--runs",
            "2",
            "--probe",
            "v(y)",
            "--harmonics",
            k,
            "--harmonic",
        ];
        let csv = c.csv(&[&common[..], &["1,2"]].concat(), 5);
        for row in 0..2 {
            assert_eq!(cell(&csv, row, "status"), "unresolved");
            close(number(&csv, row, "h1_mag"), 0., 1e-15);
            close(number(&csv, row, "h2_real"), -0.25, 1e-14);
            assert_eq!(cell(&csv, row, "h2_hd_dbc"), "");
        }
        let gate = c.csv(
            &[
                &common[..],
                &["2", "--spec", "h2_hd_dbc < 340", "--min-yield", "100"],
            ]
            .concat(),
            1,
        );
        assert_eq!(number(&gate, 0, "unresolved"), 2.);
        assert_eq!(number(&gate, 0, "passed"), 0.);
        assert_eq!(number(&gate, 0, "h2_hd_dbc_count"), 0.);
        // Only the ratio is unavailable. The absolute coefficient can still qualify.
        let absolute = c.csv(
            &[
                &common[..],
                &["2", "--spec", "h2_mag > 0.2", "--min-yield", "100"],
            ]
            .concat(),
            5,
        );
        assert_eq!(number(&absolute, 0, "passed"), 2.);
    }
}

#[test]
fn mismatch_hb_hd_null() {
    let args = [
        "mismatch",
        "hb",
        "--netlist",
        "dut.sp",
        "--probe",
        "v(y)",
        "--harmonic",
        "2",
    ];
    // Exercise both the adjoint and the unused-draw path, with h1 omitted.
    for resistance in ["{r}", "1k"] {
        let deck = format!(
            "* squared sine
V1 x 0 SIN(0 1 1meg)
B1 z 0 V=v(x)*v(x)
.param r=agauss(1k,10,1)
R1 z y {resistance}
R2 y 0 1k
.hb 1meg 5
.end
"
        );
        let out = Case::new(&deck).run(&args);
        assert!(out.status.success(), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("unresolved HB carrier"));
        let csv = String::from_utf8(out.stdout).unwrap();
        close(number(&csv, 0, "nominal_real"), -0.125, 1e-14);
        assert_eq!(cell(&csv, 0, "hd_dbc"), "");
        assert_eq!(cell(&csv, 0, "sigma_dbc"), "");

        // A genuine small fundamental can give a very large finite ratio.
        let weak = deck.replace("v(x)*v(x)", "v(x)*v(x)+1e-12*v(x)");
        let csv = Case::new(&weak).csv(&args, 0);
        close(number(&csv, 0, "hd_dbc"), 20. * 5e11_f64.log10(), 0.01);
        assert!(number(&csv, 0, "sigma_dbc").is_finite());
    }
}

const TIGHT_OPTIONS: [&str; 2] = [
    ".options reltol=1e-10 vntol=1e-16 abstol=1e-21",
    ".options reltol=1e-11 vntol=1e-15",
];

fn pss_endpoints(deck: &str, options: &str, probe: &str) -> (f64, f64) {
    let c = Case::new(&format!("{deck}\n{options}\n.end\n"));
    let csv = c.csv(
        &[
            "pss",
            "--netlist",
            "dut.sp",
            "--period",
            "1u",
            "--probe",
            probe,
        ],
        0,
    );
    (
        number(&csv, 0, probe),
        number(&csv, csv.lines().count() - 2, probe),
    )
}

#[test]
fn pss_rc_small_signal() {
    let x = std::f64::consts::TAU * 0.1;
    let expected = -1e-9 * x / (1. + x * x);
    for dt in ["10n", "1n"] {
        let deck = format!(
            "* low-level tone\nV1 a 0 SIN(0 1n 1meg)\nR1 a b 1k\nC1 b 0 100p\n.tran {dt} 10u"
        );
        for options in std::iter::once("").chain(TIGHT_OPTIONS) {
            let (start, end) = pss_endpoints(&deck, options, "v(b)");
            close(start, expected, if dt == "10n" { 5e-14 } else { 5e-16 });
            close(start, end, 1e-16);
        }
    }
}

fn check_tight_pss(deck: &str, probe: &str, expected: f64, tolerance: f64) {
    for options in TIGHT_OPTIONS {
        let (start, end) = pss_endpoints(deck, options, probe);
        close(start, expected, tolerance);
        close(start, end, 5e-10);
    }
}

#[test]
fn pss_biased_rc_tight_tolerances() {
    let x = std::f64::consts::TAU * 0.1;
    check_tight_pss(
        "* biased RC
V1 a 0 SIN(5 1m 1meg)
R1 a b 1k
C1 b 0 100p
.tran 1n 10u",
        "v(b)",
        5. - 1e-3 * x / (1. + x * x),
        5e-10,
    );
}

#[test]
fn pss_high_q_rlc_tight_tolerances() {
    // At resonance the capacitor voltage lags by 90 degrees with gain Q.
    for (r, l, c, q, tolerance) in [
        (
            "1",
            "15.915494309189535u",
            "1.5915494309189535n",
            100.,
            3e-7,
        ),
        (
            "0.01",
            "1.5915494309189533e-06",
            "1.5915494309189534e-08",
            1000.,
            2e-5,
        ),
    ] {
        let deck = format!(
            "* biased series resonator
V1 a 0 SIN(5 1m 1meg)
R1 a r {r}
L1 r b {l}
C1 b 0 {c}
.tran 1n 10u"
        );
        check_tight_pss(&deck, "v(b)", 5. - q * 1e-3, tolerance);
    }
}

#[test]
fn pss_bjt_amp_tight_tolerances() {
    // Collector voltage at phase zero from a nine-harmonic HB solution.
    check_tight_pss(
        "* common-emitter amplifier
VCC vcc 0 5
V1 a 0 SIN(0 5m 1meg)
C1 a b 100n
R1 vcc b 47k
R2 b 0 10k
RC vcc c 1k
RE e 0 200
CE e 0 1u
Q1 c b e qn
.model qn npn(is=1e-15 bf=100)
.tran 5n 10u",
        "v(c)",
        4.3889954516,
        1e-6,
    );
}

#[test]
fn mc_wave_avg_below_min() {
    let c = Case::new("* average\nV1 x 0 1.5\nR1 x 0 1k\n.tran 1n 1u\n.meas tran av avg v(x)\n.meas tran mn min v(x)\n.meas tran mx max v(x)\n.end\n");
    c.csv(
        &[
            "sim",
            "--netlist",
            "dut.sp",
            "--probe",
            "v(x)",
            "--wave-out",
            "constant.zwf",
        ],
        0,
    );
    let offline = c.csv(
        &[
            "wave",
            "meas",
            "constant.zwf",
            "--meas",
            ".meas tran av avg v(x)",
        ],
        0,
    );
    assert!(
        offline.contains(&format!("\"av\":{:.17e}", 1.5)),
        "{offline}"
    );
    let trials = c.csv(
        &[
            "mc",
            "--analysis",
            "tran",
            "--netlist",
            "dut.sp",
            "--runs",
            "4",
        ],
        0,
    );
    for row in 0..4 {
        for name in ["av", "mn", "mx"] {
            assert_eq!(number(&trials, row, name), 1.5);
        }
    }
    let gate = c.csv(
        &[
            "mc",
            "--analysis",
            "tran",
            "--netlist",
            "dut.sp",
            "--runs",
            "4",
            "--spec",
            "av < 1.5",
            "--spec",
            "mn >= 1.5",
            "--min-yield",
            "100",
        ],
        1,
    );
    for col in ["av_mean", "mn_mean", "mx_mean"] {
        assert_eq!(number(&gate, 0, col), 1.5);
    }
    assert_eq!(number(&gate, 0, "spec_1_passed"), 0.);
    assert_eq!(number(&gate, 0, "spec_2_passed"), 4.);
    assert_eq!(number(&gate, 0, "passed"), 0.);
}

#[test]
fn nport_lossless_gamma_opt() {
    let c = Case::new("* S parameters\nP1 a 0 port=1 z0=50\nP2 b 0 port=2 z0=50\nT1 a 0 b 0 z0=50 td=1n\n.sp lin 2 250meg 500meg\n.end\n");
    fs::write(c.0.join("line.scs"), "simulator lang=spectre\nP1 (a 0) port num=1 r=50\nP2 (b 0) port num=2 r=50\nN1 (a 0 b 0) nport file=\"line.s2p\"\nanalysis sp start=250M stop=500M lin=2\n").unwrap();
    for format in ["MA", "RI", "DB"] {
        c.csv(
            &[
                "sp",
                "--netlist",
                "dut.sp",
                "--touchstone",
                "line.s2p",
                "--touchstone-format",
                format,
            ],
            0,
        );
        let csv = c.csv(&["sp", "--netlist", "line.scs"], 0);
        assert!(csv.lines().count() >= 3);
        for i in 0..csv.lines().count() - 1 {
            for col in ["gamma_opt_re", "gamma_opt_im"] {
                assert_eq!(number(&csv, i, col), 0., "{format} {csv}");
            }
            let phase = -std::f64::consts::TAU * number(&csv, i, "frequency_hz") * 1e-9;
            close(number(&csv, i, "s21_re"), phase.cos(), 1e-13);
            close(number(&csv, i, "s21_im"), phase.sin(), 1e-13);
            close(number(&csv, i, "rn_ohm"), 0., 1e-12);
            close(number(&csv, i, "nfmin_db"), 0., 1e-12);
        }
    }
}

#[test]
fn hb_diode_stagnation() {
    let c = Case::new("* ideal\nV1 a 0 SIN(0.1 1u 1meg)\nD1 a 0 d\n.model d d(is=1p)\n.end\n");
    for k in ["3", "5", "7", "9"] {
        let csv = c.csv(
            &[
                "hb",
                "--netlist",
                "dut.sp",
                "--probe",
                "v(a)",
                "--fund",
                "1meg",
                "--harmonics",
                k,
            ],
            0,
        );
        close(number(&csv, 0, "amplitude"), 0.1, 1e-14);
        close(number(&csv, 1, "amplitude"), 1e-6, 1e-17);
        close(number(&csv, 1, "phase_deg"), -90., 1e-8);
    }
}

#[test]
fn periodic_noise_mos1_diagnostic() {
    let c = Case::new("* MOS1\nV1 x 0 DC 0.7 AC 1 SIN(0.7 0.01 1meg)\nV2 vdd 0 1.5\nR1 vdd y 1k\nM1 y x 0 0 n w=10u l=1u\n.model n nmos(level=1 vto=0.4 kp=100u)\n.tran 1n 3u\n.end\n");
    let hb = [
        "hb",
        "--netlist",
        "dut.sp",
        "--fund",
        "1meg",
        "--harmonics",
        "7",
        "--probe",
        "v(y)",
    ];
    close(number(&c.csv(&hb, 0), 1, "amplitude"), 0.003, 1e-10);
    for args in [
        [&hb[..], &["--pnoise", "100k"]].concat(),
        vec![
            "pss",
            "--pnoise",
            "--netlist",
            "dut.sp",
            "--period",
            "1u",
            "--probe",
            "v(y)",
            "--frequency",
            "100k",
        ],
    ] {
        let out = c.run(&args);
        let msg = String::from_utf8_lossy(&out.stderr).to_lowercase();
        assert!(
            !out.status.success()
                && msg.contains("m1")
                && msg.contains("mos1")
                && msg.contains("periodic")
                && !msg.contains("osdi"),
            "{out:?}"
        );
    }
}
