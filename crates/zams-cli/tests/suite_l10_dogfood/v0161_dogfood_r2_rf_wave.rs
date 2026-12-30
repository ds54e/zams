//! CLI regressions for the second RF and waveform dogfood run.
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
        let case = Self(test_dir::create("zams-dogfood"));
        case.write("dut.sp", deck);
        case
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }

    fn success(&self, args: &[&str]) -> String {
        let out = self.run(args);
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[test]
fn inclusive_endpoint_keeps_spike_in_query_soa_and_diff() {
    let deck =
        "spike\nV1 n 0 pwl(0 0 6n 0 7n 1 8n 0 10n 0)\nR1 n 0 1k\n.tran 1n 10n\n.save v(n)\n.end\n";
    let c = Case::new(deck);
    c.write("quiet.sp", &deck.replace("7n 1", "7n 0"));
    c.success(&["dut.sp", "-o", "spike.zwf"]);
    c.success(&["quiet.sp", "-o", "quiet.zwf"]);
    let query = c.success(&[
        "wave",
        "query",
        "spike.zwf",
        "--probe",
        "v(n)",
        "--start",
        "7n",
        "--end",
        "7n",
    ]);
    assert_eq!(query.lines().count(), 2);
    assert!(query.trim().ends_with(",1"), "{query}");
    let soa = c.run(&[
        "wave",
        "soa",
        "spike.zwf",
        "--probe",
        "v(n)",
        "--limit",
        "0.5",
        "--end",
        "7n",
    ]);
    assert_eq!(soa.status.code(), Some(1), "{soa:?}");
    let soa = String::from_utf8(soa.stdout).unwrap();
    assert!(
        soa.contains("\"peak_abs\":1,") && soa.contains("\"violated\":true"),
        "{soa}"
    );
    let diff = c.run(&[
        "wave",
        "diff",
        "spike.zwf",
        "quiet.zwf",
        "--end",
        "7n",
        "--atol",
        "1e-6",
        "--format",
        "json",
    ]);
    assert!(!diff.status.success());
    let json = String::from_utf8(diff.stdout).unwrap();
    assert!(
        json.contains("\"samples\":8,\"mismatches\":1,\"max_abs\":1,"),
        "{json}"
    );
}

#[test]
fn find_filters_interpolated_crossing_inside_boundary_brackets() {
    let c = Case::new("ramp\nV1 n 0 pwl(0 0 10n 10)\nR1 n 0 1k\n.tran 1n 10n\n.save v(n)\n.end\n");
    c.success(&["dut.sp", "-o", "ramp.zwf"]);
    let args = [
        "wave", "find", "ramp.zwf", "--probe", "v(n)", "--cross", "4.5",
    ];
    let all = c.success(&args);
    let row = all.lines().nth(1).unwrap();
    let time = row
        .strip_prefix("5,")
        .unwrap()
        .strip_suffix(",rise")
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!((time - 4.5e-9).abs() < 1e-23);
    for (start, end, inside) in [
        ("4.25n", "6n", true),
        ("3n", "4.75n", true),
        ("4.25n", "4.75n", true),
        ("4.5n", "4.5n", true),
        ("4.6n", "6n", false),
        ("3n", "4.4n", false),
    ] {
        let found = c.success(&[&args[..], &["--start", start, "--end", end]].concat());
        assert_eq!(
            found,
            if inside {
                &all
            } else {
                "row,time_s,direction\n"
            }
        );
    }
}

#[test]
fn strict_dc_list_preserves_repeated_and_reversed_visits() {
    let c =
        Case::new("divider\nV1 in 0 0\nR1 in out 1k\nR2 out 0 1k\n.dc V1 LIST 0 2 2 1 0\n.end\n");
    let csv = c.success(&["dc", "--netlist", "dut.sp", "--probe", "v(out)"]);
    assert_eq!(csv, "source_value,v(out)\n0,0\n2,1\n2,1\n1,0.5\n0,0\n");
    let manifest = r#"{"schema_version":2,"cases":[{"name":"dc","analysis":"dc","netlist":"dut.sp","probe":"v(out)","golden_csv":"list.csv","grid_mode":"strict"}]}"#;
    c.write("cases.json", manifest);
    c.write("list.csv", &csv);
    let args = ["check", "--manifest", "cases.json", "--json"];
    let result = c.success(&args);
    assert!(
        result.contains("\"status\":\"PASS\"") && result.contains("\"max_abs_error\":0"),
        "{result}"
    );
    c.write("list.csv", &csv.replacen("2,1", "1,1", 1));
    assert!(!c.run(&args).status.success());
    c.write("list.csv", &csv);
    c.write("cases.json", &manifest.replace("strict", "interpolate"));
    let out = c.run(&args);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("strictly monotonic"),
        "{out:?}"
    );
}

#[test]
fn mc_raw_identifies_ac_magnitude_and_operating_point() {
    let c = Case::new("drive\nV1 in 0 5 ac 2\nR1 in 0 1k\n.ac lin 2 1 2\n.end\n");
    for (mode, name, expected) in [
        ("ac", "AC Analysis (final magnitude)", 2.),
        ("op", "Operating Point", 5.),
    ] {
        c.success(&[
            "mc",
            "--netlist",
            "dut.sp",
            "--analysis",
            mode,
            "--runs",
            "1",
            "--probe",
            "v(in)",
            "--raw-out",
            "trial.raw",
            "--raw-ascii",
        ]);
        let raw = fs::read_to_string(c.0.join("trial.raw")).unwrap();
        assert!(
            raw.contains(&format!(
                "Plotname: Monte Carlo {name} Trial 0\nFlags: real\n"
            )),
            "{raw}"
        );
        let value = raw
            .split_once("Values:\n")
            .unwrap()
            .1
            .split_whitespace()
            .nth(1)
            .unwrap();
        assert_eq!(value.parse::<f64>().unwrap(), expected);
    }
}

#[test]
fn sweep_csv_keeps_run_and_time_headers_unique() {
    for axis in ["run", "time_s"] {
        let c = Case::new(&format!("sweep\n.param {axis}=10\nV1 n 0 {{{axis}}}\nR1 n 0 1k\n.step param {axis} list 10 20\n.tran 1n 2n\n.save v(n)\n.end\n"));
        c.success(&["dut.sp", "-o", "sweep.zwf"]);
        let csv = c.success(&[
            "wave",
            "export",
            "sweep.zwf",
            "--format",
            "csv",
            "--probe",
            "v(n)",
        ]);
        let mut lines = csv.lines();
        assert_eq!(
            lines.next().unwrap(),
            format!("run,sweep_{axis},time_s,v(n)")
        );
        let pairs = lines
            .map(|line| line.split(',').take(2).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        assert_eq!(
            pairs,
            [
                ["0", "10"],
                ["0", "10"],
                ["0", "10"],
                ["1", "20"],
                ["1", "20"],
                ["1", "20"]
            ]
        );
    }
}

#[test]
fn sampled_pnoise_rejects_unbounded_white_feedthrough_at_any_mesh_size() {
    let c = Case::new("");
    let args = [
        "pss",
        "--pnoise",
        "--netlist",
        "dut.sp",
        "--period",
        "1e-6",
        "--frequency",
        "100k",
        "--probe",
        "v(out)",
        "--readout",
    ];
    for dt in ["10n", "5n", "2n"] {
        let deck = format!("white\nV1 in 0 sin(0 1 1meg)\nR1 in out 1k\n.tran {dt} 2u\n.end\n");
        c.write("dut.sp", &deck);
        let sampled = [&args[..], &["sampled"]].concat();
        let out = c.run(&sampled);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && err.contains("unbounded")
                && err.contains("white noise feedthrough"),
            "{out:?}"
        );
        let psd = |csv: String| {
            csv.lines()
                .nth(1)
                .unwrap()
                .split_once(',')
                .unwrap()
                .1
                .parse::<f64>()
                .unwrap()
        };
        let average = psd(c.success(&[&args[..], &["average"]].concat()));
        assert!((average / (4. * 1.380649e-23 * 300.15 * 1000.) - 1.).abs() < 2e-5);
        // An extra capacitor across the ideal drive must not change
        // whether the resistor has a direct path to the readout.
        for extra in ["", "C2 in 0 1n\n"] {
            c.write(
                "dut.sp",
                &deck.replace(".tran", &format!("C1 out 0 1n\n{extra}.tran")),
            );
            let filtered = psd(c.success(&sampled));
            assert!(filtered.is_finite() && filtered > 0.);
        }
    }
}

fn sp_row(deck: &str) -> std::collections::BTreeMap<String, f64> {
    let c = Case::new(deck);
    let csv = c.success(&["sp", "--netlist", "dut.sp", "--temp", "16.85"]);
    let mut lines = csv.lines();
    lines
        .next()
        .unwrap()
        .split(',')
        .map(String::from)
        .zip(lines.next().unwrap().split(',').map(|s| s.parse().unwrap()))
        .collect()
}

#[test]
fn weak_capacitive_coupling_keeps_passive_stability_margins() {
    for z in [50, 100] {
        for noise in [0, 1] {
            for shunt in ["in", "out"] {
                let row = sp_row(&format!("passive\nP1 in 0 port=1 z0={z}\nP2 out 0 port=2 z0={z}\nC1 in out 1f\nR1 {shunt} 0 {z}\n.sp lin 1 1k 1k {noise}\n.end\n"));
                assert!(row["s12_im"] > 0. && row["s21_im"] > 0.);
                for name in ["k", "mu", "mu_prime"] {
                    assert!((row[name] - 1.).abs() < 1e-10, "{name} {row:?}");
                }
            }
        }
    }
}

#[test]
fn lossless_series_reactance_preserves_minimum_noise_figure() {
    let ports = "pad\nP1 in 0 port=1 z0=50\nP2 out 0 port=2 z0=50\n";
    let pad = "R1 a 0 50\nR2 a out 50\n.sp lin 1 1k 1k\n.end\n";
    let bare = sp_row(&format!("{ports}{}", pad.replace(" a ", " in ")));
    let expected = 10. * (3. + 2. * std::f64::consts::SQRT_2).log10();
    assert!((bare["nfmin_db"] - expected).abs() < 1e-10);
    for (cap, farads) in [("1f", 1e-15), ("1p", 1e-12), ("1u", 1e-6)] {
        let row = sp_row(&format!("{ports}C1 in a {cap}\n{pad}"));
        // Optimum source impedance is R/sqrt(2) + j/(omega C).
        let r = 50. / std::f64::consts::SQRT_2;
        let x = 1. / (std::f64::consts::TAU * 1000. * farads);
        let denom = (r + 50.).powi(2) + x * x;
        assert!((row["nfmin_db"] - expected).abs() < 1e-9, "{row:?}");
        assert!(row["nf_db"] > bare["nf_db"]);
        assert!(
            (row["rn_ohm"] / (50. + 2. * x * x / 50.) - 1.).abs() < 1e-10,
            "{row:?}"
        );
        assert!(
            (row["gamma_opt_re"] - (1. - 100. * (r + 50.) / denom)).abs() < 1e-12,
            "{row:?}"
        );
        assert!(
            (row["gamma_opt_im"] / (100. * x / denom) - 1.).abs() < 1e-10,
            "{row:?}"
        );
    }
}

#[test]
fn shunt_reactance_preserves_weak_coupling_stability_at_arbitrary_phase() {
    for cap in ["0.1u", "1u", "3.3u"] {
        for noise in [0, 1] {
            for (node, load) in [("in", "out"), ("out", "in")] {
                let row = sp_row(&format!("passive\nP1 in 0 port=1 z0=50\nP2 out 0 port=2 z0=50\nC1 in out 1f\nC2 {node} 0 {cap}\nR1 {load} 0 50\n.sp lin 1 1k 1k {noise}\n.end\n"));
                for name in ["k", "mu", "mu_prime"] {
                    assert!((row[name] - 1.).abs() < 1e-10, "{name} {row:?}");
                }
            }
        }
    }
}

#[test]
fn shunt_reactance_preserves_minimum_noise_figure_at_arbitrary_phase() {
    let expected = 10. * (3. + 2. * std::f64::consts::SQRT_2).log10();
    for cap in ["0.1u", "1u", "3.3u"] {
        let row = sp_row(&format!("pad\nP1 in 0 port=1 z0=50\nP2 out 0 port=2 z0=50\nC1 in a 1f\nC2 in 0 {cap}\nR1 a 0 50\nR2 a out 50\n.sp lin 1 1k 1k\n.end\n"));
        assert!((row["nfmin_db"] - expected).abs() < 1e-9, "{row:?}");
    }
}

#[test]
fn active_two_ports_retain_signed_stability_margins() {
    let ports = "active\nP1 in 0 port=1 z0=50\nP2 out 0 port=2 z0=50\n";
    for noise in [0, 1] {
        let sweep = format!(".sp lin 1 1k 1k {noise}\n.end\n");
        // The negative shunt overcomes the output load. In the weak coupling
        // limit S22 tends to -5 and the input margin tends to -|S21|²/2.
        let row = sp_row(&format!(
            "{ports}C1 in out 1f\nC2 in 0 3.3u\nG1 out 0 out 0 -0.03\n{sweep}"
        ));
        for (name, expected) in [("k", 1.), ("mu", -0.2), ("mu_prime", -1.)] {
            assert!((row[name] - expected).abs() < 1e-9, "{name} {row:?}");
        }
        // Normalized Y has zero diagonals and both off-diagonals equal to 2.
        let row = sp_row(&format!(
            "{ports}G1 in 0 out 0 0.04\nG2 out 0 in 0 0.04\n{sweep}"
        ));
        for (name, expected) in [("k", -1.), ("mu", -1.), ("mu_prime", -1.)] {
            assert!((row[name] - expected).abs() < 1e-10, "{name} {row:?}");
        }
    }
}

fn sampled_rc(elements: &str, probe: &str, bounded: bool) {
    for sources in [
        "V1 in 0 sin(0 1 1meg)",
        "Vdd dd 0 1\nVin in 0 sin(0 1 1meg)",
        "Vin in 0 sin(0 1 1meg)\nVdd dd 0 1",
    ] {
        let deck = format!("sampled\n{sources}\n{elements}\n.tran 10n 2u\n.end\n");
        let out = Case::new(&deck).run(&[
            "pss",
            "--pnoise",
            "--netlist",
            "dut.sp",
            "--period",
            "1u",
            "--frequency",
            "100k",
            "--probe",
            probe,
            "--readout",
            "sampled",
        ]);
        if bounded {
            assert!(out.status.success(), "{deck} {out:?}");
            let csv = String::from_utf8(out.stdout).unwrap();
            let psd = csv
                .lines()
                .nth(1)
                .unwrap()
                .split_once(',')
                .unwrap()
                .1
                .parse::<f64>()
                .unwrap();
            assert!(psd.is_finite() && psd > 0., "{deck} {csv}");
        } else {
            assert!(
                !out.status.success()
                    && out.stdout.is_empty()
                    && String::from_utf8_lossy(&out.stderr)
                        .contains("unbounded direct white noise feedthrough"),
                "{deck} {out:?}"
            );
        }
    }
}

#[test]
fn sampled_pnoise_accepts_capacitors_returned_to_an_ideal_drive() {
    for (c3, c4) in [("35.51p", "4.338p"), ("0.198048p", "0.148476p")] {
        sampled_rc(
            &format!("R1 in out 181.5\nR2 in a 84.44\nC3 out in {c3}\nC4 in a {c4}"),
            "v(out)",
            true,
        );
    }
}

#[test]
fn sampled_pnoise_rejects_white_noise_on_a_floating_capacitor_island() {
    let island = "R1 b in 19.37\nR2 out a 43.28k\nR3 0 a 3982\nC4 a b 80.95f\nC5 out b 57.55p";
    sampled_rc(island, "v(b)", false);
    sampled_rc(island, "v(b,out)", true);
}

#[test]
fn sampled_pnoise_psp103_with_a_capacitive_load() {
    let Ok(root) = zams_cli::env_compat::osdi_dir(None) else {
        return;
    };
    let lib = root.join("osdi/psp103.osdi");
    if !lib.is_file() {
        eprintln!("optional PSP103 library absent");
        return;
    }
    // With a 0.1 ns output time constant the samples 10 ns apart are
    // uncorrelated. Compare with 2 T times the sample-phase variance.
    for (drive, variance) in [("0.3", 6.2773e-7), ("10m", 6.3410e-7)] {
        let c = Case::new(&format!(
            "PSP103 sampled noise
V1 vdd 0 1.2
Vin g 0 sin(0.6 {drive} 100meg)
N1 o g 0 0 nm
Rl o vdd 5k
Cl o 0 20f
.model nm psp103va type=1
.tran 5p 10n 0 5p
.end"
        ));
        let csv = c.success(&[
            "pss",
            "--pnoise",
            "--netlist",
            "dut.sp",
            "--period",
            "10n",
            "--start",
            "10n",
            "--frequency",
            "1meg",
            "--probe",
            "v(o)",
            "--readout",
            "sampled",
            "--osdi",
            lib.to_str().unwrap(),
        ]);
        let psd: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse()
            .unwrap();
        assert!(
            (psd / (2e-8 * variance) - 1.).abs() < 0.01,
            "{drive}: {csv}"
        );
    }
}
