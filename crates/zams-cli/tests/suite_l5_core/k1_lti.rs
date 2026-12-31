#[path = "../support/analysis_command.rs"]
mod analysis_command;
#[path = "../k1_lti/diff_stb.rs"]
mod diff_stb;
#[path = "../support/oracle.rs"]
mod oracle;
#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../k1_lti/pstb.rs"]
mod pstb;
#[path = "../k1_lti/pz.rs"]
mod pz;
#[path = "../k1_lti/typed_laplace.rs"]
mod typed_laplace;

use std::f64::consts::TAU;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use zams_solve::Complex64 as Z;

const RC: &str = "RC filter
Vin in 0 DC 1 AC 1
Rload in out 1k
Cload out 0 1u
.ac dec 7 1 1meg
.noise V(out,0) Vin dec 7 1 1meg
";
const LOOP: &str = "Bilateral two-port
Rp p 0 1k
Rn n 0 2k
Cp p 0 10n
Ccross p n 2n
Gforward p 0 n 0 5m
Greverse n 0 p 0 0.8m
";
const GRID: &str = "dec 4 1 1meg";

fn ngspice() -> PathBuf {
    zams_cli::env_compat::executable_path(osdi_dir::osdi_dir().join("bin").join("ngspice"))
}

struct Bench(PathBuf);
impl Bench {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("k1-lti-{name}-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }
    fn output(&self, body: &str, cmd: &str, flags: &[&str]) -> Output {
        fs::write(self.0.join("test.sp"), body).unwrap();
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(analysis_command::args(cmd))
            .args(["--netlist", "test.sp"])
            .args(flags)
            .output()
            .unwrap()
    }
    fn cli(&self, body: &str, cmd: &str, flags: &[&str]) -> Vec<Vec<f64>> {
        let csv = success(self.output(body, cmd, flags));
        csv.lines()
            .skip(1)
            .map(|row| {
                row.split(',')
                    .map(|v| {
                        if v.is_empty() {
                            f64::NAN
                        } else {
                            v.parse().unwrap()
                        }
                    })
                    .collect()
            })
            .collect()
    }
    fn oracle(&self, body: &str, setup: &str, analysis: &str, vectors: &str) -> Vec<Vec<f64>> {
        let ng = zams_api::clean_canonicalize(&ngspice()).unwrap();
        assert!(
            success(Command::new(&ng).arg("--version").output().unwrap()).contains("ngspice-47")
        );
        fs::write(self.0.join("oracle.sp"), format!("{body}\n.control\n{setup}\n{analysis}\nset numdgt=17\nset wr_singlescale\nwrdata reference {vectors}\nquit\n.endc\n.end\n")).unwrap();
        let file = self.0.join("reference");
        if file.exists() {
            fs::remove_file(&file).unwrap();
        }
        let log = success(
            Command::new(&ng)
                .current_dir(&self.0)
                .args(["-n", "-b", "oracle.sp"])
                .output()
                .unwrap(),
        );
        fs::read_to_string(file)
            .unwrap_or_else(|e| panic!("{e}: {log}"))
            .lines()
            .map(|s| s.split_whitespace().map(|v| v.parse().unwrap()).collect())
            .collect()
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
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
fn compare(actual: Z, expected: Z) -> f64 {
    let relative = (actual - expected).abs() / expected.abs();
    assert!(
        relative <= 1e-6,
        "{actual:?} vs {expected:?}: relative error {relative:e}"
    );
    relative
}
fn real(x: f64) -> Z {
    Z::new(x, 0.)
}
fn phasor(row: &[f64]) -> Z {
    Z::new(row[1], row[2])
}

#[test]
fn sensitivity_linear_grid_from_dc_matches_the_card() {
    let bench = Bench::new("sens-dc");
    let deck = "RC\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nC1 out 0 1n\n";
    let card = success(bench.output(&format!("{deck}.sens v(out) ac lin 2 0 1k"), "sens", &[]));
    let sweep = |scale| {
        bench.output(
            deck,
            "sens",
            &[
                "--probe", "v(out)", "--start", "0", "--stop", "1k", "--points", "2", "--scale",
                scale,
            ],
        )
    };
    assert_eq!(success(sweep("lin")), card);
    assert!(card.contains("0,\"v1.acmag\",1,1,0\n"));
    assert_eq!(sweep("log").status.code(), Some(3));
}

#[test]
fn differential_headers_match_csv_files() {
    let bench = Bench::new("differential-csv");
    let deck =
        "divider\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nR2 out 0 3k\n.save v(in,out) v(out) v(in)\n";
    for (command, analysis) in [
        ("op", ".op"),
        ("dc", ".dc V1 1 2 1"),
        ("ac", ".ac lin 1 1k 1k"),
    ] {
        let input = format!("{deck}{analysis}");
        let csv = success(bench.output(&input, command, &[]));
        success(bench.output(&input, command, &["-o", "out.csv"]));
        let file = fs::read_to_string(bench.0.join("out.csv")).unwrap();
        let header = csv.lines().next().unwrap();
        assert_eq!(Some(header), file.lines().next(), "{command}");
        if command == "ac" {
            for part in ["real", "imag", "magnitude", "phase_deg"] {
                assert!(
                    header.contains(&format!("\"{part}(v(in,out))\"")),
                    "{header}"
                );
            }
        } else {
            assert!(header.ends_with("\"v(in,out)\",v(out),v(in)"), "{header}");
            assert!(csv.lines().nth(1).unwrap().ends_with("0.25,0.75,1"));
        }
    }
}

#[test]
fn verify_ngspice_omits_only_the_zams_check_cards() {
    if !ngspice().is_file() && oracle::ngspice().is_none() {
        return;
    }
    let bench = Bench::new("verify-checks");
    let deck = |checks: &str| {
        format!(
            "RC
V1 a 0 PULSE(0 1 10n 1n 1n 50n 100n)
R1 a b 1k
C1 b 0 1p
{checks}
.tran 1n 100n 0 0.05n
.end"
        )
    };
    let run = |checks| {
        bench.output(
            &deck(checks),
            "sim",
            &[
                "--probe",
                "v(b)",
                "--verify-ngspice",
                "--json-out",
                "checks.json",
            ],
        )
    };
    let expected = success(run(""));
    for card in [".ASSERT v(b) max=1.5", ".soa v(b) 2", ".biaschk v(b) 1.5"] {
        assert_eq!(success(run(card)), expected, "{card}");
    }
    for card in [".assert v(b) max=0.1", ".biaschk v(b) 0.1"] {
        let violated = run(card);
        assert_eq!(violated.status.code(), Some(1), "{card}");
        assert!(String::from_utf8_lossy(&violated.stderr).contains(".assert violated"));
    }
    // A passing assertion requests monitor evaluation in sim. Only the
    // advisory limit fails. Explicit SOA analysis makes that limit binding.
    let cards = ".assert v(b) 1.5\n.soa v(b) 0.1";
    assert_eq!(success(run(cards)), expected);
    let checks = fs::read_to_string(bench.0.join("checks.json")).unwrap();
    assert!(
        checks.contains(r#""kind":"soa","status":"FAIL","binding":false"#),
        "{checks}"
    );
    let violated = bench.output(&deck(cards), "sim", &["--soa", "--json-out", "checks.json"]);
    assert_eq!(violated.status.code(), Some(1));
    let checks = fs::read_to_string(bench.0.join("checks.json")).unwrap();
    assert!(
        checks.contains(r#""kind":"soa","status":"FAIL","binding":true"#),
        "{checks}"
    );
}

#[test]
fn verify_ngspice_samples_saved_resistor_current() {
    if !ngspice().is_file() && oracle::ngspice().is_none() {
        return;
    }
    let bench = Bench::new("verify-resistor");
    let deck =
        "RC\nV1 in 0 PULSE(0 1 0 1n 1n 2u 5u)\nR1 in out 1k\nC1 out 0 1n\n.tran 10n 1u 0 5n\n";
    let saved = format!("{deck}.save v(out) @r1[i]");
    let csv = success(bench.output(&saved, "sim", &["--verify-ngspice"]));
    assert!(csv.starts_with("time_s,v(out),i(@r1[i])\n"));
    assert_eq!(
        csv,
        success(bench.output(
            deck,
            "sim",
            &["--probe", "v(out),i(@r1[i])", "--verify-ngspice"]
        ))
    );
}

const POLY: &str = "Polynomial sources
Vdrive a 0 DC 2 AC 1
Vref ref 0 1
Vbias b 0 -1
Xsrc a b ref out g polys
Rload g 0 1k
.subckt polys a b ref out g
.param scale=2
Eone out ref POLY(1) (a,ref) (1, {scale}, -3, 4)
Gtwo g 0 poly(2) a ref b ref 1m -2m 3m 4m 5m -6m
+ 7m -8m
.ends
.options reltol=1e-10 abstol=1e-15 vntol=1e-12
.dc Vdrive -1 3 1
";

#[test]
fn poly_sources_match_dc_polynomials_and_ac_derivatives() {
    let bench = Bench::new("poly");
    for (probe, is_voltage) in [("v(out)", true), ("v(g)", false)] {
        let rows = bench.cli(POLY, "dc", &["--probe", probe]);
        assert_eq!(rows.len(), 5);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row[0], i as f64 - 1.);
            let x = row[0] - 1.;
            let y = -2.;
            let expected = if is_voltage {
                1. + (1. + 2. * x - 3. * x * x + 4. * x * x * x)
            } else {
                // G draws current from the output. The 1 kΩ load converts mA to volts.
                -(1. - 2. * x + 3. * y + 4. * x * x + 5. * x * y - 6. * y * y + 7. * x * x * x
                    - 8. * x * x * y)
            };
            assert!(
                (row[1] - expected).abs() < 1e-9,
                "{probe}: {row:?} vs {expected}"
            );
        }
        let ac = bench.cli(
            POLY,
            "ac",
            &["--probe", probe, "--start", "1000", "--source", "Vdrive"],
        );
        // At x=1, y=-2, differentiate with respect to Vdrive.
        assert!((ac[0][1] - if is_voltage { 8. } else { -49. }).abs() < 1e-9);
        assert!(ac[0][2].abs() < 1e-12);
    }
}

#[test]
fn ngspice47_poly_sources_match_across_dc_sweep() {
    let bench = Bench::new("poly-oracle");
    let reference = if ngspice().is_file() {
        bench.oracle(POLY, "", "dc Vdrive -1 3 1", "v(out) v(g)")
    } else {
        // Same ngspice-47 wrdata sweep, for checkouts without the oracle bundle.
        vec![
            vec![-1., -46., -19.000000000000004],
            vec![0., -7., 4.0000000000000036],
            vec![1., 2., 29.000000000000004],
            vec![2., 5., 14.000000000000014],
            vec![3., 26., -83.],
        ]
    };
    assert_eq!(reference.len(), 5);
    for (col, probe) in [(1, "v(out)"), (2, "v(g)")] {
        let rows = bench.cli(POLY, "dc", &["--probe", probe]);
        assert_eq!(rows.len(), reference.len());
        for (row, ng) in rows.iter().zip(&reference) {
            assert_eq!(row[0], ng[0]);
            assert!(
                (row[1] - ng[col]).abs() < 1e-7,
                "{probe}: {row:?} vs {ng:?}"
            );
        }
    }
}

#[test]
fn rc_parallel_phasors_and_input_output_psd() {
    let bench = Bench::new("rc");
    let ac = |workers| bench.cli(RC, "ac", &["--probe", "v(out)", "--threads", workers]);
    let serial = ac("1");
    let parallel = ac("20");
    let noise = bench.cli(RC, "noise", &["--threads", "1"]);
    assert_eq!(noise, bench.cli(RC, "noise", &["--threads", "20"]));
    assert_eq!(serial.len(), 43);
    assert_eq!(parallel.len(), serial.len());
    assert_eq!(noise.len(), serial.len());
    let thermal = 4. * 1.380649e-23 * 300.15 * 1e3;
    for ((s, p), n) in serial.iter().zip(parallel).zip(noise) {
        assert_eq!((s[0], s[0]), (p[0], n[0]));
        let response = real(1.) / Z::new(1., TAU * n[0] * 1e-3);
        assert!(s.iter().zip(&p).all(|(a, b)| a.to_bits() == b.to_bits()));
        compare(phasor(s), response);
        compare(phasor(&p), response);
        compare(real(n[1]), real(thermal * response.abs().powi(2)));
        compare(real(n[2]), real(thermal));
    }
}

#[test]
fn frequency_worker_limits_apply_to_noise_and_stability() {
    let bench = Bench::new("workers");
    fs::write(bench.0.join("test.sp"), RC).unwrap();
    for command in ["noise", "stb"] {
        for workers in ["0", "257", "many"] {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&bench.0)
                .args(analysis_command::args(command))
                .args(["--netlist", "test.sp", "--threads", workers])
                .output()
                .unwrap();
            assert!(!out.status.success());
            assert!(String::from_utf8_lossy(&out.stderr).contains("--threads"));
        }
    }
}

#[test]
fn ac_changing_pivots_is_bit_exact_across_worker_counts() {
    let bench = Bench::new("pivot");
    let deck = "pivot changes across frequency decades
I1 0 a DC 0 AC 1
Ca a 0 10u
Cb b 0 1u
Gac a 0 c 0 .01
Gba b 0 a 0 .1
Gca c 0 a 0 1
Gcb c 0 b 0 .001
.ac dec 6 1 1g";
    let bits = |workers| {
        bench
            .cli(deck, "ac", &["--probe", "v(c)", "--threads", workers])
            .into_iter()
            .flatten()
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    assert_eq!(bits("1"), bits("20"));
}

#[test]
fn directed_gain_accounts_for_reverse_capacitive_feedthrough() {
    let bench = Bench::new("loop");
    for terminals in ["p n", "n p"] {
        let rows = bench.cli(
            &format!("{LOOP}Vprobe {terminals} 0\n.stb Vprobe {GRID}"),
            "stb",
            &[],
        );
        assert_eq!(rows.len(), 25);
        for row in rows {
            let w = TAU * row[0];
            let (forward, reverse) = if terminals == "p n" {
                (5e-3, 0.8e-3)
            } else {
                (0.8e-3, 5e-3)
            };
            let expected = real(forward - reverse) / Z::new(1.5e-3 + 2. * reverse, 10e-9 * w);
            compare(phasor(&row), expected);
        }
    }
}

#[test]
fn stb_ideal_integrator_tracks_phase_from_a_pole_at_dc() {
    let bench = Bench::new("stb-integrator");
    let rows = bench.cli(
        "gm-C integrator
G1 out 0 in 0 1m
C1 out 0 100p
Vprobe out in 0
.stb Vprobe lin 2 1meg 2meg",
        "stb",
        &[],
    );
    assert_eq!(rows.len(), 2);
    for row in &rows {
        assert!((row[4] + 90.).abs() < 1e-9, "{row:?}");
    }
    assert!((rows[1][5] - 1e7 / TAU).abs() < 1e-6);
    assert!((rows[1][6] - 90.).abs() < 1e-9);
}

#[test]
fn directed_gain_resolves_high_gain_and_reciprocal_bridge() {
    let bench = Bench::new("stb-extremes");
    let high =
        "high gain\nRp p 0 1t\nRn n 0 1t\nGforward p 0 n 0 1\nVprobe p n 0\n.stb Vprobe lin 1 1 1";
    compare(phasor(&bench.cli(high, "stb", &[])[0]), real(5e11));
    let passive =
        "passive bridge\nRp p 0 1k\nRn n 0 2k\nCf p n 1u\nVprobe p n 0\n.stb Vprobe dec 1 1 1g";
    for row in bench.cli(passive, "stb", &[]) {
        assert!(phasor(&row).abs() < 1e-8);
        assert!(row[5..].iter().all(|v| v.is_nan()));
    }
    // An isolated active element disables the passive RLC shortcut. The
    // reciprocal bridge still has zero directed gain up to cancellation noise.
    let mixed = passive.replace("Rp p", "Vdrive in 0 1\nGload in 0 in 0 1m\nRp p");
    let rows = bench.cli(&mixed, "stb", &[]);
    assert_eq!(rows.len(), 10);
    assert!(rows.iter().all(|row| phasor(row).abs() < 1e-8));
    assert!(rows.windows(2).all(|w| (w[1][4] - w[0][4]).abs() <= 180.));
}

const THREE_POLES: &str = "three identical buffered poles
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a b 1k
C1 b 0 1u
E2 c 0 b 0 1
R2 c d 1k
C2 d 0 1u
E3 e 0 d 0 1
R3 e f 1k
C3 f 0 1u
Gforward p 0 f 0 8m
Vprobe p n 0
.stb Vprobe dec 100 1 100k";

#[test]
fn stb_and_mc_interpolate_crossings_from_dc() {
    let bench = Bench::new("dc-crossings");
    let deck = THREE_POLES.replace("dec 100 1 100k", "lin 2 0 1000");
    let rows = bench.cli(&deck, "stb", &[]);
    assert_eq!(rows.len(), 2);
    let end = &rows[1];
    // Both refined crossings of 4/(1+jw/1000)^3 belong to the second row.
    let unity = (4_f64.powf(2. / 3.) - 1.).sqrt() * 1e3 / TAU;
    let phase = 3_f64.sqrt() * 1e3 / TAU;
    assert!((end[5] - unity).abs() < 0.005);
    assert!((end[7] - phase).abs() < 0.005);

    let json =
        |threads| success(bench.output(&deck, "stb", &["--format", "json", "--threads", threads]));
    let serial = json("1");
    assert_eq!(serial, json("20"));
    assert!(!serial.contains("NaN"));
    let grid = [
        "--start", "0", "--stop", "1000", "--points", "2", "--scale", "lin", "--format", "json",
    ];
    assert_eq!(serial, success(bench.output(THREE_POLES, "stb", &grid)));
    for (probe, expected) in [("unity_gain_hz", end[5]), ("phase_crossing_hz", end[7])] {
        let mc = success(bench.output(
            &deck,
            "mc",
            &["--analysis", "stb", "--probe", probe, "--runs", "2"],
        ));
        assert_eq!(
            mc,
            format!("run,status,{probe}\n0,ok,{expected}\n1,ok,{expected}\n")
        );
    }
}

#[test]
fn three_pole_loop_reports_both_interpolated_margins() {
    let bench = Bench::new("margins");
    let rows = bench.cli(THREE_POLES, "stb", &["--threads", "20"]);
    let serial = bench.cli(THREE_POLES, "stb", &["--threads", "1"]);
    assert!(rows
        .iter()
        .flatten()
        .map(|x| x.to_bits())
        .eq(serial.iter().flatten().map(|x| x.to_bits())));
    let unity: Vec<_> = rows.iter().filter(|r| r[5].is_finite()).collect();
    let phase: Vec<_> = rows.iter().filter(|r| r[7].is_finite()).collect();
    let w = (4_f64.powf(2. / 3.) - 1.).sqrt();
    assert_eq!((unity.len(), phase.len()), (1, 1));
    assert!((unity[0][5] - w * 1e3 / TAU).abs() < 0.03);
    assert!((unity[0][6] - (180. - 3. * w.atan().to_degrees())).abs() < 0.02);
    assert!((phase[0][7] - 3_f64.sqrt() * 1e3 / TAU).abs() < 0.03);
    assert!((phase[0][8] - 20. * 2_f64.log10()).abs() < 0.01);
}

#[test]
fn diode_shot_noise_and_temperature_scaled_operating_point() {
    let bench = Bench::new("diode");
    let noise = bench.cli(
        "diode noise\nIbias 0 out 1m\nD1 out 0 dm\n.model dm D\n.noise V(out) Ibias lin 1 1k 1k",
        "noise",
        &[],
    );
    compare(real(noise[0][2]), real(2. * 1.602176634e-19 * 1e-3));
    let op = bench.cli("hot diode\n.temp 85\nVbias a 0 .55\nD1 a 0 dm\n.model dm D(is=1e-14 n=1.2 eg=1.08 xti=2.5 tnom=32)", "dc", &["--probe","i(Vbias)"]);
    // ngspice-47 at 85 C with model TNOM=32 C.
    assert!((op[0][0] / -6.223990529450967e-6 - 1.).abs() < 1e-5);
}

#[test]
#[ignore = "Tier 2: requires third_party/osdi with ngspice-47 and the PSP103 model"]
fn ngspice47_ac_internal_flicker_noise_and_two_port_return_ratio() {
    let bench = Bench::new("oracle");
    let mut worst: f64 = 0.;
    let ac = bench.cli(RC, "ac", &["--probe", "v(out)"]);
    let oracle = bench.oracle(RC, "", "ac dec 7 1 1meg", "v(out)");
    assert_eq!(ac.len(), oracle.len());
    for (a, b) in ac.iter().zip(oracle) {
        compare(real(a[0]), real(b[0]));
        worst = worst.max(compare(phasor(a), phasor(&b)));
    }
    let lib = zams_api::clean_canonicalize(&osdi_dir::osdi_dir().join("osdi/psp103.osdi")).unwrap();
    let setup = format!("pre_osdi {}", lib.display());
    let psp = "PSP103 short-circuit drain noise
Vg g 0 dc 1 ac 1
Vdd vdd 0 dc 1
Vsense vdd d 0
Hout out 0 Vsense 1
Nmn d g 0 0 nch w=1u l=0.13u
.model nch PSP103VA swign=1";
    let analysis = "noise v(out) Vg dec 1 1 1e10";
    let rows = bench.cli(
        &format!("{psp}\n.control\n{setup}\n{analysis}\n.endc"),
        "noise",
        &[],
    );
    let oracle = bench.oracle(
        psp,
        &setup,
        &format!("{analysis}\nsetplot noise1"),
        "onoise_spectrum inoise_spectrum",
    );
    assert_eq!(rows.len(), 11);
    assert_eq!(oracle.len(), rows.len());
    for (a, b) in rows.iter().zip(oracle) {
        compare(real(a[0]), real(b[0]));
        for k in [1, 2] {
            worst = worst.max(compare(real(a[k]), real(b[k] * b[k])));
        }
    }

    // Independently measure both admittance columns by driving one port
    // at a time with the other clamped. The CLI uses a closed series probe.
    let column = |p, n| {
        bench.oracle(
            &format!("{LOOP}Vp p 0 ac {p}\nVn n 0 ac {n}"),
            "",
            &format!("ac {GRID}"),
            "i(vp) i(vn)",
        )
    };
    let first = column(1, 0);
    let second = column(0, 1);
    let rows = bench.cli(
        &format!("{LOOP}Vprobe p n 0\n.stb Vprobe {GRID}"),
        "stb",
        &[],
    );
    assert_eq!(first.len(), rows.len());
    assert_eq!(second.len(), rows.len());
    for ((a, b), row) in first.iter().zip(second).zip(rows) {
        compare(real(row[0]), real(a[0]));
        let reverse = Z::new(a[3], a[4]);
        let ratio = (phasor(&b) - reverse) / (phasor(a) + Z::new(b[3], b[4]) + reverse * 2.);
        worst = worst.max(compare(phasor(&row), ratio));
    }
    println!("maximum relative error against ngspice-47: {worst:e}");
}

#[test]
fn ranked_noise_reports_source_and_transferred_psd() {
    let bench = Bench::new("top-k");
    fs::write(bench.0.join("test.sp"), RC).unwrap();
    let csv = success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&bench.0)
            .args([
                "noise",
                "--netlist",
                "test.sp",
                "--top-k",
                "1",
                "--start",
                "100",
            ])
            .output()
            .unwrap(),
    );
    let fields: Vec<_> = csv.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(&fields[3..5], &["1", "\"rload\""]);
    assert_eq!(fields[1], fields[5]);
}

const TABLE: &str = "TABLE macromodel
.options reltol=1e-11 vntol=1e-13 abstol=1e-15
Vref ref 0 0.5
X1 in ref e g cell
Re e 0 1k
Rg g 0 1k
.subckt cell a b e g
Eout e b TABLE {2 * v(a,b)} = (0,1) (1,3) (3,2)
Gout g 0 TABLE {2 * v(a,b)} = (0,1m) (1,3m)
+ (3,2m) m=2
.ends
";

#[test]
fn table_sources_stamp_scoped_values_and_ac_gains() {
    let bench = Bench::new("table");
    for (mode, y, gain) in [("", 2.9375, 1.5), (" interp=pchip", 3., 0.)] {
        let deck = TABLE
            .replace("(3,2)", &format!("(3,2){mode}"))
            .replace("(3,2m)", &format!("(3,2m){mode}"));
        let deck = format!("{deck}Vdrive in 0 DC 1 AC 1\n.ac lin 1 1k 1k");
        for (probe, value, slope) in [("v(e)", y + 0.5, gain), ("v(g)", -2. * y, -2. * gain)] {
            let dc = bench.cli(&deck, "dc", &["--probe", probe]);
            assert!((dc[0][0] - value).abs() < 1e-12);
            let ac = bench.cli(&deck, "ac", &["--probe", probe]);
            assert!((ac[0][1] - slope).abs() < 1e-12 && ac[0][2].abs() < 1e-12);
        }
    }
}

#[test]
fn ngspice47_table_dc_ac_and_transient() {
    let bench = Bench::new("table-oracle");
    let live = ngspice().is_file();
    let oracle = |case: &str, deck: &str, analysis: &str, vectors: &str| -> Vec<Vec<f64>> {
        if live {
            return bench.oracle(deck, "", analysis, vectors);
        }
        // Captured from the same ngspice-47 decks at the comparison points.
        include_str!("../data/table-ngspice47.txt")
            .lines()
            .filter_map(|line| {
                let (key, row) = line.split_once(' ')?;
                (key == case).then(|| row.split_whitespace().map(|v| v.parse().unwrap()).collect())
            })
            .collect()
    };
    let command = "dc Vdrive 0 2.5 .025";
    let deck = format!("{TABLE}Vdrive in 0 DC 1 AC 1\n.{command}");
    let reference = oracle("dc", &deck, command, "v(e) v(g)");
    assert_eq!(reference.len(), 101);
    for (col, probe) in [(1, "v(e)"), (2, "v(g)")] {
        let rows = bench.cli(&deck, "dc", &["--probe", probe]);
        assert_eq!(rows.len(), reference.len());
        for (actual, ng) in rows.iter().zip(&reference) {
            assert!(
                (actual[0] - ng[0]).abs() < 1e-12 && (actual[1] - ng[col]).abs() < 1e-11,
                "{probe}: {actual:?} vs {ng:?}"
            );
        }
    }
    for bias in [0., 0.5, 0.975, 1., 1.025, 1.5, 2., 2.5] {
        let deck = format!("{TABLE}Vdrive in 0 DC {bias} AC 1\nCg g 0 100n\n.ac lin 1 1k 1k");
        let reference = oracle(&format!("ac-{bias}"), &deck, "ac lin 1 1k 1k", "v(e) v(g)");
        for (col, probe) in [(1, "v(e)"), (3, "v(g)")] {
            let row = &bench.cli(&deck, "ac", &["--probe", probe])[0];
            for j in 0..2 {
                assert!(
                    (row[1 + j] - reference[0][col + j]).abs() < 1e-11,
                    "bias {bias} {probe}: {row:?} vs {reference:?}"
                );
            }
        }
    }

    // The four-node E spelling uses a different corner width. A single
    // pair is constant, and repeated interior x values make a jump.
    let deck = "TABLE variants
Vdrive a 0 DC 1 AC 1
Efour e 0 a 0 TABLE = (0,1,1,3,3,2)
Gone g 0 TABLE {v(a)} (4,2m)
Ejump j 0 TABLE {v(a)} = {(0,1) (1,3) (1,5) (2,9)}
Rg g 0 1k
.ac lin 1 1k 1k";
    for (cmd, analysis) in [("dc", "op"), ("ac", "ac lin 1 1k 1k")] {
        let ng = oracle(&format!("variants-{cmd}"), deck, analysis, "v(e) v(g) v(j)");
        for (i, probe) in ["v(e)", "v(g)", "v(j)"].into_iter().enumerate() {
            let rows = bench.cli(deck, cmd, &["--probe", probe]);
            let (actual, expected) = if cmd == "dc" {
                (rows[0][0], ng[0][i + 1])
            } else {
                (rows[0][1], ng[0][2 * i + 1])
            };
            assert!(
                (actual - expected).abs() < 1e-11,
                "{analysis} {probe}: {actual} vs {expected}"
            );
        }
    }

    // Force both transient grids to visit the comparison times. The ramps
    // traverse the two endpoint smoothing bands and the interior extremum.
    let mut wave = String::new();
    for j in 0..=100 {
        let bias = f64::from(j.min(100 - j)) / 20.;
        wave.push_str(&format!(" {j}n {bias}"));
    }
    let deck = format!("{TABLE}Vdrive in 0 PWL({wave})\n.tran 1n 100n");
    let reference = oracle("tran", &deck, "tran 1n 100n", "v(e) v(g)");
    let rows = bench.cli(&deck, "sim", &["--probe", "v(e),v(g)"]);
    assert_eq!(rows.len(), 100);
    for row in rows {
        let ng = reference
            .iter()
            .min_by(|a, b| (a[0] - row[0]).abs().total_cmp(&(b[0] - row[0]).abs()))
            .unwrap();
        assert!((row[0] - ng[0]).abs() < 1e-19);
        for j in 1..3 {
            assert!((row[j] - ng[j]).abs() < 1e-10, "{row:?} vs {ng:?}");
        }
    }
}

#[test]
fn laplace_orders_zero_through_eight_match_analytic_ac() {
    let bench = Bench::new("laplace-ac");
    // (1 + s/w)^n with w far from unity. The two senses have a
    // differential AC excitation of 1.5 and independent DC common mode.
    let w: f64 = 1e9;
    let mut worst = 0f64;
    for n in 0..=8 {
        let mut binomial = 1.;
        let mut den = Vec::new();
        for k in 0..=n {
            den.push(format!("{:e}", binomial / w.powi(k)));
            binomial *= f64::from(n - k) / f64::from(k + 1);
        }
        for m in 0..=n {
            let mut num = vec!["0".to_owned(); m as usize + 1];
            num[0] = "-2".into();
            if m > 0 {
                num[m as usize] = format!("{:e}", 0.5 / w.powi(m));
            }
            let law = format!("LAPLACE p m ({})/({})", num.join(","), den.join(" "));
            let deck = format!("complex transfer\nVp p 0 1 AC 1\nVm m 0 .5 AC .5 180\nE1 out m {law}\nG1 0 load {law}\nR1 load 0 2\n.ac dec 4 1meg 10g");
            for probe in ["v(out)", "v(load)"] {
                let rows = bench.cli(&deck, "ac", &["--probe", probe]);
                assert_eq!(rows.len(), 17);
                for row in rows {
                    let z = Z::new(0., TAU * row[0] / w);
                    let power = |v, k| (0..k).fold(real(1.), |acc, _| acc * v);
                    let numerator = if m == 0 {
                        real(-2.)
                    } else {
                        real(-2.) + power(z, m) * 0.5
                    };
                    let differential = numerator / power(real(1.) + z, n) * 1.5;
                    let expected = if probe == "v(out)" {
                        differential - real(0.5)
                    } else {
                        differential * 2.
                    };
                    let error = (phasor(&row) - expected).abs();
                    worst = worst.max(error);
                    assert!(error < 1e-9, "n={n} {probe} f={} error={error:e}", row[0]);
                }
            }
        }
    }
    eprintln!("maximum analytic AC error {worst:e}");
}

#[test]
fn laplace_ngspice47_s_xfer() {
    if !ngspice().is_file() {
        return;
    }
    let bench = Bench::new("laplace-xspice");
    let src = "Direct feedthrough and complex poles\nV1 in 0 DC 1 AC 1";
    let cmd = "ac dec 6 1k 1meg";
    let actual = bench.cli(
        &format!("{src}\nEf y 0 LAPLACE in 0 2,3u,-1p / 4,2u,1p\n.{cmd}"),
        "ac",
        &["--probe", "v(y)"],
    );
    fs::write(
        bench.0.join("filter.va"),
        "module m(inout electrical in,y);
        analog V(y) <+ laplace_nd(V(in), {2,3u,-1p}, {4,2u,1p}); endmodule",
    )
    .unwrap();
    let typed = |input: &str, card: &str, analysis| {
        bench.cli(
            &format!("{input}\nIport y 0 0\n.{card}"),
            analysis,
            &["--probe", "v(y)", "--typed-vams", "filter.va"],
        )
    };
    // XSPICE lists coefficients in descending powers of s.
    let xspice = "A1 in y filt
.model filt s_xfer(num_coeff=[-1 3 2] den_coeff=[1 2 4] int_ic=[0 0] denormalized_freq=1e6)";
    let reference = bench.oracle(&format!("{src}\n{xspice}"), "", cmd, "v(y)");
    assert_eq!(reference.len(), 19);
    for rows in [actual, typed(src, cmd, "ac")] {
        assert_eq!(rows.len(), reference.len());
        for (row, ng) in rows.iter().zip(&reference) {
            assert!((row[0] / ng[0] - 1.).abs() < 1e-12);
            assert!((phasor(row) - phasor(ng)).abs() < 1e-9, "{row:?} {ng:?}");
        }
    }
    let drive = "Slew-limited pulse\nVin in 0 PWL(0 0 .5u 1 1.5u 1 2u 0)";
    let reference = bench.oracle(
        &format!("{drive}\n{xspice}"),
        "",
        "tran 20n 2u 0 2p\nlinearize v(y)",
        "v(y)",
    );
    let rows = bench.cli(
        &format!("{drive}\nEf y 0 LAPLACE in 0 2,3u,-1p / 4,2u,1p\n.tran 20n 2u 0 1n"),
        "sim",
        &["--probe", "v(y)"],
    );
    assert_eq!(reference.len(), 101);
    for actual in [rows, typed(drive, "tran 20n 2u 0 1n", "sim")] {
        assert_eq!(reference.len(), actual.len() + 1);
        for (row, ng) in actual.iter().zip(&reference[1..]) {
            assert!(
                (row[0] - ng[0]).abs() < 1e-17 && (row[1] - ng[1]).abs() < 1e-5,
                "{row:?} {ng:?}"
            );
        }
    }
    // The exported reference must also start at the nonzero DC bias.
    let biased = format!(
        "{drive}
Vref ref 0 .2
.subckt stage p c r params: tau=1u
E1 p 0 LAPLACE c r 1 / 1,{{tau}}
.ends
Xf y in ref stage
G1 0 out LAPLACE y 0 1,1u / 2,1u
R1 out 0 1
.tran 20n 2u 0 1n"
    );
    let checked = bench.cli(
        &biased,
        "sim",
        &[
            "--probe",
            "v(y),v(out)",
            "--verify-ngspice",
            "--atol",
            "1e-5",
            "--rtol",
            "1e-5",
        ],
    );
    assert_eq!(checked.len(), 100);
}

#[test]
fn laplace_sg13g2_noiseless_output_transfer() {
    let bundle = osdi_dir::osdi_dir();
    let model = bundle.join("pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib");
    let library = bundle.join("osdi/psp103.osdi");
    if !model.is_file() || !library.is_file() {
        return;
    }
    let bench = Bench::new("laplace-sg13");
    let amp = format!(
        "SG13G2 common source
.lib {} mos_tt
Vdd dd 0 1.2
Vin gate 0 .7 AC 1
Rd dd drain 1k
Xmos drain gate 0 0 sg13_lv_nmos w=10u l=130n ng=2",
        model.display()
    );
    let run = |filter, probe, threads| {
        bench.cli(
            &format!("{amp}\n{filter}\n.noise V({probe}) Vin dec 2 100 1G"),
            "noise",
            &["--osdi", library.to_str().unwrap(), "--threads", threads],
        )
    };
    let bare = run("", "drain", "1");
    let filter = "Ef y 0 LAPLACE drain 0 1 / 1,1n";
    let filtered = run(filter, "y", "1");
    assert_eq!(filtered, run(filter, "y", "20"));
    assert_eq!(bare.len(), 15);
    assert_eq!(bare.len(), filtered.len());
    for (a, b) in bare.iter().zip(filtered) {
        let expected = a[1] / (1. + (TAU * a[0] * 1e-9).powi(2));
        assert!(
            expected > 0. && (b[1] / expected - 1.).abs() < 1e-9,
            "{a:?} {b:?}"
        );
    }
}

#[test]
fn laplace_ideal_drive_adds_exactly_zero_noise() {
    let bench = Bench::new("laplace-ideal");
    let noiseless = bench.cli(
        "Ideal input\nVin in 0 1 AC 1\nEf y 0 LAPLACE in 0 1 / 1,1n\n.noise V(y) Vin lin 3 1k 1G",
        "noise",
        &[],
    );
    assert!(noiseless.iter().all(|row| row[1] == 0.));
}

#[path = "../k1_lti/trannoise.rs"]
mod trannoise;

#[test]
fn late_stb_sweep_and_mc_keep_the_low_frequency_phase_branch() {
    let bench = Bench::new("late-stb");
    let deck = THREE_POLES
        .replace("8m", "2")
        .replace("100 1 100k", "100 1k 10k");
    let rows = bench.cli(&deck, "stb", &[]);
    assert_eq!(rows.len(), 101);
    assert_eq!(rows[0][0], 1e3);
    assert!(rows
        .iter()
        .all(|r| r[4] < -180. && r[7].is_nan() && r[8].is_nan()));
    let pm = rows.iter().find(|r| r[6].is_finite()).unwrap()[6];
    let expected = 180. - 3. * 99_f64.sqrt().atan().to_degrees();
    assert!((pm - expected).abs() < 0.01, "{pm}");
    let mc = success(bench.output(&deck, "mc", &["--analysis", "stb", "--runs", "2"]));
    for row in mc.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(fields[1], "ok");
        assert_eq!(fields[2].parse::<f64>().unwrap(), pm);
    }
}

fn resonant_loop(r: &str, l: &str, c: &str) -> String {
    format!(
        "resonant loop
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a a1 {r}
L1 a1 b {l}
C1 b 0 {c}
E2 c 0 b 0 1
R2 c c1 {r}
L2 c1 d {l}
C2 d 0 {c}
Gforward p 0 d 0 8m
Vprobe p n 0"
    )
}

#[test]
fn late_stb_sweep_tracks_a_full_turn_through_high_q_resonance() {
    let bench = Bench::new("resonant-stb");
    // Two buffered series RLC sections, each with sqrt(L/C)/R = 10.
    let deck = resonant_loop("10", "1m", "100n");
    check_resonant_phase(&bench, &deck, 1e-10, &[18000, 90000, 100000]);
}

#[test]
fn stb_refines_q100_turn_inside_the_requested_grid() {
    let bench = Bench::new("q100-in-band");
    let deck = resonant_loop("1", "10m", "1u");
    let rows = bench.cli(
        &format!("{deck}\n.stb Vprobe dec 10 1400 14000"),
        "stb",
        &[],
    );
    assert_eq!(rows.len(), 11);
    for (i, row) in rows.iter().enumerate() {
        let hz = 1400. * 10_f64.powf(i as f64 / 10.);
        assert!((row[0] - hz).abs() < 1e-9);
        let w = TAU * hz;
        let phase = -2. * (w * 1e-6).atan2(1. - w * w * 1e-8).to_degrees();
        assert!((row[4] - phase).abs() < 1e-7, "{row:?} vs {phase}");
        assert_eq!(row[7].is_finite(), i == 1);
    }
    // Each LC stage contributes -90 degrees at the common resonance.
    assert!((rows[1][7] - 1e4 / TAU).abs() < 1e-4);
    assert!((rows[1][8] + 20. * 40000_f64.log10()).abs() < 0.01);
}

#[test]
fn mc_stb_refines_q100_turn_between_batches() {
    let bench = Bench::new("q100-batches");
    // The resonance is between samples 32 and 33 (1555 and 1605 Hz).
    let deck = format!(
        "{}\n.stb Vprobe lin 33 5 1605",
        resonant_loop("1", "10m", "1u")
    );
    let mc = success(bench.output(
        &deck,
        "mc",
        &["--analysis", "stb", "--probe", "phase_deg", "--runs", "2"],
    ));
    let w = TAU * 1605.;
    let expected = -2. * (w * 1e-6).atan2(1. - w * w * 1e-8).to_degrees();
    assert_eq!(mc.lines().count(), 3);
    for row in mc.lines().skip(1) {
        let phase: f64 = row.split(',').nth(2).unwrap().parse().unwrap();
        assert!((phase - expected).abs() < 1e-7, "{row} vs {expected}");
    }
}

#[test]
fn stb_warmup_resolves_hidden_and_undersampled_q100_turns() {
    let bench = Bench::new("q100-stb");
    let deck = resonant_loop("1", "10m", "1u");
    // At 1700 Hz the bracketing gains look alike. At 5000 Hz even eight
    // subdivisions leave a phase step greater than 180 degrees.
    check_resonant_phase(&bench, &deck, 1e-8, &[1700, 1750, 5000, 90000]);
}

fn check_resonant_phase(bench: &Bench, deck: &str, lc: f64, starts: &[i32]) {
    for &start in starts {
        let rows = bench.cli(
            &format!("{deck}\n.stb Vprobe dec 10 {start} {}", start * 10),
            "stb",
            &[],
        );
        assert_eq!(rows.len(), 11);
        assert_eq!(rows[0][0], f64::from(start));
        for row in rows {
            let w = TAU * row[0];
            let expected = -2. * (w * 1e-6).atan2(1. - w * w * lc).to_degrees();
            assert!((row[4] - expected).abs() < 1e-7, "{row:?} vs {expected}");
            assert!(row[7].is_nan() && row[8].is_nan());
        }
    }
}

#[test]
fn stb_warmup_reports_unresolved_turn_at_refinement_limit() {
    let bench = Bench::new("unresolved-stb");
    let deck = resonant_loop("1u", "10m", "1u");
    let result = bench.output(
        &format!("{deck}\n.stb Vprobe dec 10 1700 17000"),
        "stb",
        &[],
    );
    let error = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success() && result.stdout.is_empty());
    assert!(error.contains("unresolved STB phase"), "{error}");
}

// Subtract twice the series resistor drop from the input. Magnitude
// stays constant even as the phase turns through -360 degrees.
fn all_pass_loop(r: &str) -> String {
    format!(
        "all-pass loop
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
R1 a a1 {r}
L1 a1 b 10m
C1 b 0 1u
E2 d a a a1 -2
Gforward p 0 d 0 8m
Vprobe p n 0"
    )
}

#[test]
fn q1000_all_pass_turn_between_coarse_stb_samples() {
    let bench = Bench::new("q1000-all-pass");
    let deck = all_pass_loop("0.1");
    // Even the largest wrapped step on the initial probe grid is under 4 degrees.
    let rows = bench.cli(&format!("{deck}\n.stb Vprobe lin 2 1000 4000"), "stb", &[]);
    assert_eq!(rows.len(), 2);
    for (row, hz) in rows.iter().zip([1000., 4000.]) {
        assert_eq!(row[0], hz);
        let w = TAU * hz;
        let expected = -2. * (w * 1e-7).atan2(1. - w * w * 1e-8).to_degrees();
        assert!((row[4] - expected).abs() < 1e-7, "{row:?} vs {expected}");
    }
    assert!(rows[0][7].is_nan() && rows[1][7].is_finite());
}

#[test]
fn high_q_second_order_all_pass_stages_preserve_all_three_turns() {
    check_second_order_cascade(4450., 4450.);
}

#[test]
fn unequal_high_q_all_pass_stages_preserve_all_three_turns() {
    check_second_order_cascade(3580., 6040.);
}

fn check_second_order_cascade(q1: f64, q2: f64) {
    let bench = Bench::new(&format!("second-order-cascade-{q1}-{q2}"));
    let mut cascade = String::new();
    let mut input = "d".to_owned();
    for (i, (hz, q)) in [(1500., q1), (1760., q2)].into_iter().enumerate() {
        let w = TAU * hz;
        let a = 1. / (q * w);
        let b = 1. / (w * w);
        cascade.push_str(&format!(
            "Eap{i} ap{i} 0 LAPLACE {input} 0 1,-{a},{b} / 1,{a},{b}\n"
        ));
        input = format!("ap{i}");
    }
    cascade.push_str(&format!("Gforward p 0 {input} 0 8m"));
    let deck = all_pass_loop("0.01").replace("Gforward p 0 d 0 8m", &cascade);
    let rows = bench.cli(&format!("{deck}\n.stb Vprobe lin 2 1000 4000"), "stb", &[]);
    assert_eq!(rows.len(), 2);
    for (row, hz) in rows.iter().zip([1000., 4000.]) {
        let phase = |center: f64, q: f64| {
            let ratio: f64 = hz / center;
            -2. * (ratio / q).atan2(1. - ratio * ratio).to_degrees()
        };
        let expected = phase(1e4 / TAU, 1e4) + phase(1500., q1) + phase(1760., q2);
        assert_eq!(row[0], hz);
        assert!((row[4] - expected).abs() < 1e-7, "{row:?} vs {expected}");
    }
}

#[test]
fn q1000_turn_survives_a_sloping_all_pass_background() {
    check_all_pass_cascade(1000., 3, 100);
}

#[test]
fn high_q_turn_survives_a_sloping_all_pass_background() {
    for q in [2000., 3000.] {
        check_all_pass_cascade(q, 3, 100);
    }
}

#[test]
fn q10000_turn_survives_varied_all_pass_cascades() {
    for stages in [1, 3, 4] {
        for us in [20, 100, 500] {
            check_all_pass_cascade(10000., stages, us);
        }
    }
}

fn check_all_pass_cascade(q: f64, stages: usize, us: usize) {
    let bench = Bench::new(&format!("q{q}-cascade-{stages}-{us}"));
    let resistance = 100. / q;
    let mut cascade = String::new();
    let mut input = "d".to_owned();
    for i in 0..stages {
        cascade.push_str(&format!(
            "Eap{i} ap{i} 0 LAPLACE {input} 0 1,-{us}u / 1,{us}u\n"
        ));
        input = format!("ap{i}");
    }
    cascade.push_str(&format!("Gforward p 0 {input} 0 8m"));
    let deck = all_pass_loop(&resistance.to_string()).replace("Gforward p 0 d 0 8m", &cascade);
    let rows = bench.cli(&format!("{deck}\n.stb Vprobe lin 2 1000 4000"), "stb", &[]);
    assert_eq!(rows.len(), 2);
    for (row, hz) in rows.iter().zip([1000., 4000.]) {
        assert_eq!(row[0], hz);
        let w = TAU * hz;
        let resonator = -2. * (w * resistance * 1e-6).atan2(1. - w * w * 1e-8);
        let expected =
            (resonator - 2. * stages as f64 * (w * us as f64 * 1e-6).atan()).to_degrees();
        assert!(
            (row[4] - expected).abs() < 1e-7,
            "{stages} stages, {us} us: {row:?} vs {expected}"
        );
    }
}

#[test]
fn q100_all_pass_turn_survives_sparse_stb_sampling() {
    let bench = Bench::new("q100-all-pass");
    let deck = all_pass_loop("1");
    for (sweep, count) in [
        ("lin 2 1000 4000", 2),
        ("lin 2 1750 2000", 2),
        ("lin 2 0 10000", 2),
        ("dec 16 1 100k", 81),
    ] {
        let src = format!("{deck}\n.stb Vprobe {sweep}");
        let rows = bench.cli(&src, "stb", &["--threads", "1"]);
        let parallel = bench.cli(&src, "stb", &["--threads", "20"]);
        assert!(rows
            .iter()
            .flatten()
            .map(|x| x.to_bits())
            .eq(parallel.iter().flatten().map(|x| x.to_bits())));
        assert_eq!(rows.len(), count);
        for row in &rows {
            let w = TAU * row[0];
            let expected = -2. * (w * 1e-6).atan2(1. - w * w * 1e-8).to_degrees();
            assert!((row[4] - expected).abs() < 1e-7, "{row:?} vs {expected}");
        }
        let mc = success(bench.output(
            &src,
            "mc",
            &["--analysis", "stb", "--probe", "phase_deg", "--runs", "2"],
        ));
        for row in mc.lines().skip(1) {
            assert_eq!(
                row.split(',').nth(2).unwrap().parse::<f64>().unwrap(),
                rows.last().unwrap()[4]
            );
        }
    }
}

#[test]
fn late_stbmatch_keeps_negative_phase_margin_without_out_of_band_gain_margin() {
    let bench = Bench::new("late-stbmatch");
    let expected = 180. - 3. * (8.85_f64.powf(2. / 3.) - 1.).sqrt().atan().to_degrees();
    for gain in [
        "{agauss(17.7m,.01m,1)}",
        "17.7m\n.param unused=agauss(1,.01,1)",
    ] {
        let deck = THREE_POLES
            .replace("8m", gain)
            .replace("100 1 100k", "100 280 1k");
        let csv = success(bench.output(&deck, "stbmatch", &[]));
        let nominal = |metric: &str| {
            csv.lines()
                .find(|row| row.contains(metric))
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
        };
        let pm: f64 = nominal("phase_margin_deg").parse().unwrap();
        assert!((pm - expected).abs() < 0.01, "{csv}");
        assert_eq!(nominal("gain_margin_db"), "");
    }
}

#[test]
fn issue_1453_scalar_lines_preserve_extreme_impedance_ratios() {
    let bench = Bench::new("rlgc-scale");
    // Vout = 1 / (A + B/Rl + Rs*C + Rs*D) from the distributed ABCD matrix.
    for (line, source, load, expected) in [
        ("W1 a 0 b 0 RLGCMODEL=wm N=1 L=0.0005\n.model wm W MODELTYPE=RLGC N=1 LO=1e-6 CO=3.14e-8 RO=1.27e12 GO=3.14e-6",
            "1e8", "1e9", [0.3808460552, 0.3806886371, -0.0088709866]),
        ("O1 a 0 b 0 om\n.model om LTRA R=1.27e10 L=1e-6 G=3.14e-5 C=3.14e-7 LEN=0.005",
            "1e7", "1e7", [0.0188728292, 0.0187795805, -0.0016697400]),
    ] {
        let deck = format!("cable\nV1 in 0 dc 1 ac 1\nR1 in a {source}\n{line}\nR2 b 0 {load}\n.options gmin=1e-20 abstol=1e-18\n.ac lin 1 1 1\n.noise v(b) V1 lin 1 1 1");
        let dc = bench.cli(&deck, "op", &[])[0][1];
        let ac = bench.cli(&deck, "ac", &["--probe", "v(b)"]);
        for (got, want) in [dc, ac[0][1], ac[0][2]].into_iter().zip(expected) {
            assert!((got - want).abs() < 1e-7, "{line}: {got} vs {want}");
        }
        if line.starts_with('O') {
            let input = bench.cli(&deck, "noise", &[])[0][2];
            assert!((input / 3.112e-10 - 1.).abs() < 0.001, "{input}");
        }
    }

    // Matched source on a 0.5 ohm lossless bus, 2.5 ns flight time.
    let bus = "bus
V1 in 0 dc 0 ac 1
R1 in a 0.5
W1 a 0 b 0 RLGCMODEL=wm N=1 L=0.5
.model wm W MODELTYPE=RLGC N=1 LO=2.5e-9 CO=1e-8
R2 b 0 0.75
.ac dec 5 1e6 1e10";
    let rows = bench.cli(bus, "ac", &["--probe", "v(b)"]);
    assert_eq!(rows.len(), 21);
    for row in rows {
        let (sin, cos) = (-TAU * row[0] * 2.5e-9).sin_cos();
        assert!(
            (row[1] - 0.6 * cos).hypot(row[2] - 0.6 * sin) < 1e-8,
            "{row:?}"
        );
    }
}
