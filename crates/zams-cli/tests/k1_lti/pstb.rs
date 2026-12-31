use super::*;

const TRACE: &str = "\"tian_sideband_0\"";
const MODE: &str = "\"floquet_multiplier\"";

fn periodic_report(bench: &Bench, deck: &str, flags: &[&str]) -> String {
    let args = [&["--periodic"][..], flags, &["--threads", "1"]].concat();
    let serial = bench.output(deck, "stb", &args);
    let diagnostic = String::from_utf8_lossy(&serial.stderr);
    assert!(serial.status.success(), "{diagnostic}");
    assert!(diagnostic.contains("phase margin alone cannot establish LPTV stability"));
    assert!(diagnostic.contains("Floquet |mu_max|="));
    assert!(diagnostic.contains("discrete on the shooting mesh"));
    let args = [&["--periodic"][..], flags, &["--threads", "20"]].concat();
    let parallel = bench.output(deck, "stb", &args);
    assert_eq!(serial.stderr, parallel.stderr);
    assert_eq!(
        serial.stdout,
        crate::result::serial_provenance(std::str::from_utf8(&parallel.stdout).unwrap()).as_bytes()
    );
    success(parallel)
}

fn records<'a>(csv: &'a str, record: &'a str) -> impl Iterator<Item = Vec<f64>> + 'a {
    csv.lines().filter_map(move |row| {
        let mut fields = row.split(',');
        (fields.next() == Some(record)).then(|| {
            let values: Vec<_> = fields
                .map(|x| {
                    if x.is_empty() {
                        f64::NAN
                    } else {
                        x.parse().unwrap()
                    }
                })
                .collect();
            assert_eq!(values.len(), 9);
            values
        })
    })
}

#[test]
fn lti_parity_including_both_margin_crossings() {
    // Unilateral stages make both the directed and Tian return ratios
    // 4/(1+s*1ms)^3. Check the whole CLI trace, including empty margins.
    let bench = Bench::new("pstb-lti");
    let deck = format!("{THREE_POLES}\n.tran 1u 50u");
    let expected = bench.cli(&deck, "stb", &[]);
    let csv = periodic_report(&bench, &deck, &["--period", "50u"]);
    let rows: Vec<_> = records(&csv, TRACE).collect();
    assert_eq!(rows.len(), expected.len());
    let mut worst: f64 = 0.;
    for (row, reference) in rows.iter().zip(&expected) {
        let error = (phasor(row) - phasor(reference)).abs();
        assert!(error <= 1e-9);
        worst = worst.max(error);
        // The directed solve subtracts nearly equal phasors in the far
        // stopband. Compare complex gain there, and raw phase down to -60 dB.
        if reference[3] >= 1e-3 {
            assert!((row[4] - reference[4]).abs() <= 1e-9);
        }
        assert_eq!(row[0], reference[0]);
        assert!((row[3] - reference[3]).abs() <= 1e-9);
        for (actual, expected) in row[5..].iter().zip(&reference[5..]) {
            assert!(
                (actual.is_nan() && expected.is_nan()) || (actual - expected).abs() <= 1e-9,
                "{row:?} vs {reference:?}"
            );
        }
    }
    assert_eq!(rows.iter().filter(|p| p[6].is_finite()).count(), 1);
    assert_eq!(rows.iter().filter(|p| p[8].is_finite()).count(), 1);
    let modes: Vec<_> = records(&csv, MODE).collect();
    assert_eq!(modes.len(), 12); // Eight node voltages and four source currents.
    assert!(modes.windows(2).all(|w| w[0][3] >= w[1][3]));
    assert!(modes[0][2].abs() > 0. && modes[0][3] < 1.);
    eprintln!("LTI worst complex gain error {worst:e}");
}

#[test]
fn periodic_stb_keeps_sine_after_explicit_dc_bias() {
    let bench = Bench::new("pstb-dc-sine");
    let deck = "modulated feedback
Vctrl ctrl 0 DC 0 SIN(0 1 1k)
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
Cp p 0 1u
Bfb p 0 I=-6m*v(ctrl)*v(ctrl)*v(n)
.tran 5u 1m";
    let flags = ["--probe", "Vprobe", "--start", "100", "--period", "1m"];
    let csv = periodic_report(&bench, deck, &flags);
    // Average conductance is 2 mS - 6 mS / 2, so the multiplier is exp(1).
    let radius = records(&csv, MODE).next().unwrap()[3];
    assert!((radius - 1_f64.exp()).abs() < 1e-4, "{radius}");
    assert_eq!(
        csv,
        periodic_report(&bench, &deck.replace("DC 0 ", ""), &flags)
    );
    // Ordinary STB must still linearize at the explicit bias.
    let dc = |src: &str| success(bench.output(src, "stb", &flags[..4]));
    let biased = deck.replace("DC 0", "DC 1");
    assert_eq!(dc(&biased), dc(&biased.replace(" SIN(0 1 1k)", "")));
}

#[test]
fn positive_margins_with_a_growing_closed_loop_mode() {
    // Direct feedforward gives T = 4/(1+s*1ms)^3 - 0.1, with a resolved
    // phase even in the stopband. The extra state grows independently of T.
    let bench = Bench::new("pstb-positive-pm");
    let deck =
        format!("{THREE_POLES}\nGfeed p 0 n 0 -0.2m\nCz z 0 1u\nGz 0 z z 0 1m\n.tran 1u 50u");
    let lti = bench.cli(&deck, "stb", &[]);
    let csv = periodic_report(&bench, &deck, &["--period", "50u"]);
    let rows: Vec<_> = records(&csv, TRACE).collect();
    assert_eq!(rows.len(), lti.len());
    for (row, expected) in rows.iter().zip(lti) {
        for (&a, b) in row.iter().zip(expected) {
            assert!(
                (a.is_nan() && b.is_nan()) || (a - b).abs() <= 1e-9,
                "{a} vs {b}"
            );
        }
    }
    assert!(rows.iter().any(|p| p[6] > 0.));
    assert!(rows.iter().any(|p| p[8] > 0.));
    let radius = records(&csv, MODE).next().unwrap()[3];
    assert!((radius - 0.05_f64.exp()).abs() < 1e-8);
}

#[test]
fn bilateral_tian_and_unobserved_growing_mode_without_crossings() {
    // The reciprocal bridge contributes to Tian's numerator. A decoupled
    // negative conductance gives a growing mode invisible to this probe.
    let bench = Bench::new("pstb-bilateral");
    let deck = format!("{LOOP}Vprobe p n 0\nCextra z 0 1u\nGextra 0 z z 0 1m\n.tran 1u 1m");
    let flags = ["--probe", "Vprobe", "--start", "1000", "--period", "0.1m"];
    let csv = periodic_report(&bench, &deck, &flags);
    let row = records(&csv, TRACE).next().unwrap();
    let w = TAU * row[0];
    let tian = Z::new(5.8e-3, -w * 4e-9) / Z::new(1.5e-3, w * 14e-9);
    assert!((phasor(&row) - tian).abs() <= 1e-9);
    let directed = bench.cli(&deck, "stb", &flags[..4]);
    let expected = real(4.2e-3) / Z::new(3.1e-3, w * 10e-9);
    assert!((phasor(&directed[0]) - expected).abs() <= 1e-9);
    assert!(row[5..].iter().all(|x| x.is_nan()));
    let modes: Vec<_> = records(&csv, MODE).collect();
    assert_eq!(modes.len(), 4);
    assert!((modes[0][3] - 0.1_f64.exp()).abs() < 1e-7);
    let json = periodic_report(&bench, &deck, &[flags.as_slice(), &["--json"]].concat());
    assert_eq!(
        json.matches("[\"floquet_multiplier\",null,").count(),
        modes.len()
    );
    assert!(json.contains("[\"tian_sideband_0\",1000,"));
}

#[test]
fn periodic_stb_rejects_mesh_damping_that_hides_a_growing_pair() {
    let bench = Bench::new("pstb-damping");
    // The unmodulated loop has gain 8.24 and three 1 ns poles. The
    // complex pair grows at 9.9e6/s, but a 1 ns mesh damps it to zero.
    let deck = "Modulated three-stage loop
Vck ck 0 SIN(0 1 1meg)
Vin in 0 0.1
Vprobe y fb 0
B1 0 a I='2.06m*(v(in)-v(fb))*(1+0.01*v(ck))'
R1 a 0 1k
C1 a 0 1p
G2 0 b a 0 2m
R2 b 0 1k
C2 b 0 1p
G3 0 y b 0 2m
R3 y 0 1k
C3 y 0 1p
.tran 1n 2u
.stb Vprobe LIN 2 1meg 450meg";
    let args = ["--periodic", "--period", "1u"];
    let out = bench.output(deck, "stb", &args);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("Floquet stability: UNKNOWN"));
    for (control, grows) in [
        (deck.replace("2.06m", "1.2m"), false),
        (deck.replace(".tran 1n", ".tran 0.5n"), true),
    ] {
        let csv = success(bench.output(&control, "stb", &args));
        let radius = records(&csv, MODE).next().unwrap()[3];
        assert_eq!(radius > 1., grows, "{radius}");
    }
}

#[test]
fn rejects_invalid_periodic_requests_without_partial_results() {
    let bench = Bench::new("pstb-errors");
    let deck = format!("{THREE_POLES}\n.tran 1u 50u");
    for (args, error) in [
        (&["--periodic"][..], "--period"),
        (&["--periodic", "--period", "0"], "period"),
        (
            &["--periodic", "--period", "50u", "--method", "be"],
            "requires --method trbdf2",
        ),
        (&["--period", "1u"], "--periodic"),
        (
            &["--periodic", "--period", "1u", "--diff-probes", "Vp,Vn"],
            "single series probe",
        ),
        (
            &["--periodic", "--period", "50u", "--probe", "no_probe"],
            "unknown",
        ),
        (
            &[
                "--periodic",
                "--period",
                "50u",
                "--stop",
                "1e8",
                "--start",
                "1",
                "--points",
                "2",
            ],
            "Nyquist",
        ),
    ] {
        let output = bench.output(&deck, "stb", args);
        assert!(
            !output.status.success() && output.stdout.is_empty(),
            "{args:?}"
        );
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(error),
            "{output:?}"
        );
    }
}

#[test]
fn periodic_stb_checks_the_effective_deck_method() {
    let bench = Bench::new("pstb-method");
    let deck = format!("{LOOP}Vprobe p n 0\n.options method=be\n.tran 1u 1m");
    let flags = [
        "--periodic",
        "--period",
        "50u",
        "--probe",
        "Vprobe",
        "--start",
        "1000",
    ];
    let out = bench.output(&deck, "stb", &flags);
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("requires --method trbdf2"));
    success(bench.output(
        &deck,
        "stb",
        &[&flags[..], &["--method", "trbdf2"]].concat(),
    ));
}

#[test]
fn periodic_stb_checks_the_mna_dimension_before_starting_the_orbit() {
    let bench = Bench::new("pstb-dimension");
    let flags = [
        "--periodic",
        "--period",
        "50u",
        "--probe",
        "Vprobe",
        "--start",
        "1000",
    ];
    // Two probe nodes, the probe branch current and 61 shunted nodes.
    let mut deck = format!("{LOOP}Vprobe p n 0\n.tran 1u 1m\n");
    for i in 0..61 {
        deck.push_str(&format!("R{i} extra{i} 0 1k\n"));
    }
    assert_eq!(
        records(&success(bench.output(&deck, "stb", &flags)), MODE).count(),
        64
    );
    deck.push_str("R61 extra61 0 1k\n");
    let out = bench.output(&deck, "stb", &flags);
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("complete=false"),
        "{out:?}"
    );
    assert_eq!(records(&success(out), MODE).count(), 8);
}

#[test]
fn stb_help_identifies_both_loop_gain_conventions() {
    let help = success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["stb", "--help"])
            .output()
            .unwrap(),
    );
    assert!(help.contains("directed gain (Y12-Y21)/(Y11+Y22+2Y21)"));
    assert!(help.contains("bidirectional Tian sideband-0"));
    assert!(help.contains("(Y12+Y21)/(Y11+Y22)"));
}

#[test]
#[ignore = "requires third_party/osdi with the SG13G2 PSP103 model and ngspice-47"]
fn sg13g2_switched_capacitor_feedback_matches_ngspice47_ring_down() {
    let bench = Bench::new("pstb-psp103");
    let bundle = osdi_dir::osdi_dir();
    let model = bundle.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod");
    let library = bundle.join("osdi/psp103.osdi");
    let deck =
        include_str!("../analysis/pstb_sg13g2.sp.in").replace("@MODEL@", model.to_str().unwrap());
    let csv = periodic_report(
        &bench,
        &format!("{deck}.stb Vprobe dec 8 1meg 1g"),
        &["--period", "1n", "--osdi", library.to_str().unwrap()],
    );
    let trace: Vec<_> = records(&csv, TRACE).collect();
    assert_eq!(trace.len(), 25);
    assert!(trace.iter().any(|p| p[6].is_finite()));
    assert!(trace.iter().any(|p| p[8].is_finite()));
    let radius = records(&csv, MODE)
        .map(|r| phasor(&r).abs())
        .reduce(f64::max)
        .unwrap();
    assert!(radius > 0. && radius < 1.);

    // Apply opposite 1 fC kicks after 64 periods of settling. Subtract the
    // transients at a fixed clock phase to cancel periodic clock feedthrough.
    let strobes = |kick: &str| {
        let samples = bench.oracle(
            &format!("{deck}Ikick 0 hold PWL(0 0 64n 0 64.01n {kick} 64.02n 0)"),
            &format!("pre_osdi {}", library.display()),
            "tran 2p 75.1n 63n 2p",
            "v(hold)",
        );
        (66..=74)
            .map(|cycle| {
                let t = f64::from(cycle) * 1e-9;
                let i = samples.partition_point(|row| row[0] < t);
                let (a, b) = (&samples[i - 1], &samples[i]);
                a[1] + (b[1] - a[1]) * (t - a[0]) / (b[0] - a[0])
            })
            .collect::<Vec<_>>()
    };
    let deltas: Vec<_> = strobes("100u")
        .into_iter()
        .zip(strobes("-100u"))
        .map(|(a, b)| a - b)
        .collect();
    let predicted = radius.ln() / 1e-9;
    for w in deltas.windows(2) {
        let measured = (w[1] / w[0]).ln() / 1e-9;
        assert!(
            (measured / predicted - 1.).abs() < 1e-3,
            "{measured:e} vs {predicted:e}"
        );
    }
    let measured = (deltas[8] / deltas[0]).ln() / 8e-9;
    eprintln!("SG13G2 |mu_max|={radius:.12}, ln(|mu_max|)/T={predicted:.8e}/s, ngspice-47 ring-down={measured:.8e}/s");
}

#[test]
fn coupled_inductors_preserve_lti_loop_gain_and_margins() {
    let bench = Bench::new("pstb-mutual");
    let deck = "coupled feedback
Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
G1 p 0 x 0 8m
R1 n x 1k
L1 x 0 1
L2 y 0 1
R2 y 0 1k
K1 L1 L2 0.5
.tran 1u 100u
.stb Vprobe dec 3 10 10k";
    let expected = bench.cli(deck, "stb", &[]);
    let csv = periodic_report(&bench, deck, &["--period", "100u"]);
    let rows: Vec<_> = records(&csv, TRACE).collect();
    assert_eq!(rows.len(), expected.len());
    assert!(expected.iter().any(|r| r[6].is_finite()));
    for (row, reference) in rows.iter().zip(&expected) {
        for (&a, &b) in row.iter().zip(reference) {
            assert!(
                (a.is_nan() && b.is_nan()) || (a - b).abs() < 1e-9,
                "{row:?} vs {reference:?}"
            );
        }
    }
    assert_eq!(records(&csv, MODE).count(), 7);
}
