use super::*;

#[path = "ac_sens.rs"]
mod ac_sens;

#[test]
fn ac_coupled_stb_margin_is_independent_of_load_side() {
    // The zero-volt probe shorts out to drv. Moving RL across it must
    // leave the phase branch unchanged even though Cfb opens at DC.
    for (name, load) in [("feedback.sp", "drv"), ("moved.sp", "out")] {
        let bench = Bench::new(name);
        let deck = format!(
            "AC-coupled feedback
Eamp a 0 0 fb 10
Rout a out 1k
Cout out 0 10n
Vp out drv 0
RL {load} 0 2k
Cfb drv fb 1u
Rfb fb 0 10k
.stb Vp dec 100 100 1meg
.end"
        );
        let rows = bench.cli(&deck, "stb", &[]);
        let unity: Vec<_> = rows.iter().filter(|r| r[5].is_finite()).collect();
        assert_eq!(unity.len(), 1, "{name}");
        assert!((unity[0][5] - 157104.).abs() < 1., "{name}: {unity:?}");
        assert!((unity[0][6] - 99.21).abs() < 0.01, "{name}: {unity:?}");
        assert!(
            rows.iter().all(|r| r[7].is_nan() && r[8].is_nan()),
            "{name}"
        );

        // Request the implicit DC sample explicitly to check its margins.
        let dc = &bench.cli(&deck, "stb", &["--start", "0"])[0];
        assert_eq!(dc[3], 0., "{name}: {dc:?}");
        assert!(dc[7].is_nan() && dc[8].is_nan(), "{name}: {dc:?}");
    }
}

#[test]
fn directed_stb_preserves_tiny_dc_gain_without_cancellation() {
    // With the drive side unloaded, Ib is zero and T = gm * Rp.
    let bench = Bench::new("stb-tiny-dc");
    let rows = bench.cli(
        "Weak feedback
Rp p 0 1
G1 p 0 n 0 -1e-18
Vp p n 0
.stb Vp lin 2 0 100",
        "stb",
        &[],
    );
    let dc = &rows[0];
    compare(phasor(dc), real(-1e-18));
    assert_eq!(dc[4], -180.);
    assert_eq!(dc[7], 0.);
    assert!((dc[8] - 360.).abs() < 1e-10);
}

// Form the modal two-port with the opposite pair shorted. In that mode the
// return and drive voltages coincide, and their two currents sum to zero.
fn schur_gain(y: [[Z; 4]; 4], mode: usize) -> Z {
    let sign = [-1., 1.][mode];
    let block = |i: usize, j: usize, left: f64, right: f64| {
        let (r, c) = (2 * i, 2 * j);
        (y[r][c] + y[r][c + 1] * right + y[r + 1][c] * left + y[r + 1][c + 1] * (left * right))
            * 0.5
    };
    let mut shorted = real(0.);
    for i in 0..2 {
        for j in 0..2 {
            shorted += block(i, j, -sign, -sign);
        }
    }
    let reduced = |i, j| {
        let through = block(i, 0, sign, -sign) + block(i, 1, sign, -sign);
        let back = block(0, j, -sign, sign) + block(1, j, -sign, sign);
        block(i, j, sign, sign) - through * back / shorted
    };
    (reduced(0, 1) + reduced(1, 0)) / (reduced(0, 0) + reduced(1, 1))
}

const PROBES: &str = "Vp rp dp dc 0\nVn rn dn 0";
#[test]
fn asymmetric_four_port_with_closed_complementary_mode() {
    let bench = Bench::new("diff-schur");
    let body = format!(
        "Asymmetric four port
Rp rp 0 1k
Rn rn 0 500
Rdp dp 0 250
Rdn dn 0 2k
Gp rp 0 dp 0 53m
Gn rn 0 dn 0 3m
Gr dn 0 rp 0 2m
Cp rp 0 100n
Cn rn 0 3n
Iexternal rp 0 dc 0 ac 37
{PROBES}
.stb Vp dec 8 1 1meg"
    );
    let args = ["--diff-probes", "VP,vn"];
    let rows = bench.cli(&body, "stb", &args);
    assert_eq!(rows.len(), 49);
    let serial = bench.cli(
        &body,
        "stb",
        &[args.as_slice(), &["--threads", "1"]].concat(),
    );
    let mut worst: f64 = 0.;
    for (row, serial) in rows.iter().zip(serial) {
        assert!(row
            .iter()
            .map(|x| x.to_bits())
            .eq(serial.iter().map(|x| x.to_bits())));
        let w = row[0] * TAU;
        let mut y = [[Z::default(); 4]; 4];
        y[0][0] = Z::new(1e-3, w * 100e-9);
        y[1][1] = Z::new(2e-3, w * 3e-9);
        y[2][2] = real(4e-3);
        y[3][3] = real(0.5e-3);
        y[0][2] = real(53e-3);
        y[1][3] = real(3e-3);
        y[3][0] = real(2e-3);
        for mode in 0..2 {
            let expected = schur_gain(y, mode);
            let actual = phasor(&row[8 * mode..]);
            worst = worst.max((actual - expected).abs());
        }
    }
    assert!(worst < 1e-9, "worst absolute gain error {worst:e}");
    let out = bench.output(&body, "stb", &args);
    assert!(String::from_utf8_lossy(&out.stderr).contains("warning: mode conversion"));
    let balanced = format!(
        "Balanced two ports
Rp rp 0 1k
Rn rn 0 1k
Rdp dp 0 2k
Rdn dn 0 2k
Gp rp 0 dp 0 6m
Gn rn 0 dn 0 6m
{PROBES}
.stb Vp lin 1 1 1"
    );
    let with_units = balanced.replace(PROBES, "Vp rp dp dc 0V\nVn rn dn 0mV");
    assert_eq!(
        bench.output(&with_units, "stb", &args).stdout,
        bench.output(&balanced, "stb", &args).stdout
    );
    let out = bench.output(&balanced, "stb", &args);
    assert!(!String::from_utf8_lossy(&out.stderr).contains("warning: mode conversion"));
    let row = &bench.cli(&balanced, "stb", &args)[0];
    assert!((row[1] - 4.).abs() < 1e-12 && (row[9] - 4.).abs() < 1e-12);
    assert!(row[17] < 1e-12 && row[18] < 1e-12);
}

fn three_poles() -> String {
    format!(
        "Three buffered poles per leg
.subckt loop r d
Rin d 0 1k
Rout r 0 1k
Ea a 0 d 0 1
Ra a b 1k
Ca b 0 1u
Eb c 0 b 0 1
Rb c e 1k
Cb e 0 1u
Ec f 0 e 0 1
Rc f g 1k
Cc g 0 1u
Gout r 0 g 0 8m
.ends
Xp rp dp loop
Xn rn dn loop
{PROBES}"
    )
}

#[test]
fn zoomed_waveform_probes_keep_both_negative_margins() {
    let bench = Bench::new("diff-zoom");
    let deck = three_poles().replace("8m", "32m");
    let waves = deck.replace(PROBES, "Vp rp dp PWL(0 0 1 1)\nVn rn dn SIN(0 1 1k)");
    let args = [
        "--diff-probes",
        "Vp,Vn",
        "--start",
        "366",
        "--stop",
        "370",
        "--points",
        "41",
    ];
    let report = |body, workers| {
        success(bench.output(body, "stb", &[&args[..], &["--threads", workers]].concat()))
    };
    let serial = report(&waves, "1");
    assert_eq!(serial, report(&waves, "20"));
    assert_eq!(serial, report(&deck, "1"));

    // T = 16/(1+s*1ms)^3 has already passed -180 degrees at 276 Hz.
    let omega = (16_f64.powf(2. / 3.) - 1.).sqrt();
    let rows = bench.cli(&waves, "stb", &args);
    assert_eq!(rows.len(), 41);
    for off in [0, 8] {
        assert!(rows
            .iter()
            .all(|r| r[off + 4] < -180. && r[off + 7].is_nan() && r[off + 8].is_nan()));
        let crossings: Vec<_> = rows.iter().filter(|r| r[off + 6].is_finite()).collect();
        assert_eq!(crossings.len(), 1);
        assert!((crossings[0][off + 5] - omega * 1e3 / TAU).abs() < 1e-4);
        assert!((crossings[0][off + 6] - (180. - 3. * omega.atan().to_degrees())).abs() < 1e-4);
    }
}

#[test]
fn both_modes_report_gain_and_phase_margins_for_three_poles() {
    // Each matched half has T = 4/(1+s*1ms)^3. Its unwrapped phase
    // passes -180 degrees at sqrt(3)/(2*pi*1ms), where |T| = 1/2.
    let bench = Bench::new("diff-three-poles");
    let circuit = three_poles();
    let rows = bench.cli(
        &circuit,
        "stb",
        &[
            "--diff-probes",
            "Vp,Vn",
            "--start",
            "1",
            "--stop",
            "1e5",
            "--points",
            "501",
        ],
    );
    let omega = (4_f64.powf(2. / 3.) - 1.).sqrt();
    for offset in [0, 8] {
        let pm: Vec<_> = rows.iter().filter(|r| r[offset + 6].is_finite()).collect();
        let gm: Vec<_> = rows.iter().filter(|r| r[offset + 8].is_finite()).collect();
        assert_eq!((pm.len(), gm.len()), (1, 1));
        assert!((pm[0][offset + 5] - omega * 1e3 / TAU).abs() < 0.03);
        assert!((pm[0][offset + 6] - (180. - 3. * omega.atan().to_degrees())).abs() < 0.02);
        assert!((gm[0][offset + 7] - 3_f64.sqrt() * 1e3 / TAU).abs() < 0.03);
        assert!((gm[0][offset + 8] - 20. * 2_f64.log10()).abs() < 0.01);
    }
}

#[test]
fn diff_stb_validates_both_probes_like_single_probe_stb() {
    let bench = Bench::new("diff-source");
    let body = format!(
        "probe eligibility
Rp rp 0 1k
Rn rn 0 1k
Rdp dp 0 2k
Rdn dn 0 2k
Gp rp 0 dp 0 6m
Gn rn 0 dn 0 6m
{PROBES}
.stb Vp lin 1 1 1"
    );
    let args = ["--diff-probes", "Vp,Vn"];
    let expected = success(bench.output(&body, "stb", &args));
    let waveforms = body.replace(PROBES, "Vp rp dp PWL(0 0 1 1)\nVn rn dn SIN(0 1 1k)");
    assert_eq!(success(bench.output(&waveforms, "stb", &args)), expected);
    let units = body.replace(PROBES, "Vp rp dp PWL(0 0V 1 1V)\nVn rn dn SIN(0mV 1V 1k)");
    assert_eq!(success(bench.output(&units, "stb", &args)), expected);
    let dc = body.replace(
        PROBES,
        "Vp rp dp DC 0V SIN(1 1 1k)\nVn rn dn PWL(0 1 1 0) DC 0mV",
    );
    assert_eq!(success(bench.output(&dc, "stb", &args)), expected);
    let ac = body.replace(PROBES, "Vp rp dp AC 1 DC 0V\nVn rn dn 0mV AC 1");
    assert_eq!(success(bench.output(&ac, "stb", &args)), expected);
    let file = body.replace(PROBES, "Vp rp dp PWL FILE=\"probe.txt\"\nVn rn dn 0");
    fs::write(bench.0.join("probe.txt"), "0 0\n1 1\n").unwrap();
    assert_eq!(success(bench.output(&file, "stb", &args)), expected);
    fs::write(bench.0.join("probe.txt"), "0 1\n1 0\n").unwrap();
    let rejected = bench.output(&file, "stb", &args);
    assert_eq!(rejected.status.code(), Some(3));
    assert!(rejected.stdout.is_empty());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("zero-volt probe"));
    for name in ["Vp", "Vn"] {
        let sensed = format!("{body}\nFsense load 0 {name} 2\nRload load 0 1k");
        let out = bench.output(&sensed, "stb", &args);
        assert!(!out.status.success() && out.stdout.is_empty());
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("probe branch current"), "{err}");
    }
}

#[test]
fn diff_stb_rejects_invalid_probe_pairs() {
    let bench = Bench::new("diff-validation");
    for (probe, pair) in [
        ("Vp rp dp 0", "Vp"),
        ("Vp rp dp 0", "vp,VP"),
        ("Vp rp dp 0", "vp,missing"),
        ("Vp rp dp 0.1", "vp,vn"),
        ("Vp rp dp DC 1mV", "vp,vn"),
        ("Vp rp dp DC 1mV SIN(0 1 1k)", "vp,vn"),
        ("Vp rp dp PWL(0 1 1 0)", "vp,vn"),
        ("Vp 0 dp 0", "vp,vn"),
        ("Ip rp dp 0", "ip,vn"),
    ] {
        let body = format!("probe validation\n{probe}\nVn rn dn 0\n.stb Vn lin 1 1 1");
        let out = bench.output(&body, "stb", &["--diff-probes", pair]);
        assert!(
            !out.status.success() && out.stdout.is_empty(),
            "{probe}, {pair}"
        );
        assert!(String::from_utf8_lossy(&out.stderr).contains("probe"));
    }
}

fn reference_margins(trace: &[Z]) -> Vec<f64> {
    let mut expected = Vec::new();
    let mut entered = trace[0].abs() > 1.;
    let mut phase = trace[0].im.atan2(trace[0].re).to_degrees();
    for z in trace.windows(2) {
        let step = z[1] / z[0];
        let delta = step.im.atan2(step.re).to_degrees();
        if (z[0].abs() > 1.) != (z[1].abs() > 1.) {
            let weight = -z[0].abs().ln() / (z[1].abs() / z[0].abs()).ln();
            // The first AC-coupled entry is outward. On re-entry after a
            // gap, measure the angle to the nearer negative-real ray.
            let margin = 180. + phase + weight * delta;
            expected.push(if z[1].abs() <= 1. {
                margin
            } else if entered {
                let angle = margin.rem_euclid(360.);
                angle.min(360. - angle)
            } else {
                -margin
            });
            entered = true;
        }
        phase += delta;
    }
    expected
}

#[test]
fn differential_margins_reverse_sign_on_rising_unity_crossings() {
    // Replace the first pole with a high pass and the last with an all pass.
    // T = (4/sqrt(3)) s(1-s)/(1+s)^3 with s normalized to 1 ms.
    // At w = 1/sqrt(3) and sqrt(3), phase is -30 and -150 degrees.
    let circuit = three_poles()
        .replace("Ra a b 1k\nCa b 0 1u", "Ca a b 1u\nRa b 0 1k")
        .replace(
            "Gout r 0 g 0 8m",
            "Gout r 0 g 0 9.237604307034013m\nGsub 0 r f 0 4.618802153517007m",
        );
    let rows = Bench::new("diff-bandpass").cli(
        &format!("{circuit}\n.stb Vp dec 100 10 1k"),
        "stb",
        &["--diff-probes", "Vp,Vn"],
    );
    for off in [0, 8] {
        let trace: Vec<_> = rows.iter().map(|r| phasor(&r[off..])).collect();
        let actual = rows
            .iter()
            .map(|r| r[off + 6])
            .filter(|p| p.is_finite())
            .collect();
        for margins in [actual, reference_margins(&trace)] {
            assert_eq!(margins.len(), 2);
            assert!((margins[0] + 150.).abs() < 0.02, "{margins:?}");
            assert!((margins[1] - 30.).abs() < 0.02, "{margins:?}");
        }
    }
}

#[test]
#[ignore = "requires third_party/osdi SG13G2 PSP103 model library and ngspice-47"]
fn ngspice47_sg13g2_ota_cmfb_four_excitations() {
    let bench = Bench::new("diff-sg13g2");
    let bundle = osdi_dir::osdi_dir();
    let corner = bundle.join("pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib");
    let library = bundle.join("osdi/psp103.osdi");
    let setup = format!("pre_osdi {}", library.display());
    // Both differential pairs use the foundry device. The error amplifier
    // compares the sensed common-mode voltage to Vref and drives both loads.
    let ota = format!(
        "Fully differential OTA with a common-mode error amplifier
.lib {} mos_tt
.options temp=27 reltol=1e-8 vntol=1e-10 abstol=1e-14
Vdd dd 0 1.2
Vref ref 0 0.7
Itail tail 0 50u
Xip rp dp tail 0 sg13_lv_nmos w=8u l=0.34u
Xin rn dn tail 0 sg13_lv_nmos w=8u l=0.34u
Xlp rp fb dd dd sg13_lv_pmos w=8u l=0.34u
Xln rn fb dd dd sg13_lv_pmos w=8u l=0.34u
Rsp dp sense 200k
Rsn dn sense 200k
Icm cmtail 0 50u
Xcm dd sense cmtail 0 sg13_lv_nmos w=8u l=0.34u
Xref fb ref cmtail 0 sg13_lv_nmos w=8u l=0.34u
Rf dd fb 16k
Cf fb 0 1p
Cp rp 0 6p
Cn rn 0 2p",
        corner.display()
    );
    let closed = format!("{ota}\n{PROBES}");
    // Resolve the two nearby differential-mode unity crossings before
    // interpolating ngspice phase on the logarithmic grid.
    let grid = "dec 240 1k 10G";
    let rows = bench.cli(
        &format!("{closed}\n.stb Vp {grid}"),
        "stb",
        &[
            "--diff-probes",
            "Vp,Vn",
            "--osdi",
            library.to_str().unwrap(),
        ],
    );
    let ports = ["rp", "rn", "dp", "dn"];
    // Bias every clamped port to ngspice's own closed-loop OP. Opening the
    // probes at DC would move the PSP103 devices to a different linearization.
    let bias = &bench.oracle(&closed, &setup, "op", "v(rp) v(rn) v(dp) v(dn)")[0][1..];
    assert_eq!(bias.len(), 4);
    let columns: Vec<_> = (0..4)
        .map(|j| {
            let mut deck = ota.clone();
            for (i, port) in ports.iter().enumerate() {
                deck.push_str(&format!(
                    "\nV{i} {port} 0 DC {:.17e} AC {}",
                    bias[i],
                    usize::from(i == j)
                ));
            }
            bench.oracle(
                &deck,
                &setup,
                &format!("ac {grid}"),
                "i(v0) i(v1) i(v2) i(v3)",
            )
        })
        .collect();
    assert!(rows.len() > 400);
    assert!(columns.iter().all(|c| c.len() == rows.len()));
    let mut reference = [Vec::new(), Vec::new()];
    for (k, row) in rows.iter().enumerate() {
        let y = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                let c = &columns[j][k];
                assert!((c[0] / row[0] - 1.).abs() < 1e-10);
                Z::new(-c[1 + 2 * i], -c[2 + 2 * i])
            })
        });
        for (m, trace) in reference.iter_mut().enumerate() {
            let expected = schur_gain(y, m);
            let actual = phasor(&row[8 * m..]);
            assert!(
                (actual - expected).abs() < 1e-3 * expected.abs().max(1e-6),
                "mode {m} at {} Hz: {actual:?} vs ngspice {expected:?}",
                row[0]
            );
            trace.push(expected);
        }
    }
    for (mode, trace) in reference.iter().enumerate() {
        let expected = reference_margins(trace);
        let actual: Vec<_> = rows
            .iter()
            .map(|r| r[6 + 8 * mode])
            .filter(|p| p.is_finite())
            .collect();
        assert!(
            !expected.is_empty(),
            "mode {mode} needs a measured crossing"
        );
        assert_eq!(actual.len(), expected.len());
        for (zams, ngspice) in actual.into_iter().zip(expected) {
            let error = (zams - ngspice).abs();
            println!(
                "{} PM: zams {zams:.6} deg, ngspice-47 {ngspice:.6} deg, error {error:.3e} deg",
                ["DM", "CM"][mode]
            );
            assert!(error <= 0.05);
        }
    }
}
