//! v0.16.0 solver and foundry regressions, #770 through #779.
use std::{f64::consts::TAU, fs, path::PathBuf, process::Command};

#[path = "../support/test_dir.rs"]
mod test_dir;

fn run(deck: &str, args: &[&str], ok: bool) -> (String, String) {
    let dir = test_dir::create("solve10");
    fs::write(dir.join("test.sp"), deck).unwrap();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.current_dir(&dir);
    if !args.is_empty() {
        cmd.args(args).arg("--netlist");
    }
    let out = cmd.arg("test.sp").output().unwrap();
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(out.status.success(), ok, "{out:?}");
    (
        String::from_utf8(out.stdout).unwrap(),
        String::from_utf8(out.stderr).unwrap(),
    )
}
fn rows(csv: &str) -> Vec<Vec<f64>> {
    csv.lines()
        .skip(1)
        .map(|s| s.split(',').map(|x| x.parse().unwrap()).collect())
        .collect()
}
fn meas(out: &str, name: &str) -> f64 {
    out.split_once(&format!(".meas {name} = "))
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}
fn close(x: f64, want: f64, tol: f64) {
    assert!((x - want).abs() <= tol, "{x:e} vs {want:e}");
}

fn bundle() -> PathBuf {
    zams_cli::env_compat::OSDI_DIR
        .get()
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi"))
}

#[test]
fn opus_01_signed_capacitance_and_located_bad_inductors() {
    let rc = "negative capacitor neutralization
V1 in 0 PULSE(0 1 1n 0.1n 0.1n 5n 20n)
R1 in n 1k
C1 n 0 2p
Cn n 0 -1p
.tran 10p 6n
.meas tran v1 FIND v(n) AT=2.05n
.meas tran v2 FIND v(n) AT=3.05n
.end";
    close(meas(&run(rc, &[], true).0, "v1"), 0.631965, 3e-6);
    let err = run(&rc.replace("2p", "0.1p"), &[], false).1;
    assert!(
        err.contains("cn") && err.contains("positive semidefinite") && !err.contains("NaN"),
        "{err}"
    );
    for (deck, name) in [
        (
            "inductance swept to zero
.param lser=0
V1 in 0 DC 1 AC 1
R1 in a 50
L1 a b {lser}
R2 b 0 50
.ac lin 1 1g 1g
.end",
            "l1",
        ),
        (
            "negative inductor (T-model of coupled coils)
V1 in 0 AC 1
R1 in a 50
L1 a b 2n
L2 b 0 -1n
L3 b c 4n
R2 c 0 50
.ac lin 1 1g 1g
.end",
            "l2",
        ),
    ] {
        let err = run(deck, &["ac", "--probe", "v(b)"], false).1;
        assert!(
            err.contains(&format!("test.sp:5: inductor {name}"))
                && err.contains("positive")
                && !err.contains("NaN"),
            "{err}"
        );
    }
}

#[test]
fn opus_02_parallel_coils_keep_dynamic_flux() {
    // Without a K card, linear stamps are cached across the DC/AC boundary.
    let grounded = "parallel grounded windings
I1 0 a DC 1 AC 1
L1 a 0 1m
L2 a 0 2m
.ac lin 2 0 1k
.end";
    // With no trapped flux, L1*i1 = L2*i2 and i1 + i2 = 1 A.
    // The zero-frequency sample must agree with the DC operating point
    // and the limit of the AC solution, including after a cache hit.
    for (probe, re, im) in [
        ("v(a)", 0., TAU * 2. / 3.),
        ("i(l1)", 2. / 3., 0.),
        ("i(l2)", 1. / 3., 0.),
    ] {
        let p = rows(&run(grounded, &["ac", "--probe", probe], true).0);
        close(p[0][1], re, 1e-14);
        close(p[0][2], 0., 1e-14);
        close(p[1][1], re, 1e-14);
        close(p[1][2], im, 1e-14);
    }

    let out = run(
        "parallel inductors
V1 in 0 DC 1 AC 1 PULSE(0 1 1n 0.1n 0.1n 5n 20n)
R1 in a 50
L1 a b 1u
L2 a b 2u
R2 b 0 100
.tran 10p 10n
.meas tran v1 FIND v(b) AT=3.05n
.meas tran v2 FIND v(b) AT=7n
.end",
        &[],
        true,
    )
    .0;
    close(meas(&out, "v1"), 0.241572, 1e-6);
    close(meas(&out, "v2"), 0.375843, 1e-6);
    let ac = "parallel inductors
V1 in 0 DC 1 AC 1 PULSE(0 1 1n 0.1n 0.1n 5n 20n)
R1 in a 50
L1 a b 1u
L2 a b 2u
R2 b 0 100
.ac lin 3 0 100meg
.end";
    for k in [0., 0.5] {
        let deck = if k == 0. {
            ac.to_owned()
        } else {
            ac.replace(".ac", &format!("K1 L1 L2 {k}\n.ac"))
        };
        let mutual = k * 2f64.sqrt();
        let leq = 1e-6 * (2. - mutual * mutual) / (3. - 2. * mutual);
        let points = rows(&run(&deck, &["ac", "--probe", "v(b)"], true).0);
        assert_eq!(points.len(), 3);
        for p in points {
            let x = TAU * p[0] * leq;
            let gain = 100. / (150. * 150. + x * x);
            close(p[1], 150. * gain, 1e-12);
            close(p[2], -x * gain, 1e-12);
        }
    }
}

#[test]
fn opus_03_r3_body_noise_is_direction_independent() {
    let lib = bundle().join("osdi/r3_cmc.osdi");
    if !lib.is_file() {
        eprintln!("skipping R3_CMC without {}", lib.display());
        return;
    }
    let deck = format!(
        "R3_CMC resistor flicker noise, current flowing n1 to n2
.control
pre_osdi {}
.endc
V1 in 0 DC 1 AC 1
NR1 in 0 out dt rmod l=10u w=1u
R2 out 0 1k
.model rmod r3_cmc rsh=260 kfn=1e-10 afn=2 bfn=1
.noise v(out) V1 dec 1 1 1meg
.end",
        zams_api::clean_canonicalize(&lib).unwrap().display()
    );
    let noise = |text: &str| rows(&run(text, &["noise"], true).0);
    let a = noise(&deck);
    let b = noise(&deck.replace("NR1 in 0 out", "NR1 out 0 in"));
    assert_eq!(a.len(), 7);
    assert_eq!(a.len(), b.len());
    for (p, q) in a.iter().zip(b) {
        close(p[1] / q[1], 1., 1e-9);
    }
    close(a[0][1].sqrt(), 6.329884835e-7, 1e-12);
    close(a[6][1].sqrt(), 3.519529955e-9, 1e-14);
}

#[test]
fn opus_04_psp103_shooting_matches_fourier_reference() {
    let root = bundle();
    let lib = root.join("osdi/psp103.osdi");
    if !lib.is_file() {
        eprintln!("skipping PSP103 without {}", lib.display());
        return;
    }
    let Some(corner) = [
        "pdks/ihp-sg13g2-local",
        "ihp_sg13g2",
        "pdk_models/ihp-sg13g2-models",
    ]
    .iter()
    .map(|p| root.join(p).join("models/cornerMOSlv.lib"))
    .find(|p| p.is_file()) else {
        eprintln!("skipping PSP103 without IHP corner");
        return;
    };
    let deck = format!(
        "ihp pss
.lib {} mos_tt
.control
pre_osdi {}
.endc
Vg g 0 SIN(0.6 0.01 1g)
Vd dd 0 1.2
R1 dd d 2k
XN d g s 0 sg13_lv_nmos w=5u l=0.13u ng=1 m=1
Rs s 0 100
.tran 1p 2n
.end",
        zams_api::clean_canonicalize(&corner).unwrap().display(),
        zams_api::clean_canonicalize(&lib).unwrap().display()
    );
    let out = run(&deck, &["pss", "--probe", "v(d)", "--period", "1n"], true).0;
    let points = rows(&out);
    let (mut dc, mut re, mut im) = (0., 0., 0.);
    for pair in points.windows(2) {
        let dt = (pair[1][0] - pair[0][0]) * 1e9;
        for p in pair {
            let (s, c) = (TAU * p[0] * 1e9).sin_cos();
            dc += 0.5 * dt * p[1];
            re += dt * c * p[1];
            im += dt * s * p[1];
        }
    }
    close(dc, 0.9399967, 1e-6);
    close(re.hypot(im), 0.01979912, 1e-7);
}

#[test]
fn opus_05_driven_noise_selects_white_or_flicker() {
    let deck = "diode kf
V1 in 0 SIN(0.8 0.05 1meg)
R1 in a 1k
D1 a 0 dm
.model dm d is=1e-14 kf=1e-12 af=1 cjo=1p
.hb 1meg 9
.tran 1n 1u
.end";
    for mut args in [
        vec!["hb", "--probe", "v(a)", "--pnoise", "1e3"],
        vec![
            "pss",
            "--pnoise",
            "--probe",
            "v(a)",
            "--period",
            "1u",
            "--frequency",
            "1e3",
        ],
    ] {
        let psd = |out: &str| {
            out.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        let (white, msg) = run(deck, &args, true);
        assert!(msg.contains("white-only") && msg.contains("--flicker"));
        close(psd(&white), 1.15081832e-18, 1e-25);
        close(
            psd(&white),
            psd(&run(&deck.replace("kf=1e-12", "kf=0"), &args, true).0),
            1e-29,
        );
        args.push("--flicker");
        close(psd(&run(deck, &args, true).0), 2.77793e-15, 1e-21);
    }
}

#[test]
fn opus_06_three_poles_share_one_unwrapped_phase() {
    let deck = "three isolated RC poles at 159 kHz
V1 in 0 AC 1
R1 in a 1k
C1 a 0 1n
E1 a2 0 a 0 1
R2 a2 b 1k
C2 b 0 1n
E2 b2 0 b 0 1
R3 b2 c 1k
C3 c 0 1n
.ac dec 20 1k 100meg
.meas ac pmax MAX vp(c)
.meas ac pmin MIN vp(c)
.meas ac p1m FIND vp(c) AT=1meg
.meas ac p10m FIND vp(c) AT=10meg
.meas ac edge when vp(c)=-225 fall=1
.meas ac dt trig vp(c) val=-180 fall=1 targ vp(c) val=-225 fall=1
.end";
    let out = run(deck, &[], true).0;
    for (name, f) in [("pmax", 1e3), ("pmin", 1e8), ("p1m", 1e6), ("p10m", 1e7)] {
        close(
            meas(&out, name),
            -3. * (TAU * f * 1e-6).atan().to_degrees(),
            1e-6,
        );
    }
    // Interpolate the analytic phase on the same logarithmic frequency grid.
    let hit = |degrees: f64| {
        let angle = (degrees / 3.).to_radians();
        let x = angle.tan() / (TAU * 1e-6);
        let lo = 10f64.powf((20. * x.log10()).floor() / 20.);
        let hi = lo * 10f64.powf(0.05);
        let phase = |f: f64| (TAU * f * 1e-6).atan();
        lo + (hi - lo) * (angle - phase(lo)) / (phase(hi) - phase(lo))
    };
    close(meas(&out, "edge"), hit(225.), 0.001);
    close(meas(&out, "dt"), hit(225.) - hit(180.), 0.001);
}

#[test]
fn opus_07_zero_ibv_keeps_clamp_forward_and_leakage_currents() {
    let deck = "IHP SG13G2 dsub_4kv_mod substrate diode
V1 a 0 0.7
R1 a k 1k
D1 k 0 dsub_4kv_mod area=381.0339 pj=90.32 m=1
.model dsub_4kv_mod D (tnom=27 is=1.7e-16 rs=4.759 n=1 ikf=100u cj=99.77e-18 vj=0.4547 bv=10 ibv=0 xti=3 eg=1.11)
.dc V1 -1 0.7 0.05
.meas dc vf FIND v(k) AT=0.7
.meas dc ir FIND i(V1) AT=-1
.end";
    let out = run(deck, &[], true).0;
    close(meas(&out, "vf"), 0.557906, 1e-6);
    close(meas(&out, "ir"), 1.06430e-12, 5e-16);
    run(&deck.replace("bv=10 ", ""), &[], true);
    assert!(run(&deck.replace("ibv=0", "ibv=-1p"), &[], false)
        .1
        .contains("IBV"));
}

#[test]
fn issue_1718_width_only_resistor_noise_uses_default_length() {
    for (instance, model) in [("r=1k", ""), ("", "res=1k")] {
        let psd = |length| {
            let deck = format!(
                "Flicker noise with explicit resistance
V1 k 0 dc 2 ac 1
R1 k out rm {instance} w=2u {length}
RL out 0 1k
.model rm r({model} kf=1e-20 af=2)
.noise v(out) V1 dec 1 1 1k
.end"
            );
            rows(&run(&deck, &["noise"], true).0)[0][1]
        };
        // At 1 Hz KF * I^2 * (500 ohm)^2 / (2 um * 10 um), plus thermal noise.
        let implicit = psd("");
        close(implicit, 1.25e-10, 1e-17);
        assert_eq!(implicit, psd("l=10u"));
    }
}

#[test]
fn opus_08_poly_flicker_uses_current_and_effective_area() {
    let deck = "GF180MCU npolyf_u terminal resistor model
V1 in 0 DC 1 AC 1
R1 in out rpoly l=100u w=2u
R2 out 0 1k
.model rpoly r rsh=40 tc1=-0.735e-3 tc2=-1.7e-6 tnom=25 af=1.684 kf=3.6e-23 noise=1
.noise v(out) V1 dec 1 10 1meg
.end";
    let noise = |text: &str| rows(&run(text, &["noise"], true).0);
    let p = noise(deck);
    close(p[0][1].sqrt(), 1.057230611e-7, 1e-14);
    close(p[5][1].sqrt(), 3.340198901e-9, 1e-15);
    let k = 4. * 1.380649e-23 * 300.15;
    for v in [-1_f64, 0., 1.] {
        for (fields, af, ef) in [("", 1., 1.), ("af=0 ef=0.5", 0., 0.5)] {
            let text = format!(
                "power law
V1 in 0 DC {v} AC 1
R1 in out film
R2 out 0 1k
.model film r res=1k kf=2e-15 {fields}
.noise v(out) V1 lin 2 10 100
.end"
            );
            for row in noise(&text) {
                let flicker = if v == 0. {
                    0.
                } else {
                    2e-15 * (v.abs() / 2000.).powf(af) / row[0].powf(ef)
                };
                close(row[1] / (500. * k + 500. * 500. * flicker), 1., 1e-12);
            }
        }
    }
}

#[test]
fn opus_09_isothermal_poly_and_disabled_noise() {
    let deck = "SKY130 res_high_po body model
V1 in 0 1
R1 in out rbody w=1u l=10u
R2 out 0 1k
.model rbody r sw_et=0 isnoisy=0 rsh=317.3885 tc1=-1e-4 tc2=1e-6 tnom=30
.dc V1 0 1 0.5
.meas dc vo FIND v(out) AT=1
.end";
    close(meas(&run(deck, &[], true).0, "vo"), 0.239529, 5e-7);
    let extended = deck.replace("sw_et=0", "sw_et=0 p2=1 q2=2 p3=3 q3=4");
    let (out, log) = run(&extended, &[], true);
    assert!(
        log.contains("test.sp:5:")
            && log.contains("ignoring unsupported resistor voltage coefficients p2, q2, p3, q3"),
        "{log}"
    );
    close(meas(&out, "vo"), 0.239529, 5e-7);
    let err = run(&deck.replace("sw_et=0", "sw_et=1"), &[], false).1;
    assert!(
        err.contains("sw_et") && err.contains("self-heating"),
        "{err}"
    );
    let out = run(
        "silent
V1 in 0 DC 1 AC 1
R1 in out film
R2 out 0 1k
.model film r res=1k sw_et=0 isnoisy=0 kf=1
.noise v(out) V1 lin 1 1 1
.end",
        &["noise"],
        true,
    );
    close(rows(&out.0)[0][1], 1.380649e-23 * 300.15 * 1000., 1e-30);
}

#[test]
fn opus_10_bjt_excess_phase_in_ac_and_noise() {
    let deck = "Gummel-Poon excess phase
.model q1 npn is=1e-16 bf=100 vaf=50 rb=100 re=1 rc=30 cje=1p cjc=.5p tf=20p ptf=30
VCC cc 0 3
VB in 0 DC 0.8 AC 1
RB in b 100
RC cc c 500
Q1 c b 0 q1
.ac dec 5 100meg 10g
.end";
    let points = rows(&run(deck, &["ac", "--probe", "v(c)"], true).0);
    for (i, re, im) in [(5, 0.297603, 1.505695), (10, 0.105605, -0.0344837)] {
        close(points[i][1], re, 1e-6);
        close(points[i][2], im, 1e-6);
    }
    let noise = deck.replace(".ac dec 5 100meg 10g", ".noise v(c) VB lin 1 1g 1g");
    let p = rows(&run(&noise, &["noise"], true).0);
    close(p[0][1] / p[0][2], points[5][3].powi(2), 1e-12);
    let tran = deck.replace(".ac dec 5 100meg 10g", ".tran 1p 1n");
    let trace = rows(&run(&tran, &["sim", "--probe", "v(c)"], true).0);
    assert!(trace.len() >= 1000);
    close(trace[0][1], trace.last().unwrap()[1], 1e-6);

    // Include a zero-phase control and a nonzero phase with zero delay.
    for (ptf, tf) in [(0, "20p"), (30, "20p"), (150, "20p"), (30, "0")] {
        check_excess_phase_sensitivity(ptf, tf);
    }
}

fn check_excess_phase_sensitivity(ptf: u32, tf: &str) {
    use zams_solve::{linear::Backend, parse_netlist, GROUND};

    let stage = format!(
        "* biased common-emitter stage
.model q1 npn(is=1e-16 bf=100 vaf=50 rb=100 re=1 rc=30 cje=1p cjc=.5p tf={tf} ptf={ptf})
VCC cc 0 3
VB in 0 DC 0.8 AC 1
RB in b 100
RC cc c 500
Vprobe c cp 0
Q1 cp b 0 q1"
    );
    // Full tables already reject BJT parameter derivatives. Nonzero
    // phase must identify the more specific unsupported stamp.
    let c = parse_netlist(&stage).unwrap();
    let output = (c.node("c").unwrap(), GROUND);
    for err in [
        c.ac_sensitivity(&[3e9], output, &Backend::Auto)
            .unwrap_err(),
        c.noise_sensitivity(&[3e9], output, None, &Backend::Auto)
            .unwrap_err(),
    ] {
        assert_eq!(err.to_string().contains("BJT PTF"), ptf != 0, "{err}");
    }
    let edges = [(c.node("in").unwrap(), c.node("b").unwrap())];
    c.wire_sensitivity(output, &[], &edges, &[], 1).unwrap();
    let ac = c.wire_sensitivity(output, &[3e9], &edges, &[], 1);
    if ptf == 0 {
        ac.unwrap();
    } else {
        assert!(ac.unwrap_err().to_string().contains("BJT PTF"));
    }

    let deck = format!("{stage}\n.ac lin 1 3g 3g\n.stb Vprobe lin 1 3g 3g\n.end");
    // A first-order change in RB drives the bias gradient. A quadratic
    // draw has no linear axes and takes the CLI's nominal sweep path.
    for rb in ["{agauss(100,1,1)}", "{100+agauss(0,1,1)^2}"] {
        let deck = deck.replace("RB in b 100", &format!("RB in b {rb}"));
        for args in [
            &["mismatch", "ac", "--probe", "v(c)"][..],
            &["mismatch", "ac", "--probe", "v(c)", "--cmrr", "VB,VCC"],
            &["mismatch", "ac", "--probe", "v(c)", "--psrr", "VCC,VB"],
            &["mismatch", "stb", "--probe", "Vprobe"],
        ] {
            let (out, err) = run(&deck, args, ptf == 0);
            if ptf != 0 {
                assert!(out.is_empty(), "{args:?} PTF={ptf}: {out}");
                assert!(err.contains("BJT PTF"), "{args:?} PTF={ptf}: {err}");
            }
        }
    }
}
