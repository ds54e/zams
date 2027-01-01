use super::*;
#[cfg(unix)]
use std::os::unix::fs::symlink as symlink_dir;
#[cfg(windows)]
use std::os::windows::fs::symlink_dir;

const TYPED: [&str; 2] = ["--typed-vams", "law.va"];
fn law(b: &Bench, terminals: &str, body: &str) {
    fs::write(
        b.0.join("law.va"),
        format!("module m(inout electrical {terminals});\nanalog begin\n{body}\nend endmodule"),
    )
    .unwrap();
}

#[test]
fn all_four_forms_match_e_laplace_and_add_zero_noise() {
    let b = Bench::new("typed-four");
    let base = "complex poles, zero pair and direct feedthrough
Vp p 0 DC .7 AC 1
Vm m 0 DC .2 AC .25 180
Iout out 0 0
.ac dec 6 1k 1meg
.noise V(out) Vp lin 3 1k 1meg";
    // Zeros at +/-j1e6 and poles at (-1 +/- j)1e6, with unity DC gain.
    let reference = b.cli(
        &format!("{base}\nEf out m LAPLACE p m 1,0,1p / 1,1u,0.5p"),
        "ac",
        &["--probe", "v(out)"],
    );
    assert_eq!(reference.len(), 19);
    for (form, num, den) in [
        ("nd", "{1,0,1p}", "{1,1u,0.5p}"),
        ("np", "{1,0,1p}", "{-1e6,1e6,-1e6,-1e6}"),
        ("zd", "{0,1e6,0,-1e6}", "{1,1u,0.5p}"),
        ("zp", "{0,1e6,0,-1e6}", "{-1e6,1e6,-1e6,-1e6}"),
    ] {
        law(
            &b,
            "p,m,out",
            &format!("V(m,out) <+ -laplace_{form}(V(p,m), {num}, {den});"),
        );
        let ac = |threads| {
            b.cli(
                base,
                "ac",
                &[&TYPED[..], &["--probe", "v(out)", "--threads", threads]].concat(),
            )
        };
        let actual = ac("1");
        assert_eq!(actual, ac("20"));
        assert_eq!(actual.len(), reference.len());
        for (row, other) in actual.iter().zip(&reference) {
            assert_eq!(row[0], other[0]);
            let err = (phasor(row) - phasor(other)).abs();
            assert!(
                err <= 1e-9 * phasor(other).abs(),
                "{form} {row:?} {other:?}"
            );
        }
        let noise = b.cli(base, "noise", &TYPED);
        assert_eq!(noise.len(), 3);
        assert!(noise.iter().all(|row| row[1] == 0.));
    }
}

#[test]
fn origin_pole_requires_regular_assembled_dc() {
    let b = Bench::new("typed-origin");
    let base = "feedback\nVin inp 0 DC 0 AC 1\nRload out 0 1k\n.option gmin=1e-2\n.ac dec 5 1 1k\n.tran 1u 5u";
    law(
        &b,
        "inp,out",
        "V(out) <+ laplace_nd(V(inp,out), {2}, {0,1});",
    );
    let args = [&TYPED[..], &["--probe", "v(out)"]].concat();
    let rows = b.cli(base, "ac", &args);
    assert_eq!(rows.len(), 16);
    for row in rows {
        let expected = real(2.) / Z::new(2., TAU * row[0]);
        assert!((phasor(&row) - expected).abs() < 1e-9);
    }
    // The input clamp leaves the integral free even at zero input and zero residual.
    law(&b, "inp,out", "V(out) <+ laplace_nd(V(inp), {2}, {0,1});");
    for cmd in ["dc", "ac", "sim"] {
        let out = b.output(base, cmd, &args);
        let msg = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            msg.contains("law.va:3:") && msg.contains("origin pole") && msg.contains("DC-singular"),
            "{msg}"
        );
    }
}

#[test]
fn laplace_and_delay_bind_their_own_launch_and_readout() {
    let b = Bench::new("typed-delay");
    law(
        &b,
        "inp,out",
        "V(out) <+ laplace_nd(absdelay(V(inp), 3n), {2}, {1})
        + absdelay(laplace_nd(V(inp), {3}, {1}), 7n);",
    );
    let deck = "two delayed ramps\nVin inp 0 PWL(0 0 20n 1)\nIport out 0 0\n.tran 1n 30n 0 0.5n";
    let args = [&TYPED[..], &["--probe", "v(out)"]].concat();
    let rows = b.cli(deck, "sim", &args);
    assert_eq!(rows.len(), 30);
    for row in rows {
        let ramp = |delay| f64::clamp((row[0] - delay) / 20e-9, 0., 1.);
        assert!(
            (row[1] - 2. * ramp(3e-9) - 3. * ramp(7e-9)).abs() < 1e-9,
            "{row:?}"
        );
    }
}

#[test]
fn nested_filters_resume_with_bit_identical_final_state_and_samples() {
    let b = Bench::new("typed-ckp");
    let base = "nested filters\nVin inp 0 PWL(0 0 1u 1 2u -0.5)\nRload out 0 1\n.tran 20n 5u 0 2n";
    let body = "I(out) <+ -laplace_zd(laplace_nd(V(inp)*V(inp), {1}, {1,1u}), {}, {1,2u}, 3p);";
    law(&b, "inp,out", body);
    let run = |threads, flags: &[&str]| {
        b.output(
            base,
            "sim",
            &[
                &TYPED[..],
                &["--probe", "v(out)", "--threads", threads],
                flags,
            ]
            .concat(),
        )
    };
    let mut previous = None;
    for threads in ["1", "20"] {
        let trace = success(run(
            threads,
            &["--save-at", "1.75e-6s", "--save-state", "state"],
        ));
        let state = fs::read(b.0.join("state")).unwrap();
        assert!(state.starts_with(b"ZAMSCKP\0"));
        let resumed = success(run(
            threads,
            &["--restart", "state", "--save-state", "resumed-end"],
        ));
        assert_eq!(trace, success(run(threads, &["--save-state", "end"])));
        assert_eq!(
            fs::read(b.0.join("end")).unwrap(),
            fs::read(b.0.join("resumed-end")).unwrap()
        );
        let suffix = resumed.lines().skip(1).collect::<Vec<_>>();
        assert!(suffix.len() > 100 && trace.lines().collect::<Vec<_>>().ends_with(&suffix));
        let result = (trace, resumed);
        if let Some(serial) = &previous {
            assert_eq!(serial, &result);
        }
        previous = Some(result);
    }
    for changed in [body.replace("2u", "2.1u"), body.replace("3p", "4p")] {
        law(&b, "inp,out", &changed);
        let out = run("20", &["--restart", "state"]);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr)
            .contains("checkpoint circuit or configuration mismatch"));
    }
}

#[test]
fn sg13g2_psp103_ldo_loop_response_and_load_step() {
    let bundle = osdi_dir::osdi_dir();
    let model = "pdk_models/ihp-sg13g2-models/models/cornerMOSlv.lib";
    if !bundle.join(model).is_file()
        || !bundle.join("osdi/psp103.osdi").is_file()
        || !ngspice().is_file()
    {
        return;
    }
    let b = Bench::new("typed-ldo");
    symlink_dir(
        zams_api::clean_canonicalize(&bundle).unwrap(),
        b.0.join("bundle"),
    )
    .unwrap();
    let preload = "pre_osdi ./bundle/osdi/psp103.osdi";
    let core = format!(
        "compensated PMOS LDO
.lib bundle/{model} mos_tt
Vdd dd 0 1.2
Vref ref 0 0.95
Vbias bias 0 0.6
Vtest out sense DC 0 AC 1
Xpass out gate dd dd sg13_lv_pmos w=30u l=0.13u ng=6
Rload out 0 5k
Cload out 0 1n
Istep out 0 PWL(0 0 2u 0 2.05u 100u 6u 100u)
.options reltol=1e-7 abstol=1e-13 vntol=1e-9"
    );
    law(
        &b,
        "gate,bias,sense,ref",
        "V(gate,bias) <+ laplace_np(20*V(sense,ref), {1}, {-1e6,0});",
    );
    // Independent realization of 20/(1 + 1us*s), buffered from the pass gate.
    let reference = format!(
        "{core}\nGerr 0 comp sense ref 20m\nRf comp 0 1k\nCf comp 0 1n\nEdrive gate bias comp 0 1"
    );
    let ac = "ac dec 4 100 10meg";
    let ng = b.oracle(&reference, preload, ac, "-v(out)/v(sense)");
    let run = |analysis, card, threads, extra: &[&str]| {
        b.output(
            &format!("{core}\n.{card}"),
            analysis,
            &[
                &TYPED[..],
                &[
                    "--osdi",
                    "bundle/osdi/psp103.osdi",
                    "--probe",
                    if analysis == "stb" { "Vtest" } else { "v(out)" },
                    "--threads",
                    threads,
                ],
                extra,
            ]
            .concat(),
        )
    };
    let stb = "stb Vtest dec 4 100 10meg";
    let csv = success(run("stb", stb, "1", &[]));
    assert_eq!(csv, success(run("stb", stb, "20", &[])));
    assert_eq!(ng.len(), 21);
    assert_eq!(csv.lines().count(), ng.len() + 1);
    let (mut db, mut degrees) = (0f64, 0f64);
    for (row, other) in csv.lines().skip(1).zip(&ng) {
        let v: Vec<f64> = row.split(',').take(3).map(|x| x.parse().unwrap()).collect();
        assert!((v[0] / other[0] - 1.).abs() < 1e-12);
        let ratio = phasor(&v) / phasor(other);
        assert!(ratio.abs().is_finite() && ratio.abs() > 0.);
        db = db.max((20. * ratio.abs().log10()).abs());
        degrees = degrees.max(ratio.im.atan2(ratio.re).to_degrees().abs());
    }
    assert!(db <= 0.1 && degrees <= 1., "{db} dB, {degrees} degrees");

    let tran = "tran 20n 6u 0 2n";
    let ng = b.oracle(
        &reference,
        preload,
        &format!("{tran}\nlinearize v(out)"),
        "v(out)",
    );
    assert_eq!(ng.len(), 301);
    let save = ["--save-state", "ldo.ckp", "--save-at", "2.15e-6s"];
    let csv = success(run("sim", tran, "1", &save));
    let resumed = success(run("sim", tran, "1", &["--restart", "ldo.ckp"]));
    let suffix = resumed.lines().skip(1).collect::<Vec<_>>();
    assert!(suffix.len() > 150 && csv.lines().collect::<Vec<_>>().ends_with(&suffix));
    assert!(fs::read(b.0.join("ldo.ckp"))
        .unwrap()
        .starts_with(b"ZAMSCKP\0"));
    assert_eq!(csv, success(run("sim", tran, "20", &save)));
    assert_eq!(
        resumed,
        success(run("sim", tran, "20", &["--restart", "ldo.ckp"]))
    );
    assert_eq!(csv.lines().count(), ng.len());
    assert!((ng[0][1] - 0.95).abs() < 0.05);
    assert!(ng.iter().any(|r| r[1] < ng[0][1] - 0.001));
    let mut peak = 0f64;
    for (row, other) in csv.lines().skip(1).zip(&ng[1..]) {
        let (time, out) = row.split_once(',').unwrap();
        assert!((time.parse::<f64>().unwrap() - other[0]).abs() < 1e-16);
        let error = (out.parse::<f64>().unwrap() - other[1]).abs();
        assert!(error.is_finite());
        peak = peak.max(error);
    }
    eprintln!("PSP103 LDO maximum disagreement {db:e} dB, {degrees:e} degrees, {peak:e} V");
    assert!(peak <= 0.001);
}

#[test]
fn constant_gain_placement_preserves_the_transient_response() {
    let b = Bench::new("typed-gain");
    let deck = "small input, unit final voltage
Vin inp 0 PWL(0 0 1n 1p)
Rout out 0 1k
.tran 1u 4u";
    let response = |expr: &str| {
        law(&b, "inp,out", &format!("V(out) <+ {expr};"));
        b.cli(deck, "sim", &[&TYPED[..], &["--probe", "v(out)"]].concat())
    };
    let reference = response("laplace_nd(1e12*V(inp), {1}, {1,1u})");
    assert_eq!(reference.len(), 4);
    for row in &reference {
        let expected = 1. - (-row[0] / 1e-6).exp() * 1e-3f64.exp_m1() / 1e-3;
        assert!((row[1] - expected).abs() < 0.01, "{row:?}");
    }
    for expr in [
        "laplace_nd(V(inp), {1e12}, {1,1u})",
        "1e12*laplace_nd(V(inp), {1}, {1,1u})",
        "(-1e6*1e6)*laplace_nd(V(inp), {-1}, {1,1u})",
    ] {
        let actual = response(expr);
        assert_eq!(actual.len(), reference.len());
        for (row, expected) in actual.iter().zip(&reference) {
            assert!(
                (row[1] - expected[1]).abs() < 1e-9,
                "{expr}: {row:?} vs {expected:?}"
            );
        }
    }
}

#[test]
fn backward_euler_is_unchanged_by_an_idle_typed_capacitor() {
    let b = Bench::new("typed-idle");
    let deck = "small charge
Vin in 0 PWL(0 0 1n 1)
R1 in x 1meg
C1 x 0 1f
Ri idle 0 1meg
.options method=be
.tran 500p 5n";
    let probe = ["--probe", "v(x)"];
    let reference = b.cli(deck, "sim", &probe);
    law(&b, "idle", "I(idle) <+ 1p*ddt(V(idle));");
    let args = [&TYPED[..], &probe].concat();
    let idle = b.cli(deck, "sim", &args);
    // Verify that the extracted charge still participates in integration
    // when the typed capacitor replaces the driven one.
    law(&b, "x", "I(x) <+ ddt(1f*V(x));");
    let driven = b.cli(&deck.replace("C1 x 0 1f", ""), "sim", &args);
    for actual in [idle, driven] {
        assert_eq!(actual.len(), reference.len());
        for (row, expected) in actual.iter().zip(&reference) {
            assert!(
                (row[1] - expected[1]).abs() < 1e-10,
                "{row:?} vs {expected:?}"
            );
        }
    }
}
