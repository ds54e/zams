#[path = "../support/wave_b26.rs"]
mod wave_b;
use wave_b::{json::Json, Case};
const CHARGING: &str = "shoot-through
Vdd pad 0 1
Vin src 0 1
Rin src in 10k
Cin in 0 1p
.ic v(in)=0
Mn out in 0 0 n w=1u l=1u
Mp out in vdd vdd p w=1u l=1u
.model n nmos level=1 vto=0.49995 kp=3700
.model p pmos level=1 vto=-0.49995 kp=3700
.tran 1.01n 40n
.end
";
const PKG: &str = "shoot-through
Vdd supply 0 1
Rpkg supply pkg 0.5
Lpkg pkg pad 1p
Cpkg pad 0 100f
Vin in 0 pwl(0 0 10n 1)
Mn out in 0 0 n w=1u l=1u
Mp out in vdd vdd p w=1u l=1u
.model n nmos level=1 vto=0.49995 kp=3700
.model p pmos level=1 vto=-0.49995 kp=3700
.tran 1.01n 10n
.end
";
use std::fs;

const EM: &[&str] = &[
    "emir",
    "--dspf",
    "wire.dspf",
    "--pad",
    "supply",
    "--limits",
    "limits.toml",
];
fn fixture(deck: &str, limit: &str) -> Case {
    let c = Case::new(deck);
    fs::write(c.0.join("wire.dspf"), "R1 pad vdd 1 W=1u L=1u layer=M1\n").unwrap();
    fs::write(
        c.0.join("limits.toml"),
        format!("[M1]\navg=\"1 mA/um\"\nrms=\"1 mA/um\"\npeak=\"{limit} A/m\"\n"),
    )
    .unwrap();
    c
}

#[test]
fn package_rlc_matches_ngspice47_and_locates_failure() {
    // ngspice-47, Rwire pad vdd 1, method=gear reltol=1e-5
    // abstol=1e-12 vntol=1e-9, .tran 1p 5.005n 4.995n 2f
    // MAX V(pad,vdd) / 1 ohm and MAX V(supply,vdd).
    let c = fixture(PKG, "1");
    let r = c.identical(EM, 1);
    let s = &r["summary"];
    let wire = &s["segments"].array()[0];
    assert!((wire["i_peak_a"].number() / 3.81370e-6 - 1.).abs() < 0.02);
    assert!((wire["v_drop_v"].number() / 9.62672e-6 - 1.).abs() < 0.02);
    assert!(s["refined_steps"].number() > s["accepted_steps"].number());
    let check = &r["checks"].array()[1];
    assert_eq!(check["object"].string(), "pad/R1");
    assert_eq!(check["max"].number(), 1e-6);
    assert!(check["margin"].number() < 0.);
    assert!((check["t_s"].number() - 5e-9).abs() < 1e-12);
    assert_eq!(r["diagnostics"].array()[0]["line"].number(), 1.);
}

#[test]
fn nonlinear_no_excess_is_inconclusive() {
    let r = fixture(PKG, "10").report(EM, 5);
    assert!(matches!(r["summary"]["time_resolved"], Json::False));
    assert_eq!(r["status"].string(), "INCONCLUSIVE");
    assert!(r["checks"].array()[0]["reason"]
        .string()
        .contains("1 inconclusive"));
    let opt = fixture(PKG, "10").report(&[EM, &["--peak-basis", "refined"]].concat(), 0);
    assert_eq!(opt["provenance"]["peak_basis"].string(), "refined");
    assert!(matches!(opt["summary"]["time_resolved"], Json::False));
    fixture(PKG, "NaN").report(EM, 3);
    let case = Case::new(&CHARGING.replace("vdd", "pad"));
    let soa = case.report(&["sim", "--soa", "--probe", "i(Vdd)", "--limit", "10u"], 5);
    assert!(matches!(soa["summary"]["violated"], Json::Null));
}

#[test]
fn switched_load_cannot_certify_a_short_conduction_interval() {
    // Near the RC peak the switch conducts for only 1.76% of the run.
    // The coarse trajectory misses part of the 50 mA pulse.
    for (step, exit, status) in [("10n", 5, "UNKNOWN"), ("0.1n", 1, "FAIL")] {
        let c = Case::new(&format!(
            "switched load
V1 supply 0 1
Va a 0 sin(0 1 10meg)
Ra a c 1k
Ca c 0 15.915494p
S1 load x c 0 sw
R7 x 0 9
.model sw sw vt=0.707 vh=0 ron=1 roff=1g
.tran {step} 1u
.end"
        ));
        fs::write(c.0.join("wire.dspf"), "R1 supply load 10 W=1u layer=M1\n").unwrap();
        fs::write(
            c.0.join("limits.toml"),
            r#"[M1]
avg="6.2 mA/um"
rms="6.2 mA/um"
peak="60 mA/um"
"#,
        )
        .unwrap();
        let report = c.report(EM, exit);
        let s = &report["summary"];
        assert!(matches!(s["time_resolved"], Json::False));
        assert_eq!(s["refinement"].string(), "voltage_split");
        assert_eq!(s["segments"].array()[0]["status"].string(), status);
    }
}

#[test]
fn shoot_through_with_stored_charge() {
    for step in ["4n", "1.01n", "0.3n", "0.1n", "10p"] {
        let deck = CHARGING.replace("1.01n", step);
        let case = Case::new(&deck.replace("vdd", "pad"));
        let r = case.identical(&["sim", "--soa", "--probe", "i(Vdd)", "--limit", "1u"], 1);
        // Equal overdrives of 50 uV at the midpoint.
        assert!(
            (r["summary"]["peak_abs"].number() / (0.5 * 3700. * 50e-6_f64.powi(2)) - 1.).abs()
                < 0.02
        );
    }
}

#[test]
fn no_missed_violation_across_charging_time_constants() {
    // At the 1 ohm wire peak both overdrives equal (100 uV - I*R)/2.
    let c = fixture(CHARGING, "1");
    let mut args = EM.to_vec();
    args[4] = "pad";
    for step in ["4n", "1.01n", "0.3n", "0.1n", "10p"] {
        for i in 0..60 {
            let r = 5000 + 150 * i;
            let deck = CHARGING
                .replace("1.01n", step)
                .replace("10k", &r.to_string());
            fs::write(c.0.join("test.sp"), deck).unwrap();
            let report = c.report(&args, 1);
            let peak = report["summary"]["segments"].array()[0]["i_peak_a"].number();
            let expected = 0.5 * 3700. * ((100e-6 - peak) / 2.).powi(2);
            assert!((peak / expected - 1.).abs() < 0.02, "{r} {step} {peak}");
        }
    }
}

#[test]
fn equilibrium_with_storage_is_resolved_until_charge_moves() {
    let deck = CHARGING.replace("vdd", "pad");
    let args = ["sim", "--soa", "--probe", "i(Vdd)", "--limit", "10u"];
    let still = Case::new(&deck.replace(".ic v(in)=0", "")).identical(&args, 0);
    assert!(matches!(still["summary"]["violated"], Json::False));
    let moving = Case::new(&deck).report(&args, 5);
    assert!(matches!(moving["summary"]["violated"], Json::Null));
}

#[test]
fn refined_grading_integrates_narrow_pulse_moments() {
    let c = fixture(PKG, "10");
    let args = [EM, &["--peak-basis", "refined"]].concat();
    // With a 1 um wire these limits are 50 pA average and 10 nA RMS.
    fs::write(
        c.0.join("limits.toml"),
        r#"[M1]
avg="0.00005 A/m"
rms="0.01 A/m"
peak="10 A/m"
"#,
    )
    .unwrap();
    let coarse = c.report(EM, 5);
    let fine = c.identical(&args, 1);
    let segment = |r: &Json, key: &str| r["summary"]["segments"].array()[0][key].number();
    for (key, limit) in [("i_avg_a", 50e-12), ("i_rms_a", 10e-9)] {
        assert!(segment(&coarse, key).abs() < limit);
        assert!(segment(&fine, key).abs() > limit);
    }
    assert_eq!(fine["checks"].array().len(), 3);
}

#[test]
fn replay_budget_bounds_ring_and_high_voltage_switch() {
    let ring = "cmos feedback
Vdd pad 0 1.8
.model n nmos level=1 kp=1m vto=0.4 lambda=0.02
.model p pmos level=1 kp=1m vto=-0.4 lambda=0.02
Mn1 a out 0 0 n w=2u l=1u
Mp1 a out vdd vdd p w=2u l=1u
Mn2 b a 0 0 n w=2u l=1u
Mp2 b a vdd vdd p w=2u l=1u
Mn3 out b 0 0 n w=2u l=1u
Mp3 out b vdd vdd p w=2u l=1u
Ca a 0 10f
Cb b 0 10f
Cc out 0 10f
.ic v(a)=0 v(b)=1.8 v(out)=0
.tran 1p 5n
.end";
    let high = "high voltage switch
Vdd pad 0 400
R1 vdd out 1k
C1 out 0 1p
Vg g 0 pulse(0 10 1n 1n 1n 4n 10n)
M1 out g 0 0 n w=10u l=1u
.model n nmos level=1 kp=1m vto=1
.tran 0.1n 20n
.end";
    let mut args = [EM, &["--peak-basis", "refined"]].concat();
    args[4] = "pad";
    for (deck, exit) in [(ring, 5), (high, 0)] {
        let c = fixture(deck, "1e6");
        fs::write(
            c.0.join("limits.toml"),
            r#"[M1]
avg="1 A/um"
rms="1 A/um"
peak="1 A/um"
"#,
        )
        .unwrap();
        let r = c.report(&args, exit);
        let s = &r["summary"];
        assert!(s["refined_steps"].number() <= 32768.);
        if exit == 5 {
            assert!(matches!(s["refinement_capped"], Json::True));
            assert_eq!(s["segments"].array()[0]["status"].string(), "UNKNOWN");
        } else {
            assert!(matches!(s["refinement_capped"], Json::False));
            assert!(s["refined_steps"].number() < 10000.);
        }
    }
}

#[test]
fn package_ringing_matches_fine_gear_transient() {
    // ngspice-47, Rwire pad vdd 1, method=gear reltol=1e-5,
    // abstol=1e-12 vntol=1e-9, .tran 1p 6n 0 20f.
    let deck = "CMOS package with load
Vdd supply 0 1.8
Rpkg supply pkg 0.1
Lpkg pkg pad 200p
Cpkg pad 0 5p
Vin in 0 pulse(0 1.8 1n 0.5n 0.5n 2n 6n)
Mn out in 0 0 n w=10u l=1u
Mp out in vdd vdd p w=10u l=1u
Cout out 0 1p
.model n nmos level=1 kp=300u vto=0.4 lambda=0.02
.model p pmos level=1 kp=300u vto=-0.4 lambda=0.02
.tran 0.2n 6n
.end";
    let r = fixture(deck, "2000").identical(EM, 1);
    let wire = &r["summary"]["segments"].array()[0];
    assert!((wire["i_peak_a"].number() / 2.99577e-3 - 1.).abs() < 0.02);
    assert!((wire["v_drop_v"].number() / 6.27460e-3 - 1.).abs() < 0.02);
}

#[test]
fn nonlinear_load_preserves_known_differential_drive() {
    let c = Case::new(
        "Prescribed voltage difference
Vg g 0 PWL(0 0 1n 1)
Vd d 0 1
M1 d g 0 0 n w=1u l=1u
.model n nmos level=1 kp=100u vto=0.4
.tran 10p 1n
.end",
    );
    let r = c.identical(&["sim", "--soa", "--probe", "v(d,g)", "--limit", "2"], 0);
    assert_eq!(r["summary"]["peak_abs"].number(), 1.);
    assert!(matches!(r["summary"]["violated"], Json::False));
}

#[test]
fn lossy_line_refines_around_coincident_arrivals() {
    let case = Case::new(
        "supply wire with a 0.5 ns flight time
Vp supply 0 1
O1 load 0 b 0 m
.model m ltra(r=1 l=250n c=100p len=0.1)
I1 b 0 PULSE(1m 5m 1n 0.2n 0.2n 1n 4n)
R9 b 0 1k
.tran 10p 10n
.end",
    );
    fs::write(case.0.join("wire.dspf"), "R1 supply load 1 W=1u layer=M1\n").unwrap();
    for (limit, exit) in [(1., 0), (0.01, 1)] {
        fs::write(
            case.0.join("limits.toml"),
            format!("[M1]\navg=\"1 A/um\"\nrms=\"1 A/um\"\npeak=\"{limit} A/um\"\n"),
        )
        .unwrap();
        let [one, four] = ["1", "4"].map(|workers| {
            let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&case.0)
                .args(EM)
                .args(["--netlist", "test.sp", "--json", "--threads", workers])
                .env("RAYON_NUM_THREADS", workers)
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(exit), "{out:?}");
            String::from_utf8(out.stdout).unwrap().replacen(
                &format!(r#""threads":{workers}"#),
                r#""threads":1"#,
                1,
            )
        });
        assert_eq!(one, four);
        let report = wave_b::json::parse(&one);
        assert!(matches!(report["summary"]["time_resolved"], Json::True));
        let wire = &report["summary"]["segments"].array()[0];
        assert_eq!(
            wire["status"].string(),
            if exit == 0 { "PASS" } else { "FAIL" }
        );
        // Reference currents from the same package at a 1 ps print step.
        assert!((wire["i_avg_a"].number() - 0.00309467).abs() < 1e-7);
        assert!((wire["i_peak_a"].number() - 0.01608264).abs() < 1e-7);
    }

    // A subminimum source ramp is a real feature even if the remaining
    // intervals have ample room for bisection.
    fs::write(
        case.0.join("test.sp"),
        "ramp\nVp supply 0 1\nI1 load 0 pwl(0 1m 1e-22 5m 1n 1m)\n.tran 10p 10n\n.end\n",
    )
    .unwrap();
    let report = case.report(EM, 5);
    assert!(matches!(report["summary"]["time_resolved"], Json::False));
}

#[test]
fn coupled_bond_wires_use_linear_current_bounds() {
    let k = include_str!("../../../../tests/fixtures/issues/1242/k.sp");
    let tee = include_str!("../../../../tests/fixtures/issues/1242/tee.sp");
    let case = Case::new(k);
    fs::write(
        case.0.join("wire.dspf"),
        include_str!("../../../../tests/fixtures/issues/1242/p.dspf"),
    )
    .unwrap();
    fs::write(
        case.0.join("limits.toml"),
        include_str!("../../../../tests/fixtures/issues/1242/l.toml"),
    )
    .unwrap();
    let mut args = EM.to_vec();
    args[4] = "vdd";
    let run = |deck: &str| {
        fs::write(case.0.join("test.sp"), deck).unwrap();
        let report = case.identical(&args, 0);
        let s = &report["summary"];
        assert!(matches!(s["time_resolved"], Json::True));
        assert!(matches!(s, Json::Object(fields) if !fields.contains_key("refinement")));
        let wire = &s["segments"].array()[0];
        ["i_avg_a", "i_rms_a", "i_peak_a"].map(|key| wire[key].number())
    };
    for (coupled, reference) in [
        (run(k), run(tee)),
        (
            run(&k.replace("L2 0.5", "L2 1e-9")),
            run(&k.replace("K1 L1 L2 0.5", "")),
        ),
    ] {
        for (current, expected) in coupled.into_iter().zip(reference) {
            assert!(
                (current / expected - 1.).abs() < 1e-5,
                "{current} vs {expected}"
            );
        }
    }
    // A real nonlinear element still requires replay, even with constant K.
    fs::write(
        case.0.join("test.sp"),
        k.replace(".end", "D1 0 load d\n.model d d\n.end"),
    )
    .unwrap();
    let nonlinear = case.report(&args, 5);
    assert!(matches!(nonlinear["summary"]["time_resolved"], Json::False));
    assert_eq!(nonlinear["summary"]["refinement"].string(), "voltage_split");
}

#[test]
fn wire_feedback_uses_tile_temperature_and_grades_total_rise() {
    let case = Case::new(include_str!(
        "../../../../tests/fixtures/issues/1181/wire.sp"
    ));
    fs::write(
        case.0.join("wire.spef"),
        include_str!("../../../../tests/fixtures/issues/1181/wire.spef"),
    )
    .unwrap();
    fs::write(
        case.0.join("limits.toml"),
        include_str!("../../../../tests/fixtures/issues/1181/metal.toml"),
    )
    .unwrap();
    let args = [
        "emir",
        "--parasitics",
        "wire.spef",
        "--pad",
        "b",
        "--limits",
        "limits.toml",
        "--solver",
        "amg",
    ];
    let feedback = ["--self-heating", "--rth-ambient", "800"];
    let one_way = ["--rth-wire", "800", "--tc1", "0.0039"];
    let report = |extra: &[&str], exit| case.report(&[&args[..], extra].concat(), exit);
    let cold = report(&feedback, 0);
    let cold = &cold["summary"]["self_heating"];
    assert!((cold["max_delta_t_k"].number() - 8. / (1. - 8. * 0.0039)).abs() < 1e-9);
    let hot = [&feedback[..], &["--tile-k", "100"]].concat();
    let expected = 100. + 8. * 1.39 / (1. - 8. * 0.0039);
    for extra in [&hot, &[&hot[..], &one_way].concat()] {
        let result = report(extra, 1);
        let s = &result["summary"];
        let h = &s["self_heating"];
        let segment = &s["segments"].array()[0];
        assert!((h["max_delta_t_k"].number() - expected).abs() < 1e-9);
        let peak = 100. + 1.39 * cold["peak_transient_delta_t_k"].number();
        assert!((h["peak_transient_delta_t_k"].number() - peak).abs() < 1e-9);
        assert_eq!(h["violators"].at(0), 0.);
        assert_eq!(segment["delta_t_k"].number(), h["max_delta_t_k"].number());
        if extra.contains(&"--rth-wire") {
            assert!((segment["one_way_delta_t_k"].number() - 111.12).abs() < 1e-10);
        }
        assert_eq!(segment["status"].string(), "FAIL");
        let hit = result["checks"]
            .array()
            .iter()
            .find(|c| c["name"].string() == "a/1.delta_t")
            .unwrap();
        assert_eq!(hit["unit"].string(), "K");
        assert_eq!(hit["value"].number(), segment["delta_t_k"].number());
    }
    report(&[&hot[..], &["--max-delta-t", "112"]].concat(), 0);
    let result = report(&[&one_way[..], &["--tile-k", "100"]].concat(), 0);
    assert!(
        (result["summary"]["segments"].array()[0]["delta_t_k"].number() - 111.12).abs() < 1e-10
    );
}
