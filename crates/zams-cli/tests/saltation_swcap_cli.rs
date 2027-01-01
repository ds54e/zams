//! Compare the two CLI reverse passes against forward-only solves of the
//! original SPICE topology. Neither oracle imports an adjoint module.
#[path = "support/wave_a.rs"]
mod support;
use support::{
    json::{self, Json},
    Fixture,
};
use zams_solve::{parse_netlist, Config, Method, Simulator};

fn deterministic(f: &Fixture, options: &[&str]) -> Json {
    let [one, four, eight] = ["1", "4", "8"].map(|workers| {
        let mut args = vec!["swcap", "test.sp", "--json", "--threads", workers];
        args.extend(options);
        f.run(&args, 0)
    });
    assert_eq!(one, four);
    assert_eq!(one, eight);
    let doc = json::parse(&one);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["status"].string(), "COMPLETED");
    let rows = doc["summary"]["sensitivities"].array();
    assert!(!rows.is_empty());
    for r in rows {
        assert_eq!(
            r["score"].number(),
            (r["nominal"].number() * r["derivative"].number()).abs()
        );
    }
    assert!(rows
        .windows(2)
        .all(|p| p[0]["score"].number() >= p[1]["score"].number()));
    doc
}

fn row<'a>(summary: &'a Json, name: &str) -> &'a Json {
    summary["sensitivities"]
        .array()
        .iter()
        .find(|r| r["parameter"].string().eq_ignore_ascii_case(name))
        .unwrap()
}

fn relative(name: &str, value: f64, expected: f64, tolerance: f64) {
    let error = ((value - expected) / expected).abs();
    assert!(
        error <= tolerance,
        "{name} observed={value:e} expected={expected:e} relative={error:e}"
    );
}

fn certify(name: &str, gradient: f64, plus: f64, minus: f64, h: f64) {
    let fd = (plus - minus) / (2. * h);
    println!(
        "{name} adjoint={gradient:.12e} FD={fd:.12e} relative={:.3e}",
        ((gradient - fd) / fd).abs()
    );
    relative(name, gradient, fd, 1e-3);
}

const CONTACT: [f64; 5] = [120., 8000., 0.47, 0.094, 3e-9];

fn contact([ron, roff, vt, vh, cap]: [f64; 5]) -> String {
    format!(
        "* Floating charge at a branch-form switch
Vin in 0 1.8
Vctrl ctrl 0 PWL(0 0 1u 1 2u 0)
R1 out 0 1k
C1 out plate {cap:e}
R2 plate 0 1k
S1 in plate ctrl 0 contact
.model contact SW(ron={ron:e} roff={roff:e} vt={vt:e} vh={vh:e})
.option switch=branch
.tran 25n 1.853u
.end
"
    )
}

// Rebuild and re-localize all crossings for every perturbation.
fn forward_voltage(text: &str, step: f64, stop: f64, dc: bool) -> f64 {
    let circuit = parse_netlist(text.split_once(".tran").unwrap().0).unwrap();
    let config = Config {
        adaptive: false,
        initial_step: step,
        max_step: step,
        atol: 1e-11,
        rtol: 1e-10,
        ..Config::default()
    };
    let out = circuit.node("out").unwrap();
    let mut sim = Simulator::new(circuit, config, vec![], dc).unwrap();
    sim.advance(stop).unwrap();
    sim.voltage(out)
}

#[test]
fn switch_on_a_step_boundary_keeps_the_ramp_slew() {
    for h in [20, 10, 4, 1, 40, 19] {
        let f = Fixture::new(&format!(
            "* The 2.1 V threshold is reached at 840 ns
V1 in 0 pwl(0 0 2u 5)
S1 in a in 0 sw
.model sw sw(ron=100 roff=10meg vt=2 vh=0.1)
R1 a out 1k
C1 out 0 1n
R2 out 0 5k
.tran {h}n 2u
.end"
        ));
        let derivative = |objective| {
            let doc = deterministic(&f, &["--objective", objective, "--param", "s1.vt"]);
            row(&doc["summary"], "s1.vt")["derivative"].number()
        };
        relative("event", derivative("event:1"), 2e-6 / 5., 1e-12);
        // Central difference of the transient at vt = 2 +/- 13 mV.
        relative("voltage", derivative("v(out)"), -0.21090, 1e-3);
    }
}

#[test]
fn switched_transient_moves_landings_and_preserves_charge() {
    let forward_contact = |p| forward_voltage(&contact(p), 25e-9, 1.853e-6, true);
    let f = Fixture::new(&contact(CONTACT));
    let doc = deterministic(&f, &[]);
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "saltation");
    relative(
        "terminal",
        s["nominal"].number(),
        forward_contact(CONTACT),
        1e-10,
    );
    assert_eq!(s["event_count"].number(), 2.);
    let events = s["events"].array();
    assert_eq!(events.len(), 2);
    for (event, time) in events.iter().zip([0.564e-6, 1.624e-6]) {
        assert!(event["switch"].string().eq_ignore_ascii_case("S1"));
        relative("landing", event["time"].number(), time, 1e-10);
    }
    assert!(matches!(events[0]["on"], Json::True));
    assert!(matches!(events[1]["on"], Json::False));
    for (i, name) in ["S1.ron", "S1.roff", "S1.vt", "S1.vh", "C1"]
        .into_iter()
        .enumerate()
    {
        let g = row(s, name);
        relative(name, g["nominal"].number(), CONTACT[i], 1e-14);
        let h = CONTACT[i] * 1e-5;
        let [plus, minus] = [h, -h].map(|d| {
            let mut p = CONTACT;
            p[i] += d;
            forward_contact(p)
        });
        certify(name, g["derivative"].number(), plus, minus, h);
    }
    let text = f.run(&["swcap", "test.sp", "--mode", "saltation"], 0);
    assert!(
        text.contains("v(out)")
            && text.contains("2 switching events")
            && text.contains("ON")
            && text.contains("OFF")
    );
}

#[test]
fn charge_startup_ignores_nodeset_guesses() {
    let deck = "switched RC
V1 in 0 1
Vg g 0 PULSE(0 1 0.3u 10.3n 10.7n 0.3u 1u)
R1 in out 1k
C1 out 0 1n
S1 out a g 0 sw
Ra a 0 1k
.model sw sw vt=0.5 vh=0.1377 ron=1 roff=1g
.tran 1n 1u
.end";
    let run = |text: &str| {
        Fixture::new(text).run(
            &["swcap", "test.sp", "--startup", "charge", "--param", "R1"],
            0,
        )
    };
    let plain = run(deck);
    assert_eq!(
        run(&deck.replace(".tran", ".nodeset v(out)=0.9\n.tran")),
        plain
    );
    assert_ne!(run(&deck.replace(".tran", ".ic v(out)=0.9\n.tran")), plain);
}

#[test]
fn current_feedback_buck_moves_events_with_inductance_and_threshold() {
    // The sensed current must start from the inductor IC. This converter
    // has no settled DC contact state.
    let buck = |[l, vt]: [f64; 2]| {
        format!(
            "* Peak current feedback
Vin in 0 8
S1 in sw 0 sense 0.35 1meg {vt:e} 0.03
L1 sw mid {l:e} ic=0.65
Vsense mid out 0
H1 sense 0 Vsense 0.1
D1 0 sw 1e-10 0.026
Rload out 0 3
Cfilt out 0 10u
.ic v(out)=2
.option method=trbdf2 switch=branch reltol=1e-12 vntol=1e-13 abstol=1e-14
.tran 40n 18.45u
.end
"
        )
    };
    let point = [10e-6, -0.1];
    let f = Fixture::new(&buck(point));
    let doc = deterministic(&f, &["--startup", "charge"]);
    let s = &doc["summary"];
    assert_eq!(s["event_count"].number(), 11.);
    let forward = |p| forward_voltage(&buck(p), 40e-9, 18.45e-6, false);
    relative("buck output", s["nominal"].number(), forward(point), 1e-10);
    for (i, axis) in ["L1", "S1.vt"].into_iter().enumerate() {
        let h = point[i].abs() * 1e-5;
        let [plus, minus] = [h, -h].map(|d| {
            let mut p = point;
            p[i] += d;
            forward(p)
        });
        certify(axis, row(s, axis)["derivative"].number(), plus, minus, h);
    }
}

#[test]
fn event_time_and_duty_have_distinct_seeds() {
    let f = Fixture::new(&contact(CONTACT));
    for (objective, value, slope) in [
        ("event:2", 1.624e-6, -1e-6),
        ("duty:S1", 1.06 / 1.853, -2. / 1.853),
    ] {
        let doc = deterministic(
            &f,
            &[
                "--objective",
                objective,
                "--param",
                "S1.vt,C1",
                "--param",
                "S1.vh",
            ],
        );
        let s = &doc["summary"];
        assert_eq!(s["sensitivities"].array().len(), 3);
        relative(objective, s["nominal"].number(), value, 1e-10);
        relative(
            objective,
            row(s, "S1.vt")["derivative"].number(),
            slope,
            1e-10,
        );
    }
}

#[test]
fn duty_clips_on_time_and_event_derivatives_at_tran_start() {
    let deck = "delayed clock
V1 in 0 1
Vc c 0 PULSE(0 1 2.0003u 10.7n 10.9n 489.3n 1u)
R1 in a 1k
S1 a out c 0 sm
.model sm sw(ron=100 roff=1meg vt=.5 vh=.1)
R2 out 0 10k
C1 out 0 10p
.tran 3n 6u 3u
.end";
    let args = ["--objective", "duty:S1", "--param", "S1.vt"];
    let result = deterministic(&Fixture::new(deck), &args);
    let s = &result["summary"];
    // The first pulse contributes no area or direct event seed. Each
    // recorded pulse lasts 500.12 ns and changes by -21.6 ns/V.
    assert_eq!(s["event_count"].number(), 8.);
    relative("duty", s["nominal"].number(), 0.50012, 1e-10);
    relative(
        "slope",
        row(s, "S1.vt")["derivative"].number(),
        -0.0216,
        1e-10,
    );

    // TSTART lies inside the single on interval [0.564, 1.624] us.
    // Only the falling edge moves the clipped area.
    let clipped = contact(CONTACT).replace("1.853u", "1.853u 1u");
    let result = deterministic(&Fixture::new(&clipped), &args);
    let s = &result["summary"];
    relative("partial duty", s["nominal"].number(), 0.624 / 0.853, 1e-10);
    relative(
        "partial slope",
        row(s, "S1.vt")["derivative"].number(),
        -1. / 0.853,
        1e-10,
    );

    let boundary = contact(CONTACT).replace("1.853u", "1.853u 0.564u");
    rejected(&boundary, &args, 5, "ambiguous");
}

const STAGE: [f64; 6] = [0.54e-12, 0.85e-12, 0.92e-12, 10e-6, 6e-6, 0.8];
const SPANS: [f64; 7] = [0., 100e-12, 1.5e-9, 1.6e-9, 1.8e-9, 1.9e-9, 2.8e-9];

fn stage([cs, cf, cl, wn, wp, ratio]: [f64; 6]) -> String {
    format!(
        "* CMOS track, hold and transfer
Vin source 0 0.63
Vdd rail 0 1.8
Vcm mid 0 0.9
Vtr sample 0 PWL(0 0 100p 1.7 1.5n 1.7 1.6n 0)
Vbr sample_b 0 PWL(0 1.8 100p 0.1 1.5n 0.1 1.6n 1.8)
Vx share 0 PWL(0 0 1.8n 0 1.9n 1.7)
Vbx share_b 0 PWL(0 1.8 1.8n 1.8 1.9n 0.1)
Rtrack source tap 400
Csample flying 0 {cs:e}
Cfb neg out {cf:e}
Coutput out 0 {cl:e}
Edrv drive mid mid neg 25
Rdriver drive out 1600
.model ns nmos (level=1 vto=0.36 kp=150u lambda=0.08 cox=5m cgso=2.4e-10 cgdo=3.2e-10 is=0 gmin=0)
.model ps pmos (level=1 vto=-0.41 kp=80u lambda=0.11 cox=5m cgso=2.4e-10 cgdo=3.2e-10 is=0 gmin=0)
Mn1 flying sample tap 0 ns w={wn:e} l=0.52u
Mp1 flying sample_b tap rail ps w={wp:e} l=0.55u
Mn2 flying share neg 0 ns w={:e} l=0.52u
Mp2 flying share_b neg rail ps w={:e} l=0.55u
.ic v(tap)=0.63 v(flying)=0.9 v(neg)=0.9 v(out)=0.9
.options method=be reltol=1e-12 vntol=1e-13 abstol=1e-14
.tran 10p 2.8n
.end
",
        wn * ratio,
        wp * ratio
    )
}

// The ordinary simulator solves the original E-controlled source, its
// branch current and all seven voltage sources on the same phase mesh.
fn forward_stage(point: [f64; 6]) -> [f64; 6] {
    let circuit = parse_netlist(&stage(point)).unwrap();
    let (cap, out) = (
        circuit.node("flying").unwrap(),
        circuit.node("out").unwrap(),
    );
    let config = Config {
        adaptive: false,
        method: Method::BackwardEuler,
        initial_step: 1e-9,
        max_step: 1e-9,
        rtol: 1e-12,
        atol: 1e-13,
        ..Config::default()
    };
    let mut sim = Simulator::new(circuit, config, vec![], true).unwrap();
    let mut sample = 0.;
    let mut held = 0.;
    for (span, &[a, b]) in SPANS.array_windows().enumerate() {
        for k in 1..=8 {
            let t = if k == 8 {
                b
            } else {
                a + (b - a) * k as f64 / 8.
            };
            sim.advance(t).unwrap();
        }
        match span {
            1 => sample = sim.voltage(cap),
            3 => held = sim.voltage(cap),
            _ => (),
        }
    }
    let y = sim.voltage(out);
    let gain = (y - 0.9) / (0.63 - 0.9);
    [
        sample - 0.63,
        held - sample,
        y,
        -gain * point[1] / point[0] - 1.,
        gain,
        point[2] * (y - 0.9),
    ]
}

#[test]
fn default_mesh_resolves_small_positive_gain_error() {
    let fixture = Fixture::new("inverting CMOS switched-capacitor stage
Vin vi 0 0.61
Vdd vdd 0 1.8
Vcm cm 0 0.9
Rin vi in 350
.model n nmos(level=1 vto=0.36 kp=0.00015 lambda=0.08 cox=0.005 cgdo=3.2e-10 cgso=2.4e-10 is=0 gmin=0)
.model p pmos(level=1 vto=-0.41 kp=8e-05 lambda=0.11 cox=0.005 cgdo=3.2e-10 cgso=2.4e-10 is=0 gmin=0)
M1 cap g1 in 0 n w=1.2e-05 l=5.2e-07
M2 cap b1 in vdd p w=6e-06 l=5.5e-07
M3 cap g2 sum 0 n w=1.02e-05 l=5.2e-07
M4 cap b2 sum vdd p w=5.1e-06 l=5.5e-07
Cs cap 0 5e-13
Cf sum out 7.8e-13
Cl out 0 9e-13
Eamp d cm cm sum 30
Rout d out 2000
Vg1 g1 0 PWL(0 0 1e-10 1.7 2e-08 1.7 2.01e-08 0)
Vb1 b1 0 PWL(0 1.8 1e-10 0.1 2e-08 0.1 2.01e-08 1.8)
Vg2 g2 0 PWL(0 0 2.03e-08 0 2.04e-08 1.7)
Vb2 b2 0 PWL(0 1.8 2.03e-08 1.8 2.04e-08 0.1)
.ic v(in)=0.61 v(cap)=0.9 v(sum)=0.9 v(out)=0.9
.tran 1p 6e-08
.end
");
    let run = |extra: &[&str]| {
        let options = [
            "swcap", "test.sp", "--mode", "swcap", "--param", "Cs", "--json",
        ];
        json::parse(&fixture.run(&[&options[..], extra].concat(), 0))
    };
    let default = run(&[]);
    let s = &default["summary"];
    // Independent transient with 20 ps TMAX and reltol=1e-6 gives
    // (Vout - 0.9) / 0.29 / (5 / 7.8) - 1 ≈ +1.13e-3.
    relative(
        "gain_error",
        s["metrics"]["gain_error"].number(),
        1.13e-3,
        0.005,
    );
    assert_eq!(
        s["reverse_solves"].number(),
        12. * s["steps_per_span"].number()
    );
    let coarse = run(&["--steps-per-span", "16"]);
    assert_eq!(coarse["summary"]["steps_per_span"].number(), 16.);
    assert!(coarse["summary"]["metrics"]["gain_error"].number() < 0.);
}

#[test]
fn mos_charge_transfer_matches_full_spice_finite_differences() {
    let f = Fixture::new(&stage(STAGE));
    let doc = deterministic(
        &f,
        &[
            "--mode",
            "swcap",
            "--steps-per-span",
            "8",
            "--objective",
            "q_load",
        ],
    );
    let s = &doc["summary"];
    assert_eq!(s["mode"].string(), "swcap");
    assert_eq!(s["reverse_solves"].number(), 96.);
    assert_eq!(s["sha256"].string().len(), 64);
    let names = [
        "v_track_err",
        "v_pedestal",
        "v_out_transfer",
        "gain_error",
        "gain",
        "q_load",
    ];
    let oracle = forward_stage(STAGE);
    for (name, value) in names.into_iter().zip(oracle) {
        relative(name, s["metrics"][name].number(), value, 1e-8);
    }
    assert_eq!(s["nominal"].number(), s["metrics"]["q_load"].number());
    for (i, name) in ["Cs", "Cf", "Cload", "Wn", "Wp", "TransferRatio"]
        .into_iter()
        .enumerate()
    {
        let g = row(s, name);
        relative(name, g["nominal"].number(), STAGE[i], 1e-14);
        assert_eq!(
            g["derivative"].number(),
            g["derivatives"]["q_load"].number()
        );
        let h = STAGE[i] * 1e-5;
        let [plus, minus] = [h, -h].map(|d| {
            let mut p = STAGE;
            p[i] += d;
            forward_stage(p)
        });
        for (k, metric) in names.into_iter().enumerate() {
            if k < 2 && matches!(name, "Cf" | "Cload") {
                // The two output capacitors are isolated during acquisition.
                // Transfer gate overlap still depends on TransferRatio.
                assert_eq!(g["derivatives"][metric].number(), 0.);
                assert!((plus[k] - minus[k]).abs() < 1e-12);
                continue;
            }
            certify(
                &format!("{name} {metric}"),
                g["derivatives"][metric].number(),
                plus[k],
                minus[k],
                h,
            );
        }
    }
    let text = f.run(
        &[
            "swcap",
            "--netlist",
            "test.sp",
            "--mode",
            "swcap",
            "--param",
            "Cs,TransferRatio",
        ],
        0,
    );
    assert!(
        text.contains("gain_error")
            && text.contains("TransferRatio")
            && text.contains("v_out_transfer")
    );
}

fn rejected(text: &str, options: &[&str], code: i32, reason: &str) {
    let mut args = vec!["swcap", "test.sp", "--json"];
    args.extend(options);
    let response = Fixture::new(text).run(&args, code);
    let doc = json::parse(&response);
    assert_eq!(doc["exit_code"].number(), f64::from(code));
    assert!(!response.contains("sensitivities") && !response.contains("INTERNAL"));
    assert!(
        doc["diagnostics"].array()[0]["message"]
            .string()
            .contains(reason),
        "{response}"
    );
}

#[test]
fn unresolved_landings_never_publish_gradients() {
    let relaxation = |vh| {
        format!(
            "* Relaxation oscillator
Vdd supply 0 1.2
R1 supply out 1200
C1 out 0 1n
S1 out 0 out 0 360 2meg 0.6 {vh}
.ic v(out)=0.32
.tran 12n 1u
.end
"
        )
    };
    let deck = contact(CONTACT);
    let grazing = contact([120., 8000., 0.5, 0.125, 3e-9]).replace("PWL(0 0 1u 1 2u 0)", "0.625");
    let simultaneous = deck.replace("S1 in", "S2 in plate ctrl 0 contact\nS1 in");
    rejected(&grazing, &[], 5, "grazing");
    rejected(&relaxation(0.), &[], 5, "sliding");
    rejected(&relaxation(1e-13), &[], 5, "chattering");
    rejected(&simultaneous, &[], 5, "ambiguous");
    rejected(&deck, &["--eps-grazing", "2meg"], 5, "grazing");
}

#[test]
fn swcap_rejects_global_shunts_outside_the_stage() {
    for option in ["rshunt=100k", "cshunt=20f"] {
        let deck = stage(STAGE).replace("method=be", &format!("method=be {option}"));
        rejected(&deck, &["--mode", "swcap", "--param", "Cs"], 3, "shunt");
    }
}

#[test]
fn swcap_requires_complete_precharge() {
    let deck = stage(STAGE);
    let ic = deck.lines().find(|line| line.starts_with(".ic ")).unwrap();
    let bench = support::Bench::new();
    for omitted in [
        ic,
        "v(tap)=0.63",
        "v(flying)=0.9",
        "v(neg)=0.9",
        "v(out)=0.9",
    ] {
        let modified = deck.replace(omitted, "");
        bench.put("test.sp", &modified);
        let output = bench.run(&["swcap", "test.sp", "--mode", "swcap"], 3);
        let err = String::from_utf8_lossy(&output.stderr);
        assert!(err.contains("initial"), "omitted {omitted:?}, got {err}");
        rejected(&modified, &["--mode", "swcap"], 3, "initial");
    }
}

#[test]
fn invalid_options_decks_and_unmodeled_devices_fail_closed() {
    let hard = contact(CONTACT);
    for (args, reason) in [
        (&["--threads", "0"][..], "--threads"),
        (&["--mode", "other"], "--mode"),
        (&["--param", "C1,c1"], "repeated"),
        (&["--eps-grazing", "NaN"], "finite"),
        (&["--steps-per-span", "4"], "--mode swcap"),
        (&["--mode", "swcap", "--startup", "dc"], "--mode saltation"),
        (&["--mode", "swcap", "--param", "S1.ron"], "parameter"),
        (
            &["--mode", "swcap", "--steps-per-span", "0"],
            "--steps-per-span",
        ),
    ] {
        rejected(&hard, args, 2, reason);
    }
    rejected(&hard, &["--objective", "event:0"], 3, "starting at 1");
    rejected(
        &hard,
        &["--param", "S1.missing"],
        4,
        "unknown switch parameter",
    );
    rejected(&hard.replace(".tran 25n 1.853u", ""), &[], 3, ".tran");
    rejected(
        &hard.replace(".tran 25n 1.853u", ".tran 25n 1.853u uic"),
        &[],
        3,
        "UIC",
    );
    let s = stage(STAGE);
    let mode = ["--mode", "swcap"];
    for (modified, reason) in [
        (
            s.replace("1.8n", "1.55n").replace("1.9n", "1.65n"),
            "overlapping clocks",
        ),
        (s.replace("1.9n 0.1", "1.9n 0.3"), "complementary"),
        (
            s.replace("Cfb neg out", "Cfb neg rail"),
            "feedback capacitor",
        ),
        (s.replace("Vcm mid 0 0.9", "Vcm mid 0 0.7"), "Vcm"),
        (s.replace("gmin=0", "gmin=1p"), "gmin=0"),
        (s.replace("v(tap)=0.63", "v(tap)=0.9"), "initial voltage"),
        (
            s.replace("v(flying)=0.9", "v(flying)=0.4"),
            "initial voltage",
        ),
        (s.replace("v(neg)=0.9", "v(neg)=0.4"), "initial voltage"),
        (s.replace("v(out)=0.9", "v(out)=0.4"), "initial voltage"),
        (
            s.replace("v(out)=0.9", "v(rail)=0.9"),
            "unsupported initial",
        ),
        (
            s.replace(".end", "Cextra out tap 5f\n.end"),
            "unexpected device",
        ),
    ] {
        rejected(&modified, &mode, 3, reason);
    }
}

#[test]
fn pulsed_norton_stage_and_parameter_overrides_follow_the_deck() {
    let text = stage(STAGE)
        .replace(
            "PWL(0 0 100p 1.7 1.5n 1.7 1.6n 0)",
            "PULSE(0 1.7 0 100p 100p 1.4n 5n)",
        )
        .replace(
            "PWL(0 1.8 100p 0.1 1.5n 0.1 1.6n 1.8)",
            "PULSE(1.8 0.1 0 100p 100p 1.4n 5n)",
        )
        .replace("Edrv drive mid mid neg 25", "Gdrv out mid neg mid 0.015625")
        .replace("Rdriver drive out", "Rdriver mid out")
        .replace(
            "Csample flying 0 5.4e-13",
            ".param storage=0.31p\nCsample flying 0 {storage}",
        );
    let f = Fixture::new(&text);
    let doc = deterministic(
        &f,
        &[
            "--mode",
            "swcap",
            "--set",
            "storage=540f",
            "--steps-per-span",
            "8",
            "--param",
            "Cs,Gain,SampleTime,TransferRatio",
        ],
    );
    let s = &doc["summary"];
    relative(
        "Norton amplifier",
        s["nominal"].number(),
        forward_stage(STAGE)[2],
        1e-10,
    );
    for (axis, value) in [
        ("Cs", STAGE[0]),
        ("Gain", 25.),
        ("SampleTime", 1.5e-9),
        ("TransferRatio", STAGE[5]),
    ] {
        relative(axis, row(s, axis)["nominal"].number(), value, 1e-13);
    }
    let dummy = text.replace(".ic ", "Mdn flying sample_b flying 0 ns w=5u l=0.52u\nMdp flying sample flying rail ps w=3u l=0.55u\n.ic ");
    let doc = deterministic(
        &Fixture::new(&dummy),
        &[
            "--mode",
            "swcap",
            "--param",
            "Cs,DummyRatio",
            "--objective",
            "v_pedestal",
        ],
    );
    let s = &doc["summary"];
    relative(
        "default Cs",
        row(s, "Cs")["nominal"].number(),
        0.31e-12,
        1e-13,
    );
    assert_eq!(row(s, "DummyRatio")["nominal"].number(), 0.5);
    assert_ne!(row(s, "DummyRatio")["derivative"].number(), 0.);
}
