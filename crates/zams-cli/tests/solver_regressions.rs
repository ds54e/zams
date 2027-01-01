//! Exercise the public deck reader, analysis and report at each worker count.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;

#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;

use cold_cli::Bench;

// Compare the complete streams, including round-trip numeric fields and signs of zero.
fn deterministic(b: &Bench, args: &[&str], exit: i32) -> (String, String) {
    let [one, four, eight] = [1, 4, 8].map(|workers| {
        let out = b
            .command(args)
            .arg("--threads")
            .arg(workers.to_string())
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(exit), "{args:?} {workers}T {out:?}");
        let mut stdout = String::from_utf8(out.stdout).unwrap();
        // Normalize only the declared worker count in JSON provenance.
        for key in ["threads", "thread_count"] {
            stdout = stdout.replacen(
                &format!(r#""{key}":{workers},"#),
                &format!(r#""{key}":1,"#),
                1,
            );
        }
        (stdout, String::from_utf8(out.stderr).unwrap())
    });
    assert_eq!(one, four);
    assert_eq!(one, eight);
    one
}

#[test]
fn bsim4_drain_tunnelling_ideality_and_temperature() {
    let b = Bench::new();
    let current = |params: &str| {
        b.deck(&format!(
            ".model mn nmos level=54 version=4.8 vth0=.5 k1=.53 k2=-.0186 {params}
Vd d 0 1.8
M1 d 0 0 0 mn l=150n w=1u ad=1p pd=3u"
        ));
        let (csv, _) = deterministic(
            &b,
            &[
                "dc", "case.sp", "--source", "Vd", "--start", "1.8", "--stop", "1.8", "--step",
                "1", "--probe", "i(Vd)",
            ],
            0,
        );
        csv.trim()
            .rsplit_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    let drain = current("jtsd=1e-3 njtsd=10");
    assert!((drain + 2.16342e-12).abs() < 5e-18);
    assert_eq!(drain.to_bits(), current("jtsd=1e-3 njts=10").to_bits());
    for (suffix, density) in [("", "1e-3"), ("sw", "1e-9"), ("swg", "1e-9")] {
        let base = format!("jts{suffix}d={density}");
        let at_temp = |params: &str| current(&format!("{base} {params}\n.temp 85"));
        let ideal = format!("njts{suffix}");
        let inherited = at_temp(&format!("{ideal}=10 t{ideal}=1"));
        let explicit = at_temp(&format!("{ideal}=20 {ideal}d=10 t{ideal}=0 t{ideal}d=1"));
        assert_eq!(explicit.to_bits(), inherited.to_bits());
        assert_ne!(
            explicit.to_bits(),
            at_temp(&format!("{ideal}d=10")).to_bits()
        );
    }
}

#[test]
fn pex_ports_counts_rl_voltage_controls_without_shorting_them() {
    let b = Bench::new();
    let run = |device: &str, exit| {
        b.deck(&format!(".subckt vr a b ctl\n{device}\n.ends\nV1 in 0 1\nVc c 0 1\nX1 in o c vr\nR2 o 0 1k\n.op"));
        let (out, err) = deterministic(
            &b,
            &["check", "--erc", "case.sp", "--rules", "pex_ports"],
            exit,
        );
        out + &err
    };
    for law in [
        "R1 a b R='1k*(1+v(ctl))'",
        "R1 a b '1k*(1+v(ctl))'",
        "L1 a b L='1u*(1+v(ctl,a))'",
    ] {
        let report = run(law, 0);
        assert!(report.contains("PASS disconnected_port") && report.contains("PASS isolated_rail"));
    }
    assert!(run("R1 a b 1k\nC1 ctl b 1p", 1).contains("disconnected_port(vr.ctl)"));
    assert!(run("R1 a b R='1k*(1+v(ctl,ctl.t2))'\nRtap a a.t1 1", 1).contains("FAIL isolated_rail"));
}

#[test]
fn passive_charge_closure_survives_measurement_and_fourier_replay() {
    let b = Bench::new();
    for (request, expected) in [
        (".meas tran m max v(top)", ".meas m = 5.00000000e-1"),
        (
            ".control\nrun\nmeas tran m max v(top)\n.endc",
            "5.00000000e-1",
        ),
        (".four 50meg v(top)", "h0(v(top)) = 2.25000000e-1"),
        (".four 50meg v(in)", "h0(v(in)) = 4.50000000e-1"),
    ] {
        b.deck(&format!("V1 in 0 PULSE(0 1 2n 1n 1n 8n 20n)\nC1 in top 1p\nC2 top 0 1p\n.tran 1n 20n\n.print tran v(top)\n{request}"));
        let (out, err) = deterministic(&b, &["case.sp"], 0);
        assert!(out.contains(expected), "{out} {err}");
        assert!(err.contains("passive charge closure at top"), "{err}");
        // The text summary rounds metrics to eight digits. Compare the
        // full-precision samples, trajectory hash and harmonics as well.
        let (report, _) = deterministic(&b, &["case.sp", "--json"], 0);
        let parsed = json::parse(&report);
        assert_eq!(
            parsed["resolved_policy"]["permanent_shunt_siemens"]
                .number()
                .to_bits(),
            0.0_f64.to_bits()
        );
        let runs = parsed["runs"].array();
        assert_eq!(
            runs[0]["table"]["rows"].array()[7].at(1).to_bits(),
            0.5_f64.to_bits()
        );
    }
    let (_, err) = deterministic(&b, &["case.sp", "--strict-dc-float"], 4);
    assert!(err.contains("no DC path to ground at top"));
}

#[test]
fn actimes_distinguishes_trap_rate_ripple_from_a_moving_input() {
    let b = Bench::new();
    for (law, real, imag) in [
        (
            "B1 c 0 v=v(a)+5n*ddt(v(a))\nR3 c 0 100",
            1.,
            std::f64::consts::PI / 10.,
        ),
        ("B1 a 0 i=1p*ddt(v(a))\nR1 a c 1k\nR2 c 0 1k", 0.5, 0.),
    ] {
        b.deck(&format!(
            "V1 a 0 ac 1 pulse(0 .8 3n 1n 1n 1 2)\n{law}\n.ac lin 1 10meg 10meg\n.tran 1n 3u"
        ));
        let run = |times: &str, exit| {
            deterministic(
                &b,
                &[
                    "sim",
                    "--netlist",
                    "case.sp",
                    "--probe",
                    "v(c)",
                    "--actimes",
                    times,
                ],
                exit,
            )
            .0
        };
        let output = run("0.1u,1u,2.9u", 0);
        assert_eq!(output.matches("reason_code=PASS").count(), 3);
        let mut rows = output.lines().filter_map(|line| line.strip_prefix("1e7,"));
        for _ in 0..3 {
            let (mag, phase) = rows.next().unwrap().split_once(',').unwrap();
            assert!((mag.parse::<f64>().unwrap() - imag.hypot(real)).abs() < 1e-14);
            assert!((phase.parse::<f64>().unwrap() - imag.atan2(real).to_degrees()).abs() < 1e-12);
        }
        assert!(run("3.5n", 5).contains("ACTIMES_UNSETTLED"));
    }
}

#[test]
fn series_kvl_accounts_for_rounded_high_voltage_terminals() {
    let b = Bench::new();
    let op = |deck: &str| {
        b.deck(deck);
        let (csv, _) = deterministic(&b, &["op", "case.sp"], 0);
        csv.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    for (supply, volts) in [("30k", 30000.), ("20k", 20000.), ("100k", 100000.)] {
        let v = op(&format!("V1 a 0 {supply}\nRw a b 1m\nRL b 0 100meg\n.op"));
        let current = volts / (1e8 + 1e-3);
        assert_eq!(v[0], volts);
        assert!((v[1] - (volts - current * 1e-3)).abs() <= volts.next_up() - volts);
        assert!((v[2] + current).abs() < 1e-17);
    }
    let v = op("V1 a 0 25k\nRw a b 10m\nD1 b c dm\n.model dm d(is=1e-14)\nRL c 0 1meg\n.op");
    assert!((v[1] - v[2] - 0.738).abs() < 0.002);
    assert!((v[0] - v[1] + v[3] * 0.01).abs() <= v[0].next_up() - v[0]);
    assert!((v[3] + v[2] / 1e6).abs() < 1e-11);
}

#[test]
fn directed_stb_is_invariant_to_a_weak_ground_tie() {
    let b = Bench::new();
    for (tie, stop) in [
        ("1k", "100meg"),
        ("10meg", "100meg"),
        ("100meg", "100meg"),
        ("1g", "100meg"),
        ("1g", "1meg"),
    ] {
        b.deck(&format!(
            "E1 x g g fb 1e5
R1 x y 1k
C1 y g 1.5915494u
E2 o g y g 1
Vp o o2 0
Ra o2 fb 9k
Rb fb g 1k
Rg g 0 {tie}
.stb vp dec 20 1 {stop}"
        ));
        let (csv, _) = deterministic(&b, &["stb", "case.sp"], 0);
        let mut crossing = false;
        for row in csv.lines().skip(1) {
            let fields: Vec<_> = row.split(',').collect();
            let x = fields[0].parse::<f64>().unwrap() * std::f64::consts::TAU * 1.5915494e-3;
            let mag = fields[3].parse::<f64>().unwrap();
            let phase = fields[4].parse::<f64>().unwrap();
            assert!((mag * x.hypot(1.) / 1e4 - 1.).abs() < 1e-8, "{tie} {row}");
            assert!((phase + x.atan().to_degrees()).abs() < 1e-6, "{tie} {row}");
            if !fields[5].is_empty() {
                assert!((fields[5].parse::<f64>().unwrap() - 1e6).abs() < 0.1);
                assert!((fields[6].parse::<f64>().unwrap() - 90.00572958).abs() < 1e-6);
                crossing = true;
            }
        }
        assert!(crossing || stop == "1meg");
    }
}

#[test]
fn self_heating_isolates_runaway_and_preserves_wire_currents() {
    use json::Json;
    let b = Bench::new();
    std::fs::write(b.0.join("grid.spef"), "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd 0\n*RES\n1 vdd n1 10 W=2u layer=M1\n2 vdd n2 10 W=2u layer=M1\n*END\n").unwrap();
    std::fs::write(
        b.0.join("limits.toml"),
        "[M1]\navg = \"1 mA/um\"\nrms = \"2 mA/um\"\npeak = \"5 mA/um\"\n",
    )
    .unwrap();
    for (loads, hot, runaway) in [
        (["1m", "200m"], 1, true),
        (["200m", "1m"], 0, true),
        (["1m", "150m"], 1, false),
    ] {
        b.deck(&format!(
            "Rpad vdd 0 0.001\nI1 n1 0 {}\nI2 n2 0 {}\n.tran 1n 100n",
            loads[0], loads[1]
        ));
        let (out, _) = deterministic(
            &b,
            &[
                "emir",
                "case.sp",
                "--spef",
                "grid.spef",
                "--pad",
                "vdd",
                "--limits",
                "limits.toml",
                "--solver",
                "amg",
                "--self-heating",
                "--rth-ambient",
                "1000",
            ],
            1,
        );
        let report = json::parse(&out);
        assert_eq!(report["status"].string(), "FAIL");
        let payload = &report["payload"];
        let heating = &payload["self_heating"];
        assert_eq!(heating["violators"].array().len(), 1);
        assert_eq!(heating["violators"].at(0), hot as f64);
        let segments = payload["segments"].array();
        let healthy = &segments[1 - hot];
        assert_eq!(healthy["status"].string(), "PASS");
        assert!((healthy["delta_t_k"].number() - 0.01 / (1. - 0.0039 * 0.01)).abs() < 1e-14);
        let bad = &segments[hot];
        assert_eq!(bad["status"].string(), "FAIL");
        if runaway {
            assert!(matches!(heating["converged"], Json::False));
            assert!(matches!(heating["max_delta_t_k"], Json::Null));
            assert!(matches!(bad["delta_t_k"], Json::Null));
            assert_eq!(
                bad["reason"].string(),
                format!("thermal runaway on vdd/{}", hot + 1)
            );
            assert!((bad["i_rms_a"].number() - 0.2).abs() < 1e-14);
        } else {
            assert!(matches!(heating["converged"], Json::True));
            assert!((bad["delta_t_k"].number() - 225. / (1. - 0.0039 * 225.)).abs() < 1e-9);
        }
    }
}
