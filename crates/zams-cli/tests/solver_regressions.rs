//! Exercise the public deck reader, analysis and report at each worker count.
#![forbid(unsafe_code)]

#[allow(dead_code)]
#[path = "support/cold_cli.rs"]
mod cold_cli;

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
