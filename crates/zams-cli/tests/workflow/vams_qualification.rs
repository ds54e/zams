use super::{fs, log_field, Fixture};

impl Fixture {
    // All numeric columns are printed with round-trip precision.
    fn identical_traces(&self, args: &[&str]) -> (String, String) {
        let (one, report) = self.repeatable(args);
        let eight = self.success(&[args, &["--threads", "8"]].concat());
        assert_eq!(one, eight);
        (one, report)
    }
}

#[test]
fn issue_2397_declared_event_indices_retain_the_failed_test_value() {
    let f = Fixture::new();
    fs::write(
        f.0.join("bench.sp"),
        "sample
Va a 0 0.7
Vc ck 0 PULSE(0 1 1u 1n 1n 0.4u 1u)
Rd d 0 1k
.tran 10n 2u
.meas tran vd find v(d) at=1.5u
.end",
    )
    .unwrap();
    for (event, body, value, expected) in [
        (
            "cross(V(ck)-0.5, 1)",
            "code = 0; r = V(a);
          for (i=5; i>=0; i=i-1)
            if (r >= (code + (1<<i))/64.0) code = code + (1<<i);",
            "code/64.0",
            0.6875,
        ),
        (
            "cross(V(ck)-0.5, 1)",
            "for(i=1; i<=4; i=i+1) code=code+1;",
            "code+i",
            9.,
        ),
        (
            "initial_step",
            "for(i=3; i<2; i=i+1) code=code+1;",
            "code+i",
            3.,
        ),
        (
            "initial_step",
            "for(i=4; i>0; i=i-2) code=code+i;",
            "code+i",
            6.,
        ),
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!(
                "module adc(inout electrical a, ck, d);
          integer i, code;
          real r;
          analog begin
            @(initial_step) code = 0;
            @({event}) begin {body} end
            V(d) <+ transition({value}, 0, 1n);
          end
        endmodule"
            ),
        )
        .unwrap();
        let (_, report) = f.identical_traces(&[
            "sim",
            "bench.sp",
            "--typed-vams",
            "load.vams",
            "--probe",
            "v(d)",
        ]);
        assert_eq!(
            log_field(&report, "vd = ").parse::<f64>().unwrap(),
            expected
        );
    }
}

#[test]
fn issue_2267_typed_domains_use_the_same_rails_at_validation_and_newton() {
    let f = Fixture::new();
    for (law, expected) in [
        ("V(a)/V(b)", 0.5),
        ("sqrt(V(b))", 2.),
        ("ln(V(b))", 4_f64.ln()),
    ] {
        fs::write(
            f.0.join("load.vams"),
            format!(
                "module law(inout electrical a,b,o);
        analog I(o) <+ -{law};
        endmodule"
            ),
        )
        .unwrap();
        let deck = |rail: &str, analysis: &str| {
            fs::write(
                f.0.join("bench.sp"),
                format!("typed domains\nVa a 0 2\nVb {rail}\nR1 o 0 1\n{analysis}\n.end"),
            )
            .unwrap()
        };
        for (cmd, analysis) in [
            ("dc", ".op"),
            ("sim", ".tran 1u 2u"),
            ("ac", ".ac lin 1 1k 1k"),
        ] {
            deck("b 0 DC 4 AC 1", analysis);
            let (trace, _) = f.identical_traces(&[
                cmd,
                "bench.sp",
                "--probe",
                "v(o)",
                "--typed-vams",
                "load.vams",
            ]);
            if cmd != "ac" {
                let v = trace
                    .lines()
                    .last()
                    .unwrap()
                    .rsplit(',')
                    .next()
                    .unwrap()
                    .parse::<f64>()
                    .unwrap();
                assert!((v - expected).abs() < 1e-14, "{trace}");
            }
        }
        deck("0 b 0", ".nodeset v(b)=1\n.op");
        let run = f.run(&[
            "dc",
            "bench.sp",
            "--probe",
            "v(o)",
            "--typed-vams",
            "load.vams",
        ]);
        assert!(!run.status.success(), "{run:?}");
    }
}

#[test]
fn issue_2348_only_synthetic_stop_requests_can_retry() {
    let f = Fixture::new();
    for (task, guard, limit) in [
        ("$finish", "V(p,n)", 0.9),
        ("$stop", "V(p,n)", 0.4),
        ("$finish", "abs(V(p,n))", 0.4),
    ] {
        if !f.compile_osdi(
            "dut",
            &format!(
                r#"`include "disciplines.vams"
module lim(p,n); inout p,n; electrical p,n;
  parameter real vmax=0.9;
  analog begin
    if ({guard} > vmax) {task};
    I(p,n) <+ V(p,n)/1k;
  end
endmodule"#
            ),
        ) {
            return;
        }
        let args = [
            "dc",
            "bench.sp",
            "--probe",
            "v(a),i(v1)",
            "--osdi",
            "dut.osdi",
        ];
        let deck = |v: f64| {
            fs::write(
                f.0.join("bench.sp"),
                format!("guard\nV1 a 0 {v}\nN1 a 0 m\n.model m lim vmax={limit}\n.end"),
            )
            .unwrap()
        };
        deck(0.3);
        let (csv, _) = f.identical_traces(&args);
        assert_eq!(csv.lines().nth(1), Some("0.3,-0.0003"));
        deck(0.95);
        let run = f.run(&args);
        assert!(
            !run.status.success() && String::from_utf8_lossy(&run.stderr).contains("EvalFailed"),
            "{run:?}"
        );
    }
}

#[test]
fn issue_2396_compile_advice_leads_to_a_loadable_clamp() {
    let f = Fixture::new();
    let write = |body: &str| {
        fs::write(
            f.0.join("load.vams"),
            format!(
                "module clamp(inout electrical a,o); parameter real vt=1, g=1m;
         analog begin {body} end endmodule"
            ),
        )
        .unwrap()
    };
    let args = ["compile", "load.vams"];
    for guard in ["", "@(cross(V(a,o)-vt,0)) ;", "@(above(V(a,o)-vt)) ;"] {
        write(&format!(
            "{guard} if (V(a,o)>vt) I(a,o) <+ g*(V(a,o)-vt); else I(a,o) <+ 0;"
        ));
        let run = f.run(&args);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(run.stdout.is_empty() && !run.status.success(), "{run:?}");
        assert!(
            err.contains("?:")
                && err.contains(if guard.is_empty() {
                    "VAMS-L001"
                } else {
                    "VAMS-OSDI002"
                }),
            "{err}"
        );
    }
    let Some(bin) = super::openvaf_compiler() else {
        return;
    };
    write("I(a,o) <+ (V(a,o)>vt) ? g*(V(a,o)-vt) : 0;");
    let lib = f.success(&[
        "compile",
        "load.vams",
        "--openvaf-bin",
        bin.to_str().unwrap(),
    ]);
    fs::write(f.0.join("bench.sp"),"clamp\nV1 a 0 3\nN1 a o mm\nR1 o 0 1k\n.model mm clamp_analog\n.tran 1n 10n\n.meas tran vo find v(o) at=10n\n.end").unwrap();
    let (_, report) =
        f.identical_traces(&["sim", "bench.sp", "--probe", "v(o)", "--osdi", lib.trim()]);
    assert_eq!(log_field(&report, "vo = ").parse::<f64>().unwrap(), 1.);
}

#[test]
fn issue_2247_power_pmos_tracks_parallel_devices_over_temperature() {
    let path = super::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !path.is_file() {
        eprintln!("optional BSIM4 library missing {}", path.display());
        return;
    }
    let f = Fixture::new();
    for (m, temp, model, series) in [
        (100, 85, "rsh=8", "nrd=0.03 nrs=0.03"),
        (120, 60, "rsh=8", "nrd=0.03 nrs=0.03"),
        (150, 85, "tnoimod=1", ""),
        (100, 27, "rsh=8", "nrd=0.03 nrs=0.03"),
    ] {
        let run = |parts| {
            let mut deck = format!("pass device\n.model p pmos level=54 version=4.8 vth0=-0.45 toxe=4e-9 {model}\nVin in 0 1.8\nVg g 0 1\n");
            for k in 1..=parts {
                deck.push_str(&format!("M{k} out g in in p w=10u l=0.18u m={} ad=2.5p as=2.5p pd=10.5u ps=10.5u {series}\n",m/parts));
            }
            deck.push_str(&format!("Rl out 0 50\n.temp {temp}\n.op\n.end"));
            fs::write(f.0.join("bench.sp"), deck).unwrap();
            let (csv, _) = f.identical_traces(&[
                "dc",
                "bench.sp",
                "--probe",
                "v(out)",
                "--osdi",
                path.to_str().unwrap(),
            ]);
            csv.lines().nth(1).unwrap().parse::<f64>().unwrap()
        };
        let single = run(1);
        assert!((single - run(2)).abs() < 1e-10);
        if m == 100 && temp == 85 {
            assert!((single - 0.764347).abs() < 5e-7);
        }
    }
}
