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
    for (task, guard, limit, drive, expected) in [
        ("$finish", "V(p,n)", 0.9, 0.3, "0.3,-0.0003"),
        ("$stop", "V(p,n)", 0.4, 0.3, "0.3,-0.0003"),
        ("$finish", "abs(V(p,n))", 0.4, 0.3, "0.3,-0.0003"),
        ("$finish", "abs(V(p,n))", 0.01, 0.001, "0.001,-0.000001"),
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
        deck(drive);
        let (csv, _) = f.identical_traces(&args);
        assert_eq!(csv.lines().nth(1), Some(expected));
        deck(if limit == 0.01 { 0.011 } else { 0.95 });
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

#[test]
fn issue_2373_coupled_shunts_match_explicit_storage() {
    let f = Fixture::new();
    let compare = |ports: &str, nodes: &str, law: &str, pins: &str, reference: &str| {
        if !f.compile_osdi(
            "dut",
            &format!(
                r#"`include "disciplines.vams"
module ampx({ports}); inout {ports}; electrical {nodes};
analog begin
{law}
end
endmodule"#
            ),
        ) {
            return None;
        }
        let write = |circuit: &str| {
            fs::write(
                f.0.join("bench.sp"),
                format!(
            "coupled storage\nV1 p 0 dc 0 ac 1\n{circuit}\nCL o 0 1p\n.ac lin 1 100meg 100meg\n.end"
        ),
            )
            .unwrap()
        };
        write(&format!("N1 {pins} mm\n.model mm ampx"));
        let args = ["ac", "bench.sp", "--probe", "v(o)"];
        let (actual, _) = f.identical_traces(&[&args[..], &["--osdi", "dut.osdi"]].concat());
        write(reference);
        let expected = f.success(&args);
        let fields = |s: &str| {
            s.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let row = fields(&actual);
        for (x, y) in row.iter().zip(fields(&expected)) {
            assert!((x - y).abs() < 1e-11, "{actual} vs {expected}");
        }
        Some(row[3])
    };
    let Some(gain) = compare(
        "p,n,o",
        "p,n,o,x",
        "I(x) <+ 1m*V(p,n) + V(x)/100k + 0.1p*ddt(V(x));
         I(o) <+ 5m*V(x) + V(o)/10k;
         I(x,o) <+ 1p*ddt(V(x,o));",
        "p 0 o",
        "G1 x 0 p 0 1m\nR1 x 0 100k\nCP x 0 0.1p\nG2 o 0 x 0 5m\nR2 o 0 10k\nCC x o 1p",
    ) else {
        return;
    };
    assert!((gain - 1.546869211296575).abs() < 1e-12);
    for capacitors in [
        "I(a)<+1.5p*ddt(V(a)); I(b)<+1.5p*ddt(V(b)); I(a,b)<+0.5p*ddt(V(a,b));",
        "I(a)<+2p*ddt(V(a))-0.5p*ddt(V(b)); I(b)<+2p*ddt(V(b))-0.5p*ddt(V(a));",
    ] {
        compare(
            "a,b",
            "a,b",
            &format!("I(b)<+V(b)/1k; {capacitors}"),
            "p o",
            "Ca p 0 1.5p\nCb o 0 1.5p\nCc p o 0.5p\nRb o 0 1k",
        )
        .unwrap();
    }
    compare(
        "g,s",
        "g,s,q",
        "I(q)<+ddt(V(q))+(V(q)-V(g,s))/1n;
       I(g,s)<+ddt(1p*V(q))+V(g,s)/1k;",
        "p o",
        "R1 p o 1k\nR2 p x 1k\nC2 x o 1p",
    )
    .unwrap();
}

#[test]
fn issue_2249_shared_and_modulated_noise_keep_their_transfer_and_power() {
    let Some(bin) = super::openvaf_compiler() else {
        return;
    };
    let f = Fixture::new();
    // Two 1k resistors see transimpedances of 2500 and 500 ohms.
    let thermal = 4. * 1.380649e-23 * 300.15 / 1000. * (2500. * 2500. + 500. * 500.);
    for (law, extra) in [
        (
            r#"w=white_noise(1e-18,"w"); I(g)<+w; I(d)<+w;"#,
            2000. * 2000. * 1e-18,
        ),
        (
            r#"I(d)<+sqrt(2*`P_Q*1e-2*abs(V(g)))*white_noise(1.0,"s");"#,
            500. * 500. * 2. * 1.602176462e-19 * 1e-2 * 0.05,
        ),
        (
            r#"I(d)<+V(g)*flicker_noise(1e-16,1,"f");"#,
            500. * 500. * 0.05 * 0.05 * 1e-16 / 1000.,
        ),
    ] {
        let source = format!(
            r#"`include "constants.vams"
`include "disciplines.vams"
module amp(g,d); inout g,d; electrical g,d; real w;
analog begin
  I(g)<+1e-3*V(g);
  I(d)<+1e-3*V(d)+1e-2*V(g);
  {law}
end
endmodule"#
        );
        assert!(f.compile_osdi("dut", &source));
        let lib = f.success(&["compile", "dut.va", "--openvaf-bin", bin.to_str().unwrap()]);
        for (model, path) in [("amp", "dut.osdi"), ("amp_analog", lib.trim())] {
            let deck = |analysis: &str| {
                fs::write(f.0.join("bench.sp"),format!(
                "noise\n.model mm {model}\nV1 x 0 DC 0.1 AC 1\nRg x g 1k\nN1 g d mm\nRd d 0 1k\n{analysis}\n.end"
            )).unwrap()
            };
            deck(".op");
            let (dc, _) =
                f.identical_traces(&["dc", "bench.sp", "--probe", "v(d)", "--osdi", path]);
            assert_eq!(dc.lines().nth(1), Some("-0.25"));
            deck(".noise v(d) V1 lin 1 1k 1k");
            let args = ["noise", "bench.sp", "--osdi", path];
            // OpenVAF builds that drop the source provide no recoverable
            // power. Never report just the resistors for those binaries.
            if model == "amp" {
                let run = f.run(&args);
                if !run.status.success() {
                    assert!(
                        String::from_utf8_lossy(&run.stderr).contains("without source power"),
                        "{run:?}"
                    );
                    continue;
                }
            }
            let (noise, _) = f.identical_traces(&args);
            let psd = noise
                .lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap();
            assert!(
                (psd - thermal - extra).abs() < 1e-9 * (thermal + extra),
                "{law} {psd:e} vs {:e}",
                thermal + extra
            );
        }
    }
}

#[test]
fn issue_2373_tied_coupled_shunts_match_three_picofarads() {
    check_tied_shunts("a,b", "", "N1 x x mm", "C1 x 0 3p", 0.);
}

#[test]
fn issue_2373_tied_diagonal_and_coupled_shunts_match_four_picofarads() {
    check_tied_shunts(
        "a,b,c",
        "I(c) <+ 1p*ddt(V(c));",
        "N1 x x x mm",
        "C1 x 0 4p",
        0.,
    );
}

#[test]
fn issue_2373_tied_cubic_charge_uses_differential_capacitance() {
    // At 50 mV the isolated plate adds 1 + 3 * 0.05^2 pF.
    check_tied_shunts(
        "a,b,c",
        "I(c) <+ ddt(1p*(V(c) + V(c)*V(c)*V(c)));",
        "N1 x x x mm",
        "C1 x 0 4.0075p",
        0.05,
    );
}

fn check_tied_shunts(ports: &str, diagonal: &str, instance: &str, reference: &str, bias: f64) {
    let f = Fixture::new();
    for extra in ["", "I(a) <+ 0.1p*ddt(V(b));"] {
        if !f.compile_osdi(
            "dut",
            &format!(
                r#"`include "disciplines.vams"
module caps({ports}); inout {ports}; electrical {ports};
analog begin
  I(a) <+ 1.5p*ddt(V(a));
  I(b) <+ 1.5p*ddt(V(b));
  I(a,b) <+ 0.5p*ddt(V(a,b));
  {diagonal}
  {extra}
end
endmodule"#
            ),
        ) {
            return;
        }
        let write = |load: &str| {
            fs::write(
                f.0.join("bench.sp"),
                format!("tied pins\nV1 p 0 dc {bias} ac 1\nR1 p x 1k\n{load}\n.ac lin 1 100meg 100meg\n.end"),
            )
            .unwrap()
        };
        write(&format!("{instance}\n.model mm caps"));
        let args = ["ac", "bench.sp", "--probe", "v(x)", "--osdi", "dut.osdi"];
        if !extra.is_empty() {
            let run = f.run(&args);
            assert!(
                !run.status.success()
                    && String::from_utf8_lossy(&run.stderr).contains("ChargeNotConserved"),
                "{run:?}"
            );
            continue;
        }
        let (actual, _) = f.identical_traces(&args);
        write(reference);
        let expected = f.success(&args[..4]);
        let fields = |s: &str| {
            s.lines()
                .nth(1)
                .unwrap()
                .split(',')
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        for (x, y) in fields(&actual).iter().zip(fields(&expected)) {
            assert!((x - y).abs() < 1e-12, "{actual} vs {expected}");
        }
    }
}

#[test]
fn issue_2249_inactive_noise_drives_have_zero_power() {
    let Some(bin) = super::openvaf_compiler() else {
        return;
    };
    let f = Fixture::new();
    for (law, parameter_guard) in [
        (
            r#"I(d) <+ (V(g)>0) ? V(g)*white_noise(1e-18*V(g),"n") : 0;"#,
            false,
        ),
        (
            r#"if (enabled) begin w=white_noise(1e-18*V(g),"n"); I(d) <+ V(g)*w; end"#,
            true,
        ),
    ] {
        fs::write(
            f.0.join("dut.va"),
            format!(
                r#"
module amp(inout electrical g,d);
parameter integer enabled=0;
real w;
analog begin
  I(d) <+ V(d)/1k + V(g)/1k;
  {law}
end
endmodule"#
            ),
        )
        .unwrap();
        let lib = f.success(&["compile", "dut.va", "--openvaf-bin", bin.to_str().unwrap()]);
        for (drive, enabled) in [(-0.1, 0), (0.1, 0), (0.1, 1)] {
            fs::write(f.0.join("bench.sp"),format!(
                "noise\n.model mm amp_analog enabled={enabled}\nV1 g 0 DC {drive} AC 1\nN1 g d mm\nRd d 0 1k\n.noise v(d) V1 lin 1 1k 1k\n.end"
            )).unwrap();
            let (csv, _) = f.identical_traces(&["noise", "bench.sp", "--osdi", lib.trim()]);
            let psd = csv
                .lines()
                .nth(1)
                .unwrap()
                .split(',')
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap();
            let thermal = 4. * 1.380649e-23 * 300.15 / 1000.;
            let active = if parameter_guard {
                enabled == 1
            } else {
                drive > 0.
            };
            let source = if active {
                1e-18 * drive * drive * drive
            } else {
                0.
            };
            let expected = 500. * 500. * (thermal + source);
            assert!(
                (psd - expected).abs() < 1e-9 * expected,
                "{law} {drive} {psd:e} vs {expected:e}"
            );
        }
    }
}
