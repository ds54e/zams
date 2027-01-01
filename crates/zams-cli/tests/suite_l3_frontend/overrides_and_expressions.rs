//! Exercise option consumption through the public CLI and check solved values.
use std::{fs, path::PathBuf, process::Command};

struct Case(PathBuf);

impl Case {
    fn new() -> Self {
        Self(crate::test_dir::create("frontend"))
    }

    fn write(&self, name: &str, body: &str) {
        fs::write(self.0.join(name), body).unwrap();
    }

    fn run(&self, args: &[&str], code: i32) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        let text = format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(out.status.code(), Some(code), "{args:?} {text}");
        text
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

const DIVIDER: &str = "divider with a temperature sweep
.param rs=1k code=0
v1 in 0 1
r1 in out {rs+code} tc1=10m
r2 out 0 1k";

#[test]
fn scalar_temperature_consumes_only_the_dc_temperature_axis() {
    let c = Case::new();
    for axis in [
        "temp 0 50 25",
        "temp list 10 20",
        "v1 1 1 1 temp 0 50 25",
        "temp 0 50 25 v1 1 1 1",
    ] {
        c.write("d.sp", &format!("{DIVIDER}\n.dc {axis}\n.end"));
        for (t, expected) in [("125", 1. / 2.98), ("-40", 1. / 1.33)] {
            let run = |n| {
                c.run(
                    &[
                        "dc",
                        "d.sp",
                        "--temp",
                        t,
                        "--probe",
                        "v(out)",
                        "--threads",
                        n,
                    ],
                    0,
                )
            };
            let out = run("1");
            assert_eq!(out, run("4"));
            let rows: Vec<_> = out
                .lines()
                .skip(1)
                .take_while(|line| line.contains(','))
                .collect();
            assert_eq!(rows.len(), 1, "{out}");
            let value: f64 = rows[0].rsplit(',').next().unwrap().parse().unwrap();
            assert!((value - expected).abs() < 1e-12, "{out}");
        }
    }
    c.write("d.sp", &format!("{DIVIDER}\n.dc temp 0 50 25\n.end"));
    assert!(c
        .run(&["dc", "d.sp", "--temp", "125,150", "--probe", "v(out)"], 3)
        .contains("duplicate sweep axis temp"));

    c.write("d.sp", &format!("{DIVIDER}\n.include sweep.inc\n.end"));
    c.write("sweep.inc", ".dc v1 0 2 1 temp 0 50 25");
    let out = c.run(&["dc", "d.sp", "--temp", "27", "--probe", "v(out)"], 0);
    assert!(out.contains("\n0,0\n1,0.5\n2,1\n"), "{out}");
}

#[test]
fn center_and_trim_grade_the_requested_temperature_corners() {
    let c = Case::new();
    c.write("d.sp", &format!("{DIVIDER}\n.dc temp 0 50 25\n.end"));
    c.write("t.json", r#"{"deck":"d.sp","analysis":"dc","corners":[{"name":"cold","temp_c":-40},{"name":"tt","temp_c":27},{"name":"hot","temp_c":125}],"specs":[{"metric":"v(out)","min":0.42,"max":0.58}]}"#);
    c.write("center.json",r#"{"schema":"zams.center/1","design_axes":["rs"],"initial":[1000],"bounds":[[900,1100]],"grid_step":[0],"radius":0.25,"radius_min":0.001,"max_steps":16,"max_evals":512,"surfaces":[{"spec_name":"deck:t.json","surface_id":0,"beta":0,"gradient":[0]}]}"#);
    let center = c.run(&["study", "center", "center.json"], 1);
    assert!(center.contains("SPECS_NOT_MET"), "{center}");
    c.write("d.sp", &format!("{DIVIDER}\n.dc temp 50 50 1\n.end"));
    c.write("trim.json",r#"{"deck":"d.sp","analysis":"dc","probe":"v(out)","code_param":"code","code_min":0,"code_max":2,"target":0.45,"tol":0.02,"search":"exhaustive","corners":[{"name":"cold","temp_c":-40},{"name":"hot","temp_c":125}]}"#);
    let trim = c.run(&["study", "trim", "trim.json"], 1);
    assert!(trim.contains("0.751") && trim.contains("0.335"), "{trim}");
}

#[test]
fn emir_uses_the_entire_annotated_layer_for_limit_selection() {
    let c = Case::new();
    c.write(
        "wire.sp",
        "one wire with 1.5 mA\nVpad vdd 0 1\nI1 load 0 1.5m\n.tran 1n 10n\n.end",
    );
    let loose = "avg = \"1 mA/um\"\nrms = \"2 mA/um\"\npeak = \"5 mA/um\"";
    for layer in ["M1_thin", "M1-thin", "M1.thin"] {
        c.write("both.toml",&format!("[M1]\n{loose}\n[{layer}]\navg = \"0.1 mA/um\"\nrms = \"0.2 mA/um\"\npeak = \"0.5 mA/um\""));
        c.write("thin.toml", &format!("[{layer}]\n{loose}"));
        for prefix in ["layer=", "$layer=", "$ layer=", "// layer="] {
            let path = if prefix.starts_with("//") {
                c.write("wire.spef",&format!("*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd 0\n*RES\n1 vdd load 10 W=2u L=40u {prefix}{layer}\n*END\n"));
                "wire.spef"
            } else {
                c.write(
                    "wire.dspf",
                    &format!(
                        "*|DSPF 1.3\n*|NET vdd 0\nR1 vdd load 10 W=2u L=40u {prefix}{layer}\n"
                    ),
                );
                "wire.dspf"
            };
            for (file, code, status) in [("both.toml", 1, "FAIL"), ("thin.toml", 0, "PASS")] {
                let out = c.run(
                    &[
                        "emir",
                        "wire.sp",
                        "--parasitics",
                        path,
                        "--pad",
                        "vdd",
                        "--limits",
                        file,
                    ],
                    code,
                );
                assert!(
                    out.contains(&format!(r#""layer":"{layer}""#))
                        && out.contains(&format!(r#""status":"{status}""#)),
                    "{out}"
                );
            }
        }
    }
}

fn reading(out: &str, name: &str) -> f64 {
    out.split_once(&format!("{name} = "))
        .unwrap_or_else(|| panic!("{name} missing in {out}"))
        .1
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn live_power_preserves_negative_samples_and_when_levels() {
    let c = Case::new();
    c.write(
        "p.sp",
        "signed power
V1 s 0 SIN(0 2 1meg)
B1 b 0 v=pwr(v(s),3)
Rb b 0 1k
V2 r 0 PWL(0 -10 20u 10)
V3 n 0 -2
.tran 1n 20u
.meas tran b_min min v(b)
.meas tran p_min min par('pwr(v(s),3)')
.meas tran p_avg avg par('pwr(v(s),3)') from=1u to=2u
.meas tran p_find find par('pwr(v(r),3)') at=5u
.meas tran w_par when v(r)=par('pwr(v(n),3)')
.meas tran w_quote when v(r)='pwr(v(n),3)'
.end",
    );
    let out = c.run(&["p.sp", "--threads", "1"], 0);
    assert!((reading(&out, "p_min") + 8.).abs() < 1e-4);
    assert!((reading(&out, "b_min") - reading(&out, "p_min")).abs() < 1e-4);
    assert!(reading(&out, "p_avg").abs() < 1e-6);
    assert!((reading(&out, "p_find") + 125.).abs() < 1e-6);
    for name in ["w_par", "w_quote"] {
        assert!((reading(&out, name) - 2e-6).abs() < 1e-12, "{out}");
    }
}

#[test]
fn signed_power_consumes_exponent_override_without_changing_scalar_power() {
    let c = Case::new();
    c.write(
        "p.sp",
        "signed power
.param exponent=1
V1 s 0 -4
.dc V1 -4 -1 1
.meas dc live find par('pwr(v(s),exponent)') at=-4
.meas dc scalar param='pwr(-4,exponent)'
.end",
    );
    for (arg, v) in [("exponent=0.5", 2.), ("exponent=2", 16.)] {
        let out = c.run(&["dc", "p.sp", "--set", arg, "--probe", "v(s)"], 0);
        assert_eq!(reading(&out, "live"), -v);
        assert_eq!(reading(&out, "scalar"), v);
    }
    c.write(
        "p.sp",
        "small signal
V1 a 0 dc -2 ac 1
B1 b 0 v=pwr(v(a),3)
Rb b 0 1k
.ac lin 1 1k 1k
.meas ac ac_b find vr(b) at=1k
.meas ac ac_p find par('pwr(v(a),3)') at=1k
.end",
    );
    let out = c.run(&["p.sp"], 0);
    assert_eq!(reading(&out, "ac_b"), 12.);
    assert_eq!(reading(&out, "ac_p"), 12.);
}

#[test]
fn numeric_dollar_nodes_survive_source_and_subcircuit_binding() {
    let c = Case::new();
    for node in ["1$b", "10n$b", "n1$b", "1#b"] {
        c.write(
            "d.sp",
            &format!("two stacked sources\nV1 0 {node} -1\nV2 n1 {node} 1.5\nR1 n1 0 1k\n.end"),
        );
        let out = c.run(&["op", "d.sp"], 0);
        assert!(
            out.contains(&format!("v({node})")) && out.contains("2.5"),
            "{out}"
        );
        c.write("d.sp",&format!("divider\nV1 in 0 1\nR1 in {node} 1k$load\n.subckt load p\nR2 p 0 1k\n.ends\nX1 {node} load\n.end"));
        for (probe, value) in [(format!("v({node})"), "0.5"), ("v(in)".into(), "1")] {
            assert_eq!(
                c.run(&["dc", "d.sp", "--probe", &probe], 0),
                format!("{probe}\n{value}\n")
            );
        }
    }
}

#[test]
fn spectre_insensitive_controls_net_master_and_model_lookup() {
    let c = Case::new();
    for (body, current) in [
        ("v1 (A 0) vsource dc=1\nr1 (a 0) resistor r=1k", -0.001),
        ("v1 (a 0) vsource dc=1\nr1 (a 0) RESISTOR r=1k", -0.001),
        ("v1 (a 0) vsource dc=1\nmodel RM resistor r=1k\nsubckt cell (p)\nmodel rm resistor r=2k\nr1 (p 0) RM\nends cell\nx1 (a) cell", -0.0005),
    ] {
        for option in ["", " insensitive=no", " insensitive=yes"] {
            c.write("d.scs",&format!("simulator lang=spectre{option}\n{body}\no1 dc"));
            let yes = option.ends_with("yes");
            let out = c.run(&["dc","d.scs","--probe","i(v1)"],if yes {0} else {3});
            if yes {
                assert_eq!(out,format!("i(v1)\n{current}\n"));
                c.run(&["d.scs", "-o", "op.csv", "--threads", "1"], 0);
                assert_eq!(fs::read_to_string(c.0.join("op.csv")).unwrap(),format!("v(a),i(v1)\n1,{current}\n"));
            } else {
                assert!(out.contains("case-distinct") || out.contains("unsupported Spectre master"),"{out}");
            }
        }
    }
    c.write("Parts.scs", "Rload (OUT 0) RESISTOR r=1M");
    c.write("d.scs","simulator lang=spectre insensitive=yes\nV1 (out 0) vsource dc=1\ninclude \"Parts.scs\"\no1 dc");
    assert_eq!(
        c.run(&["dc", "d.scs", "--probe", "i(v1)"], 0),
        "i(v1)\n-0.000001\n"
    );
}

#[test]
fn nominal_agauss_honors_the_scoped_switch_and_validates_widths() {
    let c = Case::new();
    let deck = "* mismatch switched off
.param sw_stat_mismatch=0 top=1k
V1 in 0 {agauss(3,0.1,1)}
R1 in out {top}
R2 out 0 1k
.op
.end";
    c.write("d.sp", deck);
    let nominal = c.run(&["op", "d.sp"], 0);
    assert!(nominal.contains("\n3,1.5,"), "{nominal}");
    let active = c.run(&["op", "d.sp", "--set", "sw_stat_mismatch=1"], 0);
    assert_ne!(nominal, active);
    let trials = c.run(&["mc", "d.sp", "--runs", "3", "--probe", "v(in)"], 0);
    let samples: Vec<_> = trials
        .lines()
        .skip(1)
        .map(|row| row.split_once(',').unwrap().1)
        .collect();
    assert_eq!(samples.len(), 3);
    assert_ne!(samples[0], samples[1]);
    assert!(active.contains(samples[0]));
    c.write("d.sp", &deck.replace("sw_stat_mismatch=0 ", ""));
    assert_eq!(active, c.run(&["op", "d.sp"], 0));
    for args in ["-0.1,1", "0.1,0", "0,-1"] {
        c.write("d.sp", &deck.replace("0.1,1", args));
        c.run(&["op", "d.sp"], 3);
    }
    c.write(
        "d.sp",
        &deck
            .replace(
                "sw_stat_mismatch=0",
                "supply={agauss(3,0.1,1)} sw_stat_mismatch=0",
            )
            .replace("V1 in 0 {agauss(3,0.1,1)}", "V1 in 0 {supply}"),
    );
    assert_eq!(nominal, c.run(&["op", "d.sp"], 0));
    c.write("mixed.scs","simulator lang=spice\n.param sw_stat_mismatch=0\nV1 in 0 {agauss(3,0.1,1)}\nR1 in 0 1k\nsimulator lang=spectre\nop1 dc");
    assert!(c.run(&["op", "mixed.scs"], 0).contains("\n3,"));
    c.write("t.sp", &deck.replace(".op", "C1 out 0 1p\n.tran 0.1n 10n"));
    let sim = |n| c.run(&["sim", "t.sp", "--probe", "v(in)", "--threads", n], 0);
    let out = sim("1");
    assert_eq!(out, sim("4"));
    assert!(
        out.lines()
            .skip(1)
            .all(|s| s.split_once(',').unwrap().1.parse::<f64>().unwrap() == 3.),
        "{out}"
    );
}

#[test]
fn ac_par_reads_complex_gain_product_and_impedance_without_dc_division() {
    let c = Case::new();
    for (bias, phase, product) in [(2, 0, 0.1875), (0, 0, 0.1875), (0, 90, -0.1875)] {
        c.write(
            "g.sp",
            &format!(
                "gain
V1 a 0 DC {bias} AC 0.5 {phase}
R1 a b 1k
R2 b 0 3k
.ac lin 3 1k 3k
.meas ac gain FIND par('v(b)/v(a)') AT=1k
.meas ac prod FIND par('v(b)*v(a)') AT=1k
.meas ac mags FIND par('vm(b)/vm(a)') AT=1k
.meas ac dbdiff FIND par('vdb(b)-vdb(a)') AT=1k
.meas ac shift FIND par('vp(b)+180') AT=1k
.end"
            ),
        );
        let out = c.run(&["g.sp"], 0);
        for (name, expected) in [
            ("gain", 0.75),
            ("prod", product),
            ("mags", 0.75),
            ("dbdiff", 20. * 0.75_f64.log10()),
            ("shift", 180. + phase as f64),
        ] {
            assert!((reading(&out, name) - expected).abs() < 1e-7, "{out}");
        }
    }
    c.write(
        "z.sp",
        "impedance
V1 a 0 DC 1 AC 1
R1 a 0 1k
.ac lin 3 1k 3k
.meas ac z FIND par('-v(a)/i(V1)') AT=1k
.end",
    );
    assert_eq!(reading(&c.run(&["z.sp"], 0), "z"), 1000.);
}

#[test]
fn ac_par_consumes_source_override_before_complex_arithmetic() {
    let c = Case::new();
    c.write(
        "rc.sp",
        "low pass
V1 a 0 DC 0 AC 0.5
R1 a b 1k
C1 b 0 1u
.ac lin 3 1k 3k
.meas ac ratio find par('v(b)/v(a)') at=1k
.meas ac product find par('v(b)*v(a)') at=1k
.end",
    );
    let expected = 1. / (1. + std::f64::consts::TAU.powi(2));
    for (source, scale) in [(&[][..], 0.25), (&["--source", "V1"][..], 1.)] {
        let run = |n| {
            c.run(
                &[
                    &["ac", "rc.sp", "--probe", "v(b)", "--threads", n][..],
                    source,
                ]
                .concat(),
                0,
            )
        };
        let out = run("1");
        assert_eq!(out, run("4"));
        assert!((reading(&out, "ratio") - expected).abs() < 1e-12, "{out}");
        assert!(
            (reading(&out, "product") - scale * expected).abs() < 1e-12,
            "{out}"
        );
    }
}

#[test]
fn cli_inline_dc_sweeps_the_instance_argument_before_elaboration() {
    let c = Case::new();
    let base = "simulator lang=spectre
inline subckt supply (p n)
parameters dc=1 k=2
supply (p n) vsource dc=k*dc
ends supply
x1 (a 0) supply dc=1
ra (a 0) resistor r=1k";
    let card = "swp dc dev=x1 param=dc start=0 stop=1 step=0.5";
    let run = |start, stop, step, n| {
        c.run(
            &[
                "dc",
                "s.scs",
                "--source",
                "x1",
                "--start",
                start,
                "--stop",
                stop,
                "--step",
                step,
                "--probe",
                "v(a)",
                "--threads",
                n,
            ],
            0,
        )
    };
    c.write("s.scs", &format!("{base}\n{card}"));
    let reference = c.run(&["dc", "s.scs", "--probe", "v(a)", "--threads", "1"], 0);
    assert!(reference.contains("\n0,0\n0.5,1\n1,2\n"), "{reference}");
    assert_eq!(reference, run("0", "1", "0.5", "1"));
    assert_eq!(reference, run("0", "1", "0.5", "4"));
    for analysis in ["bias dc", card, ""] {
        c.write(
            "s.scs",
            &format!("{base}\n{analysis}").replace("k=2", "k=3"),
        );
        let changed = run("2", "0", "-1", "1");
        assert!(changed.contains("\n2,6\n1,3\n0,0\n"), "{changed}");
    }
    c.write(
        "s.scs",
        &format!("{base}\nbias dc").replace("k*dc", "dc+0.25"),
    );
    let affine = run("0", "1", "1", "1");
    assert!(affine.contains("\n0,0.25\n1,1.25\n"), "{affine}");
}

#[test]
fn insensitive_spectre_preserves_scales_after_a_decimal_point() {
    let c = Case::new();
    for (literal, volts) in [
        ("1.M", "1000000"),
        ("1.m", "0.001"),
        ("1.K", "1000"),
        ("1.G", "1000000000"),
        ("1.T", "1000000000000"),
        ("1.MV", "1000000"),
    ] {
        c.write(
            "d.scs",
            &format!("simulator lang=spectre insensitive=yes\nV1 (OUT 0) VSOURCE dc={literal}\nR1 (out 0) resistor r=1k\no1 dc"),
        );
        assert_eq!(
            c.run(&["dc", "d.scs", "--probe", "v(out)"], 0),
            format!("v(out)\n{volts}\n"),
            "{literal}"
        );
    }
}

#[test]
fn ac_par_linearizes_equivalent_live_power_bases() {
    let c = Case::new();
    c.write(
        "p.sp",
        "small signal
.param zero=0
V1 a 0 dc -2 ac 1
V2 b 0 dc 0 ac 2
.ac lin 1 1k 1k
.meas ac direct find par('pwr(v(a),3)') at=1k
.meas ac sum find par('pwr(v(a)+0,3)') at=1k
.meas ac scaled find par('pwr((zero+v(a))*2/2,3)') at=1k
.meas ac ratio find par('pwr(v(a)/v(b),3)') at=1k
.meas ac projected find par('pwr(vm(a),3)') at=1k
.end",
    );
    let out = c.run(&["p.sp"], 0);
    for name in ["direct", "sum", "scaled"] {
        assert_eq!(reading(&out, name), 12., "{out}");
    }
    assert_eq!(reading(&out, "ratio"), 0.125);
    assert_eq!(reading(&out, "projected"), 1.);
}

#[test]
fn scalar_temperature_reaches_guarded_dc_includes() {
    let c = Case::new();
    for axis in [
        "temp 0 50 25",
        "temp list 10 20",
        "v1 0 2 1 temp 0 50 25",
        "temp 0 50 25 v1 0 2 1",
    ] {
        let run = || c.run(&["dc", "d.sp", "--temp", "125", "--probe", "v(out)"], 0);
        c.write("d.sp", &format!("{DIVIDER}\n.dc {axis}\n.end"));
        let direct = run();
        c.write("sweep.inc", &format!(".dc {axis}"));
        c.write(
            "d.sp",
            &format!("{DIVIDER}\n.if (code == 0)\n.include sweep.inc\n.endif\n.end"),
        );
        assert_eq!(run(), direct, "{axis}");
        c.write(
            "d.sp",
            &format!("{DIVIDER}\n.if (temper > 100)\n.include sweep.inc\n.else\n.include missing.inc\n.endif\n.end"),
        );
        assert_eq!(run(), direct, "{axis}");
    }
}

#[test]
fn guarded_dc_temperature_is_bound_after_outer_step_selection() {
    let c = Case::new();
    c.write("sweep.inc", ".dc temp 0 50 25");
    c.write(
        "d.sp",
        &format!(
            "{DIVIDER}
.step param code list 1 2
.if (code > 0)
.include sweep.inc
.endif
.meas dc hot find v(out) at=125
.end"
        ),
    );
    let out = c.run(&["dc", "d.sp", "--temp", "125", "--probe", "v(out)"], 0);
    assert!(out.starts_with("code,temp,v(out)\n1,125,"), "{out}");
    assert!(out.contains("\n2,125,"), "{out}");
    assert_eq!(out.matches("hot = ").count(), 2, "{out}");
}
