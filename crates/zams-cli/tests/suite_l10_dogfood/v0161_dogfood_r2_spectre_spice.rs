//! Round 2 CLI regressions for SPICE and Spectre.
use std::{fs, path::PathBuf, process::Command};

#[path = "../support/test_dir.rs"]
mod test_dir;

struct Deck(PathBuf);

impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Deck {
    fn new(text: &str) -> Self {
        let dir = test_dir::create("dogfood-r2");
        let file = dir.join(if text.starts_with("simulator") {
            "test.scs"
        } else {
            "test.sp"
        });
        fs::write(&file, text).unwrap();
        Self(file)
    }

    fn output(&self, args: &[&str]) -> std::process::Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(self.0.parent().unwrap());
        if let Some((command, rest)) = args.split_first().filter(|(cmd, _)| !cmd.starts_with('-')) {
            cmd.args([command, "--netlist"]).arg(&self.0).args(rest);
        } else {
            cmd.arg(&self.0).args(args);
        }
        cmd.output().unwrap()
    }
    fn run(&self, args: &[&str]) -> String {
        let out = self.output(args);
        let log = String::from_utf8(out.stderr).unwrap();
        let data = String::from_utf8(out.stdout).unwrap();
        assert!(out.status.success(), "{args:?}\n{log}\n{data}");
        format!("{data}{log}")
    }
}

fn column(csv: &str, name: &str) -> Vec<f64> {
    let mut lines = csv.lines();
    let index = lines
        .next()
        .unwrap()
        .split(',')
        .position(|s| s == name)
        .unwrap_or_else(|| panic!("{name} in {csv}"));
    lines
        .filter_map(|row| row.split(',').nth(index)?.parse().ok())
        .collect()
}

fn check(csv: &str, name: &str, expected: &[f64]) {
    let values = column(csv, name);
    assert_eq!(values.len(), expected.len(), "{csv}");
    for (a, b) in values.iter().zip(expected) {
        assert!((a - b).abs() < 1e-6, "{a} vs {b} in {csv}");
    }
}

#[test]
fn partial_nodeset_selects_both_latch_states_and_releases() {
    let text = "Bistable BJT latch
.model qn npn bf=100 is=1e-15
Vcc vcc 0 5
R1 vcc a 1k
R2 vcc b 1k
R3 a bb 10k
R4 b ba 10k
Q1 a ba 0 qn
Q2 b bb 0 qn
.nodeset v(a)=5 v(b)=0
.op
.end
";
    for (hint, a, b) in [
        ("v(a)=5 v(b)=0", 4.61447, 0.073197),
        ("v(a)=0 v(b)=5", 0.073197, 4.61447),
    ] {
        let text = text.replace("v(a)=5 v(b)=0", hint);
        let out = Deck::new(&text).run(&["op"]);
        check(&out, "v(a)", &[a]);
        check(&out, "v(b)", &[b]);
        let out = Deck::new(&text.replace(".op", ".tran 1n 2n")).run(&["sim", "--probe", "v(a)"]);
        check(&out, "v(a)", &[a, a]);
    }
}

#[test]
fn inverter_gate_charge_converges_for_all_methods() {
    let text = "CMOS inverter
.model mn nmos level=1 vto=0.7 kp=100u tox=10n
.model mp pmos level=1 vto=-0.7 kp=50u tox=10n
Vdd vdd 0 3
Vin in 0 PULSE(0 3 1n 0.1n 0.1n 5n 20n)
M1 out in 0 0 mn w=10u l=1u
M2 out in vdd vdd mp w=20u l=1u
CL out 0 50f
.tran 0.05n 10n
.meas tran tphl WHEN v(out)=1.5 FALL=1
.end
";
    for method in ["be", "trbdf2", "trap", "gear"] {
        let log =
            Deck::new(&text.replace(".tran", &format!(".options method={method}\n.tran"))).run(&[]);
        assert!(log.contains("201 points"), "{log}");
        let delay: f64 = log
            .split("tphl = ")
            .nth(1)
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!((delay - 1.13e-9).abs() < 0.01e-9, "{method} {log}");
    }
}

impl Deck {
    fn csv(&self) -> String {
        self.run(&["-o", "out.csv"]);
        fs::read_to_string(self.0.with_file_name("out.csv")).unwrap()
    }
}

#[test]
fn direct_spectre_bias_and_ac_use_explicit_dc() {
    for wave in [
        "pulse val0=0 val1=1 rise=1n fall=1n width=1u period=2u",
        "sine sinedc=0 ampl=1 freq=1k",
        "pwl wave=[0 0 1n 1]",
    ] {
        let csv = Deck::new(&format!(
            "simulator lang=spectre
model dm diode is=1e-14
V1 (a 0) vsource dc=1 mag=1 type={wave}
R1 (a b) resistor r=1k
D1 (b 0) dm
op1 dc
a1 ac start=1 stop=1
"
        ))
        .csv();
        check(&csv, "v(a)", &[1.]);
        check(&csv, "v(b)", &[0.629441]);
        check(&csv, "real(v(b))", &[0.065246]);
    }
}

#[test]
fn spectre_sine_inherits_dc_for_transient_and_hb() {
    for drive in [
        "V1 (a 0) vsource type=sine dc=1 ampl=0.5",
        "I1 (0 a) isource type=sine dc=1m ampl=0.5m",
    ] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
{drive} freq=1k
R1 (a 0) resistor r=1k
t1 tran stop=1m step=0.25m
h1 hb fund=1k harms=1
"
        ));
        check(
            &deck.run(&["sim", "--probe", "v(a)"]),
            "v(a)",
            &[1.5, 1., 0.5, 1.],
        );
        check(
            &deck.run(&["hb", "--probe", "v(a)"]),
            "amplitude",
            &[1., 0.5],
        );
    }
}

fn divider(analyses: &str) -> Deck {
    Deck::new(&format!(
        "simulator lang=spectre
parameters r=1k
V1 (a 0) vsource dc=1 mag=1
R1 (a b) resistor r=r
R2 (b 0) resistor r=1k
{analyses}
"
    ))
}

#[test]
fn direct_dc_and_ac_sweep_all_coordinates() {
    for (analysis, column) in [("dc", "v(b)"), ("ac start=1 stop=1", "real(v(b))")] {
        let d = divider(&format!(
            "sw sweep param=r values=[1k 3k 9k] {{\n op1 {analysis}\n}}"
        ));
        let csv = d.csv();
        check(&csv, "r", &[1000., 3000., 9000.]);
        check(&csv, column, &[0.5, 0.25, 0.1]);
        let json = d.run(&["--json"]);
        assert_eq!(json.matches("\"coordinates\":{\"r\"").count(), 3, "{json}");
    }
}

#[test]
fn direct_alter_runs_each_epoch_once() {
    for (analysis, column) in [
        ("dc", "v(b)"),
        ("tran stop=1u step=1u", "v(b)"),
        ("ac start=1 stop=1", "real(v(b))"),
    ] {
        let csv = divider(&format!(
            "t1 {analysis}
al1 alter param=r value=3k
t2 {analysis}
al2 alter param=r value=9k
t3 {analysis}"
        ))
        .csv();
        if analysis.starts_with("tran") {
            check(&csv, "time_s", &[0., 1e-6, 0., 1e-6, 0., 1e-6]);
            check(&csv, "alter", &[0., 0., 1., 1., 2., 2.]);
            check(&csv, column, &[0.5, 0.5, 0.25, 0.25, 0.1, 0.1]);
        } else {
            check(&csv, "alter", &[0., 1., 2.]);
            check(&csv, column, &[0.5, 0.25, 0.1]);
        }
    }
}

#[test]
fn direct_sweep_stays_inside_braces() {
    let csv = divider(
        "nominal dc
sw sweep param=r values=[1k 3k 9k] {
  t1 tran stop=1u step=1u
}
after dc",
    )
    .csv();
    check(&csv, "r", &[1000., 1000., 3000., 3000., 9000., 9000.]);
    check(&csv, "v(b)", &[0.5, 0.5, 0.5, 0.25, 0.25, 0.1, 0.1, 0.5]);
}

#[test]
fn pulse_omitted_trailing_values_use_the_transient_window() {
    for args in [
        "0 1",
        "0 1 1u",
        "0 1 1u 1n",
        "0 1 1u 1n 1n",
        "0 1 1u 1n 1n 5u",
    ] {
        let deck = Deck::new(&format!(
            "one-shot step
V1 in 0 PULSE({args})
R1 in 0 1k
.tran 1u 4u
.meas tran v3 FIND v(in) AT=3u
.end
"
        ));
        check(
            &deck.csv(),
            "v(in)",
            if args == "0 1" {
                &[0., 1., 1., 1., 1.]
            } else {
                &[0., 0., 1., 1., 1.]
            },
        );
    }
    let deck = Deck::new(
        "simulator lang=spectre
V1 (in 0) vsource type=pulse val0=0 val1=1 delay=1u rise=1n width=1u
R1 (in 0) resistor r=1k
t1 tran step=1u stop=4u
",
    );
    check(&deck.csv(), "v(in)", &[0., 0., 1., 0.001, 0.]);
}

#[test]
fn spice_resistors_allow_jumpers_and_negative_conductance() {
    for (r1, r2, expected) in [("0", "1k", 1.), ("1e-20", "1k", 1.), ("1k", "-3k", 1.5)] {
        let d = Deck::new(&format!(
            "divider\nV1 a 0 1\nR1 a b {r1}\nR2 b 0 {r2}\n.op\n.end\n"
        ));
        check(&d.run(&["op"]), "v(b)", &[expected]);
    }
}

#[test]
fn bare_step_binds_passives_and_rejects_typos() {
    let text = "divider\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n.step R1 1k 3k 1k\n.op\n.end\n";
    check(&Deck::new(text).run(&["op"]), "v(b)", &[0.5, 1. / 3., 0.25]);
    for name in ["nosuch", "V9", "foo", "R9"] {
        let d = Deck::new(&text.replace("R1 1k 3k 1k", &format!("{name} list 1 3")));
        let out = d.output(&["op"]);
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(
            !out.status.success()
                && log.contains("unknown .step")
                && log.contains(&name.to_lowercase()),
            "{log}"
        );
    }
    let d = Deck::new(
        "rc\nV1 a 0 0 ac 1\nR1 a b 1k\nC1 b 0 1n\n.step C1 list 1u 2u\n.ac lin 1 100 100\n.end\n",
    );
    let csv = d.csv();
    let real = |c: f64| 1. / (1. + (std::f64::consts::TAU * 100. * 1000. * c).powi(2));
    check(&csv, "real(v(b))", &[real(1e-6), real(2e-6)]);
}

#[test]
fn dc_rebuilds_temperature_and_resistance_points() {
    for (axis, expected) in [
        ("temp 27 127 50", [0.5, 0.4, 1. / 3.]),
        ("R1 1k 3k 1k", [0.5, 1. / 3., 0.25]),
    ] {
        let d = Deck::new(&format!(
            "temperature sweep\nV1 a 0 1\nR1 a b 1k tc1=10m\nR2 b 0 1k\n.dc {axis}\n.end\n"
        ));
        check(&d.run(&["dc", "--probe", "v(b)"]), "v(b)", &expected);
        check(&d.csv(), "v(b)", &expected);
    }
}

#[test]
fn behavioral_builtin_functions_match_reported_op_values() {
    for (law, expected) in [
        ("atan(v(a))", 1.107149),
        ("tan(v(a))", -2.18504),
        ("sinh(v(a))", 3.62686),
        ("asin(v(a)*0.3)", 0.6435011),
        ("log10(v(a))", std::f64::consts::LOG10_2),
        ("sgn(v(a))", 1.),
        ("nint(v(a))", 2.),
        ("u(v(a))", 1.),
        ("uramp(v(a))", 2.),
        ("pwr(v(a),3)", 8.),
        ("pwl(v(a),0,0,1,1,3,5)", 3.),
        ("ddt(v(a))", 0.),
    ] {
        let d = Deck::new(&format!(
            "t\nV1 a 0 2\nR1 a 0 1k\nB1 b 0 v={law}\nR2 b 0 1k\n.op\n.end\n"
        ));
        check(&d.run(&["op"]), "v(b)", &[expected]);
    }
}

#[test]
fn pwl_and_ddt_have_live_small_signal_slopes() {
    let csv=Deck::new("dynamic\nV1 a 0 dc 2 ac 1\nB1 b 0 v=pwl(v(a),0,0,1,1,3,5)+0.5*ddt(v(a))\nR2 b 0 1k\n.ac lin 1 1 1\n.end\n").csv();
    check(&csv, "real(v(b))", &[2.]);
    check(&csv, "imag(v(b))", &[std::f64::consts::PI]);
}

#[test]
fn ddt_tracks_the_input_slope_on_the_transient_print_grid() {
    let d = Deck::new(
        "derivative
V1 a 0 PWL(0 0 1m 1)
B1 b 0 v=1m*ddt(v(a))
R2 b 0 1k
.tran 1u 5u
.end
",
    );
    check(&d.run(&["sim", "--probe", "v(b)"]), "v(b)", &[1.; 5]);
}

#[test]
fn spectre_dc_source_scan_and_embedded_spice_bias() {
    let csv = divider(
        "sw sweep dev=V1 param=dc start=0 stop=1 step=0.5 {
  op1 dc
}",
    )
    .csv();
    check(&csv, "v(b)", &[0., 0.25, 0.5]);
    let csv = Deck::new(
        "simulator lang=spectre
simulator lang=spice
V1 a 0 dc 1 ac 1 pulse(0 1 0 1n 1n 1u 2u)
R1 a 0 1k
.op
.tran 0.5n 1n
.end
",
    )
    .csv();
    check(&csv, "v(a)", &[1., 0., 0.5, 1.]);
}

#[test]
fn jumper_current_uses_the_series_branch() {
    let csv = Deck::new(
        "jumper
V1 a 0 1
R1 a b 0
R2 b 0 1k
.save v(b) @r1[i] @r1[r]
.op
.end
",
    )
    .csv();
    check(&csv, "v(b)", &[1.]);
    check(&csv, "i(@r1[i])", &[0.001]);
    assert_eq!(column(&csv, "@r1[r]"), [1e-12]);
}

#[test]
fn bare_step_prefers_declared_parameter_over_passive_card() {
    let csv = Deck::new(
        "RC load
.param cl=1n
V1 a 0 PULSE(0 1 0 1n 1n 10u 20u)
R1 a b 1k
CL b 0 {cl/2}
C2 b 0 {cl/2}
.step cl list 1n 3n
.tran 1u 1u
.save v(b)
.end
",
    )
    .csv();
    let values = column(&csv, "v(b)");
    assert_eq!(values.len(), 4, "{csv}");
    for (actual, expected) in values.iter().zip([0., 0.633, 0., 0.284]) {
        assert!((actual - expected).abs() < 0.002, "{csv}");
    }
}

#[test]
fn batch_runs_ac_from_shipped_acmatch_example() {
    let csv = Deck::new(include_str!("../../examples/acmatch.scs")).csv();
    check(&csv, "real(v(out))", &[0.5]);
    check(&csv, "imag(v(out))", &[-0.5]);
}

#[test]
fn inverse_trig_endpoints_have_finite_stamps() {
    for x in [-1_f64, 1.] {
        let d = Deck::new(&format!(
            "endpoints\nV1 a 0 {x}\nB1 b 0 v=asin(v(a))\nB2 c 0 v=acos(v(a))\n.op\n.end\n"
        ));
        let csv = d.run(&["op"]);
        check(&csv, "v(b)", &[x.asin()]);
        check(&csv, "v(c)", &[x.acos()]);
    }
}

#[test]
fn parallel_ideal_jumpers_share_current() {
    let csv = Deck::new(
        "jumpers
V1 a 0 1
R1 a b 0
R2 b a 0
R3 a b 0
R4 b 0 1k
.save v(b) @r1[i] @r2[i] @r3[i]
.op
.end
",
    )
    .csv();
    check(&csv, "v(b)", &[1.]);
    for name in ["i(@r1[i])", "i(@r3[i])"] {
        check(&csv, name, &[1. / 3000.]);
    }
    check(&csv, "i(@r2[i])", &[-1. / 3000.]);
}

#[test]
fn gate_charge_through_series_voltage_constraints() {
    for method in ["be", "trbdf2"] {
        for drive in [
            "E1 in 0 s 0 1\nVin s 0 PULSE(0 3",
            "H1 in 0 Vm 1\nVm s q 0\nRq q 0 1\nVin s 0 PULSE(0 3",
            "B1 in 0 v=v(s)\nVin s 0 PULSE(0 3",
            "Vm s in 0\nVin s 0 PULSE(0 3",
            "Rg s in 0\nVin s 0 PULSE(0 3",
            "Vcm c 0 0.25\nVin in c PULSE(-0.25 2.75",
        ] {
            let log = Deck::new(&format!(
                "series gate drive
.options method={method}
.model mn nmos level=1 vto=0.7 kp=100u tox=10n
.model mp pmos level=1 vto=-0.7 kp=50u tox=10n
Vdd vdd 0 3
{drive} 1n 0.1n 0.1n 5n 20n)
M1 out in 0 0 mn w=10u l=1u
M2 out in vdd vdd mp w=20u l=1u
CL out 0 50f
.tran 0.05n 10n
.meas tran tphl WHEN v(out)=1.5 FALL=1
.end
"
            ))
            .run(&[]);
            let delay: f64 = log
                .split("tphl = ")
                .nth(1)
                .unwrap()
                .split_whitespace()
                .next()
                .unwrap()
                .parse()
                .unwrap();
            assert!((delay - 1.13e-9).abs() < 0.01e-9, "{method} {drive} {log}");
        }
    }
}

fn derivative_wave(method: &str, wave: &str, law: &str, grid: &str) -> Vec<f64> {
    let deck = Deck::new(&format!(
        "derivative
V1 a 0 {wave}
B1 b 0 v={law}
R2 b 0 1k
.options method={method}
.tran {grid}
.save v(b)
.end
"
    ));
    // Recordings include the DC sample. Standalone probes start at TPRINT.
    let csv = deck.csv();
    assert_eq!(column(&csv, "time_s")[0], 0.);
    let mut values = column(&csv, "v(b)");
    assert_eq!(values.remove(0), 0.);
    check(&deck.run(&["sim", "--probe", "v(b)"]), "v(b)", &values);
    values
}

#[test]
fn ddt_sine_tracks_cosine() {
    for method in ["be", "trbdf2"] {
        let v = derivative_wave(
            method,
            "SIN(0 1 1meg)",
            "ddt(v(a))/6283185.307179586",
            "0.125u 1u",
        );
        assert_eq!(v.len(), 8);
        for (i, y) in v.iter().enumerate() {
            let phase = (i + 1) as f64 * std::f64::consts::FRAC_PI_4;
            assert!((y - phase.cos()).abs() < 1e-6, "{method} {v:?}");
        }
    }
}

#[test]
fn ddt_pwl_projects_outgoing_slope_at_each_corner() {
    for method in ["be", "trbdf2"] {
        let v = derivative_wave(
            method,
            "PWL(0 0 1u 0 2u 1 3u 1 4u 0)",
            "1u*ddt(v(a))",
            "0.25u 5u",
        );
        assert_eq!(v.len(), 20);
        for (i, y) in v.iter().enumerate() {
            let slope = [0., 1., 0., -1., 0., 0.][(i + 1) / 4];
            assert!((y - slope).abs() < 1e-6, "{method} {v:?}");
        }
    }
}

#[test]
fn nested_ddt_tracks_negative_sine() {
    for method in ["trap", "gear"] {
        let v = derivative_wave(
            method,
            "SIN(0 1 1meg)",
            "ddt(ddt(v(a)))/3.947841760435743e13",
            "0.125u 1u",
        );
        assert_eq!(v.len(), 8);
        for (i, y) in v.iter().enumerate() {
            let phase = (i + 1) as f64 * std::f64::consts::FRAC_PI_4;
            assert!((y + phase.sin()).abs() < 1e-6, "{method} {v:?}");
        }
    }
}

#[test]
fn ddt_abs_changes_sign_without_ringing() {
    for method in ["trap", "gear"] {
        let v = derivative_wave(
            method,
            "SIN(0 1 1meg)",
            "ddt(abs(v(a)))/6283185.307179586",
            "0.1u 1u",
        );
        assert_eq!(v.len(), 10);
        // The derivative is undefined exactly at a zero of the sine.
        for i in [1, 2, 3, 4, 6, 7, 8, 9] {
            let phase = i as f64 * std::f64::consts::TAU / 10.;
            assert!(
                (v[i - 1] - phase.sin().signum() * phase.cos()).abs() < 1e-6,
                "{method} {v:?}"
            );
        }
    }
}

#[test]
fn resistor_and_source_sweeps_keep_inner_axis_fastest() {
    for (axes, expected) in [
        (".dc V1 0 1 1 R1 1k 3k 2k", [0., 0.5, 0., 0.25]),
        (".dc R1 1k 3k 2k V1 0 1 1", [0., 0., 0.5, 0.25]),
        (".step V1 1 2 1\n.dc R1 1k 3k 2k", [0.5, 0.25, 1., 0.5]),
    ] {
        let d = Deck::new(&format!(
            "divider\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n{axes}\n.end\n"
        ));
        check(&d.csv(), "v(b)", &expected);
        check(&d.run(&["dc", "--probe", "v(b)"]), "v(b)", &expected);
    }
}

#[test]
fn explicit_dc_resistor_and_bare_step_use_distinct_namespaces() {
    for (axis, values) in [
        (".step r1 list 1k 3k\n.op", [1. / 3., 1. / 7.]),
        (".dc R1 1k 3k 2k", [0.5, 0.25]),
    ] {
        let d = Deck::new(&format!(
            "divider\n.param r1=1k\nV1 a 0 1\nR1 a b {{r1*2}}\nR2 b 0 1k\n{axis}\n.end\n"
        ));
        check(&d.csv(), "v(b)", &values);
        let args: &[&str] = if axis.starts_with(".dc") {
            &["dc", "--probe", "v(b)"]
        } else {
            &["op"]
        };
        check(&d.run(args), "v(b)", &values);
    }
}

#[test]
fn guarded_parameter_takes_precedence_after_selection() {
    let d = Deck::new(
        "divider
.if 1
.param r1=1k
.endif
V1 a 0 1
R1 a b {r1*2}
R2 b 0 1k
.step r1 list 1k 3k
.op
.end
",
    );
    check(&d.csv(), "v(b)", &[1. / 3., 1. / 7.]);
}

#[test]
fn jumper_across_dc_inductor_short() {
    for (r, sweep, expected) in [
        ("0", "", &[1.][..]),
        ("1", ".step R1 list 0 1", &[1., 1.][..]),
    ] {
        let deck = Deck::new(&format!(
            "parallel short\nV1 a 0 1\nR1 a b {r}\nL1 a b 1u\nR2 b 0 1k\n{sweep}\n.op\n.end\n"
        ));
        check(&deck.run(&["op"]), "v(b)", expected);
    }
}

#[test]
fn jumper_closes_controlled_voltage_loop() {
    for drive in [
        "E1 a b a 0 0",
        "E1 b 0 a 0 1",
        "B1 b 0 v=v(a)",
        "H1 b 0 Vm 1\nVm a q 0\nRq q 0 1",
    ] {
        let deck = Deck::new(&format!(
            "parallel drive\nV1 a 0 1\n{drive}\nR1 a b 0\nR2 b 0 1k\n.op\n.end\n"
        ));
        check(&deck.run(&["op"]), "v(b)", &[1.]);
    }
}

#[test]
fn ddt_does_not_precharge_rc_during_initial_dc() {
    // With tau = 1 us, the ramp gives 1-exp(-t/tau). For the sine,
    // integrate exp(-(t-s)/tau) * omega * cos(omega*s) from 0 to t.
    let w = std::f64::consts::TAU;
    let (sin, cos) = (0.1 * w).sin_cos();
    let sine_response = w * (cos + w * sin - (-0.1_f64).exp()) / (1. + w * w);
    for (wave, grid, expected) in [
        ("PWL(0 0 10u 10)", "0.5u 3u", 1. - (-0.5_f64).exp()),
        ("SIN(0 1 1meg)", "0.1u 1u", sine_response),
    ] {
        for (limit, tolerance) in [("", 0.002), (" 0 1n", 1e-5)] {
            let deck = Deck::new(&format!(
                "RC load
V1 a 0 {wave}
B1 0 c i=1n*ddt(v(a))
R1 c 0 1k
C1 c 0 1n
.tran {grid}{limit}
.save v(c)
.end
"
            ));
            let v = column(&deck.csv(), "v(c)");
            assert_eq!(v[0], 0.);
            assert!((v[1] - expected).abs() < tolerance, "{wave} {limit} {v:?}");
        }
    }
}

#[test]
fn ddt_offset_abs_uses_local_slope_after_each_crossing() {
    for method in ["trap", "gear", "be", "trbdf2"] {
        let v = derivative_wave(
            method,
            "SIN(0 1 1meg)",
            "ddt(abs(v(a)-0.3))/6283185.307179586",
            "0.1u 1u",
        );
        assert_eq!(v.len(), 10);
        for (i, y) in v.iter().enumerate() {
            let phase = (i + 1) as f64 * std::f64::consts::TAU / 10.;
            let expected = (phase.sin() - 0.3).signum() * phase.cos();
            assert!((y - expected).abs() < 1e-6, "{method} {v:?}");
        }
    }
}

#[test]
fn ddt_composes_source_rates_and_follows_ammeters() {
    for method in ["be", "trbdf2"] {
        for (drive, arg) in [
            ("SIN(0 1 1meg)", "2*v(a)"),
            ("SIN(0 1 1meg)\nVm a sense 0", "v(sense)"),
            ("SIN(0 1 1meg)\nV2 b2 0 PWL(0 1 1u 2)", "v(a)*v(b2)"),
        ] {
            let v = derivative_wave(
                method,
                drive,
                &format!("ddt({arg})/6283185.307179586"),
                "0.1u 0.9u",
            );
            assert_eq!(v.len(), 9);
            for (i, y) in v.iter().enumerate() {
                let t = (i + 1) as f64 / 10.;
                let phase = t * std::f64::consts::TAU;
                let expected = match arg {
                    "2*v(a)" => 2. * phase.cos(),
                    "v(sense)" => phase.cos(),
                    _ => (1. + t) * phase.cos() + phase.sin() / std::f64::consts::TAU,
                };
                assert!((y - expected).abs() < 1e-6, "{method} {arg} {v:?}");
            }
        }
    }
}

#[test]
fn ddt_pulse_projects_both_edges_on_repeated_cycles() {
    for method in ["be", "trbdf2"] {
        let v = derivative_wave(
            method,
            "PULSE(0 1 0.2u 0.2u 0.2u 0.2u 2u)",
            "1u*ddt(v(a))",
            "0.1u 3u",
        );
        assert_eq!(v.len(), 30);
        for (i, y) in v.iter().enumerate() {
            let expected = match (i + 1) % 20 {
                2 | 3 => 5.,
                6 | 7 => -5.,
                _ => 0.,
            };
            assert!((y - expected).abs() < 1e-6, "{method} {v:?}");
        }
    }
}
