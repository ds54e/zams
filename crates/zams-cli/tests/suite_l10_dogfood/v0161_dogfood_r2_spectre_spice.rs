//! Round 2 CLI regressions for SPICE and Spectre.
use std::{fs, path::PathBuf, process::Command};

#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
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
fn issue_871_mixed_dc_list_uses_each_operating_temperature() {
    let text = include_str!("../../../../tests/fixtures/issues/0871/mixed.scs");
    for (card, expected) in [
        (".temp 77", &[0.77, 1.][..]),
        (".options temp=77", &[0.77, 1.]),
        (".temp 27 77", &[0.27, 1., 0.77, 1.]),
    ] {
        let deck = Deck::new(&text.replace(".temp 77", card));
        for csv in [deck.csv(), deck.run(&["dc", "--probe", "v(a)"])] {
            check(&csv, "source_value", expected);
            check(&csv, "v(a)", expected);
        }
    }
}

#[test]
fn issue_873_direct_source_values_continue_through_repeated_biases_and_reversals() {
    let text = include_str!("../../../../tests/fixtures/issues/0873/values.scs");
    let text = text.replace("0.25 0]", "0.5 0.25 0 0.5]");
    let guarded = text.replace(
        "sw sweep",
        "parameters mode=1\nif (mode) { dummy (in 0) resistor r=1k }\nsw sweep",
    );
    let corners = guarded.replace("S1 vdd", ".step param mode list 0 1\nS1 vdd");
    for (circuit, count) in [(&text, 1), (&guarded, 1), (&corners, 2)] {
        let deck = Deck::new(&circuit.replace("sw sweep", "save out\nsw sweep"));
        let csv = deck.csv();
        let dc = deck.output(&["dc", "--probe", "v(out)", "--threads", "1"]);
        assert!(
            dc.status.success(),
            "{}",
            String::from_utf8_lossy(&dc.stderr)
        );
        assert_eq!(csv, String::from_utf8(dc.stdout).unwrap());
        check(
            &csv,
            "drive_dc",
            &[1., 0.75, 0.5, 0.5, 0.25, 0., 0.5].repeat(count),
        );
        let on = 1000. / 1001.;
        let off = 1000. / (1e9 + 1000.);
        check(
            &csv,
            "v(out)",
            &[on, on, on, on, off, off, off].repeat(count),
        );
        let report = json::parse(&deck.run(&["--json"]));
        let runs = report["runs"].array();
        assert_eq!(runs.len(), count);
        for run in runs {
            assert_eq!(run["analysis"].string(), "dc");
            assert_eq!(run["table"]["rows"].array().len(), 7);
        }
    }
}

#[test]
fn issue_890_structural_if_keeps_each_analysis_and_alter_epoch() {
    let text = include_str!("../../../../tests/fixtures/issues/0890/sweep.scs");
    let base = text.split_once("s1 sweep").unwrap().0;
    for condition in ["mode==1", "mode==2"] {
        let deck = Deck::new(&text.replace("mode==1", condition));
        assert_eq!(deck.csv(), "rl,v(out)\n1000,0.5\n3000,0.75\n");
    }
    let bias = include_str!("../../../../tests/fixtures/issues/0890/bias.scs");
    assert_eq!(Deck::new(bias).csv(), "v(q)\n5\n");
    let scans = Deck::new(&format!(
        "{base}d1 dc param=rl start=1k stop=3k step=2k\nd2 dc dev=v1 param=dc start=1 stop=2 step=1"
    ));
    assert_eq!(
        scans.csv(),
        "rl,v(out),source_value\n1000,0.5,\n3000,0.75,\n,0.5,1\n,1,2\n"
    );
    for (analysis, expected) in [
        ("dc", "alter,v(out)\n0,0.5\n1,0.75\n"),
        (
            "tran stop=1n step=1n",
            "alter,time_s,v(out)\n0,0,0.5\n0,0.000000001,0.5\n1,0,0.75\n1,0.000000001,0.75\n",
        ),
    ] {
        let deck = Deck::new(&format!(
            "{base}a {analysis}\nchange alter param=rl value=3k\nb {analysis}"
        ));
        assert_eq!(deck.csv(), expected);
    }
}

#[test]
fn issue_890_direct_sweeps_reselect_elements_after_alter() {
    let deck = Deck::new(
        "simulator lang=spectre
parameters pick=0 offset=0
if (pick+offset == 1) { drive (out 0) vsource dc=10 }
else { drive (out 0) vsource dc=20 }
save out
s sweep param=pick values=[0 1] {
 op1 dc
}
flip alter param=offset value=1",
    );
    assert_eq!(
        deck.csv(),
        "alter,pick,v(out)\n0,0,20\n0,1,10\n1,0,10\n1,1,20\n"
    );
    let conditional_saves = Deck::new(
        "simulator lang=spectre
parameters pick=0
if (pick==1) {
 drive (a 0) vsource dc=10
 save a
} else {
 drive (b 0) vsource dc=20
 save b
}
s sweep param=pick values=[0 1] {
 op1 dc
}",
    );
    assert_eq!(conditional_saves.csv(), "pick,v(b),v(a)\n0,20,\n1,,10\n");
}

#[test]
fn issue_1028_direct_hbnoise_retains_the_oscillator_with_dc_bias() {
    let text = include_str!("../../../../tests/fixtures/issues/1028/mix.scs");
    let single = text.replace(
        "Vck (ck 0) vsource type=sine ampl=1 freq=1M\nRck (ck 0) resistor r=1k\n",
        "",
    );
    for (circuit, dc) in [(text, 0.), (text, 0.5), (single.as_str(), 0.)] {
        let deck = Deck::new(&circuit.replace("dc=0", &format!("dc={dc}")));
        let json = json::parse(&deck.run(&["--json"]));
        let table = &json["runs"].array()[1]["table"];
        assert_eq!(table["columns"].array()[1]["name"].string(), "output_psd");
        let psd = table["rows"].array()[0].at(1);
        let expected = 4. * 1.380649e-23 * 300.15 * 1000. * (0.5 + dc * dc);
        assert!((psd / expected - 1.).abs() < 1e-10, "{psd} vs {expected}");
    }
}

#[test]
fn issue_1151_behavioral_names_are_public_and_distinct() {
    let text = include_str!("../../../../tests/fixtures/issues/1151/driver.scs");
    let deck = Deck::new(text);
    check(&deck.run(&["op"]), "i(drv)", &[-0.002]);
    check(&deck.run(&["dc", "--probe", "i(drv)"]), "i(drv)", &[-0.002]);
    for suffix in ["p", "1"] {
        let deck = Deck::new(&format!("{text}save drv:{suffix}"));
        assert_eq!(deck.csv(), "i(drv)\n-0.002\n");
    }
    let nested = text.replace(
        "drv (o 0) bsource v=v(a)",
        "subckt buf (x y)\ndrv (y 0) bsource v=v(x)\nends buf\nx1 (a o) buf",
    );
    check(&Deck::new(&nested).csv(), "i(x1.drv)", &[-0.002]);
    let both = format!(
        "{text}bdrv (p 0) bsource v=2*v(a)\nr2 (p 0) resistor r=1k\nb__drv (z 0) bsource v=3*v(a)"
    );
    let csv = Deck::new(&both).csv();
    check(&csv, "i(drv)", &[-0.002]);
    check(&csv, "i(bdrv)", &[-0.004]);
    check(&csv, "v(z)", &[6.]);
    let relay = Deck::new(
        "simulator lang=spectre
v (a 0) vsource dc=2
drv (a o a 0) relay
bdrv (a p a 0) relay
r1 (o 0) resistor r=1k
r2 (p 0) resistor r=1k
op1 dc",
    );
    let csv = relay.csv();
    for name in ["v(o)", "v(p)"] {
        check(&csv, name, &[2000. / 1001.]);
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
fn rebuilt_dc_curves_keep_switch_hysteresis_in_dc_batch_and_mc() {
    let closed = 1. / 1001.;
    let open = 1e9 / (1e9 + 1e3);
    for (text, count) in [
        (
            include_str!("../../../../tests/fixtures/issues/1355/temp.sp"),
            7,
        ),
        (
            include_str!("../../../../tests/fixtures/issues/1355/resistor.sp"),
            6,
        ),
    ] {
        let d = Deck::new(text);
        let mut expected = vec![closed; count];
        expected[count - 1] = open;
        check(&d.run(&["dc", "--probe", "v(out)"]), "v(out)", &expected);
        check(&d.run(&["dc"]), "v(out)", &expected);
        check(&d.csv(), "v(out)", &expected);
        let mc = d.run(&["mc", "--analysis", "dc", "--probe", "v(out)", "--runs", "2"]);
        check(&mc, "vmid", &[closed; 2]);
        let batch = Deck::new(&text.replace("\n.print", " sweep monte=2\n.print"));
        check(&batch.csv(), "v(out)", &expected.repeat(2));
    }
}

#[test]
fn rebuilt_dc_history_is_local_to_each_curve_and_bound_by_name() {
    let text = "switch reversal
.param z=1
.step param z list 1 2 3
B1 ctl 0 V=temper/100
.if temper < 60
Rextra x 0 1k
S2 x 0 ctl 0 sw
.endif
S1 out 0 ctl 0 sw
.model sw sw vt=0.5 vh=0.2 ron=1 roff=1g
Vdd vdd 0 1
RL vdd out 1k
.dc temp LIST 50 80 50 20 50 80
.print dc v(out)
.end
";
    let d = Deck::new(text);
    let on = 1. / 1001.;
    let off = 1e9 / (1e9 + 1e3);
    let expected = [off, on, on, off, off, on].repeat(3);
    for threads in ["1", "2", "8"] {
        let csv = d.run(&["dc", "--threads", threads, "--probe", "v(out)"]);
        check(&csv, "v(out)", &expected);
    }
    check(&d.csv(), "v(out)", &expected);
}

#[test]
fn rebuilt_dc_seeds_the_previous_nonlinear_operating_point() {
    let d = Deck::new(include_str!(
        "../../../../tests/fixtures/issues/1355/schmitt.sp"
    ));
    for csv in [d.run(&["dc", "--probe", "v(out)"]), d.csv()] {
        let v = column(&csv, "v(out)");
        assert_eq!(v.len(), 15);
        // At zero input the upper root solves x = tanh(3x).
        assert!((v[10] - 0.9949015).abs() < 1e-5, "{csv}");
        assert!(v[12] > 0.88 && v[13] < -0.99, "{csv}");
    }
    let mc = d.run(&["mc", "--analysis", "dc", "--probe", "v(out)", "--runs", "1"]);
    check(&mc, "vmid", &[0.9949015]);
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
    let example = include_str!("../../examples/acmatch.scs");
    let full = Deck::new(example).output(&[]);
    assert_eq!(full.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&full.stderr).contains("unsupported batch analysis acmatch"));
    let csv = Deck::new(example.split_once("spread (out 0) acmatch").unwrap().0).csv();
    check(&csv, "real(v(out))", &[0.5]);
    check(&csv, "imag(v(out))", &[-0.5]);
}

#[test]
fn direct_spectre_match_analyses_require_separate_commands() {
    for (card, kind) in [
        ("mm (out 0) dcmatch", "dcmatch"),
        ("mm (out 0) acmatch start=1 stop=1 lin=1", "acmatch"),
        ("mm (out 0) hbmatch", "hbmatch"),
        ("simulator lang=spice\n.dcmatch v(out)", "dcmatch"),
    ] {
        let src = include_str!("../../../../tests/fixtures/issues/0912/match.scs")
            .replace("mm (out 0) dcmatch", card);
        for text in [src.replace("op1 dc\n", ""), src] {
            let d = Deck::new(&text);
            for mode in [&[][..], &["--json"], &["compat"]] {
                let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                    .current_dir(d.0.parent().unwrap())
                    .args(mode)
                    .arg(&d.0)
                    .output()
                    .unwrap();
                let log = format!(
                    "{}{}",
                    String::from_utf8_lossy(&out.stdout),
                    String::from_utf8_lossy(&out.stderr)
                );
                assert_eq!(out.status.code(), Some(3), "{log}");
                assert!(
                    log.contains(&format!(
                        "unsupported batch analysis {kind}, run separately"
                    )),
                    "{log}"
                );
                assert!(!log.contains("no analysis declared"), "{log}");
            }
        }
    }
}

#[test]
fn direct_spectre_four_uses_the_declared_transient_and_its_sweep() {
    let src = include_str!("../../../../tests/fixtures/issues/0892/mixed.scs");
    let tran = "t1 tran stop=2u step=1u";
    let d = Deck::new(src);
    let csv = d.csv();
    check(&csv, "time_s", &[0., 1e-6, 2e-6]);
    let amplitudes = column(&csv, "amplitude");
    assert_eq!(amplitudes.len(), 10);
    assert!((amplitudes[0] - 1.).abs() < 1e-8);
    assert!((amplitudes[1] - 1.).abs() < 1e-8);
    assert!((column(&csv, "phase_deg")[1] + 90.).abs() < 1e-6);
    d.run(&["-b", "-o", "batch.csv"]);
    assert_eq!(
        fs::read_to_string(d.0.with_file_name("batch.csv")).unwrap(),
        csv
    );
    let altered = Deck::new(
        &src.replace("v1 (out", "parameters a=1\nv1 (out")
            .replace("ampl=1", "ampl=a")
            .replace(
                tran,
                &format!("{tran}\na1 alter param=a value=2\nt2 tran stop=3u step=1u"),
            ),
    )
    .csv();
    assert_eq!(column(&altered, "time_s").len(), 7);
    assert!((column(&altered, "amplitude")[1] - 2.).abs() < 1e-8);
    let ac = Deck::new(
        &src.replace("dc=1", "dc=1 mag=1")
            .replace(tran, &format!("{tran}\nresponse ac freq=1M")),
    )
    .csv();
    check(&ac, "real(v(out))", &[1.]);
    assert_eq!(column(&ac, "amplitude").len(), 10);
    let swept = Deck::new(
        &src.replace("v1 (out", "parameters a=1\nv1 (out")
            .replace("ampl=1", "ampl=a")
            .replace(
                tran,
                &format!("sw sweep param=a values=[1 2] {{\n{tran}\n}}"),
            ),
    )
    .csv();
    let amplitudes = column(&swept, "amplitude");
    assert_eq!(amplitudes.len(), 20);
    assert!((amplitudes[1] - 1.).abs() < 1e-8 && (amplitudes[11] - 2.).abs() < 1e-8);
    let missing = Deck::new(&src.replace(tran, "")).output(&[]);
    assert_eq!(missing.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&missing.stderr).contains(".four requires a .tran analysis"));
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

fn mixed_divider(cards: &str) -> String {
    format!("simulator lang=spectre\no1 options tnom=27\nsimulator lang=spice\nV1 a 0 DC 1\nR1 a b 1k\n{cards}\n")
}

fn compatible(deck: &Deck) {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("compat")
        .arg(&deck.0)
        .output()
        .unwrap();
    let report = String::from_utf8(output.stdout).unwrap();
    assert!(
        output.status.success() && report.contains("0 unsupported, 0 silent ignores"),
        "{report}"
    );
}

#[test]
fn mixed_step_binds_passive_values_and_rejects_missing_targets() {
    let source = mixed_divider("R2 b 0 1k\n.step R1 1k 3k 1k\n.op");
    let dc = ["dc", "--probe", "v(b)"];
    for text in [
        source.clone(),
        source.replace("simulator lang=spectre\no1 options tnom=27\n", ""),
        source
            .replace(
                "R1 a b 1k",
                "simulator lang=spectre\nrq (a b) resistor r=1k\nsimulator lang=spice",
            )
            .replace("step R1", "step rq"),
    ] {
        check(&Deck::new(&text).run(&dc), "v(b)", &[0.5, 1. / 3., 0.25]);
    }
    let nested = source.replace(".op", ".param k=1\n.step param k list 1 2\n.op");
    check(
        &Deck::new(&nested).run(&dc),
        "v(b)",
        &[0.5, 0.5, 1. / 3., 1. / 3., 0.25, 0.25],
    );
    for target in ["nosuch", "param nosuch", "R9", "param R1"] {
        let out = Deck::new(&source.replace("step R1", &format!("step {target}"))).output(&dc);
        let err = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.code(), Some(3), "{err}");
        assert!(
            out.stdout.is_empty() && err.contains(".scs:7:") && err.contains("unknown .step"),
            "{err}"
        );
    }
    let local = source.replace(
        ".step R1",
        ".subckt cell a\n.param local=1k\nR3 a 0 {local}\n.ends\n.step param local",
    );
    assert_eq!(Deck::new(&local).output(&dc).status.code(), Some(3));
}

#[test]
fn mixed_step_rebinds_reactive_devices_in_ac_and_transient() {
    for (device, values, modifiers) in [
        ("C1", "1n 100n", ""),
        ("L1", "1m 10m", ""),
        ("L1", "1m 10m", " ic=0 m=2"),
    ] {
        let text = mixed_divider(&format!(
            "{device} b 0 1n{modifiers}\n.step {device} list {values}\n.ac lin 1 100k 100k"
        ))
        .replace("DC 1", "DC 1 AC 1");
        let csv = Deck::new(&text).run(&["ac", "--probe", "v(b)"]);
        let expected = text
            .replace(&format!("{device} b 0 1n"), &format!("{device} b 0 {{x}}"))
            .replace(&format!(".step {device}"), ".param x=1n\n.step param x");
        let reference = Deck::new(&expected).run(&["ac", "--probe", "v(b)"]);
        let values = column(&reference, "real(v(b))");
        assert_eq!(values.len(), 2);
        assert_ne!(values[0], values[1]);
        check(&csv, "real(v(b))", &values);
    }
    let pulse = mixed_divider("C1 b 0 1n\n.step C1 list 1n 100n\n.tran 1u 1u")
        .replace("DC 1", "PWL(0 0 1n 1)");
    let volts = column(&Deck::new(&pulse).run(&["sim", "--probe", "v(b)"]), "v(b)");
    assert!(
        matches!(volts.as_slice(), [a, b] if *a > 0.6 && *b < 0.02),
        "{volts:?}"
    );
}

#[test]
fn mixed_spice_library_selects_only_the_requested_relative_section() {
    let deck = Deck::new(&mixed_divider(
        ".include \"cells/part.inc\"\nR2 b 0 {rl}\n.op",
    ));
    let dir = deck.0.parent().unwrap().join("cells");
    fs::create_dir(&dir).unwrap();
    fs::write(dir.join("part.inc"), ".LIB \"device models.lib\" Ff\n").unwrap();
    let lib = dir.join("device models.lib");
    fs::write(
        &lib,
        "* models\n.lib tt\n.include missing.inc\n.endl tt\n.lib ff\n.param rl=3k\n.endl FF\n",
    )
    .unwrap();
    check(&deck.run(&["dc", "--probe", "v(b)"]), "v(b)", &[0.75]);
    check(&deck.csv(), "v(b)", &[0.75]);
    compatible(&deck);
    fs::write(dir.join("part.inc"), ".lib \"device models.lib\"\n+ ff\n").unwrap();
    check(&deck.run(&["dc", "--probe", "v(b)"]), "v(b)", &[0.75]);
    fs::write(&lib, ".lib tt\n.param rl=1k\n.endl\n").unwrap();
    let out = deck.output(&["dc", "--probe", "v(b)"]);
    let err = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.code(), Some(3));
    assert!(
        err.contains("part.inc:1") && err.contains("missing section ff"),
        "{err}"
    );
}

#[test]
fn mixed_dc_rebuilds_temperature_and_resistor_axes_for_cli_and_batch() {
    for (axis, expected) in [
        ("temp 27 127 50", vec![0.5, 0.6, 2. / 3.]),
        ("R1 1k 3k 1k", vec![0.5, 1. / 3., 0.25]),
        ("R1 LIST 3k 1k 3k", vec![0.25, 0.5, 0.25]),
        ("V1 1 2 1 temp 27 127 100", vec![0.5, 1., 2. / 3., 4. / 3.]),
        (
            "R1 1k 2k 1k temp 27 127 100",
            vec![0.5, 1. / 3., 2. / 3., 0.5],
        ),
    ] {
        let deck = Deck::new(&mixed_divider(&format!("R2 b 0 1k tc1=0.01\n.dc {axis}")));
        check(&deck.run(&["dc", "--probe", "v(b)"]), "v(b)", &expected);
        check(&deck.csv(), "v(b)", &expected);
        compatible(&deck);
    }
    let text = mixed_divider(".param R1=1k\nR2 b 0 {R1}\n.dc R1 1k 3k 1k");
    let dc = ["dc", "--probe", "v(b)"];
    check(&Deck::new(&text).run(&dc), "v(b)", &[0.5, 1. / 3., 0.25]);
    check(
        &Deck::new(&text.replace(".dc", ".step")).run(&dc),
        "v(b)",
        &[0.5, 2. / 3., 0.75],
    );
}

#[test]
fn mixed_temper_and_gaussian_draws_follow_the_spice_scope_and_trial() {
    let sweep = mixed_divider("R2 b 0 1k tc1=0.01\n.step temper list 27 77\n.op");
    check(
        &Deck::new(&sweep).run(&["dc", "--probe", "v(b)"]),
        "v(b)",
        &[0.5, 0.6],
    );
    for card in ["R2 b 0 {10*temper}", ".param rr={10*temper}\nR2 b 0 {rr}"] {
        let deck = Deck::new(&mixed_divider(&format!(".temp 27 77\n{card}\n.op")));
        check(
            &deck.run(&["dc", "--probe", "v(b)"]),
            "v(b)",
            &[270. / 1270., 770. / 1770.],
        );
    }
    let args = [
        "mc",
        "--probe",
        "v(b)",
        "--runs",
        "4",
        "--seed",
        "42",
        "--threads",
        "1",
    ];
    for expr in ["agauss(1k,10,3)", "gauss(1k,0.01,3)"] {
        for card in [
            format!("R2 b 0 {{{expr}}}"),
            format!(".param rr={{{expr}}}\nR2 b 0 {{rr}}"),
        ] {
            let mixed = mixed_divider(&format!("{card}\n.op"));
            let spice = format!(
                "divider\n{}\n.end",
                mixed.split_once("lang=spice\n").unwrap().1
            );
            let expected = column(&Deck::new(&spice).run(&args), "v(b)");
            assert_eq!(expected.len(), 4);
            assert_ne!(expected[0], expected[1]);
            assert_eq!(column(&Deck::new(&mixed).run(&args), "v(b)"), expected);
        }
    }
}

#[test]
fn spectre_current_and_line_multipliers_match_parallel_stamps() {
    let source = "simulator lang=spectre
parameters copies=2
Vs (in 0) vsource dc=0.8 mag=1
Rin (in o) resistor r=1k
Rx (o 0) resistor r=5k
R2 (z 0) resistor r=1k
a1 ac start=100M stop=100M dec=1";
    let ac = |cards: &str| Deck::new(&format!("{source}\n{cards}")).run(&["ac", "--probe", "v(o)"]);
    for device in [
        "(o 0 in 0) vccs gm=1e-4",
        "(o 0) cccs gain=0.1 probe=Vs",
        "(o 0) bsource i=v(o)*1e-4",
        "(o 0 in 0) relay vt1=0.1 vt2=0.2 ropen=1e9 rclosed=2000",
        "(o 0 in 0) svccs gain=1e-4 numer=[1] denom=[1 1n]",
        "(o z 0 0) mtline len=0.1 r=5 l=250n c=100p",
        "(o 0 z 0) tline z0=50 td=1n",
    ] {
        let expected = if device.contains(" tline ") {
            ac("Z1 (o 0 z 0) tline z0=25 td=1n")
        } else {
            ac(&format!("Z1 {device}\nZ2 {device}"))
        };
        let actual = ac(&format!("Z1 {device} m=copies"));
        for field in ["real(v(o))", "imag(v(o))"] {
            let reference = column(&expected, field);
            assert_eq!(reference.len(), 1);
            check(&actual, field, &reference);
        }
        let invalid = Deck::new(&format!("{source}\nZ1 {device} m=0"));
        let output = invalid.output(&["ac", "--probe", "v(o)"]);
        assert_eq!(output.status.code(), Some(3), "{device}");
        assert!(String::from_utf8_lossy(&output.stderr).contains("positive"));
    }
}

#[test]
fn spectre_relay_and_prbs_evaluate_scoped_expressions_before_lowering() {
    let relay = "simulator lang=spectre
parameters von=1
subckt switch (a b c) rc=10
S1 (a b c 0) relay vt1=von-1 vt2=von ropen=1T*von rclosed=2*rc
ends switch
V1 (c 0) vsource dc=2
V2 (a 0) vsource dc=1
X1 (a b c) switch rc=von/2
R1 (b 0) resistor r=1
d1 dc param=von values=[1 2]";
    check(
        &Deck::new(relay).run(&["dc", "--probe", "v(b)"]),
        "v(b)",
        &[0.5, 1. / 3.],
    );
    let sim = |args: &str| {
        let text = format!(
            "simulator lang=spectre
parameters tb=1n vhi=1.2
V1 (a 0) vsource type=prbs order=7 {args}
R1 (a 0) resistor r=1k
t1 tran stop=10n step=0.5n"
        );
        Deck::new(&text).run(&["sim", "--probe", "v(a)"])
    };
    let literal = sim("period=1n val0=0 val1=1.2 delay=0 rise=10p fall=10p");
    let volts = column(&literal, "v(a)");
    assert!(volts.contains(&1.2) && volts.contains(&0.));
    for rate in ["period=tb", "bitrate=1/tb"] {
        let param = sim(&format!(
            "{rate} val0=vhi-vhi val1=vhi delay=0*tb rise=tb/100 fall=tb/100"
        ));
        assert_eq!(column(&param, "v(a)"), volts);
    }
}

#[test]
fn spectre_dc_source_values_keep_order_reversals_and_duplicates() {
    for selector in ["dev=V1", "dev=V1 param=dc"] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
parameters vin=1
V1 (in 0) vsource dc=vin
R1 (in out) resistor r=1k
R2 (out 0) resistor r=1k
d1 dc {selector} values=[0 vin vin/2 vin/2 0]"
        ));
        let csv = deck.run(&["dc", "--probe", "v(out)"]);
        check(&csv, "source_value", &[0., 1., 0.5, 0.5, 0.]);
        check(&csv, "v(out)", &[0., 0.5, 0.25, 0.25, 0.]);
        check(&deck.csv(), "v(out)", &[0., 0.5, 0.25, 0.25, 0.]);
        compatible(&deck);
    }
}
