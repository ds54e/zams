//! CLI regressions for passive model binding, expressions and MX print samples.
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
    fn new(body: &str) -> Self {
        let d = Self(test_dir::create("zams-dogfood"));
        fs::write(d.0.join("test.sp"), format!("dogfood\n{body}\n.end\n")).unwrap();
        d
    }

    fn run(&self, args: &[&str]) -> (String, String) {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        let data = String::from_utf8(out.stdout).unwrap();
        assert!(out.status.success(), "{args:?}\n{log}\n{data}");
        (data, log)
    }

    fn voltage(&self, node: &str) -> f64 {
        let (data, _) = self.run(&[
            "dc",
            "--netlist",
            "test.sp",
            "--probe",
            &format!("v({node})"),
        ]);
        data.lines().last().unwrap().parse().unwrap()
    }
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() < 1e-12,
        "{actual:e} vs {expected:e}"
    );
}

#[test]
fn resistor_model_and_value_in_either_order() {
    let deck = Deck::new(
        ".model rp r tc1=0.01
.temp 77
.param base=500
R1 a 0 rp 1k
R2 b 0 1k rp
R3 c 0 rp {base * 2}
R4 d 0 {base * 2} rp
.subckt pair x y params: rval=10
.model rp r tc1=0.02
R5 x 0 rp {rval + 100}
R6 y 0 {rval + 100} rp
.ends
X1 e f pair rval=900
I1 0 a 1m
I2 0 b 1m
I3 0 c 1m
I4 0 d 1m
I5 0 e 1m
I6 0 f 1m
.op",
    );
    for node in ["a", "b", "c", "d"] {
        close(deck.voltage(node), 1.5);
    }
    for node in ["e", "f"] {
        close(deck.voltage(node), 2.);
    }
}

#[test]
fn sheet_resistor_narrow_and_short_are_per_side() {
    // At 1 mA, ngspice-47 gives 1.25 V and 0.08 V for the first two.
    let body = ".model rn r rsh=100 narrow=0.1u
.model rs r rsh=100 short=0.1u
.model both r rsh=100 narrow=0.1u short=0.2u
I1 0 a 1m
I2 0 b 1m
I3 0 c 1m
R1 a 0 rn w=1u l=10u
R2 b 0 rs w=1u l=1u
R3 c 0 both w=1u l=2u";
    let expected = [("a", 1.25), ("b", 0.08), ("c", 0.2)];
    for options in ["", ".options res2dw=1"] {
        let deck = Deck::new(&format!("{body}\n{options}\n.op"));
        for (node, value) in expected {
            close(deck.voltage(node), value);
        }
    }
    let circuit = zams_solve::parse_netlist(body).unwrap();
    let x = circuit.dc(0., &Default::default()).unwrap();
    for (node, value) in expected {
        close(x[circuit.node(node).unwrap().0], value);
    }
}

#[test]
fn resistor_alias_order_and_legacy_edge_counts_agree_in_both_readers() {
    for (fields, normal, legacy) in [
        ("dw=1 narrow=2 dlr=2 short=1", 400., 400.),
        ("narrow=1 dw=2 short=2 dlr=1", 400., 225.),
        ("dw=1 narrow=2 short=2 dlr=1", 400., 450.),
        ("narrow=1 dw=2 dlr=2 short=1", 400., 200.),
        ("dw=1 narrow=1 dw=2 dl=8 dlr=1", 400., 225.),
        ("dlr=2 short=1 dl={unused} narrow=2", 400., 400.),
    ] {
        for (options, expected) in [("", normal), (".options res2dw=0", legacy)] {
            let body = format!(
                ".model film r(rsh=100 {fields})\nR1 a 0 film l=10 w=6\nI1 0 a 1\n{options}"
            );
            let deck = Deck::new(&format!("{body}\n.op"));
            let (out, log) = deck.run(&["dc", "--netlist", "test.sp", "--probe", "v(a)"]);
            assert!(!log.contains("ngspice-47 ignores dl"), "{log}");
            close(out.lines().last().unwrap().parse().unwrap(), expected);
            let circuit = zams_solve::parse_netlist(&body).unwrap();
            let x = circuit.dc(0., &Default::default()).unwrap();
            close(x[circuit.node("a").unwrap().0], expected);
        }
    }
}

#[test]
fn resistor_dl_fallback_warns_once_per_declaration() {
    for (option, expected) in [("", 400.), (".options res2dw=0", 225.)] {
        let deck = Deck::new(&format!(
            ".model film r(rsh=100 dl=1 dw=2)
R1 a 0 film l=10 w=6
R2 b 0 film l=10 w=6
I1 0 a 1
{option}
.op"
        ));
        let (out, log) = deck.run(&["dc", "--netlist", "test.sp", "--probe", "v(a)"]);
        assert_eq!(log.matches("ngspice-47 ignores dl").count(), 1, "{log}");
        close(out.lines().last().unwrap().parse().unwrap(), expected);
    }
}

fn csv_samples(data: &str) -> impl Iterator<Item = (f64, f64)> + '_ {
    data.lines().skip(1).map(|row| {
        let (time, value) = row.split_once(',').unwrap();
        (time.parse().unwrap(), value.parse().unwrap())
    })
}

fn check_ramp(mut samples: impl Iterator<Item = (f64, f64)>, recorded: bool) {
    if recorded {
        assert_eq!(samples.next(), Some((0., 0.)));
    }
    let mut count = 0;
    for (time, value) in samples {
        count += 1;
        close(time * 1e9, count as f64 * 5.);
        // The last knot owns the endpoint. The following sample starts
        // five nanoseconds into the next ramp.
        close(value, ((count - 1) % 20 + 1) as f64 / 20.);
    }
    assert_eq!(count, 200);
}

#[test]
fn mx_periodic_pwl_print_grid_agrees_with_find() {
    let deck = Deck::new(
        "V1 a 0 PWL(0 0 100n 1) r=0
R1 a 0 1k
.tran 5n 1u
.meas tran f105 FIND v(a) AT=105n",
    );
    let args = |preset| {
        [
            "sim",
            "--netlist",
            "test.sp",
            "--preset",
            preset,
            "--probe",
            "v(a)",
        ]
    };
    for preset in ["cx", "ax", "mx"] {
        let (csv, log) = deck.run(&args(preset));
        let measured = log.lines().find_map(|s| s.strip_prefix("f105 = ")).unwrap();
        close(measured.parse().unwrap(), 0.05);
        check_ramp(csv_samples(&csv), false);
    }
    deck.run(
        &[
            &args("mx")[..],
            &[
                "--wave-out",
                "run.zwf",
                "--raw-out",
                "run.raw",
                "--raw-ascii",
            ],
        ]
        .concat(),
    );
    let (wave, _) = deck.run(&["wave", "export", "run.zwf", "--format", "csv"]);
    check_ramp(csv_samples(&wave), true);
    let raw = fs::read_to_string(deck.0.join("run.raw")).unwrap();
    let mut fields = raw.split_once("Values:").unwrap().1.split_whitespace();
    check_ramp(
        std::iter::from_fn(|| {
            fields.next()?;
            Some((
                fields.next().unwrap().parse().unwrap(),
                fields.next().unwrap().parse().unwrap(),
            ))
        }),
        true,
    );
}

#[test]
fn periodic_pwl_reset_drives_nonlinear_charge_on_all_presets() {
    let gate = "V1 a 0 PWL(0 0 100n 1.8) r=0
Vdd d 0 1.8
M1 o a 0 0 nm w=2u l=1u
.model nm nmos level=1 vto=0.5 kp=100u cgso=1e-10 cgdo=1e-10 tox=10n
Cl o 0 10f";
    let inverter = "M2 o a d d pm w=4u l=1u
.model pm pmos level=1 vto=-0.5 kp=40u cgso=1e-10 cgdo=1e-10 tox=10n";
    let clamp = "V1 a 0 PWL(0 0 100n 1) r=0
C1 a o 1p
R1 o 0 1k
D1 o 0 dm
.model dm d is=1e-14 cjo=1p tt=1n";
    for (body, expected) in [
        (format!("{gate}\n{inverter}"), 1.799..=1.801),
        (format!("{gate}\nR2 d o 10k"), 1.799..=1.801),
        (clamp.to_owned(), -0.04..=-0.02),
    ] {
        let deck = Deck::new(&format!("{body}\n.tran 5n 500n"));
        for preset in ["cx", "ax", "mx"] {
            let (csv, _) = deck.run(&[
                "sim",
                "--netlist",
                "test.sp",
                "--preset",
                preset,
                "--probe",
                "v(o)",
            ]);
            let rows: Vec<_> = csv_samples(&csv).collect();
            assert_eq!(rows.len(), 100, "{preset}\n{body}");
            let (time, value) = rows[20];
            close(time * 1e9, 105.);
            assert!(expected.contains(&value), "{preset}: {value} V\n{body}");
        }
    }
}

#[test]
fn nint_rounds_ties_to_even_in_parameters() {
    let deck = Deck::new(
        ".param g={nint(2.5)}
.param h={nint(0.5)}
.param i={nint(-2.5)}
V1 a 0 {g}
V2 b 0 {h}
V3 c 0 {i}
.op",
    );
    close(deck.voltage("a"), 2.);
    close(deck.voltage("b"), 0.);
    close(deck.voltage("c"), -2.);
}

#[test]
fn nint_rounds_ties_to_even_in_voltage_sources() {
    let deck = Deck::new("V1 a 0 {nint(2.5)}\n.op");
    close(deck.voltage("a"), 2.);
}

#[test]
fn control_nint_and_round_handle_ties_differently() {
    let deck = Deck::new(
        "V1 a 0 1
.control
let pos = nint(2.5)
let half = nint(0.5)
let neg = nint(-2.5)
let away = round(2.5)
echo $&pos $&half $&neg $&away
.endc",
    );
    let (data, _) = deck.run(&["--batch", "test.sp"]);
    let values: Vec<f64> = data
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(values, [2., 0., -2., 3.]);
}

#[test]
fn user_functions_keep_builtins_in_parameters_and_live_sources() {
    for (expr, expected) in [
        ("log10(100)", 2.),
        ("atan(1)", std::f64::consts::FRAC_PI_4),
        ("atan2(1,-1)", 3. * std::f64::consts::FRAC_PI_4),
        ("tan(pi/4)", 1.),
        ("pwr(-2,3)", 8.),
        ("pwrs(-2,3)", -8.),
        ("sgn(-2)", -1.),
        ("sgn(0)", 0.),
        ("nint(-1.5)", -2.),
        ("nint(0.5)", 0.),
        ("nint(2.5)", 2.),
        ("nint(-2.5)", -2.),
        ("limit(5,1,3)", 3.),
        ("hypot(3,4)", 5.),
        ("min(7,3,4)", 3.),
    ] {
        let deck = Deck::new(&format!(
            ".func dbl(x) {{2*x}}\n.param g={{{expr}}}\nV1 a 0 {{dbl(g)}}\nR1 a 0 1k\n.op"
        ));
        close(deck.voltage("a"), 2. * expected);
    }
    let deck = Deck::new(
        ".func dbl(x) {2*x}
.func log10(x) {dbl(x)}
.param g={log10(3)+hypot(3,4)}
V1 in 0 2
B1 a 0 V={g+log10(v(in))+atan(v(in)/2)}
.op",
    );
    close(deck.voltage("a"), 15. + std::f64::consts::FRAC_PI_4);

    let deck = Deck::new(
        ".func dbl(x) {2*x}
V1 in 0 2
B1 a 0 V={log10(50*v(in))+atan(v(in)/2)+pwr(-v(in),3)+sgn(-v(in))+nint(0.75*v(in))}
.op",
    );
    close(deck.voltage("a"), -5. + std::f64::consts::FRAC_PI_4);
}

#[test]
fn issue_1452_pwl_wrap_with_unrelated_junction_charge() {
    for (method, step) in [("trap", "1u"), ("be", "100n"), ("trbdf2", "100n")] {
        let deck = Deck::new(&format!(
            "Vu u 0 PWL(0 0 10u 1) r=0
R1 u a 1k
C1 a 0 1n
D9 0 s9 dm
V9 s9 0 1
.model dm D(cjo=1p)
.tran {step} 50u
.meas tran u3 FIND v(u) AT=10.003u
.meas tran tfall WHEN v(u)=0.5 FALL=1"
        ));
        let run = |threads| {
            let (_, log) = deck.run(&["sim", "test.sp", "--method", method, "--threads", threads]);
            let [u, fall] = ["u3 = ", "tfall = "].map(|prefix| {
                log.lines()
                    .find_map(|line| line.strip_prefix(prefix))
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
            });
            close(u, 0.0003);
            close(fall * 1e6, 10.);
            [u.to_bits(), fall.to_bits()]
        };
        let reference = run("1");
        for workers in ["4", "8"] {
            assert_eq!(reference, run(workers));
        }
    }
}

#[test]
fn mixed_model_operands_are_typed_and_unknown_fields_warn_once() {
    for dw in [r#""-tol/2-delta/2""#, r#"{"-tol/2-delta/2"}"#] {
        let deck = Deck::new(&format!(
            ".param tol=1 delta=1 rp=100 slope=0
.model film r rsh=rp tc1r=slope dw={dw} extension={{unknown_symbol+1}}
R1 a 0 film l=10 w=6
R2 b 0 film l=10 w=6
I1 0 a 1
.op"
        ));
        let (out, log) = deck.run(&["dc", "--netlist", "test.sp", "--probe", "v(a)"]);
        assert_eq!(
            log.matches("unknown r model parameter extension").count(),
            1,
            "{log}"
        );
        close(out.lines().last().unwrap().parse().unwrap(), 125.);
    }
}

#[test]
fn model_warnings_are_stable_across_sweep_points() {
    let deck = Deck::new(
        ".param width=6
.step param width list 6 8 10
.model f r rsh=100 dl=1 dw=2 extension={missing}
R1 a 0 f l=10 w=width
R2 b 0 f l=10 w=width
I1 0 a 1
.op",
    );
    let (out, log) = deck.run(&["dc", "--netlist", "test.sp", "--probe", "v(a)"]);
    for warning in [
        "unknown r model parameter extension",
        "ngspice-47 ignores dl",
    ] {
        assert_eq!(log.matches(warning).count(), 1, "{log}");
    }
    assert_eq!(out.lines().count(), 4);
    for ((_, voltage), expected) in csv_samples(&out).zip([400., 200., 400. / 3.]) {
        close(voltage, expected);
    }
}
