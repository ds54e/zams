//! Round 3 model and parameter regressions, including the additional power case.
use std::{fs, process::Command};

#[path = "../support/test_dir.rs"]
mod test_dir;

fn run(args: &[&str], body: &str) -> String {
    let dir = test_dir::create("dogfood-r3");
    fs::write(dir.join("test.sp"), format!("Round three\n{body}\n.end\n")).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(args)
        .arg("test.sp")
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    let stdout = String::from_utf8(result.stdout).unwrap();
    let stderr = String::from_utf8(result.stderr).unwrap();
    assert!(result.status.success(), "{body}\n{stdout}\n{stderr}");
    format!("{stdout}{stderr}")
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
        .map(|line| line.split(',').nth(index).unwrap().parse().unwrap())
        .collect()
}
fn close(x: f64, y: f64) {
    assert!((x - y).abs() <= 1e-6 * y.abs() + 1e-24, "{x:e} vs {y:e}");
}
fn op(body: &str, name: &str) -> f64 {
    column(&run(&["op"], &format!("{body}\n.op")), name)[0]
}

#[test]
fn power_chains_associate_to_the_left() {
    let csv = run(
        &["op"],
        ".param p={2^3^2}
V1 a 0 {p}
V2 x 0 2
B1 b 0 V=v(x)^3^2
E1 c 0 VALUE={v(x)**3**2}
R1 a 0 1k
R2 b 0 1k
R3 c 0 1k
.op",
    );
    for name in ["v(a)", "v(b)", "v(c)"] {
        assert_eq!(column(&csv, name), [64.]);
    }
    assert_eq!(op("V1 a 0 {2^(3^2)}", "v(a)"), 512.);
}

#[test]
fn signed_exponents_group_powers_in_sources_and_keep_parameter_precedence() {
    let deck = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/fixtures/issues/1352/gauss.sp"
    );
    for (bias, chain) in [("bias=3", 64.), ("bias=-3", 1. / 64.)] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["op", deck, "--set", bias])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        let csv = String::from_utf8(out.stdout).unwrap();
        let reference = column(&csv, "v(p)");
        close(reference[0], (-9_f64).exp());
        for node in ["v(b)", "v(e)"] {
            assert_eq!(column(&csv, node), reference, "{bias} {node}");
        }
        for node in ["v(named)", "v(literal)", "v(func)"] {
            assert_eq!(column(&csv, node), [1. / 512.], "{bias} {node}");
        }
        assert_eq!(column(&csv, "v(plus)"), [512.]);
        assert_eq!(column(&csv, "v(chain)"), [chain]);
        assert_eq!(column(&csv, "v(param)"), [1. / 64.]);
    }
}

#[test]
fn sized_resistor_uses_sheet_before_model_default() {
    for (instance, r) in [
        ("rm w=2u l=20u", 1000.),
        ("rm", 5000.),
        ("rm r=2k w=2u l=20u", 2000.),
    ] {
        close(
            op(
                &format!("V1 a 0 1\nR1 a 0 {instance}\n.model rm r rsh=100 r=5k"),
                "i(v1)",
            ),
            -1. / r,
        );
    }
}

#[test]
fn zero_sheet_resistance_uses_model_resistance_with_dimensions() {
    let body = "V1 a 0 1\nR1 a 0 rm w=2u l=20u\n.model rm r rsh=0 r=5k";
    close(op(body, "i(v1)"), -1. / 5000.);
}

#[test]
fn temperature_card_beats_option_in_either_order() {
    for directives in [
        ".temp 127\n.options temp=77",
        ".options temp=77\n.temp 127",
        ".if 1\n.temp 127\n.endif\n.options temp=77",
    ] {
        let body = format!("V1 a 0 1\nR1 a 0 1k tc1=1e-3\n{directives}");
        close(op(&body, "i(v1)"), -1. / 1100.);
        close(op(&format!("{body}\nB1 b 0 V=temper"), "v(b)"), 127.);
    }
}

#[test]
fn control_option_overrides_deck_temperature() {
    let body = "V1 a 0 1
R1 a 0 1k tc1=1e-3
B1 b 0 V=temper
.temp 127
.control
option temp=77
op
print v(b) i(v1)
.endc";
    let log = run(&[], body);
    for (name, expected) in [("v(b)", 77.), ("i(v1)", -1. / 1050.)] {
        let prefix = format!("{name} = ");
        let value = log
            .lines()
            .find_map(|line| line.strip_prefix(&prefix))
            .unwrap();
        close(value.parse().unwrap(), expected);
    }
    close(column(&run(&["op"], body), "v(b)")[0], 77.);
}

#[test]
fn control_temperature_changes_only_subsequent_runs() {
    let log = run(
        &[],
        ".param warm=77
.temp 127
B1 b 0 V=temper
.control
op
print v(b)
options temp={warm}
op
print v(b)
unset temp
op
print v(b)
.endc",
    );
    let temperatures: Vec<f64> = log
        .lines()
        .filter_map(|line| line.strip_prefix("v(b) = "))
        .map(|value| value.parse().unwrap())
        .collect();
    assert_eq!(temperatures, [127., 77., 127.]);
}

#[test]
fn nint_rounds_half_to_even_in_all_evaluators() {
    let csv = run(
        &["op"],
        "V1 a 0 {nint(0.5)}
V2 b 0 {nint(2.5)}
V3 c 0 {nint(4.5)}
V4 d 0 {nint(-2.5)}
V5 e 0 {nint(3.5)}
.op",
    );
    for (name, want) in [
        ("v(a)", 0.),
        ("v(b)", 2.),
        ("v(c)", 4.),
        ("v(d)", -2.),
        ("v(e)", 4.),
    ] {
        assert_eq!(column(&csv, name), [want]);
    }
    assert_eq!(op(".param p={nint(2.5)}\nV1 a 0 {p}", "v(a)"), 2.);
    assert_eq!(op("V1 x 0 2.5\nB1 b 0 V=nint(v(x))", "v(b)"), 2.);
    for body in [
        "V1 a 0 2.5\n.tran 1n 3n\n.meas tran rounded param='nint(2.5)'",
        "V1 a 0 2.5\n.control\nop\nlet rounded = nint(2.5)\nprint rounded\n.endc",
    ] {
        let out = run(&[], body);
        let x = out
            .lines()
            .find_map(|s| s.split_once("rounded = "))
            .unwrap()
            .1;
        assert_eq!(x.parse::<f64>().unwrap(), 2.);
    }
}

#[test]
fn sensitivity_uses_card_ohms_before_parallel_and_temperature_scaling() {
    for (extra, scale) in [("", 0.5), ("tc1=.005 temp=127", 0.75)] {
        let csv = run(
            &["sens", "--netlist"],
            &format!("V1 a 0 1\nR1 a b 2k {extra} m=2\nR2 b 0 1k\n.sens v(b)"),
        );
        let row = csv.lines().find(|s| s.starts_with("\"r1\",")).unwrap();
        let mut fields = row.split(',').skip(1);
        assert_eq!(fields.next().unwrap().parse::<f64>().unwrap(), 2000.);
        close(
            fields.next().unwrap().parse().unwrap(),
            -scale * 1000. / (1000_f64 + scale * 2000.).powi(2),
        );
    }
}

#[test]
fn sensitivity_uses_card_ohms_inside_multiplied_subcircuit() {
    let divider = |r| {
        format!(
            "V1 a 0 1
X1 a b s m=4
R2 b 0 1k
.subckt s p n
R1 p n {r}
.ends"
        )
    };
    let csv = run(
        &["sens", "--netlist"],
        &format!("{}\n.sens v(b)", divider(2000)),
    );
    let row = csv.lines().find(|s| s.starts_with("\"x1.r1\",")).unwrap();
    let mut fields = row.split(',').skip(1);
    assert_eq!(fields.next().unwrap().parse::<f64>().unwrap(), 2000.);
    let derivative = fields.next().unwrap().parse().unwrap();
    close(derivative, -1. / 9000.);
    let finite_difference = (op(&divider(2001), "v(b)") - op(&divider(1999), "v(b)")) / 2.;
    close(derivative, finite_difference);
}

#[test]
fn comparisons_and_conditional_parameters_keep_math_functions() {
    let csv = run(
        &["op"],
        ".param mode=2
.param angle={atan(1)}
.param pick={mode>1 ? 3 : 0}
.param z={mode>1 ? nint(2.5)+log10(10)+sgn(3)+pwr(-2,2)+limit(1,0,2)+tan(0)+atan2(0,1) : 0}
V1 a 0 {angle}
V2 b 0 {pick}
V3 c 0 {z}
.op",
    );
    close(column(&csv, "v(a)")[0], std::f64::consts::FRAC_PI_4);
    assert_eq!(column(&csv, "v(b)"), [3.]);
    assert_eq!(column(&csv, "v(c)"), [9.]);
}

#[test]
fn mos1_channel_thermal_and_flicker_spectra() {
    let noise = |fields: &str| {
        column(
            &run(
                &["noise", "--netlist"],
                &format!(
                    "Vdd dd 0 3
Rd dd d 5k
Vg g 0 dc 1.2 ac 1
M1 d g 0 0 nm w=10u l=2u
.model nm nmos level=1 vto=0.7 kp=100u lambda=0.03 {fields}
.noise v(d) Vg dec 1 1k 1meg"
                ),
            ),
            "output_psd",
        )
    };
    let white = noise("");
    assert_eq!(white.len(), 4);
    for psd in &white {
        close(psd.sqrt(), 1.243192e-8);
    }
    // ngspice-47, amplitude spectral density at 1 kHz.
    for (nlev, expected) in [(0, 3.462661e-6), (1, 1.548589e-6), (2, 5.238383e-8)] {
        let spectrum = noise(&format!("kf=1e-25 af=1 tox=10n nlev={nlev}"));
        close(spectrum[0].sqrt(), expected);
    }
    let total = noise("kf=1e-21 af=2 cox=3m");
    let g = 1. / 5000. + 0.03 * 62.5e-6 + 1e-12;
    let id = 62.5e-6 * (1. + 0.03 * (3. / 5000. - 62.5e-6) / g);
    for (i, p) in total.iter().enumerate() {
        let hz = 1e3 * 10_f64.powi(i as i32);
        close(*p - white[i], 1e-21 * id * id / (3e-3 * 4e-12 * hz * g * g));
    }
}

#[test]
fn negative_vh_and_ih_are_continuous() {
    for mode in ["conductance", "branch"] {
        for (drive, device) in [
            ("Vc c 0", "S1 b 0 c 0 sm\n.model sm sw vt=1 vh=-0.5"),
            (
                "Vc c 0 0\nI1 0 c",
                "W1 b 0 Vc sm\n.model sm csw it=1 ih=-0.5",
            ),
        ] {
            let deck = |control: &str| {
                format!(
                    ".options switch={mode}
V1 a 0 1
R1 a b 1k
{drive} {control}
{device} ron=1 roff=100k"
                )
            };
            let at = |x: f64| op(&deck(&x.to_string()), "v(b)");
            close(at(2.), 1. / 1001.);
            close(at(0.), 100. / 101.);
            close(at(1.), 1. / (1. + 1000. * 0.500005));
            assert!(at(0.99) > at(1.) && at(1.) > at(1.01));
            let ac = run(
                &["ac", "--probe", "v(b)"],
                &format!("{}\n.ac lin 2 1k 2k", deck("1 ac 1")),
            );
            close(
                column(&ac, "real(v(b))")[0],
                -1e-3 * 0.99999 / 0.501005_f64.powi(2),
            );
            let noise = run(
                &["noise"],
                &format!("{}\n.noise v(b) v1 lin 2 1k 2k", deck("1")),
            );
            close(
                column(&noise, "output_psd")[0],
                4. * 1.380649e-23 * 300.15 / 0.501005,
            );
            let tran = run(
                &["tran", "--probe", "v(b)", "--netlist"],
                &format!("{}\n.tran 1n 10n", deck("PWL(0 0 10n 2)")),
            );
            let values = column(&tran, "v(b)");
            close(values[0], 100. / 101.);
            close(values[9], 1. / 1001.);
        }
    }
}

#[test]
fn voltage_switch_initial_state_selects_hysteresis_branch() {
    for (x, state, want) in [
        (0, "OFF", 100. / 101.),
        (1, "ON", 0.5),
        (1, "off", 100. / 101.),
        (2, "OFF", 0.5),
    ] {
        let text = format!(
            "V1 a 0 1
R1 a b 1k
Vc c 0 {x}
S1 b 0 c 0 sm {state}
.model sm sw vt=1 vh=0.3 ron=1k roff=100k"
        );
        close(op(&text, "v(b)"), want);
    }
}

#[test]
fn omitted_mos_level_defaults_to_one() {
    for (kind, sign) in [("nmos", 1), ("pmos", -1)] {
        let text = format!(
            "Vd d 0 {}\nVg g 0 {}\nM1 d g 0 0 nm w=10u l=1u\n.model nm {kind} vto={} kp=100u",
            3 * sign,
            2 * sign,
            0.7 * f64::from(sign)
        );
        close(op(&text, "i(vd)"), -0.845e-3 * f64::from(sign));
    }
}

#[test]
fn current_controlled_polynomials() {
    let csv = run(
        &["op"],
        "V1 a 0 2
R1 a 0 1k
V2 c 0 3
R2 c 0 1k
F1 0 o POLY(2) V1 V2 0 1 2
Ro o 0 1k
H1 p 0 POLY(1) V1 0 1k 1meg
Rp p 0 1k
.op",
    );
    close(column(&csv, "v(o)")[0], -8.);
    close(column(&csv, "v(p)")[0], 2.);
}

#[test]
fn independent_sources_accept_equals_for_dc_and_ac() {
    for (src, want) in [("V1 a 0 dc=5 ac=1", 1.), ("I1 0 a DC = 5m AC=2m", 2.)] {
        let text = format!("{src}\nR1 a 0 1k");
        close(op(&text, "v(a)"), 5.);
        let csv = run(
            &["ac", "--probe", "v(a)"],
            &format!("{text}\n.ac lin 2 1 2"),
        );
        assert_eq!(column(&csv, "magnitude"), [want, want]);
    }
}

#[test]
fn ngspice_nested_current_alias_in_law_and_save() {
    let text = ".subckt s a
V9 a x 0
R1 x 0 1k
.ends
V1 a 0 1
X1 a s
B1 b 0 V=1k*i(v.x1.v9)
R2 b 0 1k";
    close(op(text, "v(b)"), 1.);
    for name in ["i(v.x1.v9)", "i(x1.v9)"] {
        close(op(&format!("{text}\n.save {name}"), name), 1e-3);
    }
}

#[test]
fn resistor_flicker_metadata_allows_direct_non_noise_runs() {
    let body = "V1 a 0 1 ac 1\nR1 a b 1k\nR2 b 0 1k rm\n.model rm r kf=1e-10 af=2";
    close(op(body, "v(b)"), 0.5);
    for analysis in [".op", ".tran 1n 3n", ".ac lin 2 1k 2k"] {
        let log = run(&[], &format!("{body}\n{analysis}"));
        assert!(log.contains("point"), "{log}");
    }
}
