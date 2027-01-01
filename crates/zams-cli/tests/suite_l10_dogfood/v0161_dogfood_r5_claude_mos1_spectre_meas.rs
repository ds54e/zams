//! Round 5 regressions. Numerical SPICE references use ngspice-47.
use std::{fs, path::PathBuf, process::Command};

#[allow(dead_code)]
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
        let dir = test_dir::create("dogfood-r5");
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
        data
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

fn measure(log: &str, name: &str) -> f64 {
    log.split(&format!(".meas {name} = "))
        .nth(1)
        .unwrap_or_else(|| panic!("{name} in {log}"))
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

fn close(value: f64, expected: f64, tol: f64) {
    assert!(
        (value - expected).abs() <= tol,
        "{value:e} vs {expected:e} (tolerance {tol:e})"
    );
}

#[test]
fn mos1_gate_charge_partition() {
    let inverter = Deck::new(
        "MOS1 gate charge
Vdd v 0 3
Vi i 0 PULSE(0 3 10n 1n 1n 100n 1u)
Rg i g 10k
Rd v d 5k
M1 d g 0 0 nm w=100u l=2u
.model nm nmos level=1 vto=0.5 kp=50u tox=10n
.tran 0.1n 60n
.meas tran vd12 FIND v(d) AT=12n
.meas tran vdmax MAX v(d)
.end
",
    )
    .run(&[]);
    close(measure(&inverter, "vd12"), 2.18769, 0.004);
    close(measure(&inverter, "vdmax"), 3., 1e-6);

    // At 1 V/us the independent terminal currents directly give the
    // capacitances. Suppress the conductive channel and junction shunts.
    let ramp = Deck::new(
        "ramp
Vd d 0 3
Vs s 0 0
Vb b 0 0
Vg g 0 pwl(0 0 3u 3)
M1 d g s b nm w=100u l=2u
.model nm nmos level=1 vto=0.5 kp=0 tox=10n is=0 gmin=0
.tran 1n 2u
.meas tran ig find i(vg) at=1.5u
.meas tran id find i(vd) at=1.5u
.meas tran ib find i(vb) at=0.45u
.meas tran iss find i(vs) at=0.45u
.end
",
    )
    .run(&[]);
    for (key, expected) in [
        ("ig", -460.417e-9),
        ("id", 0.),
        ("ib", 57.5529e-9),
        ("iss", 383.683e-9),
    ] {
        close(measure(&ramp, key), expected, 1e-11);
    }

    // In triode, changing the active source exchanges the two gate shares.
    for (model, gate, drain, source, id) in [
        ("nmos", 1.5, 0.5, 0., 1.607166e-6),
        ("nmos", 1.5, 0., 0.5, 2.571466e-6),
        ("pmos", -1.5, -0.5, 0., 1.607166e-6),
    ] {
        let deck = Deck::new(&format!(
            "Gate partition in triode
Vd d 0 {drain}
Vs s 0 {source}
Vb b 0 0
Vg g 0 {gate} ac 1
M1 d g s b nm w=100u l=2u
.model nm {model} level=1 vto={} kp=0 tox=10n is=0
.ac lin 2 1meg 2meg
.end
",
            gate / 3.
        ));
        let csv = deck.run(&["ac", "--probe", "i(vd)"]);
        close(column(&csv, "imag(i(vd))")[0], id, 1e-12);
    }
}

#[test]
fn mos1_meyer_uic_checks_unrelated_rc() {
    let rc = Deck::new(
        "RC sharing only the ideal supply with the gate
Vin in 0 1
Rz in z 1k
Cz z 0 10p ic=0
.model n nmos(level=1 vto=0.6 tox=10n)
M1 0 in 0 0 n W=10u L=1u
.tran 2u 100u uic
.meas tran v10 find v(z) at=10n
.end
",
    );
    for method in ["trap", "gear", "trbdf2", "be"] {
        let result = json::parse(&rc.run(&["sim", "--method", method, "--json"]));
        let v10 = result["runs"].array()[0]["measurements"]["v10"].number();
        close(v10, 1. - (-1_f64).exp(), 0.01);
    }
}

#[test]
fn mos1_meyer_uic_checks_rc_on_gate_and_drain() {
    // A steady load puts the RC current below the supply's relative
    // tolerance. Only the MOS terminal can reliably limit the first step.
    for pins in ["0 z 0", "z 0 0"] {
        let rc = Deck::new(&format!(
            "RC on a Meyer terminal
Vin in 0 1
Iload in 0 10
Rz in z 1k
Cz z 0 10p ic=0
.model n nmos(level=1 vto=0.6 tox=10n)
M1 {pins} 0 n W=10u L=1u
.tran 2u 100u uic
.meas tran v10 find v(z) at=10n
.end
"
        ));
        for method in ["trap", "gear", "trbdf2", "be"] {
            let result = json::parse(&rc.run(&["sim", "--method", method, "--json"]));
            let v10 = result["runs"].array()[0]["measurements"]["v10"].number();
            close(v10, 1. - (-1_f64).exp(), 0.01);
        }
    }
}

fn meyer_drain(load: &str, probe: &str, first: f64, later: f64, other: f64) {
    let deck = Deck::new(&format!(
        "Meyer charge sharing on the physical drain
Vdd v 0 3
Vi g 0 2
MN d g v 0 nm w=10u l=1u
{load}
.model nm nmos level=1 vto=0.6 kp=100u tox=10n
.tran 5p 5n uic
.meas tran first find v(d) at=50f
.meas tran other find v({probe}) at=50f
.meas tran later find v(d) at=1n
.end
"
    ));
    for method in ["trap", "gear", "trbdf2", "be"] {
        let result = json::parse(&deck.run(&["sim", "--method", method, "--json"]));
        let values = &result["runs"].array()[0]["measurements"];
        close(values["first"].number(), first, 2e-6);
        close(values["other"].number(), other, 4e-6);
        close(values["later"].number(), later, 5e-5);
    }
}

#[test]
fn mos1_meyer_uic_drain_ammeter_and_coupled_nodes() {
    // Each load presents 50 fF and 10 kohm at d. The two series capacitors
    // split the jump equally, as do the resistors sensing the drain.
    for (load, ratio) in [
        ("R1 d 0 10k\nVd d d2 0\nC1 d2 0 50f", 1.),
        ("R1 d 0 10k\nC1 d d2 100f\nC2 d2 0 100f", 0.5),
        ("R1 d d2 5k\nR2 d2 0 5k\nC1 d 0 50f", 0.5),
        ("R1 d 0 10k\nE1 d2 0 d 0 2\nC1 d 0 50f", 2.),
    ] {
        meyer_drain(load, "d2", 0.374658, 0.961246, ratio * 0.374658);
    }
}

#[test]
fn mos1_meyer_uic_capacitor_ic_across_drain_and_gate() {
    // The branch IC sets Qdg. With the gate driven to 2 V the capacitor
    // alone would put d at 0.5 V. Include the intrinsic Meyer impulse.
    meyer_drain(
        "R1 d 0 10k\nC1 d g 50f ic=-1.5",
        "g",
        0.780788,
        0.961387,
        2.,
    );
}

#[test]
fn mos1_meyer_uic_initializes_switch_controls_and_supply() {
    let switches = Deck::new(
        "controls inside the hysteresis band
V1 v 0 1
Vc c 0 0.5
Vs v sense 0
Rs sense 0 1k
S1 v a c 0 sw on
W1 v b Vs cs on
Ra a 0 1k
Rb b 0 1k
Ca a 0 1p
Cb b 0 1p
M1 d g 0 0 n W=10u L=1u
Rg g 0 1k
Rd d v 10k
.model n nmos(level=1 vto=0.6 tox=10n)
.model sw sw vt=.5 vh=.2 ron=1k roff=1meg
.model cs csw it=1m ih=.2m ron=1k roff=1meg
.tran 1n 100n uic
.assert v(v) min=0.9
.meas tran va find v(a) at=50n
.meas tran vb find v(b) at=50n
.end
",
    );
    let result = json::parse(&switches.run(&["sim", "--json"]));
    for name in ["va", "vb"] {
        close(
            result["runs"].array()[0]["measurements"][name].number(),
            0.5,
            1e-6,
        );
    }
}

#[test]
fn mos1_meyer_uic_ideal_gate_and_initial_charge() {
    let follower = "Meyer charge sharing at startup
Vdd v 0 3
Vi i 0 2
MN v i a 0 nm w=10u l=1u
R1 a 0 10k
C1 a 0 50f
.model nm nmos level=1 vto=0.6 kp=100u tox=10n
.tran 5p 5n uic
.meas tran first find v(a) at=50f
.meas tran later find v(a) at=1n
.end
";
    let result = Deck::new(follower).run(&[]);
    // The first ngspice-47 sample includes the impulse through Cgs.
    close(measure(&result, "first"), 0.374658, 2e-6);
    close(measure(&result, "later"), 0.961246, 2e-5);

    // The active source reverses between the declared IC and the first
    // solved bias. The two endpoint capacitances belong to physical pins.
    let floating = follower.replace("Vi i 0 2", "Ri i 0 100k\nCi i 0 50f\n.ic v(i)=3 v(a)=1");
    let result = Deck::new(&floating).run(&[]);
    close(measure(&result, "first"), 1.110514, 1e-5);
    close(measure(&result, "later"), 2.01930, 1e-3);
}

#[test]
fn mos1_meyer_uic_cmos_inverter() {
    let result = Deck::new(
        "Meyer CMOS inverter
Vdd v 0 3
Vi i 0 PULSE(0 3 1n 0.1n 0.1n 2n 10n)
MP a i v v pm w=20u l=1u
MN a i 0 0 nm w=10u l=1u
C1 a 0 50f
.model nm nmos level=1 vto=0.6 kp=100u tox=10n
.model pm pmos level=1 vto=-0.7 kp=40u tox=10n
.tran 5p 5n uic
.meas tran startup find v(a) at=50p
.meas tran edge find v(a) at=1.15n
.meas tran low find v(a) at=2n
.meas tran high find v(a) at=4n
.end
",
    )
    .run(&[]);
    close(measure(&result, "startup"), 1.71784, 0.004);
    close(measure(&result, "edge"), 0.831453, 0.003);
    close(measure(&result, "low"), 0., 1e-7);
    close(measure(&result, "high"), 3., 1e-6);
}

#[test]
fn mos1_meyer_uic_floating_source_pair() {
    // The shared source has no independent storage. Its Newton voltage
    // can cross the entire depletion ramp on the first correction.
    let result = Deck::new(
        "Differential pair
Vdd v 0 3
I1 s 0 100u
Vp p 0 1.6
Vn n 0 1.5
M1 a p s 0 nm w=10u l=1u
M2 b n s 0 nm w=10u l=1u
R1 v a 10k
R2 v b 10k
C1 a 0 50f
C2 b 0 50f
.model nm nmos level=1 vto=0.6 kp=100u tox=10n
.tran 5p 5n uic
.meas tran va find v(a) at=5n
.meas tran vb find v(b) at=5n
.end
",
    )
    .run(&[]);
    // Once settled, the two load currents must sum to the tail current.
    let (a, b) = (measure(&result, "va"), measure(&result, "vb"));
    assert!(a < b);
    close((6. - a - b) / 1e4, 100e-6, 0.1e-6);
}

#[test]
fn mos1_meyer_unloaded_inverter_chains() {
    for n in [1, 10, 20] {
        let mut text = String::from(
            "Unloaded chain
Vdd v 0 3
Vi n0 0 PULSE(0 3 1n 0.1n 0.1n 10n 20n)
.model nm nmos level=1 vto=0.6 kp=100u tox=10n
.model pm pmos level=1 vto=-0.7 kp=40u tox=10n
",
        );
        for i in 0..n {
            let j = i + 1;
            text.push_str(&format!(
                "MP{i} n{j} n{i} v v pm w=20u l=1u\nMN{i} n{j} n{i} 0 0 nm w=10u l=1u\n"
            ));
        }
        text.push_str(&format!(".tran 20p 20n\n.meas tran before find v(n{n}) at=0.9n\n.meas tran during find v(n{n}) at=8n\n.meas tran after find v(n{n}) at=19n\n.end\n"));
        let result = Deck::new(&text).run(&[]);
        let initial = if n % 2 == 1 { 3. } else { 0. };
        close(measure(&result, "before"), initial, 1e-5);
        close(measure(&result, "during"), 3. - initial, 1e-5);
        close(measure(&result, "after"), initial, 1e-5);
    }
}

// Perturb input cards independently of the sensitivity implementation. The
// gate resistor makes the output depend on the intrinsic gate current.
fn check_meyer_sensitivities(transient: Option<&str>, model: &str, tolerance: f64) {
    let ac = transient.is_none();
    let (drive, analysis, sense, args): (_, _, _, &[_]) = match transient {
        Some(analysis) => (
            "PULSE(0 3 1n 1n 1n 20n 50n)",
            analysis,
            ".sens v(d)",
            &["sens", "--analysis", "tran"],
        ),
        None => (
            "1.2 AC 1",
            ".ac lin 1 20meg 20meg",
            ".sens v(d) ac lin 1 20meg 20meg",
            &["sens"],
        ),
    };
    let base = format!(
        "Meyer sensitivities
Vdd v 0 3
Vg i 0 {drive}
Rg i g 10k
R1 v d 2k
M1 d g 0 0 nm w=100u l=2u
.model nm nmos level=1 {model} tox=10n
"
    );
    let deck = Deck::new(&format!(
        "{base}{}\n{sense}\n.end\n",
        transient.unwrap_or_default()
    ));
    let csv = deck.run(args);
    if analysis.contains("trbdf2") {
        assert_eq!(
            csv,
            deck.run(&["sens", "--analysis", "tran", "--checkpoints", "8"])
        );
    }
    for (axis, literal, nominal) in [
        ("w", "100u", 100e-6),
        ("l", "2u", 2e-6),
        ("tox", "10n", 10e-9),
    ] {
        let label = format!("\"m1.{axis}\",");
        let row = csv
            .lines()
            .find_map(|line| line.split_once(&label))
            .unwrap_or_else(|| panic!("{label} missing from {csv}"))
            .1;
        let mut fields = row.split(',').map(|v| v.parse::<f64>().unwrap());
        close(fields.next().unwrap(), nominal, nominal * 1e-12);
        let delta = nominal * 1e-3;
        let solve = |value| {
            let input = base.replace(&format!("{axis}={literal}"), &format!("{axis}={value}"));
            let deck = Deck::new(&format!("{input}{analysis}\n.end\n"));
            if ac {
                let data = deck.run(&["ac", "--probe", "v(d)"]);
                vec![
                    column(&data, "real(v(d))")[0],
                    column(&data, "imag(v(d))")[0],
                ]
            } else {
                let data = deck.run(&["sim", "--probe", "v(d)"]);
                vec![*column(&data, "v(d)").last().unwrap()]
            }
        };
        for (hi, lo) in solve(nominal + delta)
            .into_iter()
            .zip(solve(nominal - delta))
        {
            let fd = (hi - lo) / (2. * delta);
            let derivative = fields.next().unwrap();
            // Each perturbation can move the adaptive mesh across Meyer
            // region changes. The adjoint uses the nominal accepted steps.
            close(derivative, fd, fd.abs() * tolerance);
        }
    }
}

#[test]
fn mos1_meyer_transient_sensitivity_matches_finite_differences() {
    let model = "vto=0.5 kp=50u";
    check_meyer_sensitivities(
        Some(".options method=trbdf2 reltol=1e-6 vntol=1e-9\n.tran 10p 5n"),
        model,
        0.002,
    );
    // Resolve the piecewise Meyer slopes with the default trapezoidal method.
    check_meyer_sensitivities(Some(".tran 10p 5n 0 0.2p"), model, 0.01);
}

#[test]
fn mos1_meyer_ac_sensitivity_matches_finite_differences() {
    check_meyer_sensitivities(None, "vto=0.5 kp=50u", 2e-5);
    // Includes TOX dependence of derived KP, GAMMA and threshold.
    check_meyer_sensitivities(None, "u0=150 nsub=1e16", 2e-5);
}

#[test]
fn two_node_voltage_dependent_capacitor_in_tran_and_ac() {
    // #727: Keep node 2 above ground so v(1) cannot substitute for v(1,2).
    let deck = Deck::new(
        "Differential capacitor
V1 1 0 PWL(0 1.5 1u 2.5) AC 1
V2 2 0 1
C1 1 2 c='1n*(1+v(1,2))'
.tran 1n 1u
.meas tran i FIND i(V1) AT=0.5u
.ac lin 2 1meg 2meg
.end
",
    );
    // At 0.5 us, C = 2 nF and the ramp is 1 V/us. AC uses 1.5 nF at bias.
    close(measure(&deck.run(&[]), "i"), -2e-3, 1e-9);
    let csv = deck.run(&["ac", "--probe", "i(v1)"]);
    let re = column(&csv, "real(i(v1))");
    let im = column(&csv, "imag(i(v1))");
    for (i, frequency) in [1e6, 2e6].into_iter().enumerate() {
        close(re[i], 0., 1e-12);
        close(im[i], -std::f64::consts::TAU * frequency * 1.5e-9, 1e-10);
    }
}

#[test]
fn nonlinear_c_l_and_charge_in_tran_dc_and_ac() {
    let cap = "voltage-dependent capacitor
V1 a 0 PWL(0 0 1u 1)
C1 a 0 C='1n*(1+v(a))'
.tran 1n 1u
.meas tran i FIND i(V1) AT=0.5u
.end
";
    for text in [cap.to_string(), cap.replace("C='", "'")] {
        close(measure(&Deck::new(&text).run(&[]), "i"), -1.5e-3, 1e-9);
    }
    close(
        measure(
            &Deck::new(
                "current-dependent inductor
I1 0 a PWL(0 0 1u 1m)
L1 a 0 L='1u*(1+1000*i(L1))'
.tran 1n 1u
.meas tran v FIND v(a) AT=0.5u
.end
",
            )
            .run(&[]),
            "v",
        ),
        1.5e-3,
        1e-9,
    );
    close(
        measure(
            &Deck::new(
                "voltage-dependent capacitor
V1 a 0 PWL(0 0 1u 1)
C1 a 0 Q='1n*(v(a)+v(a)^2)'
.tran 1n 1u
.meas tran i FIND i(V1) AT=0.5u
.end
",
            )
            .run(&[]),
            "i",
        ),
        -2e-3,
        1e-9,
    );
    for (deck, probe, dc, ac) in [
        (
            "voltage-dependent capacitor
V1 a 0 0.5 AC 1
C1 a 0 C='1n*(1+v(a))'
.ac lin 2 1meg 2meg
.end
"
            .to_string(),
            "i(v1)",
            0.,
            -1.5e-3,
        ),
        (
            "voltage-dependent capacitor
V1 a 0 0.5 AC 1
C1 a 0 C='1n*(1+v(a))'
.ac lin 2 1meg 2meg
.end
"
            .replace("C='1n*(1+v(a))'", "Q='1n*(v(a)+v(a)^2)'"),
            "i(v1)",
            0.,
            -2e-3,
        ),
        (
            "current-dependent inductor
I1 0 a 0.5m AC 1
L1 a 0 L='1u*(1+1000*i(L1))'
.ac lin 2 1meg 2meg
.end
"
            .to_string(),
            "v(a)",
            0.,
            1.5,
        ),
    ] {
        let deck = Deck::new(&deck);
        close(
            column(&deck.run(&["dc", "--probe", probe]), probe)[0],
            dc,
            1e-12,
        );
        let output = deck.run(&["ac", "--probe", probe]);
        close(
            column(&output, &format!("imag({probe})"))[0],
            std::f64::consts::TAU * ac,
            1e-10,
        );
    }
}

#[test]
fn meas_par_expression() {
    let deck = Deck::new(
        "average power
V1 a 0 SIN(0 1 1meg)
R1 a 0 1k
.tran 1n 5u
.meas tran p AVG par('v(a)*i(V1)')
.meas tran pa RMS par('v(a) * i(v1)')
.meas tran px MAX par('v(a)*v(a)')
.meas tran f find par('v(a) + 2') when par('2*v(a)')=1 rise=1
.end
",
    );
    let report = json::parse(&deck.run(&["--json", "-o", "wave.csv"]));
    let m = &report["runs"].array()[0]["measurements"];
    let csv = fs::read_to_string(deck.0.parent().unwrap().join("wave.csv")).unwrap();
    assert_eq!(csv.lines().next(), Some("time_s,v(a),i(v1)"));
    close(m["p"].number(), -0.0005, 1e-8);
    close(m["pa"].number(), (3_f64 / 8.).sqrt() * 1e-3, 1e-8);
    close(m["px"].number(), 1., 1e-5);
    close(m["f"].number(), 2.5, 1e-6);
}

#[test]
fn meas_when_from_to() {
    let deck = "windowed crossing
V1 a 0 SIN(0 1 1meg)
V2 b 0 PWL(0 0 5u 5)
R1 a 0 1k
R2 b 0 1k
.tran 1n 5u
.meas tran t1 WHEN v(a)=0.5 RISE=1 FROM=2u TO=4u
.meas tran v1 FIND v(b) WHEN v(a)=0.5 RISE=1 FROM=2u TO=4u
.end
";
    let log = Deck::new(deck).run(&[]);
    close(measure(&log, "t1"), 2.083333e-6, 1e-12);
    close(measure(&log, "v1"), 2.083333, 1e-6);
    let last = Deck::new(&deck.replace("RISE=1", "RISE=last")).run(&[]);
    close(measure(&last, "t1"), 3.083333e-6, 1e-12);
    let out = Deck::new(&deck.replace("TO=4u", "TO=2.05u")).output(&[]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("did not resolve"));
}

#[test]
fn osdi_instance_m_without_explicit_parameter() {
    let deck = Deck::new(
        "OSDI multiplier
.control
pre_osdi vares.osdi
.endc
.model rm vares
V1 a 0 1
N1 a 0 rm r=1k m=3
.op
.end
",
    );
    let dir = deck.0.parent().unwrap();
    fs::write(
        dir.join("vares.va"),
        r#"`include "disciplines.vams"
module vares(p,n);
 inout p,n; electrical p,n;
 (*type="instance"*) parameter real r=1e3 from (0:inf);
 analog begin
 I(p,n) <+ V(p,n)/r;
 I(p,n) <+ ddt(1e-9*V(p,n));
 I(p,n) <+ white_noise(1e-18,"res");
 end
endmodule
"#,
    )
    .unwrap();
    let output = match Command::new("openvaf-r")
        .current_dir(dir)
        .args(["vares.va", "-o", "vares.osdi"])
        .output()
    {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("openvaf-r unavailable");
            return;
        }
        result => result.unwrap(),
    };
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    close(
        column(&deck.run(&["dc", "--probe", "i(v1)"]), "i(v1)")[0],
        -0.003,
        1e-12,
    );
    fs::write(
        &deck.0,
        "OSDI multiplier
.control
pre_osdi vares.osdi
.endc
.model rm vares
V1 a 0 1 AC 1
N1 a 0 rm r=1k m=3
.ac lin 2 1meg 2meg
.end
",
    )
    .unwrap();
    close(
        column(&deck.run(&["ac", "--probe", "i(v1)"]), "imag(i(v1))")[0],
        -0.003 * std::f64::consts::TAU,
        1e-12,
    );
    fs::write(
        &deck.0,
        "OSDI multiplier
.control
pre_osdi vares.osdi
.endc
.model rm vares
V1 a 0 pwl(0 0 1u 1)
N1 a 0 rm r=1k m=3
.tran 1n 1u
.meas tran it find i(v1) at=0.5u
.end
",
    )
    .unwrap();
    close(measure(&deck.run(&[]), "it"), -0.0045, 1e-9);
    fs::write(
        &deck.0,
        "OSDI multiplier
.control
pre_osdi vares.osdi
.endc
.model rm vares
V1 a 0 1 AC 1
R1 a b 1k
N1 b 0 rm r=1k m=3
.noise v(b) v1 dec 1 1 10
.end
",
    )
    .unwrap();
    // Referred to the input through 1 kOhm, including its thermal noise.
    close(
        column(&deck.run(&["noise"]), "input_psd")[0],
        3e-12 + 4. * 1.380649e-23 * 300.15 * 1000.,
        1e-21,
    );
}

#[test]
fn mos1_model_params_and_series_nodes() {
    let base = "MOS1 series resistance
Vd d 0 1.5
Vg g 0 1.2
M1 d g 0 0 nm w=10u l=2u
.model nm nmos level=1 vto=0.5 kp=100u rd=100 rs=200
.op
.end
";
    for text in [
        base.to_string(),
        base.replace("rd=100 rs=200", "rsh=50")
            .replace("l=2u", "l=2u nrd=2 nrs=4"),
    ] {
        let deck = Deck::new(&text);
        close(column(&deck.run(&["op"]), "i(vd)")[0], -114.609e-6, 1e-9);
        close(
            column(
                &deck.run(&[
                    "op",
                    "--raw-out",
                    "op.raw",
                    "--raw-ascii",
                    "--probe",
                    "@m1[id]",
                ]),
                "i(@m1[id])",
            )[0],
            114.609e-6,
            1e-9,
        );
    }
    let proc = "MOS1 series resistance
Vd d 0 1.5
Vg g 0 1.2
M1 d g 0 0 nm w=10u l=2u
.model nm nmos level=1 tox=10n nsub=1e16 tpg=1 nss=1e10
.op
.end
";
    for mobility in ["u0", "uo"] {
        let params = format!(
            "tpg=1 {mobility}=600 xj=0.1u ld=0.1u wd=0.1u cgso=1n cgdo=1n cgbo=1n \
             cj=1m cjsw=1p mj=.5 mjsw=.33 pb=.8 fc=.5 js=1n is=1f"
        );
        let text = proc
            .replace("tpg=1", &params)
            .replace("w=10u l=2u", "w=10.2u l=2.2u");
        let output = Deck::new(&text).output(&["op"]);
        let log = String::from_utf8(output.stderr).unwrap();
        assert!(output.status.success(), "{log}");
        assert!(log.contains("warning:") && log.contains("wd"), "{log}");
        let id = column(&String::from_utf8(output.stdout).unwrap(), "i(vd)")[0];
        close(id, -8.59292952474597e-4, 1e-17);
        let without_wd = Deck::new(&text.replace(" wd=0.1u", ""));
        assert_eq!(id, column(&without_wd.run(&["op"]), "i(vd)")[0]);
    }
    let noise = Deck::new(
        "mos noise
Vdd v 0 1.5
Rd v d 1k
Vg g 0 1.2 ac 1
M1 d g 0 0 nm w=10u l=2u
.model nm nmos level=1 vto=0.5 kp=100u tox=10n kf=1e-26 af=2
.noise v(d) vg dec 1 1 10
.end
",
    )
    .run(&["noise"]);
    close(
        column(&noise, "output_psd")[0],
        (1.332588e-7_f64).powi(2),
        2e-20,
    );
    close(
        column(&noise, "output_psd")[1],
        (1.406479e-8_f64).powi(2),
        2e-21,
    );
}

#[test]
fn spectre_controlled_sources() {
    for (text, expected) in [
        (
            "simulator lang=spectre
v1 (a 0) vsource dc=1
e1 (b 0 a 0) vcvs gain=2
r1 (b 0) resistor r=1k
op1 dc
",
            2.,
        ),
        (
            "simulator lang=spectre
v1 (a 0) vsource dc=1
g1 (0 b a 0) vccs gm=1m
r1 (b 0) resistor r=1k
op1 dc
",
            1.,
        ),
    ] {
        assert_eq!(column(&Deck::new(text).run(&["op"]), "v(b)"), [expected]);
    }
    let csv = Deck::new(
        "simulator lang=spectre
drive (a 0) vsource dc=1 mag=1
r1 (a 0) resistor r=1k
amp (b 0) ccvs probe=drive rm=500
mult (c 0) cccs probe=drive gain=2
r2 (c 0) resistor r=1k
op1 dc
",
    )
    .run(&["op"]);
    assert_eq!(column(&csv, "v(b)"), [-0.5]);
    assert_eq!(column(&csv, "v(c)"), [2.]);
}

#[test]
fn spectre_save_nodeset() {
    let deck = Deck::new(
        "simulator lang=spectre
v1 (a 0) vsource dc=1
r1 (a b) resistor r=1k
c1 (b 0) capacitor c=1n
nodeset b=0.5
save a b
t1 tran stop=1u
",
    );
    deck.run(&["-o", "wave.csv"]);
    let csv = fs::read_to_string(deck.0.parent().unwrap().join("wave.csv")).unwrap();
    assert_eq!(csv.lines().next(), Some("time_s,v(a),v(b)"));
    let values = column(&csv, "v(b)");
    assert!(!values.is_empty() && values.iter().all(|v| (v - 1.).abs() < 1e-12));
}

#[test]
fn spectre_ternary_parameters() {
    for text in [
        "simulator lang=spectre
parameters fast=1 rval=(fast==1)?1k:3k
i1 (0 a) isource dc=1m
r1 (a 0) resistor r=rval
op1 dc
",
        "simulator lang=spectre
parameters fast=1 rval=1k*(fast==1)+3k*(fast!=1)
i1 (0 a) isource dc=1m
r1 (a 0) resistor r=rval
op1 dc
",
    ] {
        for (sel, expected) in [(1, 1.), (0, 3.)] {
            let deck = Deck::new(&text.replace("fast=1", &format!("fast={sel}")));
            assert_eq!(column(&deck.run(&["op"]), "v(a)"), [expected]);
        }
    }
}

#[test]
fn spectre_dc_design_variable() {
    for (text, expected) in [
        (
            "simulator lang=spectre
parameters vin=0
v1 (a 0) vsource dc=vin
r1 (a b) resistor r=1k
r2 (b 0) resistor r=1k
dc1 dc param=vin start=0 stop=2 step=1
",
            [0., 0.5, 1.],
        ),
        (
            "simulator lang=spectre
i1 (0 b) isource dc=1m
r1 (b 0) resistor r=1k tc1=0.01
dc1 dc param=temp start=27 stop=127 step=50
",
            [1., 1.5, 2.],
        ),
    ] {
        assert_eq!(
            column(&Deck::new(text).run(&["dc", "--probe", "v(b)"]), "v(b)"),
            expected
        );
    }
    let shared = "simulator lang=spectre
parameters vin=0
src (a 0) vsource dc=vin
other (c 0) vsource dc=2*vin
r1 (a b) resistor r=1k
r2 (b c) resistor r=1k
dc1 dc param=vin start=0 stop=2 step=1";
    assert_eq!(
        column(&Deck::new(shared).run(&["dc", "--probe", "v(b)"]), "v(b)"),
        [0., 1.5, 3.]
    );
}

#[test]
fn issue_1343_spectre_dc_parameter_measures_one_curve() {
    let divider = include_str!("../../../../tests/fixtures/issues/1343/m.scs");
    let temp = include_str!("../../../../tests/fixtures/issues/1343/temp.scs");
    for (text, at, expected, scale) in [
        (divider, 1.5, 0.75, "param-sweep"),
        (temp, 77., 1.5, "temp-sweep"),
    ] {
        let deck = Deck::new(&format!("{text}.meas dc mid find v(out) at={at}\n"));
        for args in [
            &["-o", "curve.raw"][..],
            &["dc", "--raw-out", "curve.raw", "--threads", "4"],
        ] {
            let result = deck.output(args);
            let log = if args[0] == "dc" {
                String::from_utf8(result.stderr).unwrap()
            } else {
                String::from_utf8(result.stdout).unwrap()
            };
            assert!(result.status.success(), "{args:?}: {log}");
            for (name, value) in [("span", 1.), ("mid", expected)] {
                let readings = log
                    .lines()
                    .filter_map(|line| line.split_once(&format!("{name} = ")))
                    .map(|(_, v)| v.parse::<f64>().unwrap())
                    .collect::<Vec<_>>();
                assert_eq!(readings, [value], "{args:?}: {log}");
            }
            let bytes = fs::read(deck.0.with_file_name("curve.raw")).unwrap();
            let raw = String::from_utf8_lossy(&bytes);
            assert_eq!(raw.matches("Plotname:").count(), 1);
            assert!(raw.contains("Plotname: DC transfer characteristic"));
            assert!(
                raw.contains("No. Points: 3 ") && raw.contains(scale),
                "{raw}"
            );
        }
    }
}

#[test]
fn issue_1343_spectre_dc_parameter_keeps_switch_history() {
    let text = include_str!("../../../../tests/fixtures/issues/1343/hyst.scs");
    let deck = Deck::new(text);
    let guarded = Deck::new(&text.replace(
        "drive (in",
        "if (vin > 0.6) { raux (q 0) resistor r=1k }\ndrive (in",
    ));
    deck.run(&["-o", "curve.csv"]);
    guarded.run(&["-o", "curve.csv"]);
    for csv in [
        fs::read_to_string(deck.0.with_file_name("curve.csv")).unwrap(),
        fs::read_to_string(guarded.0.with_file_name("curve.csv")).unwrap(),
        deck.run(&["dc", "--probe", "v(out)", "--threads", "4"]),
        deck.run(&["dc", "--threads", "1"]),
    ] {
        let values = column(&csv, "v(out)");
        assert_eq!(values.len(), 5);
        for (i, v) in values.into_iter().enumerate() {
            let switch = if i < 3 { 1. } else { 1e9 };
            close(v, 1000. / (1000. + switch), 1e-12);
        }
    }
}

#[test]
fn issue_1343_spectre_dc_parameter_separates_corners_and_rebinds_guards() {
    let hyst = include_str!("../../../../tests/fixtures/issues/1343/hyst.scs")
        .replace("parameters vin=0", "parameters vin=0 gain=1")
        .replace("dc=vin", "dc=vin*gain")
        .replace("start=1 stop=0 step=-0.25", "values=[1 0.5 0 0.5 1 0.5]");
    let deck = Deck::new(&format!(
        "{hyst}simulator lang=spice\n.step param gain list 1 0.5\n"
    ));
    deck.run(&["-o", "corners.csv"]);
    for csv in [
        fs::read_to_string(deck.0.with_file_name("corners.csv")).unwrap(),
        deck.run(&["dc", "--probe", "v(out)", "--threads", "4"]),
    ] {
        let on = column(&csv, "v(out)")
            .into_iter()
            .map(|v| v > 0.9)
            .collect::<Vec<_>>();
        assert_eq!(
            on,
            [true, true, false, false, true, true, false, false, false, false, false, false],
            "{csv}"
        );
    }

    let divider = include_str!("../../../../tests/fixtures/issues/1343/m.scs").replace(
        "R2 (out 0)",
        "if (vin > 1) { R3 (out 0) resistor r=1k }\nR2 (out 0)",
    );
    let deck = Deck::new(&divider);
    let log = deck.run(&[]);
    assert_eq!(log.matches(".meas span").count(), 1, "{log}");
    close(measure(&log, "span"), 2. / 3., 1e-8);
    assert_eq!(deck.output(&["dc", "--start", "2"]).status.code(), Some(3));
    let override_csv = deck.run(&[
        "dc", "--source", "V1", "--start", "0", "--stop", "4", "--step", "2", "--probe", "v(out)",
    ]);
    assert_eq!(column(&override_csv, "v(out)"), [0., 1., 2.]);
}

#[test]
fn pwl_file_repeat_delay() {
    for (wave, expected) in [
        (r#"PWL FILE="tri.txt" r=0"#, 0.75),
        (r#"PWL(FILE="tri.txt" td=0.5u r=0)"#, 0.25),
        (r#"PWL FILE="tri.txt" td=0.5u"#, 0.),
    ] {
        let deck = Deck::new(
            &r#"PWL file with options
V1 a 0 PWL FILE="tri.txt" r=0
R1 a 0 1k
.tran 10n 5u
.meas tran x FIND v(a) AT=2.75u
.end
"#
            .replace(r#"PWL FILE="tri.txt" r=0"#, wave),
        );
        fs::write(
            deck.0.parent().unwrap().join("tri.txt"),
            "0 0\n1u 1\n2u 0\n",
        )
        .unwrap();
        close(measure(&deck.run(&[]), "x"), expected, 1e-10);
    }

    let mixed = Deck::new(
        r#"simulator lang=spectre
simulator lang=spice
V1 a 0 PWL FILE="tri.txt" r=0 td=0.5u
R1 a 0 1k
simulator lang=spectre
t1 tran stop=2.75u step=0.01u
"#,
    );
    fs::write(
        mixed.0.parent().unwrap().join("tri.txt"),
        "0 0\n1u 1\n2u 0\n",
    )
    .unwrap();
    let csv = mixed.run(&["sim", "--probe", "v(a)"]);
    close(*column(&csv, "v(a)").last().unwrap(), 0.25, 1e-10);
}

#[test]
fn issue_1347_spectre_escaped_pins_instances_and_save() {
    let source = include_str!("../../../../tests/fixtures/issues/1347/bus.scs");
    let deck = Deck::new(source);
    deck.run(&["-o", "bus.csv"]);
    let csv = fs::read_to_string(deck.0.with_file_name("bus.csv")).unwrap();
    assert_eq!(csv, "v(q<1>),v(q<0>)\n0.5,0.25\n");
    assert_eq!(column(&deck.run(&["op"]), "v(q<1>)"), [0.5]);
    let compat = Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg("compat")
        .arg(&deck.0)
        .output()
        .unwrap();
    assert!(compat.status.success(), "{compat:?}");

    let deck = Deck::new(
        r"simulator lang=spectre
V\<1\> (d\[1\] 0) vsource dc=1
R\<1\> (d\[1\] net\-1) resistor r=1k
R2 (net\-1 net\+) resistor r=1k
R3 (net\+ q\.bit) resistor r=1k
R4 (q\.bit 0) resistor r=1k
sweep1 dc dev=V\<1\> param=dc start=0 stop=1 step=1
save net\-1 net\+ q\.bit V\<1\>:p
",
    );
    deck.run(&["-o", "bits.csv"]);
    let csv = fs::read_to_string(deck.0.with_file_name("bits.csv")).unwrap();
    for (name, value) in [
        ("v(net-1)", 0.75),
        ("v(net+)", 0.5),
        ("v(q%2ebit)", 0.25),
        ("i(v<1>)", -0.00025),
    ] {
        let samples = column(&csv, name);
        assert_eq!(samples[0], 0.);
        close(samples[1], value, 1e-12);
    }
}

#[test]
fn issue_1347_literal_dot_does_not_bind_a_child_node() {
    let deck = Deck::new(
        r"simulator lang=spectre
subckt divider i\.ref
R1 (i\.ref bit) resistor r=1k
R2 (bit 0) resistor r=1k
ends divider
subckt chain in
q (in) divider
R3 (in q\.bit) resistor r=3k
R4 (q\.bit 0) resistor r=1k
ends chain
V1 (d 0) vsource dc=1
X\.1 (d) chain
dcOp dc
save X\.1.q\.bit X\.1.q.bit
",
    );
    deck.run(&["-o", "dots.csv"]);
    let csv = fs::read_to_string(deck.0.with_file_name("dots.csv")).unwrap();
    close(column(&csv, "v(x%2e1.q%2ebit)")[0], 0.25, 1e-12);
    close(column(&csv, "v(x%2e1.q.bit)")[0], 0.5, 1e-12);
}

#[test]
fn spectre_leading_escaped_sign_starts_an_instance_before_a_real_continuation() {
    let divider = |name| {
        Deck::new(&format!(
            "simulator lang=spectre
V1 (top 0) vsource dc=1
{name} (top out) resistor
+ r=1k
R2 (out 0) resistor r=1k
op1 dc"
        ))
    };
    for name in [r"\+26", r"\-26", r"R\+26"] {
        assert_eq!(column(&divider(name).run(&["op"]), "v(out)"), [0.5]);
    }
    assert_eq!(divider("-26").output(&["op"]).status.code(), Some(3));
}

#[test]
fn spectre_model_function_values_keep_arguments_and_following_parameters() {
    for (model, instance, expected) in [
        ("resistor r=sqrt(1M)", "R2", 0.5),
        ("resistor r=sqrt(1M)*cos(0)", "R2", 0.5),
        ("diode is=sqrt(1e-28) n=1", "D1", 0.62944091),
    ] {
        let deck = Deck::new(&format!(
            "simulator lang=spectre
model load {model}
V1 (top 0) vsource dc=1
R1 (top out) resistor r=1k
{instance} (out 0) load
op1 dc"
        ));
        close(column(&deck.run(&["op"]), "v(out)")[0], expected, 1e-7);
    }
}

#[test]
fn issue_2184_meyer_charge_survives_voltage_steps() {
    let rc = Deck::new(
        "20k driving an inverted MOS1 gate
.model n nmos level=1 vto=0.5 kp=50u tox=20n
Vi i 0 pwl(0 1 1n 1 1n 3)
R1 i g 20k
M1 0 g 0 0 n w=100u l=1u
.tran 10p 20n
.meas tran t50 when v(g)=2 rise=1
.meas tran v2n find v(g) at=2n
.meas tran q integ i(Vi) from=1n to=20n
.end",
    );
    // Vds=0 in strong inversion gives a constant Cox W L.
    let cap = 3.9 * 8.854214871e-12 * 100e-6 * 1e-6 / 20e-9;
    let tau = 20e3 * cap;
    for method in ["trap", "gear", "be", "trbdf2"] {
        let sample = |threads| {
            let doc =
                json::parse(&rc.run(&["sim", "--method", method, "--threads", threads, "--json"]));
            let m = &doc["runs"].array()[0]["measurements"];
            ["t50", "v2n", "q"].map(|k| m[k].number())
        };
        let row = sample("1");
        assert_eq!(row.map(f64::to_bits), sample("4").map(f64::to_bits));
        close(row[0], 1e-9 + tau * std::f64::consts::LN_2, 6e-12);
        close(row[1], 3. - 2. * (-1e-9 / tau).exp(), 2e-3);
        close(row[2], -2. * cap * (1. - (-19e-9 / tau).exp()), 1e-15);
    }
}

#[test]
fn issue_2184_meyer_voltage_step_shares_channel_charge_with_a_hold_capacitor() {
    let sample = |end| {
        let deck = Deck::new(&format!(
            "MOS1 sample and hold
.model n nmos level=1 vto=0.5 kp=200u tox=4n cgso=0.3n cgdo=0.3n
Vg g 0 pwl(0 1.8 10n 1.8 {end} 0)
Vin a 0 0.6
M1 a g h 0 n w=10u l=0.18u
Ch h 0 200f
.tran 0.1n 40n
.meas tran vh find v(h) at=39n
.end"
        ));
        let doc = json::parse(&deck.run(&["sim", "--json"]));
        doc["runs"].array()[0]["measurements"]["vh"].number()
    };
    let step = sample("10n");
    // The path through the Meyer partition varies slightly during a
    // finite ramp. ngspice-47 gives 0.5401 V for the vertical edge.
    close(step, 0.5401, 0.005);
    close(step, sample("10.000001n"), 0.005);
}

#[test]
fn issue_2184_floating_gate_integrates_meyer_depletion_in_both_polarities() {
    // At Vds=0 the bulk fraction contributes Vto²/(2 phi) below
    // threshold and the channel ramp contributes phi/4. Above threshold
    // the total fraction is unity. Integrate before sharing with the 20 fF.
    let c = 3.9 * 8.854214871e-12 * 5e-6 * 1e-6 / 5e-9;
    let offset = 0.5 - 0.5 * 0.5 / (2. * 0.6) - 0.6 / 4.;
    let expected = (20e-15 * 3. + c * offset) / (20e-15 + c);
    for (model, sign) in [("nmos", 1.), ("pmos", -1.)] {
        let deck = Deck::new(&format!(
            "Floating gate
.model m {model} level=1 vto={} phi=0.6 kp=200u tox=5n
Vi i 0 pwl(0 0 1n 0 1n {})
C1 i g 20f
M1 0 g 0 0 m w=5u l=1u
.ic v(g)=0
.tran 10p 3n uic
.meas tran v2n find v(g) at=2n
.end",
            sign * 0.5,
            sign * 3.
        ));
        let doc = json::parse(&deck.run(&["sim", "--json"]));
        let v = doc["runs"].array()[0]["measurements"]["v2n"].number();
        close(v, sign * expected, 2e-4);
    }
}
