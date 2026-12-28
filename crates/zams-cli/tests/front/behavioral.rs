use super::{close, output, Deck};

fn check_dc(deck: &Deck, probe: &str, expected: f64) {
    let run = deck.run("dc", &["--probe", probe]);
    assert!(
        run.stderr.is_empty(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let csv = output(run);
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some(probe));
    close(lines.next().unwrap().parse().unwrap(), expected, 1e-10);
    assert_eq!(lines.next(), None);
}

#[test]
fn func_formals_leave_voltage_and_current_probe_names_intact() {
    let deck = Deck::new(
        "probe scope
.func gain(in) {in*v(in)}
.func current(vs) {vs*I(Vs)}
.func diff(a,b) {min(V (a,b),b)}
Vs in 0 3
Rs in 0 1
Va a 0 5
Vb b 0 1
B1 x 0 V={gain(2)}
B2 y 0 V={gain(v(in))}
B3 z 0 V={current(2)}
B4 w 0 V={diff(1,2)}
.subckt cell in out
B5 out 0 V={gain(2)}
.ends
X1 a local cell",
    );
    let csv = output(deck.run("dc", &["--probe", "v(x),v(y),v(z),v(w),v(local)"]));
    assert_eq!(csv.lines().nth(1), Some("6,9,-6,2,10"));
}

#[test]
fn laplace_uses_grouped_control_pairs_in_both_positions() {
    for (card, expected) in [
        ("E1 out 0 LAPLACE (a,0) 3", 6.),
        ("E1 out 0 LAPLACE (a 0) 3", 6.),
        ("E1 out 0 ( a, b ) LAPLACE 3", 3.),
        ("G1 0 out LAPLACE (a,b) 3m", 3.),
        ("G1 0 out (a 0) LAPLACE 3m", 6.),
    ] {
        let deck = Deck::new(&format!(
            "grouped controls\nV1 a 0 2\nV2 b 0 1\n{card} / 1 1u\nRo out 0 1k"
        ));
        check_dc(&deck, "v(out)", expected);
    }
}

#[test]
fn laplace_shunts_do_not_mask_disconnected_controls() {
    let circuit = "low pass
V1 a 0 1 AC 1
E1 out 0 LAPLACE (a,0) 1 / 1 1u
.options rshunt=1e12";
    check_dc(&Deck::new(circuit), "v(out)", 1.);
    for (command, analysis) in [("ac", ".ac lin 2 1k 1Meg"), ("sim", ".tran 100n 8u uic")] {
        let run = |src: &str| {
            let deck = Deck::new(&format!("{src}\n{analysis}"));
            output(deck.run(command, &["--probe", "v(out)"]))
        };
        assert_eq!(run(circuit), run(&circuit.replace("(a,0)", "a 0")));
    }
}

#[test]
fn subcircuit_voltage_source_uses_the_declared_global_return() {
    for rails in ["vdd vss", "vdd,vss"] {
        let deck = Deck::new(&format!(
            "global return
.global {rails}
Vdd vdd 0 1
Vss vss 0 -1
Vin in 0 0.25
.subckt buf in out
E1 out vss in 0 1
.ends
X1 in o1 buf
R1 o1 0 1k"
        ));
        check_dc(&deck, "v(o1)", -0.75);
        let run = deck.run("dc", &["--probe", "v(x1.vss)"]);
        assert_eq!(run.status.code(), Some(3), "{rails}: {run:?}");
        assert!(String::from_utf8_lossy(&run.stderr).contains("unknown probe v(x1.vss)"));
    }
}

#[test]
fn signed_power_is_consistent_across_live_sources() {
    let deck = Deck::new(
        "signed power
.param k=pwr(-2,3)
Vin in 0 -2
B1 b 0 V={pwr(v(in),3)}
E1 e 0 VALUE={pwr(v(in),3)}
E2 t 0 TABLE {pwr(v(in),3)} = (-20,-20) (20,20)
E3 d 0 TD=1n VALUE={pwr(v(in),3)}
G4 0 g TABLE {pwr(v(in),3)} = (-20,-20) (20,20)
R4 g 0 1
Vk k 0 {k}
.tran 1n 2n
.meas tran scalar PARAM='pwr(-2,3)'",
    );
    let csv = output(deck.run("dc", &["--probe", "v(b),v(e),v(t),v(d),v(g),v(k)"]));
    assert_eq!(csv.lines().nth(1), Some("-8,-8,-8,-8,-8,8"));
    let run = deck.run("sim", &["--probe", "v(b)"]);
    assert!(run.status.success(), "{run:?}");
    let stderr = String::from_utf8(run.stderr).unwrap();
    let scalar = stderr.trim().strip_prefix("scalar = ").unwrap();
    close(scalar.parse().unwrap(), 8., 1e-12);
}

fn check_parallel_ac(elements: &str, probes: &str, expected_imag: f64) {
    let deck = Deck::new(&format!(
        "parallel storage elements
.param x=3
Vbias bias 0 1 ac 1
Rbias bias 0 1k
{elements}
.ac lin 1 1meg 1meg"
    ));
    let csv = output(deck.run("ac", &["--probe", probes]));
    let row: Vec<f64> = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .map(|x| x.parse().unwrap())
        .collect();
    // Compare both components with the two explicit branches and check
    // the reactive component independently at 1 MHz.
    close(row[1], row[5], 1e-12);
    close(row[2], row[6], 1e-12);
    close(row[2], expected_imag, 1e-12);
}

#[test]
fn winding_laws_split_only_their_own_current() {
    // Series resistances fix the DC current at 1 mA per winding. Both
    // laws then produce 2 nWb for the 2 mA total small-signal drive.
    for (single, pair) in [
        ("L='1u*(1+1000*i(L1))' m=2", "L='1u*(1+1000*i(L2))'"),
        ("flux='1u*(x-i(Vbias))' m=2", "flux='1u*(x-i(Vbias))'"),
        ("m=2 flux='1u*(x-i(Vbias))'", "flux='1u*(x-i(Vbias))'"),
        (
            "tc1=0, flux='1u*(x-i(Vbias))', m=2",
            "flux='1u*(x-i(Vbias))'",
        ),
    ] {
        check_parallel_ac(
            &format!(
                "I1 0 a 2m ac 2m
Ra a a1 0.5
L1 a1 0 {single}
I2 0 b 2m ac 2m
Rb b b1 1
L2 b1 0 {pair}
Rc b b2 1
L3 b2 0 {}",
                pair.replace("L2", "L3")
            ),
            "v(a),v(b)",
            std::f64::consts::TAU * 1e6 * 2e-9,
        );
    }
}

#[test]
fn charge_multiplies_the_law_and_keeps_x_bound_to_voltage() {
    for (single, pair, charge) in [
        (
            "Q='1n*(x-1000*i(Vbias))' m=2",
            "Q='1n*(x-1000*i(Vbias))'",
            4e-9,
        ),
        ("m=2 Q='1n*x'", "Q='1n*x'", 2e-9),
        ("m={x-1} tc1=0 Q='1n*x'", "Q='1n*x'", 2e-9),
    ] {
        check_parallel_ac(
            &format!(
                "V1 a 0 1 ac 1
C1 a 0 {single}
V2 b 0 1 ac 1
C2 b 0 {pair}
C3 b 0 {pair}"
            ),
            "i(v1),i(v2)",
            -std::f64::consts::TAU * 1e6 * charge,
        );
    }
}

#[test]
fn charge_separates_element_copies_from_subcircuit_copies() {
    // Three cells each have two capacitors sharing a 1 mA control branch.
    check_parallel_ac(
        "V1 a 0 1 ac 1
V2 b 0 1 ac 1
.subckt cell p
Vsense s 0 1 ac 1
Rsense s 0 1k
C1 p 0 m=2 Q='1n*(x-1000*i(Vsense))'
.ends
X1 a cell m=3
Cref b 0 12n",
        "i(v1),i(v2)",
        -std::f64::consts::TAU * 1e6 * 12e-9,
    );
}

#[test]
fn zero_base_uses_the_grounded_exponent_without_a_nodeset() {
    // #497: evaluating the initial stamp with both controls at zero fails.
    for law in ["v(a)^v(b)", "v(a)**v(b)", "pow(v(a),v(b))"] {
        let deck = Deck::new(&format!(
            "power\nVa a 0 0\nVb b 0 2\nB1 out 0 V={{{law}}}\n.op"
        ));
        check_dc(&deck, "v(out)", 0.);
    }
}

#[test]
fn log_domain_error_survives_complementary_comparisons_in_dc_and_ac() {
    // #475: both comparisons used to consume NaN and select the false arm.
    for op in [">", "<="] {
        let monitor = |source| {
            Deck::new(&format!(
                "log monitor
{source}
B1 out 0 V={{ln(v(x)){op}0 ? v(x) : 0}}
.op
.ac lin 1 1k 1k"
            ))
        };
        // Also drive x directly so it is negative even at the initial stamp.
        for source in [
            "Vin in 0 DC -1 AC 1\nR1 in x 1k\nR2 x 0 1k",
            "Vin x 0 DC -0.5 AC 1",
        ] {
            let deck = monitor(source);
            for analysis in ["dc", "ac"] {
                let run = deck.run(analysis, &["--probe", "v(out)"]);
                assert!(
                    !run.status.success() && run.stdout.is_empty(),
                    "{op} {analysis}: {run:?}"
                );
                let err = String::from_utf8_lossy(&run.stderr);
                assert!(
                    err.contains("b1: invalid initial device stamp"),
                    "{op} {analysis}: {err}"
                );
            }
        }
        check_dc(
            &monitor("Vin x 0 DC 2 AC 1"),
            "v(out)",
            if op == ">" { 2. } else { 0. },
        );
    }
}

#[test]
fn grounded_sources_seed_voltage_and_current_values_and_slopes() {
    // Vb is grounded at its positive terminal. A unit AC stimulus there
    // decreases v(b), reversing the sign of the derivative with respect to b.
    for (law, value, slope) in [
        ("v(a)/v(b)", 2.25, 0.5625),
        ("sqrt(v(b))", 2., -0.25),
        ("ln(v(b))", 4_f64.ln(), -0.25),
    ] {
        let deck = Deck::new(&format!(
            "grounded controls
Va a 0 9
Vb 0 b -4 AC 1
Bvolts out 0 V={law}
Bamps 0 load I=({law})/1k
Rload load 0 1k
.ac lin 1 1k 1k"
        ));
        for probe in ["v(out)", "v(load)"] {
            check_dc(&deck, probe, value);
            let ac = output(deck.run("ac", &["--probe", probe]));
            let mut row = ac.lines().nth(1).unwrap().split(',');
            close(row.nth(1).unwrap().parse().unwrap(), slope, 1e-12);
            close(row.next().unwrap().parse().unwrap(), 0., 1e-12);
        }
    }
}

#[test]
fn dc_sweep_seeds_the_first_requested_divisor_and_tracks_later_points() {
    let deck = Deck::new(
        "swept divisor
Va a 0 12
Vb b 0 0
Bv out 0 V=v(a)/v(b)
.dc Vb list 2 3 4",
    );
    assert_eq!(
        output(deck.run("dc", &["--probe", "v(out)"])),
        "source_value,v(out)\n2,6\n3,4\n4,3\n"
    );
}

#[test]
fn transient_startup_tracks_the_actual_control_after_seeding() {
    let deck = Deck::new(
        "moving divisor
Va a 0 12
Vb b 0 PWL(0 2 1n 3 2n 6)
Bv out 0 V=v(a)/v(b)
Bi 0 load I=ln(v(b))/1k
Rload load 0 1k
.tran 1n 2n",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out),v(load)"]));
    let rows: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(rows.len(), 2, "{csv}");
    // Both print times are PWL corners, so these are solved samples.
    for (row, b) in rows.iter().zip([3_f64, 6.]) {
        let mut fields = row.split(',');
        close(fields.nth(1).unwrap().parse().unwrap(), 12. / b, 1e-9);
        close(fields.next().unwrap().parse().unwrap(), b.ln(), 1e-9);
    }
}

#[test]
fn invalid_domains_identify_the_exact_card_in_the_included_file() {
    for (supply, law) in [
        ("", "V=ln(0)"),
        ("", "I=1/0"),
        ("Vzero b 0 0", "I=1/v(b)"),
        ("Vbias b 0 2", "V=ln(0)"),
        ("Vbias b 0 -1", "V=sqrt(v(b))"),
    ] {
        let deck = Deck::new(&format!(
            "invalid law\n{supply}\n.include laws.inc\nRload out 0 1k"
        ));
        deck.write(
            "laws.inc",
            &format!("* sources\nBgood 0 out I=1m\nBbad out 0 {law}\n"),
        );
        let run = deck.run("dc", &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success() && run.stdout.is_empty(),
            "{law}: {run:?}"
        );
        assert!(
            err.contains("laws.inc:3: bbad: invalid initial device stamp"),
            "{law}: {err}"
        );
    }
}

#[test]
fn high_voltage_dc_preserves_source_levels_and_load_currents() {
    for volts in [255., 1000.] {
        let deck = Deck::new(&format!(
            "high voltage\nBrail rail 0 V={volts}\nRload rail 0 1k"
        ));
        check_dc(&deck, "v(rail)", volts);
        check_dc(&deck, "i(brail)", -volts / 1e3);
    }
    let deck = Deck::new("level shift\nVin in 0 2.5\nBshift out 0 V=v(in)+300\nRload out 0 1k");
    check_dc(&deck, "v(out)", 302.5);
    let deck = Deck::new("current drive\nBload 0 out I=1\nRload out 0 1k");
    check_dc(&deck, "v(out)", 1000.);
}

#[test]
fn ten_kilovolt_divider_solves_the_unclamped_midpoint() {
    for (source, current) in [
        ("Vrail rail 0 10k", "i(vrail)"),
        ("Brail rail 0 V=10k", "i(brail)"),
    ] {
        let deck = Deck::new(&format!(
            "divider
{source}
Rtop rail mid 1meg
Rbot mid 0 1meg
Bcopy out 0 V=v(mid)"
        ));
        check_dc(&deck, "v(mid)", 5000.);
        check_dc(&deck, "v(out)", 5000.);
        check_dc(&deck, current, -0.005);
    }
}

#[test]
fn behavioral_operands_follow_relative_probe_paths() {
    let deck = Deck::new(
        "relative behavioral references
.subckt leaf p
Vs.1 hidden p 3
R1 hidden p 1k
.ends
.subckt cell ref out
Xsub ref leaf
B1 out 0 V=v(Xsub.hidden,ref)-1000*i(Xsub.Vs%2E1)
.ends
Vref ref 0 1
X1 ref out cell
Vliteral flat.xsub.hidden 0 9
Epins pins 0 x1.xsub.hidden 0 TABLE (0,0) (10,10)
Eexpr expr 0 TABLE {v(x1.xsub.hidden)} (0,0) (10,10)
Ecopy copy 0 VALUE={v(X1.Xsub.hidden)+v(flat%2exsub%2ehidden)}
Rlaw ref 0 R={1k*v(X1.Xsub.hidden)}",
    );
    check_dc(&deck, "v(out)", 6.);
    check_dc(&deck, "v(copy)", 13.);
    check_dc(&deck, "v(pins)", 4.);
    check_dc(&deck, "v(expr)", 4.);
    check_dc(&deck, "i(vref)", -0.00025);
}

fn last_value(csv: &str, column: usize) -> f64 {
    csv.lines()
        .last()
        .unwrap()
        .split(',')
        .nth(column)
        .unwrap()
        .parse()
        .unwrap()
}

fn measurement(log: &str, name: &str) -> f64 {
    log.lines()
        .find_map(|line| line.strip_prefix(&format!("{name} = ")))
        .unwrap_or_else(|| panic!("missing {name} in {log}"))
        .parse()
        .unwrap()
}

#[test]
fn issue_1157_guarded_pulses_integrate_both_limits() {
    let source = include_str!("../../../../tests/fixtures/issues/1157/step.sp");
    for (start, end) in [(1954., 1956.), (1484., 1486.), (394., 398.), (2014., 2018.)] {
        let deck = Deck::new(
            &source
                .replace("1954n", &format!("{start}n"))
                .replace("1956n", &format!("{end}n")),
        );
        let csv = output(deck.run("sim", &["--probe", "v(o)"]));
        // RC = 1 ms. Integrate the pulse, then discharge until tstop.
        let expected =
            -1e6 * ((start - end) * 1e-6_f64).exp_m1() * ((end - 3000.) * 1e-6_f64).exp();
        close(last_value(&csv, 1), expected, 1e-4);
    }
    let narrow = source
        .replace(
            "time>1954n&&time<1956n?1m",
            "2.0003u<=time&&2.0013u>=time?1",
        )
        .replace("C1 o 0 1p", "C1 o 0 1n")
        .replace("10n 3u", "20n 8u");
    let csv = output(Deck::new(&narrow).run("sim", &["--probe", "v(o)", "--reltol", "1e-5"]));
    close(last_value(&csv, 1), 0.999994, 1e-6);
}

#[test]
fn issue_1159_uic_initializes_derivative_arguments() {
    let rc = include_str!("../../../../tests/fixtures/issues/1159/rc.sp");
    let run = |src: &str| last_value(&output(Deck::new(src).run("sim", &["--probe", "v(o)"])), 1);
    // ln(2/v) + 2(2-v) = t/RC. An additional 1 pF scales the log term.
    for (src, scale) in [
        (rc.to_owned(), 1.),
        (rc.replace("R1", "C2 o 0 1p\nR1"), 1.001),
    ] {
        let v = run(&src);
        close(scale * (2. / v).ln() + 2. * (2. - v), 1., 1e-4);
    }
    for argument in ["v(o)", "v(o)-1"] {
        let law = format!("B1 o 0 I={{1n*ddt({argument})}}");
        close(
            run(&rc.replace("C1 o 0 C='1n*(1+2*v(o))'", &law)),
            2. / std::f64::consts::E,
            1e-5,
        );
    }
    // RK4 integration with a 50 ps step of C(v)v' = -i-v/R, Li' = v.
    let tank = include_str!("../../../../tests/fixtures/issues/1159/tank.sp");
    close(run(tank), 1.455734455, 0.005);
    close(run(&tank.replace("1n 1u", "0.1n 1u")), 1.455734455, 5e-5);
}

#[test]
fn issue_1228_linear_flux_retains_sampled_winding_history() {
    let flux = include_str!("../../../../tests/fixtures/issues/1228/flux.sp");
    for l in [1., 100.] {
        let run = |law: &str| {
            let deck = Deck::new(&flux.replace("flux='1u*x'", law));
            let out = deck.run("sim", &["--probe", "v(x),i(l1)"]);
            let log = String::from_utf8_lossy(&out.stderr).into_owned();
            (output(out), log)
        };
        let (csv, log) = run(&format!("flux='{l}u*x'"));
        let (plain, plain_log) = run(&format!("{l}u"));
        assert_eq!(csv.lines().count(), plain.lines().count());
        for (row, reference) in csv.lines().skip(1).zip(plain.lines().skip(1)) {
            for (a, b) in row.split(',').zip(reference.split(',')) {
                close(a.parse().unwrap(), b.parse().unwrap(), 1e-13);
            }
        }
        for name in ["peak", "at342"] {
            close(
                measurement(&log, name),
                measurement(&plain_log, name),
                1e-13,
            );
        }
        let omega = std::f64::consts::TAU * 300e3;
        let a = omega * l * 1e-9;
        let peak = a / (1. + a * a).sqrt();
        let phase = omega * 3.42e-6;
        close(measurement(&log, "peak"), peak, 2e-4 * peak);
        close(
            measurement(&log, "at342"),
            a * (phase.cos() + a * phase.sin()) / (1. + a * a),
            2e-4 * peak,
        );
    }
}

#[test]
fn issue_1333_exponential_charging_current_has_one_rising_crossing() {
    let amm = include_str!("../../../../tests/fixtures/issues/1333/amm.sp");
    let gate = include_str!("../../../../tests/fixtures/issues/1333/gate.sp");
    let series = amm.replace("Vm x z 0\nC1 z 0 1n", "C1 x z 2n\nC2 z 0 2n\nR1 z 0 1g");
    // The series midpoint leaks through 1 Gohm. The gate crossing is
    // checked against a Gear run, the linear loads against C dV/dt.
    let linear = 1e-6 + 1e-7 * 2000_f64.ln();
    for (src, crossing) in [(amm, linear), (series.as_str(), linear), (gate, 1.653e-6)] {
        let run = Deck::new(src).run("sim", &["--probe", "i(v1)"]);
        let log = String::from_utf8(run.stderr).unwrap();
        assert_eq!(run.status.code(), Some(5), "{log}");
        assert!(log.contains("measurement fourth did not resolve"), "{log}");
        close(measurement(&log, "last"), crossing, 3e-9);
        close(measurement(&log, "late_rms"), 0., 5e-10);
    }
}

#[test]
fn issue_1334_clamped_voltage_recovers_both_ramp_currents() {
    let ramp = include_str!("../../../../tests/fixtures/issues/1334/b.sp");
    let pwl = ramp.replace(
        "min(1,max(0,(time-0.5u)/0.2u))",
        "pwl(time,0,0,0.5u,0,0.7u,1,10u,1)",
    );
    for src in [ramp, &pwl] {
        let run = Deck::new(src).run("sim", &["--probe", "i(b1)"]);
        let log = String::from_utf8_lossy(&run.stderr).into_owned();
        let csv = output(run);
        for row in csv.lines().skip(1) {
            let (t, i) = row.split_once(',').unwrap();
            let t: f64 = t.parse().unwrap();
            if t > 0.51e-6 && t < 0.69e-6 {
                close(i.parse().unwrap(), -5e-3, 1e-10);
            }
        }
        close(measurement(&log, "last"), 0.7e-6, 1e-9);
        for name in ["pk", "rms"] {
            close(measurement(&log, name), 0., 1e-11);
        }
    }
    // The clipping times can also depend on a prescribed voltage.
    let limiter = ramp.replace(
        "B1 x 0 V={min(1,max(0,(time-0.5u)/0.2u))}",
        "V1 t 0 SIN(0 2 200k)\nB1 x 0 V={max(-1,min(1,v(t)))}",
    );
    let csv = output(Deck::new(&limiter).run("sim", &["--probe", "i(b1)"]));
    for row in csv.lines().skip(1) {
        let (t, i) = row.split_once(',').unwrap();
        let t: f64 = t.parse().unwrap();
        if (0.45e-6..2.08e-6).contains(&t) {
            close(i.parse().unwrap(), 0., 1e-11);
        }
    }
    // A series resistor removes the prescribed path. Catch the first
    // alternating rate on the plateau before it creates a false crossing.
    let sensed = limiter.replace("V1 t 0", "R11 s t 1k\nV1 s 0");
    let run = Deck::new(&sensed).run("sim", &["--probe", "i(b1)"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    close(measurement(&log, "last"), 1. / (12. * 200e3), 3e-9);
}

#[test]
fn issue_1344_fixed_clock_resolves_switch_node_charge() {
    let buck = include_str!("../../../../tests/fixtures/issues/1344/buck.sp");
    let deck = Deck::new(buck);
    // Independent SDIRK2 on (iL, vout, Qdiode), with the two switch
    // transitions at 5 and 105 ns. Check t = 300 us and settled t = 1.5 ms.
    let args = [
        "--fixed-clock",
        "1u",
        "--max-skip-cycles",
        "1",
        "--probe",
        "v(o)",
    ];
    let one = output(deck.run("sim", &args));
    let four = output(deck.run("sim", &[&args[..], &["--threads", "4"]].concat()));
    assert_eq!(one, four);
    close(last_value(&one, 3), 4.31410209, 0.002);
    let pss = output(deck.run("pss", &["--poincare", "--period", "1u", "--probe", "v(o)"]));
    close(last_value(&pss, 1), 4.28527508, 0.002);
    let linear = buck
        .replace(" cjo=50p", "")
        .replace(".tran 20n", "Cx x 0 50p\n.tran 10n");
    let csv = output(Deck::new(&linear).run("sim", &args));
    close(last_value(&csv, 3), 4.346, 0.002);
}

#[test]
fn issue_1158_prescribed_charge_reaches_pac_and_sidebands() {
    let source = include_str!("../../../../tests/fixtures/issues/1158/pac.sp");
    let pac = |law: &str, band: &str, probe: &str| {
        let deck = Deck::new(&source.replace("B1 0 o I={1n*ddt(v(b))}", law));
        let csv = output(deck.run(
            "pac",
            &[
                "--period",
                "10u",
                "--frequency",
                "13k",
                "--probe",
                probe,
                "--source",
                "V2",
                "--sideband",
                band,
            ],
        ));
        (last_value(&csv, 3), last_value(&csv, 4))
    };
    let gain = std::f64::consts::TAU * 13e3 * 1e-6;
    let product = "B1 0 o I={1n*ddt(v(b)*v(a)^2)}";
    // v(a)^2 has mean 0.22 and a sine fundamental with amplitude 0.24.
    for (law, ratio) in [
        ("B1 0 o I={1n*ddt(v(b))}", 1.),
        (product, 0.22),
        ("C1 b x C='1n*(1+v(a)^2)'\nVx x 0 0\nF1 0 o Vx 1", 1.22),
        ("C1 b x Q='1n*(x+x*x*x)'\nVx x 0 0\nF1 0 o Vx 1", 1.),
    ] {
        let (re, im) = pac(law, "0", "v(o)");
        close(re, 0., 1e-9);
        close(im, gain * ratio, 1e-8);
    }
    for (band, hz) in [("-1", 87e3), ("1", 113e3)] {
        let (re, im) = pac(product, band, "v(o)");
        close(re, std::f64::consts::TAU * hz * 0.12e-6, 1e-7);
        close(im, 0., 1e-9);
    }
    let (_, im) = pac("C1 b 0 C='1n*(1+v(a)^2)'", "0", "i(V2)");
    close(im, -gain * 1.22e-3, 1e-11);
}

#[test]
fn issue_1158_transient_source_derivative_reaches_mismatch() {
    let src = include_str!("../../../../tests/fixtures/issues/1158/tran.sp");
    let sens = output(Deck::new(src).run("sens", &["--analysis", "tran", "--probe", "v(o)"]));
    let row = sens
        .lines()
        .find(|line| line.starts_with("\"v2.dc\","))
        .unwrap();
    close(last_value(row, 2), 1., 1e-8);
    let varied = Deck::new(&src.replace("V2 b 0 1", "V2 b 0 {agauss(1,0.1,1)}"));
    let mismatch = output(varied.run("tranmatch", &["--probe", "v(o)"]));
    close(last_value(&mismatch, 3), 0.1, 1e-9);
}

#[test]
fn issue_1351_linear_capacitor_controls_lte_on_an_imposed_sine() {
    let sine = include_str!("../../../../tests/fixtures/issues/1351/sine.sp");
    let ripple = include_str!("../../../../tests/fixtures/issues/1351/ripple.sp");
    for method in ["be", "trbdf2"] {
        let run = |src: &str| {
            let deck = Deck::new(src);
            let sim = |workers| {
                output(deck.run(
                    "sim",
                    &["--probe", "i(v1)", "--method", method, "--threads", workers],
                ))
            };
            let csv = sim("1");
            assert_eq!(csv, sim("4"));
            last_value(&csv, 1)
        };
        // At four periods i(V1) = -2*pi*f*C.
        for (cap, c) in [("1n", 1e-9), ("1u", 1e-6)] {
            let amp = std::f64::consts::TAU * 1e6 * c;
            close(
                run(&sine.replace("x 0 1n", &format!("x 0 {cap}"))),
                -amp,
                amp * 1e-4,
            );
        }
        // The series RC draws the difference between the drive and the
        // low-pass response, including the exponential startup component.
        let wt = std::f64::consts::TAU;
        let load = 0.05 / 100. * wt / (1. + wt * wt) * (1. - (-2_f64).exp());
        close(run(ripple), -0.05 * wt * 0.1 - load, 2e-5);
    }
}

#[test]
fn issue_1169_comparator_steps_transfer_charge_and_restart_at_both_edges() {
    let source = include_str!("../../../../tests/fixtures/issues/1169/cmp.sp");
    let mos = include_str!("../../../../tests/fixtures/issues/1169/mos.sp");
    let run = |src: &str, method| {
        let deck = Deck::new(src);
        let sample = |workers| {
            let r = deck.run("sim", &["--method", method, "--threads", workers]);
            assert!(r.status.success(), "{method} {r:?}");
            String::from_utf8(r.stderr).unwrap()
        };
        let log = sample("1");
        assert_eq!(log, sample("4"));
        log
    };
    for method in ["trap", "gear", "be", "trbdf2"] {
        let log = run(
            &source.replace(
                ".end",
                "\
.meas tran up INTEG i(b1) FROM=0 TO=50n
.meas tran down INTEG i(b1) FROM=50n TO=100n
.end",
            ),
            method,
        );
        // High from 19 to 61 ns. Each 1 V step transfers C times 1 V.
        close(measurement(&log, "x"), 42e-9, 2e-15);
        close(measurement(&log, "up"), -10e-12, 1e-19);
        close(measurement(&log, "down"), 10e-12, 1e-19);
        let e = source.replace("B1 o 0 V={v(a)>0.9?1:0}", "E1 o 0 VALUE={u(v(a)-0.6)}");
        close(measurement(&run(&e, method), "x"), 48e-9, 2e-15);
        // ngspice-47 with the intrinsic Meyer gate and no series resistor.
        close(measurement(&run(mos, method), "x"), 9.78534e-8, 1e-10);
    }
}
