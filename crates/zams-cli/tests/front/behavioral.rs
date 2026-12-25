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
