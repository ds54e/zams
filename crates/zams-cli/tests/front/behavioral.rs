use super::{close, json, output, Deck};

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
fn issue_1524_logistic_source_crosses_the_exp_overflow_threshold() {
    let law = "B1 c 0 V='1.8/(1+exp((v(a)-0.9)*2000))'";
    let deck = Deck::new(&format!(
        "logistic comparator\nVa a 0 1.8\n{law}\nR1 c 0 1k\n.dc Va 0 1.8 0.9"
    ));
    let dc = output(deck.run_exact("dc", &["--probe", "v(c)"]));
    let samples: Vec<f64> = dc
        .lines()
        .skip(1)
        .map(|row| row.rsplit(',').next().unwrap().parse().unwrap())
        .collect();
    assert_eq!(samples, [1.8, 0.9, 0.]);

    let ramp = Deck::new(&format!(
        "filtered comparator
Va a 0 PWL(0 0 100n 1.8)
{law}
R1 c d 1k
C1 d 0 1p
.tran 1n 100n
.meas tran high find v(d) at=40n
.meas tran low find v(d) at=95n"
    ));
    let doc = json::parse(&output(ramp.run("sim", &["--probe", "v(d)", "--json"])));
    let values = &doc["runs"].array()[0]["measurements"];
    close(values["high"].number(), 1.8, 1e-12);
    assert!(values["low"].number().abs() < 1e-20);
}

#[test]
fn high_gain_behavioral_feedback_resolves_small_differential_inputs() {
    for law in [
        "B1 out 0 V='100k*(v(ref)-v(m))'",
        "E1 out 0 VALUE={100k*(v(ref)-v(m))}",
        "B1 out 0 V='5*tanh(20k*(v(ref)-v(m)))'",
    ] {
        let deck = Deck::new(&format!(
            "inverting amplifier
Vref ref 0 2.5
Vin in 0 4.99
Ri in m 10k
Rf out m 10k
{law}
.op"
        ));
        // At this differential input the tanh correction to the
        // closed-loop voltage is less than 1 pV.
        check_dc(&deck, "v(out)", 0.01 / (1. + 2. / 1e5));
    }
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
fn par_ratios_only_need_finite_samples_inside_the_measurement_window() {
    let deck = Deck::new(
        "Divider efficiency
V1 in 0 PWL(0 0 1u 5 90u 5 91u 0)
Vs in a 0
R1 a out 1k
R2 out 0 9k
C1 out 0 1n
.tran 10n 100u
.meas tran vf FIND v(out) AT=80u
.meas tran eff AVG PAR('v(out)*v(out)/9k/(v(in)*i(vs))') FROM=60u TO=80u
.end",
    );
    let run = deck.run("sim", &["--json"]);
    let doc = json::parse(&output(run));
    let results = &doc["runs"].array()[0]["measurements"];
    close(results["vf"].number(), 4.5, 1e-8);
    close(results["eff"].number(), 0.9, 1e-8);
}

#[test]
fn par_comparisons_use_the_requested_samples_on_a_linear_ramp() {
    let deck = Deck::new(
        "Grouped PAR operands
V1 a 0 PWL(0 0 1 1)
R1 a 0 1k
.tran 0.125 1
.meas tran below FIND PAR('v(a) >= 0.5 ? 1 : 0') AT=0.25
.meas tran equal FIND PAR('v(a) >= 0.5 ? 1 : 0') AT=0.5
.meas tran peak MAX PAR('v(a) == 0.5 ? 1 : 0')
.meas tran crossing WHEN PAR('2 * v(a)')=0.5 RISE=1
.meas tran rhs FIND PAR('1 + v(a)') WHEN v(a)=PAR('v(a) >= 0 ? 0.75 : 0') RISE=1
.end",
    );
    let doc = json::parse(&output(deck.run("sim", &["--json"])));
    let results = &doc["runs"].array()[0]["measurements"];
    assert_eq!(results["below"].number(), 0.);
    assert_eq!(results["equal"].number(), 1.);
    assert_eq!(results["peak"].number(), 1.);
    close(results["crossing"].number(), 0.25, 1e-12);
    close(results["rhs"].number(), 1.75, 1e-12);
}

#[test]
fn par_zero_divisor_only_invalidates_the_affected_dc_measurement() {
    let deck = Deck::new(
        "Divider gain
V1 in 0 0
R1 in out 1k
R2 out 0 1k
.dc V1 0 1 0.25
.meas dc bad FIND PAR('v(out)/v(in)') AT=0
.meas dc invalid AVG PAR('v(out)/v(in)') FROM=0 TO=1
.meas dc gain FIND PAR('v(out)/v(in)') AT=0.25
.meas dc mean AVG PAR('v(out)/v(in)') FROM=0.25 TO=1
.meas dc at_crossing FIND PAR('v(out)/v(in)') WHEN v(in)=PAR('v(out)+0.25')
.meas dc vf FIND v(out) AT=1
.end",
    );
    let run = deck.run("dc", &["--json", "--probe", "v(out)"]);
    assert_eq!(run.status.code(), Some(5), "{run:?}");
    let doc = json::parse(std::str::from_utf8(&run.stdout).unwrap());
    let results = &doc["runs"].array()[0]["measurements"];
    assert!(matches!(results["bad"], json::Json::Null));
    assert!(matches!(results["invalid"], json::Json::Null));
    for key in ["gain", "mean", "at_crossing", "vf"] {
        close(results[key].number(), 0.5, 1e-12);
    }
}

#[test]
fn issue_2060_switch_opening_preserves_the_input_power_measurement() {
    // The threshold crossings are 510 ns apart. Include off-state leakage.
    let expected = 24. * 24. * (0.255 / 6.11 + 0.745 / 1_000_006.01);
    for readout in [
        ".meas tran p avg par('-v(in0)*i(Vin)')",
        "Bx x 0 V={-24*i(Vin)}\n.meas tran p avg v(x)",
    ] {
        let deck = Deck::new(&format!(
            "Switched load behind 10 milliohms
Vin in0 0 24
Rin in0 in 10m
S1 in sw g 0 sm
RL sw 0 6
Vg g 0 PULSE(0 5 1u 10n 10n 0.5u 2u)
.model sm sw vt=2.5 vh=0 ron=0.1 roff=1meg
.tran 20n 11u
{readout} from=1u to=11u
.end"
        ));
        let run = |threads| {
            let out = deck.run("sim", &["--threads", threads]);
            let log = String::from_utf8_lossy(&out.stderr);
            assert!(out.status.success(), "{log}");
            log.lines()
                .find_map(|s| s.strip_prefix("p = "))
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        let watts = run("1");
        assert_eq!(watts.to_bits(), run("4").to_bits());
        close(watts, expected, 1e-8);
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
fn trap_uses_instantaneous_winding_voltage_after_each_ramp_restart() {
    let deck = Deck::new(
        "Differential inductance on two current ramps
I1 0 a PWL(0 0 1u 1m 2u 0)
L1 a 0 L='1u*(1+1000*i(L1))'
.tran 1n 2u
.meas tran early FIND v(a) AT=10p
.meas tran rise FIND v(a) AT=0.5u
.meas tran turn FIND v(a) AT=1.00001u
.meas tran fall FIND v(a) AT=1.5u
.end",
    );
    let (_, log) = deterministic_transient(&deck, &["--method", "trap"]);
    // V = L(i) di/dt with slopes of +1000 and -1000 A/s. Check both
    // the first 10 ps and the midpoint of each ramp for alternating error.
    for (name, expected) in [
        ("early", 1.00001e-3),
        ("rise", 1.5e-3),
        ("turn", -1.99999e-3),
        ("fall", -1.5e-3),
    ] {
        close(measurement(&log, name), expected, 1e-11);
    }
}

#[test]
fn issue_1406_differential_storage_conserves_charge_and_flux() {
    let cap = "* AC-coupled varactor: no net charge can reach node o
V1 a 0 PULSE(0 2 0.1u 20n 20n 0.4u 1u)
R0 a b 1k
Cx b o 10p
C1 o 0 C='10p*(1+0.3*v(o))'
.ic v(o)=0.3
Rb o 0 100g
.tran 0.1u 100u
.end";
    let coil = "* saturating inductor in a low-loss loop: no net volt-seconds
I1 0 p PULSE(0 2 0.1u 20n 20n 0.4u 1u)
Rp p 0 1k
Lp p 0 10u
Ls s 0 10u
K1 Lp Ls 0.5
Rm s t 1m
L1 t 0 L='10u*(1+0.3*i(L1))'
.tran 0.1u 100u
.end";

    for (src, probe, law, primitive, expected) in [
        (
            cap,
            "v(o)",
            "C='10p*(1+0.3*v(o))'",
            "Q='10p*(v(o)+0.15*v(o)*v(o))'",
            0.29997,
        ),
        (
            coil,
            "i(L1)",
            "L='10u*(1+0.3*i(L1))'",
            "flux='10u*(x+0.15*x*x)'",
            -0.001012,
        ),
    ] {
        // Keep all 100 periods at default settings. Two periods also exercise
        // carry-over with each explicit method, including the costlier BE run.
        for method in ["", "trap", "gear", "be", "trbdf2"] {
            let mut args = vec!["--probe", probe];
            let mut src = src.to_owned();
            if !method.is_empty() {
                args.extend(["--method", method]);
                src = src.replace("100u", "2u");
            }
            let deck = Deck::new(&src);
            let serial = output(deck.run("sim", &args));
            let reference = output(Deck::new(&src.replace(law, primitive)).run("sim", &args));
            // The default is one thread. CSV round-trips every f64.
            args.extend(["--threads", "4"]);
            assert!(serial == output(deck.run("sim", &args)), "{probe} {method}");
            if method.is_empty() {
                close(last_value(&serial, 1), expected, 5e-6);
            }
            // Compare at the end of each cycle, after the edge has settled.
            assert_eq!(
                serial.lines().count(),
                if method.is_empty() { 1001 } else { 21 }
            );
            assert_eq!(serial.lines().count(), reference.lines().count());
            for (actual, control) in serial.lines().zip(reference.lines()).skip(10).step_by(10) {
                close(last_value(actual, 1), last_value(control, 1), 1e-8);
            }
        }
    }
}

#[test]
fn issue_1406_nonlinear_coefficients_use_terminal_voltage_and_per_copy_current() {
    // At 0.5 us, Q = 0.5 nC = 1 nC * (1-exp(-v)), and each of two
    // windings has flux -0.5 uWb = 1 uWb * atan(i/2).
    for voltage in ["v(b,a)", "(v(b)-v(a))"] {
        let deck = Deck::new(&format!(
            "integrated nonlinear storage
I1 0 a 1m
C1 a b C='1n*exp({voltage})'
Vb b 0 2
.ic v(a)=2 v(b)=2
Vdrive l 0 -1
L1 l 0 L='1u/(1+i(L1)^2)' m=2
.tran 5n 0.5u uic
.end"
        ));
        let csv = output(deck.run("sim", &["--probe", "v(a,b),i(L1)"]));
        close(last_value(&csv, 1), std::f64::consts::LN_2, 1e-9);
        close(last_value(&csv, 2), -2. * 0.5_f64.tan(), 1e-9);
    }
}

#[test]
fn issue_1406_localized_peaks_keep_their_charge() {
    // At 1 uA each us adds 1 pC. The triangle has area 0.105 pC,
    // the Gaussian 0.1*sqrt(pi) pC (both tails are negligible).
    for (law, stop, volts) in [
        (
            "pwl(v(a), 0,1p, 0.28,1p, 0.38,2p, 0.49,1p, 5,1p)",
            2.605,
            2.5,
        ),
        (
            "1p*(1+exp(-((v(a)-1.94)/0.1)^2))",
            5. + 0.1 * std::f64::consts::PI.sqrt(),
            5.,
        ),
    ] {
        let deck = Deck::new(&format!(
            "localized capacitance
I1 0 a 1u
C1 a 0 C='{law}'
.tran 10n {stop}u uic
.end"
        ));
        let run = |threads| output(deck.run("sim", &["--probe", "v(a)", "--threads", threads]));
        let csv = run("1");
        assert!(csv == run("4"), "{law}");
        close(last_value(&csv, 0), stop * 1e-6, 1e-20);
        close(last_value(&csv, 1), volts, 1e-8);
        // Beyond the peak, every sample must retain the entire extra area.
        for row in csv.lines().skip(1) {
            let time = last_value(row, 0) * 1e6;
            if time > stop - 1. {
                close(last_value(row, 1), volts + time - stop, 1e-8);
            }
        }
    }
}

#[test]
fn issue_1406_piecewise_laws_split_at_each_boundary() {
    // The voltage difference sees a 0.105 pC rectangle. The two
    // windings each cross the same triangle in the negative direction.
    let deck = Deck::new(
        "localized charge and flux
I1 0 a 1u
Vb b 0 2
C1 a b C='if(v(a)-v(b)<0.28,1p,if(v(a)-v(b)<0.385,2p,1p))'
Vdrive l 0 -1
L1 l 0 L='pwl(-i(L1),0,1u,0.28,1u,0.38,2u,0.49,1u,5,1u)' m=2
.ic v(a)=2 v(b)=2
.tran 10n 2.605u uic
.end",
    );
    let csv = output(deck.run("sim", &["--probe", "v(a,b),i(L1)"]));
    close(last_value(&csv, 1), 2.5, 1e-8);
    close(last_value(&csv, 2), -5., 1e-8);
}

#[test]
fn issue_1406_storage_trials_backtrack_inside_the_domain() {
    // At zero the nonlinear sink has zero slope. The first Newton update
    // is 1 V, beyond the 0.9 V pole, but KCL balances at exactly 0.75 V.
    let source = "varactor trial outside the domain
I1 0 a PWL(0 1m 1n 1m 2n 0.8m)
R1 a 0 1k
B1 a 0 I='v(a)^2/2250'
Cvar a 0 C='1p/sqrt(1-v(a)/0.9)'
.tran 100p 5n
.end";
    let deck = Deck::new(source);
    check_dc(&deck, "v(a)", 0.75);
    let reference =
        Deck::new(&source.replace("C='1p/sqrt(1-v(a)/0.9)'", "Q='1.8p*(1-sqrt(1-x/0.9))'"));
    let run = |deck: &Deck, threads| {
        let run = deck.run("sim", &["--probe", "v(a)", "--threads", threads]);
        assert!(
            run.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        output(run)
    };
    let actual = run(&deck, "1");
    assert_eq!(actual, run(&deck, "4"));
    let expected = run(&reference, "1");
    assert_eq!(actual.lines().count(), expected.lines().count());
    for (row, control) in actual.lines().zip(expected.lines()).skip(1) {
        close(last_value(row, 1), last_value(control, 1), 1e-8);
    }

    // The first equal-inductance split also proposes 1 A. Here the
    // integral enters the DC merit residual directly through the loop.
    let pair = Deck::new(
        "winding trial outside the domain
I1 0 a 2
Lvar a 0 L='1m/sqrt(1-i(Lvar)/0.9)'
L2 a 0 1m
.op
.end",
    );
    check_dc(&pair, "i(lvar)", 0.8);
}

#[test]
fn issue_1406_transient_storage_overshoot_retries_the_step() {
    // The initial BE step is 1% of TSTEP. Charging from zero by 1 pC
    // proposes 1 V on the first tangent. After cutback, Q(V) = 1 pC
    // has the exact solution V = 13/18 V.
    let source = "large initial charge step
I1 0 a 1u
Cvar a 0 C='1p/sqrt(1-v(a)/0.9)'
.tran 100u 1u uic
.end";
    let run = |source: &str| {
        let run = Deck::new(source).run("sim", &["--probe", "v(a)", "--method", "be"]);
        assert!(
            run.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        last_value(&output(run), 1)
    };
    let actual = run(source);
    close(actual, 13. / 18., 1e-10);
    close(
        actual,
        run(&source.replace("C='1p/sqrt(1-v(a)/0.9)'", "Q='1.8p*(1-sqrt(1-x/0.9))'")),
        1e-10,
    );
    // At 12 pC the exponential law's first trial is nearly 6 V. The
    // coefficient stays finite but quadrature runs out of panels.
    let exponential = source
        .replace("I1 0 a 1u", "I1 0 a 12u")
        .replace("C='1p/sqrt(1-v(a)/0.9)'", "C='2p+4e-22*exp(v(a)/0.02585)'");
    close(
        run(&exponential),
        run(&exponential.replace(
            "C='2p+4e-22*exp(v(a)/0.02585)'",
            "Q='2p*x+0.02585*4e-22*(exp(x/0.02585)-1)'",
        )),
        1e-10,
    );
}

#[test]
fn issue_1406_storage_retry_tolerates_sub_ulp_leakage() {
    // The first BE trial overshoots the varactor pole. On cutback the
    // 10 pA leak removes less than one ulp of 10 uC * atan(1) from C2.
    let deck = Deck::new(
        "small leak during varactor retry
I1 0 a 10m
Cvar a 0 C='1p/sqrt(1-v(a)/0.9)'
C2 y 0 C='10u/(1+v(y)^2)'
I2 y 0 10p
.ic v(y)=1
.tran 10n 100p uic
.end",
    );
    let csv = output(deck.run("sim", &["--probe", "v(a),v(y)", "--method", "be"]));
    close(last_value(&csv, 1), 13. / 18., 1e-10);
    close(last_value(&csv, 2), 1., 1e-14);
}

#[test]
fn issue_1406_overcharge_fails_promptly_even_while_another_node_moves() {
    use std::process::{Command, Stdio};
    use std::time::{Duration, Instant};

    // Neither an independent RC nor a coupling capacitor that changes
    // the total row charge can prevent the varactor reaching its pole.
    for branch in [
        "",
        "V2 x 0 SIN(0 1 1meg)\nR2 x y 1k\nC2 y 0 1n",
        "V2 x 0 SIN(0 1 1meg)\nC2 x a 10f",
    ] {
        let deck = Deck::new(&format!(
            "varactor overcharge
I1 0 a 2u
Cvar a 0 C='1p/sqrt(1-v(a)/0.9)'
{branch}
.tran 100u 1u uic
.end"
        ));
        let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args(["sim", "--netlist", "test.sp"])
            .args(["--probe", "v(a)", "--method", "be"])
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let start = Instant::now();
        while child.try_wait().unwrap().is_none() {
            if start.elapsed() > Duration::from_secs(10) {
                let _ = child.kill();
                let _ = child.wait();
                panic!("stalled at the varactor pole with branch {branch:?}");
            }
            std::thread::sleep(Duration::from_millis(10));
        }
        let result = child.wait_with_output().unwrap();
        let error = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && error.contains("cvar:"),
            "{branch:?}: {error}"
        );
    }
}

#[test]
fn issue_1406_storage_errors_identify_the_law() {
    for (card, expected) in [
        (
            "Cbad a 0 C='10p/sqrt(v(a))'",
            "cbad: non-finite storage coefficient at zero",
        ),
        (
            "Lbad a 0 L='1u/sqrt(i(Lbad))'",
            "lbad: non-finite storage coefficient at zero",
        ),
        (
            "Cbad a 0 C='1p/sqrt(1-v(a))'",
            "cbad: non-finite storage coefficient or integral",
        ),
        (
            "Cbad a 0 C='1p*(2+sin(1meg*v(a)))'",
            "cbad: storage integral exhausted its panel budget",
        ),
        ("Cbad a 0 C='1p*ddt(v(a))'", "ddt"),
        ("Lbad a 0 L='1u*ddt(i(Lbad))'", "ddt"),
    ] {
        let deck = Deck::new(&format!("invalid law\nV1 a 0 1 AC 1\n{card}\n.end"));
        let run = deck.run("ac", &["--probe", "i(V1)", "--start", "1meg"]);
        let error = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success() && error.contains(expected),
            "{card}: {error}"
        );
    }

    // In a parallel winding constraint the failed flux appears in the
    // DC residual. The error must still identify the original winding.
    let pair = Deck::new(
        "parallel storage error
I1 0 a 1
Lbad a 0 L='1m*(2+sin(1meg*i(Lbad)))'
L2 a 0 1m
.op
.end",
    );
    let run = pair.run("dc", &["--probe", "i(Lbad)"]);
    let error = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success()
            && error.contains("lbad: storage integral exhausted its panel budget"),
        "{error}"
    );
}

#[test]
fn issue_1406_integral_ac_hb_and_shooting_match_explicit_charge() {
    let source = "nonlinear low pass
V1 in 0 DC 1 AC 1 SIN(1 0.2 1meg)
R1 in a 1k
C1 a 0 C='100p*(1+v(a)^2)'
.tran 10n 3u
.end";
    let deck = Deck::new(source);
    let control = Deck::new(&source.replace("C='100p*(1+v(a)^2)'", "Q='100p*(x+x^3/3)'"));
    // The bias is 1 V, so the small-signal capacitance is 200 pF.
    let ac = output(deck.run("ac", &["--probe", "v(a)", "--start", "1meg"]));
    let wc = std::f64::consts::TAU * 1e6 * 1e3 * 200e-12;
    close(last_value(&ac, 1), 1. / (1. + wc * wc), 1e-12);
    close(last_value(&ac, 2), -wc / (1. + wc * wc), 1e-12);
    for (command, args, col, tolerance) in [
        (
            "hb",
            &["--probe", "v(a)", "--fund", "1meg", "--harmonics", "9"][..],
            4,
            1e-10,
        ),
        ("pss", &["--probe", "v(a)", "--period", "1u"][..], 1, 1e-7),
    ] {
        let actual = output(deck.run(command, args));
        let reference = output(control.run(command, args));
        assert!(actual.lines().count() > 5);
        assert_eq!(actual.lines().count(), reference.lines().count());
        for (row, expected) in actual.lines().zip(reference.lines()).skip(1) {
            close(last_value(row, col), last_value(expected, col), tolerance);
        }
    }
}

#[test]
fn issue_1406_integral_checkpoint_replays_and_rejects_product_history() {
    let source = "restart nonlinear storage
V1 in 0 SIN(1 0.2 1meg)
R1 in a 1k
C1 a 0 C='100p*(1+v(a)^2)'
.tran 10n 3u
.end";
    let deck = Deck::new(source);
    let save = |path| {
        output(deck.run(
            "sim",
            &["--probe", "v(a)", "--save-state", path, "--save-at", "1.1u"],
        ))
    };
    let full = save("state");
    let restart = |path| {
        deck.run(
            "sim",
            &["--probe", "v(a)", "--restart", path, "--threads", "4"],
        )
    };
    let resumed = output(restart("state"));
    let (_, tail) = resumed.split_once('\n').unwrap();
    assert!(tail.lines().count() > 100 && full.ends_with(tail));

    // An external control retains the old coefficient * ddt(v) stamp.
    deck.write("test.sp", &source.replace("v(a)^2", "v(a)^2+0*v(in)"));
    save("product");
    deck.write("test.sp", source);
    let rejected = restart("product");
    let error = String::from_utf8_lossy(&rejected.stderr);
    assert!(
        !rejected.status.success() && error.contains("checkpoint") && error.contains("mismatch"),
        "{error}"
    );
}

#[test]
fn issue_1406_external_controls_do_not_drive_held_storage_states() {
    // Both coefficients ramp, but dv/dt and di/dt are zero.
    let deck = Deck::new(
        "externally controlled storage
V1 a 0 1
V2 c 0 PWL(0 0 1u 1)
C1 a 0 C='1n*(1+v(a)+v(c))'
I1 0 l 1m
L1 l 0 L='1u*(1+1000*i(L1)+time*1meg)'
.tran 10n 1u
.end",
    );
    let csv = output(deck.run("sim", &["--probe", "i(V1),v(l)"]));
    close(last_value(&csv, 1), 0., 1e-12);
    close(last_value(&csv, 2), 0., 1e-12);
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

fn deterministic_transient(deck: &Deck, args: &[&str]) -> (String, String) {
    let run = |threads: &str| {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&deck.0)
            .args(["sim", "test.sp", "--threads", threads])
            .args(args)
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&out.stderr).into_owned();
        (output(out), log)
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    one
}

#[test]
fn delay_taps_bracket_comparator_edges_without_charge_storage() {
    for (comparator, delay) in [
        ("B1 cmp 0 V={v(in)>0.5?1:0}", "E1 out 0 cmp 0 1"),
        ("B1 cmp 0 V={v(in)>0.5?1:0}", "G1 0 out cmp 0 1m"),
        ("E2 cmp 0 VALUE={if(v(in)>0.5,1,0)}", "E1 out 0 cmp 0 1"),
    ] {
        let deck = Deck::new(&format!(
            "delayed comparator
Vin in 0 PULSE(0 1 5n 1n 1n 9n 20n)
Rin in 0 1k
{comparator}
{delay} TD=3n
R1 out 0 1k
.tran 1n 100n
.meas tran t1 when v(out)=0.5 rise=1
.meas tran area integ v(out)
.end"
        ));
        for method in ["trap", "gear", "be", "trbdf2"] {
            let (_, log) = deterministic_transient(&deck, &["--method", method]);
            close(measurement(&log, "t1"), 8.5e-9, 1e-12);
            close(measurement(&log, "area"), 50e-9, 1e-12);
        }
    }
}

#[test]
fn issue_1445_ddt_charge_resolves_rc_startup_and_restart() {
    let rc = "Charge a 10 pF capacitor
Vin in 0 1
Rz in z 1k
B1 z 0 I={ddt(10p*v(z))}
.tran 2u 100u uic
.meas tran v10 find v(z) at=10n
.meas tran t50 when v(z)=0.5 rise=1
.end";
    let device = Deck::new(rc);
    let capacitor = Deck::new(&rc.replace("B1 z 0 I={ddt(10p*v(z))}", "Cz z 0 10p"));
    // tau = 10 ns. ngspice-47 with a 10 ps maximum step gives
    // 0.632121 V and 6.93147 ns on the physical capacitor.
    let check = |log: &str, delay: f64| {
        close(measurement(log, "v10"), 1. - (-1_f64).exp(), 0.003);
        close(
            measurement(log, "t50") - delay,
            10e-9 * std::f64::consts::LN_2,
            0.08e-9,
        );
    };
    for method in ["trap", "gear", "trbdf2", "be"] {
        let args = ["--method", method, "--probe", "v(z)"];
        let (_, log) = deterministic_transient(&device, &args);
        check(&log, 0.);
        let reference = capacitor.run("sim", &args);
        assert!(reference.status.success(), "{reference:?}");
        let reference = String::from_utf8(reference.stderr).unwrap();
        close(
            measurement(&log, "v10"),
            measurement(&reference, "v10"),
            0.003,
        );
    }
    let step = rc
        .replace("Vin in 0 1", "Vin in 0 PWL(0 0 10u 0 10u 1)")
        .replace(" uic", "")
        .replace("at=10n", "at=10.01u");
    check(&deterministic_transient(&Deck::new(&step), &[]).1, 10e-6);
}

fn rc_step(element: &str, method: &str, span: &str, drive: f64) -> (f64, usize) {
    let deck = Deck::new(&format!(
        "One RC time constant
Vin in 0 {drive}
Ven en 0 1
Rz in z 1k
{element}
.tran {span} uic
.meas tran v10 find v(z) at=10n
.end"
    ));
    let out = deck.run("sim", &["--probe", "v(z)", "--method", method, "--profile"]);
    let log = String::from_utf8_lossy(&out.stderr).into_owned();
    output(out);
    let steps = log
        .split_whitespace()
        .find_map(|s| s.strip_prefix("accepted="))
        .unwrap_or_else(|| panic!("{log}"))
        .parse()
        .unwrap();
    (measurement(&log, "v10"), steps)
}

#[test]
fn issue_1445_live_ddt_multipliers_retain_their_constant_scales() {
    let run = |law: &str, span, drive| rc_step(&format!("B1 z 0 I={{{law}}}"), "trap", span, drive);
    // dQ/dV = 10 pF * (1 + 0.1 V) in either representation.
    // At 1 V, -1.1 ln(1 - Vz) - 0.1 Vz = 1. At 10 uV the absolute
    // charge allowance dominates and losing the 10 pF scale doubles the work.
    for (drive, target) in [(1., 0.619160885), (10e-6, 6.3212e-6)] {
        let (v, steps) = run("10p*(1+0.1*v(z))*ddt(v(z))", "10n 10n", drive);
        let (reference, expected) = run("ddt(10p*(v(z)+0.05*v(z)^2))", "10n 10n", drive);
        close(v, target, 0.003 * drive);
        close(v, reference, 0.001 * drive);
        assert!(
            steps.abs_diff(expected) <= expected / 4,
            "{steps} vs {expected}"
        );
    }
    for law in [
        "1e9*v(en)*ddt(1e-20*v(z))",
        "v(en)/1e-9*ddt(1e-20*v(z))",
        "ddt(1e-20*v(z))/(0.5e-9*(1+v(en)))",
        "ddt(1e-20*v(z))/if(v(en)>0,1e-9,1)",
        "ddt(1e-20*v(z))/pwl(v(en),0,1,1,1e-9)",
        "ddt(1e-20*v(z))/max(v(en)-1,1e-9)",
        "ddt(1e-20*v(z))/min(v(en),1e-9)",
        "ddt(1e-20*v(z))/(1e-9+abs(v(en)-1))",
        "if(v(en)>0,1e9,1)*ddt(1e-20*v(z))",
        "pwl(v(en),0,0,1,1e9)*ddt(1e-20*v(z))",
        "(1+1e9*v(en))*ddt(1e-20*v(z))",
        "1e9*if(v(en)>0,ddt(1e-20*v(z)),0)",
        "1e9*(abs(1e-12+ddt(1e-20*v(z)))-1e-12)",
        "1e9*min(1,max(-1,ddt(1e-20*v(z))))",
    ] {
        // A coarse print grid must still resolve the first 10 ns.
        close(run(law, "2u 100u", 1.).0, 1. - (-1_f64).exp(), 0.003);
    }
    let (_, active) = run("ddt(10p*v(z))", "10n 10n", 1.);
    for inactive in ["ddt(v(z)^8)", "tanh(ddt(v(z)^8))", "1/(1+ddt(v(z)^8))"] {
        let law = format!("ddt(10p*v(z))+0*({inactive})");
        let (_, with_zero) = run(&law, "10n 10n", 1.);
        assert_eq!(with_zero, active, "{law}");
    }
}

#[test]
fn issue_1445_continuous_ddt_knee_uses_ordinary_steps() {
    let run = |arg: &str| rc_step(&format!("B1 z 0 I={{ddt({arg})}}"), "trap", "10n 10n", 1.);
    // The same piecewise-linear charge written with positive ramps
    // has no discrete guards. Crossing a knee should cost the same.
    let half = "10p*v(z)+10p*uramp(v(z)-0.5)";
    for (arg, ramps) in [
        ("if(v(z)<0.5,10p*v(z),5p+20p*(v(z)-0.5))", half),
        (
            "if(v(z)<0.3,10p*v(z),3p+20p*(v(z)-0.3))",
            "10p*v(z)+10p*uramp(v(z)-0.3)",
        ),
        (
            "if(v(z)<0.2,10p*v(z),if(v(z)<0.4,2p+20p*(v(z)-0.2),6p+30p*(v(z)-0.4)))",
            "10p*v(z)+10p*uramp(v(z)-0.2)+10p*uramp(v(z)-0.4)",
        ),
        ("10p*v(z)+10p*(v(z)-0.5)*u(v(z)-0.5)", half),
        ("10p*v(z)+5p*(v(z)-0.5)*(1+sgn(v(z)-0.5))", half),
    ] {
        let (v, steps) = run(arg);
        let (reference, expected) = run(ramps);
        close(v, reference, 1e-6);
        assert!(
            steps.abs_diff(expected) <= 1,
            "{arg}: {steps} vs {expected}"
        );
    }

    // At 12 V common mode one input ULP can exceed the roundoff in
    // a law that vanishes at the knee. Check both charge scalings
    // and a continuous current beside the derivative.
    for element in [
        "Cz z 0 10p\nB1 z 0 I={ddt(10p*KNEE)}",
        "Cz z 0 10p\nB1 z 0 I={10p*ddt(KNEE)}",
        "B1 z 0 I={ddt(10p*v(z))+1m*KNEE}",
    ] {
        let shifted = |arg: &str| {
            let law = element.replace("KNEE", arg);
            rc_step(
                &format!("Va a z 12\nVb b 0 12\n{law}"),
                "trap",
                "10n 10n",
                1.,
            )
        };
        let (v, steps) = shifted("(v(a,b)-0.5)*(v(a,b)>0.5)");
        let (reference, expected) = shifted("uramp(v(a,b)-0.5)");
        close(v, reference, 1e-6);
        assert!(
            steps.abs_diff(expected) <= 1,
            "{element}: {steps} vs {expected}"
        );
    }
}

#[test]
fn issue_1445_be_resolves_charge_without_limiting_the_voltage_slope() {
    let (v, steps) = rc_step("B1 z 0 I={ddt(10p*v(z))}", "be", "10n 10n", 1.);
    let (reference, expected) = rc_step("Cz z 0 10p", "be", "10n 10n", 1.);
    close(v, reference, 0.001);
    assert!(
        steps.abs_diff(expected) <= expected / 4,
        "{steps} vs {expected}"
    );
}

#[test]
fn issue_1445_switched_ddt_conserves_charge_across_the_comparison() {
    let circuit = "Switch capacitance at 5 ns
Vin in 0 1
Ven en 0 PWL(0 0 10n 1)
Rz in z 1k
.tran 10n 10n uic
";
    // Doubling C halves the voltage, then the time constant is 20 ns.
    let after = 0.5 * (1. - (-0.5_f64).exp());
    let doubled = 1. - (1. - after) * (-0.25_f64).exp();
    // Switching in Q = 10 pF * Vy instead jumps Q itself. Cz absorbs
    // the impulse, leaving Vz = 0, then tau * Vz' + Vz = Vy.
    let transferred = 1. - (-0.5_f64).exp() - 0.5 * (-1_f64).exp();
    for (element, expected) in [
        ("B1 z 0 I={ddt((10p+10p*(v(en)>0.5))*v(z))}", doubled),
        (
            "Ry in y 1k\nCy y 0 10p\nCz z 0 10p\nB1 z 0 I={ddt(10p*(v(en)>0.5)*v(y))}",
            transferred,
        ),
    ] {
        let ramp = format!("{circuit}{element}\n.end");
        let step = ramp.replace("0 0 10n 1", "0 0 5n 0 5n 1");
        let buffered = step.replace(
            "Ven en 0",
            "Bbuf en 0 V={2*v(buf)}\nEbuf buf 0 ctl 0 0.5\nVen ctl 0",
        );
        let resistive = step.replace("Ven en 0", "Ren ctl en 1k\nVen ctl 0");
        for drive in [&ramp, &step, &buffered, &resistive] {
            let deck = Deck::new(drive);
            for method in ["trap", "gear", "trbdf2", "be"] {
                let (csv, _) =
                    deterministic_transient(&deck, &["--method", method, "--probe", "v(z)"]);
                close(last_value(&csv, 1), expected, 0.003);
            }
        }
    }
}

#[test]
fn issue_1445_stepped_ddt_doubles_capacitance_at_five_ns() {
    // Each function switches from zero to one halfway up the ramp.
    let after = 0.5 * (1. - (-0.5_f64).exp());
    let expected = 1. - (1. - after) * (-0.25_f64).exp();
    for level in [
        "floor(v(en)+0.5)",
        "ceil(v(en)-0.5)",
        "int(v(en)+0.5)",
        "nint(v(en))",
        "round(v(en))",
    ] {
        let deck = Deck::new(&format!(
            "Switched charge
Vin in 0 1
Ven en 0 PWL(0 0 10n 1)
Rz in z 1k
B1 z 0 I={{ddt((10p+10p*{level})*v(z))}}
.tran 10n 10n uic
.end"
        ));
        let (csv, _) = deterministic_transient(&deck, &["--method", "trap", "--probe", "v(z)"]);
        close(last_value(&csv, 1), expected, 0.003);
    }
}

#[test]
fn issue_1445_ddt_charge_scale_survives_a_zero_crossing() {
    let run = |law: &str| {
        let deck = Deck::new(&format!(
            "Clipped charge
Vs s 0 sin(0.2 0.9 1meg)
Rn s n 1k
Cn n 0 200p
B1 0 q I={{{law}}}
Rq q 0 1k
.tran 100n 2.5u
.meas tran vq find v(q) at=2.5u
.end"
        ));
        let out = deck.run("sim", &[]);
        let log = String::from_utf8_lossy(&out.stderr).into_owned();
        output(out);
        measurement(&log, "vq")
    };
    // Vq = 1 us * tanh(Vn)^2 * dVn/dt for a 200 ns RC low-pass.
    let outside = run("1n*ddt(v(n)-tanh(v(n)))");
    let inside = run("ddt(1n*(v(n)-tanh(v(n))))");
    close(outside, -0.69715538, 0.003);
    close(outside, inside, 0.001);
}

#[test]
fn issue_1445_be_checks_the_derivative_over_the_trial_interval() {
    let deck = Deck::new(
        "Current from a nonlinear charge
Vs s 0 1
Rn s n 1k
Cn n 0 200p
B1 0 q I={1n*ddt((v(n)-0.5)^2)}
Rq q 0 1k
.tran 10n 10n uic
.end",
    );
    let csv = output(deck.run("sim", &["--method", "be", "--probe", "v(q)"]));
    let decay = (-10_f64 / 200.).exp();
    close(last_value(&csv, 1), 10. * (0.5 - decay) * decay, 0.01);
}

#[test]
fn issue_1445_be_keeps_the_chord_check_for_a_stationary_rate() {
    // At 1 uV the moving RC contributes at most 5 uV at q. Neither
    // that rate nor a stationary one can account for the 1 V edge.
    for source in [
        "B1 0 q I={1n*ddt(v(n))+1m*(v(ctl)>0.5)}",
        "B1 0 q I={1n*ddt(v(n))}\nB2 0 q I={1m*(v(ctl)>0.5)}",
        "B1 0 q I={1n*ddt(v(n))+0.5m*(1+tanh(1e5*(v(ctl)-0.5)))}",
    ] {
        for drive in ["Rn n 0 1k", "Vs s 0 1u\nRn s n 1k"] {
            let deck = Deck::new(&format!(
                "Control edge at 5 ns
Vctl ctl 0 PWL(0 0 10n 1)
{drive}
Cn n 0 200p
{source}
Rq q 0 1k
.tran 10n 10n uic
.meas tran edge when v(q)=0.5 rise=1
.end"
            ));
            let (_, log) = deterministic_transient(&deck, &["--method", "be", "--probe", "v(q)"]);
            close(measurement(&log, "edge"), 5e-9, 1e-14);
        }
    }
}

#[test]
fn issue_1445_ddt_flux_resolves_rl_startup() {
    // Voltage across a 10 nH winding fed through 1 ohm.
    let rl = "RL step
Vin in 0 1
Rz in z 1
B1 z 0 V={ddt(10n*i(B1))}
.tran 2u 100u uic
.meas tran v10 find v(z) at=10n
.end";
    let deck = Deck::new(rl);
    let corner = Deck::new(
        &rl.replace("Vin in 0 1", "Vin in 0 PWL(0 0 10u 0 10u 1)")
            .replace(" uic", "")
            .replace("at=10n", "at=10.01u"),
    );
    for method in ["trap", "gear", "trbdf2", "be"] {
        for case in [&deck, &corner] {
            let (_, log) = deterministic_transient(case, &["--method", method, "--probe", "v(z)"]);
            close(measurement(&log, "v10"), (-1_f64).exp(), 0.003);
        }
    }
}

#[test]
fn issue_1468_fixed_clock_resolves_passive_peak_detector() {
    for step in ["40n", "20n"] {
        let deck = Deck::new(&format!(
            "Passive peak detector
V1 in 0 PULSE(0 10 0 20n 20n 480n 1u)
R1 in g 10
C1 g 0 200p
R2 g 0 10k
D1 g o dm
.model dm d(is=1e-12)
Co o 0 10n
Ro o 0 1meg
.tran {step} 100u
.end"
        ));
        let args = ["--probe", "v(o)", "--fixed-clock", "1u"];
        let (csv, _) = deterministic_transient(&deck, &args);
        let full = output(deck.run("sim", &[&args[..], &["--max-skip-cycles", "1"]].concat()));
        let parse = |row: &str| {
            row.split(',')
                .map(|x| x.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        };
        let cycles: Vec<_> = full.lines().skip(1).map(parse).collect();
        assert_eq!(cycles.len(), 100);
        assert!(csv.lines().skip(1).count() < cycles.len());
        for row in csv.lines().skip(1) {
            let v = parse(row);
            assert_eq!(v[1], v[0] * 1e-6);
            assert!(v[4] >= 0. && v[5] <= 10., "{row}");
            let reference = &cycles[v[0] as usize];
            for i in 2..=5 {
                close(v[i], reference[i], 0.002);
            }
        }
        assert_eq!(last_value(&csv, 0), 99.);
        // ngspice-47 at 100 us with a 1 ns maximum step.
        close(last_value(&csv, 3), 9.55370, 0.001);
    }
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
fn initial_condition_on_a_driven_output_preserves_kcl_and_checks_the_voltage() {
    for law in [
        "B1 out 0 V='v(in)'",
        "B1 out 0 V='v(in)*v(in)'",
        "E1 out 0 VALUE={v(in)}",
        "E1 out 0 POLY(1) in 0 0 1",
        "E1 out 0 TABLE {v(in)}=(0,0) (5,5)",
        "Vs in s 0\nRs s 0 1k\nH1 out 0 Vs 1k",
        "E1 out 0 in 0 1",
    ] {
        let src = format!(
            "buffer\nVin in 0 PULSE(1 2 1u 1n 1n 5u 10u)\n{law}\n\
             R1 out f 1k\nC1 f 0 1n\n.ic v(out)=1 v(f)=0\n.tran 5n 1u\n.end"
        );
        let deck = Deck::new(&src);
        let run = |threads| output(deck.run("sim", &["--probe", "v(f)", "--threads", threads]));
        let csv = run("1");
        assert_eq!(csv, run("4"), "{law}");
        let (_, v) = csv.lines().last().unwrap().split_once(',').unwrap();
        close(v.parse().unwrap(), 1. - (-1_f64).exp(), 1e-6);

        let bad =
            Deck::new(&src.replace("v(out)=1", "v(out)=0.5")).run("sim", &["--probe", "v(f)"]);
        let err = String::from_utf8_lossy(&bad.stderr);
        assert_eq!(bad.status.code(), Some(4), "{law}: {err}");
        assert!(
            err.contains("ideal constraint conflict") && err.contains("initial condition out"),
            "{law}: {err}"
        );
    }
}

#[test]
fn floating_or_current_dependent_outputs_keep_their_initial_clamp() {
    for (law, initial) in [
        ("B1 out ret V='v(in)'\nRret ret 0 1k", 2.),
        ("B1 out 0 V='v(in)+1000*i(B1)'", 0.5),
    ] {
        let deck = Deck::new(&format!(
            "independent clamp\nVin in 0 1\n{law}\nC1 out 0 1n\n\
             .ic v(out)={initial}\n.tran 1n 2n\n.end"
        ));
        let csv = output(deck.run("sim", &["--probe", "v(out)"]));
        let (_, v) = csv.lines().last().unwrap().split_once(',').unwrap();
        close(
            v.parse().unwrap(),
            1. + (initial - 1.) * (-0.002_f64).exp(),
            1e-8,
        );
    }
}

// Both ends follow the same RC solution. Compare every accepted time and
// both voltages bit for bit across worker counts, including the initial bias.
fn check_rc_startup(
    src: &str,
    other: &str,
    initial: f64,
    target: f64,
    resistance: f64,
) -> Vec<u64> {
    let deck = Deck::new(src);
    let run = |threads| {
        let path = format!("{threads}.zwf");
        output(deck.run(
            "sim",
            &[
                "--probe",
                &format!("v(out),v({other})"),
                "--threads",
                threads,
                "--wave-grid",
                "accepted",
                "--wave-out",
                &path,
            ],
        ));
        let file = std::fs::File::open(deck.0.join(path)).unwrap();
        let mut reader = zams_cli::zwf::Reader::open(file).unwrap();
        let rows = reader.run_rows(0).unwrap();
        let times = reader.samples(0, rows.clone()).unwrap();
        let out = reader.samples(1, rows.clone()).unwrap();
        let other = reader.samples(2, rows).unwrap();
        assert_eq!(
            (times[0], out[0], other[0]),
            (0., initial, initial),
            "{src}"
        );
        let tau = resistance * 1e-9;
        close(times.last().unwrap() / tau.abs(), 0.002, 1e-16);
        for (&t, (&a, &b)) in times.iter().zip(out.iter().zip(&other)) {
            let expected = target + (initial - target) * (-t / tau).exp();
            close(a, expected, 1e-8);
            close(b, expected, 1e-8);
        }
        times
            .into_iter()
            .chain(out)
            .chain(other)
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    let reference = run("1");
    assert_eq!(reference, run("4"), "{src}");
    reference
}

#[test]
fn series_ammeter_feedback_keeps_the_output_clamp() {
    // C dv/dt = -(v - target)/R. Keep the two samples at |t/RC| = .001, .002.
    for (law, target, resistance, times) in [
        ("B1 x 0 V='v(in)+1000*i(Vs)'", 1., 1e3, "1n 2n"),
        ("H1 x 0 Vs 1k", 0., 1e3, "1n 2n"),
        ("E1 x 0 VALUE={5-0.1*i(Vs)}", 5., -0.1, "100f 200f"),
    ] {
        // The extra load allocates x before out. Its current bypasses Vs,
        // so the sensed RC dynamics must be unchanged.
        for load in ["", "Rx x 0 1k\n"] {
            let run = |ic| {
                let src = format!(
                    "series current feedback\n{load}Vin in 0 1\n{law}\nVs out x 0\nC1 out 0 1n\n\
                     .ic {ic}\n.tran {times}\n.end"
                );
                check_rc_startup(&src, "x", 0.5, target, resistance)
            };
            let single = run("v(out)=0.5");
            assert_eq!(single, run("v(x)=0.5 v(out)=0.5"), "{law} {load}");
            assert_eq!(single, run("v(out)=0.5 v(x)=0.5"), "{law} {load}");
        }
    }
}

#[test]
fn linear_buffer_keeps_the_independent_input_clamp_in_either_order() {
    let buffer = "E1 out 0 in 0 1";
    let rc = "R1 in 0 1k\nC1 in 0 1n";
    let loaded = format!("Rload out 0 1k\n{buffer}");
    for (first, last) in [(buffer, rc), (rc, buffer), (loaded.as_str(), rc)] {
        let src = |ic| format!("buffer\n{first}\n{last}\n.ic {ic}\n.tran 1n 2n\n.end");
        let run = |ic| check_rc_startup(&src(ic), "in", 1., 0., 1e3);
        let single = run("v(in)=1");
        assert_eq!(single, run("v(out)=1 v(in)=1"));
        assert_eq!(single, run("v(in)=1 v(out)=1"));

        // The deferred output must still participate in the conflict witness.
        let bad = Deck::new(&src("v(out)=0.5 v(in)=1")).run("sim", &["--probe", "v(out)"]);
        assert_eq!(bad.status.code(), Some(4));
        let err = String::from_utf8_lossy(&bad.stderr);
        for label in [
            "ideal constraint conflict",
            "initial condition in",
            "initial condition out",
        ] {
            assert!(err.contains(label), "{err}");
        }
    }
}

#[test]
fn deferred_ic_respects_the_newton_voltage_tolerances() {
    for (law, initial, loose, tight) in [
        // The two inputs differ by one ULP before amplification.
        (
            "1e5*(v(in)-0.3)",
            0.,
            "reltol=1e-4 vntol=1e-9",
            "reltol=1e-4 vntol=1e-13",
        ),
        (
            "v(in)",
            0.30001,
            "reltol=1e-4 vntol=1e-9",
            "reltol=1e-6 vntol=1e-9",
        ),
    ] {
        let run = |options| {
            Deck::new(&format!(
                "voltage tolerances\nVin in 0 0.30000000000000004\nB1 out 0 V='{law}'\n\
                 R1 out 0 1k\n.ic v(out)={initial}\n.options {options}\n.tran 1n 2n\n.end"
            ))
            .run("sim", &["--probe", "v(out)"])
        };
        let csv = output(run(loose));
        assert_ne!(last_value(&csv, 1), initial);
        let bad = run(tight);
        assert_eq!(bad.status.code(), Some(4), "{law}: {bad:?}");
        assert!(String::from_utf8_lossy(&bad.stderr).contains("initial condition out"));
    }
}

#[test]
fn series_inductor_keeps_both_dc_branch_currents_determined() {
    let deck = Deck::new(
        "inductor at DC\nVin in 0 1\nB1 x 0 V='v(in)'\nL1 x out 1u\nR1 out 0 1k\n\
         .ic v(out)=1\n.tran 1n 2n\n.end",
    );
    let csv = output(deck.run("sim", &["--probe", "v(out),i(L1),i(B1)"]));
    close(last_value(&csv, 1), 1., 1e-12);
    close(last_value(&csv, 2), 1e-3, 1e-15);
    close(last_value(&csv, 3), -1e-3, 1e-15);
}

#[test]
fn typed_voltage_contribution_checks_ic_after_initial_step() {
    let deck = Deck::new("");
    for (law, expected, final_voltage) in [
        ("@(initial_step) x=V(in); V(out)<+transition(x);", 1, 1.),
        ("@(initial_step) x=V(in); V(out)<+x;", 1, 1.),
        ("V(out)<+idt(V(in),0);", 0, 2e-9),
    ] {
        deck.write(
            "driver.va",
            &format!(
                "module drive(inout electrical in,out); real x;
                 analog begin {law} end endmodule"
            ),
        );
        for initial in [1, 0] {
            deck.write(
                "test.sp",
                &format!(
                    "typed driver\nVin in 0 1\nR1 out 0 1k\n.ic v(out)={initial}\n.tran 1n 2n\n.end"
                ),
            );
            let run = deck.run("sim", &["--typed-vams", "driver.va", "--probe", "v(out)"]);
            if initial == expected {
                close(last_value(&output(run), 1), final_voltage, 1e-15);
            } else {
                assert_eq!(run.status.code(), Some(4), "{law}");
                let err = String::from_utf8_lossy(&run.stderr);
                assert!(err.contains("initial condition out"), "{law}: {err}");
            }
        }
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn compiled_voltage_contribution_checks_grounded_and_biased_returns() {
    let deck = Deck::new("");
    deck.write(
        "buffer.va",
        r#"`include "disciplines.vams"
module buffer(p,n,s); inout p,n,s; electrical p,n,s;
  analog V(p,n) <+ V(s);
endmodule
"#,
    );
    super::compile_osdi_fixture(&deck, &deck.0.join("buffer.va"));
    for (return_pin, expected) in [("0", 1.), ("ref", 1.25)] {
        let run = |initial, threads| {
            deck.write(
                "test.sp",
                &format!(
                    "compiled voltage\nVin in 0 1\nVref ref 0 0.25\nN1 out {return_pin} in mbuf\n\
                 .model mbuf buffer\nR1 out 0 1k\n.ic v(out)={initial}\n.tran 1n 2n\n.end"
                ),
            );
            deck.run(
                "sim",
                &[
                    "--osdi",
                    "model.osdi",
                    "--probe",
                    "v(out)",
                    "--threads",
                    threads,
                ],
            )
        };
        let csv = output(run(expected, "1"));
        assert_eq!(csv, output(run(expected, "4")));
        close(last_value(&csv, 1), expected, 1e-12);
        let bad = run(0.5, "1");
        assert_eq!(bad.status.code(), Some(4));
        assert!(String::from_utf8_lossy(&bad.stderr).contains("initial condition out"));
    }
}

#[test]
fn pwl_time_voltage_knees_preserve_both_transient_adjoints() {
    for drive in ["B1 a 0 v", "E1 a 0 value"] {
        let deck = format!(
            "RC divider
{drive}=pwl(time,0,1,0.2u,3,0.5u,1,0.9u,2)
R1 a c 1k
R2 c 0 1k
C1 c 0 100p
.tran 5n 1u
.end"
        );
        let terminal = |r| {
            let d = Deck::new(&deck.replace("a c 1k", &format!("a c {r}")));
            last_value(&output(d.run("sim", &["--probe", "v(c)"])), 1)
        };
        let fd = (terminal(1010) - terminal(990)) / 20.;
        let d = Deck::new(&deck);
        let sens = output(d.run("sens", &["--analysis", "tran", "--probe", "v(c)"]));
        let r1 = sens.lines().find(|row| row.starts_with("\"r1\",")).unwrap();
        close(r1.split(',').nth(2).unwrap().parse().unwrap(), fd, 1e-7);

        let mm = Deck::new(&deck.replace("R1 a c 1k", ".param rr=agauss(1k,10,1)\nR1 a c {rr}"));
        let report = output(mm.run("tranmatch", &["--probe", "v(c)"]));
        close(last_value(&report, 3), -10. * fd, 1e-6);
    }
}

#[test]
fn issue_1652_prescribed_voltage_step_preserves_both_transient_adjoints() {
    for (load, probe) in [
        ("R1 a out 1k\nC1 out 0 500p", "v(out)"),
        ("R1 a 0 1k\nC1 a 0 500p", "v(a)"),
    ] {
        let deck = format!(
            "Fixed step
B1 a 0 v='time>0.5u ? 1 : 0'
{load}
.tran 1n 1u 0 1n"
        );
        let terminal = |r| {
            let d = Deck::new(&deck.replace("1k", &format!("{r}")));
            last_value(&output(d.run("sim", &["--probe", probe])), 1)
        };
        let fd = (terminal(1001) - terminal(999)) / 2.;
        // At one time constant, dV/dR = -1/(e R). A direct load has
        // zero voltage sensitivity even as its branch current jumps.
        let expected = if probe == "v(a)" {
            0.
        } else {
            -(-1_f64).exp() / 1000.
        };
        close(fd, expected, 1e-9);
        let sens = output(Deck::new(&deck).run("sens", &["--analysis", "tran", "--probe", probe]));
        let row = sens.lines().find(|s| s.starts_with("\"r1\",")).unwrap();
        close(row.split(',').nth(2).unwrap().parse().unwrap(), fd, 1e-9);
        let mm = Deck::new(&deck.replace("1k", "{agauss(1k,10,1)}"));
        let report = output(mm.run("tranmatch", &["--probe", probe]));
        close(last_value(&report, 4), 10. * fd, 1e-8);
    }
}

#[test]
fn issue_1652_transient_adjoints_reject_parameterized_step_times() {
    let deck = "Mismatched prescribed edge
B1 a 0 v='time>{agauss(0.5u,1n,1)} ? 1 : 0'
R1 a out 1k
C1 out 0 500p
.tran 1n 1u 0 1n";
    let named = deck
        .replace("{agauss(0.5u,1n,1)}", "td")
        .replace("B1", ".param td=0.5u\nB1");
    for run in [
        Deck::new(deck).run("tranmatch", &["--probe", "v(out)"]),
        Deck::new(&named.replace("td=0.5u", "td=agauss(0.5u,1n,1)"))
            .run("tranmatch", &["--probe", "v(out)"]),
        Deck::new(&named).run("sens", &["--analysis", "tran", "--probe", "v(out)"]),
        Deck::new(&named).run("sens", &["--probe", "tran(v(out))"]),
        Deck::new(&format!("{named}\n.sens v(out)")).run("sens", &["--probe", "tran()"]),
    ] {
        assert_eq!(run.status.code(), Some(4), "{run:?}");
        assert!(String::from_utf8(run.stderr).unwrap().contains("step time"));
    }

    // Explicit design differences move the edge. For a 1 ns shift
    // at one time constant, delta V = -1 ns / (e RC).
    let design = output(Deck::new(&named).run(
        "sens",
        &["--analysis", "tran", "--design", "td", "--probe", "v(out)"],
    ));
    let doc = json::parse(&design);
    let slope = doc["payload"]["parameters"].array()[0]["derivatives"].at(0);
    close(slope * 1e-9, -0.002 / std::f64::consts::E, 1e-7);

    // A fixed td is independent of a resistor draw. At t - td = RC
    // the signed sensitivity to 10 ohms is -10/(e R).
    let fixed = Deck::new(&named.replace("1k", "{agauss(1k,10,1)}"));
    let mm = output(fixed.run("tranmatch", &["--probe", "v(out)"]));
    close(last_value(&mm, 4), -0.01 / std::f64::consts::E, 1e-8);
}

#[test]
fn issue_1652_series_ammeter_rejects_terminal_impulse() {
    let source = "Series ammeter
B1 a 0 v='time>=1u ? 1 : 0'
VS a b 0
R1 b 0 1k
C1 b 0 500p
.tran 1n 1u 0 1n";
    let mismatch = source.replace("1k", "{agauss(1k,10,1)}");
    for run in [
        Deck::new(source).run("sens", &["--analysis", "tran", "--probe", "i(vs)"]),
        Deck::new(source).run("tranmatch", &["--probe", "i(vs)"]),
        Deck::new(&mismatch).run("tranmatch", &["--probe", "i(vs)"]),
    ] {
        assert_eq!(run.status.code(), Some(4), "{run:?}");
        assert!(String::from_utf8(run.stderr)
            .unwrap()
            .contains("terminal current"));
    }

    // An earlier edge is settled, but a crossing still requires voltage.
    let settled = Deck::new(&mismatch.replace("time>=1u", "time>0.5u"));
    let run = settled.run("tranmatch", &["--probe", "i(b1)", "--threshold", "0.5"]);
    assert_eq!(run.status.code(), Some(3), "{run:?}");
    assert!(String::from_utf8(run.stderr)
        .unwrap()
        .contains("voltage probe"));
}

#[test]
fn issue_1652_inline_mismatch_draws_cannot_hide_behind_a_resistor() {
    for (law, input, diagnostic) in [
        (
            "E1 a 0 VOL='time>{agauss(0.5u,1n,1)} ? 1 : 0'",
            "a",
            "step time",
        ),
        (
            "B1 0 out I='{agauss(1m,10u,1)}'",
            "0",
            "draw-dependent behavioral law",
        ),
        (
            "G1 0 out CUR='{agauss(1m,10u,1)}'",
            "0",
            "draw-dependent behavioral law",
        ),
    ] {
        let deck = Deck::new(&format!(
            "Inline draw
{law}
R1 out {input} {{agauss(1k,10,1)}}
C1 out 0 500p
.tran 1n 1u 0 1n"
        ));
        let run = deck.run("tranmatch", &["--probe", "v(out)"]);
        assert_eq!(run.status.code(), Some(4), "{law}: {run:?}");
        let err = String::from_utf8(run.stderr).unwrap();
        let device = law.split_whitespace().next().unwrap().to_ascii_lowercase();
        assert!(
            err.contains(&format!("mismatch draw {device}.")),
            "{law}: {err}"
        );
        assert!(err.contains(diagnostic), "{law}: {err}");
    }
}

#[test]
fn issue_1652_terminal_step_current_matches_central_differences() {
    let deck = "Parallel load
B1 a 0 v='time>0.5u ? 1 : 0'
R1 a 0 1k
C1 a 0 500p
.option method=be
.tran 1n 1u 0 1n";
    let probe = ["--probe", "i(b1)"];
    let terminal = |r, c| {
        let d = Deck::new(&deck.replace("1k", r).replace("500p", c));
        last_value(&output(d.run("sim", &probe)), 1)
    };
    // At tstop the step is over. I(B1) = -1/R and C draws no current.
    let dr = (terminal("1001", "500p") - terminal("999", "500p")) / 2.;
    let dc = (terminal("1k", "501p") - terminal("1k", "499p")) / 2e-12;
    close(dr, 1e-6, 2e-12);
    close(dc, 0., 1e-12);
    let sens = |d: &str| Deck::new(d).run("sens", &["--analysis", "tran", "--probe", "i(b1)"]);
    let mismatch = |d: &str| {
        Deck::new(
            &d.replace("1k", "{agauss(1k,10,1)}")
                .replace("500p", "{agauss(500p,1p,1)}"),
        )
        .run("tranmatch", &probe)
    };
    let gradients = output(sens(deck));
    let draws = output(mismatch(deck));
    for (name, fd, sigma) in [("r1", dr, 10.), ("c1", dc, 1e-12)] {
        let prefix = format!("\"{name}");
        let row = |table: &str, column| {
            let line = table
                .lines()
                .find(|line| line.starts_with(&prefix))
                .unwrap();
            last_value(line, column)
        };
        close(row(&gradients, 2), fd, 2e-12);
        close(row(&draws, 4) / sigma, fd, 2e-12);
    }

    let at_step = deck.replace("time>0.5u", "time>=1u");
    for run in [sens(&at_step), mismatch(&at_step)] {
        assert_eq!(run.status.code(), Some(4), "{run:?}");
        assert!(String::from_utf8(run.stderr)
            .unwrap()
            .contains("terminal current"));
    }
}

#[test]
fn issue_1652_electrically_controlled_edges_still_reject_smooth_adjoints() {
    let deck = "Moving edge
V1 in 0 PWL(0 0 1u 1)
B1 a 0 v='v(in)>0.5 ? 1 : 0'
R1 a out 1k
C1 out 0 500p
.tran 1n 1u 0 1n";
    for result in [
        Deck::new(deck).run("sens", &["--analysis", "tran", "--probe", "v(out)"]),
        Deck::new(&deck.replace("1k", "{agauss(1k,10,1)}"))
            .run("tranmatch", &["--probe", "v(out)"]),
    ] {
        assert_eq!(result.status.code(), Some(4));
        assert!(String::from_utf8(result.stderr)
            .unwrap()
            .contains("switch jump"));
    }
}

#[test]
fn issue_2312_controlled_source_settles_after_mos_clamp() {
    let deck = Deck::new(
        "Clamped voltage follower
Vin in 0 PWL(0 0 1u 2)
Rin in x 1k
Cin x 0 1p
Vdd vdd 0 0.5
M1 o o x 0 nm w=1m l=1u
Rd vdd o 1k
Eop y 0 o y 1e5
CL y 0 1n
.model nm nmos level=1 vto=0.2 kp=1m
.tran 10n 1u
.meas tran plateau FIND v(y) AT=1u
.meas tran peak MAX i(Eop) FROM=0.5u TO=1u
.meas tran low MIN i(Eop) FROM=0.5u TO=1u
.end",
    );
    for preset in ["cx", "mx"] {
        let (_, log) = deterministic_transient(&deck, &["--preset", preset, "--probe", "i(Eop)"]);
        close(measurement(&log, "plateau"), 0.5 * 1e5 / 100001., 1e-8);
        for name in ["peak", "low"] {
            close(measurement(&log, name), 0., 1e-11);
        }
    }
}

#[test]
fn issue_2314_reverse_recovery_stays_within_supply_range() {
    for (r, temp) in [("1k", 120), ("100", 90)] {
        let deck = Deck::new(&format!(
            "Diode diffusion charge with no junction capacitance
V1 a 0 PULSE(1 -5 1n 1n 1n 20n 50n)
R1 a c {r}
D1 c 0 dm temp={temp}
.model dm d(is=1e-14 rs=5 tt=5n)
.tran 0.1n 100n
.meas tran vmin MIN v(c)
.meas tran imin MIN i(v1)
.end"
        ));
        for (preset, method) in [("mx", "trap"), ("vx", "trap"), ("mx", "gear")] {
            let (_, log) = deterministic_transient(
                &deck,
                &["--preset", preset, "--method", method, "--probe", "v(c)"],
            );
            close(measurement(&log, "vmin"), -5., 1e-4);
            if r == "1k" {
                close(measurement(&log, "imin"), -0.670448e-3, 1e-6);
            }
        }
    }
}

#[test]
fn issue_2314_recovery_on_a_48v_rail_stays_within_the_differential_drive() {
    let deck = Deck::new(
        "Reverse recovery relative to a floating supply
Vref ref 0 48
V1 a ref PULSE(1 -0.5 1n 1n 1n 20n 50n)
R1 a c 1k
D1 c ref dm temp=120
.model dm d(is=1e-14 rs=5 tt=5n)
.tran 0.1n 100n
.meas tran vmin MIN v(c,ref)
.end",
    );
    for method in ["trap", "gear"] {
        let log = replay_transient(&deck, "v(c,ref)", &["--preset", "mx", "--method", method]);
        // After the stored charge drains, only reverse leakage separates
        // the diode voltage from the low rail. Allow 1 mV, half the
        // 16 * reltol * 0.5 V recovery threshold at the mx preset.
        close(measurement(&log, "vmin"), -0.5, 1e-3);
    }
}

fn check_smooth_load_crossing(load: &str) {
    let deck = Deck::new(&format!(
        "Small control ramp through 1 V
Vc c 0 PWL(0 0.9999 1u 1.0001)
Vs s 0 1
{load}
C1 q 0 1n
R2 q 0 1k
.tran 0.1u 1u
.end"
    ));
    replay_transient(&deck, "v(q)", &[]);
    let run = deck.run("sim", &["--probe", "v(q)", "--profile"]);
    let log = String::from_utf8_lossy(&run.stderr).into_owned();
    output(run);
    assert!(
        log.split_whitespace().any(|field| field == "rejected=0"),
        "{log}"
    );
}

#[test]
fn issue_2367_continuous_steep_resistance_keeps_its_integration_step() {
    check_smooth_load_crossing("R1 s q R='1000 + 1e6*(v(c)-1) + (v(c)>1 ? 1e6*(v(c)-1)^2 : 0)'");
}

#[test]
fn issue_2367_constant_smooth_switch_needs_no_band_subdivision() {
    check_smooth_load_crossing("S1 s q c 0 sm\n.model sm sw(vt=1 vh=-1u ron=1k roff=1k)");
}

#[test]
fn issue_2367_pwm_loads_integrate_the_solved_control_pulse() {
    for load in [
        "B1 0 q I='v(t)>0.695 ? 1m : 0'",
        "B1 0 q I='1m*(v(t)>0.695)'",
        "B1 0 q I='1m*u(v(t)-0.695)'",
        "B1 0 q I='1m*stp(v(t)-0.695)'",
        "Vs s 0 1000\nR1 s q R='v(t)>0.695 ? 1meg : 1e15'",
        "Vs s 0 1000\nS1 s q t 0 sm\n.model sm sw(vt=0.695 vh=-1m ron=1meg roff=1e15)",
    ] {
        let deck = Deck::new(&format!(
            "PWM into a charge integrator
Vt tri 0 PULSE(0 1 0 9.999u 1n 1p 10u)
Rt tri t 100
Ct t 0 1p
{load}
Cq q 0 1u
.ic v(q)=0
.tran 1u 100u
.meas tran final FIND v(q) AT=100u
.end"
        ));
        for preset in ["cx", "mx"] {
            let (_, log) = deterministic_transient(&deck, &["--preset", preset, "--probe", "v(q)"]);
            // 10 pulses of 1 mA for 3.05 us into 1 uF. Allow 1 ns per
            // period for finite edges, control delay and resistor loading.
            close(measurement(&log, "final"), 0.0305, 1e-5);
        }
    }
}

#[test]
fn issue_2367_triangle_load_integrates_both_edges() {
    let deck = Deck::new(
        "Ten percent duty cycle into a low-pass filter
Vt tri 0 PULSE(0 1 0 4.999u 4.999u 1n 10u)
Rt tri t 1k
Ct t 0 10p
B1 0 o I='v(t)>0.9 ? 1m : 0'
Ro o 0 1k
Co o 0 0.1u
.tran 0.1u 2m
.meas tran mean AVG v(o) FROM=1m TO=2m
.end",
    );
    for preset in ["cx", "mx"] {
        let (_, log) = deterministic_transient(&deck, &["--preset", preset, "--probe", "v(o)"]);
        // Both slopes spend 499.9 ns above threshold, plus a 1 ns plateau.
        close(measurement(&log, "mean"), 0.10008, 1e-4);
    }
}

#[test]
fn issue_2371_gear_noise_clock_preserves_tank_ringdown() {
    for clock in ["", ".trannoise fmax=4g seed=1 scale=1e-9"] {
        let deck = Deck::new(&format!(
            "100 MHz parallel tank, Q=50
L1 a 0 253.303n
C1 a 0 10p
R1 a 0 7957.75
.ic v(a)=20u
{clock}
.tran 0.1n 300n 0 0.125n uic
.options method=gear
.meas tran pk MAX v(a) FROM=295n TO=300n
.end"
        ));
        let (_, log) = deterministic_transient(&deck, &["--probe", "v(a)"]);
        // The envelope is 20 uV * exp(-t/(2RC)). Allow the ordinary
        // Gear phase and amplitude error over thirty cycles.
        close(measurement(&log, "pk"), 3.08e-6, 0.25e-6);
    }
}

#[test]
fn issue_2371_high_q_gear_tank_reaches_thermal_equilibrium() {
    let deck = Deck::new(
        "100 MHz parallel tank, Q=200
L1 a 0 253.303n
C1 a 0 10p
R1 a 0 31831
.tran 1.3n 40u
.trannoise fmax=4g seed=1
.options method=gear
.meas tran vrms RMS v(a) FROM=2u TO=40u
.end",
    );
    let (_, log) = deterministic_transient(&deck, &["--probe", "v(a)"]);
    // sqrt(kT/C) at 27 C, with 20% allowance for finite sampling.
    close(measurement(&log, "vrms"), 20.36e-6, 4e-6);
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
fn pwl_resistance_in_series_with_an_inductor_obeys_ohms_law() {
    let deck = Deck::new(
        "PWL resistance in series with a winding
I1 0 in 1m
R1 in x R={pwl(time,0,1k,100n,2k,200n,2k)}
L1 x 0 1u
.tran 25n 100n
.end",
    );
    // At a constant 1 mA the winding drops zero volts and V(in) tracks R1.
    let csv = output(deck.run_exact("sim", &["--probe", "v(in)"]));
    let mut rows = csv.lines().skip(1);
    for expected in [1.25, 1.5, 1.75, 2.] {
        let (_, voltage) = rows.next().unwrap().split_once(',').unwrap();
        close(voltage.parse().unwrap(), expected, 1e-12);
    }
}

#[test]
fn single_point_pwl_coil_drive_is_an_input_error() {
    let deck = Deck::new(
        "Invalid one-point coil drive
B1 0 x I={pwl(time,0,0)}
L1 x 0 1u
.tran 25n 200n
.end",
    );
    let run = deck.run_exact("sim", &["--probe", "v(x)"]);
    assert_eq!(run.status.code(), Some(3), "{run:?}");
    assert!(run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("invalid function pwl or argument count"));
}

#[test]
fn scaled_pwl_current_probe_matches_the_inductor_drive() {
    let deck = Deck::new(
        "scaled coil drive
B1 0 x I={pwl(time,0,0,100n,0,200n,1m,1m,1m)} m=3
L1 x 0 1u
.tran 7n 600n
.end",
    );
    let probes = "v(x),i(B1),i(L1)";
    let serial = deck.run_exact("sim", &["--probe", probes]);
    assert_eq!(
        serial,
        deck.run("sim", &["--probe", probes, "--threads", "8"])
    );
    let csv = output(serial);
    for row in csv.lines().skip(1) {
        let values: Vec<f64> = row.split(',').map(|v| v.parse().unwrap()).collect();
        let t = values[0];
        let current = 3e-3 * ((t - 100e-9) / 100e-9).clamp(0., 1.);
        let voltage = if (100e-9..200e-9).contains(&t) {
            0.03
        } else {
            0.
        };
        close(values[1], voltage, 1e-9);
        close(values[2], current, 1e-12);
        close(values[3], current, 1e-12);
    }
}

#[test]
fn behavioral_current_corners_preserve_inductor_voltage() {
    let ramp = "B1 0 x I={pwl(time,0,0,100n,0,200n,1m,1m,1m)}";
    for (source, series) in [
        (ramp, false),
        (ramp, true),
        (
            "Vc c 0 PWL(0 -1 1u 9)\nB1 0 x I={1m*max(0,min(1,v(c)))}",
            false,
        ),
        (
            "Vc c 0 PWL(0 -1 1u 9)\nG1 0 x VALUE={1m*max(0,min(1,v(c)))}",
            false,
        ),
    ] {
        let load = if series {
            "L1 x y 1u\nR1 y 0 1"
        } else {
            "L1 x 0 1u"
        };
        let deck = Deck::new(&format!(
            "coil\n{source}\n{load}\n.tran 7n 600n\n.meas tran pk max v(x)\n.meas tran v150 find v(x) at=150n\n.end"
        ));
        let run = deck.run_exact("sim", &["--probe", "v(x)"]);
        assert_eq!(run, deck.run("sim", &["--probe", "v(x)", "--threads", "8"]));
        let log = String::from_utf8_lossy(&run.stderr);
        // L di/dt = 10 mV. A series ohm adds a linear ramp to 1 mV.
        let drop = if series { 1e-3 } else { 0. };
        close(measurement(&log, "pk"), 0.01 + drop, 1e-9);
        close(measurement(&log, "v150"), 0.01 + drop / 2., 1e-9);
        for row in output(run).lines().skip(1) {
            let (time, value) = row.split_once(',').unwrap();
            let t: f64 = time.parse().unwrap();
            let expected = if t < 100e-9 {
                0.
            } else if t < 200e-9 {
                0.01 + drop * (t - 100e-9) / 100e-9
            } else {
                drop
            };
            close(value.parse().unwrap(), expected, 1e-9);
        }
        let soa = deck.run("sim", &["--soa", "--probe", "v(x)", "--limit", "12m"]);
        assert!(soa.status.success(), "{soa:?}");
    }
    // Unlike independent sources, expression PWL extrapolates the last
    // segment. Keep the behavioral law and land on its slope change.
    let deck = Deck::new(
        "extrapolated ramp\nB1 0 x I={pwl(time,0,0,100n,0,200n,1m)}\nL1 x 0 1u\n.tran 7n 600n\n.end",
    );
    let csv = output(deck.run_exact("sim", &["--probe", "v(x)"]));
    close(last_value(&csv, 1), 0.01, 1e-9);
}

fn startup_supply(gain: &str, cap: &str, load: &str) -> Deck {
    loaded_supply(gain, cap, "400k", load)
}

fn loaded_supply(gain: &str, cap: &str, bleed: &str, load: &str) -> Deck {
    Deck::new(&format!(
        "switched current charging a loaded supply
Vck ck 0 PULSE(0 1 0 10n 10n 490n 1u)
G1 0 out ck 0 {gain}
C1 out 0 {cap}
R1 out 0 {bleed}
{load}
.tran 1u 6m 0 10n
.end"
    ))
}

fn startup_csv(deck: &Deck, extra: &[&str]) -> String {
    let run = |threads| {
        let args = ["--probe", "v(out)", "--threads", threads];
        output(deck.run("sim", &[args.as_slice(), extra].concat()))
    };
    let csv = run("1");
    assert_eq!(csv, run("4"));
    csv
}

fn startup_envelope(deck: &Deck) -> String {
    let csv = startup_csv(deck, &["--fixed-clock", "1u"]);
    // At least 90% of the 6000 cycles must still be skipped.
    assert!(csv.lines().skip(1).count() <= 600);
    csv
}

#[test]
fn fixed_clock_resolves_voltage_dependent_startup_load() {
    for (load, expected) in [
        ("pwl(v(out), 0,0, 0.9,0, 1.0,12u, 1.1,0, 5,0)", 0.96302),
        ("pwl(v(out), 0,0, 0.9,0, 1.0,5u, 1.1,0, 5,0)", 3.06787),
        // Both peaks are below the midpoint of the original 0.892 to 1.104 V skip.
        ("pwl(v(out), 0,0, 0.92,0, 0.94,12u, 0.96,0, 5,0)", 0.932535),
        ("12u*exp(-(((v(out)-0.94)/0.01)^2))", 0.933062),
    ] {
        let deck = startup_supply("20u", "10n", &format!("Bic out 0 I='{load}'"));
        let csv = startup_envelope(&deck);
        // Compare with full transients. The 12 uA loads settle on their
        // rising flank. The 5 uA load lowers the voltage at 6 ms by about 40 mV.
        if expected > 1.1 {
            // Require 0.1% (the default envelope rtol), then check refinement.
            close(last_value(&csv, 3), expected, 1e-3 * expected);
            let refined = startup_csv(&deck, &["--fixed-clock", "1u", "--max-skip-cycles", "32"]);
            close(last_value(&refined, 3), expected, 1e-3);
        } else {
            close(last_value(&csv, 3), expected, 1e-6);
        }
        assert!(csv
            .lines()
            .skip(1)
            .any(|line| (0.9..1.1).contains(&last_value(line, 3))));
    }
}

#[test]
fn fixed_clock_checks_resistance_and_charge_laws() {
    // Final voltages from full TR-BDF2 transients. The resistor traps
    // startup on its rising conductance flank. The capacitor absorbs 2 nC
    // in a narrow voltage interval and delays the rest of the ramp.
    for (load, expected, tolerance) in [
        (
            "Rload out 0 R='1/(1n+12u*exp(-(((v(out)-0.94)/0.01)^2)))'",
            0.93359205,
            1e-6,
        ),
        (
            "Cload out 0 Q='pwl(v(out), 0,0, 0.92,0, 0.96,2n, 5,2n)'",
            3.047009,
            3e-3,
        ),
        (
            "Cload out 0 Q='1n*(1+tanh((v(out)-0.94)/0.005))'",
            3.047009,
            3e-3,
        ),
    ] {
        let deck = startup_supply("20u", "10n", load);
        let csv = startup_envelope(&deck);
        close(last_value(&csv, 3), expected, tolerance);
        assert!(csv
            .lines()
            .skip(1)
            .any(|line| (0.92..0.96).contains(&last_value(line, 3))));
    }
}

#[test]
fn fixed_clock_requires_positive_resistance_between_samples() {
    let deck = Deck::new(
        "invalid resistance inside a ramp
Vin in 0 PWL(0 0 20u 1)
Rbad in 0 R='1k*((v(in)-0.493)^2-1u)'
.tran 10n 20u
.end",
    );
    let run = deck.run("sim", &["--fixed-clock", "1u", "--probe", "v(in)"]);
    assert_eq!(run.status.code(), Some(4));
    assert!(String::from_utf8_lossy(&run.stderr).contains("positive behavioral resistance"));
}

#[test]
fn fixed_clock_resolves_a_nanoamp_load_with_flat_branches() {
    // Scale the supply by 1/1000. Both endpoint currents and both
    // derivatives can be zero while a 5 nA load delays startup by 111 mV.
    let deck = loaded_supply(
        "20n",
        "10p",
        "400meg",
        "Bic out 0 I='v(out)>0.93 ? (v(out)<1.1 ? 5n : 0) : 0'",
    );
    close(last_value(&startup_envelope(&deck), 3), 2.99762819, 3e-3);
}

#[test]
fn fixed_clock_checks_load_while_switch_is_on() {
    let deck = startup_supply(
        "20u",
        "10n",
        "S1 out sw ck 0 swmod
.model swmod sw(vt=0.5 ron=1 roff=1g)
R2 sw 0 100meg
Bic sw 0 I='pwl(v(sw), 0,0, 0.9,0, 1.0,24u, 1.1,0, 5,0)'",
    );
    let csv = startup_envelope(&deck);
    let full = startup_csv(&deck, &["--method", "trbdf2"]);
    close(last_value(&full, 1), 0.963178, 1e-6);
    close(last_value(&csv, 3), last_value(&full, 1), 1e-6);
}

#[test]
fn fixed_clock_checks_inactive_branch_and_keeps_smooth_skips() {
    // The true arm is inactive at every clock boundary. The references
    // are the final voltages of the 6000-cycle transient without skips.
    let gated = startup_supply(
        "20u",
        "10n",
        "Bic out 0 I='v(ck)>0.5 ? pwl(v(out), 0,0, 0.9,0, 1.0,24u, 1.1,0, 5,0) : 0'",
    );
    close(last_value(&startup_envelope(&gated), 3), 0.963209, 1e-6);
    let smooth = startup_supply("1m", "1u", "Bic out 0 I='1m*v(out) - 0.1m*v(out)**3'");
    close(last_value(&startup_envelope(&smooth), 3), 0.510159, 5e-4);
}

#[test]
fn fixed_clock_checks_unbounded_intervals_and_reports_lost_skips() {
    // Remainder has no interval enclosure for a moving input.
    let deck = Deck::new(
        "unresolved load
Vck ck 0 PULSE(0 1 0 10n 10n 490n 1u)
G1 0 out ck 0 20u
C1 out 0 10n
R1 out 0 400k
Bic out 0 I='1u*(v(out)%1)'
.tran 10n 40u
.end",
    );
    let full = startup_csv(&deck, &["--fixed-clock", "1u", "--max-skip-cycles", "1"]);
    for workers in ["1", "4"] {
        let run = deck.run(
            "sim",
            &[
                "--fixed-clock",
                "1u",
                "--probe",
                "v(out)",
                "--threads",
                workers,
            ],
        );
        assert!(String::from_utf8_lossy(&run.stderr).contains("resolved every cycle"));
        assert_eq!(output(run), full);
    }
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
fn issue_1586_branch_chord_uses_current_tolerance() {
    let deck = Deck::new(
        "Diode current below VNTOL
V1 a 0 PWL(0 0 10u 0.45 20u 0)
D1 a 0 dm
.model dm D(is=1e-14 n=1)
.tran 1u 20u
.meas tran i9 FIND i(V1) AT=9u
.end",
    );
    // Shockley current at 405 mV and 27 C.
    for method in ["trbdf2", "be"] {
        let (_, log) = deterministic_transient(&deck, &["--method", method]);
        close(measurement(&log, "i9"), -63.14e-9, 0.2e-9);
    }
    let recovery = Deck::new(
        "Reverse recovery with diffusion charge only
Vin in 0 SIN(0 3.3 2.529e8 2.768e-9)
R1 in a 7593
D0 0 a dm
.model dm D(is=1.373e-12 n=1.056 rs=1 tt=5.184e-9)
.tran 5.53541414412e-10 2.76770707206e-7 uic
.meas tran vmax max v(a)
.end",
    );
    let (_, log) = deterministic_transient(&recovery, &["--method", "trbdf2"]);
    close(measurement(&log, "vmax"), 3.3, 0.001);
}

#[test]
fn shared_rail_keeps_current_control_for_a_parallel_diode() {
    // The off MOS has a free storage terminal. Its charge says nothing
    // about the Shockley current in the parallel path at 405 mV.
    let deck = Deck::new(
        "Shared rail
V1 a 0 PWL(0 0 10u 0.45 20u 0)
D1 a 0 dm
.model dm D(is=1e-14 n=1)
M1 a 0 x 0 nch W=1u L=1u
.model nch nmos level=1 vto=1 kp=100u
C1 x 0 1p
R1 x 0 1k
.tran 1u 20u
.meas tran i9 FIND i(V1) AT=9u
.end",
    );
    for method in ["trbdf2", "be"] {
        let (_, log) = deterministic_transient(&deck, &["--method", method]);
        close(measurement(&log, "i9"), -63.14e-9, 0.2e-9);
    }
}

#[test]
fn issue_1596_charge_storage_keeps_nonlinear_supply_current_control() {
    let check = |extra: &str, args: &[&str]| {
        let deck = Deck::new(&format!(
            "Nonlinear supply current on a prescribed ramp
V1 a 0 PWL(0 0 10u 0.75 20u 0)
D1 a 0 dm
.model dm D(is=1e-14 n=1)
{extra}
.tran 1u 20u
.meas tran q INTEG i(V1) FROM=0 TO=20u
.meas tran i95 FIND i(V1) AT=9.5u
.end"
        ));
        for method in ["be", "trbdf2"] {
            let (_, log) =
                deterministic_transient(&deck, &[&["--method", method][..], args].concat());
            // The capacitor adds 75 nA on the way up and zero net charge.
            close(measurement(&log, "q"), -2.7029e-8, 5e-11);
            close(measurement(&log, "i95"), -9.194e-3, 2e-5);
        }
    };
    check("C9 a 0 1p", &[]);
    let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if lib.is_file() {
        check(
            "M9 dd dd 0 0 n W=1u L=0.1u
V9 dd 0 1
.model n nmos level=54 version=4.8.3 toxe=1.8e-9 vth0=0.4",
            &["--osdi", lib.to_str().unwrap()],
        );
    }
}

#[test]
fn issue_1697_delay_arrival_shares_a_rounded_corner_or_stop() {
    for (corner, stop) in [
        ("Vp p 0 PWL(0 0 20u 0 21u 1)\nRp p 0 1k", "21.2u"),
        ("", "20u"),
    ] {
        let deck = Deck::new(&format!(
            "Delay and differentiated sine
V1 a 0 SIN(10 1 100k)
{corner}
R3 q 0 1k
R4 s 0 1k
.tran 2n {stop}
.meas tran v20 find v(s) at=20u
.meas tran vmax max v(s)
.end"
        ));
        deck.write(
            "dly.vams",
            "module dly(inout electrical a, inout electrical q, inout electrical s);
  analog begin
    I(q) <+ -1m*absdelay(V(a), 0.5u);
    I(s) <+ -ddt(1n*V(a));
  end
endmodule",
        );
        for method in ["trap", "trbdf2"] {
            let (_, log) = deterministic_transient(
                &deck,
                &[
                    "--typed-vams",
                    "dly.vams",
                    "--top",
                    "dly",
                    "--method",
                    method,
                ],
            );
            // At 20 us cos(2*pi*f*t) = 1. The peak is R*C*2*pi*f.
            for name in ["v20", "vmax"] {
                close(measurement(&log, name), std::f64::consts::TAU * 0.1, 0.001);
            }
        }
    }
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

fn replay_transient(deck: &Deck, probes: &str, options: &[&str]) -> String {
    let run = |threads| {
        let args = [
            "--threads",
            threads,
            "--probe",
            probes,
            "--wave-grid",
            "accepted",
            "--wave-out",
            "run.zwf",
        ];
        let result = deck.run("sim", &[&args[..], options].concat());
        let log = String::from_utf8(result.stderr).unwrap();
        assert!(result.status.success(), "{threads}T {options:?}: {log}");
        (log, std::fs::read(deck.0.join("run.zwf")).unwrap())
    };
    let (log, wave) = run("1");
    let (parallel, other) = run("4");
    assert_eq!(log, parallel);
    assert!(
        wave == other,
        "accepted samples differ at 1T and 4T: {options:?}"
    );
    log
}

#[test]
fn issue_2047_transformer_preserves_dc_bias_at_pulse_corners() {
    let source = "AC-coupled transformer with a biased secondary
V1 a 0 PULSE(0 1 1u 0.1u 0.1u 5u 10u)
C1 a w 1u
Rs w b 5
L1 b 0 10u
Vdd q 0 1
R2 q e 0.3
L2 e 0 10u
K1 L1 L2 0.5
.tran 0.1u 20u
.meas tran bias FIND i(L2) AT=1u
.meas tran vb FIND v(b) AT=20u
.meas tran i2 FIND i(L2) AT=20u
.end";
    let deck = Deck::new(source);
    let rser = Deck::new(&source.replace("R2 q e 0.3\nL2 e 0 10u", "L2 q 0 10u rser=0.3"));
    // RK4 at 1 ns and 0.5 ns on the capacitor voltage and both winding
    // currents. Allow for first-order truncation with backward Euler.
    for (circuit, method) in [
        (&deck, "trap"),
        (&deck, "gear"),
        (&deck, "be"),
        (&deck, "trbdf2"),
        (&rser, "trap"),
    ] {
        let log = replay_transient(circuit, "v(b),i(L1),i(L2)", &["--method", method]);
        close(measurement(&log, "bias"), 1. / 0.3, 1e-12);
        let tol = if method == "be" { 2e-3 } else { 3e-4 };
        close(measurement(&log, "vb"), 0.0198222385, tol);
        close(measurement(&log, "i2"), 3.3854539284, tol);
    }
}

#[test]
fn issue_2048_mos1_bulk_charge_with_a_capacitive_load() {
    for pins in ["in g out", "out g in"] {
        let deck = Deck::new(&format!(
            "Forward-biased PMOS pass device
Vdd vdd 0 1.2
Vin in 0 PWL(0 0 4u 1.9 8u 0)
Vg g 0 0
M1 {pins} vdd pm w=10u l=1u
C1 out 0 10p
R1 out 0 10k
.model pm PMOS(level=1 vto=-0.5 kp=80u is=1e-14)
.tran 50n 10u
.meas tran q INTEG i(Vdd) FROM=0 TO=10u
.end"
        ));
        // The driven junction alone contributes 2 Is Vt exp(0.7/Vt) / slope.
        // Allow 0.25% for the other junction and quadrature on the two ramps.
        for options in [&[][..], &["--reltol", "1e-6"], &["--method", "gear"]] {
            let log = replay_transient(&deck, "i(Vdd),v(out)", options);
            close(measurement(&log, "q") / 6.17523163e-10, 1., 0.0025);
        }
    }
}

#[test]
fn issue_2048_ideal_bulk_short_preserves_the_loaded_drain_voltage() {
    // Both pins move, but Vbs stays zero. Inserting a current meter or
    // jumper must leave the channel on the drain capacitor's error control.
    for method in ["trap", "gear"] {
        let drain = |bulk: &str, tie: &str| {
            let deck = Deck::new(&format!(
                "MOS1 with a moving source and shorted bulk
Vdd vdd 0 2
Vg g 0 PULSE(0 1.5 1n 1n 1n 100n 200n)
R1 vdd d 50k
C1 d 0 100f
Vs s 0 PWL(0 0.1 6n 0.2)
{tie}
M1 d g s {bulk} nm w=2u l=1u
.model nm NMOS(level=1 vto=0.5 kp=20u lambda=0.05)
.tran 50p 6n
.meas tran vd FIND v(d) AT=6n
.end"
            ));
            let log = replay_transient(&deck, "v(d)", &["--method", method]);
            measurement(&log, "vd")
        };
        let tied = drain("s", "");
        for tie in ["Vb b s 0", "Rb b s 0"] {
            close(drain("b", tie), tied, 1e-9);
        }
    }
}

#[test]
fn issue_2049_behavioral_step_into_a_memoryless_diode() {
    for (drive, rs, voltage) in [
        ("B1 0 o I='v(in)>0.9 ? 1m : 0'", 0, 0.62944091),
        ("B1 0 o I='v(in)>0.9 ? 1m : 0'", 100, 0.66103282),
        ("B1 p 0 V='v(in)>0.9 ? 1 : 0'\nRs p o 1k", 0, 0.49881294),
    ] {
        let deck = Deck::new(&format!(
            "Comparator driving a diode
Vin in 0 PULSE(0 1.8 1n 1n 1n 4n 10n)
{drive}
D1 o 0 dm
R1 o 0 1k
.model dm D(is=1e-14 rs={rs})
.tran 0.1n 20n
.meas tran v FIND v(o) AT=4n
.meas tran up WHEN v(o)=0.3 RISE=1
.meas tran down WHEN v(o)=0.3 FALL=1
.end"
        ));
        for options in [
            &[][..],
            &["--preset", "ax"],
            &["--preset", "mx"],
            &["--reltol", "1e-6"],
        ] {
            let log = replay_transient(&deck, "v(in),v(o)", options);
            // Solve I = Is expm1((v - I Rs) / Vt) with I = Idrive - v / 1k.
            close(measurement(&log, "v"), voltage, 1e-6);
            close(measurement(&log, "up"), 1.5e-9, 1e-15);
            close(measurement(&log, "down"), 6.5e-9, 1e-15);
        }
    }
}

#[test]
fn issue_1584_auxiliary_charge_controls_lte_on_an_imposed_sine() {
    let deck = Deck::new(
        "voltage dependent capacitor
V1 s 0 SIN(0.5 1 1meg)
E1 a 0 s 0 1
C1 a 0 C='1n*(1+0.3*v(a))'
.tran 10n 2u
.meas tran iend FIND i(e1) AT=1.9u
.end",
    );
    for method in ["be", "trbdf2"] {
        let (_, log) = deterministic_transient(&deck, &["--method", method]);
        // i(E1) = -C(v) dv/dt at phase -pi/5.
        close(measurement(&log, "iend"), -4.949e-3, 5e-5);
    }
    for load in [
        "C1 vdd 0 C='1n*(1+0.1*v(vdd))'",
        "B1 0 b I={ddt(1n*v(vdd))}\nRb b 0 100",
    ] {
        deck.write(
            "test.sp",
            &format!(
                "mismatch with a differentiated supply
.param r1=agauss(1k,30,3)
V1 vdd 0 SIN(1.8 0.05 1meg)
{load}
R1 vdd d {{r1}}
R2 d 0 1k
.tran 5n 1.2u
.end"
            ),
        );
        let csv = output(deck.run("tranmatch", &["--probe", "v(d)"]));
        close(last_value(&csv, 3), 4.6189e-3, 1e-7);
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1584_native_voltage_output_drives_linear_capacitance() {
    let deck = Deck::new(
        "ideal buffer
.model mm buf1
Vi i 0 SIN(0 1 1meg)
N1 i a mm
C1 a 0 10p
.tran 10n 3u
.meas tran peak FIND v(a) AT=0.25u
.end",
    );
    deck.write(
        "buf.va",
        r#"`include "disciplines.vams"
module buf1(i,o); inout i,o; electrical i,o;
analog V(o) <+ V(i);
endmodule"#,
    );
    super::compile_osdi_fixture(&deck, &deck.0.join("buf.va"));
    for method in ["be", "trbdf2"] {
        let (_, log) =
            deterministic_transient(&deck, &["--osdi", "model.osdi", "--method", method]);
        close(measurement(&log, "peak"), 1., 1e-4);
    }
}

#[test]
fn issue_1576_current_ramp_sets_the_initial_winding_voltage_with_diode_charge() {
    for coil in ["R1 a l 0.1\nL1 l 0 10m", "L1 a 0 10m Rser=0.1"] {
        for charge in ["cjo=10p", "tt=1n"] {
            let deck = Deck::new(&format!(
                "independent coil and charged diode
I1 0 a PULSE(0 100m 0 1u 1u 10u 100u)
{coil}
Vb y 0 1
Rb y z 1k
D1 z 0 dm
.model dm d({charge})
.tran 1u 2u
.meas tran peak MAX v(a)
.end"
            ));
            for method in ["trap", "gear"] {
                let (_, log) = deterministic_transient(&deck, &["--method", method]);
                // At the ramp end L di/dt + Ri = 1000 V + 10 mV.
                close(measurement(&log, "peak"), 1000.01, 1e-4);
            }
        }
    }
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1575_transient_white_noise_reaches_terminals_through_an_internal_node() {
    let deck = Deck::new("");
    deck.write(
        "noise.va",
        r#"`include "disciplines.vams"
module internal_noise(a,c); inout a,c; electrical a,c,x;
analog begin
    I(x) <+ V(x) + white_noise(1e-20,"w");
    I(a,c) <+ V(x) + V(a,c)/1k;
end endmodule
module direct_noise(a,c); inout a,c; electrical a,c;
analog I(a,c) <+ V(a,c)/1k + white_noise(1e-20,"w");
endmodule"#,
    );
    super::compile_osdi_fixture(&deck, &deck.0.join("noise.va"));
    let stats = |model| {
        deck.write(
            "test.sp",
            &format!(
                "noisy resistor
V1 in 0 1
R1 in a 1meg
N1 a 0 mm
C1 a 0 1p
.model mm {model}
.tran 1n 2u
.trannoise fmax=250meg seed=1
.meas tran avg AVG v(a)
.meas tran pp PP v(a)
.end"
            ),
        );
        let run = deck.run("sim", &["--osdi", "model.osdi", "--threads", "1"]);
        assert!(run.status.success(), "{run:?}");
        let log = String::from_utf8(run.stderr).unwrap();
        [measurement(&log, "avg"), measurement(&log, "pp")]
    };
    let [avg, pp] = stats("internal_noise");
    let [_, reference] = stats("direct_noise");
    close(avg, 1. / 1001., 2e-4);
    assert!(reference > 0.005);
    close(pp, reference, 2e-4);
}

#[test]
#[ignore = "Tier 2: requires the PSP103 OSDI model"]
fn issue_1574_off_switch_preserves_the_leakage_balance_on_a_hold_capacitor() {
    let library = crate::osdi_dir::osdi_dir().join("osdi/psp103.osdi");
    let deck = Deck::new("");
    let run = |analysis| {
        deck.write(
            "test.sp",
            &format!(
                "off sample switch
N1 out 0 in 0 pp w=10u l=.13u
.model pp psp103va type=1
Cs out 0 1p
Vin in 0 0.5
{analysis}
.end"
            ),
        );
        output(deck.run(
            "dc",
            &["--osdi", library.to_str().unwrap(), "--probe", "v(out)"],
        ))
    };
    // Sweep warm starts formerly exhausted the portfolio at 0.20 V.
    let sweep = run(".dc Vin 0.05 1.2 0.05");
    assert_eq!(sweep.lines().count(), 25);
    for (index, expected) in [(10, 0.20220), (12, 0.20223)] {
        close(
            last_value(sweep.lines().nth(index).unwrap(), 1),
            expected,
            5e-5,
        );
    }
    // ngspice-47 with the same model at both junction gmin values.
    close(last_value(&run(".op"), 0), 0.20220, 5e-5);
    close(
        last_value(&run(".option gmin=1e-15\n.op"), 0),
        0.36539,
        5e-5,
    );
}

#[test]
#[ignore = "Tier 2: requires live openvaf-r"]
fn issue_1583_native_voltage_steps_transfer_charge_and_release_a_relay() {
    let deck = Deck::new("");
    deck.write(
        "switch.va",
        r#"`include "disciplines.vams"
module cmpv(i,o); inout i,o; electrical i,o;
analog V(o) <+ (V(i)>0.6 ? 1.8 : 0); endmodule
module relay(c,a,b); inout c,a,b; electrical c,a,b;
analog begin if (V(c)>0.5) V(a,b)<+0; else I(a,b)<+0; end endmodule"#,
    );
    super::compile_osdi_fixture(&deck, &deck.0.join("switch.va"));
    let run = |body: &str, step, options: &[&str]| {
        deck.write(
            "test.sp",
            &format!(
                "ideal switch
{body}
.tran {step} 2u
.meas tran x INTEG v(o) FROM=0 TO=1u
.end"
            ),
        );
        let args = [&["--osdi", "model.osdi"][..], options].concat();
        deterministic_transient(&deck, &args).1
    };
    let cmp = "V1 i 0 SIN(0.5 0.5 1meg)\n.model mm cmpv";
    let cap = format!("{cmp}\nN1 i o mm\nC1 o 0 1p");
    let high = 0.5 - 0.2_f64.asin() / std::f64::consts::PI;
    let integral = |log: &str| measurement(log, "x");
    close(integral(&run(&cap, "5n", &[])), 1.8e-6 * high, 5e-14);
    // Both plates transfer C * ΔV. The fixed reference carries the same
    // impulse as its series meter, even though neither terminal moves.
    let fixed = "C1 o c 1p\nVsense c r 0\nVr r 0 0.9";
    for (load, branch) in [
        ("Vsense o c 0\nC1 c 0 1p", "Vsense"),
        ("C1 o c 1p\nVsense c 0 0", "Vsense"),
        ("C1 o vdd 1p\nVdd vdd 0 1.8", "Vdd"),
        (fixed, "Vsense"),
        (fixed, "Vr"),
        // Two series 2 pF capacitors, with a DC path at their midpoint.
        ("C1 o c 2p\nVsense c r 0\nC2 r 0 2p\nRdc r 0 1e13", "Vsense"),
    ] {
        let meter = format!(
            "{cmp}
N1 i o mm
{load}
.meas tran up INTEG i({branch}) FROM=0 TO=0.25u
.meas tran down INTEG i({branch}) FROM=0.25u TO=0.75u"
        );
        let log = run(&meter, "5n", &[]);
        close(measurement(&log, "up"), 1.8e-12, 1e-19);
        close(measurement(&log, "down"), -1.8e-12, 1e-19);
    }
    let relay = "V1 i 0 1
R1 i o 1k
C1 o 0 10p
Vc c 0 PULSE(0 1 0.13u 1n 1n 0.4u 1u)
N1 c o 0 mm
.model mm relay";
    close(integral(&run(relay, "1n", &[])), 5.89e-7, 1e-10);
    let mos = format!(
        "{cmp}
N1 i g mm
M1 o g 0 0 nm w=10u l=1u
Vd vd 0 1.8
Rd vd o 10k
.model nm nmos level=1 vto=0.4 kp=200u tox=10n"
    );
    close(
        integral(&run(&mos, "5n", &["--preset", "ax"])),
        1.8e-6 * (1. - high),
        5e-8,
    );
}

#[test]
fn issue_1611_floating_charge_pair_survives_switch_edges() {
    for (network, off, expected) in [
        (
            "R1 s a 1k\nR2 a b 2k\nR3 b 0 1k\nR4 b c 3k\nR5 c 0 1k
.model sm sw(ron=10 roff=10meg vt=0.5)
C1 a b Q='1p*v(a,b)'
C2 b c 2p",
            1.05257,
            1.0524,
        ),
        (
            "R1 s a 200\nR2 a b 3k\nR3 b 0 680\nR4 c 0 510\nR5 c b 4700
.model sm sw(ron=20 roff=10meg vt=0.5)
C2 a c 1p
C1 a b Q='1p*(v(a,b)+0.05*v(a,b)^2)'",
            0.79109,
            0.79109,
        ),
    ] {
        let deck = Deck::new(&format!(
            "floating charge chain
V1 s 0 5
S1 b 0 g 0 sm
Vg g 0 PULSE(0 1 10n 1n 1n 20n 50n)
{network}
.tran 1n 100n
.meas tran off find v(b) at=0
.meas tran v99 find v(b) at=99.9n"
        ));
        for method in ["trap", "gear", "be", "trbdf2"] {
            let log = replay_transient(&deck, "v(b)", &["--method", method]);
            // The first network is still settling back to its off bias at 99.9 ns.
            close(measurement(&log, "off"), off, 5e-6);
            close(measurement(&log, "v99"), expected, 1e-4);
        }
    }
}

#[test]
fn issue_1599_uic_releases_only_the_controlled_output_plate() {
    for source in ["E1 a 0 v 0 2", "H1 a 0 V1 -2k", "B1 a 0 V=2*v(v)"] {
        let deck = Deck::new(&format!(
            "buffer driving a decap and an RC load
V1 v 0 1
R9 v 0 1k
{source}
C1 a 0 1p
R1 a b 1k
C2 b 0 1p
.tran 10p 10n uic
.meas tran driven find v(a) at=0
.meas tran free find v(b) at=0
.meas tran load find v(b) at=5n"
        ));
        let log = replay_transient(&deck, "v(a),v(b)", &[]);
        close(measurement(&log, "driven"), 2., 1e-12);
        close(measurement(&log, "free"), 0., 1e-12);
        close(measurement(&log, "load"), 2. * (1. - (-5_f64).exp()), 2e-5);
    }
}

#[test]
fn issue_1599_uic_ddt_preserves_winding_current_through_a_meter() {
    for winding in [
        "L1 a b 1u",
        "B1 a b V=1u*ddt(i(Vs))",
        "B1 a b V=1u*ddt(i(B1))",
        // The shunt changes i(B1), but Vs still measures C*dv(c)/dt.
        "B1 a b V=1u*ddt(i(Vs))\nRsh b 0 1k",
        "B1 a b V=ddt(1u*i(Vs))\nRsh b 0 1k",
    ] {
        let deck = Deck::new(&format!(
            "LC step
V1 a 0 1
{winding}
Vs b c 0
C1 c 0 1n
.tran 1n 400n uic
.meas tran initial find v(c) at=0
.meas tran rise find v(c) at=50n
.meas tran peak find v(c) at=99n"
        ));
        let log = replay_transient(&deck, "v(c)", &[]);
        close(measurement(&log, "initial"), 0., 1e-12);
        for (name, t) in [("rise", 50e-9), ("peak", 99e-9)] {
            close(
                measurement(&log, name),
                1. - (t / 1e-15_f64.sqrt()).cos(),
                2e-4,
            );
        }
    }
}

#[test]
fn issue_1599_uic_ddt_preserves_the_lag_output() {
    let deck = Deck::new(
        "First-order lag
V1 in 0 1
B1 a 0 V=v(in)-10n*ddt(v(a))
C1 a 0 1p
.tran 0.1n 100n uic
.meas tran initial find v(a) at=0
.meas tran tau find v(a) at=10n",
    );
    let log = replay_transient(&deck, "v(a)", &[]);
    close(measurement(&log, "initial"), 0., 1e-12);
    close(measurement(&log, "tau"), 1. - (-1_f64).exp(), 1e-5);
}

#[test]
fn issue_1599_uic_ddt_releases_a_feedforward_output() {
    for (input, expected) in [
        ("V1 in 0 PWL(0 0 100n 10)", 1.),
        ("V1 src 0 1\nR1 src in 10k\nC0 in 0 1p", (-1_f64).exp()),
    ] {
        let deck = Deck::new(&format!(
            "Differentiator driving a capacitor
{input}
B1 a 0 V=10n*ddt(v(in))
C1 a 0 1p
.tran 0.1n 50n uic
.meas tran initial find v(a) at=0
.meas tran tau find v(a) at=10n"
        ));
        let log = replay_transient(&deck, "v(a)", &[]);
        close(measurement(&log, "initial"), 1., 1e-12);
        close(measurement(&log, "tau"), expected, 1e-5);
    }
}

#[test]
fn issue_1599_uic_ddt_shared_rail_feedforward() {
    let deck = Deck::new(
        "Shared rail feedforward
V1 src 0 1
Vs src m 0
R1 m in 10k
C0 in 0 1p
B1 a src V=50u*ddt(i(Vs))
C1 a 0 1p
.tran 20p 20n uic
.meas tran initial find v(a) at=0
.meas tran tau find v(a) at=10n",
    );
    let log = replay_transient(&deck, "v(a)", &[]);
    // Vs supplies only the input RC. V1 absorbs the C1 load current.
    close(measurement(&log, "initial"), 0.5, 1e-12);
    close(
        measurement(&log, "tau"),
        1. - 0.5 / std::f64::consts::E,
        5e-7,
    );
}

#[test]
fn issue_1599_uic_ddt_grounded_meter_carries_feedback() {
    let deck = Deck::new(
        "Grounded meter feedback
I1 0 a 1m
C1 a 0 1n
B1 a b V=1u*ddt(i(Vs))
Vs b 0 0
.tran 1n 100n uic
.meas tran initial find v(a) at=0
.meas tran meter find i(Vs) at=50n",
    );
    let log = replay_transient(&deck, "v(a),i(Vs)", &[]);
    close(measurement(&log, "initial"), 0., 1e-12);
    let phase = 50e-9 / 1e-15_f64.sqrt();
    close(measurement(&log, "meter"), 1e-3 * (1. - phase.cos()), 2e-7);
}

#[test]
fn issue_1599_uic_ddt_quadratic_argument() {
    let deck = Deck::new(
        "Quadratic argument
V1 src 0 1
R1 src in 10k
C0 in 0 1p
B1 a 0 V=10n*ddt(v(in)*v(in))
C1 a 0 1p
.tran 20p 20n uic
.meas tran load find i(b1) at=0
.meas tran tau find v(a) at=10n",
    );
    let log = replay_transient(&deck, "v(a),i(b1)", &[]);
    // At zero bias the entire slope comes from 2*T*(Vin')^2.
    close(measurement(&log, "load"), -2e-4, 1e-12);
    let e = (-1_f64).exp();
    close(measurement(&log, "tau"), 2. * (1. - e) * e, 5e-7);
}

#[test]
fn issue_1599_uic_ddt_exponential_drive() {
    // Match the initial EXP slope with a linear ramp. The capacitor
    // voltage stays continuous and only the exponential has curvature.
    let deck = Deck::new(
        "EXP prescribed source
V1 in 0 EXP(0 1 1n 10n 1 1)
V2 ref 0 PULSE(0 2 1n 20n 20n 1 2)
B1 a 0 V=10n*ddt(v(in,ref))
C1 a 0 1p
.tran 20p 20n uic
.meas tran load find i(b1) at=1.001n
.meas tran tau find v(a) at=11n",
    );
    let log = replay_transient(&deck, "v(a),i(b1)", &[]);
    // The sample at the corner is the incoming limit. Check 1 ps later.
    close(measurement(&log, "load"), 1e-4 * (-1e-4_f64).exp(), 1e-12);
    close(measurement(&log, "tau"), (-1_f64).exp() - 1., 5e-7);
}

#[test]
fn issue_1599_uic_ddt_recovers_differential_load_current() {
    for (reference, scale) in [("Vr ref 0 0.25", 0.), ("R2 src ref 20k\nC2 ref 0 1p", 0.5)] {
        let deck = Deck::new(&format!(
            "Differential RC slopes
V1 src 0 1
R1 src in 10k
C0 in 0 1p
{reference}
B1 a 0 V=10n*ddt(v(in)-v(ref))
C1 a 0 1p
.tran 0.1n 50n uic
.meas tran initial find v(a) at=0
.meas tran load find i(b1) at=0
.meas tran tau find v(a) at=10n"
        ));
        let log = replay_transient(&deck, "v(a),i(b1)", &[]);
        // v(a) = exp(-t/T) - scale*exp(-scale*t/T), T = 10 ns.
        close(measurement(&log, "initial"), 1. - scale, 1e-12);
        close(
            measurement(&log, "load"),
            1e-4 * (1. - scale * scale),
            1e-12,
        );
        close(
            measurement(&log, "tau"),
            (-1_f64).exp() - scale * (-scale).exp(),
            1e-5,
        );
    }
}

#[test]
fn issue_1587_switched_supply_tracks_ripple_between_edges() {
    for (driver, load) in [
        ("B1 o 0 V", "C1 o 0 10p"),
        (
            "E1 o 0 VALUE",
            "M1 q o 0 0 nm w=10u l=1u
Vd vd 0 1.8
Rd vd q 10k
.model nm nmos level=1 vto=0.4 kp=200u tox=10n",
        ),
    ] {
        let deck = Deck::new(&format!(
            "switched supply
V1 a 0 PULSE(0 1 10n 10n 10n 40n 100n)
V2 s 0 SIN(1 10m 7meg)
{driver}={{v(a)>0.5?v(s):0}}
{load}
.tran 1n 200n
.meas tran area INTEG v(o) FROM=0 TO=100n"
        ));
        // Integrate the supply only over the high interval, 15 to 65 ns.
        for method in ["trap", "gear", "be", "trbdf2"] {
            let log = replay_transient(&deck, "v(o)", &["--method", method]);
            close(measurement(&log, "area"), 5.03980e-8, 2e-13);
        }
    }
}

#[test]
fn flat_charge_transitions_restart_on_the_algebraic_segment() {
    let run = |deck: &str, [flag, value]: [&str; 2]| {
        let d = Deck::new(deck);
        let simulate = |threads| {
            let text = output(d.run("sim", &[flag, value, "--threads", threads, "--json"]));
            super::serial_provenance(&text)
        };
        // Include the trajectory hash as well as the full-precision measurements.
        let one = simulate("1");
        assert_eq!(one, simulate("4"));
        assert_eq!(one, simulate("8"));
        json::parse(&one)
    };
    // Each source supplies only its own capacitor. Starting at Q=0,
    // compare the independent current integrals with the endpoint laws.
    // The first branch reaches 1/49 V, then releases to the drive voltage.
    for law in ["min(49*x,1)", "pwl(49*x,0,0,1,1,2,1)"] {
        let deck = format!(
            "Plateau alongside independent smooth charge
V1 a 0 PWL(0 0 10u 1)
R1 a b 20
C1 b 0 Q='1n*{law}'
V2 src 0 PWL(0 0 10u 2)
R2 src smooth 1k
C2 smooth 0 Q='1n*(x+0.1*x^3)'
.tran 10n 10u
.meas tran q1 INTEG i(V1) FROM=0 TO=10u
.meas tran q2 INTEG i(V2) FROM=0 TO=10u
.meas tran v1end FIND v(b) AT=10u
.meas tran v2end FIND v(smooth) AT=10u
.end"
        );
        for method in ["trap", "gear", "trbdf2"] {
            let report = run(&deck, ["--method", method]);
            let m = &report["runs"].array()[0]["measurements"];
            let v = m["v2end"].number();
            close(m["v1end"].number(), 1., 1e-10);
            close(-m["q1"].number(), 1e-9, 1e-13);
            close(-m["q2"].number(), 1e-9 * (v + 0.1 * v.powi(3)), 1e-13);
        }
    }

    let ramp = "1 V/us ramp, 1 kohm, 1 nF up to 5 V and no capacitance above
V1 a 0 PWL(0 0 10u 10)
R1 a b 1k
C1 b 0 Q='1n*min(v(b),5)'
.tran 100n 10u
.meas tran v4 find v(b) at=4u
.meas tran v8 find v(b) at=8u
.end
";
    let falling = ramp
        .replace("0 0 10u 10", "0 10 10u 0")
        .replace("min(v(b),5)", "max(x-5,0)");
    for method in ["trap", "gear", "be", "trbdf2"] {
        for (deck, fall) in [(ramp, false), (falling.as_str(), true)] {
            let report = run(deck, ["--method", method]);
            let m = &report["runs"].array()[0]["measurements"];
            let v4 = 3. + (-4_f64).exp();
            let expected = if fall { 10. - v4 } else { v4 };
            let tol = if method == "be" { 0.003 } else { 0.0003 };
            assert!((m["v4"].number() - expected).abs() < tol);
            assert!((m["v8"].number() - if fall { 2. } else { 8. }).abs() < 1e-10);
        }
    }

    let bridge = "400 V half bridge, Coss with a guarded square root
Vin in 0 400
Vg1 g1 0 PULSE(0 1 1u 10n 10n 3u 10u)
Vg2 g2 0 PULSE(0 1 5u 10n 10n 4u 10u)
S1 in sw g1 0 sm
S2 sw 0 g2 0 sm
Ca in sw Q='40n*(sqrt(1+max(v(in,sw),0)/5)-1)'
Cb sw 0 Q='40n*(sqrt(1+max(v(sw),0)/5)-1)'
Da sw in db
Db 0 sw db
L1 sw o 50u
Co o 0 10u ic=130
Ro o 0 50
.model db d(is=1e-12 rs=0.05)
.model sm sw(vt=0.5 vh=0.1 ron=0.1 roff=10meg)
.tran 10n 100u uic
.meas tran vo avg v(o) from=90u to=100u
.end
";
    for method in ["trap", "gear"] {
        let report = run(bridge, ["--method", method]);
        let vo = report["runs"].array()[0]["measurements"]["vo"].number();
        assert!((vo - 160.42).abs() < 0.05, "{method}: {vo}");
    }

    let linear = bridge
        .replace("v(in,sw),0)/5)-1)", "v(in,sw),0)/5)-1)+1p*v(in,sw)")
        .replace("v(sw),0)/5)-1)", "v(sw),0)/5)-1)+1p*v(sw)");
    let report = run(&linear, ["--method", "gear"]);
    let vo = report["runs"].array()[0]["measurements"]["vo"].number();
    assert!((vo - 160.42).abs() < 0.05, "{vo}");

    let sine = "Sinusoidal drive with a charge plateau
V1 a 0 sin(0 10 100k)
R1 a b 1k
C1 b 0 Q='4n*max(v(b),0)'
.tran 10n 20u
.meas tran vmin min v(b) from=0 to=20u
.end
";
    let report = run(sine, ["--preset", "mx"]);
    let min = report["runs"].array()[0]["measurements"]["vmin"].number();
    assert!((-10.000001..-9.999).contains(&min), "{min}");
}
