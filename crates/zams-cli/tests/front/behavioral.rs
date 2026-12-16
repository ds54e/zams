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
Vliteral x1.xsub.hidden 0 9
Epins pins 0 x1.xsub.hidden 0 TABLE (0,0) (10,10)
Eexpr expr 0 TABLE {v(x1.xsub.hidden)} (0,0) (10,10)
Ecopy copy 0 VALUE={v(X1.Xsub.hidden)+v(x1%2exsub%2ehidden)}
Rlaw ref 0 R={1k*v(X1.Xsub.hidden)}",
    );
    check_dc(&deck, "v(out)", 6.);
    check_dc(&deck, "v(copy)", 13.);
    check_dc(&deck, "v(pins)", 9.);
    check_dc(&deck, "v(expr)", 4.);
    check_dc(&deck, "i(vref)", -0.00025);
}
