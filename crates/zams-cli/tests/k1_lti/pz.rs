use super::*;
#[path = "../support/json.rs"]
mod json;

const HEADER: &str = "kind,index,real_rad_s,imag_rad_s,gain,max_relative_error";
const DRIVE: &[&str] = &["--source", "VIN", "--probe", "V(out)"];

fn replay(bench: &Bench, deck: &str, flags: &[&str]) -> String {
    let run = |n| success(bench.output(deck, "pz", &[flags, &["--threads", n]].concat()));
    let serial = run("1");
    assert_eq!(serial, crate::result::serial_provenance(&run("4")));
    assert_eq!(serial, crate::result::serial_provenance(&run("20")));
    serial
}

fn check(bench: &Bench, deck: &str, flags: &[&str], poles: &[Z], zeros: &[Z], gain: f64) {
    let text = replay(bench, deck, &[flags, &["--json"]].concat());
    let data = json::sweep_table(&text);
    let columns: Vec<_> = data["columns"].array().iter().map(|v| v.string()).collect();
    assert_eq!(columns.join(","), HEADER);
    let rows = data["rows"].array();
    assert_eq!(rows.len(), poles.len() + zeros.len(), "{text}");
    let mut rows = rows.iter();
    for (kind, expected) in [("pole", poles), ("zero", zeros)] {
        let mut remaining = expected.to_vec();
        for i in 1..=expected.len() {
            let row = rows.next().unwrap();
            assert_eq!(row.array().len(), columns.len());
            assert_eq!(row.array()[0].string(), kind);
            assert_eq!(row.at(1), i as f64);
            let root = Z::new(row.at(2), row.at(3));
            let matched = remaining
                .iter()
                .position(|&r| (root - r).abs() <= 1e-9 * r.abs().max(1.));
            remaining.swap_remove(matched.unwrap_or_else(|| panic!("{root:?} vs {remaining:?}")));
            assert!((row.at(4) / gain - 1.).abs() < 1e-9, "{text}");
            assert!((0.0..=1e-6).contains(&row.at(5)));
        }
    }
}

// Use a DC return for an otherwise floating input. The ideal voltage
// drive shorts this shunt when computing the denominator.
fn standard(bench: &Bench, body: &str, poles: &[Z], zeros: &[Z], gain: f64) {
    let deck = format!("Voltage drive\nRbias in 0 1meg\n{body}\n.pz in 0 out 0 vol pz");
    check(bench, &deck, &[], poles, zeros, gain);
    if ngspice().is_file() {
        let vectors = (1..=poles.len())
            .map(|i| format!("pole({i})"))
            .chain((1..=zeros.len()).map(|i| format!("zero({i})")))
            .collect::<Vec<_>>()
            .join(" ");
        let rows = bench.oracle(&deck, "", "run", &vectors);
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].len(), 1 + 2 * (poles.len() + zeros.len()));
        let roots: Vec<_> = rows[0][1..]
            .as_chunks::<2>()
            .0
            .iter()
            .map(|v| Z::new(v[0], v[1]))
            .collect();
        let (poles, zeros) = roots.split_at(poles.len());
        check(bench, &deck, &[], poles, zeros, gain);
    }
}

#[test]
fn rc_rlc_and_active_biquad() {
    let bench = Bench::new("pz-filters");
    check(&bench, RC, DRIVE, &[real(-1e3)], &[], 1e3);
    standard(&bench, "R1 in out 1k\nC1 out 0 1u", &[real(-1e3)], &[], 1e3);
    let rlc = "R1 in a 1\nL1 a out 1u\nC1 out 0 1u";
    let p = Z::new(-5e5, 5e5 * 3_f64.sqrt());
    standard(&bench, rlc, &[p, p.conj()], &[], 1e12);
    let named = format!("series RLC\nVin in 0 DC 0 AC 3 49\n{rlc}\n.pz V(OUT) Vin");
    check(&bench, &named, &[], &[p, p.conj()], &[], 1e12);
    // Integrators satisfy (s+1)x + y = u, sy = x.
    let p = Z::new(-0.5, 0.5 * 3_f64.sqrt());
    let biquad = "R1 out 0 1
C1 out 0 1
C2 y 0 1
G1 0 out in 0 1
G2 out 0 y 0 1
G3 0 y out 0 1";
    standard(&bench, biquad, &[p, p.conj()], &[real(0.)], 1.);
}

#[test]
fn readout_flags_override_port_card_root_selection() {
    let bench = Bench::new("pz-readout");
    let body = "all-pass\nVin in 0 1\nR1 in a 1k\nC1 a 0 1n\nE1 out in a in 2";
    let both = replay(&bench, body, DRIVE);
    assert!(both.contains("\"pole\"") && both.contains("\"zero\""));
    for mode in ["pol", "zer"] {
        let deck = format!("{body}\n.pz in 0 out 0 vol {mode}");
        let selected = replay(&bench, &deck, &[]);
        assert_eq!(selected.contains("\"pole\""), mode == "pol");
        assert_eq!(selected.contains("\"zero\""), mode == "zer");
        for flags in [&DRIVE[..2], &DRIVE[2..], DRIVE] {
            assert_eq!(replay(&bench, &deck, flags), both);
        }
        assert_eq!(
            replay(&bench, &deck, &[DRIVE, &["--poles-only"]].concat()),
            replay(&bench, body, &["--poles-only"])
        );
    }
}

#[test]
fn all_pass_and_miller_rhp_zeros() {
    let bench = Bench::new("pz-rhp");
    let filter = "R1 in a 1k\nC1 a 0 1n\nE1 out in a in 2";
    standard(&bench, filter, &[real(-1e6)], &[real(1e6)], -1.);
    let allpass = format!("all-pass\nVin 0 in 1\n{filter}\n.PZ IN GND OUT 0 VOL PZ");
    check(&bench, &allpass, &[], &[real(-1e6)], &[real(1e6)], -1.);
    // Overriding the port with the reversed source changes the gain sign.
    check(
        &bench,
        &allpass,
        &["--source", "vin"],
        &[real(-1e6)],
        &[real(1e6)],
        1.,
    );
    let miller = "Gm out 0 in 0 2m\nR2 out 0 2k\nC1 in out 1n\nC2 out 0 3n";
    standard(&bench, miller, &[real(-125000.)], &[real(2e6)], 0.25);
    let card =
        format!("Floating input\nVdd rail 0 2\n{miller}\n.control\npz in 0 out 0 vol pz\n.endc");
    check(&bench, &card, &[], &[real(-125000.)], &[real(2e6)], 0.25);
    let zer = format!("Zeros only\n{miller}\n.pz in 0 out 0 vol zer");
    check(&bench, &zer, &[], &[], &[real(2e6)], 0.25);
}

#[test]
fn coupled_ladder_against_ngspice47() {
    let bench = Bench::new("pz-ladder");
    let deck = "R1 in a 1k
R2 a b 2k
R3 b out 3k
R4 out 0 4k
C1 a 0 1n
C2 b 0 2n
C3 out 0 3n
C4 a out 0.5n";
    // Captured with ngspice-47 SPARSE 1.3 for builds without the oracle bundle.
    let z = Z::new(-2.083333333333333e5, 3.510895738823483e5);
    let poles = [
        -1.200176380136768e6,
        -3.391144758419637e5,
        -1.023758106879349e5,
    ]
    .map(real);
    standard(&bench, deck, &poles, &[z, z.conj()], 1e5);
}

#[test]
fn multi_decade_rc_ladder_is_accurate_in_both_element_orders() {
    let bench = Bench::new("pz-multi-decade");
    let mut elements = [
        "R1 a 0 10",
        "C1 a 0 1p",
        "R2 a b 10meg",
        "C2 b 0 100p",
        "R3 b out 1k",
        "C3 out 0 470u",
    ];
    // Roots of det(G + s C) evaluated in extended precision.
    let expected = [
        -1.00000100000001e11,
        -1.000100212644673e7,
        -2.12744424999593e-4,
    ];
    let forward = elements.join("\n");
    elements.reverse();
    for body in [forward, elements.join("\n")] {
        let deck = format!("Multi-decade RC ladder\n{body}\n.pz a 0 out 0 cur pol");
        let csv = replay(&bench, &deck, &[]);
        let rows: Vec<_> = csv.lines().skip(1).collect();
        assert_eq!(rows.len(), expected.len(), "{csv}");
        for (row, pole) in rows.into_iter().zip(expected) {
            let fields: Vec<_> = row.split(',').collect();
            assert_eq!(fields[0], "\"pole\"");
            assert!(
                (fields[2].parse::<f64>().unwrap() / pole - 1.).abs() < 1e-9,
                "{deck}\n{csv}"
            );
            assert_eq!(fields[3].parse::<f64>().unwrap(), 0.);
        }
    }
}

#[test]
fn differential_current_rf_and_scoped_sources() {
    let bench = Bench::new("pz-diff");
    let body = "Differential\nRp p 0 20\nRn n 0 30\nC1 p n 1u\nI1 p n 0";
    check(
        &bench,
        &format!("{body}\n.pz p n p n cur pz"),
        &[],
        &[real(-2e4)],
        &[],
        1e6,
    );
    check(
        &bench,
        body,
        &["--probe", "v(p,n)", "--source", "I1"],
        &[real(-2e4)],
        &[],
        -1e6,
    );
    check(
        &bench,
        &format!("{body}\nP1 p n z0=50\n.pz V(p,n) P1"),
        &[],
        &[real(-4e4)],
        &[],
        2e4,
    );
    let scoped = "scoped
X1 out filter
.subckt filter pin
Vi a 0 1
R1 a pin 2k
C1 pin 0 1u
.pz V(pin) Vi
.ends";
    check(&bench, scoped, &[], &[real(-500.)], &[], 500.);
}

#[test]
fn poles_only_multiplicity_and_constant_gain() {
    let bench = Bench::new("pz-modes");
    let body = format!("{RC}\nR2 b 0 1k\nC2 b 0 1u");
    check(&bench, &body, DRIVE, &[real(-1e3); 2], &[real(-1e3)], 1e3);
    let csv = replay(&bench, &body, &[]);
    assert_eq!(csv.lines().next(), Some(HEADER));
    assert_eq!(csv.lines().count(), 3);
    assert!(csv
        .lines()
        .skip(1)
        .all(|s| s.starts_with("\"pole\",") && s.ends_with(",,")));
    assert_eq!(
        csv,
        replay(&bench, &format!("{body}\n.pz in 0 out 0 vol pol"), &[])
    );
    let text = replay(
        &bench,
        &format!("{body}\n.pz V(out) Vin"),
        &["--json", "--poles-only"],
    );
    assert_eq!(text.matches(",null,null]").count(), 2);
    let constant = "divider\nVin in 0 0\nR1 in out 1k\nR2 out 0 1k";
    let text = replay(&bench, constant, DRIVE);
    let row: Vec<_> = text.lines().nth(1).unwrap().split(',').collect();
    assert_eq!(row[..4], ["\"summary\"", "", "", ""]);
    assert!((row[4].parse::<f64>().unwrap() - 0.5).abs() < 1e-12);
}

#[test]
fn voltage_port_preserves_bias_and_order_across_sweep() {
    let bench = Bench::new("pz-bias");
    // The derivative of V(in)^2 at the open-circuit bias is 2*drive.
    let deck = "biased voltage port
.step param drive list 1 2 3
Vb b 0 {drive}
Rb b in 1k
E1 a 0 POLY(1) in 0 0 0 1
R1 a out 1k
C1 out 0 1u
.pz in 0 out 0 vol pz";
    let text = replay(&bench, deck, &["--json"]);
    let data = json::sweep_table(&text);
    assert_eq!(data["columns"].array()[0].string(), "drive");
    assert_eq!(data["rows"].array().len(), 3);
    for (row, bias) in data["rows"].array().iter().zip([1., 2., 3.]) {
        assert_eq!(row.at(0), bias);
        assert!((row.at(5) - 2e3 * bias).abs() < 1e-8);
    }
    let bad = format!("{deck}\n.if (drive>2)\n.pz V(out) Vb\n.endif");
    for n in ["1", "20"] {
        let out = bench.output(&bad, "pz", &["--threads", n]);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("multiple .pz"));
    }
}

#[test]
fn invalid_requests_fail_without_output() {
    let bench = Bench::new("pz-errors");
    for (card, flags, expected) in [
        (".pz in 0 out 0 ac pz", &[][..], "vol or cur"),
        (".pz in 0 out 0 vol bad", &[], "pol, zer or pz"),
        (".pz in in out 0 vol pz", &[], "distinct input"),
        (".pz bad 0 out 0 cur pz", &[], "input node bad"),
        (".pz V(missing) Vin", &[], "output node missing"),
        (".pz V(out) Rload", &[], "unknown independent source"),
        (".pz V(out,out) Vin", &[], "singular pole-zero pencil"),
        ("", &["--source", "Vin"], "--probe"),
        ("", &["--probe", "i(Vin)"], "V(out"),
        ("", &["--threads", "257"], "--threads"),
    ] {
        let out = bench.output(&format!("{RC}\n{card}"), "pz", flags);
        let log = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && out.stdout.is_empty() && log.contains(expected),
            "{card} {flags:?}: {log}"
        );
    }
}

#[test]
fn twenty_mode_ladder_csv_is_bit_exact_across_workers() {
    use std::fmt::Write;
    let bench = Bench::new("pz-20");
    let mut deck = String::from("RC ladder\nVin x0 0 1\n");
    for i in 1..=20 {
        writeln!(deck, "R{i} x{} x{i} 1k\nC{i} x{i} 0 1n", i - 1).unwrap();
    }
    deck.push_str(".pz V(x20) Vin");
    let csv = replay(&bench, &deck, &[]);
    let mut lines = csv.lines();
    assert_eq!(lines.next(), Some(HEADER));
    // Fixed input and open output give odd quarter-wave modes, most negative first.
    for k in (1..=20).rev() {
        let fields: Vec<_> = lines.next().unwrap().split(',').collect();
        assert_eq!(fields[0], "\"pole\"");
        let theta = f64::from(2 * k - 1) * std::f64::consts::PI / 41.;
        let expected = -2e6 * (1. - theta.cos());
        assert!((fields[2].parse::<f64>().unwrap() / expected - 1.).abs() < 1e-9);
        assert_eq!(fields[3].parse::<f64>().unwrap(), 0.);
    }
    assert!(lines.next().is_none());
}

#[test]
fn issue_1492_cshunt_preserves_both_rc_ladder_poles() {
    let bench = Bench::new("pz-cshunt");
    for (cap, b, bare) in [("C2 b 0 1n\n", 101_f64, &[-5e5][..]), ("", 1., &[])] {
        // With x = s * 1k * 10p and b = Cb / 10p, the denominator is
        // 1 + (1 + 2b)x + bx². Use the root product for the slow pole.
        let q = b + 0.5 + (b * b + 0.25).sqrt();
        let shunted = [-1e8 * q / b, -1e8 / q];
        let ladder = format!("RC ladder with cshunt\nV1 in 0 AC 1\nR1 in a 1k\nR2 a b 1k\n{cap}");
        let named = |shunt: &str| format!("{ladder}{shunt}\n.pz V(b) V1\n.end\n");
        let option = ".options cshunt=10p";
        check(
            &bench,
            &named(option),
            &[],
            &shunted.map(real),
            &[],
            1e16 / b,
        );
        for (shunt, expected) in [
            (option, shunted.as_slice()),
            ("CSa a 0 10p\nCSb b 0 10p", &shunted),
            ("", bare),
            (".options cshunt=0", bare),
        ] {
            let port = format!("{ladder}{shunt}\n.pz in 0 b 0 vol pol\n.end\n");
            let csv = replay(&bench, &named(shunt), &["--poles-only"]);
            assert_eq!(csv, replay(&bench, &port, &[]), "{port}");
            let rows: Vec<_> = csv.lines().skip(1).collect();
            assert_eq!(rows.len(), expected.len(), "{port}\n{csv}");
            for (row, pole) in rows.iter().zip(expected) {
                let fields: Vec<_> = row.split(',').collect();
                assert_eq!(fields[0], "\"pole\"");
                assert!(
                    (fields[2].parse::<f64>().unwrap() / pole - 1.).abs() < 1e-12,
                    "{row}"
                );
                assert_eq!(fields[3].parse::<f64>().unwrap(), 0.);
            }
        }
    }
}

#[test]
fn poles_only_keeps_the_linearized_behavioral_capacitor_pole() {
    let bench = Bench::new("pz-behavioral-cap");
    let deck = |law: &str| format!("Biased RC\nVin in 0 0.5\nR1 in out 1k\nC1 out 0 {law}");
    // Both laws have differential capacitance 2 nF at the 0.5 V bias.
    let poles = replay(&bench, &deck("2n"), &["--poles-only"]);
    assert_eq!(poles.lines().count(), 2, "{poles}");
    for law in ["C='1n*(1+2*v(out))'", "Q='1n*(v(out)+v(out)^2)'"] {
        let body = deck(law);
        assert_eq!(replay(&bench, &body, &["--poles-only"]), poles, "{law}");
        check(&bench, &body, DRIVE, &[real(-5e5)], &[], 5e5);
    }
}

#[test]
fn cshunt_lost_to_stamp_roundoff_reports_unresolved_order() {
    let bench = Bench::new("pz-cshunt-roundoff");
    // Both diagonal entries round to 1 F. The differential pole survives,
    // but the common-mode pole at -1e19 rad/s is absent from the pencil.
    let deck = "Nearly floating capacitor
R1 x 0 1
R2 y 0 1
C1 x y 1
.options cshunt=1e-19
.pz x 0 x 0 cur pz
.end";
    for flags in [&[][..], &["--poles-only"]] {
        let out = bench.output(deck, "pz", flags);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("finite order"));
    }
}

#[test]
fn floating_capacitor_chain_has_only_two_finite_poles() {
    let bench = Bench::new("pz-high-pass");
    let deck = "high pass
Vin in 0 0
R1 in x 1k
C1 x y 1n
R2 y 0 1k
C2 y out 1u
R3 out 0 1k";
    let csv = replay(&bench, deck, &["--poles-only"]);
    let poles: Vec<_> = csv.lines().skip(1).collect();
    assert_eq!(poles.len(), 2, "{csv}");
    // det(I+sRC) = 1 + 2R(C1+C2)s + 3R^2 C1 C2 s^2.
    let sum = 1e-6_f64 + 1e-3;
    let delta = (sum * sum - 3e-9).sqrt();
    let fast = -(sum + delta) / 3e-9;
    let slow = -1. / (sum + delta);
    for (row, expected) in poles.iter().zip([fast, slow]) {
        let fields: Vec<_> = row.split(',').collect();
        assert!(
            (fields[2].parse::<f64>().unwrap() / expected - 1.).abs() < 1e-9,
            "{row}"
        );
        assert_eq!(fields[3].parse::<f64>().unwrap(), 0.);
    }

    // A parallel branch at the ideal drive adds a cancelling pole and zero.
    let branched = format!("{deck}\nR4 in side 1k\nC3 side 0 1u");
    check(
        &bench,
        &branched,
        DRIVE,
        &[fast, -1e3, slow].map(real),
        &[-1e3, 0., 0.].map(real),
        1. / 3.,
    );
}

#[test]
fn poles_only_retains_physical_fast_and_unstable_modes() {
    let bench = Bench::new("pz-fast");
    for (elements, expected) in [
        ("R1 x 0 1\nC1 x 0 1e-19", -1e19),
        ("I1 x 0 0\n.options rshunt=1 cshunt=1e-19", -1e19),
        ("G1 0 x x 0 1\nC1 x 0 1e-19", 1e19),
    ] {
        let deck = format!("fast pole\n{elements}");
        let csv = replay(&bench, &deck, &["--poles-only"]);
        let pole = csv.lines().nth(1).unwrap().split(',').nth(2).unwrap();
        assert!((pole.parse::<f64>().unwrap() / expected - 1.).abs() < 1e-12);
    }
}
