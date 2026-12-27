use super::{Noise::*, *};
use crate::{sha256, Plan, Signals, Wave};
use std::collections::BTreeSet;

const TIERS: [Tier; 4] = [Tier::Smoke, Tier::Schematic, Tier::Medium, Tier::Large];

fn check_deck(kind: Workload, r: usize, c: usize, mos: usize, ports: usize) -> String {
    let deck = kind.deck();
    assert_eq!(deck.as_bytes(), kind.deck().as_bytes());
    assert_eq!(deck.lines().next(), Some(kind.spec().0));
    assert!(deck.ends_with("\n.end\n"));
    let mut names = BTreeSet::new();
    for line in deck.lines().skip(1) {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let name = fields[0];
        if !name.starts_with('.') {
            assert!(names.insert(name.to_ascii_lowercase()), "{name}");
        }
        match name.as_bytes()[0] {
            b'R' | b'C' => {
                assert_eq!(fields.len(), 4);
                assert_ne!(fields[1], fields[2]);
                let value = fields[3].trim_end_matches(['m', 'p', 'f', 'k']);
                assert!(value.parse::<f64>().unwrap() > 0.);
            }
            b'M' => assert_eq!(fields.len(), 8),
            b'P' => {
                let i = name[1..].parse::<usize>().unwrap();
                assert!((1..=ports).contains(&i));
                assert_eq!(fields[2..], ["0", &format!("port={i}"), "z0=50"]);
            }
            b'V' => assert!(fields.len() >= 4),
            b'.' => assert!(matches!(name, ".model" | ".tran" | ".sp" | ".end")),
            _ => panic!("unexpected SPICE line {line}"),
        }
    }
    for (device, count) in [('r', r), ('c', c), ('m', mos), ('p', ports)] {
        assert_eq!(
            names.iter().filter(|s| s.starts_with(device)).count(),
            count
        );
    }
    deck
}

#[test]
fn coupled_and_active_stacks_have_numbered_ports_and_200_point_cards() {
    for (tier, n) in TIERS.into_iter().zip([4, 16, 128, 1024]) {
        let (r, c) = (7 * n + 6, 12 * n + 7);
        let a = check_deck(Workload::K7a(tier), r, c, 0, 4);
        let b = check_deck(Workload::K7b(tier), r + 2, c + 5, 3, 2);
        assert!(a.ends_with(".sp dec 60 10meg 21g 0 mode=mm\n.end\n"));
        assert!(b.ends_with(".sp dec 60 10meg 21g 1\n.end\n"));
        assert_eq!(a.matches("\nCx").count(), 3 * (n + 1));
        assert_eq!(a.matches("\nRv").count(), n + 6);
        assert!(b.contains("M1 mid gate 0 0 nch") && b.contains("M2 drain cas mid 0 nch"));
        assert_eq!(b.matches("level=1").count(), 2);
    }
    assert_eq!((60. * 2100_f64.log10()).floor() as usize + 1, 200);
    assert_eq!(
        sha256::digest(coupled(Tier::Smoke).as_bytes()),
        "533e8802665c473f85c479ce2dbd91f256afbc827c59b66e44ed50f58fb03e48"
    );
    assert_eq!(
        sha256::digest(lna(Tier::Smoke).as_bytes()),
        "7d63c6359df7bec72272eca5322b7ec52eab14a49e21c3b3adb115285d6a3a3d"
    );
}

#[test]
fn trannoise_scales_the_same_cmos_and_rc_network_for_each_mode() {
    for tier in TIERS {
        let s = tier.side();
        let r = (7 * s + 7) * (s / 2) + 1;
        if tier == Tier::Large {
            assert_eq!(r, 57_793);
        }
        let mut reference = None;
        for noise in [Noiseless, Wiener, ClockedWhite, Clocked] {
            let deck = check_deck(
                Workload::K7c(tier, noise),
                r,
                (12 * s + 10) * (s / 2) + 1,
                2 * s,
                0,
            );
            assert!(deck.ends_with(".tran 10p 1n 0 10p\n.end\n"));
            let kf = if noise == Clocked { "kf=1e-25" } else { "kf=0" };
            assert_eq!(deck.matches(kf).count(), 2);
            let body = deck.split_once('\n').unwrap().1.replace(kf, "kf=0");
            assert_eq!(reference.get_or_insert_with(|| body.clone()), &body);
        }
    }
    assert_eq!(ClockedWhite.args(), &Clocked.args()[..4]);
    assert_eq!(&Clocked.args()[4..], ["--noise-flicker"]);
    assert_eq!(
        sha256::digest(trannoise(Tier::Smoke, Clocked).as_bytes()),
        "2536330a61f4505d3b46ebf63a50fd8a452bf80958f272fd28e2112231d59c1f"
    );
}

#[test]
fn k7_suites_are_opt_in_and_reject_inapplicable_settings() {
    let parse = |s: &str| Plan::parse(s.split_whitespace().map(str::to_owned));
    let all = parse("--suite all --netlist deck --zams zams").unwrap();
    assert_eq!(all.workloads().len(), 9);
    assert!(all.k7.is_empty());
    let rf = parse("--suite K7a --zams zams --mesh-tiers smoke,medium --threads 4,1").unwrap();
    assert_eq!(rf.suite, "k7a");
    assert_eq!(
        rf.k7,
        [Workload::K7a(Tier::Smoke), Workload::K7a(Tier::Medium)]
    );
    assert_eq!(rf.cases[rf.reference].name, "sp-1t");
    for invalid in [
        "--suite core --netlist deck --k7c-modes clocked",
        "--suite k7c --k7c-modes wiener,wiener",
        "--suite k7c --k7c-modes other",
        "--suite k7b --mesh-tiers smoke,smoke",
        "--suite k7a --presets ax",
        "--suite k7a --ngspice ng",
        "--suite k7b --max-mv 1",
        "--suite k7b --profile",
    ] {
        assert!(
            parse(&format!("--zams zams {invalid}")).is_err(),
            "{invalid}"
        );
    }
}

#[test]
fn mixed_mode_checks_the_complete_table_and_every_frequency() {
    let workload = Workload::K7a(Tier::Smoke);
    let s = Signals::new(workload);
    let columns = rf_columns(workload);
    assert_eq!(columns.len(), 65);
    let mut csv = columns.join(",") + "\n";
    let mut values = ["0"; 65];
    for (name, value) in [("s31_re", "0.9"), ("s41_re", "0.1"), ("sdd21_re", "0.4")] {
        values[columns.iter().position(|k| k == name).unwrap()] = value;
    }
    let body = values[1..].join(",");
    for i in 0..200 {
        writeln!(csv, "{},{body}", 1e7 * 2000_f64.powf(f64::from(i) / 199.)).unwrap();
    }
    let parse = |text: &str| Wave::parse(text.as_bytes(), &s);
    let valid = parse(&csv).unwrap();
    assert!(!valid.identical(&parse(&csv.replacen(",0\n", ",-0\n", 1)).unwrap()));
    for invalid in [
        csv.replacen("0.4,", "0.5,", 1),
        csv.replacen("10000000,", "9999999,", 1),
        csv.replace("scc22_im", "scc22_re"),
        csv.lines().take(200).collect::<Vec<_>>().join("\n"),
    ] {
        assert!(parse(&invalid).is_err());
    }
}
