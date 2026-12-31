//! Exercise the public solver opt-ins with independent electrical references.
use super::v0430_cli_wave1_engines::reject;
use crate::{
    json::{parse, Json},
    wave_a::Fixture,
};
use std::{f64::consts::TAU, fmt::Write, fs};
use zams_solve::{passive::touchstone64, Complex64 as Z};

#[test]
fn network_and_report_collisions_precede_deck_loading_in_both_spellings() {
    let f = Fixture::new("");
    let path = f.0.join("old.ts");
    fs::write(&path, "previous").unwrap();
    for cmd in ["sp", "hb"] {
        for flags in [
            &["--touchstone=old.ts", "--json-out=./old.ts"][..],
            &["--touchstone=./old.ts", "--json-out", "old.ts"],
            &["--json-out=old.ts", "--touchstone", "./old.ts"],
            &["--touchstone", "old.ts", "--json-out", "./old.ts"],
        ] {
            reject(
                &f,
                &[&[cmd, "missing.sp"][..], flags].concat(),
                2,
                "--touchstone and --json-out",
            );
        }
    }
    assert_eq!(fs::read_to_string(path).unwrap(), "previous");
    fs::write(f.0.join("bad.ts"), "[Version] 2.0\n# Hz S RI R 50\n[Number of Ports] 1\n[Number of Frequencies] 1\n[Network Data]\n1 NaN 0\n[End]\n").unwrap();
    reject(&f, &["sp", "bad.ts", "--passivity", "audit"], 3, "NaN");
}

fn ladder() -> Fixture {
    let mut deck = String::from("* 20 identical series RL and shunt C sections\n");
    for i in 0..20 {
        let j = i + 1;
        writeln!(
            deck,
            "R{i} a{i} m{i} 1\nL{i} m{i} a{j} 0.1n\nC{i} a{j} gnd 0.2p"
        )
        .unwrap();
    }
    Fixture::new(&deck)
}

// Cascade the physical ABCD matrices. The two reflections differ because
// each section places its capacitor after both series elements.
fn reference(hz: f64, z0: f64) -> [Z; 4] {
    let z = Z::new(1., TAU * hz * 1e-10);
    let y = Z::new(0., TAU * hz * 2e-13);
    let one = Z::new(1., 0.);
    let (mut a, mut b, mut c, mut d) = (one, Z::default(), Z::default(), one);
    for _ in 0..20 {
        b += a * z;
        d += c * z;
        a += b * y;
        c += d * y;
    }
    let b = b * z0.recip();
    let c = c * z0;
    let denom = a + b + c + d;
    let through = one * 2. / denom;
    [
        (a + b - c - d) / denom,
        through,
        through,
        (d + b - c - a) / denom,
    ]
}

const RC: &[&str] = &["pdk", "rc", "--netlist", "test.sp"];
const LINE: &[&str] = &[
    "--ports",
    "a0,a20",
    "--z0",
    "75",
    "--touchstone-out",
    "line.s2p",
];

#[test]
fn sprim_open_ladder_retains_the_dc_reflection_across_orders() {
    let mut deck = String::from("* Open far end\n");
    for i in 0..20 {
        let next = i + 1;
        writeln!(
            deck,
            "R{i} n{i} l{i} 2\nL{i} l{i} n{next} 20p\nC{i} n{next} 0 10f"
        )
        .unwrap();
    }
    let f = Fixture::new(&deck);
    for band in ["100meg", "1g", "10g"] {
        for order in 2..=20 {
            let order = order.to_string();
            let args = [
                "--ports",
                "n0",
                "--fmax",
                band,
                "--sprim-order",
                &order,
                "--touchstone-out",
                "open.s1p",
                "--json",
            ];
            let text = f.run(&[RC, &args].concat(), 0);
            let doc = parse(&text);
            assert!(doc["summary"]["max_sigma"].number() <= 1. + 1e-12, "{text}");
            let file = fs::read_to_string(f.0.join("open.s1p")).unwrap();
            let data = touchstone64::parse_touchstone(&file, Some(1)).unwrap();
            let dc = &data.samples()[0];
            assert_eq!(dc.freq_hz, 0.);
            assert!((dc.s[0] - Z::new(1., 0.)).abs() < 1e-12, "{text}");
        }
    }
}

#[test]
fn sprim_milliohm_strap_matches_the_series_resistor_at_dc() {
    let mut deck = String::from("* DC-open strap\n");
    for i in 0..50 {
        let next = i + 1;
        writeln!(
            deck,
            "R{i} n{i} m{i} 1m\nL{i} m{i} n{next} 20p\nC{i} n{next} 0 8f"
        )
        .unwrap();
    }
    let f = Fixture::new(&deck);
    for order in ["2", "4", "6"] {
        let flags = [
            "--ports",
            "n0,n50",
            "--fmax",
            "10g",
            "--sprim-order",
            order,
            "--touchstone-out",
            "strap.s2p",
            "--json",
        ];
        let doc = parse(&f.run(&[RC, &flags].concat(), 0));
        let file = fs::read_to_string(f.0.join("strap.s2p")).unwrap();
        let data = touchstone64::parse_touchstone(&file, Some(2)).unwrap();
        let gain = touchstone64::check_passivity(&data, 1e-12);
        assert!(gain.passive);
        assert_eq!(doc["summary"]["max_sigma"].number(), gain.max_sigma);
        // S11 = R/(2 Z0 + R), S21 = 1 - S11 for a series R.
        let r = 0.05 / 100.05;
        let dc = &data.samples()[0];
        assert_eq!(dc.freq_hz, 0.);
        for (&s, expected) in dc.s.iter().zip([r, 1. - r, 1. - r, r]) {
            assert!((s - Z::new(expected, 0.)).abs() < 1e-12, "{order}: {s:?}");
        }
    }
}

#[test]
fn sprim_reduces_the_ladder_and_preserves_complex_waves_and_port_order() {
    let f = ladder();
    let args = [RC, LINE, &["--sprim-order", "3", "--json"]].concat();
    let run = |n| f.run(&[&args[..], &["--threads", n]].concat(), 0);
    let text = run("1");
    assert_eq!(text, run("4"));
    let doc = parse(&text);
    assert_eq!(doc["status"].string(), "PASS");
    let summary = &doc["summary"];
    assert_eq!(summary["mode"].string(), "sprim");
    assert_eq!(summary["full_states"].number(), 61.);
    assert_eq!(summary["inductors"].number(), 20.);
    assert!((1.0..61.0).contains(&summary["order"].number()));
    assert_eq!(summary["blocks_per_shift"].number(), 3.);
    assert_eq!(summary["samples"].number(), 101.);
    assert!(summary["max_relative_error"].number() < 1e-10);
    assert!(summary["max_sigma"].number() <= 1. + 1e-12);
    assert!(matches!(summary["passive"], Json::True));
    assert!(matches!(summary["reciprocal"], Json::True));
    assert_eq!(doc["checks"].array().len(), 3);
    let path = f.0.join("line.s2p");
    let hash = zams_cli::pdk_install::sha256_file(&path).unwrap();
    assert_eq!(summary["touchstone_sha256"].string(), hash);
    assert_eq!(doc["artifacts"].array()[0]["sha256"].string(), hash);
    check_ladder(&path, 1e7);
}

#[test]
fn sprim_preserves_the_ladder_when_inductors_are_nearly_shorted() {
    let f = ladder();
    let flags = ["--sprim-order", "3", "--fmax", "1meg", "--rtol", "1e-10"];
    f.run(&[RC, LINE, &flags].concat(), 0);
    check_ladder(&f.0.join("line.s2p"), 1e4);
}

fn check_ladder(path: &std::path::Path, step_hz: f64) {
    let data = touchstone64::parse_touchstone(&fs::read_to_string(path).unwrap(), Some(2)).unwrap();
    assert_eq!(data.references(), [75., 75.]);
    assert_eq!(data.samples().len(), 101);
    for (i, sample) in data.samples().iter().enumerate() {
        assert!((sample.freq_hz - i as f64 * step_hz).abs() < 1e-6);
        for (&actual, expected) in sample.s.iter().zip(reference(sample.freq_hz, 75.)) {
            assert!(
                (actual - expected).abs() < 1e-10,
                "{sample:?} vs {expected:?}"
            );
        }
    }
}

#[test]
fn sprim_skips_an_l_card_title_and_matches_sp_with_more_nodes_than_inductors() {
    let deck = "Lowpass a 0 10n\nR1 a m 12\nL1 m n 10n\nR2 n b 20\nC1 n 0 2p\n";
    let f = Fixture::new(deck);
    let ports = ["--ports", "a,b", "--sprim-order", "2"];
    let args = [RC, &ports, &["--touchstone-out", "rlc.s2p", "--json"]].concat();
    let doc = parse(&f.run(&args, 0));
    assert_eq!(doc["summary"]["nodes"].number(), 4.);
    assert_eq!(doc["summary"]["inductors"].number(), 1.);
    let text = fs::read_to_string(f.0.join("rlc.s2p")).unwrap();
    let data = touchstone64::parse_touchstone(&text, Some(2)).unwrap();

    // Both L terminals are internal nodes. SP accepts only positive frequencies.
    let sp = format!("{deck}P1 a 0\nP2 b 0\n.sp lin 100 10meg 1g 0\n.end\n");
    fs::write(f.0.join("direct.sp"), sp).unwrap();
    let direct = parse(&f.run(&["sp", "direct.sp", "--format", "json"], 0));
    let rows = direct["rows"].array();
    assert_eq!((data.samples().len(), rows.len()), (101, 100));
    for (sample, row) in data.samples()[1..].iter().zip(rows) {
        assert!((sample.freq_hz - row.at(0)).abs() < 1e-6);
        for (i, &s) in sample.s.iter().enumerate() {
            let expected = Z::new(row.at(2 * i + 1), row.at(2 * i + 2));
            assert!((s - expected).abs() < 1e-10, "{sample:?} vs {expected:?}");
        }
    }
}

#[test]
fn sprim_accepts_rc_and_leaves_existing_modes_isolated() {
    let f = Fixture::new("* RC line\nR1 a m 50\nR2 m b 100\nC1 m 0 2p\n.end\n");
    let before = f.run(RC, 0);
    let rom = [RC, &["--ports", "a,b", "--subckt-out", "wire.inc"]].concat();
    let legacy = f.run(&rom, 0);
    let bytes = fs::read(f.0.join("wire.inc")).unwrap();
    let summary = f.run(&[RC, &["--ports", "a,b", "--sprim-order", "2"]].concat(), 0);
    assert!(summary.contains("mode=sprim") && summary.contains("passive=true"));
    assert_eq!(before, f.run(RC, 0));
    assert_eq!(legacy, f.run(&rom, 0));
    assert_eq!(bytes, fs::read(f.0.join("wire.inc")).unwrap());
    fs::write(f.0.join("test.sp"), "* RLC\nL1 a b 10n\nR1 b 0 50\n").unwrap();
    reject(&f, &rom, 3, "expected RC card");
}

#[test]
fn invalid_sprim_controls_and_failed_certification_preserve_existing_output() {
    let f = ladder();
    let file = f.0.join("line.s2p");
    fs::write(&file, "previous").unwrap();
    let opt = [RC, LINE, &["--sprim-order"]].concat();
    for values in [
        &[][..],
        &["bogus"],
        &["0"],
        &["-1"],
        &["2.5"],
        &["NaN"],
        &["inf"],
        &["64"],
        &["18446744073709551615"],
        &["2", "--sprim-order", "2"],
        &["2", "--order", "1"],
        &["2", "--subckt-out", "wire.inc"],
        &["2", "--reduce", "wire.dspf"],
        &["2", "--name", "wire"],
    ] {
        reject(&f, &[&opt[..], values].concat(), 2, "--sprim-order");
    }
    for (flag, value) in [
        ("--threads", "0"),
        ("--threads", "21"),
        ("--fmax", "0"),
        ("--fmax", "NaN"),
        ("--rtol", "0"),
        ("--rtol", "1"),
        ("--rtol", "inf"),
        ("--touchstone-out", "again.s2p"),
    ] {
        reject(&f, &[&opt[..], &["3", flag, value]].concat(), 2, flag);
    }
    let ports = [RC, &["--sprim-order", "3", "--ports", "a0,a20"]].concat();
    for (flag, value, code, error) in [
        ("--z0", "0", 2, "--z0"),
        ("--z0", "NaN", 2, "--z0"),
        ("--touchstone-out", "wrong.s1p", 2, ".s2p"),
        ("--touchstone-out", "missing.s2p/", 6, "output filename"),
        ("--ports", "a0", 2, "--ports"),
    ] {
        reject(&f, &[&ports[..], &[flag, value]].concat(), code, error);
    }
    reject(
        &f,
        &[RC, &["--sprim-order", "2", "--ports", "a0,A0"]].concat(),
        3,
        "duplicate electrical",
    );
    reject(
        &f,
        &[&opt[..], &["3", "--rtol", "1e-20"]].concat(),
        4,
        "--rtol",
    );
    assert_eq!(fs::read_to_string(file).unwrap(), "previous");
    for name in [
        "missing.s2p",
        "wrong.s1p",
        "again.s2p",
        "wire.inc",
        "wire.dspf",
    ] {
        assert!(!f.0.join(name).exists());
    }
}

#[test]
fn sprim_checks_the_inductor_cards_and_resolves_ground_aliases() {
    let f = Fixture::new("");
    let args = [
        RC,
        &[
            "--ports",
            "a",
            "--sprim-order",
            "2",
            "--touchstone-out",
            "shunt.s1p",
        ],
    ]
    .concat();
    let put = |card: &str| {
        fs::write(
            f.0.join("test.sp"),
            format!("Lowpass filter\n{card}\nR1 a 0 50\n*|GROUND_NET vss\n"),
        )
        .unwrap()
    };
    for card in [
        "Lbad a b",
        "L1 a b 0",
        "L1 a b -1n",
        "L1 a b NaN",
        "L1 a b 1n extra",
        "L1 0 vss 1n",
        "K1 a b 1",
    ] {
        put(card);
        let doc = parse(&f.run(&[&args[..], &["--json"]].concat(), 3));
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(!f.0.join("shunt.s1p").exists());
    }
    put("L1 a vss 10n");
    f.run(&args, 0);
    let text = fs::read_to_string(f.0.join("shunt.s1p")).unwrap();
    let data = touchstone64::parse_touchstone(&text, Some(1)).unwrap();
    assert!((data.samples()[0].s[0].re + 1.).abs() < 1e-12);
}

const LOWPASS: &str = "* Lowpass
Vin in 0 0 ac 1
R1 in out 1k
C1 out 0 1n
.noise V(out) Vin lin 3 10 100
.end
";

#[test]
fn modal_twiss_preserves_both_spectra_and_certifies_each_deck_point() {
    let mut deck = String::from("* Amplifier with distributed loading\nVin in 0 0 ac 1\nG1 out 0 in 0 1m\nRload out 0 1k\nCload out 0 30f\n");
    for i in 0..96 {
        writeln!(deck, "R{i} out n{i} 512\nC{i} n{i} 0 {}f", 1 + i % 4).unwrap();
    }
    deck.push_str(".noise V(out) Vin dec 1 10 1g\n.end\n");
    let f = Fixture::new(&deck);
    let args = ["noise", "test.sp", "--temp", "20,30"];
    let normal = f.run(&[&args[..], &["--json"]].concat(), 0);
    assert!(!normal.contains("modal_cert"));
    let direct = parse(&normal);
    let modal = f.deterministic(&[&args[..], &["--modal-cert"]].concat(), 0);
    let reports = modal["summary"]["modal_cert"].array();
    assert_eq!(reports.len(), 2);
    for (i, report) in reports.iter().enumerate() {
        assert_eq!(report["point"].number(), i as f64);
        assert_eq!(report["interior_rows"].number(), 96.);
        assert!((1.0..96.0).contains(&report["modes"].number()));
        assert_eq!(report["certified_points"].number(), 9.);
        assert_eq!(report["fallback_count"].number(), 0.);
        for key in ["worst_primal_residual", "worst_adjoint_residual"] {
            assert!((0.0..=1e-9).contains(&report[key].number()));
        }
    }
    let rows = |doc: &Json| doc["runs"].array()[0]["table"]["rows"].array().len();
    assert_eq!(rows(&direct), 18);
    assert_eq!(rows(&modal), 18);
    let a = direct["runs"].array()[0]["table"]["rows"].array();
    let b = modal["runs"].array()[0]["table"]["rows"].array();
    for (x, y) in a.iter().zip(b) {
        assert_eq!((x.at(0), x.at(1)), (y.at(0), y.at(1)));
        for i in [2, 3] {
            assert!(x.at(i) > 0. && (y.at(i) / x.at(i) - 1.).abs() < 1e-8);
        }
    }
}

#[test]
fn modal_bypass_is_explicit_and_never_claims_a_certificate() {
    let f = Fixture::new(LOWPASS);
    let args = ["noise", "test.sp", "--modal-cert"];
    assert_eq!(f.run(&args, 0), f.run(&args[..2], 0));
    let doc = f.deterministic(&args, 0);
    let report = &doc["summary"]["modal_cert"].array()[0];
    for key in [
        "interior_rows",
        "modes",
        "certified_points",
        "fallback_count",
    ] {
        assert_eq!(report[key].number(), 0.);
    }
    let missing = ["noise", "missing.sp", "--modal-cert"];
    let transient = "--modal-cert requires frequency-domain noise";
    for (flags, reason) in [
        (&["--modal-cert"][..], "repeated option --modal-cert"),
        (&["--group-by", "net"], "--modal-cert requires total noise"),
        (&["--top-k", "0"], "--modal-cert requires total noise"),
        (&["--tdnoise"], transient),
        (&["--comparator"], transient),
        (&["--sample-phase", "10n"], transient),
    ] {
        reject(&f, &[&missing[..], flags].concat(), 2, reason);
    }
    for value in ["0", "NaN", "on"] {
        let flag = format!("--modal-cert={value}");
        reject(&f, &["noise", "test.sp", &flag], 2, "--modal-cert");
        reject(&f, &[&args[..], &[value]].concat(), 2, "duplicate input");
    }
    reject(
        &f,
        &[&args[..], &["--threads", "0"]].concat(),
        2,
        "--threads",
    );
    reject(&f, &[&args[..], &["--start", "NaN"]].concat(), 3, "--start");
}
