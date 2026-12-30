//! Contributor identities and conservation across stationary and periodic noise.
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

struct Bench(PathBuf);

impl Bench {
    fn new(deck: &str) -> Self {
        let dir = test_dir::create("noise-attribution");
        fs::write(dir.join("bench.sp"), deck).unwrap();
        Self(dir)
    }

    fn typed(&self, node: &str, current: &str) {
        // Neither thermal call alone beats shot. The two anonymous calls
        // also share one fallback name, distinct from both explicit labels.
        fs::write(
            self.0.join("noisy.vams"),
            format!(
                r#"module top(inout electrical {node});
                analog I({node}) <+ {current}
                    + white_noise(3e-20, "thermal_part")
                    + white_noise(4e-20, "shot_part")
                    + white_noise(2e-20, "thermal_part")
                    + white_noise(6e-21) + white_noise(4e-21);
                endmodule"#
            ),
        )
        .unwrap();
    }

    fn run(&self, args: &[&str], k: Option<usize>) -> Vec<Vec<String>> {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .args(args)
            .args(["--netlist", "bench.sp"]);
        if self.0.join("noisy.vams").exists() {
            cmd.args(["--typed-vams", "noisy.vams"]);
        }
        if let Some(k) = k {
            cmd.arg("--top-k").arg(k.to_string());
        }
        let output = cmd.output().unwrap();
        assert!(
            output.status.success(),
            "{cmd:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let csv = String::from_utf8(output.stdout).unwrap();
        let rows: Vec<_> = csv
            .lines()
            .skip(1)
            .map(|line| {
                line.split(',')
                    .map(|v| v.trim_matches('"').to_owned())
                    .collect()
            })
            .collect();
        assert!(!rows.is_empty(), "{cmd:?}: {csv}");
        rows
    }
}

impl Drop for Bench {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn value(row: &[String], i: usize) -> f64 {
    row[i].parse().unwrap()
}

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual / expected - 1.).abs() <= tolerance,
        "{actual:e} vs {expected:e}"
    );
}

fn names(rows: &[Vec<String>], column: usize) -> Vec<&str> {
    rows.iter()
        .enumerate()
        .map(|(i, row)| {
            assert_eq!(row[column - 1], (i + 1).to_string());
            row[column].as_str()
        })
        .collect()
}

#[test]
fn issue_1070_spectre_mos1_noise_belongs_to_the_flattened_instance() {
    let b = Bench::new(include_str!(
        "../../../../tests/fixtures/issues/1070/inv.scs"
    ));
    let args = [
        "noise", "--source", "V1", "--start", "1k", "--probe", "v(c)",
    ];
    let ranked = b.run(&args, Some(8));
    assert_eq!(
        names(&ranked, 4),
        ["xb.mp", "xb.ro", "xa.mp", "xa.ro", "xa.mn", "rb", "ra", "xb.mn"]
    );
    let grouped = |by| b.run(&[&args[..], &["--group-by", by]].concat(), None);
    let instances = grouped("instance");
    let masters = grouped("subckt");
    assert_eq!(names(&instances, 4), ["xb", "xa", "rb", "ra"]);
    assert_eq!(names(&masters, 4), ["inv", "(top)"]);
    let power = |i: usize| value(&ranked[i], 5);
    close(
        value(&instances[0], 5),
        power(0) + power(1) + power(7),
        1e-14,
    );
    close(
        value(&instances[1], 5),
        power(2) + power(3) + power(4),
        1e-14,
    );
    close(value(&masters[1], 5), power(5) + power(6), 1e-14);
    close(
        value(&masters[0], 5) + value(&masters[1], 5),
        value(&ranked[0], 1),
        1e-14,
    );
}

#[test]
fn issue_933_channel_owners_follow_assembly_across_lossless_o_w_and_nport_cards() {
    let line = include_str!("../../../../tests/fixtures/issues/933/line.sp");
    // A lossless O has no channel. W stamps after O2 even though X1 occurs first.
    let mixed = include_str!("../../../../tests/fixtures/issues/933/mixed-line.sp");
    let port = include_str!("../../../../tests/fixtures/issues/933/port.scs");
    let args = [
        "noise", "--source", "V1", "--start", "1meg", "--probe", "v(out)",
    ];
    for (deck, owner, expected) in [
        (line, "x1.o1", 8.09386849e-20),
        (mixed, "x1.w1", 8.09386849e-20),
        (port, "x1.n1", 1.55400674e-19),
    ] {
        let b = Bench::new(deck);
        fs::write(
            b.0.join("pad.s2p"),
            include_str!("../../../../tests/fixtures/issues/933/pad.s2p"),
        )
        .unwrap();
        let ranked = b.run(&args, Some(9));
        let instances = b.run(&[&args[..], &["--group-by", "instance"]].concat(), None);
        let masters = b.run(&[&args[..], &["--group-by", "subckt"]].concat(), None);
        let mut sources = vec!["rl", owner, "rs"];
        if owner != "x1.n1" {
            sources.push("o2");
        }
        assert_eq!(names(&ranked, 4), sources);
        sources[1] = "x1";
        assert_eq!(names(&instances, 4), sources);
        assert_eq!(names(&masters, 4), ["(top)", "seg"]);
        close(value(&ranked[1], 5), expected, 1e-8);
        assert_eq!(b.run(&args, Some(2)), ranked[..2]);
        assert_eq!(instances[1][5], ranked[1][5]);
        assert_eq!(masters[1][5], ranked[1][5]);
        close(
            value(&masters[0], 5) + value(&masters[1], 5),
            value(&ranked[0], 1),
            1e-14,
        );
    }
}

fn check_typed(rows: &[Vec<String>], name: usize, power: usize) {
    assert_eq!(
        names(&rows[..3], name),
        ["thermal_part", "shot_part", "noisy.vams"]
    );
    let unit = value(&rows[2], power);
    close(value(&rows[0], power), 5. * unit, 1e-12);
    close(value(&rows[1], power), 4. * unit, 1e-12);
}

const DRIVEN: &str = "Driven labelled white noise
Vin in 0 DC 0 AC 1 SIN(0 0.15 1meg)
Rsrc in out 500
C1 out 0 1p
D1 out 0 dmod
.model dmod D(Is=1e-14)
.noise V(out) Vin LIN 1 100k 100k
.hb 1meg 7
.end";

#[test]
fn typed_white_noise_ranks_by_label_in_hb_and_lti() {
    let bench = Bench::new(DRIVEN);
    bench.typed("out", "V(out)/2000.0");
    for (args, name, power) in [
        (&["noise"][..], 4, 5),
        (&["hb", "--probe", "v(out)", "--pnoise", "100k"][..], 5, 7),
    ] {
        let plain = bench.run(args, None);
        let full = bench.run(args, Some(5));
        let first = bench.run(args, Some(1));
        assert_eq!(full.len(), 5);
        check_typed(&full, name, power);
        assert_eq!(first.len(), 1);
        assert_eq!(first[0][..=power], full[0][..=power]);
        for row in full.iter().chain(&first) {
            assert_eq!(row[..name - 1], plain[0]);
        }
        let mut sum = full.iter().map(|r| value(r, power)).sum::<f64>();
        if args[0] == "hb" {
            assert!(full[..3].iter().all(|r| r[6] == "0"));
            sum += value(&full[0], 8);
            close(value(&first[0], power) + value(&first[0], 8), sum, 1e-14);
        }
        close(sum, value(&plain[0], 1), 1e-14);
    }
}

#[test]
fn typed_noise_labels_are_local_to_each_module_instance() {
    let bench = Bench::new(
        "hierarchical noise
Vs p 0 DC 0 AC 1 SIN(0 1m 1meg)
Rg i 0 10k
Rl o 0 1k
.noise v(o) Vs lin 1 1k 1k
.hb 1meg 3
.end",
    );
    let source = include_str!("../fixtures/issues/1007/hierarchy.va");
    let path = bench.0.join("noisy.vams");
    fs::write(&path, source).unwrap();
    let noise = ["noise", "--top", "top"];
    let ranked = bench.run(&noise, Some(10));
    assert_eq!(
        names(&ranked, 4),
        ["g1.gate", "g1.chan", "r1.thermal", "rl", "r2.thermal", "rg"]
    );
    close(value(&ranked[2], 5), 2.4441e-17, 2e-5);
    close(value(&ranked[4], 5), 7.3146e-18, 2e-5);
    let total = value(&ranked[0], 1);
    close(ranked.iter().map(|row| value(row, 5)).sum(), total, 1e-14);
    for (args, column) in [
        (&noise[..], 4),
        (
            &["hb", "--top", "top", "--probe", "v(o)", "--pnoise", "1k"][..],
            5,
        ),
    ] {
        let grouped = bench.run(&[args, &["--group-by", "instance"]].concat(), None);
        assert_eq!(names(&grouped, column), ["g1", "r1", "rl", "r2", "rg"]);
        close(value(&grouped[0], column + 1), 2.4247e-16, 2e-5);
        close(value(&grouped[1], column + 1), value(&ranked[2], 5), 1e-10);
        close(value(&grouped[3], column + 1), value(&ranked[4], 5), 1e-10);
        close(value(&grouped[0], 1), total, 1e-10);
    }

    // Split each thermal density equally between white and flicker at 1 kHz.
    // Equal labels on the same instance still combine before the cutoff.
    let mixed = source.replace(
        "white_noise(4*1.380649e-23*$temperature/r, \"thermal\")",
        "white_noise(2*1.380649e-23*$temperature/r, \"thermal\") +
         flicker_noise(2e3*1.380649e-23*$temperature/r, 1, \"thermal\")",
    );
    fs::write(&path, mixed).unwrap();
    let first = bench.run(&noise, Some(3));
    assert_eq!(names(&first, 4), ["g1.gate", "g1.chan", "r1.thermal"]);
    close(value(&first[2], 5), value(&ranked[2], 5), 1e-14);

    // Omitted labels fall back to the full instance path. Dots in a
    // user label must never be treated as hierarchy separators.
    let nested = source
        .replace("module top", "module stage")
        .replace(", \"thermal\"", "")
        .replace("\"gate\"", "\"gate.extra\"")
        + "\nmodule top(inout electrical p,i,o); stage u(p,i,o); endmodule\n";
    fs::write(path, nested).unwrap();
    let ranked = bench.run(&noise, Some(10));
    assert_eq!(
        names(&ranked, 4),
        ["u.g1.gate.extra", "u.g1.chan", "u.r1", "rl", "u.r2", "rg"]
    );
    let grouped = bench.run(&["noise", "--top", "top", "--group-by", "instance"], None);
    assert_eq!(names(&grouped, 4), ["u.g1", "u.r1", "rl", "u.r2", "rg"]);
}

#[test]
fn autonomous_pnoise_groups_period_variance_before_cutoff() {
    let bench = Bench::new(include_str!("../analysis/leeson_rlc.sp"));
    bench.typed("tank", "0.0");
    let args = [
        "pss",
        "--pnoise",
        "--autonomous",
        "--probe",
        "v(tank)",
        "--frequency",
        "100k",
    ];
    let total = bench.run(&args, Some(0));
    let full = bench.run(&args, Some(10));
    let first = bench.run(&args, Some(1));
    assert_eq!(full.len(), 5);
    check_typed(&full, 6, 7);
    assert_eq!(names(&full, 6)[3..], ["rloss", "rtrim"]);
    assert_eq!(first.len(), 1);
    assert_eq!(first[0][..8], full[0][..8]);
    for row in full.iter().chain(&first) {
        assert_eq!(row[..5], total[0][..5]);
    }
    let sum = full.iter().map(|r| value(r, 7)).sum::<f64>();
    close(sum, value(&total[0], 9), 1e-6);
    assert_eq!(value(&full[0], 8), 1.);
    assert_eq!(value(&full[0], 9), 0.);
    close(value(&first[0], 9), sum - value(&first[0], 7), 1e-14);
    close(value(&first[0], 8), value(&first[0], 7) / sum, 1e-14);
}

const BJT: &str = "BJT + diode + tabulated resistor
Vin in 0 SIN(0.7 1e-6 1meg) AC 1
Rtab in b TABLE (0 1) (200 400) (200 200 200 200)
Q1 c b 0 qmod
Rc vcc c 2k
Vcc vcc 0 5
D1 c 0 dmod m=2
.model qmod NPN(IS=1e-16 BF=100 RB=100 RC=50 RE=10)
.model dmod D(IS=1e-14 RS=20 BV=10)
.noise v(c) Vin lin 1 1k 1k
.hb 1meg 3
.end";

#[test]
fn behavioral_resistor_noise_keeps_its_instance_and_master_across_stamp_orders() {
    let deck = include_str!("../../../../tests/fixtures/issues/1064/vcr.sp");
    // A native TABLE is assembled before the R= laws, even when written last.
    let table = deck.replace("R2 q 0 1k", "R2 q 0 TABLE (0 1) (300) (1k 1k)");
    for text in [deck, &table] {
        let bench = Bench::new(text);
        let total = bench.run(&["noise"], None);
        let ranked = bench.run(&["noise"], Some(9));
        let instances = bench.run(&["noise", "--group-by", "instance"], None);
        let masters = bench.run(&["noise", "--group-by", "subckt"], None);
        assert_eq!(names(&ranked, 4), ["r2", "x2.r9", "x1.r9", "r1"]);
        assert_eq!(names(&instances, 4), ["r2", "x2", "x1", "r1"]);
        assert_eq!(names(&masters, 4), ["(top)", "cell"]);
        assert_eq!(bench.run(&["noise"], Some(2)), ranked[..2]);
        for (row, instance) in ranked.iter().zip(&instances) {
            assert_eq!(row[..3], total[0]);
            assert_eq!(row[5], instance[5]);
        }
        let cell = value(&ranked[1], 5) + value(&ranked[2], 5);
        close(value(&masters[1], 5), cell, 1e-14);
        close(cell, 2.12781e-18, 1e-5);
        close(value(&masters[0], 5) + cell, value(&total[0], 1), 1e-14);
    }
}

#[test]
fn lti_and_hb_attribute_bjt_diode_and_table_resistor_to_netlist_elements() {
    // The original reproducer now uses the compact RS/BV path. PJ selects
    // the foundry path and a noiseless TABLE capacitor shifts device indices.
    let extended = BJT.replace("BV=10", "BV=10 PJ=0.1").replace(
        "Rtab",
        "Cshift b 0 TABLE (0 1) (200 400) (1p 1p 1p 1p)\nRtab",
    );
    // Exercise both diode paths together, with two junctions and two
    // series resistors on Dside before Q1 and the second foundry diode.
    let mixed = BJT
        .replace("BV=10", "BV=10 PJ=0.1")
        .replace("Rtab", "Dsmall b 0 basic\nDside c 0 side\nRtab")
        .replace(
            ".noise",
            ".model basic D(IS=1e-15 RS=40 CJO=1p)
.model side D(IS=1e-15 RS=30 BV=12 PJ=0.5 JSW=1e-15 RSW=5)
.noise",
        );
    let expected = &["d1", "q1", "rtab", "rc"][..];
    for (deck, order) in [
        (BJT, expected),
        (&extended, expected),
        (&mixed, &["d1", "dside", "rc", "q1", "rtab", "dsmall"]),
    ] {
        let bench = Bench::new(deck);
        let total = bench.run(&["noise"], None);
        let full = bench.run(&["noise"], Some(10));
        let top = bench.run(&["noise"], Some(2));
        let hb_total = bench.run(&["hb", "--pnoise", "1k", "--probe", "v(c)"], None);
        let hb = bench.run(
            &["hb", "--pnoise", "1k", "--sideband", "0", "--probe", "v(c)"],
            Some(10),
        );
        assert_eq!(names(&full, 4), order);
        assert_eq!(names(&full, 4), names(&hb, 5));
        assert_eq!(top, full[..2]);
        for (stationary, periodic) in full.iter().zip(&hb) {
            // The authoritative output and input PSDs must be bit-identical.
            assert_eq!(stationary[..3], total[0]);
            assert_eq!(periodic[..4], hb_total[0]);
            assert_eq!(periodic[6], "0");
            // The weak pump perturbs the HB transfer very slightly.
            close(value(stationary, 5), value(periodic, 7), 1e-8);
        }
        let sum = full.iter().map(|row| value(row, 5)).sum::<f64>();
        close(sum, value(&total[0], 1), 2. * f64::EPSILON);
    }
}

#[test]
fn labels_sum_after_branch_transfer_and_stay_distinct_from_element_names() {
    let bench = Bench::new(BJT);
    let split = r#"module top(inout electrical c, b);
        analog begin
            I(c) <+ white_noise(1e-20, "q1") + white_noise(3e-20, "collector");
            I(b) <+ white_noise(1e-20, "base");
        end
        endmodule"#;
    let merged = split
        .replace("collector", "shared")
        .replace("base", "shared");
    let model = bench.0.join("noisy.vams");
    for (args, name, power) in [
        (&["noise"][..], 4, 5),
        (
            &["hb", "--pnoise", "1k", "--sideband", "0", "--probe", "v(c)"][..],
            5,
            7,
        ),
    ] {
        fs::write(&model, split).unwrap();
        let separate = bench.run(args, Some(10));
        fs::write(&model, &merged).unwrap();
        let combined = bench.run(args, Some(10));
        assert_eq!(
            names(&combined, name),
            ["shared", "q1", "d1", "q1", "rtab", "rc"]
        );
        assert_eq!(combined[0][..name - 1], separate[0][..name - 1]);
        let branch = |label| value(separate.iter().find(|r| r[name] == label).unwrap(), power);
        assert_eq!(
            value(&combined[0], power),
            branch("collector") + branch("base")
        );
        assert!(value(&combined[1], power) > value(&combined[3], power));
    }
}

#[test]
fn hb_sideband_limited_total_is_bit_identical_when_labels_change() {
    let bench = Bench::new(
        "simulator lang=spectre
drive (in 0) vsource type=sine ampl=0.2 freq=1M
res (in out) resistor r=1k
cap (out 0) capacitor c=10p
tone hb fund=1M harms=11
n1 (out 0) hbnoise values=[150k 250k] maxsideband=0",
    );
    bench.typed("out", "V(out)*V(out)*V(out)/2000.0");
    let labelled = bench.run(&["hb"], Some(1));
    let path = bench.0.join("noisy.vams");
    let anonymous = fs::read_to_string(&path)
        .unwrap()
        .replace(", \"thermal_part\"", "")
        .replace(", \"shot_part\"", "");
    fs::write(path, anonymous).unwrap();
    let fallback = bench.run(&["hb"], Some(1));
    assert_eq!(labelled.len(), 2);
    assert_eq!(fallback.len(), 2);
    for (a, b) in labelled.iter().zip(fallback) {
        assert_eq!(a[5], "thermal_part");
        assert_eq!(b[5], "noisy.vams");
        assert_eq!(a[..4], b[..4]);
    }
}

#[test]
fn compact_diode_without_series_resistance_keeps_the_top_k_cutoff() {
    let bench = Bench::new(DRIVEN);
    let total = bench.run(&["noise"], None);
    let one = bench.run(&["noise"], Some(1));
    assert_eq!(names(&one, 4), ["rsrc"]);
    assert_eq!(one[0][..3], total[0]);
}

#[test]
fn issue_1416_inline_primary_and_parasitic_share_the_master() {
    let deck = "simulator lang=spectre
V1 (in 0) vsource type=sine dc=0.6 ampl=1m freq=1M mag=1
R1 (in out) resistor r=10k
C1 (out 0) capacitor c=20f
inline subckt nx (p n)
parameters r=1k
nx (p m) resistor r=r
rpar (m n) resistor r=1k
ends nx
load (out 0) nx r=3k";
    let inline = Bench::new(deck);
    let ordinary = Bench::new(
        &deck
            .replace("inline ", "")
            .replace("nx (p m)", "core (p m)"),
    );
    for (args, column) in [
        (&["noise", "--source", "V1", "--start", "1meg"][..], 4),
        (
            &["hb", "--fund", "1meg", "--harmonics", "3", "--pnoise", "1k"][..],
            5,
        ),
    ] {
        let groups = |bench: &Bench, by| {
            bench.run(
                &[args, &["--probe", "v(out)", "--group-by", by]].concat(),
                None,
            )
        };
        let masters = groups(&inline, "subckt");
        assert_eq!(names(&masters, column), ["nx", "(top)"]);
        assert_eq!(masters, groups(&ordinary, "subckt"));
        let instances = groups(&inline, "instance");
        assert_eq!(names(&instances, column), ["load", "r1"]);
        assert_eq!(masters[0][column + 1], instances[0][column + 1]);
    }
}
