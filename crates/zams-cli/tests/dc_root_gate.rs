//! Operating point and source continuation regressions, including CLI entry paths.
use std::{fs, process::Command};

#[path = "support/test_dir.rs"]
mod test_dir;

fn run(cards: &str, args: &[&str], code: i32) -> String {
    let dir = test_dir::create("dc-root");
    fs::write(dir.join("case.sp"), format!("* DC root\n{cards}\n.end\n")).unwrap();
    let mut reference = None;
    for threads in ["1", "4", "8"] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(args)
            .args(["--threads", threads])
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(
            out.status.code(),
            Some(code),
            "{args:?} {threads}T {err}\n{cards}"
        );
        if code != 0 {
            assert!(err.contains("singular matrix block"), "{args:?} {err}");
        }
        let text = String::from_utf8(out.stdout).unwrap();
        if let Some(first) = &reference {
            assert_eq!(first, &text, "{args:?} {threads}T");
        } else {
            reference = Some(text);
        }
    }
    fs::remove_dir_all(dir).unwrap();
    reference.unwrap()
}

#[test]
fn isolated_supply_rank_is_independent_of_drive_and_other_blocks() {
    // Equal ground ties fix the common mode to zero. A zero DC RHS is
    // consistent even when the small-signal response has lost that mode.
    for (ties, code) in [("1e9", 0), ("1e14", 4), ("1e15", 4)] {
        for extra in ["", "Vd d 0 1\nRd d e 1k\nD1 e 0 dm\n.model dm d"] {
            for (drive, card, args) in [
                ("12", ".op", &["op", "case.sp"][..]),
                ("12", ".tran 1u 2u", &["sim", "case.sp", "--probe", "v(a)"]),
                (
                    "dc 0 ac 1",
                    ".ac lin 1 1k 1k",
                    &["ac", "case.sp", "--probe", "v(a)"],
                ),
                ("dc 0 ac 1", ".tf v(a) V1", &["case.sp"]),
                (
                    "dc 0 ac 1",
                    ".noise v(a) V1 lin 1 1k 1k",
                    &["noise", "case.sp", "--probe", "v(a)"],
                ),
                (
                    "dc 0 sin(0 12 1k)",
                    ".tran 10u 0.25m",
                    &[
                        "hb",
                        "--netlist",
                        "case.sp",
                        "--fund",
                        "1k",
                        "--harmonics",
                        "3",
                        "--probe",
                        "v(a)",
                    ],
                ),
            ] {
                let (r1, r2) = if card.starts_with(".ac") {
                    ("0.01", "0.07")
                } else {
                    ("0.1", "0.7")
                };
                run(&format!("V1 a b {drive}\nR1 a c {r1}\nR2 c b {r2}\nRa a 0 {ties}\nRb b 0 {ties}\n{extra}\n{card}"), args, code);
            }
        }
    }
}

fn dc(cards: &str, probes: &str) -> Vec<Vec<f64>> {
    let output = run(cards, &["dc", "case.sp", "--probe", probes], 0);
    let rows: Vec<_> = output
        .lines()
        .skip(1)
        .map(|s| s.split(',').map(|x| x.parse().unwrap()).collect())
        .collect();
    assert!(!rows.is_empty());
    rows
}

#[test]
fn switched_conductance_can_reverse_the_block_determinant() {
    // The series resistors contribute 0.5 mS at a. Switching in -1.5 mS
    // leaves a unique solution at each bias, with opposite orientations.
    let circuit = "V1 c 0 0
I1 0 a 100u
R1 a b 1k
R2 b 0 1k
B1 a 0 I={-1.5m*(v(c)>0.5)*v(a)}";
    for (sweep, biases) in [("0 1 1", [0., 1.]), ("1 0 -1", [1., 0.])] {
        let rows = dc(&format!("{circuit}\n.dc V1 {sweep}"), "v(a),v(b)");
        assert_eq!(rows.len(), 2);
        for (row, c) in rows.iter().zip(biases) {
            assert_eq!(row[0], c);
            let a = if c == 0. { 0.2 } else { -0.1 };
            assert!((row[1] - a).abs() < 1e-9, "{row:?}");
            assert!((row[2] - a / 2.).abs() < 1e-9, "{row:?}");
        }
    }
}

#[test]
fn leakage_supported_state_ends_at_the_current_crossing() {
    // At a=1.3, b=0.9 the two saturated devices carry equal currents
    // at 0.58218 V. Below this bias the two off devices pin b to VDD/2.
    let core = ".model n nmos level=1 vto=0.5 kp=200u gamma=0.4 lambda=0.06 phi=0.7
.model p pmos level=1 vto=-0.5 kp=70u gamma=0.4 lambda=0.08 phi=0.7
vdd vdd 0 1.8
vin in 0 0.6
vib ib 0 0
m1 a in 0 0 n w=4u l=0.18u
m2 b ib 0 0 n w=4u l=0.18u
m3 a b vdd vdd p w=.5u l=0.18u
m4 b a vdd vdd p w=.5u l=0.18u
.nodeset v(a)=1.8 v(b)=0.9";
    for (extra, probes) in [
        ("", "v(a),v(b)"),
        (
            "mn o b 0 0 n w=1u l=0.18u\nmp o b vdd vdd p w=2u l=0.18u",
            "v(a),v(b),v(o)",
        ),
    ] {
        for step in ["0.005", "0.001"] {
            let rows = dc(&format!("{core}\n{extra}\n.dc vin 0.5 0.7 {step}"), probes);
            for row in rows {
                if row[0] < 0.5825 {
                    assert!(row[1] > 1.3 && (row[2] - 0.9).abs() < 1e-6, "{row:?}");
                } else {
                    assert!(
                        row[1].abs() < 1e-6 && (row[2] - 1.8).abs() < 1e-6,
                        "{row:?}"
                    );
                    assert!(row.get(3).is_none_or(|o| o.abs() < 1e-6), "{row:?}");
                }
            }
        }
    }
}

#[test]
fn nested_sram_read_releases_hints_at_every_supply() {
    let cell = ".model nch nmos level=1 vto=0.35 kp=300u lambda=0.05
.model pch pmos level=1 vto=-0.35 kp=100u lambda=0.05
vdd vdd 0 1.2
vbl bl 0 1.2
vblb blb 0 1.2
vwl wl 0 1.2
m1 q qb 0 0 nch w=0.3u l=0.13u
m2 q qb vdd vdd pch w=0.15u l=0.13u
m3 qb q 0 0 nch w=0.3u l=0.13u
m4 qb q vdd vdd pch w=0.15u l=0.13u
m5 bl wl q 0 nch w=0.3u l=0.13u
m6 blb wl qb 0 nch w=0.3u l=0.13u";
    for outer in ["0.8 1.2 0.2", "1.2 0.8 -0.2"] {
        for (hints, probes) in [
            ("v(q)=1.2 v(qb)=0", "v(q),v(qb)"),
            ("v(qb)=1.2 v(q)=0", "v(qb),v(q)"),
        ] {
            let cards = format!("{cell}\n.nodeset {hints}\n.dc vbl 1.2 1.18 -0.01 vdd {outer}");
            let rows = dc(&cards, probes);
            assert_eq!(rows.len(), 9);
            for row in rows.iter().step_by(3) {
                // Both bit lines equal. The lowest supply has a single
                // symmetric state. The other two match independent reads.
                let (high, low) = if row[0] < 0.9 {
                    (0.6, 0.6)
                } else if row[0] < 1.1 {
                    (1., 0.306186)
                } else {
                    (1.2, 0.254028)
                };
                assert!(
                    (row[2] - high).abs() < 1e-6 && (row[3] - low).abs() < 1e-6,
                    "{row:?}"
                );
            }
        }
    }
}

#[test]
fn singular_load_starts_on_the_conducting_supply_branch() {
    // Voltage increases with the supply on the upper branch. Independently
    // check the bleeder and load current, including a Schottky and an
    // external series path.
    for (path, model, power, at_ten) in [
        ("D1 a b dm", "(rs=0.1)", 10., 9.052049),
        ("D1 a b dm", "(rs=0.1)", 1., 9.209755),
        ("D1 a b dm", "", 10., 9.163738),
        ("D1 a b dm", "(is=1u n=1.05 rs=0.05)", 10., 9.570635),
        ("D1 a d dm\nRs d b 0.1", "", 10., 9.052049),
    ] {
        let circuit =
            format!("V1 a 0 10\n{path}\nR1 b 0 1k\nB1 b 0 I={power}/v(b)\n.model dm d{model}");
        let single = dc(&format!("{circuit}\n.op"), "v(b),i(v1)");
        assert!((single[0][0] - at_ten).abs() < 1e-6, "{single:?}");
        let rows = dc(&format!("{circuit}\n.dc V1 8 12 1"), "v(b),i(v1)");
        assert_eq!(rows.len(), 5);
        for row in rows {
            let b = row[1];
            assert!(b > row[0] - 1.5 && b < row[0], "{row:?}");
            assert!((row[2] + b / 1000. + power / b).abs() < 1e-8, "{row:?}");
        }
    }
}

#[test]
fn series_junctions_seed_an_isolated_midpoint_and_singular_load() {
    // Zero device GMIN isolates mid. With default GMIN and no bleeder
    // the unloaded solve instead puts both junctions at zero drop.
    for (options, bleeder, conductance) in [
        (".option gmin=0", "R1 b 0 1k", 1e-3),
        (".option gmin=0", "", 0.),
        ("", "", 0.),
    ] {
        let rows = dc(
            &format!(
                "{options}
V1 a 0 10
D1 a mid dm
D2 mid b dm
{bleeder}
B1 b 0 I=10/v(b)
.model dm d
.dc V1 8 12 1"
            ),
            "v(mid),v(b),i(v1)",
        );
        assert_eq!(rows.len(), 5);
        for row in rows {
            let (supply, mid, b, current) = (row[0], row[1], row[2], row[3]);
            // Equal drops on the conducting branch and full-load KCL.
            assert!((0.8..0.9).contains(&(supply - mid)), "{row:?}");
            assert!((supply - mid - (mid - b)).abs() < 1e-8, "{row:?}");
            assert!(
                (current + b * conductance + 10. / b).abs() < 1e-8,
                "{row:?}"
            );
        }
    }
}

#[test]
fn held_comparator_releases_to_either_clamp() {
    for gain in [2e3, 5e3, 1e5, 1e6] {
        for hint in [-5., 0.1, 5.] {
            let cards = format!(
                "e1 x 0 p 0 {gain}
rx x y 1k
d1 y c d
vc c 0 9.3
d2 e y d
ve e 0 -9.3
.model d d is=1e-14
e2 out 0 y 0 1
r1 out p 10k
r2 p 0 10k
.nodeset v(p)={hint}
.op"
            );
            let row = &dc(&cards, "v(out),v(p)")[0];
            assert!(
                row[0] * hint > 0. && row[0].abs() > 10. && row[0].abs() < 10.5,
                "{gain} {hint} {row:?}"
            );
            assert!((row[0] - 2. * row[1]).abs() < 1e-9, "{row:?}");
            if gain == 1e5 {
                assert!((row[0].abs() - 10.29527923).abs() < 1e-6);
            }
        }
    }
}

const SCHMITT: &str = ".model nch nmos level=1 vto=0.5 kp=200u lambda=0.02
.model pch pmos level=1 vto=-0.5 kp=80u lambda=0.02
.subckt schmitt in out vdd wn=4u wp=10u wfn=10u wfp=25u
m1 a in 0 0 nch w={wn} l=1u
m2 out in a 0 nch w={wn} l=1u
m3 vdd out a 0 nch w={wfn} l=1u
m4 b in vdd vdd pch w={wp} l=1u
m5 out in b vdd pch w={wp} l=1u
m6 0 out b vdd pch w={wfp} l=1u
.ends
vin in 0 0
x1 in o1 vdd schmitt";

#[test]
fn folds_are_local_to_the_flipping_stage() {
    let second = "x2 in o2 vdd schmitt wn=8u wfn=4u wfp=40u";
    for step in ["0.01", "0.05"] {
        let rows = dc(
            &format!("{SCHMITT}\nvdd vdd 0 5\n{second}\n.dc vin 0 5 {step}"),
            "v(o1),v(o2)",
        );
        for row in rows {
            // Single-stage folds fall between 3.42/3.43 and 2.56/2.57 V.
            assert_eq!(row[1] > 2.5, row[0] < 3.425, "{row:?}");
            assert_eq!(row[2] > 2.5, row[0] < 2.565, "{row:?}");
        }
    }
    let latch = "vdd2 vdd2 0 3.3
m7 q qb 0 0 nch w=1u l=1u
m8 q qb vdd2 vdd2 pch w=2u l=1u
m9 qb q 0 0 nch w=1u l=1u
m10 qb q vdd2 vdd2 pch w=2u l=1u";
    for (q, qb) in [(0., 3.3), (3.3, 0.)] {
        let rows = dc(&format!("{SCHMITT}\nvdd vdd 0 3.3\n{latch}\n.nodeset v(q)={q} v(qb)={qb}\n.dc vin 0 3.3 0.01"), "v(o1),v(q),v(qb)");
        assert!(rows.first().unwrap()[1] > 3. && rows.last().unwrap()[1] < 0.1);
        for row in rows {
            assert!(
                (row[2] - q).abs() < 1e-6 && (row[3] - qb).abs() < 1e-6,
                "{row:?}"
            );
        }
    }
}

#[test]
fn coarse_sweeps_stay_off_the_middle_schmitt_branch() {
    // At 1.2 V both rails are stable in the overlap of the two
    // input devices. The middle solution has negative orientation.
    for step in ["0.02", "0.05", "0.1"] {
        for (start, end, sign) in [("0", "1.2", ""), ("1.2", "0", "-")] {
            let rows = dc(
                &format!("{SCHMITT}\nvdd vdd 0 1.2\n.dc vin {start} {end} {sign}{step}"),
                "v(o1)",
            );
            for row in rows {
                let high = if sign.is_empty() {
                    row[0] < 0.7 - 1e-8
                } else {
                    row[0] < 0.5 + 1e-8
                };
                let rail = if high { 1.2 } else { 0. };
                assert!((row[1] - rail).abs() < 1e-4, "{sign}{step} {row:?}");
            }
        }
    }
}

#[test]
fn weak_cells_share_reverse_bias_in_unshunted_pv_strings() {
    use std::fmt::Write;
    for (cells, modules, rs) in [(2, 4, "0.1"), (2, 12, "0.1"), (4, 4, "0.01"), (3, 8, "0.1")] {
        let mut deck = String::from(".options gmin=0\n.subckt mod n p\n");
        let mut a = "n".to_owned();
        for k in 0..cells {
            let weak = k + 1 == cells;
            let b = if weak {
                "p".to_owned()
            } else {
                format!("m{k}")
            };
            let current = if weak { 7.9 } else { 8. };
            writeln!(
                deck,
                "I{k} {a} j{k} {current}\nD{k} j{k} {a} pv\nRS{k} j{k} {b} 5m"
            )
            .unwrap();
            a = b;
        }
        deck.push_str("DB n p byp\n.ends\n");
        let mut left = "0".to_owned();
        for m in 0..modules {
            let right = if m + 1 == modules {
                "out".to_owned()
            } else {
                format!("s{}", m + 1)
            };
            writeln!(deck, "X{m} {left} {right} mod").unwrap();
            left = right;
        }
        write!(
            deck,
            "RL out 0 0.05\n.model pv d is=1e-10 n=1.1\n.model byp d is=1e-14 rs={rs}\n.op"
        )
        .unwrap();
        let csv = run(&deck, &["op", "case.sp"], 0);
        let mut lines = csv.lines();
        let names = lines.next().unwrap();
        let row = lines.next().unwrap();
        let voltage = |name: &str| {
            let col = names.split(',').position(|n| n == name).unwrap();
            row.split(',').nth(col).unwrap().parse::<f64>().unwrap()
        };
        let out = voltage("v(out)");
        assert!((out - 7.9 * 0.05).abs() < 1e-9, "{out}");
        // Reconstruct the physical currents from the printed voltages.
        // Use kT/q at the CLI default junction temperature of 27 °C.
        let vt = 1.380649e-23 * 300.15 / 1.602176634e-19;
        let mut left = 0.;
        for m in 0..modules {
            let right = if m + 1 == modules {
                out
            } else {
                voltage(&format!("v(s{})", m + 1))
            };
            assert!(
                (right - out * (m + 1) as f64 / modules as f64).abs() < 1e-6,
                "{right}"
            );
            // The bypass diode is reverse biased. One substitution of
            // its series drop resolves its current to well below 1 fA.
            let bypass =
                |i: f64| 1e-14 * ((left - right - rs.parse::<f64>().unwrap() * i) / vt).exp_m1();
            let string = out / 0.05 - bypass(bypass(0.));
            let mut a = left;
            for k in 0..cells {
                let weak = k + 1 == cells;
                let j = voltage(&format!("v(x{m}.j{k})"));
                let b = if weak {
                    right
                } else {
                    voltage(&format!("v(x{m}.m{k})"))
                };
                let diode = 1e-10 * ((j - a) / (1.1 * vt)).exp_m1();
                let series = (j - b) / 0.005;
                let photo = if weak { 7.9 } else { 8. };
                assert!(
                    (photo - diode - series).abs() < 1e-12,
                    "cell {m}.{k}: {diode}, {series}"
                );
                assert!(
                    (series - string).abs() < 1e-12,
                    "cell {m}.{k}: {series}, {string}"
                );
                a = b;
            }
            left = right;
        }
    }
}

#[test]
fn common_rail_replicated_wires_keep_their_dc_and_ac_gain() {
    // #2288. Each 100 ohm wire has its own resolved 1 Gohm reference.
    let mut cards = String::from(".subckt net r n100\nRt r n0 1e9\n");
    for i in 1..=100 {
        cards.push_str(&format!("R{i} n{} n{i} 1\n", i - 1));
    }
    cards.push_str("Rload n100 0 1e9\n.ends\nV1 s 0 1 ac 1\nRs s r 1m\nX1 r o1 net\nX2 r o2 net\n");
    for load in ["1e14", "1e15"] {
        let weak = cards.replace("Rload n100 0 1e9", &format!("Rload n100 0 {load}"));
        run(
            &format!("{weak}.op"),
            &["dc", "case.sp", "--probe", "v(o1)"],
            4,
        );
    }
    // A strong reference on X1 cannot resolve X2 through the common rail.
    let wire = cards.split_once(".ends").unwrap().0;
    let weak_wire = wire
        .replace(".subckt net ", ".subckt weak ")
        .replace("Rload n100 0 1e9", "Rload n100 0 1e15");
    let mixed = cards.replace("X2 r o2 net", "X2 r o2 weak");
    run(
        &format!("{weak_wire}.ends\n{mixed}.op"),
        &["dc", "case.sp", "--probe", "v(o2)"],
        4,
    );
    for (command, analysis) in [
        ("dc", ".op"),
        ("ac", ".ac lin 1 1k 1k"),
        ("sim", ".tran 1n 10n"),
    ] {
        let output = run(
            &format!("{cards}{analysis}"),
            &[command, "case.sp", "--probe", "v(o1)"],
            0,
        );
        let expected = 1e9 / (2e9 + 100. + 2e-3);
        let mut count = 0;
        for row in output.lines().skip(1) {
            let gain: f64 = row
                .split(',')
                .nth(usize::from(command != "dc"))
                .unwrap()
                .parse()
                .unwrap();
            assert!((gain - expected).abs() < 1e-6, "{output}");
            count += 1;
        }
        assert!(count > 0);
    }
}

#[test]
fn isolated_secondary_differential_bias_is_reference_invariant() {
    // An isolated auxiliary supply and load share exactly one reference.
    for r in ["1", "10meg", "100meg", "1g"] {
        let cards = format!(
            "Vp pri 0 5\nRp pri 0 1k\nVs a ret 12\nRw a out 10\nRl out ret 990\nRref ret 0 {r}\n.op"
        );
        let rows = dc(&cards, "v(out),v(ret),i(Vs)");
        let v = &rows[0];
        assert!((v[0] - v[1] - 11.88).abs() < 1e-9);
        assert!((v[2] + 0.012).abs() < 1e-12);
    }
}

#[test]
fn mixed_mos_series_split_order_and_disconnected_load() {
    let mut reference = None;
    for split in [false, true] {
        for reverse in [false, true] {
            let mut cards = vec![
                "Vdd rail 0 1".to_owned(),
                ".model m nmos level=1 vto=0.3 kp=1n".into(),
                "M1 w0 w240 0 0 m w=1u l=1u".into(),
                "Rtop rail w0 2g".into(),
            ];
            for i in 1..=240 {
                if split && i == 120 {
                    cards.extend(["Ra w119 tap 0.5".into(), "Rb tap w120 0.5".into()]);
                } else {
                    cards.push(format!("R{i} w{} w{i} 1", i - 1));
                }
            }
            if reverse {
                cards.reverse();
            }
            for other in ["", "Vaux x 0 1\nRaux x y 1k\nRload y 0 1k"] {
                let row = dc(
                    &format!("{}\n{other}\n.op", cards.join("\n")),
                    "v(w0),v(w240)",
                );
                let v = row[0][0];
                assert!((v - row[0][1]).abs() < 1e-6);
                assert!((0.6..0.9).contains(&v));
                assert!((v - *reference.get_or_insert(v)).abs() < 1e-6);
            }
        }
    }
}
