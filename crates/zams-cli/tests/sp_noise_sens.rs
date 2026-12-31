//! Exercise the real deck loader and compare to independent, re-biased sweeps.
#[path = "support/wave_a.rs"]
mod wave_a;
use wave_a::{
    json::{parse, Json},
    Fixture,
};

const MATCHING: &str = include_str!("sp_noise_sens/matching.sp");
const AMPLIFIER: &str = include_str!("sp_noise_sens/amplifier.sp");

fn sweep(f: &Fixture, command: &str, flags: &[&str]) -> Json {
    parse(&f.full_report(&[&[command, "test.sp"][..], flags].concat()))
}

fn adjoint(f: &Fixture, command: &str, options: &[&str]) -> Json {
    let run = |threads| {
        let base = [command, "--sens", "test.sp", "--threads", threads];
        f.full_report(&[base.as_slice(), options].concat())
    };
    let full = run("1");
    for workers in ["4", "8"] {
        assert_eq!(full, run(workers));
    }
    let preview = |threads| {
        let base = [command, "--sens", "test.sp", "--threads", threads, "--json"];
        f.run(&[base.as_slice(), options].concat(), 0)
    };
    let report = preview("1");
    for workers in ["4", "8"] {
        assert_eq!(report, preview(workers));
    }
    let report = parse(&report);
    let result = parse(&full);
    assert_eq!(report["runs"].array().len(), result["runs"].array().len());
    for (preview, point) in report["runs"].array().iter().zip(result["runs"].array()) {
        assert_eq!(
            preview["table"]["total_rows"].number() as usize,
            point["table"]["rows"].array().len()
        );
    }
    result
}

// Ordinary CLI solves on both sides. No adjoint output enters the oracle.
fn perturbed(f: &Fixture, cmd: &str, key: &str, value: f64) -> (Json, Json, f64) {
    let h = value * 1e-5;
    let run = |x| sweep(f, cmd, &["--set", &format!("{key}={x:e}")]);
    (run(value + h), run(value - h), h)
}

fn near(actual: f64, expected: f64, tol: f64) {
    let error = ((actual - expected) / expected).abs();
    assert!(
        error <= tol,
        "{actual:e} != {expected:e}, relative error {error:e}"
    );
}

fn check_ranking(rows: &[Json], rank: usize, derivative: usize) {
    let mut previous = f64::INFINITY;
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.at(rank), (i + 1) as f64);
        let score = row.at(derivative).abs();
        assert!(score.is_finite() && score <= previous);
        previous = score;
    }
}

// Compare the entire table before parsing so even one differing bit in a
// round-tripped float (or a change in tie order) fails the test.
fn threaded_sweep(f: &Fixture, cmd: &str, flags: &[&str]) -> Json {
    let run = |threads: &str| {
        f.full_report(&[&[cmd, "test.sp", "--threads", threads][..], flags].concat())
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    parse(&one)
}

fn check_noise_slopes(deck: &str, kelvin: f64, axes: &[(&str, &str, f64)]) {
    let f = Fixture::new(deck);
    let table = threaded_sweep(&f, "noise", &["--sens"]);
    // These voltage drives have no 50-ohm source resistor. The external
    // reference contributes to the noise factor only, at circuit temperature.
    let reference = &table["summary"]["noise_reference"].array()[0];
    assert_eq!(reference["source_noise"].string(), "added");
    let source_psd = 4. * 1.380649e-23 * kelvin * 50.;
    let factor = |point: &Json| 1. + point.at(2) / source_psd;
    let nominal = sweep(&f, "noise", &[]);
    let grid = nominal.table()["rows"].array();
    assert_eq!(grid.len(), 5);
    for &(label, key, value) in axes {
        let (plus, minus, h) = perturbed(&f, "noise", key, value);
        let (plus, minus) = (plus.table()["rows"].array(), minus.table()["rows"].array());
        assert_eq!(plus.len(), grid.len());
        assert_eq!(minus.len(), plus.len());
        for ((a, b), point) in plus.iter().zip(minus).zip(grid) {
            assert_eq!(a.at(0), b.at(0));
            assert_eq!(a.at(0), point.at(0));
            let row = table.table()["rows"]
                .array()
                .iter()
                .find(|r| r.at(0) == a.at(0) && r.array()[4].string() == label)
                .unwrap_or_else(|| panic!("missing {label} at {} Hz", a.at(0)));
            near(row.at(1), point.at(1), 1e-9);
            near(row.at(2), 10. * factor(point).log10(), 1e-9);
            near(row.at(5), value, 1e-14);
            near(row.at(6), (a.at(1) - b.at(1)) / (2. * h), 1e-5);
            near(
                row.at(7),
                10. * (factor(a) / factor(b)).log10() / (2. * h),
                1e-5,
            );
        }
    }
}

#[test]
fn noise_sens_zero_ohm_jumper_uses_the_right_hand_thermal_slope() {
    let deck = "jumper
V1 a 0 AC 1
R1 a b 1k
RJ b o 0
R2 o 0 3k
.noise v(o) V1 lin 1 1k 1k";
    // At a short the other two generators' transfer derivatives cancel.
    // The jumper's own series voltage noise sees a gain of 3/4.
    for (card, slope) in [
        ("0", 4. * 1.380649e-23 * 300.15),
        ("0 temp=77 m=2", 4. * 1.380649e-23 * 350.15 / 2.),
    ] {
        let f = Fixture::new(&deck.replace("RJ b o 0", &format!("RJ b o {card}")));
        let table = sweep(&f, "noise", &["--sens"]);
        let row = table.table()["rows"]
            .array()
            .iter()
            .find(|r| r.array()[4].string() == "rj")
            .unwrap();
        assert_eq!(row.at(5), 0.);
        assert!((row.at(6) - slope * 9. / 16.).abs() < 1e-33);
        assert!(row.at(7).is_finite());
    }
    let cap = deck.replace("RJ b o 0", "Cd b o 1n rser={1-1} rpar=5k");
    let table = sweep(&Fixture::new(&cap), "noise", &["--sens"]);
    let literal = sweep(
        &Fixture::new(&cap.replace("{1-1}", "0")),
        "noise",
        &["--sens"],
    );
    near(
        table.table()["rows"].array()[0].at(1),
        literal.table()["rows"].array()[0].at(1),
        1e-12,
    );
}

#[test]
fn diode_noise_covers_depletion_and_diffusion_on_both_sides_of_the_knee() {
    let deck = "junction bandwidth
.param cj=1p pot=1 grading=0.5 transit=1n
V1 in 0 DC 0.2 AC 1
R1 in o 1k
D1 o 0 dm
.model dm d is=1e-14 rs=10 cjo={cj} vj={pot} m={grading}
.noise v(o) V1 lin 5 300meg 500meg";
    let axes = [
        ("d1.cjo", "cj", 1e-12),
        ("d1.vj", "pot", 1.),
        ("d1.m", "grading", 0.5),
        ("d1.tt", "transit", 1e-9),
    ];
    check_noise_slopes(deck, 300.15, &axes[..3]);
    check_noise_slopes(
        &deck
            .replace("0.2", "0.7")
            .replace("rs=10", "rs=10 tt={transit}"),
        300.15,
        &axes,
    );
}

#[test]
fn mos1_series_and_body_effect_noise_include_rebias_and_source_power() {
    check_noise_slopes(
        "body-biased amplifier
.param sr=500 dr=20 gam=.4
Vdd dd 0 3
Vg g 0 1.4 ac 1
Vb b 0 -1
Rd dd d 1k
C1 d 0 1p
M1 d g 0 b n w=20u l=1u
.model n nmos(level=1 vto=0.5 kp=100u lambda=.05 rs={sr} rd={dr} gamma={gam} tox=10n)
.noise v(d) Vg lin 5 1meg 300meg",
        300.15,
        &[
            ("m1.rs", "sr", 500.),
            ("m1.rd", "dr", 20.),
            ("m1.gamma", "gam", 0.4),
        ],
    );
}

#[test]
fn mos1_hot_pmos_gamma_includes_the_thermal_threshold_shift() {
    let deck = "body-biased PMOS with feedback
.temp 85
.param gam=.4
Vdd dd 0 3
Vg g 0 1.6 ac 1
Vb b 0 4
Rd d 0 1k
Rf d a 10k
Rg g a 500
M1 d a dd b p w=20u l=1u m=2
.model p pmos(level=1 vto=-0.5 kp=100u lambda=.05 gamma={gam} cox=3m)
.noise v(d) Vg lin 5 1meg 3g";
    // Exercise both the model's TNOM and the fixed 300.15 K reference
    // in the depletion charge law. Put the Meyer gate in triode.
    let cox = deck.replace("cox=3m", "cox=3m tnom=40");
    let meyer = deck
        .replace("cox=3m", "tox=10n tnom=40")
        .replace("1.6 ac", "0.5 ac");
    for model in [deck, &cox, &meyer] {
        check_noise_slopes(model, 358.15, &[("m1.gamma", "gam", 0.4)]);
        let f = Fixture::new(model);
        let zero = threaded_sweep(&f, "noise", &["--sens", "--set", "gam=0"]);
        let rows = zero.table()["rows"].array();
        assert!(!rows.is_empty());
        for row in rows {
            assert_ne!(row.array()[4].string(), "m1.gamma");
            assert!(row.at(6).is_finite() && row.at(7).is_finite());
        }
    }
}

#[test]
fn sp_current_controlled_voltage_source_has_only_a_gain_parameter() {
    let f = Fixture::new(
        "current-controlled output
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=50
H1 out 0 Vs 100
Vs in a 0
R1 a 0 50
.sp lin 5 100meg 200meg",
    );
    let table = threaded_sweep(&f, "sp", &["--sens"]);
    let rows = table.table()["rows"].array();
    assert_eq!(rows.len(), 5 * 4 * 3);
    for group in rows.as_chunks::<3>().0 {
        let mut names = group
            .iter()
            .map(|r| r.array()[6].string())
            .collect::<Vec<_>>();
        names.sort_unstable();
        assert_eq!(names, ["h1", "r1", "vs.dc"]);
        if group[0].array()[1].string() == "s21" {
            let h = group
                .iter()
                .find(|r| r.array()[6].string() == "h1")
                .unwrap();
            near(h.at(8), 1. / 50., 1e-14);
        }
    }
}

#[test]
fn sp_names_mos1_series_and_ranks_only_the_controlled_gain() {
    let deck = "buffered bias
P1 in 0 port=1 z0=50
P2 out 0 port=2 z0=50 dc=1
Vc ctl 0 0.7
E1 b 0 ctl 0 1
Rb b x 1k
C1 in x 1n
C2 x out 1n
D1 x 0 dm
M1 out ctl 0 0 nm w=20u l=1u
.model dm d is=1e-14 rs=5
.model nm nmos(level=1 vto=0.5 kp=100u rd=50 rs=30)
.sp lin 5 100meg 200meg";
    for rd in [true, false] {
        let f = Fixture::new(&deck.replace("rd=50", if rd { "rd=50" } else { "" }));
        let table = threaded_sweep(&f, "sp", &["--sens"]);
        let rows = table.table()["rows"].array();
        assert!(rows.iter().all(|r| !r.array()[6].string().contains('[')));
        for (name, value) in [("m1.rs", 30.), ("m1.rd", 50.), ("vc.dc", 0.7), ("e1", 1.)] {
            let matches = rows
                .iter()
                .filter(|r| r.array()[6].string() == name && r.at(7) == value);
            assert_eq!(matches.count(), if name == "m1.rd" && !rd { 0 } else { 20 });
        }
    }
    let f = Fixture::new(deck);
    let top = sweep(&f, "sp", &["--sens", "--top-k", "6"]);
    assert!(top.table()["rows"]
        .array()
        .iter()
        .any(|r| r.array()[1].string() == "s21"
            && r.at(0) == 1e8
            && r.at(5) == 6.
            && r.array()[6].string() == "e1"));
}

#[test]
fn noise_groups_keep_literal_rser_and_inductor_loss_in_the_same_cell() {
    for (instance, path) in [
        ("X1 out load", "x1"),
        (".subckt wrap p\nX2 p load\n.ends\nX1 out wrap", "x1.x2"),
    ] {
        let f = Fixture::new(&format!(
            "two equal noise sources
I1 0 out ac 1
.subckt load p
Rser p q 4
Ld q 0 3n rser=4
.ends
{instance}
.noise v(out) I1 lin 5 1meg 100meg"
        ));
        for (mode, expected) in [("subckt", "load"), ("instance", path)] {
            let table = threaded_sweep(&f, "noise", &["--group-by", mode]);
            let rows = table.table()["rows"].array();
            assert_eq!(rows.len(), 5, "{mode} {path}: {rows:?}");
            for row in rows {
                assert_eq!(row.array()[4].string(), expected);
                near(row.at(5), 4. * 1.380649e-23 * 300.15 * 8., 1e-14);
                assert_eq!(row.at(6), 0.);
            }
        }
    }
}

#[test]
fn noise_groups_keep_parallel_losses_with_repeated_owners_on_shared_pins() {
    let f = Fixture::new(
        "identical shunts
I1 0 out ac 1
.subckt load p
Rpar p 0 4
Cd p 0 1n rpar=4 cpar=1n
.ends
X1 out load
X2 out load
.noise v(out) I1 lin 5 1meg 100meg",
    );
    for (flags, labels) in [
        (
            ["--top-k", "4"],
            &["x1.cd.rpar", "x1.rpar", "x2.cd.rpar", "x2.rpar"][..],
        ),
        (["--group-by", "instance"], &["x1", "x2"]),
        (["--group-by", "subckt"], &["load"]),
    ] {
        let table = threaded_sweep(&f, "noise", &flags);
        let rows = table.table()["rows"].array();
        assert_eq!(rows.len(), 5 * labels.len());
        for group in rows.chunks_exact(labels.len()) {
            let mut names = group
                .iter()
                .map(|r| r.array()[4].string())
                .collect::<Vec<_>>();
            names.sort_unstable();
            assert_eq!(names, labels);
            for row in group {
                near(row.at(5), row.at(1) / labels.len() as f64, 1e-14);
            }
        }
    }
}

#[test]
fn series_losses_keep_their_flattened_owner_across_edits_and_analyses() {
    let deck = "lossy input
V1 in 0 dc 0 ac 1 rser=3
Rs in a 50
Lg a g 8n rser=9
Cg g 0 0.4p rser=5 rpar=10k cpar=0.1p
.subckt load p
Ld p 0 3n rser=4
Cp p 0 0.1p rpar=2k cpar=0.1p
.ends
G1 0 o g 0 20m
X1 o load
.noise v(o) V1 lin 5 2g 2.4g";
    for extra in ["", "R__lt_2 in 0 1k\nRp__lt_3 in 0 2k\n"] {
        let deck = deck.replace("Rs in", &format!("{extra}Rs in"));
        let f = Fixture::new(&deck);
        let ports = if extra.is_empty() {
            Fixture::new(&deck.replace("V1 in 0", "P1 p 0 port=1\nP2 o 0 port=2\nV1 in p"))
        } else {
            // A voltage-source port is bound outside the primitive list.
            Fixture::new(&deck.replace("rser=3", "portnum 1 z0 50 rser=3\nP2 o 0 port=2"))
        };
        for (table, column, count) in [
            (threaded_sweep(&f, "noise", &["--top-k", "10"]), 4, 5),
            (threaded_sweep(&f, "noise", &["--sens"]), 4, 5),
            (
                threaded_sweep(&f, "sens", &["--probe", "v(o)", "--start", "2.4g"]),
                1,
                1,
            ),
            (
                threaded_sweep(&ports, "sp", &["--start", "2.4g", "--sens"]),
                6,
                4,
            ),
        ] {
            let rows = table.table()["rows"].array();
            let matches = |name: &str| {
                rows.iter()
                    .filter(|r| r.array()[column].string() == name)
                    .count()
            };
            for name in [
                "lg.rser",
                "cg.rser",
                "cg.rpar",
                "v1.rser",
                "x1.ld.rser",
                "x1.cp.rpar",
            ] {
                assert_eq!(matches(name), count, "{name} in {rows:?}");
            }
            assert_eq!(matches("r__lt_2"), if extra.is_empty() { 0 } else { count });
            assert_eq!(
                matches("rp__lt_3"),
                if extra.is_empty() { 0 } else { count }
            );
        }
    }
}

#[test]
fn ranked_and_grouped_wires_share_the_periodic_noise_labels() {
    let f = Fixture::new(
        "divider
Vin in 0 dc 1 ac 1
R1 in out 1k
R2 out 0 1k
.noise v(out) Vin lin 5 1k 5k",
    );
    for (file, network) in [
        (
            "w.dspf",
            "*|DSPF 1.3
*|NET out 0
*|I (R1:2 R1 2 B 0 0 0)
*|I (R2:1 R2 1 B 0 0 0)
Ra R1:2 out 100
Rb out R2:1 300",
        ),
        (
            "w.spef",
            "*SPEF \"IEEE 1481-1998\"
*DESIGN \"divider\"
*DIVIDER /
*DELIMITER :
*R_UNIT 1 OHM
*C_UNIT 1 PF
*D_NET out 0
*CONN
*I R1:2 B
*I R2:1 B
*RES
1 R1:2 out 100
2 out R2:1 300
*END",
        ),
    ] {
        std::fs::write(f.0.join(file), network).unwrap();
        for [option, arg] in [["--top-k", "5"], ["--group-by", "instance"]] {
            let table = threaded_sweep(&f, "noise", &["--parasitics", file, option, arg]);
            let rows = table.table()["rows"].array();
            assert_eq!(rows.len(), 20);
            for group in rows.as_chunks::<4>().0 {
                assert_eq!(group[2].array()[4].string(), "parasitic.R1(out/r2:1)");
                assert_eq!(group[3].array()[4].string(), "parasitic.R0(r1:2/out)");
                near(group[2].at(5), 0.3 * group[1].at(5), 1e-13);
                near(group[3].at(5), 0.1 * group[0].at(5), 1e-13);
            }
        }
    }
}

#[test]
fn s11_and_s21_match_complex_and_magnitude_differences() {
    let f = Fixture::new(MATCHING);
    let report = adjoint(&f, "sp", &[]);
    let nominal = sweep(&f, "sp", &[]);
    let rows = report.table()["rows"].array();
    let grid = nominal.table()["rows"].array();
    assert_eq!(grid.len(), 5);
    let n = rows.len() / (grid.len() * 4);
    assert!(n >= 15);
    assert_eq!(rows.len(), grid.len() * 4 * n);
    for (group, chunk) in rows.chunks_exact(n).enumerate() {
        check_ranking(chunk, 5, 10);
        let ordinary = &grid[group / 4];
        let entry = group % 4;
        for row in chunk {
            assert_eq!(row.at(0), ordinary.at(0));
            assert_eq!(row.array()[1].string(), ["s11", "s12", "s21", "s22"][entry]);
            let (re, im) = (ordinary.at(1 + 2 * entry), ordinary.at(2 + 2 * entry));
            near(row.at(2), re, 1e-9);
            near(row.at(3), im, 1e-9);
            near(row.at(4), re.hypot(im), 1e-9);
        }
    }
    for (label, key, value) in [
        ("rd", "rch", 135.),
        ("lg", "lgval", 6e-9),
        ("ci", "cinval", 3.3e-12),
        ("m1.w", "wid", 210e-6),
        ("m1.l", "len", 0.25e-6),
    ] {
        let (plus, minus, h) = perturbed(&f, "sp", key, value);
        for (i, (a, b)) in plus.table()["rows"]
            .array()
            .iter()
            .zip(minus.table()["rows"].array())
            .enumerate()
        {
            for entry in [0, 2] {
                let start = (4 * i + entry) * n;
                let row = rows[start..start + n]
                    .iter()
                    .find(|row| row.array()[6].string() == label)
                    .unwrap();
                near(row.at(7), value, 1e-14);
                let j = 1 + 2 * entry;
                let magnitude = |x: &Json| x.at(j).hypot(x.at(j + 1));
                near(row.at(8), (a.at(j) - b.at(j)) / (2. * h), 1e-4);
                near(row.at(9), (a.at(j + 1) - b.at(j + 1)) / (2. * h), 1e-4);
                near(row.at(10), (magnitude(a) - magnitude(b)) / (2. * h), 1e-4);
            }
        }
    }
}

#[test]
fn noise_figure_and_output_psd_match_rebiased_amplifier() {
    let f = Fixture::new(AMPLIFIER);
    let report = adjoint(&f, "noise", &["--rs", "Rs"]);
    let nominal = sweep(&f, "noise", &[]);
    let rows = report.table()["rows"].array();
    let grid = nominal.table()["rows"].array();
    assert_eq!(grid.len(), 5);
    let n = rows.len() / grid.len();
    assert!(n >= 12);
    assert_eq!(rows.len(), grid.len() * n);
    // The independent noise command supplies input PSD for a voltage drive.
    let nf = |x: &Json, r: f64| 10. * (x.at(2) / (4. * 1.380649e-23 * 300.15 * r)).log10();
    for (chunk, ordinary) in rows.chunks_exact(n).zip(grid) {
        check_ranking(chunk, 3, 7);
        for row in chunk {
            assert_eq!(row.at(0), ordinary.at(0));
            near(row.at(1), ordinary.at(1), 1e-9);
            near(row.at(2), nf(ordinary, 50.), 1e-9);
        }
    }
    for (label, key, value) in [
        ("rs", "rsrc", 50.),
        ("rload", "rch", 1200.),
        ("cin", "cinval", 3e-12),
        ("ldeg", "ldval", 15e-9),
        ("m1.w", "wid", 55e-6),
        ("m1.l", "len", 0.5e-6),
    ] {
        let (plus, minus, h) = perturbed(&f, "noise", key, value);
        let dr = if label == "rs" { h } else { 0. };
        for ((a, b), chunk) in plus.table()["rows"]
            .array()
            .iter()
            .zip(minus.table()["rows"].array())
            .zip(rows.chunks_exact(n))
        {
            let row = chunk
                .iter()
                .find(|row| row.array()[4].string() == label)
                .unwrap();
            near(row.at(5), value, 1e-14);
            near(row.at(6), (a.at(1) - b.at(1)) / (2. * h), 1e-4);
            near(
                row.at(7),
                (nf(a, 50. + dr) - nf(b, 50. - dr)) / (2. * h),
                1e-4,
            );
        }
    }
}

#[test]
fn ordinary_voltage_source_adds_reference_noise_only_to_the_noise_factor() {
    for r in [10., 100.] {
        let deck = format!(
            "series loss
.temp 16.85
V1 in 0 DC 0 AC 1
R1 in out {r}
R2 out 0 1meg
.noise v(out) V1 lin 5 1k 5k"
        );
        let f = Fixture::new(&deck);
        let run = |threads, options: &[&str]| {
            let base = ["noise", "test.sp", "--sens", "--threads", threads];
            f.full_report(&[base.as_slice(), options].concat())
        };
        let serial = run("1", &[]);
        assert_eq!(serial, run("4", &[]));
        assert_eq!(serial, run("4", &["--rs", "50"]));
        // The load's current noise adds 4 k T R1²/R2 referred to the input.
        let rin = r + r * r / 1e6;
        let nf = 10. * (1_f64 + rin / 50.).log10();
        let slope = (10. / std::f64::consts::LN_10) * (1. + 2. * r / 1e6) / (50. + rin);
        let result = parse(&serial);
        for row in result.table()["rows"].array() {
            near(
                row.at(1),
                4. * 1.380649e-23 * 290. * r / (1. + r / 1e6),
                1e-12,
            );
            near(row.at(2), nf, 1e-12);
            if row.array()[4].string() == "r1" {
                near(row.at(7), slope, 1e-12);
            }
        }
        let explicit = Fixture::new(&deck.replace("R1 in", "Rfeed in s 50\nR1 s"));
        let total = r + 50.;
        let expected = 10. * ((total + total * total / 1e6) / 50.).log10();
        for flags in [&["--sens"][..], &["--sens", "--rs", "Rfeed"]] {
            near(
                sweep(&explicit, "noise", flags).table()["rows"].array()[0].at(2),
                expected,
                1e-12,
            );
        }
    }
}

#[test]
fn noise_adjoint_counts_balanced_and_shunt_loaded_source_resistance_once() {
    for (drive, output) in [
        ("V1 p n AC 1\nRs1 p g 25\nRs2 h n 25\nGcm h 0 h 0 1m", "g,h"),
        ("V1 in 0 AC 1\nCpad in 0 1p\nRs in g 50", "g"),
        ("V1 0 in AC 1\nRpad 0 in 1k\nRs g in 50", "g"),
    ] {
        let f = Fixture::new(&format!(
            "physical source resistance\n{drive}\n.noise v({output}) V1 lin 5 1k 5k"
        ));
        let result = adjoint(&f, "noise", &[]);
        let reference = &result["summary"]["noise_reference"].array()[0];
        assert_eq!(reference["source_noise"].string(), "in_deck");
        let rows = result.table()["rows"].array();
        assert!(!rows.is_empty());
        for row in rows {
            near(row.at(1), 4. * 1.380649e-23 * 300.15 * 50., 1e-12);
            assert!(row.at(2).abs() < 1e-12, "{row:?}");
            if row.array()[4].string().starts_with("rs") {
                near(row.at(7), 10. / (std::f64::consts::LN_10 * 50.), 1e-12);
            }
        }
    }
}

#[test]
fn noise_adjoint_adds_reference_for_a_named_noiseless_resistor() {
    let f = Fixture::new(
        "silent reference
V1 in 0 AC 1
Rs in out 50 noisy=0
.noise v(out) V1 lin 3 1k 3k",
    );
    for flags in [&[][..], &["--rs", "Rs"]] {
        let result = adjoint(&f, "noise", flags);
        let reference = &result["summary"]["noise_reference"].array()[0];
        assert_eq!(reference["source_noise"].string(), "added");
        for row in result.table()["rows"].array() {
            assert_eq!([row.at(1), row.at(2), row.at(6), row.at(7)], [0.; 4]);
        }
    }
}

#[test]
fn noise_adjoint_keeps_a_sensed_shunt_in_the_circuit() {
    let f = Fixture::new(
        "sensed input current
V1 in 0 AC 1
Cpad in 0 1p
Rs in g 50
Fmirror sense 0 V1 1
Rload sense 0 1k
.noise v(g) V1 lin 1 1k 1k",
    );
    let result = sweep(&f, "noise", &["--sens"]);
    let reference = &result["summary"]["noise_reference"].array()[0];
    assert_eq!(reference["source_noise"].string(), "added");
}

#[test]
fn ordinary_source_with_rf_load_counts_the_source_resistor_once() {
    for (drive, source, sign) in [
        ("Vin in 0 ac 1\nRs in out 50", "Vin", 1.),
        ("Iin 0 out ac 1\nRs out 0 50", "Iin", -1.),
    ] {
        let f = Fixture::new(&format!(
            "explicit source resistor\n.temp 27\n{drive}\nP2 out 0 z0=50\n.noise v(out) {source} lin 1 1meg 1meg"
        ));
        // The input PSD is 4 k T Rs for Vin and 4 k T / Rs for Iin.
        // Tracking Rs cancels that slope. The load affects only the total PSD.
        let slope = sign * 10. / std::f64::consts::LN_10 / 50.;
        for (flags, derivative) in [
            (&["--sens"][..], slope),
            (&["--sens", "--rs", "50"], slope),
            (&["--sens", "--rs", "Rs"], 0.),
        ] {
            let result = sweep(&f, "noise", flags);
            let rows = result.table()["rows"].array();
            assert!(rows.iter().any(|r| r.array()[4].string() == "rs"));
            for row in rows {
                let expected = if row.array()[4].string() == "rs" {
                    derivative
                } else {
                    0.
                };
                assert_eq!(row.at(2), 0.);
                assert_eq!(row.at(7), expected);
                near(row.at(1), 1.380649e-23 * (300.15 + 290.) * 50., 1e-13);
            }
        }
    }
}

#[test]
fn rf_noise_sensitivity_tracks_source_impedance_and_separates_load_noise() {
    let f = Fixture::new(
        "series loss
.param z=75
.temp 80
P1 a 0 z0={z} noisetemp_k=77
R1 a b 45
P2 b 0 z0=50 noisetemp_k=350
.noise v(b) P1 lin 1 1meg 1meg
.sp lin 1 1meg 1meg 1",
    );
    let result = sweep(&f, "noise", &["--sens"]);
    let row = result.table()["rows"]
        .array()
        .iter()
        .find(|row| row.array()[4].string() == "p1.z0")
        .unwrap();
    let (a, b, step) = perturbed(&f, "noise", "z", 75.);
    near(
        row.at(6),
        (a.table()["rows"].array()[0].at(1) - b.table()["rows"].array()[0].at(1)) / (2. * step),
        1e-7,
    );
    let excess = (273.15 + 80.) * 45. / (290. * 75.);
    near(row.at(2), 10. * (1_f64 + excess).log10(), 1e-13);
    near(
        row.at(2),
        sweep(&f, "sp", &[]).table()["rows"].array()[0].at(9),
        1e-13,
    );
    near(
        row.at(7),
        -10. * excess / (std::f64::consts::LN_10 * 75. * (1. + excess)),
        1e-13,
    );
    for reference in ["75", "P1"] {
        let result = sweep(&f, "noise", &["--sens", "--rs", reference]);
        near(result.table()["rows"].array()[0].at(2), row.at(2), 1e-13);
    }

    let lossless =
        Fixture::new("through\nP1 x 0 noise=off\nP2 x 0 noise=off\n.noise v(x) P1 lin 3 1k 3k");
    for row in sweep(&lossless, "noise", &["--sens"]).table()["rows"].array() {
        assert_eq!([row.at(1), row.at(2), row.at(6), row.at(7)], [0.; 4]);
    }
}

#[test]
fn named_port_reference_selects_the_source_for_a_separate_norton_drive() {
    let f = Fixture::new(
        "Norton drive with source port
Iin 0 in ac 1
P1 in 0 z0=50 noisetemp_k=77
R1 in out 50 temp=16.85
P2 out 0 z0=50
.noise v(0,out) Iin lin 1 1meg 1meg",
    );
    let result = sweep(&f, "noise", &["--sens", "--rs", "P1"]);
    for row in result.table()["rows"].array() {
        near(row.at(2), 10. * 2_f64.log10(), 1e-13);
    }
}

#[test]
fn norton_drive_distinguishes_fixed_and_tracking_noise_reference() {
    let f = Fixture::new(
        "* Norton source\nIin 0 in dc 0 ac 2\nRs in 0 75\n.noise v(in) Iin lin 1 1g 1g\n",
    );
    let fixed = sweep(&f, "noise", &["--sens"]);
    let tracked = sweep(&f, "noise", &["--sens", "--rs", "Rs"]);
    let resistor = |doc: &Json| {
        doc.table()["rows"]
            .array()
            .iter()
            .position(|r| r.array()[4].string() == "rs")
            .unwrap()
    };
    let row = &fixed.table()["rows"].array()[resistor(&fixed)];
    // The 75-ohm shunt is DUT noise relative to the fixed 50-ohm input.
    near(row.at(2), 10. * (1. + 50_f64 / 75.).log10(), 1e-12);
    near(row.at(6), 4. * 1.380649e-23 * 300.15, 1e-12);
    near(
        row.at(7),
        -10. * 50. / (std::f64::consts::LN_10 * 75. * 125.),
        1e-12,
    );
    let row = &tracked.table()["rows"].array()[resistor(&tracked)];
    assert!(row.at(2).abs() < 1e-12 && row.at(7).abs() < 1e-12);
}

#[test]
fn exact_match_keeps_complex_derivative_and_marks_undefined_magnitude() {
    let f = Fixture::new("* Exact match\nP1 p 0 port=1 z0=1\nRsh p 0 1\n.sp lin 1 1g 1g\n");
    assert_eq!(
        f.run(&["sp", "test.sp"], 0),
        "frequency_hz,s11_re,s11_im\n1000000000,0,0\n"
    );
    let report = sweep(&f, "sp", &["--sens"]);
    let row = &report.table()["rows"].array()[0];
    assert_eq!(row.at(4), 0.);
    assert_eq!(row.at(8), 0.5);
    assert_eq!(row.at(9), 0.);
    assert!(matches!(row.array()[10], Json::Null));
    assert!(f
        .run(&["sp", "test.sp", "--sens"], 0)
        .ends_with(",0.5,0,\n"));
}

#[test]
fn csv_ranks_and_frequency_overrides_apply_per_entry_and_deck_point() {
    for (cmd, deck, entries, heading) in [
        (
            "sp",
            MATCHING,
            4,
            "frequency_hz,entry,s_re,s_im,s_mag,rank,parameter,nominal,d_s_re,d_s_im,d_s_mag",
        ),
        (
            "noise",
            AMPLIFIER,
            1,
            "frequency_hz,output_psd,nf_db,rank,parameter,nominal,d_output_psd,d_nf_db",
        ),
    ] {
        let f = Fixture::new(deck);
        let text = f.run(
            &[cmd, "test.sp", "--sens", "--start", "2g", "--top-k", "2"],
            0,
        );
        assert_eq!(text.lines().next(), Some(heading));
        assert_eq!(text.lines().count(), 1 + entries * 2);
        let stepped = adjoint(
            &f,
            cmd,
            &["--top-k", "1", "--start", "2g", "--set", "rch=120,150"],
        );
        let rows: Vec<_> = stepped["runs"]
            .array()
            .iter()
            .flat_map(|r| r["table"]["rows"].array())
            .collect();
        assert_eq!(rows.len(), 2 * entries);
        for (i, row) in rows.iter().enumerate() {
            assert_eq!(row.at(0), if i < entries { 120. } else { 150. });
            assert_eq!(row.at(1), 2e9);
            assert_eq!(row.at(if cmd == "sp" { 6 } else { 4 }), 1.);
        }
    }
}

fn reject(f: &Fixture, cmd: &str, flags: &[&str], code: i32, reason: &str) {
    let report = f.run(&[&[cmd, "test.sp", "--json"][..], flags].concat(), code);
    let doc = parse(&report);
    assert_eq!(doc["exit_code"].number(), code as f64);
    assert!(doc["runs"].array().is_empty(), "{report}");
    assert!(report.contains(reason), "{report}");
}

#[test]
fn incompatible_modes_fail_before_publishing_results() {
    let f = Fixture::new(MATCHING);
    for (cmd, flags, reason) in [
        ("sp", &["--sens", "--mixed-mode"][..], "--mixed-mode"),
        ("sp", &["--sens", "--touchstone", "bad.s2p"], "--touchstone"),
        ("sp", &["--top-k", "2"], "requires --sens"),
        ("sp", &["--sens", "--sens"], "repeated option"),
        ("noise", &["--sens", "--group-by", "net"], "--group-by"),
        ("noise", &["--sens", "--modal-cert"], "--modal-cert"),
        ("noise", &["--sens", "--tdnoise"], "--sens"),
        ("noise", &["--sens", "--raw-out", "bad.raw"], "--raw-out"),
        ("noise", &["--rs", "50"], "requires --sens"),
    ] {
        reject(&f, cmd, flags, 2, reason);
    }
    assert!(!f.0.join("bad.s2p").exists() && !f.0.join("bad.raw").exists());
}

#[test]
fn invalid_decks_and_undefined_noise_figure_fail_closed() {
    let f = Fixture::new(AMPLIFIER);
    reject(
        &f,
        "noise",
        &["--sens", "--rs", "0"],
        3,
        "positive source resistance",
    );
    reject(
        &f,
        "noise",
        &["--sens", "--rs", "Missing"],
        4,
        "unknown noise reference resistor",
    );
    reject(
        &f,
        "noise",
        &["--sens", "--probe", "v(out,out)"],
        4,
        "distinct",
    );
    reject(
        &f,
        "sp",
        &["--sens", "--start", "1g"],
        3,
        "at least one RF port",
    );
    let f = Fixture::new(
        "* Isolated output\nVin in 0 ac 1\nR1 out 0 50\n.noise v(out) Vin lin 1 1g 1g\n",
    );
    reject(&f, "noise", &["--sens"], 4, "transfer gain");
    let f = Fixture::new(&MATCHING.replace("W={wid}", "M=2 W={wid}"));
    reject(&f, "sp", &["--sens"], 4, "multiplier");
}

#[test]
fn three_ports_preserve_number_order_and_stable_sensitivity_ties() {
    // Identical parallel branches give equal slopes for every ordered wave.
    let f = Fixture::new(
        "* Three port tap
P3 c 0 port=3 z0=75
P1 a 0 port=1 z0=50
P2 b 0 port=2 z0=60
Rfirst a b 30
Rsecond a b 30
Rtap b c 90
Cload c 0 1p
.sp lin 23 200meg 2g
",
    );
    let report = adjoint(&f, "sp", &[]);
    let nominal = sweep(&f, "sp", &[]);
    let rows = report.table()["rows"].array();
    assert_eq!(rows.len(), 23 * 9 * 4);
    for (group, chunk) in rows.as_chunks::<4>().0.iter().enumerate() {
        let entry = group % 9;
        let ordinary = &nominal.table()["rows"].array()[group / 9];
        let name = format!("s{}{}", entry / 3 + 1, entry % 3 + 1);
        assert_eq!(chunk[0].array()[1].string(), name);
        assert!((chunk[0].at(2) - ordinary.at(1 + 2 * entry)).abs() < 1e-12);
        assert!((chunk[0].at(3) - ordinary.at(2 + 2 * entry)).abs() < 1e-12);
        let position = |label| {
            chunk
                .iter()
                .position(|row| row.array()[6].string() == label)
                .unwrap()
        };
        let first = position("rfirst");
        let second = position("rsecond");
        assert!(first < second);
        assert_eq!(chunk[first].at(10), chunk[second].at(10));
    }
}

#[test]
fn issue_1366_noise_adjoint_refuses_unaccounted_passive_noise() {
    for (device, code) in [
        ("Y1 a 0 b 0 nport file=\"pad.s2p\"", "NPORT_UNSUPPORTED"),
        (
            "W1 a 0 b 0 N=1 L=1 RLGCMODEL=wm\n.model wm W MODELTYPE=RLGC N=1 LO=250n CO=100p RO=70 GO=0",
            "TLINE_UNSUPPORTED",
        ),
    ] {
        let f = Fixture::new(&format!(
            "passive pad\nV1 in 0 DC 0 AC 1\nR1 in a 50\n{device}\nR2 b 0 50 noisy=0\n.noise v(b) V1 lin 1 100meg 100meg\n.end"
        ));
        std::fs::write(
            f.0.join("pad.s2p"),
            include_str!("../../../tests/fixtures/issues/933/pad.s2p"),
        )
        .unwrap();
        let psd = sweep(&f, "noise", &[]).table()["rows"].array()[0].at(1);
        assert!((2.05e-19..2.08e-19).contains(&psd), "{psd}");
        let report = f.run(&["noise", "test.sp", "--sens", "--rs", "R1", "--json"], 3);
        assert!(report.contains(code) && report.contains("analysis=noise-sens"), "{report}");
    }
}
