//! Exercise the real SPICE/SPEF reader, wire report and machine envelope.
#[path = "support/variation.rs"]
mod support;

use std::{fmt::Write, fs};
use support::{
    json::{parse, Json},
    Fixture,
};

const SIDE: usize = 9;
const N: usize = SIDE * SIDE;
const WIRE: &[&str] = &[
    "emir",
    "--netlist",
    "test.sp",
    "--spef",
    "grid.spef",
    "--pad",
    "north",
    "--ground",
    "ret",
    "--limits",
    "metal.toml",
    "--rth-wire",
    "30",
    "--json",
];

fn load_ua(i: usize) -> usize {
    1000 + (i * 341) % 1103
}

#[test]
fn milliohm_via_tracks_load_despite_common_mode_ripple() {
    for (load, method, expected, exit) in [
        ("I2 b 0 1m", "", [1e-3; 3], 0),
        ("", "", [0.; 3], 0),
        ("I2 b 0 1m", ".options method=trbdf2", [1e-3; 3], 0),
        (
            "I2 b 0 pwl(0 0 10n 4m)",
            "",
            [2e-3, 4e-3 / 3_f64.sqrt(), 4e-3],
            1,
        ),
    ] {
        let f = Fixture::new(&format!(
            "Via\nVpad vdd 0 1\nI1 a 0 sin(3m 2m 2.63g)\n{load}\n.tran 20p 10n\n{method}\n.end\n"
        ));
        fs::write(
            f.0.join("via.spef"),
            "*SPEF
*R_UNIT 1 OHM
*C_UNIT 1 PF
*D_NET vdd 0
*CAP
1 a 3.67
*RES
1 vdd a 2 W=10u layer=M1
4 a b 0.001 W=1u layer=M1
*END\n",
        )
        .unwrap();
        fs::write(
            f.0.join("metal.toml"),
            "[M1]\navg=\"3 mA/um\"\nrms=\"3 mA/um\"\npeak=\"3 mA/um\"\n",
        )
        .unwrap();
        let run = |n: &str| {
            f.run(
                &[
                    "emir",
                    "--netlist",
                    "test.sp",
                    "--spef",
                    "via.spef",
                    "--pad",
                    "vdd",
                    "--limits",
                    "metal.toml",
                    "--threads",
                    n,
                    "--json",
                ],
                exit,
            )
            .replacen(&format!(r#""threads":{n}"#), r#""threads":1"#, 1)
        };
        let baseline = run("1");
        for n in ["4", "8"] {
            assert_eq!(baseline, run(n));
        }
        let report = parse(&baseline);
        assert!(matches!(report["summary"]["time_resolved"], Json::True));
        let via = &report["summary"]["segments"].array()[1];
        assert_eq!(via["segment_id"].string(), "4");
        // There is no storage at b. KCL fixes all three moments to the load.
        for (key, want) in ["i_avg_a", "i_rms_a", "i_peak_a"].into_iter().zip(expected) {
            assert!((via[key].number() - want).abs() < 1e-11, "{baseline}");
        }
    }
}

#[test]
fn emir_uses_nominal_spice_draws_for_wire_and_assertion() {
    let deck = "rail
.param drive=1
V1 vdd 0 {drive}
Iload load 0 1m
Rload load 0 1meg
.tran 1n 10n
.assert v(load) min=0.98
.end";
    let f = Fixture::new(deck);
    fs::write(
        f.0.join("grid.spef"),
        "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd 0\n*RES\n1 vdd load 10 W=1u L=10u layer=M1\n*END\n",
    ).unwrap();
    fs::write(
        f.0.join("metal.toml"),
        "[M1]\navg=\"100 mA/um\"\nrms=\"100 mA/um\"\npeak=\"100 mA/um\"\n",
    )
    .unwrap();
    let run = |n: &str| {
        f.run(
            &[
                "emir",
                "--netlist",
                "test.sp",
                "--spef",
                "grid.spef",
                "--pad",
                "vdd",
                "--limits",
                "metal.toml",
                "--threads",
                n,
                "--json",
            ],
            0,
        )
        .replacen(&format!(r#""threads":{n}"#), r#""threads":1"#, 1)
    };
    let nominal = run("1");
    let varied = deck
        .replace("drive=1", "drive=agauss(1,0.1,1)")
        .replace("0 1m\n", "0 {AGAUSS(1m,0.1m)}\n");
    fs::write(f.0.join("test.sp"), varied).unwrap();
    for n in ["1", "4", "8"] {
        assert_eq!(nominal, run(n));
    }
}

#[test]
fn passing_wires_cannot_override_a_deck_assertion() {
    let deck = "rail\nV1 vdd 0 1\nIload load 0 1m\nRload load 0 1meg\n.tran 1n 10n\n.assert v(load) max=0.5\n.end\n";
    let f = Fixture::new(deck);
    fs::write(
        f.0.join("grid.spef"),
        "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd 0\n*RES\n1 vdd load 10 W=1u L=10u layer=M1\n*END\n",
    ).unwrap();
    fs::write(
        f.0.join("metal.toml"),
        "[M1]\navg=\"100 mA/um\"\nrms=\"100 mA/um\"\npeak=\"100 mA/um\"\n",
    )
    .unwrap();
    let mut args = vec![
        "emir",
        "--netlist",
        "test.sp",
        "--parasitics",
        "grid.spef",
        "--json",
    ];
    args.extend(["--pad", "vdd", "--limits", "metal.toml"]);
    for (limit, code, status) in [("0.5", 1, "FAIL"), ("1.1", 0, "PASS")] {
        fs::write(f.0.join("test.sp"), deck.replace("0.5", limit)).unwrap();
        let report = parse(&f.run(&args, code));
        assert_eq!(report["status"].string(), status);
        assert_eq!(
            report["summary"]["segments"].array()[0]["status"].string(),
            "PASS"
        );
        let check = report["checks"]
            .array()
            .iter()
            .find(|c| c["kind"].string() == "assert")
            .unwrap();
        assert_eq!(check["status"].string(), status);
        close(check["value"].number(), 0.99 / 1.00001);
    }
}

fn mesh() -> (Fixture, Vec<(usize, usize)>) {
    // More than 64 free nodes so AMG actually coarsens. Reverse the second
    // pad, use unequal pad contacts and keep the return in the SPICE deck.
    let mut deck = String::from(
        "Grid with shared return\nVnorth north 0 DC 1.2\nVsouth 0 south -1.2\nRreturn ret 0 0.125\n",
    );
    let mut spef = String::from(
        "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET north 0\n*RES\n1 north n0 0.275 W=1u L=10u layer=M1\n2 south n80 0.375 W=1u L=10u layer=M1\n",
    );
    let mut edges = vec![(N, 0), (N + 1, N - 1)];
    for i in 0..N {
        writeln!(deck, "I{i} n{i} ret {}u", load_ua(i)).unwrap();
        for (step, r) in [(1, 0.625), (SIDE, 0.875)] {
            if i < step || step == 1 && i.is_multiple_of(SIDE) {
                continue;
            }
            let j = i - step;
            edges.push((j, i));
            writeln!(spef, "{} n{j} n{i} {r} W=1u L=10u layer=M1", edges.len()).unwrap();
        }
    }
    deck.push_str(".tran 100p 1n\n.end\n");
    spef.push_str("*END\n");
    let f = Fixture::new(&deck);
    fs::write(f.0.join("grid.spef"), spef).unwrap();
    fs::write(
        f.0.join("metal.toml"),
        "[M1]\navg=\"100 mA/um\"\nrms=\"100 mA/um\"\npeak=\"100 mA/um\"\n",
    )
    .unwrap();
    (f, edges)
}

fn close(a: f64, b: f64) {
    assert!(
        a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-10 * a.abs(),
        "{a} vs {b}"
    );
}

fn certificate(summary: &Json, mode: &str) {
    assert_eq!(summary["pdn_solver"].string(), mode);
    assert!(matches!(summary["certified"], Json::True));
    assert!((0. ..=1e-12).contains(&summary["residual"].number()));
    assert!(summary["iterations"].number() >= 1.);
}

fn voltages(segments: &[Json], edges: &[(usize, usize)]) -> Vec<f64> {
    // The existing schema reports signed current and resistance. Walk from
    // the two known pads, checking every redundant path and each load KCL.
    let mut volts = vec![f64::NAN; N + 2];
    volts[N..].fill(1.2);
    let mut kcl = vec![0.; N + 2];
    assert_eq!(segments.len(), edges.len());
    for (wire, &(p, n)) in segments.iter().zip(edges) {
        let i = wire["i_avg_a"].number();
        let v = volts[p] - i * wire["r_ohm"].number();
        if volts[n].is_nan() {
            volts[n] = v;
        }
        close(volts[n], v);
        close(
            (1.2 - volts[p]).abs().max((1.2 - v).abs()),
            wire["v_drop_v"].number(),
        );
        kcl[p] -= i;
        kcl[n] += i;
    }
    for (j, &i) in kcl[..N].iter().enumerate() {
        close(load_ua(j) as f64 * 1e-6, i);
    }
    volts
}

fn worst_drop(wires: &[Json]) -> f64 {
    wires
        .iter()
        .map(|w| w["v_drop_v"].number())
        .fold(0., f64::max)
}

fn hotspots(wires: &[Json]) -> Vec<&str> {
    let mut ranked: Vec<_> = wires.iter().collect();
    ranked.sort_by(|a, b| b["i_peak_a"].number().total_cmp(&a["i_peak_a"].number()));
    ranked
        .into_iter()
        .take(8)
        .map(|w| w["segment_id"].string())
        .collect()
}

#[test]
fn emir_pdn_grid_direct_amg_ldlt_parity() {
    let (f, edges) = mesh();
    let run = |mode: &str| {
        let solve = |threads| {
            f.run(
                &[WIRE, &["--pdn-solver", mode, "--threads", threads]].concat(),
                0,
            )
        };
        let one = solve("1");
        assert_eq!(one, solve("4"));
        one
    };
    let direct = run("direct");
    assert_eq!(direct, f.run(&[WIRE, &["--threads", "1"]].concat(), 0));
    assert!(!direct.contains("pdn_solver"));
    let reference = &parse(&direct)["summary"];
    let wires = reference["segments"].array();
    assert_eq!(wires.len(), 146);
    let expected = voltages(wires, &edges);
    close(
        (0..N).map(load_ua).sum::<usize>() as f64 * 1e-6 * 0.125,
        reference["ground_bounce_v"].number(),
    );
    for mode in ["amg", "ldlt"] {
        let doc = parse(&run(mode));
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["status"].string(), "PASS");
        let s = &doc["summary"];
        certificate(s, mode);
        if mode == "amg" {
            assert!(s["iterations"].number() > 1.);
        }
        assert!(matches!(s["time_resolved"], Json::True));
        close(
            reference["ground_bounce_v"].number(),
            s["ground_bounce_v"].number(),
        );
        let actual = s["segments"].array();
        for (&a, b) in expected.iter().zip(voltages(actual, &edges)) {
            close(a, b);
        }
        close(worst_drop(wires), worst_drop(actual));
        assert_eq!(hotspots(wires), hotspots(actual));
        for (a, b) in wires.iter().zip(actual) {
            for key in ["net", "segment_id", "layer", "status"] {
                assert_eq!(a[key].string(), b[key].string());
            }
            for key in ["i_avg_a", "i_rms_a", "i_peak_a", "v_drop_v", "delta_t_k"] {
                close(a[key].number(), b[key].number());
            }
        }
    }

    let deck = String::from_utf8(f.bytes("test.sp")).unwrap();
    fs::write(f.0.join("test.sp"), deck.replace(".tran 100p 1n", ".op")).unwrap();
    for mode in ["direct", "amg", "ldlt"] {
        let text = f.run(&[WIRE, &["--pdn-solver", mode]].concat(), 5);
        let doc = parse(&text);
        let s = &doc["summary"];
        assert!(matches!(s["time_resolved"], Json::False));
        if mode != "direct" {
            certificate(s, mode);
        }
        let dc = s["segments"].array();
        close(worst_drop(wires), worst_drop(dc));
        for (&a, b) in expected.iter().zip(voltages(dc, &edges)) {
            close(a, b);
        }
    }
}

#[test]
fn emir_pdn_unequal_pads_and_dc_only_wire_verdict() {
    let f = Fixture::new(
        "Two rails\nVa top 0 1.2\nVb 0 bottom -0.9\nRfeed top tap 10\nIload tap 0 DC 3m\n.end\n",
    );
    fs::write(f.0.join("single.dspf"), "R1 tap bottom 20 W=2u layer=M1\n").unwrap();
    for mode in ["direct", "amg", "ldlt"] {
        let args = [
            "emir",
            "test.sp",
            "--dspf",
            "single.dspf",
            "--pad",
            "top",
            "--ground",
            "tap",
            "--pdn-solver",
            mode,
        ];
        let text = f.run(&args, 5);
        let doc = parse(&text);
        assert_eq!(doc["schema"].string(), "zams.emir/1");
        assert_eq!(doc["status"].string(), "UNKNOWN");
        let s = &doc["payload"];
        if mode != "direct" {
            certificate(s, mode);
        }
        close(1.08, s["ground_bounce_v"].number());
        let wire = &s["segments"].array()[0];
        close(0.009, wire["i_avg_a"].number());
        close(0.3, wire["v_drop_v"].number());
        assert!(matches!(wire["i_rms_a"], Json::Null));
        assert!(matches!(wire["i_peak_a"], Json::Null));
    }
}

#[test]
fn emir_pdn_rejects_bad_options_and_unsupported_stamps() {
    let (f, _) = mesh();
    let reject = |options: &[&str], code, message: &str| {
        let text = f.run(&[WIRE, &["--pdn-solver"], options].concat(), code);
        let doc = parse(&text);
        assert_eq!(doc["status"].string(), "ERROR", "{text}");
        assert!(
            doc["diagnostics"].array()[0]["message"]
                .string()
                .contains(message),
            "{text}"
        );
        assert!(!text.contains("\"certified\":true") && !text.contains("\"segments\":"));
    };
    reject(&["invalid"], 2, "--pdn-solver");
    reject(&["ldlt", "--solver", "amg"], 2, "--solver");
    reject(&["amg", "--thermal-audit"], 2, "--thermal-audit");
    for (extra, message) in [
        ("D1 n0 0 dd\n.model dd d", "grounded linear RC"),
        ("G1 n1 0 n2 0 1m", "grounded linear RC"),
        ("L1 n3 0 1n", "grounded linear RC"),
        ("Rfloat f1 f2 1", "floating"),
        ("Rneg n0 n1 -10", "positive"),
        ("Rp north n0 0.1\nRneg 0 n0 -0.5u", "auxiliary current rows"),
        ("Rshort n0 n1 0", "auxiliary current rows"),
        ("Vbad n1 n2 1", "grounded voltage pad"),
        (
            "Istep n3 ret pulse(1m 2m 0 1p 1p 2p 5p)\n.tran 1p 10p",
            "grounded linear RC",
        ),
        (".ic V(n1)=1\n.tran 1p 10p", "initial conditions"),
    ] {
        fs::write(
            f.0.join("test.sp"),
            format!(
                "Invalid grid\nVnorth north 0 1.2\nRreturn ret 0 1\nI1 n0 ret 1m\n{extra}\n.end\n"
            ),
        )
        .unwrap();
        for mode in ["amg", "ldlt"] {
            reject(&[mode], 3, message);
        }
    }
}

#[test]
fn issue_1566_amg_certifies_milliohm_vias_on_a_resistive_tree() {
    let mut deck = String::from("supply\nV1 vdd 0 1\n");
    let mut grid = String::from("*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd 0\n*RES\n");
    let mut seed = 1u32;
    let mut draw = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        seed as usize
    };
    for i in 1usize..1000 {
        let parent = i.saturating_sub(1 + draw() % 10);
        let from = if parent == 0 {
            "vdd".to_owned()
        } else {
            format!("vdd:{parent}")
        };
        let r = if draw() % 5 < 2 {
            (10 + draw() % 41) as f64 / 1000.
        } else {
            (1 + draw() % 30) as f64
        };
        writeln!(grid, "{i} {from} vdd:{i} {r} W=1u layer=M1").unwrap();
        if i % 25 == 1 {
            writeln!(deck, "I{i} vdd:{i} 0 10u").unwrap();
        }
    }
    let f = Fixture::new(&(deck + ".tran 1n 10n\n.end\n"));
    fs::write(f.0.join("grid.spef"), grid + "*END\n").unwrap();
    fs::write(
        f.0.join("metal.toml"),
        "[M1]\navg=\"1 A/um\"\nrms=\"1 A/um\"\npeak=\"1 A/um\"\n",
    )
    .unwrap();
    let run = |mode, threads| {
        f.run(
            &[
                "emir",
                "test.sp",
                "--spef",
                "grid.spef",
                "--pad",
                "vdd",
                "--limits",
                "metal.toml",
                "--pdn-solver",
                mode,
                "--threads",
                threads,
                "--json",
            ],
            0,
        )
    };
    let amg = run("amg", "1");
    for threads in ["4", "8"] {
        assert_eq!(amg, run("amg", threads));
    }
    let actual = &parse(&amg)["summary"];
    certificate(actual, "amg");
    let reference = parse(&run("ldlt", "1"));
    let wires = actual["segments"].array();
    assert_eq!(wires.len(), 999);
    for (a, b) in wires.iter().zip(reference["summary"]["segments"].array()) {
        for key in ["i_avg_a", "v_drop_v"] {
            assert!((a[key].number() - b[key].number()).abs() < 1e-9);
        }
    }
}

#[test]
fn issue_1565_switched_load_does_not_overshoot_its_two_levels() {
    for method in ["", ".options method=be"] {
        let f = Fixture::new(&format!(
            "two-level load
V1 vdd 0 1
V2 g 0 PULSE(0 1 1n .1n .1n 1n 4n)
B1 c 0 I='v(g)>0.5 ? 9m : 1m'
{method}
.tran 50p 10n
.end"
        ));
        fs::write(f.0.join("grid.spef"), "*SPEF\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET vdd 0\n*RES\n1 vdd c 2 W=1u layer=M1\n*END\n").unwrap();
        fs::write(
            f.0.join("metal.toml"),
            "[M1]\navg=\"100 mA/um\"\nrms=\"100 mA/um\"\npeak=\"10 mA/um\"\n",
        )
        .unwrap();
        let args = [
            "emir",
            "test.sp",
            "--spef",
            "grid.spef",
            "--pad",
            "vdd",
            "--limits",
            "metal.toml",
            "--json",
        ];
        for (extra, code) in [(&[][..], 5), (&["--peak-basis", "refined"], 0)] {
            let doc = parse(&f.run(&[&args[..], extra].concat(), code));
            let wire = &doc["summary"]["segments"].array()[0];
            assert!((wire["i_peak_a"].number() - 0.009).abs() < 1e-12);
            assert!((wire["v_drop_v"].number() - 0.018).abs() < 1e-12);
        }
        // A genuine overload remains binding.
        fs::write(
            f.0.join("metal.toml"),
            "[M1]\navg=\"100 mA/um\"\nrms=\"100 mA/um\"\npeak=\"8 mA/um\"\n",
        )
        .unwrap();
        let doc = parse(&f.run(&args, 1));
        assert_eq!(
            doc["summary"]["segments"].array()[0]["status"].string(),
            "FAIL"
        );
    }
}
