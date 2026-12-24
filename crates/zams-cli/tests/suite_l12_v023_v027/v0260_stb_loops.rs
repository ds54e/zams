#[path = "../support/wave_b26.rs"]
mod wave_b;
use wave_b::{json::Json, Case};
const AMP: &str = "stable
Gamp out 0 fb 0 1
Rout out 0 1k
Cout out 0 1n
Rfb out fb 1k
.ac dec 40 1 1G
.end
";
const UNSTABLE: &str = "three poles
G1 a 0 fb 0 .01
R1 a 0 1k
C1 a 0 1n
G2 b 0 a 0 .01
R2 b 0 1k
C2 b 0 1n
G3 out 0 b 0 .01
R3 out 0 1k
C3 out 0 1n
Rfb out fb 1k
.ac dec 40 1 1G
.end
";
const NESTED: &str = "nested loops
G1 a 0 fb 0 .01
R1 a 0 1k
C1 a 0 1n
G2 b 0 a 0 -.01
R2 b 0 1k
C2 b 0 1n
G3 b 0 inner 0 .01
Rf b fb 1k
Ri b inner 1k
.ac dec 40 1 1G
.end
";
const MILLER: &str = "nested loops
G1 a 0 fb 0 .01
R1 a 0 1k
C1 a 0 1n
G2 b 0 a 0 -.01
R2 b 0 1k
C2 b 0 1n
Rf b fb 1k
Cm a b 10p
.ac dec 40 1 1G
.end
";
const LDO: &str = "LDO
Vdd dd 0 1.8
Vref ref 0 0.6
Eerr gate 0 fb ref 100
Mp out gate dd dd p w=10u l=1u
.model p pmos level=1 vto=-.4 kp=1m lambda=.05
R1 out fb 10k
R2 fb 0 10k
Rload out 0 1k
Cout out 0 100p
.ac dec 40 1 1G
.end
";
const CM: &str = "differential pair with common mode feedback
Vdd dd 0 1.8
Vin in 0 .9
M1 a in tail 0 n w=10u l=1u
M2 b in tail 0 n w=10u l=1u
R1 dd a 10k
R2 dd b 10k
R3 a cm 100k
R4 b cm 100k
C1 a 0 10p
C2 b 0 10p
Gtail tail 0 cm 0 100u
.model n nmos level=1 vto=.4 kp=1m lambda=.05
.ac dec 40 1 1G
.end
";

#[test]
fn tian_matches_reversed_hand_probes_and_analytic_poles() {
    for (deck, stages) in [(AMP, 1.), (UNSTABLE, 3.)] {
        let c = Case::new(deck);
        let r = c.identical(&["stb", "--loops"], 0);
        let loops = r["summary"]["loops"].array();
        assert_eq!(loops.len(), 1);
        let l = &loops[0];
        let pm = l["phase_margin_deg"].number();
        let ratio = (1000_f64.powf(2. / stages) - 1.).sqrt();
        assert!((pm - (180. - stages * ratio.atan().to_degrees())).abs() < 0.2);
        assert!(
            (l["unity_gain_hz"].number() * std::f64::consts::TAU * 1e-6 / ratio - 1.).abs() < 1e-3
        );
        assert!((l["dc_gain_db"].number() - 60.).abs() < 0.05);
        assert_eq!(l["break_pin"]["line"].number(), 2.);
        if stages == 3. {
            assert!(pm < 0.);
            assert!((l["gain_margin_db"].number() + 20. * 125_f64.log10()).abs() < 0.05);
        }
        let mut probes = vec![("0 fb 0", "fb cut"), ("0 fb 0", "cut fb")];
        if stages == 3. {
            probes.push(("0 a 0", "cut a"));
        }
        for (control, terminals) in probes {
            let hand = deck
                .replacen(control, "0 cut 0", 1)
                .replace(".ac", &format!("Vtest {terminals} 0\n.stb Vtest"));
            let csv = Case::new(&hand).cli(&["stb", "--tian", "test.sp"], 0);
            let mut rows = csv
                .lines()
                .skip(1)
                .map(|row| row.split(',').collect::<Vec<_>>());
            let gain = rows.next().unwrap()[3].parse::<f64>().unwrap();
            assert!((20. * gain.log10() - l["dc_gain_db"].number()).abs() < 0.05);
            let manual = rows.find_map(|row| row[6].parse::<f64>().ok()).unwrap();
            assert!((manual - pm).abs() < 0.2);
        }
    }
}

#[test]
fn nested_remains_closed_and_limits_disclose_skipped_loops() {
    let c = Case::new(NESTED);
    let r = c.identical(&["stb", "--loops", "--max-loops", "1"], 5);
    let l = &r["summary"]["loops"].array()[0];
    assert!(matches!(l["coupled"], Json::True));
    assert_eq!(l["companions"].at(0), 1.);
    assert!((l["dc_gain"].number() - 100. / 11.).abs() < 1e-8);
    assert_eq!(r["summary"]["not_analyzed"].array().len(), 1);
    let full = c.report(&["stb", "--loops"], 0);
    assert_eq!(full["summary"]["loops"].array().len(), 2);
}

#[test]
fn mos_ldo_miller_and_common_mode() {
    for (deck, gain) in [(LDO, 230.663), (MILLER, 100.), (CM, 0.5)] {
        let r = Case::new(deck).report(&["stb", "--loops"], 0);
        let l = &r["summary"]["loops"].array()[0];
        assert!((l["dc_gain"].number() / gain - 1.).abs() < 0.001);
        assert!(l["members"].array().len() >= 3);
    }
}

#[test]
fn rc_mesh_and_feed_forward_are_not_loops() {
    let c=Case::new("rc\nV1 in 0 1\nR1 in a 1k\nR2 a b 1k\nR3 b in 1k\nC1 b a 1n\nG1 out 0 b 0 1m\nR4 out 0 10k\n.end");
    let r = c.report(&["stb", "--loops"], 0);
    assert!(r["summary"]["loops"].array().is_empty());
}

#[test]
fn separate_amplifiers_have_no_companions() {
    let second = "E2 driver 0 0 sense 100
R2 driver load 1k
C2 load 0 1n
R3 load sense 10k";
    let c = Case::new(&AMP.replace(".ac", &format!("{second}\n.ac")));
    let r = c.identical(&["stb", "--loops"], 0);
    let loops = r["summary"]["loops"].array();
    assert_eq!(loops.len(), 2);
    for l in loops {
        assert!(matches!(l["coupled"], Json::False));
        assert!(l["companions"].array().is_empty());
    }
}

const CMOS: &str = "cmos feedback
Vdd dd 0 1.8
.model n nmos level=1 kp=100u vto=0.4 lambda=0.02
.model p pmos level=1 kp=100u vto=-0.4 lambda=0.02
Mn1 a fb 0 0 n w=2u l=1u
Mp1 a fb dd dd p w=2u l=1u
Mn2 b a 0 0 n w=2u l=1u
Mp2 b a dd dd p w=2u l=1u
Mn3 out b 0 0 n w=2u l=1u
Mp3 out b dd dd p w=2u l=1u
Ca a 0 1p
Cb b 0 1p
Cc out 0 1p
Rf out fb 1k
.ac dec 40 1 1G
.end";

#[test]
fn shared_cmos_gate_matches_a_single_manual_port() {
    check_cmos_against_manual_probe(CMOS);
}

fn cascode(deck: &str) -> String {
    deck.replace("Mn1 a ", "Mn1 dn ")
        .replace("Mp1 a ", "Mp1 dp ")
        .replace(
            "Mn2",
            "Vnc nc 0 1.4
Vpc pc 0 .4
Mnc a nc dn 0 n w=2u l=1u
Mpc a pc dp dd p w=2u l=1u
Mn2",
        )
}

#[test]
fn cascoded_cmos_drains_still_share_a_gate_probe() {
    check_cmos_against_manual_probe(&cascode(CMOS));
}

#[test]
fn one_sided_gate_drain_capacitance_keeps_cascode_branches_together() {
    check_one_sided_capacitance(cascode);
}

#[test]
fn one_sided_gate_drain_capacitance_with_ac_linked_cascode_outputs() {
    check_one_sided_capacitance(|deck| {
        cascode(deck)
            .replace("Mpc a ", "Mpc ap ")
            .replace(".ac", "Rla dd a 35k\nRlp ap 0 35k\nCd ap a 10p\n.ac")
    });
}

fn check_one_sided_capacitance(stage: impl Fn(&str) -> String) {
    let ac = stage(&ac_pmos_gate()).replace(".ac", "Cgd dn fb 1f\n.ac");
    let resistive = stage(&gate_resistors("10")).replace(".ac", "Cgd dn gn 1f\n.ac");
    for (deck, exit, node) in [(ac, 5, "a"), (resistive, 0, "fb")] {
        let r = Case::new(&deck).identical(&["stb", "--loops"], exit);
        let reference = manual_phase_margin(&deck);
        assert!(reference < -70.);
        let skipped = r["summary"]["not_analyzed"].array();
        assert_eq!(skipped.len(), usize::from(exit == 5));
        let loops = r["summary"]["loops"].array();
        assert!(loops
            .iter()
            .any(|l| l["break_pin"]["node"].string() == node));
        for l in loops {
            assert!((l["phase_margin_deg"].number() - reference).abs() < 0.2);
        }
    }
}

fn ac_pmos_gate() -> String {
    CMOS.replace("Mp1 a fb", "Mp1 a gp").replace(
        ".ac",
        "Vbias bias 0 .9
Rbias bias gp 1meg
Cgate fb gp 10p
.ac",
    )
}

#[test]
fn ac_coupled_pmos_gate_withholds_separate_margins() {
    check_unsupported_gate_port(&ac_pmos_gate(), -88.86);
}

fn capacitively_linked_drains(deck: &str) -> String {
    deck.replace("Mp1 a ", "Mp1 ap ")
        .replace(".ac", "Rla dd a 35k\nRlp ap 0 35k\nCd ap a 10p\n.ac")
}

#[test]
fn ac_coupled_gate_and_drains_withhold_separate_margins() {
    check_unsupported_gate_port(&capacitively_linked_drains(&ac_pmos_gate()), -72.60);
}

#[test]
fn capacitively_linked_drains_preserve_the_common_resistor_feed() {
    let deck = capacitively_linked_drains(&gate_resistors("1k"));
    check_gate_port(&deck, -72.90);
}

fn check_unsupported_gate_port(deck: &str, expected: f64) {
    assert!((manual_phase_margin(deck) - expected).abs() < 0.2);
    let r = Case::new(deck).identical(&["stb", "--loops"], 5);
    assert!(r["summary"]["loops"].array().is_empty());
    let skipped = r["summary"]["not_analyzed"].array();
    assert_eq!(skipped.len(), 1);
    assert!(skipped[0]["reason"]
        .string()
        .contains("no common probe port"));
}

#[test]
fn miller_capacitor_keeps_successive_mos_stages_separate() {
    let deck = "two stage miller
Vdd dd 0 1.8
Vref ref 0 .9
.model n nmos level=1 kp=200u vto=0.4 lambda=0.05
.model p pmos level=1 kp=100u vto=-0.4 lambda=0.05
It tail 0 20u
M1 x fb tail 0 n w=10u l=1u
M2 y ref tail 0 n w=10u l=1u
M3 x x dd dd p w=5u l=1u
M4 y x dd dd p w=5u l=1u
M6 out y dd dd p w=20u l=1u
Io out 0 40u
Cc y out 1p
CL out 0 1p
Rf out fb 1k
.ac dec 40 1 10G
.end";
    let r = Case::new(deck).identical(&["stb", "--loops"], 0);
    let main = r["summary"]["loops"]
        .array()
        .iter()
        .find(|l| l["break_pin"]["node"].string() == "fb")
        .unwrap();
    let pm = main["phase_margin_deg"].number();
    assert!((pm - 37.74).abs() < 0.2);
    assert!((pm - manual_phase_margin(deck)).abs() < 0.2);
}

#[test]
fn buffered_cmos_gate_shares_the_buffer_input_probe() {
    for device in ["Mn1", "Mp1"] {
        let deck = CMOS
            .replace(&format!("{device} a fb"), &format!("{device} a gp"))
            .replace(".ac", "Ebuf gp 0 fb 0 1\n.ac");
        check_cmos_against_manual_probe(&deck);
    }
}

fn check_cmos_against_manual_probe(deck: &str) {
    check_gate_port(deck, -89.16);
}

fn check_gate_port(deck: &str, expected: f64) {
    let r = Case::new(deck).identical(&["stb", "--loops"], 0);
    let loops = r["summary"]["loops"].array();
    assert_eq!(loops.len(), 1);
    assert!(r["summary"]["not_analyzed"].array().is_empty());
    assert_eq!(loops[0]["break_pin"]["node"].string(), "fb");
    let pm = loops[0]["phase_margin_deg"].number();
    assert!((pm - expected).abs() < 0.2);
    assert!(loops[0]["gain_margin_db"].number() < 0.);
    assert!((pm - manual_phase_margin(deck)).abs() < 0.2);
}

fn manual_phase_margin(deck: &str) -> f64 {
    // Inject upstream of the entire gate network, preserving both branches.
    let manual = deck
        .replace("Rf out fb", "Rf out cut")
        .replace(".ac", "Vtest cut fb 0\n.stb Vtest");
    let csv = Case::new(&manual).cli(&["stb", "--tian", "test.sp"], 0);
    csv.lines()
        .skip(1)
        .find_map(|row| row.split(',').nth(6)?.parse::<f64>().ok())
        .unwrap()
}

#[test]
fn individual_gain_survives_exact_feedback_cancellation() {
    let deck = AMP
        .replace("fb 0 1", "fb 0 1m")
        .replace("out 0 1k", "out 0 1meg");
    let r = Case::new(&deck).identical(&["stb", "--loops"], 0);
    let l = &r["summary"]["loops"].array()[0];
    assert!((l["dc_gain_db"].number() - 60.).abs() < 0.05);
    let off = Case::new(&deck.replace("fb 0 1m", "fb 0 0")).report(&["stb", "--loops"], 0);
    assert!(off["summary"]["loops"].array().is_empty());
}

#[test]
fn unsupported_controls_disclose_incomplete_coverage() {
    for (device, deck) in [
        (
            "b1",
            "behavioral
B1 out 0 I=0.01*v(fb)
R1 out 0 1k
Rf out fb 1k
.end",
        ),
        (
            "f1",
            "current
F1 out 0 Vs 10
R1 out 0 1k
Rf out fb 1k
Vs fb 0 0
.end",
        ),
        (
            "h1",
            "current
H1 out 0 Vs 10
Rf out fb 1k
Vs fb 0 0
.end",
        ),
        (
            "m1",
            "common-gate
Vdd dd 0 1.8
Vg g 0 1
M1 d g s 0 n w=10u l=1u
.model n nmos level=1 vto=0.4 kp=100u lambda=.05
R1 dd d 1k
Rs s 0 1k
Cf d s 10p
.end",
        ),
    ] {
        let r = Case::new(deck).identical(&["stb", "--loops"], 5);
        let skipped = r["summary"]["not_analyzed"].array();
        assert_eq!(skipped.len(), 1);
        assert_eq!(skipped[0]["device"].string(), device);
        assert!(!skipped[0]["reason"].string().is_empty());
    }
}

#[cfg(unix)]
#[test]
fn osdi_n_and_m_have_the_same_gate_loop() {
    let deck = r#"osdi
pre_osdi "mos4.osdi"
Vdd dd 0 1.8
R1 dd out 10k
N1 out fb 0 0 nm w=1u l=1u
.model nm mos4
Rf out fb 10k
C1 out 0 1p
.ac dec 40 1 1G
.end"#;
    let c = Case::new(deck);
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
    assert!(std::process::Command::new("cc")
        .current_dir(&c.0)
        .args(["-shared", "-fPIC"])
        .arg(source)
        .args(["-lm", "-o", "mos4.osdi"])
        .status()
        .unwrap()
        .success());
    let gain = || {
        let r = c.identical(&["stb", "--loops"], 0);
        let l = &r["summary"]["loops"].array()[0];
        assert_eq!(l["break_pin"]["terminal"].string(), "gate");
        l["dc_gain"].number()
    };
    let n = gain();
    assert!(n > 1.);
    std::fs::write(c.0.join("test.sp"), deck.replace("N1 ", "M1 ")).unwrap();
    assert_eq!(n, gain());
}

fn gate_resistors(r: &str) -> String {
    CMOS.replace("Mn1 a fb", "Mn1 a gn")
        .replace("Mp1 a fb", "Mp1 a gp")
        .replace(".ac", &format!("Rgn fb gn {r}\nRgp gp fb {r}\n.ac"))
}

fn drain_resistors(deck: &str) -> String {
    deck.replace("Mn1 a ", "Mn1 dn ")
        .replace("Mp1 a ", "Mp1 dp ")
        .replace(".ac", "Rdn dn a 10\nRdp a dp 10\n.ac")
}

#[test]
fn separate_cmos_gate_resistors_match_manual_tian() {
    for resistance in ["1m", "10", "1k"] {
        check_cmos_against_manual_probe(&gate_resistors(resistance));
    }
}

#[test]
fn separate_cmos_drain_resistors_match_manual_tian() {
    check_cmos_against_manual_probe(&drain_resistors(CMOS));
}

#[test]
fn indirect_gate_bypass_is_inconclusive() {
    let deck =
        gate_resistors("100k").replace(".ac", "Rb fb tap 1\nCx gn tap 1p\nCy tap gp 1p\n.ac");
    let r = Case::new(&deck).identical(&["stb", "--loops"], 5);
    assert!(r["summary"]["loops"].array().is_empty());
    assert_eq!(r["summary"]["not_analyzed"].array().len(), 1);
}

#[test]
fn parallel_paths_through_gate_and_drain_resistors_share_one_break() {
    let gates = gate_resistors("10");
    for deck in [
        drain_resistors(&gates),
        gate_resistors("100k").replace(".ac", "Cx gn fb 1p\nCy fb gp 1p\n.ac"),
        gate_resistors("1p")
            .replace("Rgn", "Lgn")
            .replace("Rgp", "Lgp"),
        CMOS.replace("Mn1 a ", "Mn1 dn ")
            .replace(".ac", "Vam a dn 0\n.ac"),
    ] {
        check_cmos_against_manual_probe(&deck);
    }
    // Two series sections on one branch require tracing beyond the
    // supported junction. Do not silently tie the distinct inputs.
    let tree = gates.replace("Rgn fb gn 10", "Rgn fb tap 5\nRtap tap gn 5");
    let r = Case::new(&tree).report(&["stb", "--loops"], 5);
    assert!(r["summary"]["loops"].array().is_empty());
    assert_eq!(r["summary"]["not_analyzed"].array().len(), 1);
}
