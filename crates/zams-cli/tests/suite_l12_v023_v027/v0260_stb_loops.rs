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
fn loop_probe_preserves_deck_shunts_and_divider_bias() {
    let divider = "buffer
Vref ref 0 0.9
G1 0 a ref fb 1m
R1 a 0 100k
C1 a 0 10p
E1 out 0 a 0 1
R2 out fb 1meg
R3 fb 0 1meg
C2 fb 0 10f
.stb Vp dec 10 1k 10g";
    let measure = |shunts: &str| {
        let case = Case::new(&format!("{divider}\n{shunts}\n.end\n"));
        let report = case.identical(&["stb", "--loops"], 0);
        let loops = report["summary"]["loops"].array();
        assert_eq!(loops.len(), 1);
        ["dc_gain", "unity_gain_hz", "phase_margin_deg"].map(|key| loops[0][key].number())
    };
    for (kind, value) in [("r", "1e8"), ("c", "10f")] {
        let options = measure(&format!(".options {kind}shunt={value}"));
        let cards = ["a", "fb", "out", "ref"]
            .map(|node| format!("{kind}s_{node} {node} 0 {value}"))
            .join("\n");
        for (got, expected) in options.into_iter().zip(measure(&cards)) {
            assert!(
                (got / expected - 1.).abs() < 1e-10,
                "{kind}: {got} vs {expected}"
            );
        }
    }
}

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
fn behavioral_passives_and_mos_capacitor_close_the_three_pole_loop() {
    for (device, path) in [
        ("rfb", "Rfb out fb r={1k+v(out,fb)}"),
        ("cfb", "Cfb out fb q={1n*v(out,fb)}"),
        ("lfb", "Lfb out fb l={1u*(1+v(out,fb)^2)}"),
        ("mfb", "Mfb out fb out out n w=1u l=1u\n.model n nmos level=1 vto=.4 kp=100u cgdo=500u cgso=500u"),
    ] {
        let deck = UNSTABLE.replace("Rfb out fb 1k", &format!("Rbias fb 0 100k\n{path}"));
        let r = Case::new(&deck).identical(&["stb", "--loops"], 0);
        assert!(r["summary"]["not_analyzed"].array().is_empty());
        let loops = r["summary"]["loops"].array();
        assert_eq!(loops.len(), 1, "{path}");
        assert!(loops[0]["members"].array().iter().any(|m| m.string() == device));
        let pm = loops[0]["phase_margin_deg"].number();
        // The capacitive paths also have a low-frequency crossing. Compare
        // the worst margin to an explicit break at the first stage input.
        let manual = deck.replace("a 0 fb 0", "a 0 cut 0")
            .replace(".ac", "Vp fb cut 0\n.stb Vp");
        let csv = Case::new(&manual).cli(&["stb", "--tian", "test.sp"], 0);
        let hand = csv.lines().skip(1)
            .filter_map(|s| s.split(',').nth(6)?.parse::<f64>().ok())
            .min_by(f64::total_cmp).unwrap();
        assert!(pm < -70. && (pm - hand).abs() < 1e-8, "{path}: {pm} vs {hand}");
    }
}

#[test]
fn typed_amplifier_in_the_return_path_is_disclosed() {
    let c = Case::new(&UNSTABLE.replace("G1 a 0 fb 0 .01", ""));
    std::fs::write(
        c.0.join("amp.vams"),
        "module ea(inout electrical fb,a);
         analog I(a) <+ 0.01*V(fb);
         endmodule",
    )
    .unwrap();
    let r = c.identical(
        &["stb", "--loops", "--typed-vams", "amp.vams", "--top", "ea"],
        5,
    );
    assert_eq!(r["status"].string(), "INCONCLUSIVE");
    let skipped = r["summary"]["not_analyzed"].array();
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0]["device"].string(), "ea");
    assert_eq!(skipped[0]["file"].string(), "amp.vams");
    assert!(skipped[0]["reason"].string().contains("typed"));
}

#[test]
fn remote_control_in_a_passive_law_is_disclosed() {
    let deck = UNSTABLE.replace("Rfb out fb 1k", "Rfb out fb r={1k+v(a)}");
    let r = Case::new(&deck).identical(&["stb", "--loops"], 5);
    let skipped = r["summary"]["not_analyzed"].array();
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0]["device"].string(), "rfb");
    assert!(skipped[0]["reason"].string().contains("behavioral"));
}

fn check_gate_drain_return(case: &Case, mos: &str, coupling: &str) {
    let deck = UNSTABLE
        .replace("Rfb out fb 1k", &format!("Rbias fb ref 100k\n{mos}"))
        .replace("G1 a 0 fb 0", "G1 a 0 fb ref")
        .replace("R3 out 0 1k", "Vdd dd 0 1.8\nR3 out dd 1k");
    for bias in ["0", "0.8"] {
        let deck = deck.replace(".ac", &format!("Vref ref 0 {bias}\n.ac"));
        let file = case.0.join("test.sp");
        std::fs::write(&file, &deck).unwrap();
        let doc = case.identical(&["stb", "--loops"], 5);
        let skipped = doc["summary"]["not_analyzed"].array();
        assert_eq!(skipped.len(), 1);
        assert_eq!(skipped[0]["device"].string(), "mfb");
        assert!(skipped[0]["reason"].string().contains(coupling));

        // The channel alone does not close an external return path.
        let open = deck.replace("G1 a 0 fb ref", "G1 a 0 ref ref");
        std::fs::write(&file, &open).unwrap();
        let doc = case.report(&["stb", "--loops"], 0);
        assert!(doc["summary"]["loops"].array().is_empty());

        // A measured gate loop already includes the device's charge stamp.
        let closed = open.replace("Rbias fb ref 100k", "Ereturn fb ref out dd -.1");
        std::fs::write(&file, closed).unwrap();
        let doc = case.report(&["stb", "--loops"], 0);
        assert_eq!(doc["summary"]["loops"].array().len(), 1);
    }
}

#[test]
fn bsim4_gate_drain_feedback_is_disclosed() {
    let case = Case::new(UNSTABLE);
    check_gate_drain_return(
        &case,
        "Mfb out fb 0 0 n w=100u l=1u\n.model n nmos level=54 vth0=.5 k1=.53 k2=-.0186 cgdo=10n",
        "gate-drain",
    );
    check_gate_drain_return(
        &case,
        "Mfb 0 fb out 0 n w=100u l=1u\n.model n nmos level=54 vth0=.5 k1=.53 k2=-.0186 cgso=10n",
        "gate-source",
    );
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
fn series_supplies_do_not_link_amplifier_stages() {
    let analyze = |supply: &str, feedback: &str| {
        let deck = format!(
            "Three common-source stages
{supply}
Vin in 0 0.6
Ri in g 10k
{feedback}
M1 b g 0 0 n W=1u L=.18u
R1 vdd b 10k
M2 c b 0 0 n W=1u L=.18u
R2 vdd c 4k
M3 d c 0 0 n W=1u L=.18u
R3 vdd d 4k
C3 d 0 10p
.model n nmos level=1 vto=.4 kp=200u lambda=.1 cgso=2e-10
.ac dec 10 1e5 1e11
.end"
        );
        let d = Case::new(&deck).identical(&["stb", "--loops"], 0);
        assert!(d["summary"]["not_analyzed"].array().is_empty());
        d
    };
    // Vp is a floating meter on the real feedback path.
    let feedback = "Vp d dp 0\nRf dp g 40k";
    let direct = analyze("Vdd vdd 0 1.8", feedback);
    let reference = &direct["summary"]["loops"].array()[0];
    for supply in [
        "Vdd rail 0 1.8\nVam rail vdd 0",
        "Vss vss 0 0.1\nVdd vdd vss 1.7",
        "Vam vdd rail 0\nVdd rail vss 1.7\nVss vss 0 0.1",
    ] {
        let open = analyze(supply, "");
        assert!(open["summary"]["loops"].array().is_empty());
        let closed = analyze(supply, feedback);
        let loops = closed["summary"]["loops"].array();
        assert_eq!(loops.len(), 1);
        let members: Vec<_> = loops[0]["members"]
            .array()
            .iter()
            .map(Json::string)
            .collect();
        assert_eq!(members, ["vp", "rf", "m1", "m2", "m3"]);
        for key in ["phase_margin_deg", "unity_gain_hz"] {
            let ratio = loops[0][key].number() / reference[key].number();
            assert!((ratio - 1.).abs() < 1e-8, "{supply}: {key} ratio {ratio}");
        }
    }
}

#[test]
fn feedback_graph_keeps_a_meter_whose_current_drives_another_stage() {
    use zams_solve::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let [rail, tap, load, out] = ["rail", "tap", "load", "out"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(1.8));
    b.voltage(rail, tap, Source::Dc(0.));
    let meter = b.voltage(tap, load, Source::Dc(0.));
    b.resistor(load, GROUND, 1e3);
    b.vccs(out, GROUND, meter, GROUND, 1.);
    b.resistor(out, GROUND, 1e3);
    let pinned = b.build().unwrap().feedback_bias().unwrap().pinned;
    assert!(pinned[rail.0] && pinned[tap.0]);
    assert!(!pinned[load.0] && !pinned[out.0]);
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

const BSIM4_INVERTER: &str = "BSIM4 inverter
Vdd vdd 0 1.2
Vin inp 0 0.6
Rg inp g 1k
Mp o g vdd vdd pm w=2u l=0.1u
Mn o g 0 0 nm w=1u l=0.1u
Cload o 0 10f
.model nm nmos level=54 vth0=.5 k1=.53 k2=-.0186
.model pm pmos level=54 vth0=-.5 k1=.53 k2=-.0186
.ac dec 20 1k 10g
.end";

#[test]
fn parallel_bsim4_gates_share_the_drain_or_source_output() {
    let reversed = BSIM4_INVERTER
        .replace("Mp o g vdd", "Mp vdd g o")
        .replace("Mn o g 0", "Mn 0 g o");
    for deck in [BSIM4_INVERTER, &reversed] {
        let r = Case::new(deck).identical(&["stb", "--loops"], 0);
        assert!(r["summary"]["loops"].array().is_empty());
        assert!(r["summary"]["not_analyzed"].array().is_empty());

        let miller = deck.replace(".ac", "Mc o g o o nm w=10u l=1u\n.ac");
        let r = Case::new(&miller).identical(&["stb", "--loops"], 5);
        assert!(r["summary"]["loops"].array().is_empty());
        let skipped = r["summary"]["not_analyzed"].array();
        assert_eq!(skipped.len(), 1);
        assert_eq!(skipped[0]["device"].string(), "mc");
        assert!(skipped[0]["reason"].string().contains("gate-drain"));
    }
}

fn check_miller_loops(c: &Case, gate: &str, caps: &[&str]) {
    let r = c.identical(&["stb", "--loops"], 0);
    assert!(r["summary"]["not_analyzed"].array().is_empty());
    let loops = r["summary"]["loops"].array();
    assert_eq!(loops.len(), 2);
    for device in [gate, "g1"] {
        let l = loops
            .iter()
            .find(|l| l["break_pin"]["device"].string() == device)
            .unwrap();
        if device == gate {
            assert_eq!(l["break_pin"]["terminal"].string(), "gate");
            assert_eq!(l["break_pin"]["node"].string(), "g");
        }
        for &cap in caps {
            assert!(l["members"].array().iter().any(|m| m.string() == cap));
        }
    }
}

#[test]
fn closed_bsim4_pair_keeps_both_miller_loops() {
    let deck = BSIM4_INVERTER.replace(
        "Rg inp g 1k",
        "G1 0 x o inp 1m
R1 x 0 100k
C1 x 0 10p
E1 out 0 x 0 1
R2 out g 1k
Mc o g o o nm w=10u l=1u",
    );
    check_miller_loops(&Case::new(&deck), "mp", &["mc"]);
}

#[test]
fn resistively_joined_mos_capacitor_reports_source_feedback() {
    // Pin the gate to isolate the passive return between distinct D/S nets.
    let deck = BSIM4_INVERTER.replace(".ac", "Mc o inp s o nm w=10u l=1u\nRtie o s 10\n.ac");
    let r = Case::new(&deck).identical(&["stb", "--loops"], 5);
    let skipped = r["summary"]["not_analyzed"].array();
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0]["device"].string(), "mc");
    assert!(skipped[0]["reason"]
        .string()
        .contains("source or emitter feedback"));
}

#[cfg(unix)]
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

#[cfg(unix)]
fn compile_mock(c: &Case, name: &str, flags: &[&str]) {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("../zams-osdi/tests/osdi_mock/mock_{name}.c"));
    native::compile(&source, &c.0.join(format!("{name}.osdi")), flags);
}

#[cfg(unix)]
fn mock_mos4_case(deck: &str) -> Case {
    let c = Case::new(deck);
    compile_mock(&c, "mos4", &[]);
    c
}

#[cfg(unix)]
const OSDI_PAIR: &str = r#"op-amp driving a MOS pair
pre_osdi "mos4.osdi"
Vdd vdd 0 1.2
Vin inp 0 0.6 ac 1
G1 0 x inp out 1m
R1 x 0 100k
C1 x 0 10p
E1 out 0 x 0 1
R2 out g 1k
Np o2 g vdd vdd nm w=2u l=0.1u
Nn o2 g 0 0 nm w=1u l=0.1u
C2 o2 0 10f
.model nm mos4
.ac dec 20 1k 10g
.end"#;

#[cfg(unix)]
#[test]
fn parallel_osdi_gates_only_disclose_external_returns() {
    let deck = OSDI_PAIR;
    let c = mock_mos4_case(deck);
    let r = c.identical(&["stb", "--loops"], 0);
    assert!(r["summary"]["not_analyzed"].array().is_empty());
    let loops = r["summary"]["loops"].array();
    assert_eq!(loops.len(), 1);
    assert_eq!(loops[0]["break_pin"]["device"].string(), "g1");

    // A MOS capacitor across the stage feeds the output back to the gate.
    let miller = deck.replace(".ac", "Nc o2 g o2 o2 nm w=10u l=1u\n.ac");
    std::fs::write(c.0.join("test.sp"), &miller).unwrap();
    let r = c.identical(&["stb", "--loops"], 5);
    let loops = r["summary"]["loops"].array();
    assert_eq!(loops.len(), 1);
    assert_eq!(loops[0]["break_pin"]["device"].string(), "g1");
    let skipped = r["summary"]["not_analyzed"].array();
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0]["device"].string(), "nc");
    assert!(skipped[0]["reason"].string().contains("gate-drain"));

    // With R2 between the gates, the passive return has a separate probe.
    let offset = miller.replace("Nc o2 g", "Nc o2 out");
    std::fs::write(c.0.join("test.sp"), offset).unwrap();
    let r = c.identical(&["stb", "--loops"], 0);
    assert_eq!(r["summary"]["loops"].array().len(), 2);
    assert!(r["summary"]["not_analyzed"].array().is_empty());

    for other in [
        deck.replace(".ac", "Ebuf buf 0 g 0 1\nN3 o2 buf 0 0 nm w=1u l=0.1u\n.ac"),
        deck.replace(".ac", "G3 o2 0 g 0 1u\n.ac"),
        // R2 puts the two gates in one graph component but on different nets.
        deck.replace("Np o2 g", "Np o2 out"),
    ] {
        std::fs::write(c.0.join("test.sp"), other).unwrap();
        check_external_return(&c);
    }
}

#[cfg(unix)]
fn check_external_return(c: &Case) {
    let r = c.identical(&["stb", "--loops"], 5);
    assert_eq!(r["status"].string(), "INCONCLUSIVE");
    let loops = r["summary"]["loops"].array();
    assert_eq!(loops.len(), 1);
    assert_eq!(loops[0]["break_pin"]["device"].string(), "g1");
    let skipped = r["summary"]["not_analyzed"].array();
    assert_eq!(skipped.len(), 2);
    for (entry, name) in skipped.iter().zip(["np", "nn"]) {
        assert_eq!(entry["device"].string(), name);
        assert!(entry["reason"].string().contains("gate-drain"));
    }
}

#[cfg(unix)]
#[test]
fn osdi_transconductor_on_pin_one_is_an_external_return() {
    // Same control and output as G3, with no MOS terminal roles.
    let deck = OSDI_PAIR.replace(
        ".ac",
        "pre_osdi vccs.osdi\n.model ext vccs\nN3 o2 g 0 0 ext\n.ac",
    );
    let c = mock_mos4_case(&deck);
    compile_mock(&c, "vccs", &[]);
    check_external_return(&c);
}

#[cfg(unix)]
fn single_amplifier() -> String {
    OSDI_PAIR
        .replace("Np o2 g vdd vdd nm w=2u l=0.1u", "Rload vdd o2 1k")
        .replace("Nn o2", "Ma o2")
        .replace(".ac", "Nc o2 g o2 o2 nm w=10u l=1u\n.ac")
}

#[cfg(unix)]
#[test]
fn split_mos_capacitors_with_gate_leakage_keep_the_single_gate_probe() {
    let deck = single_amplifier().replace(
        "Nc o2 g o2 o2 nm w=10u l=1u",
        "Nc o2 g o2 o2 nm w=5u l=1u\nNc2 o2 g o2 o2 nm w=5u l=1u",
    );
    let c = Case::new(&deck);
    compile_mock(&c, "mos4", &["-DGATE_LEAKAGE"]);
    check_miller_loops(&c, "ma", &["nc", "nc2"]);
}

#[cfg(unix)]
#[test]
fn mos_miller_return_survives_the_outer_loop_cut() {
    let single = single_amplifier();
    let closed = single.replace("G1 0 x inp out 1m", "G1 0 x o2 inp 1m");
    let pair = OSDI_PAIR
        .replace(".ac", "Nc o2 g o2 o2 nm w=10u l=1u\n.ac")
        .replace("G1 0 x inp out 1m", "G1 0 x o2 inp 1m");
    let c = mock_mos4_case(&single);
    for (deck, gate) in [(&single, "ma"), (&closed, "ma"), (&pair, "np")] {
        std::fs::write(c.0.join("test.sp"), deck).unwrap();
        check_miller_loops(&c, gate, &["nc"]);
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
    let c = mock_mos4_case(deck);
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
    check_gate_drain_return(
        &c,
        "pre_osdi \"mos4.osdi\"\nMfb out fb 0 0 n w=1u l=1u\n.model n mos4",
        "gate-drain",
    );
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

const AC_COUPLED: &str = include_str!("../../../../tests/fixtures/issues/934/loop.sp");

#[test]
fn phase_margin_starts_a_new_turn_at_the_second_passband() {
    let deck = "two passbands
Vin in 0 dc 0 ac 1
E1 a 0 in fb 13.367
R1 a b 1k
C1 b 0 1n
E2 c 0 b 0 1
L2 c c1 405.28n
R2 c1 d 90.946
C2 d 0 100p
E3 e 0 d 0 1
L3 e e1 405.28n
R3 e1 f 90.946
C3 f 0 100p
E5 i 0 f 0 1
L5 i i1 1u
R5 i1 ret 3
C5 ret 0 40p
Vprobe ret fb 0
.stb Vprobe dec 1000 10k 60meg
.end
";
    let third = deck.replace(
        "E5 i 0 f",
        "E4 h 0 f 0 1\nL4 h h1 405.28n\nR4 h1 j 90.946\nC4 j 0 100p\nE5 i 0 j",
    );
    // The second passband starts on opposite sides of the positive real
    // axis. The lowest margin moves to the last exit with the extra LC.
    for (net, expected, hz, lowest) in [
        (deck, [80.1, 112.9, 116.4], 2.136e6, 80.1),
        (third.as_str(), [73.1, 142.5, 41.1], 25.409e6, 41.1),
    ] {
        let case = Case::new(net);
        let csv = case.cli(&["stb", "test.sp"], 0);
        let margins: Vec<f64> = csv
            .lines()
            .filter_map(|s| s.split(',').nth(6)?.parse().ok())
            .collect();
        assert_eq!(margins.len(), 3);
        for (pm, target) in margins.into_iter().zip(expected) {
            assert!((pm - target).abs() < 0.2, "{pm} vs {target}");
        }
        let r = case.report(&["stb", "--loops"], 0);
        let measured = &r["summary"]["loops"].array()[0];
        assert!((measured["phase_margin_deg"].number() - lowest).abs() < 0.2);
        assert!((measured["unity_gain_hz"].number() - hz).abs() < 2e3);

        let varied = Case::new(&net.replace("ret 3", "ret {agauss(3,0.03,3)}"));
        let mismatch = wave_b::json::parse(
            &varied.cli(&["mismatch", "stb", "test.sp", "--format", "json"], 0),
        );
        let rows = mismatch["rows"].array();
        assert!((rows[0].at(1) - hz).abs() < 2e3);
        assert!((rows[1].at(1) - lowest).abs() < 0.2);
    }
}

#[test]
fn ac_coupled_loop_keeps_the_lowest_margin_and_its_frequency() {
    let two_poles = AC_COUPLED.replace(
        "E4 d 0 c 0 1\nR3 d e 1k\nC3 e 0 159.155n\nE3 y 0 e",
        "E3 y 0 c",
    );
    // Swapping the second RC makes the rising crossing the limiting one.
    let rising = two_poles.replace("R2 b c 1k\nC2 c 0 159.155n", "C2 b c 47n\nR2 c 0 1k");
    for (deck, hz, pm) in [
        (AC_COUPLED, 9761.3, -53.32),
        (&two_poles, 31516.3, 9.77),
        (&rising, 107.445, 9.77),
    ] {
        let report = Case::new(deck).identical(&["stb", "--loops"], 0);
        let l = &report["summary"]["loops"].array()[0];
        assert!((l["unity_gain_hz"].number() - hz).abs() < 0.1);
        assert!((l["phase_margin_deg"].number() - pm).abs() < 0.01);
        if pm > 0. {
            assert!(matches!(l["phase_crossing_hz"], Json::Null));
            assert!(matches!(l["gain_margin_db"], Json::Null));
        } else {
            assert!((l["gain_margin_db"].number() + 22.95).abs() < 0.01);
        }
    }
}

#[test]
fn ac_coupled_mismatch_keeps_frequency_and_phase_derivatives_together() {
    let manual = AC_COUPLED
        .replace("0 fb 1000", "0 q 1000\nVp fb q 0")
        .replace(
            ".end",
            ".param r={1k*agauss(1,0.03,3)}\n.stb Vp dec 100 1 1meg\n.end",
        );
    for (deck, active) in [
        (manual.replace("R2 b c 1k", "R2 b c {r}"), true),
        (manual, false),
    ] {
        let case = Case::new(&deck);
        let report =
            wave_b::json::parse(&case.cli(&["mismatch", "stb", "test.sp", "--format", "json"], 0));
        let rows = report["rows"].array();
        assert!((rows[0].at(1) - 9761.295).abs() < 0.02);
        assert!((rows[1].at(1) + 53.32).abs() < 0.001);
        assert!((rows[2].at(1) + 22.95).abs() < 0.01);
        // Differentiate the three-pole transfer at the falling root
        // with R2 varying by 10 ohms per standardized draw.
        for (row, slope) in rows.iter().zip([-33.759116_f64, 0.063538316]) {
            let expected = if active { slope } else { 0. };
            assert!((row.at(2) - expected.abs()).abs() < 1e-6);
            assert!((row.at(5) - expected).abs() < 1e-6);
        }
    }
}

#[test]
fn lowest_gain_margin_keeps_its_own_phase_crossing() {
    // T = 1000 (jx)^3 / (1+jx)^7. The negative real axis is crossed
    // at atan(x) = pi/14 and 5*pi/14. The latter has higher gain.
    let deck = include_str!("../../../../tests/fixtures/issues/934/multiple.sp");
    let report = Case::new(deck).report(&["stb", "--loops"], 0);
    let l = &report["summary"]["loops"].array()[0];
    assert!((l["phase_crossing_hz"].number() - 2076.6).abs() < 0.1);
    assert!((l["gain_margin_db"].number() + 28.27).abs() < 0.01);
    assert!((l["phase_margin_deg"].number() + 467.4).abs() < 0.01);
    // At the top of this wider grid the gain falls below bridge roundoff.
    // Incidental phase flips there must not abort the resolved projection.
    let manual = deck
        .replace("0 fb 1000", "0 q {agauss(1000,10,1)}\nVp fb q 0")
        .replace(".ac dec 100 1 10meg", ".stb Vp dec 100 1 1t");
    let case = Case::new(&manual);
    let report =
        wave_b::json::parse(&case.cli(&["mismatch", "stb", "test.sp", "--format", "json"], 0));
    let rows = report["rows"].array();
    assert!((rows[1].at(1) + 467.4).abs() < 0.01);
    assert!((rows[2].at(1) + 28.27).abs() < 0.01);
    assert!((rows[2].at(5) + 0.2 / std::f64::consts::LN_10).abs() < 1e-8);
}

#[test]
fn extracted_feedback_matches_explicit_wires_and_manual_tian() {
    let host = include_str!("../../../../tests/fixtures/issues/1324/host.sp");
    let cards = host
        .replace("0 d 20", "0 dg 20")
        .replace("R3 c2 d 1k", "R3 c2 dr 1k")
        .replace(
            "C3 d 0 1p",
            "C3 dc 0 1p\nRw1 d dr 1\nRw2 d dc 1\nRw3 d dg 1",
        );
    let reference = Case::new(&cards).report(&["stb", "--loops"], 0);
    let explicit = &reference["summary"]["loops"].array()[0];
    let case = Case::new(host);
    let probe = host
        .replace("E3 c2", "Vt q c2 0\nE3 q")
        .replace(".ac", ".stb Vt");
    std::fs::write(case.0.join("probe.sp"), probe).unwrap();
    for (file, wires) in [
        (
            "wire.dspf",
            include_str!("../../../../tests/fixtures/issues/1324/wire.dspf"),
        ),
        (
            "wire.spef",
            include_str!("../../../../tests/fixtures/issues/1324/wire.spef"),
        ),
    ] {
        std::fs::write(case.0.join(file), wires).unwrap();
        let r = case.identical(&["stb", "--loops", "--parasitics", file], 0);
        let loops = r["summary"]["loops"].array();
        assert_eq!(loops.len(), 1);
        assert!(r["summary"]["not_analyzed"].array().is_empty());
        let csv = case.cli(&["stb", "--tian", "probe.sp", "--parasitics", file], 0);
        for (key, col) in [("unity_gain_hz", 5), ("phase_margin_deg", 6)] {
            let manual = csv
                .lines()
                .find_map(|s| s.split(',').nth(col)?.parse::<f64>().ok())
                .unwrap();
            let measured = loops[0][key].number();
            assert!((measured / explicit[key].number() - 1.).abs() < 1e-7);
            assert!((measured / manual - 1.).abs() < 1e-7);
        }
        assert!((loops[0]["phase_margin_deg"].number() + 25.).abs() < 0.01);
    }
}

#[test]
fn only_live_extracted_coupling_completes_the_feedback_path() {
    let case = Case::new(&AC_COUPLED.replace("Cc y fb 47n", ""));
    for (file, rc, expected) in [
        (
            "coupling.dspf",
            "*|DSPF 1.3\n*|NET y 0\nCc y fb 47n\n",
            Some(-53.32),
        ),
        ("open.dspf", "*|DSPF 1.3\n*|NET y 0\nCc y fb 0\n", None),
        (
            "tie.spef",
            "*R_UNIT 1 OHM *D_NET y 0 *CONN *P y O *P fb I *RES 1 y fb 0 *END\n",
            Some(-72.78),
        ),
    ] {
        std::fs::write(case.0.join(file), rc).unwrap();
        let r = case.report(&["stb", "--loops", "--parasitics", file], 0);
        let loops = r["summary"]["loops"].array();
        assert_eq!(loops.len(), usize::from(expected.is_some()));
        if let Some(pm) = expected {
            assert!((loops[0]["phase_margin_deg"].number() - pm).abs() < 0.01);
        }
    }
}

#[test]
fn extracted_shared_gate_without_a_deck_port_is_inconclusive() {
    let case = Case::new(CMOS);
    let gates = include_str!("../../../../tests/fixtures/issues/1324/gates.dspf");
    std::fs::write(case.0.join("gates.dspf"), gates).unwrap();
    let r = case.report(&["stb", "--loops", "--parasitics", "gates.dspf"], 5);
    assert_eq!(r["status"].string(), "INCONCLUSIVE");
    assert!(r["summary"]["loops"].array().is_empty());
    let skipped = r["summary"]["not_analyzed"].array();
    assert_eq!(skipped.len(), 1);
    assert!(skipped[0]["reason"]
        .string()
        .contains("no common probe port"));
}

#[test]
fn feedback_through_switch_line_mutual_and_nport_matches_manual_tian() {
    for (load, path) in [
        (
            "10k",
            "S1 x b on 0 sw\nVon on 0 1\n.model sw sw(vt=.5 ron=1k roff=1e9)",
        ),
        ("1k", "T1 x 0 b 0 z0=1k td=10n"),
        ("1k", "L1 x 0 1m\nL2 b 0 1m\nK1 L1 L2 .9"),
        ("10k", "Y1 x 0 b 0 nport file=\"port.s2p\""),
    ] {
        let deck = format!(
            "three poles
G1 0 p b 0 10m
Rp p 0 1k
Cp p 0 1n
E2 u 0 p 0 10
R2 u v 1k
C2 v 0 1n
E3 w 0 v 0 -1
R3 w x 1k
C3 x 0 1n
Rb b 0 {load}
{path}
.ac dec 40 100 100meg
.end"
        );
        let c = Case::new(&deck);
        std::fs::write(
            c.0.join("port.s2p"),
            "# Hz S RI R 50\n0 .5 0 .5 0 .5 0 .5 0\n1e10 .5 0 .5 0 .5 0 .5 0\n",
        )
        .unwrap();
        let r = c.identical(&["stb", "--loops"], 0);
        let loops = r["summary"]["loops"].array();
        assert_eq!(loops.len(), 1, "{path}");
        let pm = loops[0]["phase_margin_deg"].number();
        let manual = deck
            .replace("p b 0 10m", "p q 0 10m\nVp b q 0")
            .replace(".ac", ".stb Vp");
        std::fs::write(c.0.join("manual.sp"), manual).unwrap();
        let csv = c.cli(&["stb", "--tian", "manual.sp"], 0);
        let hand = csv
            .lines()
            .skip(1)
            .filter_map(|s| s.split(',').nth(6)?.parse::<f64>().ok())
            .min_by(f64::total_cmp)
            .unwrap();
        assert!(
            pm < -40. && (pm - hand).abs() < 1e-8,
            "{path}: {pm} vs {hand}"
        );
    }
}

#[test]
fn jfet_gate_is_a_control_but_switch_control_is_frozen() {
    let c = Case::new(
        "JFET
Vdd dd 0 10
R1 dd d 1k
J1 d g 0 jf
Rf d g 100k
Rg g 0 1k
C1 d 0 1n
.model jf njf(vto=-2 beta=.002)
.ac dec 40 100 100meg
.end",
    );
    let r = c.identical(&["stb", "--loops"], 0);
    let pin = &r["summary"]["loops"].array()[0]["break_pin"];
    assert_eq!(pin["terminal"].string(), "gate");
    assert_eq!(pin["device"].string(), "j1");
    let no_feedback = AMP.replace(
        "Rfb out fb 1k",
        "S1 fb 0 out 0 sw\n.model sw sw(vt=.5 ron=1k roff=1meg)",
    );
    let r = Case::new(&no_feedback).identical(&["stb", "--loops"], 0);
    assert!(r["summary"]["loops"].array().is_empty());
}

#[test]
fn loop_control_through_mos_bulk_matches_manual_probe() {
    let deck = "body bias
VDD vdd 0 1.8
VG g 0 0.75
R1 vdd d 20k
M1 d g 0 b mn w=10u l=1u
.model mn nmos level=1 vto=0.5 kp=200u gamma=0.6 phi=0.7
G1 0 b d ref 1m
VREF ref 0 1.0
Rb b 0 100k
Cb b 0 1p
Cd d 0 1p
.ac dec 50 1 10g
.end";
    let report = Case::new(deck).report(&["stb", "--loops"], 0);
    let loops = report["summary"]["loops"].array();
    assert_eq!(loops.len(), 1);
    let l = &loops[0];
    assert_eq!(l["break_pin"]["terminal"].string(), "bulk");
    let manual = deck
        .replace("b d ref", "b cut ref")
        .replace(".ac", "Vp d cut 0\n.stb Vp");
    let csv = Case::new(&manual).cli(&["stb", "--tian", "test.sp"], 0);
    let pm = csv
        .lines()
        .skip(1)
        .find_map(|s| s.split(',').nth(6)?.parse::<f64>().ok())
        .unwrap();
    assert!((pm - 9.51).abs() < 0.05);
    assert!((l["phase_margin_deg"].number() - pm).abs() < 0.01);
    let off = Case::new(&deck.replace("gamma=0.6", "gamma=0")).report(&["stb", "--loops"], 0);
    assert!(off["summary"]["loops"].array().is_empty());
}

#[cfg(unix)]
#[test]
fn loop_control_on_fourth_osdi_pin() {
    // The negative control drives the negative output with gm = 1 uS.
    let c = Case::new(
        "four-pin transconductor
pre_osdi vccs.osdi
.model amp vccs
N1 0 0 out fb amp
R1 out 0 10meg
C1 out 0 1p
Rf out fb 1k
.ac dec 40 1 1G
.end",
    );
    compile_mock(&c, "vccs", &[]);
    let report = c.report(&["stb", "--loops"], 0);
    let loops = report["summary"]["loops"].array();
    assert_eq!(loops.len(), 1);
    assert_eq!(loops[0]["break_pin"]["node"].string(), "fb");
    assert!((loops[0]["dc_gain"].number() - 10.).abs() < 1e-4);
}

#[test]
fn resonant_loop_with_subunity_dc_gain_keeps_positive_entry_margin() {
    // T = 0.8 / (1 + sRC + s²LC). The two unity roots have phases
    // -11.14 and -147.38 degrees, both on the initial lag branch.
    let deck = "resonant feedback
V1 in 0 0 ac 1
E1 e 0 in fb 0.8
L1 e x 10u
R1 x out 33.333
C1 out 0 1n
Vprobe out fb 0
.stb Vprobe dec 200 1k 100meg
.end";
    let c = Case::new(deck);
    let csv = c.cli(&["stb", "test.sp"], 0);
    let pm: Vec<f64> = csv
        .lines()
        .skip(1)
        .filter_map(|row| row.split(',').nth(6)?.parse().ok())
        .collect();
    assert_eq!(pm.len(), 2);
    assert!((pm[0] - 168.86).abs() < 0.02, "{pm:?}");
    assert!((pm[1] - 32.62).abs() < 0.02, "{pm:?}");
    let report = c.report(&["stb", "--loops"], 0);
    let l = &report["summary"]["loops"].array()[0];
    assert!((l["phase_margin_deg"].number() - pm[1]).abs() < 1e-8);
    assert!((l["unity_gain_hz"].number() - 2.059e6).abs() < 1e3);

    let varied = Case::new(&deck.replace("33.333", "{agauss(33.333,1,3)}"));
    let report =
        wave_b::json::parse(&varied.cli(&["mismatch", "stb", "test.sp", "--format", "json"], 0));
    assert!((report["rows"].array()[1].at(1) - 32.62).abs() < 0.02);
    let mc = varied.cli(
        &[
            "mc",
            "test.sp",
            "--analysis",
            "stb",
            "--runs",
            "4",
            "--seed",
            "1",
            "--spec",
            "phase_margin_deg > 20",
        ],
        0,
    );
    assert!(mc.lines().last().unwrap().ends_with(",4,1"), "{mc}");
    // Isolate the rising crossing, then include both roots so the lower
    // margin selects the exit. Differentiate |1 - w²LC + jwRC|² = 0.8²
    // along each root to check the sign and magnitude of dPM/dR.
    let param = deck.replace("R1 x out 33.333", ".param r=33.333\nR1 x out {r}");
    let design = |net: &str| {
        wave_b::json::parse(&Case::new(net).cli(
            &[
                "sens",
                "test.sp",
                "--design",
                "r",
                "--probe",
                "pm",
                "--analysis",
                "stb",
            ],
            0,
        ))
    };
    let entry = design(&param.replace("100meg", "1meg"));
    let payload = &entry["payload"];
    assert!((payload["values"].at(0) - pm[0]).abs() < 0.001);
    assert!((payload["parameters"].array()[0]["derivatives"].at(0) + 0.364312).abs() < 1e-5);

    let full = design(&param);
    let payload = &full["payload"];
    assert!((payload["values"].at(0) - 32.619741).abs() < 0.001);
    assert!((payload["parameters"].array()[0]["derivatives"].at(0) - 1.016318).abs() < 1e-5);
}

#[test]
fn issue_1383_margins_resolve_notches_and_subgrid_tank_peaks() {
    let notch = "LC trap
E1 n1 0 0 fb 2
R1 n1 n2 1k
Ltrap n2 ntrap 1m
Ctrap ntrap 0 1n
Cpole n2 0 10n
E2 ret 0 n2 0 1
Vprobe ret fb 0";
    let report = Case::new(notch).report(&["stb", "--loops"], 0);
    let l = &report["summary"]["loops"].array()[0];
    assert!((l["phase_margin_deg"].number() - 120.).abs() < 0.1, "{l:?}");
    assert!((l["unity_gain_hz"].number() - 25e3).abs() < 100.);

    let manual = format!(
        "{}\n.stb Vprobe dec 20 1e3 1e7",
        notch.replace("fb 2", "fb 10")
    );
    let csv = Case::new(&manual).cli(&["stb", "test.sp"], 0);
    assert_eq!(csv.lines().count(), 82);
    let crossings: Vec<_> = csv
        .lines()
        .skip(1)
        .filter_map(|line| {
            let mut fields = line.split(',').skip(5);
            Some((
                fields.next()?.parse::<f64>().ok()?,
                fields.next()?.parse::<f64>().ok()?,
            ))
        })
        .collect();
    assert_eq!(crossings.len(), 3);
    let (hz, pm) = crossings[1];
    assert!(
        (hz - 163.1e3).abs() < 100. && (pm - 95.76).abs() < 0.1,
        "{crossings:?}"
    );

    // Both unity crossings lie inside one coarse interval at Q = 150.
    let tank = Case::new(
        "positive feedback
V1 in 0 dc 0 ac 1
Rs in fb 1meg
G1 0 out fb 0 2m
L1 out 0 100n
C1 out 0 25.8969p
Rp out 0 9320.9
E1 e 0 out 0 0.107288
R1 e fb 1k",
    );
    let report = tank.report(&["stb", "--loops"], 0);
    let l = &report["summary"]["loops"].array()[0];
    assert!((l["gain_margin_db"].number() + 6.).abs() < 0.05, "{l:?}");
    assert!((l["phase_margin_deg"].number() + 60.).abs() < 0.1, "{l:?}");
}
