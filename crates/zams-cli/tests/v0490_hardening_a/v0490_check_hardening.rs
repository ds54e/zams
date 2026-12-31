//! Black-box checks on the elaborated circuit and fitted channel.
#![forbid(unsafe_code)]

use crate::{
    cold_cli::Bench,
    json::{self, Json},
};
use std::fs;

fn check(b: &Bench, args: &[&str], exit: i32) -> String {
    let mut command = b.command(&["check"]);
    if let Some(pair) = args.windows(2).find(|a| a[0] == "--threads") {
        command.env("RAYON_NUM_THREADS", pair[1]);
    }
    let output = command.args(args).arg("--json").output().unwrap();
    assert_eq!(output.status.code(), Some(exit), "{args:?}: {output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    let doc = json::parse(&text);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["exit_code"].number(), f64::from(exit));
    text
}

fn erc(b: &Bench, rules: &str, extra: &[&str], exit: i32) -> Json {
    let run = |threads| {
        let mut args = vec!["--erc", "case.sp", "--rules", rules, "--threads", threads];
        args.extend_from_slice(extra);
        let text = check(b, &args, exit);
        assert_eq!(
            json::parse(&text)["provenance"]["threads"].number(),
            threads.parse::<f64>().unwrap()
        );
        // Only the worker count in provenance may differ (see docs/contract.md).
        text.replacen(&format!(r#""threads":{threads}"#), r#""threads":1"#, 1)
    };
    let one = run("1");
    assert_eq!(one, run("4"));
    json::parse(&one)
}

fn hits(doc: &Json) -> Vec<&str> {
    let names: Vec<_> = doc["checks"]
        .array()
        .iter()
        .filter(|c| matches!(c["object"], Json::String(_)))
        .map(|c| c["object"].string())
        .collect();
    assert_eq!(doc["summary"]["violations"].number(), names.len() as f64);
    names
}

fn highz(body: &str, limit: &str, exit: i32) -> Json {
    let b = Bench::new();
    b.deck(&format!("Vdd dd 0 1\n{body}\n.tran 100p 2n"));
    erc(&b, "dyn_highz", &["--node", "o", "--g-min", limit], exit)
}

fn check_gth(d: &Json, expected: f64) {
    assert_eq!(hits(d), ["o"]);
    let hit = &d["checks"].array()[1];
    let actual = hit["value"].number();
    assert_eq!(hit["unit"].string(), "S");
    assert!((actual - expected).abs() <= 1e-12 * expected, "{hit:?}");
    assert!(hit["dwell_s"].number() >= 1e-9);
    for term in ["G_th", "strongest path"] {
        assert!(hit["reason"].string().contains(term));
    }
}

#[test]
fn erc_highz_series_resistance_and_shortest_path_witness() {
    // Every edge exceeds 1 mS, but the chain gives only 5/6 mS.
    let chain = "R1 o a 400\nR2 a b 400\nR3 b dd 400";
    let d = highz(chain, "1m", 1);
    check_gth(&d, 1. / 1200.);
    let reason = d["checks"].array()[1]["reason"].string();
    assert!(
        reason.contains("o -[r1]-> a -[r2]-> b -[r3]-> dd"),
        "{reason}"
    );
    // The strongest individual path is now the direct 1.1 kOhm branch.
    let d = highz(&format!("{chain}\nR4 o 0 1100"), "2m", 1);
    check_gth(&d, 1. / 1200. + 1. / 1100.);
    assert!(d["checks"].array()[1]["reason"]
        .string()
        .contains("o -[r4]-> 0"));
}

#[test]
fn erc_highz_ltra_has_finite_dc_series_resistance() {
    let line = ".model cable ltra(len=2 r=1k l=250n c=100p)";
    let body = format!("O1 o 0 dd 0 cable\n{line}");
    check_gth(&highz(&body, "1m", 1), 0.5e-3);
    highz(&body, "0.5m", 0);
    // Neither a shared nor a separate return lets O1 clamp x for T1.
    for drive in ["O1 dd 0 x 0 cable", "Vr r 0 0\nO1 dd 0 x r cable"] {
        let cascade = format!("{drive}\n{line}\nT1 x 0 o dd z0=50 td=1n");
        highz(&cascade, "1m", 5);
    }
}

#[test]
fn erc_highz_parallel_paths_ties_and_threshold_guard() {
    highz("Ra o dd 2k\nRb o 0 2k", "1m", 0);
    // Neither individual two-resistor path can certify this drive.
    highz("Ra o a 1k\nRb a dd 1k\nRc o b 1k\nRd b 0 1k", "1m", 0);
    highz("Voffset o a .1\nL1 a b 1n\nR1 b 0 1k", "1m", 0);
    highz("Rwire o a 0\nR1 a dd 1k", "1m", 0);
    highz("R1 o dd 1000.0000005", "1m", 0);
    highz("R1 o dd 1000.000002", "1m", 1);
    highz("C1 o 0 1p\nR1 o 0 1t", "0", 0);
}

#[test]
fn erc_highz_unbalanced_bridge_has_exact_driving_point_conductance() {
    // With a 1 V test source, a = 4/7 V and b = 3/7 V. The sum of
    // incident conductances is 1.5 mS and the best path is 1/3 mS.
    let bridge = "R1 o a 1k\nR2 a 0 2k\nR3 o b 2k\nR4 b 0 1k\nR5 a b 1k";
    highz(bridge, "710u", 0);
    check_gth(&highz(bridge, "720u", 1), 5e-3 / 7.);
}

#[test]
fn erc_highz_picosiemens_survive_a_kilosiemens_contact() {
    let body = "Rcontact o a 1m\nR1 a 0 1t\nR2 o 0 2t\nC1 o 0 1p";
    highz(body, "1.49p", 0);
    check_gth(&highz(body, "1.51p", 1), 1. / (1e12 + 1e-3) + 0.5e-12);
}

#[test]
fn erc_highz_uses_channel_tangents_in_saturation_and_subthreshold() {
    // Saturation Id/Vds greatly exceeds lambda * beta * Vov^2 / 2.
    for pins in ["o g 0", "0 g o"] {
        let body = format!(
            "Vg g 0 .8\nR1 dd o 1k\nM1 {pins} 0 mn w=1u l=1u
.model mn nmos level=1 vto=.4 kp=1m lambda=.1"
        );
        check_gth(&highz(&body, "1.04m", 1), 1.008e-3);
    }
    for (pins, options) in [("o b 0", ""), ("0 b o", ""), ("o b 0", ".option gmin=1m")] {
        let body = format!(
            "Vb b 0 .6\nR1 dd o 1k\nQ1 {pins} np\n.model np npn(is=1e-14 bf=100)\n{options}"
        );
        highz(&body, "1.01m", 1);
    }
    // BSIM4 has finite subthreshold gds even though Vgs < Vth0.
    let weak = "Vg g 0 .35\nM1 o g 0 0 mn w=10u l=1u\nC1 o 0 1p
.model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186";
    highz(weak, "1n", 0);
    highz(weak, "1m", 1);
}

#[test]
fn erc_highz_includes_device_access_resistance() {
    // Zero Vds gives a 60 mS intrinsic channel between two 1 kOhm contacts.
    let mos = "M1 o dd 0 0 mn w=1u l=1u\nC1 o 0 1p
.model mn nmos level=1 vto=.4 kp=.1 rd=1k rs=1k";
    check_gth(&highz(mos, "1m", 1), 1. / (2000. + 1. / 0.06));
    let diode = "D1 dd o dm\n.model dm d(is=1e-14 rs=2k)\nR1 o 0 1k";
    highz(diode, "1.4m", 0);
    highz(diode, "1.5m", 1);
    // Both junctions conduct. Only the C-E path crosses both contacts.
    // B-C reaches the clamped base through Rc alone, giving 1.916 mS
    // in total with the 1 mS pull-down.
    let bjt = "Vb b 0 .8\nR1 o 0 1k\nQ1 o b 0 np
.model np npn(is=1e-14 bf=100 rc=1k re=1k)";
    highz(bjt, "1.91m", 0);
    highz(bjt, "1.92m", 1);
    // A shared 5 kohm base contact reduces the total to 1.437 mS.
    let shared = bjt.replace("bf=100", "bf=100 rb=5k");
    highz(&shared, "1.4m", 0);
    highz(&shared, "1.5m", 1);
}

#[test]
fn erc_highz_duration_tracks_the_conductance_crossing() {
    // At zero Vds, 1 uS + beta * (Vgs - Vth) reaches 101 uS at 0.5 V.
    for (rise, exit) in [("1.998n", 0), ("2.002n", 1)] {
        let body = format!(
            "Vg g 0 pwl(0 0 {rise} 1)\nR1 o 0 1meg\nM1 o g 0 0 mn w=1u l=1u
.model mn nmos level=1 vto=.4 kp=1m"
        );
        highz(&body, "101u", exit);
    }
}

#[test]
fn erc_highz_excludes_numerical_leakage_and_storage() {
    let body = ".option gmin=1m\nR1 o 0 10meg\nC1 o dd 1p\nM1 o 0 0 0 mn w=1u l=1u
.model mn nmos level=1 vto=.4 kp=1m";
    check_gth(&highz(body, "1u", 1), 1e-7);
    highz(
        "S1 o 0 dd 0 sw\n.model sw sw(ron=1k roff=1g vt=.5)",
        "1m",
        0,
    );
    highz("D1 dd o dm\n.model dm d(is=1e-14)\nR1 o 0 1k", "2m", 0);
}

#[test]
fn erc_highz_brackets_unknown_conductance_at_both_rayleigh_limits() {
    // Opening B1 leaves 250 uS. Shorting it adds at most 500 uS.
    let body = "B1 x 0 i=v(x)*1m\nR1 o x 2k\nR2 o 0 4k";
    highz(body, "250u", 0);
    let unknown = highz(body, "750u", 5);
    assert_eq!(unknown["diagnostics"].array()[0]["object"].string(), "b1");
    assert!(hits(&unknown).is_empty());
    let fail = highz(body, "800u", 1);
    check_gth(&fail, 750e-6);
    assert!(fail["checks"].array()[1]["reason"]
        .string()
        .contains("G_th <="));
}

#[test]
fn erc_highz_large_components_still_use_both_screens() {
    let mut chain = String::from("R0 o a0 1k\n");
    for i in 1..300 {
        chain.push_str(&format!("R{i} a{} a{i} 1k\n", i - 1));
    }
    let loaded = format!("{chain}R300 a299 0 1k");
    highz(&loaded, "1u", 0);
    highz(&loaded, "2m", 1);
    let unknown = highz(&loaded, "0.5m", 5);
    assert!(unknown["checks"].array()[0]["reason"]
        .string()
        .contains("mesh limit"));
    // Shorting the whole free component leaves only the two leakage paths.
    let leaky =
        format!("{chain}Soff a299 0 0 dd sw\n.model sw sw(ron=10 roff=1g vt=.5)\nRleak a200 dd 2g");
    let failed = highz(&leaky, "2n", 1);
    check_gth(&failed, 1.5e-9);
    assert!(failed["checks"].array()[1]["reason"]
        .string()
        .contains("G_th <="));
    highz(&leaky, "1.25n", 5);
}

const STATIC: &str = "floating_gate,level_shifter,bulk_diode";

#[test]
fn gate_drive_requires_output_conductance_from_a_current_source() {
    let b = Bench::new();
    let deck = |drive: &str| {
        b.deck(&format!(
            "V1 a 0 1\n{drive}\nRL q a 1k\nM1 q o 0 0 nm w=1u l=1u\nC1 o 0 1f
.model nm nmos level=1 vto=0.5 kp=200u
.tran 0.1n 3n"
        ))
    };
    for drive in ["G1 a o a o 1m", "G1 a o o a -1m"] {
        deck(drive);
        erc(&b, "floating_gate,dyn_highz", &[], 0);
        let high = erc(&b, "dyn_highz", &["--node", "o", "--g-min", "2m"], 1);
        assert_eq!(hits(&high), ["o"]);
    }
    for drive in ["G1 a o a 0 1m", "G1 a o a o 0", "B1 a o i=1u"] {
        deck(drive);
        assert_eq!(hits(&erc(&b, "floating_gate", &[], 1)), ["m1"]);
    }
    for (drive, name) in [
        ("G1 a o cur='v(a,o)*1m'", "g1"),
        ("B1 a o i=v(a,o)*1m", "b1"),
    ] {
        deck(drive);
        for rule in ["floating_gate", "dyn_highz"] {
            let d = erc(&b, rule, &[], 5);
            assert!(hits(&d).is_empty());
            assert_eq!(d["diagnostics"].array()[0]["object"].string(), name);
        }
        erc(&b, "dyn_highz", &["--node", "a"], 0);
        deck(&format!("{drive}\nR1 a o 1k"));
        erc(&b, "floating_gate,dyn_highz", &[], 0);
    }
}

#[test]
fn issue_1316_gate_drive_follows_the_passive_net_to_the_source() {
    let b = Bench::new();
    let deck = |drive: &str| {
        b.deck(&format!(
            "V1 a 0 1
{drive}
Rgate x o 100
M1 a o 0 0 nm w=1u l=1u
C1 o 0 1f
.model nm nmos level=1 vto=0.5 kp=200u
Rweak w 0 10g
.tran 0.1n 3n"
        ))
    };
    let rules = "floating_gate,dyn_highz";
    for drive in ["Rfeed a x 1k", "Gfeed a x a x 1m"] {
        deck(drive);
        erc(&b, rules, &["--node", "o"], 0);
        // The DC path still exists at the strict dynamic threshold.
        let d = erc(&b, rules, &["--node", "o", "--g-min", "1m"], 1);
        assert_eq!(hits(&d), ["o"]);
    }
    for (drive, source) in [
        ("Gfeed a x cur='v(a,x)*1m'", "gfeed"),
        ("Bfeed a x i=v(a,x)*1m", "bfeed"),
    ] {
        deck(drive);
        let d = erc(&b, rules, &["--node", "o"], 5);
        assert!(hits(&d).is_empty());
        for rule in ["floating_gate", "dyn_highz"] {
            let diag = d["diagnostics"]
                .array()
                .iter()
                .find(|d| d["code"].string() == rule)
                .unwrap();
            assert_eq!(diag["object"].string(), source);
            assert_eq!(diag["line"].number(), 3.);
        }
        // Uncertainty on x must not hide a separate high-impedance node.
        assert_eq!(hits(&erc(&b, "dyn_highz", &["--node", "w"], 1)), ["w"]);
    }
}

#[test]
fn jfet_gate_capacitance_is_independent_of_unrelated_diodes() {
    let b = Bench::new();
    for extra in ["", "D1 far 0 dd\nR2 far 0 1k\n.model dd d cjo=1f"] {
        b.deck(&format!(
            "V1 a 0 -2\nR1 a b 1k\nJ1 0 b 0 jn
.model jn njf vto=-1 cgs=1p cgd=1p pb=1
{extra}\n.tran 1n 10n"
        ));
        let d = erc(&b, "dyn_nodecap", &["--node", "b", "--cap-max", "0.1p"], 1);
        assert_eq!(hits(&d), ["b"]);
        let cap = d["checks"].array()[1]["value"].number();
        assert!((cap - 2e-12 / 3_f64.sqrt()).abs() < 1e-20, "{cap}");
        erc(
            &b,
            "dyn_nodecap",
            &["--node", "b", "--cap-min", "1p", "--cap-max", "2p"],
            0,
        );
    }
}

const JFET_DRIVE: &str = "Vd d 0 1
Vg g 0 1
J1 d g o jn
M1 q o 0 0 nm w=1u l=1u
R1 q d 1k
.model nm nmos level=1 vto=0.5 kp=200u
.model jn njf vto=-2 beta=1m
.tran 0.1n 20n";

#[test]
fn jfet_channel_drives_a_mos_gate_only_above_the_dynamic_threshold() {
    let b = Bench::new();
    for model in ["njf", "pjf"] {
        let deck = JFET_DRIVE.replace("njf", model);
        b.deck(&deck);
        assert!(hits(&erc(&b, "floating_gate,dyn_highz", &[], 0)).is_empty());
        // Vds = Vgs = 0. The zero-bias channel conductance is 4 mS.
        erc(&b, "dyn_highz", &["--node", "o", "--g-min", "3m"], 0);
        let high = erc(&b, "dyn_highz", &["--node", "o", "--g-min", "5m"], 1);
        assert_eq!(hits(&high), ["o"]);
        b.deck(&deck.replace("vto=-2", "vto=2"));
        assert_eq!(hits(&erc(&b, "dyn_highz", &["--node", "o"], 1)), ["o"]);
    }
}

mod channel_drive {
    use super::*;

    fn highz_threshold(b: &Bench, body: &str, low: &str, high: &str) {
        b.deck(&format!("{body}\n.tran 100p 3n"));
        let run = |g, exit| erc(b, "dyn_highz", &["--node", "o", "--g-min", g], exit);
        run(low, 0);
        assert_eq!(hits(&run(high, 1)), ["o"]);
    }

    #[test]
    fn erc_highz_uses_channel_tangents_in_saturation_and_subthreshold() {
        let b = Bench::new();
        // At 0.4 V overdrive, the saturated channel contributes 8 µS.
        // Check both the loaded output and the channel alone in either orientation.
        for pins in ["o g 0", "0 g o"] {
            let mos = format!(
                "Vg g 0 .8\nM1 {pins} 0 mn w=1u l=1u
.model mn nmos level=1 vto=.4 kp=1m lambda=.1"
            );
            highz_threshold(
                &b,
                &format!("Vdd dd 0 1\nR1 dd o 1k\n{mos}"),
                ".99m",
                "1.04m",
            );
            highz_threshold(&b, &format!("I1 0 o 88u\n{mos}"), "7.99u", "8.01u");
        }
        for (pins, options) in [("o b 0", ""), ("0 b o", ""), ("o b 0", ".option gmin=1m")] {
            let body = format!(
                "Vdd dd 0 1\nVb b 0 .6\nR1 dd o 1k\nQ1 {pins} np
.model np npn(is=1e-14 bf=100)\n{options}"
            );
            highz_threshold(&b, &body, ".99m", "1.01m");
        }
        // BSIM4 has finite subthreshold gds even though Vgs < Vth0.
        highz_threshold(
            &b,
            "Vg g 0 .35\nM1 o g 0 0 mn w=10u l=1u\nC1 o 0 1p
.model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186",
            "1n",
            "1m",
        );
    }

    #[test]
    fn dyn_highz_distinguishes_channel_slope_from_bias_current() {
        let b = Bench::new();
        let loaded = |device: &str, low, high| {
            highz_threshold(&b, &format!("Vdd dd 0 3\nR1 dd o 1k\n{device}"), low, high);
        };
        // A saturated FET draws 1.75 mA at 1.25 V (1.4 mS secant)
        // with zero channel slope. Only the 1 kΩ load sets the threshold.
        for device in [
            "Vg g 0 1\nM1 o g 0 0 n w=1u l=1u\n.model n nmos level=1 vto=.5 kp=14m",
            "J1 0 0 o j\n.model j njf vto=-1 beta=1.75m",
        ] {
            loaded(device, ".99m", "1.01m");
        }
        // A gate shorted to the source keeps Vgs fixed as the load moves.
        highz_threshold(
            &b,
            "Vdd dd 0 3\nJ1 dd o o j\nR1 o 0 1k\n.model j njf vto=-1 beta=1.75m",
            ".99m",
            "1.01m",
        );
        highz_threshold(
            &b,
            "Vdd dd 0 3\nJ1 o g dd j\nRG o g 100\nR1 o 0 1k\n.model j njf vto=-1 beta=1.75m",
            ".99m",
            "1.01m",
        );
        // With channel-length modulation and two copies, Id = 1.5 mA
        // times (1 + Vds / 1 V). The 1.5 mS slope now exceeds the load.
        for device in [
            "Vg g 0 1\nM1 0 g o 0 n w=1u l=1u m=2\n.model n nmos level=1 vto=.5 kp=6m lambda=1",
            "J1 o 0 0 j m=2\n.model j njf vto=-.5 beta=3m lambda=1",
        ] {
            loaded(device, "1.49m", "1.51m");
        }
        // At Vgs = 0.4 V a 10 µV central difference gives 0.30 µS,
        // compared with a 1.15 µS secant. Reverse D/S to check orientation.
        highz_threshold(
            &b,
            "Vdd dd 0 1.8
R1 dd o 1meg
Vg g 0 .4
M1 0 g o 0 n w=200u l=1u
.model n nmos level=54 vth0=.5 k1=.53 k2=-.0186",
            ".99u",
            "1.01u",
        );
    }

    #[test]
    fn dyn_highz_distinguishes_collector_and_emitter_drive() {
        let b = Bench::new();
        let deck = |body: &str| format!("Vdd dd 0 3\n.model qn npn is=1e-15 bf=100\n{body}");
        // With no Early effect and no net charging current, a 1.81 mA
        // collector bias contributes no drive beyond the 1 kΩ pull-up.
        highz_threshold(
            &b,
            &deck("Vb b 0 .73\nQ1 o b 0 qn\nR1 dd o 1k"),
            ".99m",
            "1.01m",
        );
        // At 113 µA the follower sees about 4.4 mS looking into the
        // emitter. A collector tied to the base also sees the gm term.
        highz_threshold(
            &b,
            &deck("Vb b 0 1.8\nQ1 dd b o qn\nR1 o 0 10k"),
            "1m",
            "5m",
        );
        highz_threshold(&b, &deck("Q1 o o 0 qn\nR1 dd o 1k"), "10m", "100m");

        // An unresolved collector supply affects the follower output.
        // Uncertainty on the emitter cannot hide a high-impedance collector.
        let follower = |drive| {
            deck(&format!(
                "Vb b 0 1.8\nR1 dd c 2k\nQ1 c b o qn\nR2 o 0 10k\n{drive}\n.tran 100p 3n"
            ))
        };
        b.deck(&follower("B1 dd c i=v(dd,c)*1m"));
        let d = erc(&b, "dyn_highz", &["--node", "o", "--g-min", "1m"], 5);
        assert_eq!(d["diagnostics"].array()[0]["object"].string(), "b1");
        b.deck(&follower("B1 o 0 i=v(o)*1u"));
        let d = erc(&b, "dyn_highz", &["--node", "c", "--g-min", "1m"], 1);
        assert_eq!(hits(&d), ["c"]);
    }
}

#[test]
fn jfet_gate_is_separate_and_unavailable_channel_bias_is_located() {
    let b = Bench::new();
    b.deck(&JFET_DRIVE.replace("d g o jn", "d o g jn"));
    assert_eq!(hits(&erc(&b, "floating_gate", &[], 1)), ["m1"]);

    b.deck(&JFET_DRIVE.replace("beta=1m", "beta=1m rd=10"));
    let unknown = erc(&b, "dyn_highz", &["--node", "o"], 5);
    assert!(hits(&unknown).is_empty());
    assert_eq!(unknown["diagnostics"].array()[0]["object"].string(), "j1");
    erc(&b, "dyn_highz", &["--node", "d"], 0);
}

const MIXED: &str = ".model n nmos level=1 vto=.4 kp=150u
.model p pmos level=54 vth0=-.5 k1=.53 k2=-.0186
.model q npn(is=1e-14 bf=1)
.model d d(is=1e-14)
.subckt cell v g b
Mp 0 g v v p w=1.1u l=160n
Mn v g 0 0 n w=1u l=1u
Q1 b b 0 q
D1 b 0 d
.ends
Vdd dd 0 1.8
Vb bias 0 .65
X1 dd 0 0 cell
X2 dd dd bias cell";

#[test]
fn mixed_instances_keep_family_ordinals_across_subcircuits() {
    let b = Bench::new();
    b.deck(&format!("{MIXED}\n.tran 100p 2n"));
    assert!(hits(&erc(&b, STATIC, &[], 0)).is_empty());
    let paths = erc(&b, "dyn_dcpath", &["--i-min", "10u"], 1);
    assert_eq!(hits(&paths), ["x1.mp", "x2.d1", "x2.mn", "x2.q1"]);
    let caps = erc(&b, "dyn_nodecap", &["--node", "dd", "--cap-max", "0"], 1);
    assert_eq!(hits(&caps), ["dd"]);
    assert!(caps["checks"].array()[1]["value"].number() > 0.);

    b.deck(
        &MIXED
            .replace("0 g v v p", "0 g v 0 p")
            .replace("v g 0 0 n", "v g 0 v n"),
    );
    let bulk = erc(&b, "bulk_diode", &[], 1);
    assert_eq!(hits(&bulk), ["x1.mn", "x1.mp", "x2.mn", "x2.mp"]);
    b.deck(&MIXED.replace("X2 dd dd", "X2 dd bias"));
    let level = erc(&b, "level_shifter", &[], 1);
    assert_eq!(hits(&level), ["x2.mp"]);
    assert_eq!(level["checks"].array()[1]["max"].number(), 0.5);
    b.deck(
        &MIXED
            .replace("X2 dd dd", "X2 dd bias")
            .replace("Vdd dd 0 1.8", "Vdd 0 dd -1.8"),
    );
    assert_eq!(hits(&erc(&b, "level_shifter", &[], 1)), ["x2.mp"]);
}

#[test]
fn floating_gates_follow_dc_islands_and_report_each_definition() {
    let b = Bench::new();
    let island = MIXED.replace("X1 dd 0", "X1 dd gate");
    let body = format!("{island}\nDsig gate island d\nC1 island 0 1p");
    b.deck(&body);
    let d = erc(&b, "floating_gate", &[], 1);
    assert_eq!(hits(&d), ["x1.mn", "x1.mp"]);
    let locations: Vec<_> = d["diagnostics"]
        .array()
        .iter()
        .map(|diag| (diag["object"].string(), diag["line"].number()))
        .collect();
    assert_eq!(locations, [("x1.mp", 7.), ("x1.mn", 8.)]);
    b.deck(&format!("{body}\nRweak island 0 1t"));
    erc(&b, "floating_gate", &[], 0);
}

#[test]
fn zero_geometry_identifies_the_expanded_device_and_dimension() {
    let b = Bench::new();
    b.deck(&MIXED.replace("p w=1.1u", "p w=0 w=1.1u"));
    erc(&b, STATIC, &[], 0);
    for (model, name) in [("p", "x1.mp"), ("n", "x1.mn")] {
        for (key, geometry) in [("w", "w=0 l=160n"), ("l", "w=1u l=0")] {
            let original = if model == "p" {
                "p w=1.1u l=160n"
            } else {
                "n w=1u l=1u"
            };
            b.deck(&MIXED.replace(original, &format!("{model} {geometry}")));
            let d = erc(&b, STATIC, &[], 3);
            let diag = &d["diagnostics"].array()[0];
            assert_eq!(diag["object"].string(), name);
            assert!(diag["message"].string().contains(&format!("{key}=0")));
            assert!(diag["file"].string().ends_with("case.sp"));
            assert!(d["checks"].array().is_empty());
        }
    }
}

#[test]
fn tied_terminals_carry_one_external_current() {
    let b = Bench::new();
    // At 650 mV with beta=1, C and B each draw 0.82 mA from the same rail.
    b.deck(".model q npn(is=1e-14 bf=1)\nV1 a 0 .65\nQ1 a a 0 q\n.tran 100p 2n");
    assert_eq!(hits(&erc(&b, "dyn_dcpath", &[], 1)), ["q1"]);
    erc(&b, "dyn_dcpath", &["--i-min", "1.7m"], 0);
}

#[test]
fn jumper_uses_its_series_current_even_with_zero_voltage_drop() {
    let b = Bench::new();
    for (r, exit) in [("200", 1), ("2k", 0)] {
        b.deck(&format!(
            "Vdd dd 0 1\nRwire dd n 0\nRload n 0 {r}\n.tran 100p 2n"
        ));
        let result = erc(&b, "dyn_dcpath", &[], exit);
        if exit == 1 {
            assert_eq!(hits(&result), ["rload", "rwire"]);
        }
    }
    b.deck("Vdd dd 0 1\nRshort dd 0 0\n.tran 100p 2n");
    assert_eq!(hits(&erc(&b, "dyn_dcpath", &[], 1)), ["rshort"]);
}

#[test]
fn contradictory_supplies_cannot_pass_static_checks() {
    let b = Bench::new();
    for body in ["Vbad dd dd 1", "Vbad dd 0 2", "Vbad 0 0 1", "Rshort dd 0 0"] {
        b.deck(&format!("Vdd dd 0 1\n{body}"));
        let d = erc(&b, STATIC, &[], 5);
        let diag = &d["diagnostics"].array()[0];
        assert_eq!(diag["code"].string(), "voltage_conflict");
        assert!(diag["file"].string().ends_with("case.sp"));
        assert_eq!(diag["line"].number(), 3.);
    }
    // Neither conflicting source can establish the PMOS supply domain.
    for (a, b2) in [(1., 1.8), (1.8, 1.)] {
        b.deck(&format!(
            ".model p pmos level=1 vto=-.5\nV1 dd 0 {a}\nV2 dd 0 {b2}\nVl in 0 1.2\nMp 0 in dd dd p"
        ));
        let d = erc(&b, STATIC, &[], 5);
        assert!(hits(&d).is_empty());
        assert_eq!(
            d["diagnostics"].array()[0]["code"].string(),
            "voltage_conflict"
        );
    }
}

#[test]
fn rail_shorts_cross_sensors_jumpers_and_dc_inductors() {
    let b = Bench::new();
    for pair in [
        "Vmeter dd a 0\nRshort a 0 0",
        "Lwire dd a 1n\nRshort a 0 0",
        "Rwire dd a 0\nRshort a 0 0",
        "Voffset a b 1\nRshort a b 0\nRload a 0 1k",
        "Vlow 0 a -0.5\nRshort dd a 0",
    ] {
        b.deck(&format!("Vdd dd 0 1\n{pair}"));
        let d = erc(&b, STATIC, &[], 5);
        let diag = &d["diagnostics"].array()[0];
        assert_eq!(diag["code"].string(), "voltage_conflict");
        assert!(diag["message"].string().contains("shorts supply rails"));
    }
    b.deck("Vdd dd 0 1\nVsame 0 a -1\nRwire dd a 0");
    erc(&b, STATIC, &[], 0);
    b.deck("Vdd 0 dd -1\nR1 dd 0 1k");
    assert_eq!(erc(&b, STATIC, &[], 0)["summary"]["vdd"].number(), 0.);
}

#[test]
fn missing_diode_conductance_is_not_an_open_circuit() {
    let b = Bench::new();
    b.deck("Vdd dd 0 1.8\n.model d d(is=1e-14 jsw=1e-10)\nD1 dd g d\nR1 g 0 5k\n.tran 100p 2n");
    let d = erc(&b, "dyn_highz", &["--g-min", "1m", "--node", "g"], 5);
    assert!(hits(&d).is_empty());
    assert_eq!(d["diagnostics"].array()[0]["object"].string(), "d1");
    erc(&b, "dyn_highz", &["--node", "dd"], 0);
    erc(&b, "dyn_highz", &["--node", "g"], 0);
}

#[test]
fn ground_cannot_select_an_empty_set_of_monitored_nodes() {
    let b = Bench::new();
    b.deck("Vdd dd 0 1\nC1 dd 0 1p\n.tran 100p 2n");
    for node in ["0", "gnd"] {
        let d = erc(&b, "dyn_nodecap", &["--node", node, "--cap-min", "1f"], 3);
        assert!(d["checks"].array().is_empty());
    }
}

#[test]
fn scope_distinguishes_bjt_area_from_parallel_copies() {
    let b = Bench::new();
    let cell = ".model m npn\n.subckt cell p params: delta=agauss(0,0.01,1)
Q1 p p 0 m {2+delta}
.ends
Xa a cell
Xb b cell";
    let args = ["scope", "case.sp", "--seed", "42"];
    b.deck(cell);
    let text = check(&b, &args, 0);
    assert_eq!(text, check(&b, &args, 0));
    let d = json::parse(&text);
    assert_eq!(d["summary"]["stat_scope"]["active_sites"].number(), 2.);
    assert_eq!(d["checks"].array()[0]["object"].string(), "xa.q1");
    assert_eq!(d["checks"].array()[1]["object"].string(), "xb.q1");
    b.deck(&cell.replace("{2+delta}", "{2+delta} m=3"));
    assert!(check(&b, &args, 1).contains("xa.q1 m=3 collapses"));
}

#[test]
fn scope_tracks_only_referenced_models_and_instance_multipliers() {
    let b = Bench::new();
    b.deck(
        ".param dv=agauss(0,0.01,1)
.model pulse d(is={1e-14*(1+dv)})
Vdummy s 0 pulse(0 1 1n 1n 1n 1n 5n)",
    );
    let args = ["scope", "case.sp"];
    assert!(check(&b, &args, 1).contains("unused or shadowed draw"));
    let cell = ".model n nmos level=1
.subckt cell x params: dv=agauss(0,0.01,1)
M1 x x 0 0 n w={1u+dv*1n} l=1u
.ends
Xa dd cell";
    b.deck(&cell.replace("l=1u", "l=1u $mfactor=2"));
    assert!(check(&b, &args, 1).contains("xa.m1 m=2 collapses"));
    b.deck(&format!("{cell} m=2"));
    assert!(check(&b, &args, 1).contains("xa m=2 collapses"));
}

const HEADER: &str = "# Hz S RI R 50\n";
const ROW: &str = ".1 0 .5 0 .25 0 .2 0";
const LOSS: &str = r#""il_nyquist_db":{"upper":7},"rl_nyquist_db":{"lower":16}"#;

fn si(b: &Bench, data: &str, thru: &str, masks: &str, exit: i32) -> Json {
    fs::write(b.0.join("link.s2p"), data).unwrap();
    let spec = format!(
        r#"{{"schema_version":1,"channel":"link.s2p","thru":{thru},"bit_rate_hz":2e9,"masks":{{{masks}}}}}"#
    );
    fs::write(b.0.join("spec.json"), spec).unwrap();
    let args = ["si", "spec.json"];
    let text = check(b, &args, exit);
    assert_eq!(text, check(b, &args, exit));
    let doc = json::parse(&text);
    if exit == 3 {
        assert_eq!(doc["status"].string(), "ERROR");
        assert!(doc["checks"].array().is_empty());
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "INPUT");
    }
    doc
}

#[test]
fn loss_uses_directional_through_and_input_reflection() {
    let b = Bench::new();
    // Legacy two-port order is S11 S21 S12 S22. A passive network need
    // not be reciprocal. Reverse the ports to exercise both off-diagonals.
    let file = format!("{HEADER}0 {ROW}\n1e9 {ROW}\n");
    for (thru, exit, expected) in [("[2,1]", 0, [0.5, 0.1]), ("[1,2]", 1, [0.25, 0.2])] {
        let d = si(&b, &file, thru, LOSS, exit);
        assert_eq!(d["summary"]["failed"].number(), 2. * f64::from(exit));
        for (f, gain) in d["summary"]["findings"].array().iter().zip(expected) {
            let db = -20. * f64::log10(gain);
            let interval = &f["interval"];
            assert!(interval.at(0) < db && db < interval.at(1));
            assert!(interval.at(1) - interval.at(0) < 0.02);
        }
    }
    // An exact DC measurement is still useful even without a sweep.
    si(
        &b,
        &format!("{HEADER}0 {ROW}\n"),
        "[2,1]",
        r#""il_db":[{"hz":0,"upper":7}]"#,
        0,
    );
}

#[test]
fn empty_nonfinite_truncated_and_unordered_channels_fail_closed() {
    let b = Bench::new();
    for data in [
        String::new(),
        HEADER.into(),
        "! comment only".into(),
        format!("{HEADER}0 {ROW}\n1e9 .1 0 .5"),
        format!("{HEADER}0 {ROW}\n1e9 {ROW}\n1e9 {ROW}"),
        format!("{HEADER}1e9 {ROW}\n0 {ROW}"),
        format!("{HEADER}-1 {ROW}\n1e9 {ROW}"),
        format!("{HEADER}0 {ROW}\nNaN {ROW}"),
        format!("{HEADER}0 {ROW}\n1e9 .1 0 Inf 0 .25 0 .2 0"),
        format!("{HEADER}0 {ROW}\n1e9 .1 0 .5 0 NaN 0 .2 0"),
        format!("# GHz S RI R 50\n0 {ROW}\n1e300 {ROW}"),
    ] {
        si(&b, &data, "[2,1]", LOSS, 3);
    }
}

#[test]
fn reject_missing_band_and_silently_skipped_mask_points() {
    let b = Bench::new();
    for mask in ["pulse_peak_v", "eye_height_v"] {
        let masks = format!(r#""{mask}":{{"lower":0.1}}"#);
        si(&b, &format!("{HEADER}1e9 {ROW}"), "[2,1]", &masks, 3);
    }
    let file = format!("{HEADER}0 {ROW}\n1e9 {ROW}");
    for mask in [
        r#""il_db":[{"hz":1000000000.0000001,"upper":7}]"#,
        r#""il_db":[],"rl_nyquist_db":{"lower":16}"#,
    ] {
        si(&b, &file, "[2,1]", mask, 3);
    }
}

#[test]
fn passivity_checks_the_whole_matrix_and_causality_checks_phase() {
    use std::fmt::Write;
    let b = Bench::new();
    // All entries are below unity, but the largest singular value is 1.6.
    let active = format!("{HEADER}0 {ROW}\n1e9 .8 0 .8 0 .8 0 .8 0");
    let mut advance = String::from(HEADER);
    for i in 0..=20 {
        let (s, c) = (f64::from(i) * 0.5).sin_cos();
        let z = format!("{} {}", 0.8 * c, 0.8 * s);
        writeln!(advance, "{} 0 0 {z} {z} 0 0", i * 100_000_000).unwrap();
    }
    for (file, code) in [
        (active, "NPORT_NON_PASSIVE"),
        (advance, "nport_noncausal"),
        (
            format!("{HEADER}0 .1 .1 .5 0 .25 0 .2 0\n1e9 {ROW}"),
            "nport_complex_dc",
        ),
    ] {
        let d = si(&b, &file, "[2,1]", LOSS, 3);
        let msg = d["diagnostics"].array()[0]["message"].string();
        assert!(msg.contains(code), "{msg}");
    }
}
