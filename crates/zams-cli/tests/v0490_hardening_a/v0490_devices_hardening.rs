//! Device cards through the real CLI, including elaboration and stamping.
#![forbid(unsafe_code)]

use crate::cold_cli::Bench;

const MODELS: &str = ".model dm D(is=1e-14)
.model bm NPN(is=1e-16 bf=100)
.model jm NJF(vto=-1 beta=1m)
.model nm NMOS(level=1 kp=1m vto=.25)
.model n4 NMOS(level=54 vth0=.5 k1=.53 k2=-.0186)
.model swm SW(ron=1 roff=1Meg vt=.2)
.model wm CSW(ron=1 roff=1Meg it=0)
.model ol LTRA(r=1 l=2u c=100p g=0 len=.1)";

fn input_error(b: &Bench, card: &str, threads: &str) -> String {
    // Keep a valid probe and grounded loads even if a bad card is dropped.
    b.deck(&format!(
        "{card}\nVin in 0 .45\nRi in 0 1k\nRo out 0 1k\n{MODELS}"
    ));
    let output = b.run(
        &[
            "dc",
            "--netlist",
            "case.sp",
            "--probe",
            "v(out)",
            "--threads",
            threads,
        ],
        false,
    );
    let error = String::from_utf8(output.stderr).unwrap();
    assert_eq!(output.status.code(), Some(3), "{card}: {error}");
    assert!(output.stdout.is_empty(), "{card}: {:?}", output.stdout);
    assert!(!error.contains("panicked"), "{card}: {error}");
    error
}

fn reject(b: &Bench, card: &str, reason: &str) {
    let error = input_error(b, card, "1");
    assert!(
        error.contains("case.sp:2:") && error.contains(reason),
        "{card}: {error}"
    );
}

fn csv(b: &Bench, body: &str, analysis: &str, probe: &str, threads: &str) -> String {
    b.deck(body);
    b.ok(&[
        analysis,
        "--netlist",
        "case.sp",
        "--probe",
        probe,
        "--threads",
        threads,
    ])
}

#[test]
fn missing_and_extra_operands_are_input_errors() {
    let b = Bench::new();
    for (short, long) in [
        ("R1 out", "R1 out 0 1k 2k"),
        ("C1 out 0", "C1 out 0 1p 2p"),
        ("L1 out 0", "L1 out 0 1n 2n"),
        ("D1 out", "D1 out 0 dm 2 3"),
        ("Q1 in 0 bm", "Q1 in in 0 0 bm 1 2"),
        ("M1 in in 0 nm", "M1 in in 0 0 0 nm"),
        ("J1 in 0 jm", "J1 in 0 0 jm 1 2"),
        ("V1 out", "V1 out 0 1 2"),
        ("I1 0", "I1 0 out 1m 2m"),
        ("E1 out 0 in", "E1 out 0 (in 0 x) 2"),
        ("F1 0 out Vin", "F1 0 out Vin 2 3"),
        ("G1 0 out in 0", "G1 0 out in 0 1m 2m"),
        ("H1 out 0", "H1 out 0 Vin 1 2"),
        ("B1 out 0", "B1 out 0 0 I=2m"),
        ("S1 in out in", "S1 in out in 0 swm on off"),
        ("W1 in out Vin", "W1 in out Vin wm extra"),
        ("T1 in 0 out z0=50 td=1n", "T1 in 0 out 0 bad z0=50 td=1n"),
        ("O1 in 0 out ol", "O1 in 0 out 0 ol extra"),
        ("P1 out", "P1 out 0 1 50 0 1"),
    ] {
        reject(&b, short, "");
        reject(&b, long, "");
    }
    // Both terminals are required. Omitting the bias defaults to zero,
    // while an explicit DC assignment still needs its value.
    reject(&b, "I1 0 out DC=", "missing DC source value");
    assert_eq!(
        csv(&b, "I1 0 out\nRo out 0 1k", "dc", "v(out)", "1"),
        "v(out)\n0\n"
    );
}

#[test]
fn options_cannot_stand_in_for_pins_or_splice_expressions() {
    let b = Bench::new();
    for (card, reason) in [
        ("E1 out td=0 in 0 1", "two output nodes"),
        ("B1 out V=1 I=2", "two output nodes"),
        ("G1 0 out in m=0 1m", "two control nodes"),
        ("G1 0 out in m=0 TABLE (0,0)", "two control nodes"),
        ("G1 0 out in m=0 LAPLACE 1 / 1", "two LAPLACE control nodes"),
        ("G1 0 out in 0) 1m", "two control nodes"),
        ("G1 0 out in 0 M=2", "g1: missing gain"),
        ("F1 0 out M=2", "expected a controlling branch"),
        ("B1 0 out I=m=2 1m", "cannot split"),
        ("B1 0 out I=1m + M=2 2m", "cannot split"),
        ("G1 0 out VALUE=1m * M=2 2", "cannot split"),
        ("G1 0 out in 0 1m * M=2 2", "cannot split"),
        ("F1 0 out Vin 1 + M=2 2", "cannot split"),
        ("E1 out 0 VALUE=1+ TD=1n 2", "cannot split"),
        ("G1 0 out in 0 1m M=2 m=3", "duplicate M"),
        ("B1 0 out I=1m M=", "missing M"),
        ("B1 0 out V=1 M=2", "current output"),
        ("B1 out 0 V=1 I=2m", "both V= and I="),
        ("B1 out 0 V={v(in)+}", "B source"),
        ("B1 0 out I=ddt()", "B source"),
        ("G1 0 out VALUE={v(in)+}", "expected expression"),
        ("G1 0 out in 0 1m TD=-1", "TD must"),
        ("F1 0 out POLY(0) Vin 1 2", "positive integer"),
        (
            "H1 out 0 POLY(1000000000) Vin 1 1",
            "missing controlling branch",
        ),
        ("E1 out 0 TABLE {v(in)}=(0,0)(1,)", "TABLE"),
    ] {
        reject(&b, card, reason);
    }
    let deep = format!("B1 out 0 V={}1{}", "(".repeat(4096), ")".repeat(4096));
    reject(&b, &deep, "expression depth");
}

#[test]
fn every_current_output_checks_the_evaluated_multiplier() {
    let b = Bench::new();
    for card in [
        "B1 0 out i={v(in)*1m}",
        "F1 0 out Vin -1",
        "F1 0 out POLY(1) Vin 0 -1",
        "G1 0 out in 0 1m",
        "G1 0 out (in,0) -1m TD=1n",
        "G1 0 out VaLuE={v(in)/1k}",
        "G1 0 out CUR={v(in)*1m}",
        "G1 0 out TABLE {v(in)}=(0,0)(1,1m)",
        "G1 0 out in 0 TABLE (0,0)(1,1m) interp=pchip",
    ] {
        for value in [
            "0", "-1", "{2-2}", "1e-500", "NaN", "-Inf", "1e999", "{1/0}",
        ] {
            reject(&b, &format!("{card} M = {value}"), "multiplier m");
        }
    }
    reject(&b, "G1 0 out in 0 1e308 m=2", "non-finite multiplied gain");
    reject(&b, "F1 0 out Vin -1e-300 m=1e-300", "gain underflow");
    reject(
        &b,
        "G1 0 out TABLE {v(in)}=(0,0)(1,1e-300) M=1e-300",
        "ordinate underflow",
    );
}

#[test]
fn bad_multiplier_in_a_later_sweep_point_emits_no_partial_table() {
    let b = Bench::new();
    let cards = ".step param copies list 1 0 2\nG1 0 out in 0 1m M={copies}";
    for threads in ["1", "4"] {
        let error = input_error(&b, cards, threads);
        assert!(error.contains("case.sp:3: g1: multiplier m"), "{error}");
    }
}

#[test]
fn invalid_primitive_multipliers_geometry_and_line_values() {
    let b = Bench::new();
    let check = |card: &str, reason: &str| {
        if matches!(card, "D1 in out dm AREA=0" | "D1 in 0 dm 0") {
            // An empty diode is open. Only Ri draws current from Vin.
            let body = format!("{card}\nVin in 0 1\nRi in 0 1k\nRo out 0 1k\n{MODELS}");
            assert_eq!(csv(&b, &body, "dc", "i(vin)", "1"), "i(vin)\n-0.001\n");
        } else {
            reject(&b, card, reason);
        }
    };
    for prefix in [
        "R1 in out 1k m=",
        "C1 in out 2p m=",
        "L1 in out 2n m=",
        "I1 0 out 1m m=",
        "D1 in out dm m=",
        "Q1 in in 0 bm m=",
        "J1 in 0 0 jm m=",
        "M1 in in 0 0 nm m=",
        "M1 in in 0 0 n4 nf=2 m=",
        "D1 in out dm AREA=",
        "Q1 in in 0 bm Area=",
        "J1 in 0 0 jm area=",
        "M1 in in 0 0 n4 NF=",
        "M1 in in 0 0 nm W=",
        "M1 in in 0 0 nm L=",
        "L1 in out ",
        "P1 out 0 z0=",
        "T1 in 0 out 0 z0=50 td=",
    ] {
        for value in ["0", "-1", "NaN", "Inf", "1e999"] {
            check(&format!("{prefix}{value}"), "");
        }
    }
    for card in ["D1 in 0 dm 0", "J1 in 0 0 jm -1", "Q1 in in 0 bm 0"] {
        check(card, "area");
    }
}

#[test]
fn invalid_couplings_fail_before_emitting_results() {
    let b = Bench::new();
    let windings = "Lp a 0 1m\nLs b 0 4m\nLt c 0 9m";
    for value in ["1.00001", "-1.01", "NaN", "Inf", "1e999", "{0/0}", ".5 .4"] {
        reject(&b, &format!("K1 LP ls {value}\n{windings}"), "[-1, 1]");
    }
    for (cards, reason) in [
        ("K1 Lp", "two inductor names"),
        ("K1 Lp Ls", "coupling coefficient"),
        ("K1 Lp lP .5", "self-coupling"),
        ("K1 Lp Lmissing .5", "unknown coupled inductor"),
        ("K1 Vin Ls .5", "not an inductor"),
        ("Ka Lp Ls .4\nKb lp ls .5", "kb: duplicate K pair"),
        ("Ka Lp Ls .4\nKb LS LP -.4", "kb: duplicate K pair"),
        ("Ka Lp Ls .9\nKb Ls Lt .9", "indefinite inductance matrix"),
    ] {
        reject(&b, &format!("{cards}\n{windings}"), reason);
    }
    reject(
        &b,
        "K1 La Lb .5\nLa a 0 0\nLb b 0 1m",
        "positive inductance",
    );
    reject(
        &b,
        "K1 La Lb 1e-300\nLa a 0 1e-100\nLb b 0 1e-100",
        "unrepresentable mutual",
    );
}

#[test]
fn control_lookup_and_switch_scaling_errors_identify_the_card() {
    let b = Bench::new();
    for card in [
        "B1 0 out I=i(Vbad)",
        "F1 0 out Vbad 2",
        "H1 out 0 Vbad 1k",
        "W1 in out Vbad wm",
    ] {
        reject(&b, card, "unknown controlling branch vbad");
    }
    for (param, m) in [
        ("it=1e308", "2"),
        ("ih=-1e308", "2"),
        ("ron=1e308", "1e-20"),
        ("roff=1e308", "1e-20"),
    ] {
        let body = format!(".subckt cell a b\nVcon v 0 0\nWsw a b Vcon switch\n.model switch CSW({param})\n.ends\nX1 in out cell m={m}");
        let err = input_error(&b, &body, "1");
        assert!(
            err.contains("case.sp:4: x1.wsw: invalid CSW"),
            "{body}: {err}"
        );
    }
}

#[test]
fn dc_multiplier_and_area_match_explicit_parallel_devices() {
    let b = Bench::new();
    // Remove the per-junction numerical shunt to isolate physical area scaling.
    // Clamp the base and collector separately at the same voltage. Compare
    // both currents bitwise without rounding their sum in a shared row.
    let bias =
        format!("Vin in 0 .45\nVbase base 0 .45\nVs s 0 1\nRs s 0 2k\n.option gmin=0\n{MODELS}");
    let current = |cards: &str| {
        csv(
            &b,
            &format!("{bias}\n{cards}"),
            "dc",
            "i(vin),i(vbase)",
            "1",
        )
    };
    for (kind, body) in [
        ("R", "in 0 1k"),
        ("D", "in 0 dm"),
        ("Q", "in base 0 bm"),
        ("J", "in 0 0 jm"),
        ("M", "in in 0 0 nm w=1u l=1u"),
        ("M", "in in 0 0 n4 nf=2 w=2u l=160n"),
        ("I", "in 0 1m"),
        ("G", "in 0 in 0 1m"),
        ("G", "in 0 VALUE={v(in)*1m}"),
        ("G", "in 0 TABLE {v(in)}=(0,0)(1,1m)"),
        ("G", "in 0 in 0 TABLE (0,0)(1,1m)"),
        ("B", "in 0 i={v(in)*1m}"),
        ("F", "in 0 Vs -1"),
        ("F", "in 0 POLY(1) vs 0 -1"),
    ] {
        let one = format!("{kind}1 {body}");
        let two = current(&format!("{one}\n{kind}2 {body}"));
        assert_ne!(current(&one), two, "{one}");
        assert_eq!(current(&format!("{one} M={{1+1}}")), two, "{one}");
        if matches!(kind, "D" | "Q" | "J") {
            assert_eq!(current(&format!("{one} area=2")), two, "{one}");
            assert_eq!(current(&format!("{one} 2")), two, "{one}");
            let pair = current(&format!("{one} area=2\n{kind}2 {body} area=2"));
            assert_ne!(pair, two);
            assert_eq!(current(&format!("{one} M=2 Area=2")), pair, "{one}");
        }
    }
}

#[test]
fn valid_pin_groups_signed_gains_and_comparisons_survive_option_scanning() {
    let b = Bench::new();
    let body = ".param m=2
Bdrive a(4) 0 V=1
G1 (0,out) (a(4),0) M=2 -1m
R1 out 0 1k
G2 0 zero a(4) 0 0 m=.5
R2 zero 0 1k
B3 0 b I=m == 2 ? 1m : 0 M={m}
R3 b 0 1k";
    assert_eq!(
        csv(&b, body, "dc", "v(out),v(zero),v(b)", "1"),
        "v(out),v(zero),v(b)\n-2,0,2\n"
    );
}

#[test]
fn branch_mode_preserves_an_ideal_current_switch() {
    let b = Bench::new();
    let body = ".option switch=branch
Ictrl 0 c 1m
Vctrl c 0 0
Wgate out 0 vCTRL gate
.model gate CSW(ron=0 roff=1Meg it=.5m)
Iload 0 out 1m";
    assert_eq!(csv(&b, body, "dc", "i(wgate)", "1"), "i(wgate)\n0.001\n");
}

#[test]
fn ac_storage_multipliers_match_parallel_elements() {
    let b = Bench::new();
    for (kind, value, load) in [("L", "1m", ""), ("C", "1u", "R1 in 0 1k")] {
        let one = format!("Iac 0 in 0 AC 1\n.ac lin 2 1k 2k\n{load}\n{kind}1 in 0 {value}");
        let pair = format!("{one}\n{kind}2 in 0 {value}");
        let two = csv(&b, &pair, "ac", "v(in)", "1");
        assert_ne!(csv(&b, &one, "ac", "v(in)", "1"), two);
        assert_eq!(csv(&b, &format!("{one} m=2"), "ac", "v(in)", "4"), two);
    }
}

#[test]
fn signed_coupling_and_forward_references_match_ac_at_one_and_four_threads() {
    let b = Bench::new();
    for k in [-1., -0.5, 0., 0.5, 1.] {
        let body = format!("Vin in 0 AC 1\nRin in pri 1\nKmix LP ls {k}\nlP pri 0 1m\nLs sec 0 4m\n.ac lin 8 1k 8k");
        let table = csv(&b, &body, "ac", "v(sec)", "1");
        assert_eq!(table, csv(&b, &body, "ac", "v(sec)", "4"));
        assert_eq!(table.lines().count(), 9);
        // Open secondary, Vsec/Vpri = k sqrt(Ls/Lp). At 1 kHz, w Lp = 2 pi.
        let mut row = table.lines().nth(1).unwrap().split(',').skip(1);
        let w = std::f64::consts::TAU;
        for expected in [2. * k * w * w, 2. * k * w] {
            let actual: f64 = row.next().unwrap().parse().unwrap();
            assert!((actual - expected / (1. + w * w)).abs() < 1e-12, "{table}");
        }
    }
}

#[test]
fn mixed_case_source_sweep_is_byte_identical_at_one_and_four_threads() {
    let b = Bench::new();
    let body = "Vin in 0 0
Rin in 0 1k
.param copies=2
Ebuf e 0 (in,0) -2
Hbuf h 0 ViN -1k
Glin 0 lin in 0 1m m={copies}
Gtab 0 tab TABLE {v(in)}=(0,0)(2,2m) TD=0 M=2
Gval 0 val CUR={v(in)/1k} M=2
Fmir f 0 vIn 1 M=2
Fpol fp 0 POLY(1) VIN 0 1 m=2
Bcur 0 b I={v(in)*1m} m=2
Rlin lin 0 1k
Rtab tab 0 1k
Rval val 0 1k
Rf f 0 1k
Rfp fp 0 1k
Rb b 0 1k
.dc Vin .25 1 .25";
    let probes = "v(e),v(h),v(lin),v(tab),v(val),v(f),v(fp),v(b)";
    let expected = "source_value,v(e),v(h),v(lin),v(tab),v(val),v(f),v(fp),v(b)
0.25,-0.5,0.25,0.5,0.5,0.5,0.5,0.5,0.5
0.5,-1,0.5,1,1,1,1,1,1
0.75,-1.5,0.75,1.5,1.5,1.5,1.5,1.5,1.5
1,-2,1,2,2,2,2,2,2
";
    for threads in ["1", "4"] {
        assert_eq!(csv(&b, body, "dc", probes, threads), expected);
    }
}
