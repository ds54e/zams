#[path = "../support/wave_b26.rs"]
mod wave_b;
use wave_b::{json::Json, Case};
const LATCH: &str = "latch
Vdd dd 0 1.8
Mn1 q qb 0 0 n w=1u l=1u
Mp1 q qb dd dd p w=1u l=1u
Mn2 qb q 0 0 n w=1u l=1u
Mp2 qb q dd dd p w=1u l=1u
.model n nmos level=1 vto=0.4 kp=100u lambda=.05
.model p pmos level=1 vto=-0.4 kp=100u lambda=.05
.end
";
const MIRROR: &str = "self-biased mirror
Vdd dd 0 1.8
Mp1 a b dd dd p w=1u l=1u
Mp2 b b dd dd p w=1u l=1u
Mn1 a a 0 0 n w=1u l=1u
Mn2 b a s 0 n w=4u l=1u
Rs s 0 10k
Ra a 0 1g
Rb dd b 1g
.model n nmos level=1 vto=.4 kp=1m
.model p pmos level=1 vto=-.4 kp=1m
.end
";

#[test]
fn three_latch_roots_and_binding_count() {
    let c = Case::new(LATCH);
    let r = c.identical(&["dc", "--all-op"], 0);
    let coverage = &r["summary"]["coverage"];
    assert!(matches!(coverage["exhaustive"], Json::False));
    assert_eq!(coverage["seeds_tested"].number(), 25.);
    let roots = r["summary"]["operating_points"].array();
    assert_eq!(roots.len(), 3);
    for (q, qb, sign) in [(0., 1.8, 1.), (1.8, 0., 1.), (0.9, 0.9, -1.)] {
        assert!(roots.iter().any(|op| {
            let v = &op["voltages"];
            (v["q"].number() - q).abs() < 1e-6
                && (v["qb"].number() - qb).abs() < 1e-6
                && op["jacobian_sign"].number() == sign
        }));
    }
    let fail = c.report(&["dc", "--all-op", "--max-ops", "2"], 1);
    assert_eq!(fail["checks"].array()[0]["margin"].number(), -1.);
    let one = c.report(&["dc", "--all-op", "--seeds", "1"], 0);
    assert_eq!(one["summary"]["distinct_ops"].number(), 1.);
    c.report(&["dc", "--all-op", "--seeds", "0"], 2);
}

#[test]
fn ideal_throughs_preserve_divider_and_latch_stability() {
    for drive in [
        "Vdd dd 0 1.8",
        "Vdd a 0 1.8\nT1 a 0 dd 0 z0=50 td=1n",
        "Vdd a 0 1.8\nT1 a 0 b 0 z0=50 td=1n\nT2 b 0 dd 0 z0=50 td=1n",
        // A parallel line closes a cycle without imposing another voltage constraint.
        "Vdd a 0 1.8\nT1 a 0 dd 0 z0=50 td=1n\nT2 a 0 dd 0 z0=50 td=1n",
    ] {
        let divider = format!("divider\n{drive}\nR1 dd out 1k\nR2 out 0 1k\n.end");
        let latch = LATCH.replace("Vdd dd 0 1.8", drive);
        for (deck, node, expected) in [
            (&divider, "out", &[(0.9, 1.)][..]),
            (&latch, "q", &[(0., 1.), (0.9, -1.), (1.8, 1.)][..]),
        ] {
            let report = Case::new(deck).identical(&["dc", "--all-op"], 0);
            let roots = report["summary"]["operating_points"].array();
            assert_eq!(roots.len(), expected.len(), "{deck}");
            for &(v, sign) in expected {
                let root = roots
                    .iter()
                    .find(|r| (r["voltages"][node].number() - v).abs() < 1e-6)
                    .expect("missing DC root");
                assert_eq!(root["jacobian_sign"].number(), sign, "{deck}");
                assert_eq!(
                    root["stability"].string(),
                    if sign < 0. {
                        "unstable"
                    } else {
                        "not_excluded"
                    }
                );
            }
        }
    }
}

#[test]
fn startup_dead_zone_and_conducting_mirror() {
    // With beta2/beta1=4, I*R = Vov/2 and I = beta1*Vov^2/2.
    // The two branches draw 10 uA total, apart from the 1 Gohm bleeders.
    let c = Case::new(MIRROR);
    let r = c.identical(&["dc", "--all-op"], 0);
    let roots = r["summary"]["operating_points"].array();
    assert!(roots.iter().any(|op| op["activity"].string() == "dead_zone"
        && op["source_currents_a"]["vdd"].number().abs() < 1e-11));
    assert!(roots
        .iter()
        .any(|op| op["activity"].string() == "conducting"
            && (op["source_currents_a"]["vdd"].number() + 1e-5).abs() < 1e-8));
}

#[test]
fn sram_and_schmitt_trigger_keep_one_unstable_root() {
    let sram = LATCH.replace(
        ".model n",
        "Vwl wl 0 0
Vbl bl 0 1.8
Vbr br 0 1.8
Ma q wl bl 0 n w=1u l=1u
Mb qb wl br 0 n w=1u l=1u
.model n",
    );
    let schmitt = LATCH.replace("q qb", "q p").replace(
        "Vdd dd",
        "Vin in 0 .9
R1 in p 10k
R2 qb p 10k
Vdd dd",
    );
    for deck in [sram, schmitt] {
        let r = Case::new(&deck).identical(&["dc", "--all-op"], 0);
        let roots = r["summary"]["operating_points"].array();
        assert_eq!(roots.len(), 3);
        assert_eq!(
            roots
                .iter()
                .filter(|op| op["stability"].string() == "unstable")
                .count(),
            1
        );
    }
}

#[test]
fn all_op_counts_only_roots_with_positive_behavioral_resistance() {
    let divider = Case::new("divider\nV1 in 0 1\nRs in a 1k\nR1 a 0 R='1k*(1-2*v(a))'\n.end");
    let report = divider.identical(&["dc", "--all-op", "--max-ops", "1"], 0);
    let roots = report["summary"]["operating_points"].array();
    assert_eq!(roots.len(), 1);
    let expected = 1. - std::f64::consts::FRAC_1_SQRT_2;
    assert!((roots[0]["voltages"]["a"].number() - expected).abs() < 1e-6);
    let coverage = &report["summary"]["coverage"];
    assert_eq!(
        coverage["seeds_converged"].number(),
        roots[0]["hits"].number()
    );
    assert!(coverage["seeds_failed"].number() > 0.);

    let negative = Case::new("negative\nV1 a 0 1\nR1 a 0 R='v(a)-2'\n.end");
    let report = negative.report(&["dc", "--all-op"], 5);
    assert!(report["summary"]["operating_points"].array().is_empty());
    assert_eq!(
        report["summary"]["coverage"]["seeds_converged"].number(),
        0.
    );
}
