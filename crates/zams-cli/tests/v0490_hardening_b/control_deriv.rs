use crate::cold_cli::Bench;

fn family(lambda: &str, sweep: &str, measure: &str, threads: &str) -> String {
    let b = Bench::new();
    b.deck(&format!(
        ".model nm nmos level=1 vto=0.5 kp=100u lambda={lambda}
Vd d 0 1
Vg g 0 0.8
M1 d g 0 0 nm w=10u l=1u
.control
dc {sweep}
let gds = deriv(-i(vd))
meas dc {measure} gds
.endc"
    ));
    b.ok(&["case.sp", "--threads", threads])
}

fn measurements(out: &str) -> Vec<f64> {
    out.lines()
        .filter(|s| s.contains(".meas "))
        .map(|s| s.rsplit_once(" = ").unwrap().1.parse().unwrap())
        .collect()
}

#[test]
fn nested_gds_matches_single_curve_and_saturation_law() {
    let single = family("0.02", "vd 0 2 0.1", "gmin min", "1");
    for step in ["0.1", "0.01"] {
        let sweep = format!("vd 0 2 {step} vg 0.8 1.2 0.2");
        let out = family("0.02", &sweep, "gmin min", "1");
        assert_eq!(out, family("0.02", &sweep, "gmin min", "4"));
        let values = measurements(&out);
        assert_eq!(values.len(), 3);
        assert_eq!(values[0], measurements(&single)[0]);
        for (gds, vg) in values.into_iter().zip([0.8_f64, 1., 1.2]) {
            // KP/2 * W/L * (VGS - VT)^2 * lambda, allowing 1 pS of model leakage.
            let expected = 0.5e-3 * (vg - 0.5).powi(2) * 0.02;
            assert!((gds - expected).abs() < 1.1e-12, "{out}");
        }
    }
}

#[test]
fn nested_gate_sweeps_have_identical_peak_gm() {
    let out = family("0", "vg 0 1.2 0.05 vd 1.2 1.8 0.6", "gmax max", "1");
    assert_eq!(measurements(&out), [7e-4, 7e-4]);
}

fn divider(dc: &str) -> Bench {
    let b = Bench::new();
    b.deck(&format!(
        "V1 in 0 0
V2 b 0 0
R1 in out 1k
R2 out b 1k
.control
dc v1 {dc} v2 0 2 1
let slope=deriv(v(out))
print slope
.endc"
    ));
    b
}

#[test]
fn two_point_descending_curves_use_their_own_secants() {
    let out = divider("1 0 -1").ok(&["case.sp"]);
    let slopes: Vec<f64> = out
        .lines()
        .filter_map(|s| s.strip_prefix("slope = "))
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(slopes, [0.5; 6]);
}

#[test]
fn singleton_curves_cannot_borrow_samples() {
    let err = divider("1 1 1").error(&["case.sp"]);
    assert!(err.contains("at least two samples per curve"), "{err}");
}
