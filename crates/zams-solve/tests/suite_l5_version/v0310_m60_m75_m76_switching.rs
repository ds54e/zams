//! Cross-checks independent of the shooting discretization.
use std::f64::consts::TAU;
use zams_solve::{
    adjoint::{CellError, CellTape, TiePolicy},
    floquet::{Boundary, EventOrbit, PeriodicOrbit, Shooting},
    linear::Backend,
    *,
};

const BUCK: &str = include_str!("../../../../scripts/pmic/buck.sp");
const FEEDBACK: &str = include_str!("../../../../scripts/pmic/feedback.sp");
fn sim(deck: &str, workers: usize) -> Simulator {
    let parsed = parse_spice_str(deck, None).unwrap();
    // SAFETY: literal test circuits with built-in device cards only.
    let circuit = unsafe { parsed.build_circuit() }.unwrap();
    let mut config = parsed.transient_config().unwrap();
    config.method = Method::TrBdf2;
    config.adaptive = false;
    config.initial_step = config.max_step;
    config.osdi_workers = workers;
    Simulator::new(circuit, config, vec![], true).unwrap()
}
fn shoot(s: &Simulator, period: f64) -> std::result::Result<EventOrbit, CellError> {
    PeriodicOrbit::shoot_events(
        s,
        Shooting {
            period,
            atol: 1e-9,
            rtol: 1e-7,
            max_newton: 12,
        },
        None,
    )
}
fn response(s: &Simulator, orbit: &EventOrbit, f: f64, node: &str) -> Complex64 {
    let mut rhs = vec![Complex64::default(); s.x.len()];
    rhs[s.circuit.branch("vctrl").unwrap().0].re = 1.;
    let p = orbit
        .pac(f, &rhs, s.circuit.probe_node(node).unwrap(), 0)
        .unwrap();
    assert!(p.error_estimate.is_finite());
    p.sideband
}

#[test]
fn sense_cluster_and_hidden_unstable_mode() {
    for count in [260, 300, 500, 2000] {
        let mut branches = String::new();
        for i in 0..count {
            let r = 1e6 * (1. + 1e-4 * i as f64 / count as f64);
            branches.push_str(&format!("Rs{i} out x{i} {r}\nCs{i} x{i} 0 10p\n"));
        }
        let base = BUCK.replace(".tran 2n", &format!("{branches}.tran 20n"));
        let orbit = shoot(&sim(&base, 1), 1e-6).unwrap();
        assert!((0.9..0.95).contains(&orbit.remainder_estimate.unwrap()));
        drop(orbit);
        let unstable = base.replace(
            ".tran",
            "Gbad bad 0 bad 0 -0.00099950033308\nCbad bad 0 1u\n.tran",
        );
        assert!(
            matches!(shoot(&sim(&unstable,1),1e-6),Err(CellError::Unstable(z,_)) if (z.abs()-1.001).abs()<1e-8)
        );
    }
}

#[test]
fn near_unit_event_cluster_remains_unresolved() {
    let branches: String = (0..512)
        .map(|i| format!("R{i} x{i} 0 {}\nC{i} x{i} 0 1u\n", 1e5 / (1. + i as f64)))
        .collect();
    let deck = format!("cluster\n{branches}.tran 20n 1u\n.end");
    assert!(matches!(
        shoot(&sim(&deck, 1), 1e-6),
        Err(CellError::Solver(api::AmsError::FloquetUnresolved(_)))
    ));
}

#[test]
fn dead_time_body_diode_on_and_off_grid() {
    let input = "dead time
Vin in 0 12
Vg g 0 pulse(0 1 90n 20n 20n 460n 1u)
Vh h 0 pulse(1 0 70n 20n 20n 500n 1u)
Shi in sw g 0 sm off
Slo sw 0 h 0 sm on
.model sm sw(ron=0.02 roff=1meg vt=0.5 vh=0)
D1 0 sw dm
.model dm d(is=1n rs=10m)
L1 sw out 10u
C1 out 0 10u
Rload out 0 6
.tran 2n 100u
.end";
    for h in [1., 2.5, 5., 10., 4.9995, 5.001, 4.3, 2.7, 1.1] {
        let orbit = shoot(
            &sim(&input.replace("tran 2n", &format!("tran {h}n")), 1),
            1e-6,
        )
        .unwrap();
        assert!((orbit.multipliers[0].abs() - 0.99068).abs() < 1e-4);
    }
}

#[test]
fn separate_pinned_clocks_are_safe_until_driven() {
    let input = BUCK.replace(
        "Shi in sw ctrl ramp",
        "Vcopy copy 0 pulse(1 0 5n 10n 970n 1p 1u)\nShi in sw ctrl copy",
    );
    let s = sim(&input, 1);
    let orbit = shoot(&s, 1e-6).unwrap();
    let mut rhs = vec![Complex64::default(); s.x.len()];
    rhs[s.circuit.branch("vcopy").unwrap().0].re = 1.;
    assert!(matches!(
        orbit.pac(1e4, &rhs, s.circuit.probe_node("sw").unwrap(), 0),
        Err(CellError::AmbiguousTie(_))
    ));
}

#[test]
fn commuting_and_order_dependent_state_ties() {
    let deck = "two identical sensor filters
V1 input 0 pwl(0 0 1u 1)
R1 input a 1k
C1 a 0 50p
R2 input b 1k
C2 b 0 50p
V2 supply 0 1
S1 supply x a 0 m off
S2 y 0 b 0 m off
Rx x 0 1k
Ry supply y 1k
.model m sw(ron=1 roff=1meg vt=.5 vh=0)
.tran 13n 1u
.end";
    for shared in [false, true] {
        let mut s = sim(
            &deck.replace("S2 y", if shared { "S2 x" } else { "S2 y" }),
            1,
        );
        let tape = CellTape::record_with(&mut s, 1e-6, &[], |_, _| vec![], TiePolicy::Commuting);
        if shared {
            assert!(matches!(tape, Err(CellError::AmbiguousTie(_))));
        } else {
            let map = tape.unwrap().monodromy(Boundary::Periodic).unwrap();
            duality(&map);
        }
    }
}

fn duality(map: &adjoint::Monodromy) {
    let a: Vec<_> = (0..map.dimension()).map(|i| (i as f64).sin()).collect();
    let b: Vec<_> = (0..map.dimension()).map(|i| (i as f64).cos()).collect();
    let dot = |u: &[f64], v: &[f64]| u.iter().zip(v).map(|(x, y)| x * y).sum::<f64>();
    let lhs = dot(&a, &map.apply(&b).unwrap());
    let rhs = dot(&map.apply_transpose(&a).unwrap(), &b);
    assert!((lhs - rhs).abs() < 1e-9 * (1. + lhs.abs()), "{lhs} {rhs}");
}

#[test]
fn switched_pstb_and_transpose_are_deterministic() {
    let run = |workers| {
        let orbit = shoot(&sim(FEEDBACK, workers), 1e-6).unwrap();
        duality(&orbit.refined.monodromy(Boundary::Periodic).unwrap());
        let points = orbit
            .pstb_with_workers(&[1e4, 1e5, 4e5, 4.5e5], "vprobe", workers)
            .unwrap();
        let gains: Vec<_> = points.points.iter().map(|p| p.return_ratio).collect();
        assert!((gains[1] - Complex64::new(-0.0185866, -0.0199546)).abs() < 1e-5);
        (
            gains,
            points.error_estimates,
            orbit.multipliers,
            orbit.refined_multipliers,
        )
    };
    let expected = run(1);
    for workers in [2, 4, 8, 12, 20] {
        assert_eq!(run(workers), expected);
    }
}

#[test]
fn event_pac_buck_exact_and_qualified_ngspice47() {
    // Values reproduced by scripts/pmic/oracle.py, T/4000 after T/2000 qualification.
    let data = [
        (1e4, 18.64613922967931, -3.5923346756952252),
        (1e5, -0.3055144646231495, -0.009301418738099932),
        (4e5, -0.0186025043200737, -0.00015893952590063576),
        (4.5e5, -0.014721629346332926, -0.00007611635455194202),
    ];
    let run = |workers| {
        let s = sim(BUCK, workers);
        let orbit = shoot(&s, 1e-6).unwrap();
        data.map(|(hz, re, im)| {
            let w = TAU * hz;
            // Each moving edge contributes jump times inverse ramp slope.
            let r = 1. / (50. + 1e-6);
            let drive = 12. * r * (50. - 1e-6) * 0.98;
            let load = Complex64::new(1. / 6., w * 1e-5);
            let one = Complex64::new(1., 0.);
            let exact = Complex64::new(drive, 0.) / (one + Complex64::new(r, w * 1e-5) * load);
            let sw = exact * (one + Complex64::new(0., w * 1e-5) * load);
            let a = response(&s, &orbit, hz, "out");
            let b = response(&s, &orbit, hz, "sw");
            for (ratio, db, deg) in [
                (a / exact, 0.05, 0.3),
                (b / sw, 0.05, 0.3),
                (a / Complex64::new(re, im), 0.5, 3.),
            ] {
                assert!(
                    (20. * ratio.abs().log10()).abs() < db
                        && ratio.im.atan2(ratio.re).to_degrees().abs() < deg,
                    "{hz} {ratio:?}"
                );
            }
            [a, b]
        })
    };
    let expected = run(1);
    for workers in [2, 4, 8, 12, 20] {
        assert_eq!(run(workers), expected);
    }
}

#[test]
fn boost_tracks_right_half_plane_zero() {
    for (d, r) in [(0.3, 4.), (0.4, 6.), (0.55, 4.)] {
        let input = BUCK
            .replace("0 12", "0 5")
            .replace("0 0.5", &format!("0 {d}"))
            .replace("Shi in sw", "Shi sw 0")
            .replace("Slo sw 0", "Slo sw out")
            .replace("L1 sw out", "L1 in sw")
            .replace("ron=0.02", "ron=0.002")
            .replace("out 0 6", &format!("out 0 {r}"));
        let u = 1. - 0.98 * d - 1e-6;
        let omega = r * u * u / 1e-5;
        let s = sim(&input, 1);
        let orbit = shoot(&s, 1e-6).unwrap();
        let gain = response(&s, &orbit, omega / TAU, "out");
        // Remove the LC denominator at omega_z. A right-half-plane
        // zero has phase -45 degrees at its own corner.
        let z = gain * Complex64::new(1. - omega * omega * 1e-10 / (u * u), 1.);
        assert!((z.im.atan2(z.re).to_degrees() + 45.).abs() < 0.3);
    }
}

#[test]
fn regulator_esr_agrees_with_poles_and_directed_loop() {
    for (esr, stable) in [(1, false), (1000, true)] {
        let s = sim(
            &format!(
                "LDO feedback
Vref ref 0 0.65
Gerr a 0 drv ref 0.012
Ra a 0 1k
Ca a 0 1n
Gbuf 0 b a 0 0.001
Rb b 0 1k
Cb b 0 1n
Gpass 0 out b 0 0.001
Rload out 0 1k
Resr out cap {esr}
Cout cap 0 1n
Vprobe out drv 0
.tran 100n 1m
.end"
            ),
            1,
        );
        let poles = s
            .circuit
            .pole_zero(None, (s.circuit.probe_node("out").unwrap(), GROUND))
            .unwrap()
            .poles;
        assert_eq!(poles.iter().all(|z| z.re < 0.), stable);
        let grid: Vec<_> = (1..=500).map(|k| k as f64 * 1000.).collect();
        let points = s
            .circuit
            .directed_stb_sweep(&grid, "vprobe", &Backend::Auto)
            .unwrap();
        let unity = points.iter().find(|p| p.return_ratio.abs() <= 1.).unwrap();
        assert_eq!(unity.return_ratio.im < 0., stable);
        match shoot(&s, 1e-5) {
            Ok(_) => assert!(stable),
            Err(CellError::Unstable(..)) => assert!(!stable),
            Err(e) => panic!("{e}"),
        }
    }
}

#[test]
fn issue_968_constrained_source_currents_preserve_pstb_and_transpose() {
    // Voltage-only feedback isolates the load from the extra capacitance.
    // The second case includes the series Vbias, Efb and Vprobe constraints.
    for plates in ["Cin in 0 10u", "Cret ret 0 1p\nCctrl ctrl 0 1p"] {
        let deck = FEEDBACK.replace(".tran", &format!("{plates}\n.tran"));
        let orbit = shoot(&sim(&deck, 1), 1e-6).unwrap();
        duality(&orbit.refined.monodromy(Boundary::Periodic).unwrap());
        let report = orbit.pstb_with_workers(&[1e5], "vprobe", 1).unwrap();
        let gain = report.points[0].return_ratio;
        assert!(
            (gain - Complex64::new(-0.0185866, -0.0199546)).abs() < 1e-6,
            "{plates}: {gain:?}"
        );
    }
}
