//! Exercise the public failure paths as well as the independently inspectable witness.
use std::collections::{BTreeMap, BTreeSet};
use zams_solve::{
    api::Coupling, linear::Backend, CircuitBuilder, ConstraintAnalysis, DcSweep, IdealConflict,
    Logic, Node, Result, Source, SsL2e, GROUND,
};

fn source(b: &mut CircuitBuilder, name: &str, p: Node, n: Node, v: f64) -> Result<Node> {
    b.named_voltage(name, p, n, Source::Dc(v), Default::default())
}

fn check_witness(conflict: &IdealConflict, expected: &[Node]) {
    let rows: BTreeSet<_> = conflict.terms.iter().map(|term| term.row).collect();
    assert_eq!(rows, expected.iter().copied().collect());
    let mut lhs = BTreeMap::<Node, f64>::new();
    let mut rhs = 0.;
    for term in &conflict.terms {
        assert_ne!(term.weight, 0.);
        for &(node, coefficient) in &term.coefficients {
            *lhs.entry(node).or_default() += term.weight * coefficient;
        }
        rhs += term.weight * term.rhs;
    }
    assert!(lhs.values().all(|&v| v == 0.));
    assert_ne!(rhs, 0.);
    assert_eq!(rhs, conflict.contradiction);
}

#[test]
fn parallel_clamps_structural_witness_and_time_dependent_conflict() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("pad");
    let reference = source(&mut b, "vref", p, GROUND, 1.)?;
    let drive = b.named_voltage(
        "vdrive",
        GROUND,
        p,
        Source::Pwl(vec![(0., -1.), (1., -2.)]),
        Default::default(),
    )?;
    let c = b.build()?;
    // The rank deficiency is already present when the voltages agree.
    let hall = c.structural_singularity(ConstraintAnalysis::Dc).unwrap();
    assert_eq!(hall.columns, [reference.0, drive.0]);
    assert_eq!(hall.rows, [p.0]);
    let first = c.dc(0., &Backend::Auto).unwrap_err().to_string();
    assert!(
        first.contains("structurally singular") && !first.contains("ideal constraint conflict"),
        "{first}"
    );
    assert!(
        first.contains("columns [1, 2] share only rows [0]"),
        "{first}"
    );
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
    let conflict = c
        .ideal_constraint_conflict(1., ConstraintAnalysis::Dc)
        .unwrap();
    check_witness(&conflict, &[reference, drive]);
    let failure = c.dc(1., &Backend::Auto).unwrap_err().to_string();
    assert!(
        failure.contains("ideal constraint conflict")
            && failure.contains("vref")
            && failure.contains("vdrive"),
        "{failure}"
    );
    Ok(())
}

#[test]
fn controlled_source_loop_excludes_unrelated_clamp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let y = b.node("y");
    let z = b.node("unrelated");
    let bias = source(&mut b, "vbias", x, GROUND, 1.)?;
    let amplifier = b.vcvs(y, GROUND, x, GROUND, 3.);
    let clamp = source(&mut b, "vclamp", y, GROUND, 2.)?;
    source(&mut b, "vunrelated", z, GROUND, 42.)?;
    let c = b.build()?;
    let conflict = c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .unwrap();
    check_witness(&conflict, &[bias, amplifier, clamp]);
    assert!(c
        .dc(0., &Backend::Sparse)
        .unwrap_err()
        .to_string()
        .contains("vclamp"));
    Ok(())
}

#[test]
fn rejected_ideal_contact_names_only_the_active_constraints() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let y = b.node("y");
    source(&mut b, "vhigh", x, GROUND, 1.)?;
    source(&mut b, "vlow", y, GROUND, 0.)?;
    let mut c = b.build()?;
    let old = c.dc(0., &Backend::Auto)?;
    let message = c
        .close_contact_at_jump(0., x, y, &old, &Backend::Auto)
        .unwrap_err()
        .to_string();
    for label in ["ideal constraint conflict", "vhigh", "vlow", "contact"] {
        assert!(message.contains(label), "{message}");
    }
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Transient)
        .is_none());
    assert_eq!(old, c.dc(0., &Backend::Auto)?);
    Ok(())
}

#[test]
fn inductor_is_an_ideal_short_only_at_dc() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let v = source(&mut b, "v1", x, GROUND, 2.)?;
    let l = b.inductor(x, GROUND, 1e-3);
    let c = b.build()?;
    check_witness(
        &c.ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
            .unwrap(),
        &[v, l],
    );
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Transient)
        .is_none());
    Ok(())
}

#[test]
fn sweep_uses_the_applied_value_and_transition_uses_the_live_value() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    source(&mut b, "vswept", x, GROUND, 3.)?;
    b.transition_voltage(x, GROUND, 3., 0., 1., 1.)?;
    let c = b.build()?;
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
    let sweep = DcSweep {
        source: "vswept".into(),
        start: 4.,
        stop: 4.,
        step: 1.,
    };
    let failure = c.dc_sweep(&sweep, &Backend::Auto).unwrap_err().to_string();
    assert!(
        failure.contains("ideal constraint conflict") && failure.contains("transition 0"),
        "{failure}"
    );
    Ok(())
}

#[test]
fn recheck_uses_pre_sum_coefficients_when_rounding_erases_rank() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let y = b.node("y");
    source(&mut b, "vxy", x, y, 1.)?;
    // (1 + eps) x - y = 0 is consistent with x - y = 1 at x = -1/eps.
    // Assembly rounds its first coefficient to 1 and the tangent loses rank.
    b.vcvs(x, y, x, GROUND, -2_f64.powi(-60));
    let c = b.build()?;
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
    let failure = c.dc(0., &Backend::Auto).unwrap_err().to_string();
    assert!(!failure.contains("ideal constraint conflict"), "{failure}");
    Ok(())
}

#[test]
fn finite_resistance_on_branch_row_changes_the_original_kvl() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let branch = source(&mut b, "v1", x, GROUND, 1.)?;
    source(&mut b, "v2", x, GROUND, 0.)?;
    b.resistor(branch, GROUND, 0.25);
    let c = b.build()?;
    assert_eq!(c.dc(0., &Backend::Auto)?[branch.0], 0.25);
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
    Ok(())
}

#[test]
fn eight_healthy_finite_resistance_controls() -> Result<()> {
    for r in [1e-6, 1e-3, 0.5, 1., 50., 1e3, 1e6, 1e12] {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        let pad = b.node("pad");
        source(&mut b, "supply", rail, GROUND, 1.)?;
        let clamp = source(&mut b, "clamp", pad, GROUND, 0.)?;
        let mut driver = SsL2e::new(rail, pad, GROUND, r, Coupling::Pin4);
        driver.drive(0., Logic::High, 6, 6);
        b.l2e(driver);
        let c = b.build()?;
        let bias = c.dc(0., &Backend::Auto)?;
        assert!((bias[clamp.0] * r - 1.).abs() < 1e-12, "R={r}");
        for analysis in [ConstraintAnalysis::Dc, ConstraintAnalysis::Transient] {
            assert!(c.ideal_constraint_conflict(0., analysis).is_none(), "R={r}");
        }
    }
    Ok(())
}

#[test]
fn numeric_singularity_with_a_perfect_matching_still_reports_a_voltage_cycle() -> Result<()> {
    let c = zams_solve::parse_netlist("Va x y 1\nVb y z 2\nVc z x -4\nR1 x 0 1")?;
    let rows = ["va", "vb", "vc"].map(|name| c.branch(name).unwrap());
    check_witness(
        &c.ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
            .unwrap(),
        &rows,
    );
    let failure = c.dc(0., &Backend::Auto).unwrap_err().to_string();
    assert!(
        failure.contains("ideal constraint conflict") && !failure.contains("structurally singular"),
        "{failure}"
    );
    Ok(())
}

#[test]
fn explicit_ic_clamp_is_active_only_for_initial_dc() -> Result<()> {
    use zams_solve::{parse_spice_str, Config, Simulator};
    let deck = parse_spice_str("init clamp\nVref p 0 1\n.ic v(p)=2\n.end", None)?;
    // This deck contains built-in elements only.
    let c = unsafe { deck.build_circuit() }?;
    assert_eq!(c.dc(0., &Backend::Auto)?[c.node("p").unwrap().0], 1.);
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
    check_witness(
        &c.ideal_constraint_conflict(0., ConstraintAnalysis::InitialDc)
            .unwrap(),
        &[c.node("p").unwrap(), c.branch("vref").unwrap()],
    );
    let failure = Simulator::new(c, Config::default(), vec![], true)
        .err()
        .unwrap()
        .to_string();
    assert!(
        failure.contains("initial condition") && failure.contains("vref"),
        "{failure}"
    );
    Ok(())
}

#[path = "support/osdi_dir.rs"]
mod osdi_dir;

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn psp103_sar_eight_bit_clamps_and_their_finite_r_controls() -> Result<()> {
    use zams_solve::{parse_spice_file, Simulator};
    let path = osdi_dir::osdi_dir().join("oracle/kt5/kt5_psp103_comp_dac.sp");
    let deck = parse_spice_file(path)?;
    for bit in 0..8 {
        let voltage = (bit + 1) as f64 / 8.;
        let resistance = 10_f64.powi(bit - 3);
        for ideal in [false, true] {
            // The archived deck pins its PSP103 library and model cards.
            let mut b = unsafe { deck.circuit_builder() }?;
            let pad = b.node(&format!("bit{bit}"));
            let driven = if ideal { pad } else { b.node("test_driver") };
            let branch = source(&mut b, "vtest", driven, GROUND, voltage)?;
            if !ideal {
                b.resistor(driven, pad, resistance);
            }
            let c = b.build()?;
            let witness = c.ideal_constraint_conflict(0., ConstraintAnalysis::Transient);
            if ideal {
                check_witness(
                    &witness.unwrap(),
                    &[branch, c.branch(&format!("vb{bit}")).unwrap()],
                );
                let cause = c
                    .solve_consistent_ic_at_jump(0., &c.initial(), &Backend::Auto)
                    .unwrap_err();
                assert!(
                    cause.to_string().contains("ideal constraint conflict"),
                    "{cause}"
                );
            } else {
                assert!(witness.is_none(), "bit {bit}, R={resistance}");
                let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
                let _ = sim.step(1e-12)?;
                assert!((sim.x[branch.0] * resistance + voltage).abs() < 1e-9);
            }
        }
    }
    Ok(())
}
