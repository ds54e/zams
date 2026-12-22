use zams_solve::{
    linear::Backend, Bjt, BjtModel, BjtType, Circuit, CircuitBuilder, Mos1, MosType, Result,
    Source, GROUND,
};

// Exact cutoff makes the cold tangent singular. The floating junctions
// must move up to the rail before the temporary shunts can be released.
fn stack(rail_voltage: f64, count: usize) -> Result<(Circuit, Vec<f64>)> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let branch = b.voltage(rail, GROUND, Source::Dc(rail_voltage));
    let mut seed = vec![(rail, rail_voltage), (branch, count as f64 * 50e-6)];
    for i in 0..count {
        let a = b.node(&format!("anode{i}"));
        let q = b.node(&format!("base{i}"));
        let m = b.node(&format!("gate{i}"));
        b.current(GROUND, a, Source::Dc(50e-6));
        b.diode(a, q, 1e-17, 0.021);
        b.bjt(Bjt::new(
            BjtType::Npn,
            [q, q, m, GROUND],
            BjtModel::default(),
            300.15,
        )?);
        let mut mos = Mos1::new(MosType::Nmos, m, m, rail, rail);
        mos.gmin = 0.;
        mos.isat = 0.;
        b.mos1(mos);
        seed.extend([
            (a, rail_voltage + 2.07),
            (q, rail_voltage + 1.46),
            (m, rail_voltage + 0.76),
        ]);
    }
    let c = b.build()?;
    let mut guess = c.initial();
    for (node, v) in seed {
        guess[node.0] = v;
    }
    Ok((c, guess))
}

#[test]
fn shunted_stack_matches_direct_newton() -> Result<()> {
    for (v, n) in [(12., 1), (24., 16), (48., 100)] {
        let (mut reference, guess) = stack(v, n)?;
        // Starting on the conducting branch bypasses the continuation
        // portfolio entirely, so every reference iteration is checked.
        let expected = reference.operating_point(Some(&guess), None, &Backend::Sparse)?;
        assert_eq!(reference.dc_stats().stage, 0);
        let mut bits = None;
        for workers in [1, 4] {
            let (c, _) = stack(v, n)?;
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Sparse)?;
            let stats = c.dc_stats();
            assert_eq!(stats.portfolio_index, Some(0));
            assert!(stats.steps.gmin > 1);
            assert_eq!(x.len(), expected.len());
            assert!(c.dc_residual(0., &x)?.iter().all(|r| r.abs() < 1e-12));
            for (value, target) in x.iter().zip(&expected) {
                assert!((value - target).abs() < 1e-12);
            }
            let actual: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
            assert_eq!(*bits.get_or_insert_with(|| actual.clone()), actual);
        }
    }
    Ok(())
}

#[test]
fn shunts_cannot_mask_a_singular_or_rounded_away_reference() -> Result<()> {
    for weak_tie in [false, true] {
        let mut b = CircuitBuilder::new();
        let a = b.node("drain");
        let mut mos = Mos1::new(MosType::Nmos, a, GROUND, GROUND, GROUND);
        mos.isat = 0.;
        mos.gmin = 0.;
        b.mos1(mos);
        if weak_tie {
            // The only reference conductance disappears on the 1 S diagonal.
            let other = b.node("other");
            b.resistor(a, other, 1.);
            b.resistor(other, GROUND, 1e30);
        }
        b.current(GROUND, a, Source::Dc(1e-18));
        let c = b.build()?;
        for workers in [1, 4] {
            c.set_osdi_workers(workers);
            let error = c.dc(0., &Backend::Sparse).unwrap_err().to_string();
            assert!(
                error.contains("singular") && error.contains("drain"),
                "{error}"
            );
            assert!(c.dc_stats().portfolio_index.is_none());
        }
    }
    Ok(())
}
