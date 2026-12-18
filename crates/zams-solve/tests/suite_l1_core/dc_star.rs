//! DC convergence with large fanout and independent voltage scales.
use zams_solve::{linear::Backend, *};

fn solve(c: &Circuit) -> Result<Vec<f64>> {
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Auto)?;
        assert_eq!(c.dc_stats().stage, 0, "unexpected DC continuation");
        for (i, r) in c.dc_residual(0., &x)?.iter().enumerate() {
            assert!(r.abs() < 1e-12, "physical residual at row {i} = {r:e}");
        }
        Ok(x)
    };
    let serial = run(1)?;
    let parallel = run(20)?;
    for (i, (a, b)) in serial.iter().zip(&parallel).enumerate() {
        assert_eq!(a.to_bits(), b.to_bits(), "row {i}");
    }
    Ok(serial)
}

// Each nearly open branch contributes a substantial conductance to
// the rail diagonal but draws only microamps from the voltage source.
fn star(branches: impl Iterator<Item = (f64, f64)>, leakage: f64) -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let source = b.voltage(rail, GROUND, Source::Dc(12.));
    let mut expected = 0.;
    for (series, load) in branches {
        let leaf = b.private_node();
        b.resistor(rail, leaf, series);
        b.resistor(leaf, GROUND, load);
        if leakage > 0. {
            b.diode(GROUND, leaf, leakage, 0.026);
        }
        // At 12 V of reverse bias the exponential is negligible.
        expected += (12. + leakage * load) / (series + load);
    }
    // Reversing a zero-volt source gives the linear solve a -0.0
    // coordinate that a vanishing refinement step must leave intact.
    let zero = b.private_node();
    b.voltage(GROUND, zero, Source::Dc(0.));
    let x = solve(&b.build()?)?;
    if leakage == 0. {
        assert_eq!(x[zero.0].to_bits(), (-0.0_f64).to_bits());
    }
    assert_eq!(x[rail.0], 12.);
    assert!((x[source.0] + expected).abs() < 1e-12);
    Ok(())
}

#[test]
fn linear_star_275_four_point_seven_ohm_branches() -> Result<()> {
    star(std::iter::repeat_n((4.7, 1e7), 275), 0.)
}

#[test]
fn reverse_biased_diode_star_320_branches() -> Result<()> {
    // With the weaker load the line search can stall before the usual
    // update check accepts the voltage source's tiny current correction.
    for load in [1e7, 1e12] {
        star(std::iter::repeat_n((4.7, load), 320), 1e-14)?;
    }
    Ok(())
}

#[test]
fn randomized_linear_star_2660_branches() -> Result<()> {
    let mut seed = 123_456_789_u32;
    let mut rand = || {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        f64::from(seed) / (1. + f64::from(u32::MAX))
    };
    let branches = (0..2660).map(|_| {
        let series = [4.7, 5.1, 5.6, 6.2][(4. * rand()) as usize];
        (series, 1e7 * (1. + rand()))
    });
    star(branches, 0.)
}

// B1 out 0 V=2-V(out)^2. The voltage-source adapter contributes
// the expression to the KVL row and reads the output voltage.
struct BSource([Node; 3]);
impl DeviceEval for BSource {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = p.x[2];
        s.f[0] = 2. - v * v;
        s.f[1] = -s.f[0];
        s.jf[2] = -2. * v;
        s.jf[5] = 2. * v;
        Default::default()
    }
}

#[test]
fn megavolt_divider_and_unrelated_b_source() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let mid = b.node("mid");
    let out = b.node("out");
    b.voltage(rail, GROUND, Source::Dc(1e6));
    b.resistor(rail, mid, 1e3);
    b.resistor(mid, GROUND, 1e3);
    // Even the B-source's own branch current exceeds the voltage radius.
    let branch = b.dependent_voltage("b1", out, GROUND)?;
    b.resistor(out, GROUND, 1e-3);
    b.device(Box::new(BSource([GROUND, branch, out])));
    let c = b.build()?;
    let x = solve(&c)?;
    assert_eq!(x[mid.0], 5e5);
    assert!((x[out.0] - 1.).abs() < 1e-10);
    assert!((x[branch.0] + 1000.).abs() < 1e-9);
    assert!(c.dc_stats().iterations < 20);
    Ok(())
}

#[test]
fn cold_diode_seeds_grounded_high_voltage_supplies() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.voltage(GROUND, p, Source::Dc(1e6));
    b.voltage(n, GROUND, Source::Dc(1e6));
    b.diode(p, n, 1e-9, 0.026);
    let c = b.build()?;
    let x = solve(&c)?;
    assert_eq!((x[p.0], x[n.0]), (-1e6, 1e6));
    assert!(c.dc_stats().iterations < 10);
    Ok(())
}
