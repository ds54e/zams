use super::*;
use crate::{parse_netlist, GROUND};

#[test]
fn bjt_detection_follows_device_order_and_slice_identity() -> Result<()> {
    let c = parse_netlist(
        "Q1 c b e plain\nM1 c b e 0 nm w=10u l=1u\nQ2 c b e qm\nQ3 c b e qm\n\
         .model plain npn\n.model qm npn(cje=1p tr=470p)\n.model nm nmos(level=1)",
    )?;
    // Q1 has no charge. The MOS channel and the parallel BJTs have
    // equal pin values, but only the three BJTs share registered slices.
    let mut is_bjt = bjt_matcher(&c);
    let mut matched = Vec::new();
    let mut same_pins = 0;
    for dev in &c.core.devices {
        let nodes = dev.0.nodes();
        if is_bjt(nodes) {
            matched.push(nodes);
        } else if nodes == c.bjt_nodes(0) {
            same_pins += 1;
        }
    }
    assert!(same_pins > 0);
    assert_eq!(matched.len(), 3);
    for (i, pins) in matched.into_iter().enumerate() {
        assert!(std::ptr::eq(pins, c.bjt_nodes(i)));
    }
    Ok(())
}

#[test]
fn plates_and_junctions_reproduce_the_ac_capacitance() -> Result<()> {
    let circuit = parse_netlist(
        "Vcc cc 0 3\nRb b 0 1k\nRc cc c 590\nRe e 0 2k\nRa a 0 200\n\
         C1 a b 5n\nCbe b e 10p\nQ1 c b e qm\n.model qm npn(tf=300p tr=470p cje=1p vaf=50)\n\
         Ru u 0 1k\nD1 u 0 large\n.model large d(cjo=5n tt=1n)\nD2 a c small\n.model small d(tt=1n)",
    )?;
    check_reconstruction(&circuit, 0.)
}

fn check_reconstruction(circuit: &Circuit, tolerance: f64) -> Result<()> {
    let bias = circuit.dc(0., &Backend::Auto)?;
    FrozenMatrix::at_with(circuit, 0., &bias, |_, c, devices| {
        let edges = charge_edges(circuit, devices, c.dim());
        let mut rebuilt = Matrix::new(c.dim());
        for edge in edges {
            for (i, sign) in edge.rows.into_iter().zip([1., -1.]) {
                if i != c.dim() {
                    for &(j, v) in &edge.terms {
                        rebuilt.add(i, j, sign * v);
                    }
                }
            }
        }
        for i in 0..c.dim() {
            for j in 0..c.dim() {
                let v = c.get(i, j);
                let actual = rebuilt.get(i, j);
                assert!(
                    (actual - v).abs() <= tolerance * v.abs(),
                    "C[{i},{j}] {actual:e} vs {v:e}"
                );
            }
        }
    })?;
    Ok(())
}

#[test]
fn scaled_pnp_and_mosfet_reproduce_the_ac_capacitance() -> Result<()> {
    let circuit = parse_netlist(
        "Vcc cc 0 -3\nRb b 0 1k\nRc cc c 590\nRe e 0 2k\nRa a 0 200\n\
         C1 a b 5n\nQ1 c b e qm area=3 m=2\n.model qm pnp(tf=300p tr=470p cje=1p cjc=2p cjs=1p)\n\
         Vdd dd 0 3\nRd dd d 2k\nVg g 0 1\nM1 d g 0 0 nm w=10u l=1u m=4\n\
         .model nm nmos(level=1 vto=0.5 kp=100u tox=10n cgso=1n cgdo=1n)",
    )?;
    check_reconstruction(&circuit, 4. * f64::EPSILON)
}

#[test]
fn unaccounted_storage_preserves_assembled_rows() -> Result<()> {
    let circuit = parse_netlist(
        "Vcc cc 0 3\nRb b 0 1k\nRc cc c 590\nRe e 0 2k\nRa a 0 200\n\
         C1 a b 5n\nQ1 c b e qm\n.model qm npn(cje=1p tr=470p)",
    )?;
    let bias = circuit.dc(0., &Backend::Auto)?;
    FrozenMatrix::at_with(&circuit, 0., &bias, |g, c, devices| {
        assert!(!charge_cuts(&circuit, &mut g.clone(), &mut c.clone(), devices, None).is_empty());
        // Emulate an additional storage law absent from the device list.
        let b = circuit.node("b").unwrap().0;
        let e = circuit.node("e").unwrap().0;
        c.add(b, e, 1e-20);
        let (original_g, original_c) = (g.clone(), c.clone());
        assert!(charge_cuts(&circuit, g, c, devices, None).is_empty());
        for i in 0..c.dim() {
            assert_eq!(g.row(i), original_g.row(i));
            assert_eq!(c.row(i), original_c.row(i));
        }
    })?;
    Ok(())
}

#[test]
fn ground_is_never_a_floating_base() -> Result<()> {
    let c = parse_netlist("R1 b 0 1k")?;
    let b = c.node("b").unwrap();
    assert!(!floating_base(&c, &[], &storage_links(&c), GROUND, b));
    Ok(())
}

#[test]
fn floating_base_tolerates_roundoff_in_a_large_capacitor_column() -> Result<()> {
    // At x, -10 uF + (10 uF + 1 pF) - 1 pF leaves roundoff larger than
    // the base-only tolerance. The smaller y column needs its own scale.
    for (shunt, floating) in [("", true), ("Cg x 0 1e-18", false), ("Cg y 0 1e-21", false)] {
        let c = parse_netlist(&format!(
            "Cbe b e 1p\nCex e x 10u\nCxy x y 1p\n\
             Rb b 0 1k\nRe e 0 1k\nRx x 0 1k\nRy y 0 1k\n{shunt}"
        ))?;
        let b = c.node("b").unwrap();
        let rows = c.with_lti(&Backend::Auto, |_, _, matrix| pencil(&matrix))?;
        assert_eq!(
            floating_base(&c, &rows, &storage_links(&c), b, b),
            floating,
            "{shunt}"
        );
    }
    Ok(())
}

#[test]
fn one_way_charge_must_balance_inside_the_island() -> Result<()> {
    let c = parse_netlist("Cbe b e 1p\nRb b 0 1k\nRe e 0 1k\nRx x 0 1k")?;
    let [b, e, x] = ["b", "e", "x"].map(|name| c.node(name).unwrap());
    // Vx controls charge at b without a reciprocal link. A partner at x
    // balances the full column, but only a partner at e balances the island.
    for (partner, floating) in [(e, true), (x, false)] {
        let mut rows = c.with_lti(&Backend::Auto, |_, _, matrix| pencil(&matrix))?;
        rows[b.0].c.insert(x.0, Entry::new(-1e-12));
        rows[partner.0].c.insert(x.0, Entry::new(1e-12));
        assert_eq!(floating_base(&c, &rows, &storage_links(&c), b, b), floating);
    }
    Ok(())
}
