use super::*;
use crate::{parse_netlist, GROUND};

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
