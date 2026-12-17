//! Split a linear readout into adjoint-weighted device stamps at the strobe.
use crate::Result;
use zams_solve::{
    adjoint::step_linearize, voltage, Circuit, Node, Simulator, SpiceDeck, SpiceElement, GROUND,
};

pub(super) fn validate(circuit: &Circuit) -> Result<()> {
    if circuit.has_delay_history() {
        return Err("ledger cannot attribute transmission-line delay history with an instantaneous Jacobian".into());
    }
    Ok(())
}

/// Build just the flattened instance, retaining its model, parameter values,
/// terminal aliases and the full deck's bias options. This lets the solver
/// evaluate the same device Jacobians, including OSDI internal unknowns.
fn instance(
    deck: &SpiceDeck,
    element: &SpiceElement,
    full: &Circuit,
    native_index: usize,
    diode_index: usize,
    next_row: &mut usize,
) -> Result<(Circuit, Vec<Node>)> {
    // The input deck's native libraries have already been verified.
    let local = unsafe { deck.element_circuit(element)? };
    let mut rows = vec![None; local.initial().len()];
    for pin in &element.nodes {
        let id = super::node(&local, pin)?;
        if id != GROUND {
            rows[id.0] = Some(super::node(full, pin)?);
        }
    }
    if element.kind == 'd' {
        for (local_row, full_row) in local
            .diode_internal_rows(0)
            .zip(full.diode_internal_rows(diode_index))
        {
            if local_row != GROUND {
                rows[local_row.0] = Some(full_row);
            }
        }
    }
    if let Some(id) = local.branch(&element.name) {
        rows[id.0] = full.branch(&element.name);
    }
    // The builder visits flattened primitives in this order. For a BJT it
    // allocates all terminals first, then the private prime rows consecutively,
    // in the same order in the isolated stamp and in the full circuit.
    let rows = rows
        .into_iter()
        .enumerate()
        .map(|(i, pin)| {
            let row = match pin {
                Some(row) => row,
                None if element.kind == 'q' => Node(*next_row),
                None => local
                    .osdi_node_name(i)
                    .and_then(|name| full.osdi_node(native_index, name))
                    .ok_or_else(|| format!("missing row {i} for device {}", element.name))?,
            };
            if row != GROUND {
                *next_row = (*next_row).max(row.0 + 1);
            }
            Ok(row)
        })
        .collect::<Result<_>>()?;
    Ok((local, rows))
}

pub(super) struct Weight {
    pub name: String,
    pub terms: Vec<(Node, f64)>,
}

/// For A = G + C/h and A^T u = objective, the readout error is
/// sum_d (A_d^T u)^T dx. Each window supplies its own terminal state error
/// dx. The common h fixes the attribution convention in physical units.
pub(super) fn weights(
    deck: &SpiceDeck,
    nominal: &Simulator,
    objective: &[f64],
    h: f64,
) -> Result<Vec<Weight>> {
    let mut full = nominal.circuit.clone();
    let alpha = 1. / h;
    let (g, c) = full.transient_jacobians(nominal.time, &nominal.x)?;
    let lu = step_linearize(&g, &c, alpha, &[])?;
    let mut dual = objective.to_vec();
    lu.solve_transpose(&mut dual, &mut vec![0.; objective.len()]);
    let mut result = Vec::new();
    let (mut native_index, mut switch_index, mut diode_index) = (0, 0, 0);
    let mut next_row = 0;
    for e in deck.elements() {
        let (mut local, rows) = instance(deck, e, &full, native_index, diode_index, &mut next_row)?;
        diode_index += usize::from(e.kind == 'd');
        if e.kind == 's' {
            local.switch_mut(0).on = full.switch_mut(switch_index).on;
            switch_index += 1;
        }
        if matches!(e.kind, 'm' | 'n') {
            native_index += 1;
        }
        let bias: Vec<_> = rows.iter().map(|&r| voltage(&nominal.x, r)).collect();
        let (g, c) = local.transient_jacobians(nominal.time, &bias)?;
        let mut coefficients = vec![0.; rows.len()];
        for (i, &row) in rows.iter().enumerate() {
            let u = voltage(&dual, row);
            for (matrix, scale) in [(&g, u), (&c, u * alpha)] {
                for &(j, entry) in matrix.row(i) {
                    coefficients[j] += scale * entry;
                }
            }
        }
        if coefficients.iter().any(|v| !v.is_finite()) {
            return Err(format!("non-finite ledger weight for {}", e.name).into());
        }
        result.push(Weight {
            name: e.name.clone(),
            terms: rows
                .into_iter()
                .zip(coefficients)
                .filter(|(n, weight)| *n != GROUND && *weight != 0.)
                .collect(),
        });
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_solve::parse_spice_str;

    #[test]
    fn prime_rows_follow_each_instance_with_shared_and_grounded_pins() -> Result<()> {
        let deck = parse_spice_str(
            "prime rows
V1 c 0 1
V2 b 0 0
D1 b 0 junction
.model junction d(rs=1)
Q1 c b 0 model
Q2 c b b model
.model model npn(rc=2 rb=3 re=4)
Rend last 0 1
.end",
            None,
        )?;
        let full = unsafe { deck.build_circuit()? };
        let mut next = 0;
        let mut mapped = Vec::new();
        for e in deck.elements() {
            let (_, rows) = instance(&deck, e, &full, 0, 0, &mut next)?;
            if e.kind == 'q' {
                mapped.extend_from_slice(&rows[2..]);
                assert_eq!(
                    &rows[..2],
                    &[full.node("c").unwrap(), full.node("b").unwrap()]
                );
            }
        }
        let first = full.diode_anode(0).0 + 1;
        let last = full.node("last").unwrap().0;
        assert_eq!(mapped.len(), 6);
        assert_eq!(mapped, (first..last).map(Node).collect::<Vec<_>>());
        Ok(())
    }

    #[test]
    fn diode_sidewall_and_series_resistor_internal_rows_map_in_ledger() -> Result<()> {
        for model in [
            ".model dsw d(is=1e-14 cjo=1p jsw=1e-15 cjsw=0.5p rsw=50)",
            ".model dsw d(is=1e-14 cjo=1p jsw=1e-15 cjsw=0.5p rs=20 rsw=50)",
        ] {
            let deck = parse_spice_str(
                &format!(
                    "sidewall diode ledger
V1 a 0 0.7
D1 a 0 dsw area=1 pj=2
{model}
.end"
                ),
                None,
            )?;
            let full = unsafe { deck.build_circuit()? };
            let d1 = deck
                .elements()
                .iter()
                .find(|e| e.kind == 'd')
                .expect("diode element");
            let mut next = 0;
            let (local, rows) = instance(&deck, d1, &full, 0, 0, &mut next)?;
            let expected: Vec<_> = full.diode_internal_rows(0).collect();
            assert!(!expected.is_empty());
            for (local_row, full_row) in local.diode_internal_rows(0).zip(expected) {
                assert_eq!(rows[local_row.0], full_row);
            }
        }
        Ok(())
    }
}
