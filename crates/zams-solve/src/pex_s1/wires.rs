use crate::{
    error,
    linear::Matrix,
    pex_adjoint::{PexElement, RcValue},
    Node, Result, GROUND,
};
use std::collections::BTreeSet;

/// One physical resistor or capacitor and its optional extraction site.
/// Coordinates retain the extractor's units, independent of terminal order.
#[derive(Clone, Debug)]
pub struct WireEdge {
    pub element: PexElement,
    pub xy: Option<[f64; 2]>,
}

/// Undirected edges in canonical (smaller node, larger node, name) order.
/// Parallel devices retain separate identities and derivative columns.
#[derive(Clone, Debug, Default)]
pub struct WireEdges(Vec<WireEdge>);

impl WireEdges {
    /// Use the same case-insensitive flattened element identities as PexCircuit.
    pub fn new(mut edges: Vec<WireEdge>) -> Result<Self> {
        let mut names = BTreeSet::new();
        for edge in &mut edges {
            let PexElement {
                name,
                terminals,
                value,
            } = &mut edge.element;
            if name.trim().is_empty() || !names.insert(name.to_ascii_lowercase()) {
                return Err(error(format!("empty or duplicate wire name {name}")));
            }
            let valid = match *value {
                RcValue::Ohms(r) => r.is_finite() && r > 0. && r.recip().is_finite(),
                RcValue::Farads(c) => c.is_finite() && c > 0.,
            };
            if !valid
                || terminals.0 == terminals.1
                || edge
                    .xy
                    .is_some_and(|[x, y]| !x.is_finite() || !y.is_finite())
            {
                return Err(error(format!("invalid wire edge {name}")));
            }
            if terminals.0 > terminals.1 {
                *terminals = (terminals.1, terminals.0);
            }
        }
        edges.sort_unstable_by(|a, b| {
            let (a, b) = (&a.element, &b.element);
            a.terminals
                .cmp(&b.terminals)
                .then_with(|| a.name.cmp(&b.name))
        });
        Ok(Self(edges))
    }

    pub fn iter(&self) -> std::slice::Iter<'_, WireEdge> {
        self.0.iter()
    }

    pub(super) fn check_nodes(&self, dim: usize, branch: Option<Node>) -> Result<()> {
        for edge in self.iter() {
            let (p, n) = edge.element.terminals;
            if [p, n]
                .into_iter()
                .any(|v| v != GROUND && (v.0 >= dim || Some(v) == branch))
            {
                return Err(error(format!(
                    "invalid wire terminal on {}",
                    edge.element.name
                )));
            }
        }
        Ok(())
    }

    /// Add each edge once to a bare G,C pair. Skip this step when taking
    /// Jacobians from a circuit which already contains the parasitics.
    pub fn stamp(&self, g: &mut Matrix, c: &mut Matrix) -> Result<()> {
        if g.dim() != c.dim() {
            return Err(error("wire matrix dimension mismatch"));
        }
        self.check_nodes(g.dim(), None)?;
        for edge in self.iter() {
            let (m, y) = match edge.element.value {
                RcValue::Ohms(r) => (&mut *g, r.recip()),
                RcValue::Farads(c_f) => (&mut *c, c_f),
            };
            // Ground sorts last and has no MNA row.
            let (p, n) = edge.element.terminals;
            m.add(p.0, p.0, y);
            if n != GROUND {
                m.add(n.0, n.0, y);
                m.add(p.0, n.0, -y);
                m.add(n.0, p.0, -y);
            }
        }
        Ok(())
    }
}
