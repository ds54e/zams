//! Combine built-in device tangents with the linear G and independent
//! forcing stamps. The Jacobian and its offsets have distinct destinations.
//! No contributor index is used to break a tie between different cards.
use super::{
    error, voltage, Device, Diode, Entry, Matrix, Node, PreparedDevice, Result, SlotMap, StampKey,
    GROUND,
};
use std::sync::Arc;

const JUNCTION: u8 = 5;
const LOCAL_DEVICE: u8 = 6;

#[derive(Clone, Copy, Debug)]
pub(super) enum Term {
    Fixed(f64),
    Source(usize, bool),
    Junction(usize, bool),
    Offset(usize, usize),
    Derivative(usize, usize),
}

#[derive(Default)]
pub(super) struct Origins {
    pub devices: Vec<usize>,
    pub junctions: Vec<usize>,
}

#[derive(Clone, Debug)]
pub(super) struct Plan {
    slots: SlotMap<(Node, Node)>,
    terms: Vec<Term>,
}

// Term::Fixed holds the original, unreduced contributors to G. Keep the
// plan with its matrix and expose only shared access through Deref. Every
// matrix edit must discard the plan or replace it with a matching one.
#[derive(Clone, Debug)]
pub(super) struct Conductance {
    matrix: Matrix,
    pub plan: Option<Arc<Plan>>,
}

impl std::ops::Deref for Conductance {
    type Target = Matrix;
    fn deref(&self) -> &Matrix {
        &self.matrix
    }
}

impl Conductance {
    pub fn new(matrix: Matrix, plan: Option<Arc<Plan>>) -> Self {
        Self { matrix, plan }
    }

    pub fn edit(&mut self) -> &mut Matrix {
        self.plan = None;
        &mut self.matrix
    }

    pub fn restamp(&mut self, next: Self) {
        self.matrix.copy_values(&next.matrix);
        self.plan = next.plan;
    }
}

impl Origins {
    pub fn bind(
        self,
        linear: &[(Entry, StampKey)],
        sources: &SlotMap<Node>,
        keys: &[StampKey],
        devices: &[Device],
        diodes: &[Diode],
    ) -> Result<Plan> {
        // Ground has no matrix column. Reserve it for the offset of each
        // live equation. Emit every local pin even when several alias.
        let mut descriptors = Vec::new();
        let mut terms = Vec::new();
        let mut push = |row: Node, col: Node, key, term| {
            if row != GROUND {
                descriptors.push(((row, col), key));
                terms.push(term);
            }
        };
        // Rows with no device pin already have their complete linear
        // fold. In particular a single clamp on a large extracted RC
        // network must not duplicate the whole extraction at every step.
        let active: std::collections::BTreeSet<_> = devices
            .iter()
            .flat_map(|d| d.0.nodes().iter().copied())
            .chain(diodes.iter().flat_map(|d| [d.p, d.n]))
            .collect();
        for &((i, j, v), key) in linear {
            if j != GROUND && v != 0. && active.contains(&i) {
                push(i, j, key, Term::Fixed(v));
            }
        }
        for (row, pins) in sources.groups() {
            if !active.contains(&row) {
                continue;
            }
            for &pin in pins {
                let mut key = keys[pin / 2];
                key.ordinal += pin % 2;
                push(row, GROUND, key, Term::Source(pin / 2, pin % 2 != 0));
            }
        }
        let mut previous = None;
        let mut ordinal = 0;
        for (d, (&path, diode)) in self.junctions.iter().zip(diodes).enumerate() {
            if previous != Some(path) {
                ordinal = 0;
                previous = Some(path);
            }
            for (i, row) in [diode.p, diode.n].into_iter().enumerate() {
                let mut emit = |col, negative| {
                    push(
                        row,
                        col,
                        StampKey {
                            path,
                            kind: JUNCTION,
                            ordinal,
                        },
                        Term::Junction(d, negative),
                    );
                    ordinal += 1;
                };
                emit(GROUND, i != 0);
                if diode.area != 0. {
                    for (j, col) in [diode.p, diode.n].into_iter().enumerate() {
                        if col != GROUND {
                            emit(col, i != j);
                        }
                    }
                }
            }
        }
        previous = None;
        for (d, (&path, dev)) in self.devices.iter().zip(devices).enumerate() {
            if previous != Some(path) {
                ordinal = 0;
                previous = Some(path);
            }
            let nodes = dev.0.nodes();
            for (i, &row) in nodes.iter().enumerate() {
                let mut key = StampKey {
                    path,
                    kind: LOCAL_DEVICE,
                    ordinal,
                };
                push(row, GROUND, key, Term::Offset(d, i));
                for (j, &col) in nodes.iter().enumerate() {
                    // Ordinals count every local pair, including absent ones.
                    key.ordinal += 1;
                    if col != GROUND && super::flow_slot(&*dev.0, i, j) {
                        push(row, col, key, Term::Derivative(d, i * nodes.len() + j));
                    }
                }
                ordinal += nodes.len() + 1;
            }
        }
        let slots = SlotMap::bind((0..terms.len()).collect(), |i| descriptors[i]).map_err(error)?;
        Ok(Plan { slots, terms })
    }
}

#[derive(Clone, Debug)]
pub(super) struct Bound {
    destinations: Vec<usize>,
    junctions: Vec<(f64, f64)>,
}

impl Plan {
    /// Export the already ordered terms at bind time only. Ground columns
    /// are offsets and never contribute to the physical Jacobian.
    pub(super) fn visit_jacobian(&self, mut visit: impl FnMut(usize, usize, usize, Term)) {
        for ((i, j), inputs) in self.slots.groups() {
            if j != GROUND {
                for (rank, &input) in inputs.iter().enumerate() {
                    visit(i.0, j.0, rank, self.terms[input]);
                }
            }
        }
    }

    pub fn resolve(&self, pattern: &Matrix, n: usize) -> Bound {
        let destinations = self
            .slots
            .groups()
            .map(|((row, col), _)| {
                if col == GROUND {
                    row.0
                } else {
                    pattern.slot(row.0, col.0)
                }
            })
            .collect();
        Bound {
            destinations,
            junctions: vec![(0., 0.); n],
        }
    }

    pub fn offsets(
        &self,
        bound: &mut Bound,
        (diodes, devices): (&[Diode], &[PreparedDevice]),
        sources: &[f64],
        x: &[f64],
        delta: bool,
        rhs: &mut [f64],
    ) {
        for (diode, dst) in diodes.iter().zip(&mut bound.junctions) {
            let v = voltage(x, diode.p) - voltage(x, diode.n);
            let (_, i, g) = diode.tangent(v);
            *dst = (if delta { -i } else { g * v - i }, g);
        }
        for ((row, col), inputs) in self.slots.groups() {
            if col != GROUND {
                continue;
            }
            rhs[row.0] = inputs.iter().fold(0., |sum, &i| {
                let value = match self.terms[i] {
                    Term::Source(s, negative) => signed(sources[s], negative),
                    Term::Junction(d, negative) => signed(bound.junctions[d].0, negative),
                    Term::Offset(d, r) => {
                        let stamp = &devices[d];
                        let mut offset = -stamp.out.f[r];
                        if !delta {
                            for (j, &v) in stamp.local.iter().enumerate() {
                                offset += stamp.out.jf[r * stamp.local.len() + j] * v;
                            }
                        }
                        offset
                    }
                    _ => unreachable!(),
                };
                sum + value
            });
        }
    }

    pub fn jacobian(
        &self,
        bound: &Bound,
        devices: &[PreparedDevice],
        entries: &mut [(usize, f64)],
    ) {
        for (((_, col), inputs), &slot) in self.slots.groups().zip(&bound.destinations) {
            if col == GROUND {
                continue;
            }
            entries[slot].1 = inputs.iter().fold(0., |sum, &i| {
                sum + match self.terms[i] {
                    Term::Fixed(g) => g,
                    Term::Junction(d, negative) => signed(bound.junctions[d].1, negative),
                    Term::Derivative(d, k) => devices[d].out.jf[k],
                    _ => unreachable!(),
                }
            });
        }
    }
}

fn signed(value: f64, negative: bool) -> f64 {
    if negative {
        -value
    } else {
        value
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Circuit, DcTerms, Equation};
    use super::*;

    #[test]
    fn canonical_flow_tracks_restamped_and_edited_conductance() -> Result<()> {
        let deck = |r| {
            crate::parse_spice_str(
                &format!("Nonlinear shunt\n.option gmin=0\nR1 a 0 {r}\nD1 a 0 1p 0.026"),
                None,
            )?
            .builtin_builder()
        };
        let original = deck(2.)?.build()?;
        let i = original.node("a").unwrap().0;
        let x = original.initial();
        let tangent = original.core.diodes[0].tangent(0.).2;
        let check = |c: &Circuit, g: f64| {
            let mut w = c.workspace.lock().unwrap();
            for shunt in [0., 0.125, 0.] {
                let dc = DcTerms {
                    g: shunt,
                    ..DcTerms::CLEAN
                };
                w.stamp_locked(c, 0., &x, Equation::Dc(dc), None);
                assert_eq!(w.matrix.get(i, i), (g + tangent) + shunt);
            }
        };
        assert!(original.core.g.plan.is_some());
        check(&original, 0.5);

        // A sweep rebuilds the plan even when the CSR pattern is identical.
        let mut edited = original.restamp_sweep(deck(4.)?)?;
        assert!(edited.core.g.plan.is_some());
        check(&edited, 0.25);

        // A private replay editing G directly has no new contributor list.
        Arc::make_mut(&mut edited.core).g.edit().add(i, i, 1.);
        edited.workspace = edited.fresh_workspace();
        assert!(edited.core.g.plan.is_none());
        check(&edited, 1.25);
        check(&original, 0.5);
        Ok(())
    }
}
