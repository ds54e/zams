//! Elimination of independent ideal voltage laws. The topology, the affine
//! offset and the two incidence solves are independent of the analysis.
use super::{Core, Node, GROUND};

pub(super) struct Edge {
    pub p: Node,
    pub n: Node,
    pub branch: usize,
    pub source: usize,
}

#[derive(Clone, Copy)]
struct Link {
    node: usize,
    parent: usize,
    branch: usize,
    sign: f64,
}

pub(super) struct Forest {
    pub edges: Vec<Edge>,
    // Each nonzero row of P has a single unit entry. Grounded trees and
    // branch-current slots have no column.
    pub column: Vec<Option<usize>>,
    pub roots: Vec<usize>,
    order: Vec<Link>,
}

impl Forest {
    pub fn new(core: &Core) -> Option<Self> {
        let ground = core.init.len();
        let mut edges = Vec::with_capacity(core.kvl.len());
        let mut adjacent = vec![Vec::new(); ground + 1];
        // KVL records follow branch allocation order, the order of the
        // incidence columns in each CSR row (including the virtual ground).
        for law in &core.kvl {
            let source = law.source?;
            if law.control_term.is_some() || !law.is_voltage_source {
                return None;
            }
            let branch = law.row.0;
            let (_, _, p, n, _) = core.linear_branches[law.voltage_term];
            if [p, n]
                .iter()
                .any(|&v| v != GROUND && core.current_rows[v.0])
            {
                return None;
            }
            edges.push(Edge {
                p,
                n,
                branch,
                source,
            });
            let [a, b] = [p, n].map(|v| v.0.min(ground));
            for (node, parent, sign) in [(a, b, 1.), (b, a, -1.)] {
                adjacent[parent].push(Link {
                    node,
                    parent,
                    branch,
                    sign,
                });
            }
        }

        let mut column = vec![None; ground];
        let mut roots = vec![];
        let mut seen = vec![false; ground + 1];
        let mut order = Vec::with_capacity(edges.len());
        // Iterative traversal avoids recursion on deep series stacks. Reverse
        // sibling order here gives ascending CSR order in the bottom-up pass.
        for root in std::iter::once(ground).chain(0..ground) {
            if seen[root] || (root != ground && core.current_rows[root]) {
                continue;
            }
            seen[root] = true;
            if root != ground {
                column[root] = Some(roots.len());
                roots.push(root);
            }
            let mut cursor = order.len();
            let mut parent = root;
            let mut incoming = None;
            loop {
                for &link in adjacent[parent].iter().rev() {
                    if Some(link.branch) == incoming {
                        continue;
                    }
                    if seen[link.node] {
                        return None; // Also rejects parallel sources and self loops.
                    }
                    seen[link.node] = true;
                    column[link.node] = column.get(root).copied().flatten();
                    order.push(link);
                }
                let Some(next) = order.get(cursor) else { break };
                parent = next.node;
                incoming = Some(next.branch);
                cursor += 1;
            }
        }
        Some(Self {
            edges,
            column,
            roots,
            order,
        })
    }

    /// Particular solution of B^T d = e, with zero at each free root.
    pub fn offset(&self, e: &[f64]) -> Vec<f64> {
        let mut d = vec![0.; self.column.len()];
        for link in &self.order {
            d[link.node] = d.get(link.parent).copied().unwrap_or(0.) + link.sign * e[link.branch];
        }
        d
    }

    pub fn expand(&self, y: &[f64], d: &[f64]) -> Vec<f64> {
        self.column
            .iter()
            .zip(d)
            .map(|(col, &v)| col.map_or(v, |j| y[j] + v))
            .collect()
    }

    /// Solve A i = -balance on the tree edges. The caller must still check
    /// the root equations. Impulses and finite currents use separate buffers.
    pub fn sweep(&self, mut balance: Vec<f64>) -> Vec<f64> {
        let mut branches = vec![0.; self.column.len()];
        for link in self.order.iter().rev() {
            let total = balance[link.node];
            branches[link.branch] = -link.sign * total;
            if let Some(parent) = balance.get_mut(link.parent) {
                *parent += total;
            }
        }
        branches
    }
}
