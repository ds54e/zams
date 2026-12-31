//! Static power grids. Eliminate ideal voltage pads before either SPD solve,
//! then scatter the voltages back to the circuit rows used by WireTrace.
use super::{finite_positive, interval_verdict, Flags, Status};
use crate::{deck::LoadedDeck, Exit, Result};
use std::fmt::Write;
use zams_solve::{
    amg_pdn::{AmgHierarchy, Options},
    emir::WireTrace,
    linear::{Csc, Matrix},
    sparse_ldlt::{LdltCertOptions, SparseLdltSymbolic},
    sparse_lu::CscPattern,
    ActiveStampSummary, BranchPool, Circuit, Node, GROUND,
};

const TOL: f64 = 4. * f64::EPSILON;
const UNSUPPORTED: &str = "--pdn-solver requires a grounded linear RC grid with independent DC sources and positive resistances. Use direct for other decks";

// Report the number of solve workers. Each explicit PDN run has one RHS.
// The independent voltage certificate can still use the full thread budget.
pub(super) fn solver_workers(flags: &Flags, budget: usize) -> usize {
    if flags.contains_key("--pdn-solver") {
        1
    } else {
        budget
    }
}

pub(super) fn resolved(
    traces: &[WireTrace],
    thresholds: &[[Option<f64>; 3]],
    x: &[f64],
    pad: Node,
) -> bool {
    traces.iter().zip(thresholds).all(|(trace, &limits)| {
        let current = trace.dc(x, pad).0.abs();
        interval_verdict(
            [Some(current); 3],
            limits,
            true,
            [trace.current_roundoff(x); 3],
        ) != Status::Inconclusive
    })
}

#[derive(Clone, Copy)]
pub(super) enum Solver {
    Amg,
    Ldlt,
}

impl Solver {
    pub(super) fn select(flags: &Flags) -> Result<Option<Self>> {
        let Some(mode) = flags.get("--pdn-solver") else {
            return Ok(None);
        };
        let solver = match mode.as_str() {
            "direct" => None,
            "amg" => Some(Self::Amg),
            "ldlt" => Some(Self::Ldlt),
            _ => {
                return Err(Exit::Usage.error(format!(
                    "--pdn-solver requires direct, amg or ldlt, got {mode:?}"
                )))
            }
        };
        if flags.get("--solver").is_some_and(|s| s != "auto") {
            return Err(Exit::Usage.error("choose either --pdn-solver or --solver"));
        }
        if solver.is_some() && flags.contains_key("--thermal-audit") {
            return Err(Exit::Usage.error("--thermal-audit requires --pdn-solver direct"));
        }
        Ok(solver)
    }

    fn certified(self, g: &Matrix, b: &[f64]) -> Result<(Vec<f64>, f64, usize)> {
        match self {
            Self::Amg => {
                let hierarchy = AmgHierarchy::build(g)?;
                let result = hierarchy.solve(
                    b,
                    Options {
                        tol: TOL,
                        // High-contrast grids can need more than 100 directions
                        // at this tighter tolerance. Allow a full Krylov basis
                        // on small grids, with bounded work on large ones.
                        max_iters: g.dim().clamp(Options::default().max_iters, 1000),
                    },
                )?;
                Ok((result.x, result.backward_error, result.iterations))
            }
            Self::Ldlt => {
                let csc = Csc::from(g);
                let plan = SparseLdltSymbolic::analyze_full(&CscPattern {
                    n: g.dim(),
                    col_ptr: csc.offsets,
                    row_idx: csc.row_indices,
                })?;
                let mut factor = plan.workspace();
                factor.refactor(&csc.values)?;
                let mut x = vec![0.; g.dim()];
                let result = factor.solve_certified_into(
                    b,
                    &mut x,
                    LdltCertOptions {
                        max_backward_error: Some(TOL),
                        ..LdltCertOptions::default()
                    },
                )?;
                let error = result
                    .normwise_backward_error
                    .ok_or("missing LDLT certificate")?;
                Ok((x, error, 1 + result.refinement_steps))
            }
        }
    }

    pub(super) fn solve(
        self,
        deck: &LoadedDeck,
        c: &Circuit,
        workers: usize,
        out: &mut String,
    ) -> Result<Vec<f64>> {
        let mut grid = Grid::extract(deck, c)?;
        // F(x) includes the bound source multipliers, pad voltages and load
        // signs. Solve for rail-relative corrections to preserve small drops.
        let balance = c.dc_residual(0., &grid.x)?;
        let b: Vec<_> = grid.nodes.iter().map(|&i| -balance[i]).collect();
        let name = match self {
            Self::Amg => "amg",
            Self::Ldlt => "ldlt",
        };
        let (delta, error, iterations) = self
            .certified(&grid.g, &b)
            .map_err(|e| Exit::Exec.error(format!("--pdn-solver {name}: {e}")))?;
        if !(0. ..=TOL).contains(&error) {
            return Err(Exit::Exec.error("--pdn-solver: invalid residual certificate"));
        }
        for (&node, dv) in grid.nodes.iter().zip(delta) {
            grid.x[node] += dv;
        }
        let residual = grid.residual(workers)?;
        write!(
            out,
            r#""pdn_solver":"{name}","residual":{residual},"iterations":{iterations},"certified":true,"#
        )?;
        Ok(grid.x)
    }
}

struct Grid {
    g: Matrix,
    nodes: Vec<usize>,
    rhs: Vec<f64>,
    x: Vec<f64>,
}

impl Grid {
    // Recheck the published voltages, in the unshifted free-node equations.
    // Each row has a fixed summation order. Only maxima cross worker boundaries.
    fn residual(&self, workers: usize) -> Result<f64> {
        let parts = workers.min(self.nodes.len());
        let norms = BranchPool::map_sweep(
            parts,
            workers,
            || Ok(()),
            |_, part| {
                let mut peaks = [0_f64; 4];
                for i in (part..self.nodes.len()).step_by(parts) {
                    let mut ax = 0.;
                    let mut row = 0.;
                    for &(j, g) in self.g.row(i) {
                        row += g.abs();
                        ax += g * self.x[self.nodes[j]];
                    }
                    let values = [ax - self.rhs[i], row, self.x[self.nodes[i]], self.rhs[i]];
                    for (peak, value) in peaks.iter_mut().zip(values) {
                        if !value.is_finite() {
                            return Ok([f64::INFINITY; 4]);
                        }
                        *peak = peak.max(value.abs());
                    }
                }
                Ok(peaks)
            },
        )?;
        let [r, g, x, b] = norms
            .into_iter()
            .fold([0_f64; 4], |a, b| std::array::from_fn(|i| a[i].max(b[i])));
        let scale = g * x + b;
        if !scale.is_finite() || r > 1e-12 * scale {
            return Err(Exit::Exec.error("--pdn-solver: free-node residual failed certification"));
        }
        Ok(if scale == 0. { 0. } else { r / scale })
    }

    fn extract(deck: &LoadedDeck, c: &Circuit) -> Result<Self> {
        if !c.is_purely_linear_for_lu_reuse()
            || !deck.extra.is_empty()
            || !deck.typed.is_empty()
            || deck.options.contains_key("rshunt")
            || deck.dc.is_some()
            || deck.dc_list.is_some()
            || c.fixed_capacitors()
                .iter()
                .any(|&(_, _, v)| !finite_positive(v))
        {
            return Err(UNSUPPORTED.into());
        }
        if let Some((_, stop)) = deck.tran {
            deck.transient_config()?;
            if !finite_positive(stop)
                || deck.uic
                || !deck.ic.is_empty()
                || !c.capacitor_ics().is_empty()
            {
                return Err("--pdn-solver requires a constant trace from DC without UIC or initial conditions".into());
            }
        }
        let mut x = c.initial();
        x.fill(0.);
        let mut free = vec![false; x.len()];
        for (_, node) in c.named_nodes() {
            if node != GROUND {
                free[node.0] = true;
            }
        }
        let mut expected = ActiveStampSummary::default();
        for e in deck.elements() {
            match e.kind {
                'r' | 'c' => continue,
                'v' | 'i' => {
                    // A DC-only solve may ignore a waveform following the
                    // bias. A constant trace must still reject any waveform.
                    let mut args = e.args.as_slice();
                    if deck.tran.is_none() {
                        if let Some(i) = super::waveform_index(args) {
                            args = &args[..i];
                        }
                    }
                    crate::deck::dc_source_value(args).ok_or(UNSUPPORTED)?;
                }
                _ => return Err(format!("{UNSUPPORTED} (unsupported {})", e.name).into()),
            }
            if e.kind == 'i' {
                expected.current_sources += 1;
                continue;
            }
            expected.voltage_sources += 1;
            let p = c.node(&e.nodes[0]).ok_or(UNSUPPORTED)?;
            let n = c.node(&e.nodes[1]).ok_or(UNSUPPORTED)?;
            let (pad, sign) = match (p, n) {
                (p, GROUND) if p != GROUND => (p, 1.),
                (GROUND, n) if n != GROUND => (n, -1.),
                _ => {
                    return Err(
                        format!("--pdn-solver needs a grounded voltage pad for {}", e.name).into(),
                    )
                }
            };
            if !free[pad.0] {
                return Err(format!("--pdn-solver: duplicate voltage pad on {}", e.name).into());
            }
            free[pad.0] = false;
            x[pad.0] = sign * c.source_bias(&e.name, 0., false).ok_or(UNSUPPORTED)?;
        }
        // Only builder-owned passive stamps are admissible. A tangent at a
        // single bias cannot distinguish a resistor from an active device.
        let stamps = c.passive_linear_decomposition();
        if stamps.active != expected {
            return Err(UNSUPPORTED.into());
        }
        let nodes: Vec<_> = (0..x.len()).filter(|&i| free[i]).collect();
        // The only excluded rows may be the fixed pads and their KVL
        // currents. In particular a tiny signed resistor can introduce an
        // indefinite current row even when all entry signs look passive.
        if nodes.len() + 2 * expected.voltage_sources != x.len() {
            return Err(
                "--pdn-solver needs positive nodal resistors without auxiliary current rows".into(),
            );
        }
        if nodes.is_empty() {
            return Err("--pdn-solver: no free voltage nodes".into());
        }
        // Only the voltage pads are nonzero here. F_free = -I + G_fp V_pad.
        let balance = c.dc_residual(0., &x)?;
        let rhs = nodes.iter().map(|&i| -balance[i]).collect();
        let mut index = vec![None; x.len()];
        for (row, &i) in nodes.iter().enumerate() {
            index[i] = Some(row);
        }
        let mut g = Matrix::new(nodes.len());
        // Count uncombined stamps, not rounded row sums. Each free-to-free
        // edge contributes one diagonal and one off-diagonal per endpoint.
        // Only a resistor to ground or a fixed pad leaves a surplus.
        let mut anchors = vec![0isize; nodes.len()];
        for (i, j, value) in stamps.g_lin {
            if !finite_positive(if i == j { value } else { -value }) {
                return Err("--pdn-solver requires finite positive conductances".into());
            }
            if let Some(row) = index[i] {
                if let Some(col) = index[j] {
                    g.add(row, col, value);
                    anchors[row] += if row == col { 1 } else { -1 };
                } else {
                    x[i] = x[j];
                }
            }
        }
        // A path to a physical reference in each component makes the
        // resistor energy positive even for a completely unloaded island.
        let mut queue = Vec::new();
        for (i, &count) in anchors.iter().enumerate() {
            if count > 0 {
                let off: f64 = g.row(i).iter().filter(|e| e.0 != i).map(|e| -e.1).sum();
                if g.get(i, i) <= (1. + 32. * f64::EPSILON) * off {
                    return Err(
                        "--pdn-solver: unresolved connection to ground or voltage pad".into(),
                    );
                }
                queue.push(i);
            }
        }
        let mut next = 0;
        while next < queue.len() {
            let i = queue[next];
            next += 1;
            for &(j, _) in g.row(i) {
                if anchors[j] == 0 {
                    anchors[j] = 1;
                    x[nodes[j]] = x[nodes[i]];
                    queue.push(j);
                }
            }
        }
        if queue.len() != nodes.len() {
            return Err("--pdn-solver: floating or unsupported component, grid is not SPD".into());
        }
        Ok(Self { g, nodes, rhs, x })
    }
}
