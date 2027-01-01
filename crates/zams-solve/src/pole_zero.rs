//! Finite roots of the frozen small-signal descriptor pencil.
use super::{Backend, Circuit, FrozenMatrix, Node, XfDrive, XfSource, ONE, SWEEP_CHUNKS, Z};
use crate::{
    adjoint::{AdjointLu, AdjointPool},
    api::AmsError,
    circuit::{circuit_components::Components, DiodeInstance, PreparedDevice},
    error,
    linear::{parallel_jobs, rank_threshold, Matrix},
    passive::eigen,
    Result,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::TAU,
};

type Pair = (Node, Node);
const XF_RELATIVE_TOLERANCE: f64 = 1e-6;

#[derive(Clone, Copy)]
enum Pencil {
    System,
    Bordered,
}

impl Pencil {
    fn singular(self) -> AmsError {
        error(match self {
            Self::System => "singular pole-zero pencil (dependent or missing circuit equations)",
            Self::Bordered => {
                "singular pole-zero pencil (zero transfer from the selected input to the output)"
            }
        })
    }
}

/// Finite roots in the complex s plane (rad/s), including multiplicities.
/// Common factors are retained, including unobservable circuit modes.
#[derive(Clone, Debug)]
pub struct PoleZero {
    pub poles: Vec<Z>,
    /// Empty for poles-only analysis.
    pub zeros: Vec<Z>,
    /// K in H(s) = K ∏(s-z) / ∏(s-p). Absent for poles-only analysis or
    /// when K is outside binary64 range. The check uses log magnitudes.
    pub gain: Option<f64>,
    /// Largest relative complex error against three independent XF samples.
    pub max_relative_error: Option<f64>,
}

// Each original KCL row contributes to its own equation and to the
// selected cuts above it, in root-to-leaf order.
type SummedRows = BTreeMap<Node, Vec<Node>>;

struct Transfer {
    drives: Vec<XfDrive>,
    index: usize,
    output: Pair,
    selector: Vec<Z>,
    summed_rows: SummedRows,
    border: Option<Cuts>,
}

impl Transfer {
    // Cancel common ancestors before projection. A differential current
    // within a cut contributes exactly zero to that KCL equation.
    fn terms<'a>(sums: &'a SummedRows, drive: &'a XfDrive) -> impl Iterator<Item = XfDrive> + 'a {
        let path = |node: &'a Node| {
            sums.get(node)
                .map_or(std::slice::from_ref(node), Vec::as_slice)
        };
        let p = path(&drive.rows.0);
        let m = path(&drive.rows.1);
        let common = p.iter().zip(m).take_while(|(a, b)| a == b).count();
        (common..p.len().max(m.len())).map(move |i| {
            let at = |path: &[Node]| path.get(i).copied().unwrap_or(crate::GROUND);
            XfDrive {
                rows: (at(p), at(m)),
                scale: drive.scale,
            }
        })
    }
}

impl Circuit {
    /// Linearize at the DC operating point. With a unit XF source, also
    /// extract the zeros of V(output.0) - V(output.1) and verify the transfer.
    /// A constant nonzero transfer has empty pole and zero sets in a circuit
    /// without storage. A singular DC operating point or an identically zero
    /// transfer returns an error. Poles alone do not require a driven output.
    /// At zero BJT bias a driven XF check can restore a tiny reverse charge
    /// and its fast pole. Poles-only analysis keeps the deflated spectrum.
    /// A fast BJT zero can exceed binary64 range even in a single stage.
    /// In cascaded bypassed-emitter stages the determinant product alone
    /// cannot separate two fast zeros. A driven solve can omit unresolved
    /// zeros only if the reduced transfer agrees with the original XF at
    /// all three samples within 1e-6 relative error.
    /// For passive RLC networks a right-half-plane pole beyond roundoff
    /// is a numerical error. Transmission zeros have no such restriction.
    /// Requires lumped G+sC stamps and at most 2048 finite modes per pencil.
    pub fn pole_zero(&self, input: Option<XfSource>, output: Pair) -> Result<PoleZero> {
        self.pole_zero_with_workers(input, output, SWEEP_CHUNKS)
    }

    /// As [Self::pole_zero], using 1 to 20 workers for independent solves.
    pub fn pole_zero_with_workers(
        &self,
        input: Option<XfSource>,
        output: Pair,
        workers: usize,
    ) -> Result<PoleZero> {
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("pole-zero analysis requires 1..=20 workers"));
        }
        self.check_channels("pz")?;
        let selector = self.output_selector(output)?;
        let mut excitation = if let Some(source) = input {
            let (sources, drives) = self.xf_drives();
            let index = source.index(&sources)?;
            if !drives[index].scale.is_finite() {
                return Err(error("non-finite XF excitation"));
            }
            Some(Transfer {
                drives,
                index,
                output,
                selector,
                summed_rows: BTreeMap::new(),
                border: None,
            })
        } else {
            None
        };
        if excitation.is_some() && output.0 == output.1 {
            return Err(error(
                "singular pole-zero pencil (zero transfer across identical output terminals)",
            ));
        }
        self.reject_osdi_delay()?;
        let (matrix, rows) = self
            .with_sweep_state(|circuit| {
                let bias = circuit.operating_point(None, None, &Backend::Auto)?;
                let mut summed_rows = BTreeMap::new();
                let matrix = FrozenMatrix::at_with(circuit, 0., &bias, |g, c, devices| {
                    summed_rows = charge_cuts(circuit, g, c, devices, excitation.as_mut());
                })?;
                // Keep pencil errors separate from DC linearization failures.
                let rows = pencil(&matrix).map(|rows| {
                    let charges = reverse_charges(circuit, &bias, &rows, &summed_rows);
                    if let Some(t) = &mut excitation {
                        t.summed_rows = summed_rows;
                    }
                    (rows, charges)
                });
                Ok((matrix, rows))
            })
            .map_err(|mut cause| {
                // Retain the DC solver's node and branch details and any error prefix.
                if let AmsError::ProtocolViolation(detail) = &mut cause {
                    detail.push_str(" (during pole-zero DC linearization)");
                }
                cause
            })?;
        let (mut rows, charges) = rows?;
        let mut deflated = false;
        for charge in charges.iter().filter(|q| q.floating) {
            charge.remove(&mut rows);
            deflated = true;
        }
        let solve = |rows, system_only: &[ReverseCharge]| {
            self.solve_pencils(rows, &matrix, excitation.as_ref(), workers, system_only)
        };
        // Even tiny Cbc can set an in-band zero at low bias. Conversely,
        // constraints can expose a cancellation missed by the storage test.
        // Either pencil can fail before XF. Retry both together on any
        // error, verifying each candidate against the original stamps.
        let mut result = solve(rows, &charges);
        if result.is_ok() || excitation.is_none() {
            return result;
        }
        if deflated || charges.iter().any(|q| q.lost_diagonals) {
            result = solve(pencil(&matrix)?, &[]);
        }
        if result.is_err() && charges.iter().any(|q| !q.floating) {
            let mut rows = pencil(&matrix)?;
            for charge in charges {
                charge.remove(&mut rows);
            }
            // Keep the full pencil's diagnostic if deflation also fails.
            return solve(rows, &[]).or(result);
        }
        result
    }

    fn solve_pencils(
        &self,
        mut rows: Vec<Row>,
        matrix: &FrozenMatrix,
        excitation: Option<&Transfer>,
        workers: usize,
        charges: &[ReverseCharge],
    ) -> Result<PoleZero> {
        let bordered = excitation.map(|transfer| {
            // det [G+sC -b; y^T 0] = det(G+sC) y^T (G+sC)^-1 b.
            let n = rows.len();
            let mut bordered = Vec::with_capacity(n + 1);
            bordered.extend_from_slice(&rows);
            let mut last = Row::default();
            let paths = if let Some(cuts) = &transfer.border {
                let entries = |values: &[(usize, f64)]| {
                    values
                        .iter()
                        .filter(|&&(_, v)| v != 0.)
                        .map(|&(j, v)| (j, Entry::new(v)))
                        .collect()
                };
                for (&i, [g, c]) in &cuts.rows {
                    bordered[i] = Row {
                        g: entries(g),
                        c: entries(c),
                    };
                }
                &cuts.paths
            } else {
                &transfer.summed_rows
            };
            for drive in Transfer::terms(paths, &transfer.drives[transfer.index]) {
                let (p, m) = drive.rows;
                if p != m && drive.scale != 0. {
                    for (row, value) in [(p, -drive.scale), (m, drive.scale)] {
                        if row != crate::GROUND {
                            bordered[row.0].g.insert(n, Entry::new(value));
                        }
                    }
                }
            }
            for (node, sign) in [(transfer.output.0, 1.), (transfer.output.1, -1.)] {
                if node != crate::GROUND {
                    last.g.insert(node.0, Entry::new(sign));
                }
            }
            bordered.push(last);
            (bordered, transfer)
        });
        // If neither diagonal retained Cbc, the two surviving off-diagonals
        // can manufacture a pivot proportional to Cbc² after a constraint
        // cancels the emitter bypass. They can still set a real feedforward
        // zero, so keep them in the bordered pencil and verify against XF.
        for charge in charges.iter().filter(|q| !q.floating && q.lost_diagonals) {
            charge.remove(&mut rows);
        }
        let (mut poles, denominator) = spectrum(rows, workers, Pencil::System)?;
        if self.core.passive_rlc {
            check_passive_poles(&mut poles)?;
        }
        sort_roots(&mut poles);
        let mut result = PoleZero {
            poles,
            zeros: Vec::new(),
            gain: None,
            max_relative_error: None,
        };
        if let Some((bordered, transfer)) = bordered {
            let (zeros, numerator) = spectrum(bordered, workers, Pencil::Bordered)?;
            result.zeros = zeros;
            sort_roots(&mut result.zeros);
            let log_gain = numerator.log_abs - denominator.log_abs;
            let sign = numerator.sign * denominator.sign;
            // For a constant transfer the determinant ratio is the result.
            // Avoid a lossy log/exp round trip when both products fit.
            let constant = result.poles.is_empty() && result.zeros.is_empty();
            let gain = match (numerator.product, denominator.product) {
                (Some(n), Some(d)) if constant => sign * (n / d),
                _ => sign * log_gain.exp(),
            };
            result.gain = (gain.is_finite() && gain != 0.).then_some(gain);

            let samples = result.check_grid(|s| {
                if constant {
                    Z::new(gain, 0.)
                } else {
                    result.evaluate(s, sign, log_gain)
                }
            });
            let grid = samples.map(|(hz, _)| hz);
            // Independent XF solves on the undeflated stamps. At a cut
            // the transfer can depend on the residual of nearly equal
            // terminal currents. Refine against the full frequency stamp.
            let xf = matrix.parallel_sweep(&grid, workers, |hz, lu, work| {
                let mut h = Vec::new();
                let mut scratch;
                // Above both phase poles the remaining forward response
                // can be as small as the junction leakage conductance.
                let refined = if transfer.summed_rows.is_empty() && self.core.bjt_phase.is_empty() {
                    h.clone_from(&transfer.selector);
                    lu.solve_transpose(&mut h, work);
                    None
                } else {
                    scratch = super::NoiseAdjointScratch::new(transfer.selector.len());
                    Some(scratch.solve_with_refinement(
                        lu,
                        matrix.noise_tails(hz),
                        &transfer.selector,
                        work,
                        true,
                    )?)
                };
                let mut reference = Z::default();
                for (i, drive) in transfer.drives.iter().enumerate() {
                    let gain = if let Some(adjoint) = refined {
                        let mut sum = crate::complex::ComplexSum::default();
                        for term in Transfer::terms(&transfer.summed_rows, drive) {
                            sum.add(term.project_noise(adjoint));
                        }
                        sum.value()
                    } else {
                        drive.project(&h)
                    };
                    if !gain.is_finite() {
                        return Err(error(format!("non-finite XF gain at {hz} Hz")));
                    }
                    if i == transfer.index {
                        reference = gain;
                    }
                }
                Ok(reference)
            })?;
            let mut worst = 0_f64;
            for ((hz, actual), reference) in samples.into_iter().zip(xf) {
                if reference == Z::default() {
                    return Err(error(format!(
                        "pole-zero XF check found zero transfer at {hz} Hz"
                    )));
                }
                let relative = (actual - reference).abs() / reference.abs();
                if !relative.is_finite() || relative > XF_RELATIVE_TOLERANCE {
                    return Err(error(format!(
                        "pole-zero XF check failed at {hz} Hz (relative error {relative:e})"
                    )));
                }
                worst = worst.max(relative);
            }
            result.max_relative_error = Some(worst);
        }
        Ok(result)
    }
}

fn sort_roots(roots: &mut [Z]) {
    roots.sort_unstable_by(|a, b| a.re.total_cmp(&b.re).then(a.im.total_cmp(&b.im)));
}

fn check_passive_poles(poles: &mut [Z]) -> Result<()> {
    // A lossless mode can round just across the imaginary axis. Scale the
    // allowance by its own frequency so a fast mode cannot mask a slow one.
    let tolerance = rank_threshold(poles.len());
    for pole in poles.iter_mut() {
        if !pole.is_finite() {
            return Err(error("non-finite pole-zero root"));
        }
        if pole.re > tolerance * pole.im.abs() {
            return Err(error(format!(
                "pole-zero analysis found a right-half-plane (RHP) pole in a passive RLC network ({:e}{:+e}j rad/s)",
                pole.re, pole.im
            )));
        }
        if pole.re > 0. {
            pole.re = 0.;
        }
    }
    Ok(())
}

impl PoleZero {
    fn check_grid(&self, transfer: impl Fn(Z) -> Z) -> [(f64, Z); 3] {
        let mut scales: Vec<_> = self
            .poles
            .iter()
            .chain(&self.zeros)
            .map(|r| r.abs())
            .filter(|&w| w > 0.)
            .collect();
        scales.sort_unstable_by(f64::total_cmp);
        let mid = scales.get(scales.len() / 2).copied().unwrap_or(1.);
        // A low-frequency zero pair can have the wrong product yet agree
        // with XF to roundoff around a much faster median pole.
        // Keep the original samples when they already span the slowest root.
        let low = scales
            .first()
            .copied()
            .filter(|&w| w < mid * 0.13)
            .unwrap_or(mid);
        // Leave room for the upper check frequency and its conversion back
        // to radians per second even for modes near the binary64 limit.
        let mid = mid.min(f64::MAX / 4.);
        let sample = |mut w: f64| {
            // Avoid sampling on imaginary-axis poles and transmission nulls.
            for &scale in &scales {
                if (w - scale).abs() < 1e-4 * scale {
                    w = 1.001 * scale;
                }
            }
            let hz = w / TAU;
            (hz, transfer(Z::new(0., TAU * hz)))
        };
        [low.min(mid) * 0.13, mid * 0.83, mid * 3.7].map(|w| {
            let initial = sample(w);
            // A long cascade can attenuate an XF sample below binary64
            // precision. Choose a nearby octave from the root product alone,
            // before any independent solve. Keep all three error checks.
            if !initial.1.abs().is_normal() {
                for octave in 1..=16 {
                    let factor = 2_f64.powi(octave);
                    for candidate in [w / factor, w * factor] {
                        if candidate > 0. && candidate <= f64::MAX / 2. {
                            let point = sample(candidate);
                            if point.1.abs().is_normal() {
                                return point;
                            }
                        }
                    }
                }
            }
            initial
        })
    }

    fn evaluate(&self, s: Z, sign: f64, mut log_abs: f64) -> Z {
        let mut phase = Z::new(sign, 0.);
        for (roots, power) in [(&self.zeros, 1.), (&self.poles, -1.)] {
            for &r in roots {
                let mut z = s - r;
                let mut norm = z.abs();
                if norm.is_infinite() {
                    // Even a finite transfer can have an individual distance
                    // outside binary64. Leave headroom for both components.
                    z = s * 0.25 - r * 0.25;
                    norm = z.abs();
                    log_abs += power * 4_f64.ln();
                }
                log_abs += power * norm.ln();
                phase = phase * Z::new(z.re / norm, power * z.im / norm);
            }
        }
        phase * log_abs.exp()
    }
}

// Keep the scale of the largest contribution, in the units of this entry.
// A small Schur complement can carry roundoff from a much larger stamp
// through several pivots. A matrix-wide threshold would lose independent
// small storage elements, while testing just the final subtraction misses it.
#[derive(Clone, Copy, Default)]
struct Entry {
    value: f64,
    scale: f64,
}

impl Entry {
    fn new(value: f64) -> Self {
        Self {
            value,
            scale: value.abs(),
        }
    }

    fn ratio(self, pivot: Self) -> Self {
        let value = self.value / pivot.value;
        // Propagate the larger of the numerator and denominator scales.
        let scale =
            (self.scale / pivot.value.abs()).max(value.abs() * (pivot.scale / pivot.value.abs()));
        Self { value, scale }
    }

    fn cancelled(self) -> bool {
        self.value.abs() <= 16. * f64::EPSILON * self.scale
    }
}

type Entries = BTreeMap<usize, Entry>;

#[derive(Clone, Default)]
struct Row {
    g: Entries,
    c: Entries,
}

fn pencil(matrix: &FrozenMatrix) -> Result<Vec<Row>> {
    if !matrix.channels.is_empty() || !matrix.line_delays.is_empty() {
        return Err(error(
            "pole-zero analysis requires a lumped G+sC model without delays or scattering channels",
        ));
    }
    let mut rows = vec![Row::default(); matrix.pattern.n];
    for (j, col) in matrix.pattern.col_ptr.windows(2).enumerate() {
        for k in col[0]..col[1] {
            let row = &mut rows[matrix.pattern.row_idx[k]];
            let g = matrix.conductance[k];
            let c = matrix.capacitance[k];
            if !g.is_finite() || !c.is_finite() {
                return Err(error("non-finite pole-zero stamp"));
            }
            if g != 0. {
                row.g.insert(j, Entry::new(g));
            }
            if c != 0. {
                row.c.insert(j, Entry::new(c));
            }
        }
    }
    Ok(rows)
}

// Roundoff on the scale of a larger term can exceed the XF error budget.
fn below_xf_precision(value: f64, scale: f64) -> bool {
    value.abs() * XF_RELATIVE_TOLERANCE < f64::EPSILON * scale.abs()
}

// Each edge carries the derivatives of the charge entering its first
// terminal and leaving its second. The voltage columns need not be the
// endpoints (e.g. Vbc controls Qbe with TF and VAF).
struct ChargeEdge {
    rows: [usize; 2],
    terms: Vec<(usize, f64)>,
    weight: f64,
    coupling: bool,
}

impl ChargeEdge {
    fn across(&self, (p, n): Pair) -> bool {
        match self.terms[..] {
            [(j, _)] => (p.0 == j && n == crate::GROUND) || (n.0 == j && p == crate::GROUND),
            [(i, a), (j, b)] => a == -b && ((p.0, n.0) == (i, j) || (n.0, p.0) == (i, j)),
            _ => false,
        }
    }

    fn other(&self, i: usize) -> usize {
        if i == self.rows[0] {
            self.rows[1]
        } else {
            self.rows[0]
        }
    }

    fn stamp(&self, i: usize, sum: &mut RowSum) {
        for &(j, v) in &self.terms {
            sum.add(j, if i == self.rows[0] { v } else { -v });
        }
    }
}

// BJTs are registered in device order and share their node slices with
// the device list. Match by identity even when several devices share pins.
fn bjt_matcher(circuit: &Circuit) -> impl FnMut(&[Node]) -> bool + '_ {
    let mut bjts = (0..circuit.core.bjts.len())
        .map(|i| circuit.bjt_nodes(i))
        .peekable();
    move |nodes| bjts.next_if(|&pins| std::ptr::eq(pins, nodes)).is_some()
}

fn charge_edges(circuit: &Circuit, devices: &[PreparedDevice], ground: usize) -> Vec<ChargeEdge> {
    let core = &circuit.core;
    let mut edges = Vec::new();
    let mut add = |rows: [Node; 2], nodes: &[Node], values: &[f64], plate| {
        let rows = rows.map(|n| n.0.min(ground));
        if rows[0] == rows[1] {
            return;
        }
        let terms: Vec<_> = nodes
            .iter()
            .zip(values)
            .filter(|&(&j, &v)| j != crate::GROUND && v != 0.)
            .map(|(j, &v)| (j.0, v))
            .collect();
        let weight = terms.iter().map(|(_, v)| v.abs()).fold(0., f64::max);
        if weight > 0. {
            edges.push(ChargeEdge {
                rows,
                terms,
                weight,
                coupling: plate && !rows.contains(&ground),
            });
        }
    };
    for &(p, n, cap) in circuit.fixed_capacitors() {
        add(
            [p, n].map(|i| circuit.residual_row(i)),
            &[p, n],
            &[cap, -cap],
            true,
        );
    }
    // TT also stores the linear GMIN current, outside the device Jacobian.
    let mut shunts = vec![0.; devices.len()];
    for diode in &core.diode_instances {
        match diode {
            DiodeInstance::Standard(i) => {
                let d = &core.diodes[*i];
                if let Some(j) = d.charge_device {
                    shunts[j] = d.gmin_cap;
                }
            }
            DiodeInstance::Foundry {
                junctions,
                gmin_caps,
                ..
            } => {
                for (j, &cap) in junctions.clone().zip(gmin_caps) {
                    shunts[j] = cap;
                }
            }
        }
    }

    let mut is_bjt = bjt_matcher(circuit);
    for ((dev, data), shunt) in core.devices.iter().zip(devices).zip(shunts) {
        let nodes = dev.0.nodes();
        let bjt = is_bjt(nodes);
        if !dev.0.has_nonlinear_charge() {
            continue;
        }
        let rows = &data.rows;
        let jq = &data.out.jq;
        if let &[p, n] = rows.as_slice() {
            let v = jq[0];
            if *jq == [v, -v, -v, v] {
                let cap = v + shunt;
                add([p, n], nodes, &[cap, -cap], true);
                continue;
            }
        }
        let terminals = || jq.chunks_exact(nodes.len()).enumerate();
        if bjt {
            // Both diagonals can lose Cbc, to Cbe at B' or Cjs at C'.
            // Only the intrinsic B'-C' junction contributes to dQc/dVb.
            let cbc = -jq[1];
            add([rows[0], rows[1]], &nodes[..2], &[cbc, -cbc], false);
            for (k, row) in terminals().skip(2) {
                // Qbe returns to B' even when Vbc controls it. Substrate
                // and external base charges each have one opposite pin.
                let other = if k == 2 || row[1] != 0. { 1 } else { 0 };
                add([rows[k], rows[other]], nodes, row, false);
            }
            continue;
        }
        // For a conserving law omit one row by conservation. Auxiliary
        // rate rows stand alone.
        let anchor = if dev.0.charge_conserving_terminals() {
            let norm = |r: &[f64]| r.iter().map(|v| v.abs()).fold(0., f64::max);
            terminals()
                .max_by(|a, b| norm(a.1).total_cmp(&norm(b.1)))
                .map(|(k, _)| k)
        } else {
            None
        };
        let other = anchor.map_or(crate::GROUND, |k| rows[k]);
        for (k, row) in terminals() {
            if Some(k) != anchor {
                add([rows[k], other], nodes, row, false);
            }
        }
    }
    edges
}

#[derive(Default)]
struct RowSum(BTreeMap<usize, (f64, f64)>);

impl RowSum {
    fn add(&mut self, j: usize, value: f64) {
        let (s, tail) = self.0.entry(j).or_default();
        let (next, low) = crate::linear::two_sum(*s, value);
        *s = next;
        *tail += low;
    }

    fn finish(self) -> SparseRow {
        self.0
            .into_iter()
            .map(|(j, (s, tail))| (j, s + tail))
            .collect()
    }

    // Check both supports. Missing or extra storage in one column must
    // never be hidden by a much larger diagonal in another column.
    fn matches(mut self, row: &[(usize, f64)]) -> bool {
        for &(j, value) in row {
            let (s, tail) = self.0.remove(&j).unwrap_or_default();
            let rebuilt = s + tail;
            if !rebuilt.is_finite()
                || !value.is_finite()
                || (value - rebuilt).abs() > 16. * f64::EPSILON * value.abs().max(rebuilt.abs())
            {
                return false;
            }
        }
        self.0.values().all(|(s, tail)| s + tail == 0.)
    }
}

// Kruskal in descending order. Stable ties use the unordered endpoint
// indices, then the original device and terminal order. No edge crossing
// a tree edge's fundamental cut can be heavier than that tree edge.
fn maximum_spanning_forest(mut order: Vec<&ChargeEdge>, ground: usize) -> Vec<Vec<(usize, f64)>> {
    order.sort_by(|a, b| {
        let endpoints = |[i, j]: [usize; 2]| (i.min(j), i.max(j));
        b.weight
            .total_cmp(&a.weight)
            .then_with(|| endpoints(a.rows).cmp(&endpoints(b.rows)))
    });
    let mut sets = Components::new(ground + 1);
    let mut tree = vec![Vec::new(); ground + 1];
    for edge in order {
        let [i, j] = edge.rows;
        if sets.root(i) != sets.root(j) {
            sets.join(i, j);
            tree[i].push((j, edge.weight));
            tree[j].push((i, edge.weight));
        }
    }
    tree
}

type SparseRow = Vec<(usize, f64)>;

#[derive(Default)]
struct Cuts {
    paths: SummedRows,
    rows: BTreeMap<usize, [SparseRow; 2]>,
}

fn charge_cuts(
    circuit: &Circuit,
    g: &mut Matrix,
    c: &mut Matrix,
    devices: &[PreparedDevice],
    transfer: Option<&mut Transfer>,
) -> SummedRows {
    // A large linear coupling capacitor can hide a small linear shunt
    // just as easily as it can hide a nonlinear junction derivative.
    if !circuit.core.traits.nl_charge {
        let caps = circuit.fixed_capacitors();
        let scale = caps.iter().map(|(_, _, c)| c.abs()).fold(0., f64::max);
        if !caps
            .iter()
            .any(|&(_, _, c)| c != 0. && below_xf_precision(c, scale))
        {
            return SummedRows::new();
        }
    }
    let edges = charge_edges(circuit, devices, c.dim());
    if !edges.iter().any(|e| e.coupling) {
        return SummedRows::new();
    }
    let system = forest_cuts(circuit, g, c, &edges, None);
    if system.rows.is_empty() {
        return system.paths;
    }

    // At a transmission zero the output differential is exactly zero.
    // Charge proportional to it cannot anchor a cut in the bordered
    // pencil. For example, an output shunt cannot change any zero.
    // Both sets of row sums are unit triangular in their own tree order.
    if let Some(t) = transfer {
        if edges.iter().any(|e| e.across(t.output)) {
            let mut border = forest_cuts(circuit, g, c, &edges, Some(t.output));
            for &i in system.rows.keys() {
                border
                    .rows
                    .entry(i)
                    .or_insert_with(|| [g.row(i).to_vec(), c.row(i).to_vec()]);
            }
            t.border = Some(border);
        }
    }
    for (i, [conductance, charge]) in system.rows {
        g.replace_row(i, conductance);
        c.replace_row(i, charge);
    }
    system.paths
}

fn forest_cuts(
    circuit: &Circuit,
    g: &Matrix,
    c: &Matrix,
    edges: &[ChargeEdge],
    output: Option<Pair>,
) -> Cuts {
    let mut cuts = Cuts::default();
    let ground = c.dim();
    let active = |e: &ChargeEdge| !output.is_some_and(|pair| e.across(pair));
    let tree = maximum_spanning_forest(edges.iter().filter(|e| active(e)).collect(), ground);
    let mut incident = vec![Vec::new(); ground];
    for edge in edges {
        for &i in &edge.rows {
            if i != ground {
                incident[i].push(edge);
            }
        }
    }

    // Visit ground first. Each branch off ground is independent. A tree
    // without ground starts at its lowest numbered node and also needs
    // a total KCL equation (the cut of a zero-weight edge to ground).
    let roots = tree[ground]
        .iter()
        .copied()
        .chain((0..ground).map(|i| (i, 0.)));
    let mut start = vec![usize::MAX; ground + 1];
    let mut size = vec![1; ground + 1];
    let mut order = Vec::new();
    for (root, first_weight) in roots {
        if start[root] != usize::MAX || tree[root].is_empty() {
            continue;
        }
        let begin = order.len();
        let mut stack = vec![(root, ground, first_weight)];
        while let Some((i, parent, weight)) = stack.pop() {
            start[i] = order.len();
            order.push((i, parent, weight));
            for &(j, w) in &tree[i] {
                if j != parent {
                    stack.push((j, i, w));
                }
            }
        }
        let branch = &order[begin..];
        // Keep the existing intrinsic reverse-charge deflation in
        // branches without a coupling capacitor. In a coupled branch
        // every tree edge uses the same scale, including ground shunts.
        let scale = branch.iter().map(|&(_, _, w)| w).fold(0., f64::max);
        if !branch
            .iter()
            .any(|&(_, _, w)| w > 0. && below_xf_precision(w, scale))
            || !branch
                .iter()
                .any(|&(i, _, _)| incident[i].iter().any(|e| e.coupling))
        {
            continue;
        }

        // Verify the decomposition before changing either matrix. If
        // linear, native or device-specific storage is missing, keep the
        // assembled equations for this entire branch.
        if !branch.iter().all(|&(i, _, _)| {
            let mut rebuilt = RowSum::default();
            for edge in &incident[i] {
                edge.stamp(i, &mut rebuilt);
            }
            !circuit.core.native_storage[i] && rebuilt.matches(c.row(i))
        }) {
            continue;
        }
        // A grounded linear component whose assembled rows sum to zero
        // has lost its entire common-mode stamp. Rebuilding that cut from
        // the cards would increase the rank of the frozen pencil.
        if !circuit.core.traits.nl_charge && first_weight > 0. {
            let mut common = RowSum::default();
            for &(i, _, _) in branch {
                for &(j, value) in c.row(i) {
                    common.add(j, value);
                }
            }
            if common.matches(&[]) {
                continue;
            }
        }
        for &(i, parent, _) in branch.iter().rev() {
            size[parent] += size[i];
        }
        // DFS makes the side away from ground a contiguous interval.
        // Only crossing charges enter a small edge's new C row.
        // Leave the large storage rows sparse.
        for &(dst, _, weight) in branch {
            if !below_xf_precision(weight, scale) {
                if let Some(path) = cuts.paths.get_mut(&Node(dst)) {
                    path.push(Node(dst));
                }
                continue;
            }
            let cut = start[dst]..start[dst] + size[dst];
            let mut conductance = RowSum::default();
            let mut charge = RowSum::default();
            for &(i, _, _) in &order[cut.clone()] {
                cuts.paths.entry(Node(i)).or_default().push(Node(dst));
                for &(j, v) in g.row(i) {
                    conductance.add(j, v);
                }
                for edge in &incident[i] {
                    if !cut.contains(&start[edge.other(i)]) && active(edge) {
                        edge.stamp(i, &mut charge);
                    }
                }
            }
            cuts.rows
                .insert(dst, [conductance.finish(), charge.finish()]);
        }
    }
    cuts
}

// In the homogeneous pencil an independent voltage source imposes Vp = Vn
// even when an F or H source senses its branch current.
fn storage_links(circuit: &Circuit) -> BTreeMap<Node, Vec<Node>> {
    let mut links = BTreeMap::<Node, Vec<Node>>::new();
    for (law, _) in circuit.startup_voltage_sources() {
        let (_, _, p, n, _) = circuit.core.linear_branches[law.voltage_term];
        let [p, n] = [p, n].map(|node| circuit.residual_row(node));
        links.entry(p).or_default().push(n);
        links.entry(n).or_default().push(p);
    }
    links
}

// Only reciprocal storage entries join the island. With TF and VAF, Vbc
// controls Qbe without storing charge at the collector, which may itself
// be the next stage's base. Sum the island's charge in every voltage
// column, including controls outside the island.
fn floating_base(
    circuit: &Circuit,
    rows: &[Row],
    links: &BTreeMap<Node, Vec<Node>>,
    base: Node,
    b: Node,
) -> bool {
    if base == crate::GROUND {
        return false;
    }
    let Some(bb) = rows[base.0].c.get(&b.0) else {
        return false;
    };
    let significant = |entry: &Entry| !below_xf_precision(entry.value, bb.value);
    let mut pending = vec![base];
    let mut seen = BTreeSet::new();
    let mut sums = BTreeMap::<usize, (f64, f64)>::new();
    while let Some(node) = pending.pop() {
        if node == crate::GROUND {
            return false;
        }
        if !seen.insert(node) {
            continue;
        }
        if let Some(peers) = links.get(&node) {
            pending.extend_from_slice(peers);
        }
        for (&j, entry) in &rows[node.0].c {
            let (sum, abs_sum) = sums.entry(j).or_default();
            *sum += entry.value;
            *abs_sum += entry.value.abs();
            let other = circuit.residual_row(Node(j));
            if other == crate::GROUND || seen.contains(&other) || !significant(entry) {
                continue;
            }
            // Merged KCL rows can still have distinct voltage columns.
            let reverse = &rows[other.0].c;
            let reciprocal = if circuit.core.shorts.is_empty() {
                reverse.get(&node.0).is_some_and(significant)
            } else {
                reverse
                    .iter()
                    .any(|(&k, v)| significant(v) && circuit.residual_row(Node(k)) == node)
            };
            if reciprocal {
                pending.push(other);
            }
        }
    }
    // A large capacitor elsewhere in the island can leave roundoff above
    // the base's XF threshold. Allow only a few ulps of that column's scale.
    sums.values().all(|&(sum, abs_sum)| {
        below_xf_precision(sum, bb.value)
            || (abs_sum.is_finite() && sum.abs() <= 4. * f64::EPSILON * abs_sum)
    })
}

struct ReverseCharge {
    floating: bool,
    lost_diagonals: bool,
    changes: [(Node, Node, f64); 4],
}

// Recovering Cbc from (Cbe + Cbc) - Cbe can give the two pencils
// inconsistent ranks. Use device-local scales so independent caps survive.
fn reverse_charges(
    circuit: &Circuit,
    bias: &[f64],
    rows: &[Row],
    summed_rows: &SummedRows,
) -> Vec<ReverseCharge> {
    let mut charges = Vec::new();
    let mut links = None;
    for bjt in &circuit.core.bjts {
        let [(b, e), (_, c), _] = bjt.junction_pairs();
        if !bjt.diffusion_junctions().any(|(p, n)| p == c || n == c) {
            continue;
        }
        let [base, emitter, collector] = [b, e, c].map(|n| circuit.residual_row(n));
        // The summed equation already isolates the crossing junction.
        // The four original terminal entries no longer describe its stamp.
        if summed_rows.contains_key(&base) || summed_rows.contains_key(&collector) {
            continue;
        }
        if [base, emitter, collector].contains(&crate::GROUND)
            || base == emitter
            || base == collector
            || emitter == collector
        {
            continue;
        }
        // Intrinsic terminal order is C', B', E' even with series resistors.
        let stamp = crate::circuit::terminal::stamp(bjt.as_ref(), bias);
        let cbc = -stamp.jq[1];
        let cbe = -stamp.jq[stamp.q.len() + 2];
        if cbc <= 0. || !below_xf_precision(cbc, cbe) {
            continue;
        }
        // Remove the same branch before bordering. At B',B' only undo
        // what survived rounding. XF still uses the original frozen matrix.
        let stored = (cbe + cbc) - cbe;
        let links = links.get_or_insert_with(|| storage_links(circuit));
        charges.push(ReverseCharge {
            floating: floating_base(circuit, rows, links, base, b),
            lost_diagonals: stored == 0.
                && rows[collector.0]
                    .c
                    .get(&c.0)
                    .is_some_and(|v| v.value - cbc == v.value),
            changes: [
                (collector, c, -cbc),
                (collector, b, cbc),
                (base, c, cbc),
                (base, b, -stored),
            ],
        });
    }
    charges
}

impl ReverseCharge {
    fn remove(&self, rows: &mut [Row]) {
        for (i, j, delta) in self.changes {
            let storage = &mut rows[i.0].c;
            if let Some(entry) = storage.get_mut(&j.0) {
                entry.value += delta;
                entry.scale = entry.scale.max(delta.abs()).max(entry.value.abs());
                if entry.cancelled() {
                    storage.remove(&j.0);
                }
            }
        }
    }
}

// Leading coefficient of det(G+sC), including row and column permutations.
// Tracking it through deflation leaves all three XF points independent.
#[derive(Clone, Copy)]
struct Leading {
    sign: f64,
    log_abs: f64,
    product: Option<f64>,
}

impl Leading {
    fn one() -> Self {
        Self {
            sign: 1.,
            log_abs: 0.,
            product: Some(1.),
        }
    }

    fn multiply(&mut self, value: f64) {
        self.sign *= value.signum();
        self.log_abs += value.abs().ln();
        self.product = self
            .product
            .map(|p| p * value.abs())
            .filter(|p| p.is_normal());
    }
}

fn largest<'a>(row: impl IntoIterator<Item = (&'a usize, &'a Entry)>) -> Option<(usize, Entry)> {
    row.into_iter()
        .max_by(|a, b| a.1.value.abs().total_cmp(&b.1.value.abs()))
        .map(|(&j, &v)| (j, v))
}

// Rook pivoting bounds multipliers in both directions. A column maximum
// alone may move a row with a much larger entry into the pivot position.
// Only follow strict increases, so ties terminate in deterministic order.
fn storage_pivot(
    rows: &[Row],
    candidates: &[Vec<usize>],
    order: &[usize],
    slot: &[usize],
    k: usize,
) -> Option<(usize, usize, Entry)> {
    let (mut j, _) = largest(&rows[order[k]].c)?;
    loop {
        // The original scan broke ties at the last active row, regardless
        // of when a fill entry was created.
        let (i, pivot) = candidates[j]
            .iter()
            .filter(|&&id| slot[id] >= k)
            .filter_map(|&id| Some((slot[id], *rows[id].c.get(&j)?)))
            .max_by(|a, b| {
                a.1.value
                    .abs()
                    .total_cmp(&b.1.value.abs())
                    .then(a.0.cmp(&b.0))
            })?;
        let (next, best) = largest(&rows[order[i]].c)?;
        if best.value.abs() <= pivot.value.abs() {
            return Some((i, j, pivot));
        }
        j = next;
    }
}

fn subtract(
    row: &mut Entries,
    pivot: &Entries,
    factor: Entry,
    id: usize,
    candidates: &mut [Vec<usize>],
) -> Result<()> {
    for (&j, &v) in pivot {
        let old = row.get(&j).copied().unwrap_or_default();
        let value = (-factor.value).mul_add(v.value, old.value);
        let scale = old
            .scale
            .max(factor.value.abs() * v.scale)
            .max(factor.scale * v.value.abs())
            .max(value.abs());
        if !value.is_finite() || !scale.is_finite() {
            return Err(error("non-finite pole-zero elimination"));
        }
        let entry = Entry { value, scale };
        if entry.cancelled() {
            row.remove(&j);
        } else if row.insert(j, entry).is_none() {
            candidates[j].push(id);
        }
    }
    Ok(())
}

// The same row IDs and incidence lists survive reversal of the pencil.
struct Deflation {
    order: Vec<usize>,
    columns: Vec<usize>,
    slot: Vec<usize>,
    candidates: Vec<Vec<usize>>,
}

// Row operations on both G and C expose the left nullspace of C. Substitute
// each constant constraint into both matrices, removing one infinite mode.
// Repeat because substitution may expose further constraints (notably for
// strictly proper transfers with several zeros at infinity).
fn deflate(
    rows: &mut [Row],
    index: &mut Deflation,
    kind: Pencil,
    pivot_fraction: f64,
) -> Result<Leading> {
    let Deflation {
        order,
        columns,
        slot,
        candidates,
    } = index;
    let singular = || kind.singular();
    let position = |columns: &[usize], j| {
        columns
            .iter()
            .position(|&col| col == j)
            .ok_or_else(singular)
    };
    let mut lead = Leading::one();
    loop {
        while let Some(i) = order.iter().position(|&id| rows[id].c.is_empty()) {
            let mut constraint = std::mem::take(&mut rows[order.remove(i)].g);
            // Prefer a variable absent from C among sufficiently large pivots.
            // Substituting for a storage node can mix a tiny wire capacitor
            // into a much larger stamp and lose a fast transmission zero.
            let best = largest(&constraint).ok_or_else(singular)?;
            let minimum = pivot_fraction * best.1.value.abs();
            let algebraic = constraint.iter().filter(|&(&j, v)| {
                v.value.abs() >= minimum
                    && !candidates[j].iter().any(|&id| rows[id].c.contains_key(&j))
            });
            let (j, pivot) = largest(algebraic).unwrap_or(best);
            let pos = position(columns, j)?;
            columns.remove(pos);
            lead.multiply(if (i + pos) % 2 == 0 {
                pivot.value
            } else {
                -pivot.value
            });
            // Normalize once, keeping multipliers bounded even when the
            // constraint is tiny compared with the column it eliminates.
            constraint.remove(&j);
            for entry in constraint.values_mut() {
                *entry = entry.ratio(pivot);
            }
            for id in std::mem::take(&mut candidates[j]) {
                let row = &mut rows[id];
                for entries in [&mut row.g, &mut row.c] {
                    if let Some(v) = entries.remove(&j) {
                        subtract(entries, &constraint, v, id, candidates)?;
                    }
                }
            }
        }
        for (i, &id) in order.iter().enumerate() {
            slot[id] = i;
        }
        for k in 0..order.len() {
            let Some((p, j, entry)) = storage_pivot(rows, candidates, order, slot, k) else {
                break;
            };
            if p != k {
                slot.swap(order[k], order[p]);
                order.swap(k, p);
                lead.sign = -lead.sign;
            }
            let pos = position(columns, j)?;
            if pos != k {
                columns.swap(pos, k);
                lead.sign = -lead.sign;
            }
            for t in 0..candidates[j].len() {
                let id = candidates[j][t];
                if slot[id] <= k {
                    continue;
                }
                let [pivot, row] = rows
                    .get_disjoint_mut([order[k], id])
                    .map_err(|_| singular())?;
                if let Some(&v) = row.c.get(&j) {
                    let factor = v.ratio(entry);
                    subtract(&mut row.c, &pivot.c, factor, id, candidates)?;
                    row.c.remove(&j);
                    subtract(&mut row.g, &pivot.g, factor, id, candidates)?;
                }
            }
        }
        if order.iter().all(|&id| !rows[id].c.is_empty()) {
            for (&id, col) in order.iter().zip(columns.iter()) {
                lead.multiply(rows[id].c.get(col).ok_or_else(singular)?.value);
            }
            return Ok(lead);
        }
    }
}

fn retain_diagonal_blocks(rows: &mut [Row], kind: Pencil) -> Result<()> {
    // A matched block triangular pencil has the same determinant after
    // removing all off-block entries. Do this before either elimination:
    // otherwise pivoting can mix feedforward stages, and roundoff in the
    // shifted solve can turn a cascade of close roots into a dense QR block.
    // Keep the original row and column order for the determinant sign.
    let mut pattern = Matrix::new(rows.len());
    for (i, row) in rows.iter().enumerate() {
        for &j in row.g.keys().chain(row.c.keys()) {
            pattern.add(i, j, 1.);
        }
    }
    let blocks = crate::sparse_lu::dc_blocks(&pattern).map_err(|_| kind.singular())?;
    let mut column_block = vec![usize::MAX; rows.len()];
    for (id, block) in blocks.into_iter().enumerate() {
        for &(_, j) in &block {
            column_block[j] = id;
        }
        for (i, _) in block {
            rows[i].g.retain(|&j, _| column_block[j] == id);
            rows[i].c.retain(|&j, _| column_block[j] == id);
        }
    }
    Ok(())
}

// Copy the remaining equations in pivot order, so the deflated
// coefficient is triangular with its pivots on the diagonal.
fn reduced_matrices(rows: &[Row], index: &Deflation, kind: Pencil) -> Result<(Matrix, Matrix)> {
    let n = index.order.len();
    let mut slot = vec![usize::MAX; rows.len()];
    for (i, &j) in index.columns.iter().enumerate() {
        slot[j] = i;
    }
    let mut g = Matrix::new(n);
    let mut c = Matrix::new(n);
    for (i, &id) in index.order.iter().enumerate() {
        for (entries, matrix) in [(&rows[id].g, &mut g), (&rows[id].c, &mut c)] {
            for (&j, v) in entries {
                if slot[j] == usize::MAX {
                    return Err(kind.singular());
                }
                matrix.add(i, slot[j], v.value);
            }
        }
    }
    Ok((g, c))
}

// In the bordered pencil use a floating row's charge divided by its
// pivot as the voltage variable. For one plate this is Vp - Vn. At a
// shared emitter it is a weighted sum of both junction voltages. These
// column additions have unit determinant and preserve all storage pivots.
fn isolate_plate_voltages(rows: &mut [Row], index: &mut Deflation) -> Result<()> {
    for (&id, &j) in index.order.iter().zip(&index.columns) {
        let c = &rows[id].c;
        if c.len() < 2
            || index
                .order
                .iter()
                .any(|&i| i != id && rows[i].c.contains_key(&j))
        {
            continue;
        }
        // Test the common-voltage null within rounding, but use the
        // actual ratios for the substitution.
        let change: Entries = c
            .iter()
            .filter(|&(&k, _)| k != j)
            .map(|(&k, &v)| (k, v.ratio(c[&j])))
            .collect();
        if (1. + change.values().map(|r| r.value).sum::<f64>()).abs() > 16. * f64::EPSILON {
            continue;
        }
        rows[id].c.retain(|&k, _| k == j);
        for &i in &index.order {
            let g = &mut rows[i].g;
            if let Some(&v) = g.get(&j) {
                subtract(g, &change, v, i, &mut index.candidates)?;
            }
        }
    }
    Ok(())
}

fn spectrum(mut rows: Vec<Row>, workers: usize, kind: Pencil) -> Result<(Vec<Z>, Leading)> {
    // With at most one storage row the determinant is at most linear.
    // No modes can mix, so preserve the original pivot and gain rounding.
    let multiple = rows.iter().filter(|row| !row.c.is_empty()).nth(1).is_some();
    if multiple {
        retain_diagonal_blocks(&mut rows, kind)?;
    }
    // Keep row IDs fixed across pivots. Index the union of G and C, adding
    // fill as it appears. Cancelled or duplicate candidates are harmless:
    // only the first visit can remove the live coefficient.
    let mut candidates = vec![Vec::new(); rows.len()];
    for (id, row) in rows.iter().enumerate() {
        for &j in row.g.keys().chain(row.c.keys()) {
            candidates[j].push(id);
        }
    }
    let mut index = Deflation {
        order: (0..rows.len()).collect(),
        columns: (0..rows.len()).collect(),
        slot: vec![0; rows.len()],
        candidates,
    };
    // For transmission zeros allow a factor of two in the normalized
    // constraint. Elsewhere prefer algebraic variables only on exact ties.
    let pivot_fraction = if multiple && matches!(kind, Pencil::Bordered) {
        0.5
    } else {
        1.
    };
    let lead = deflate(&mut rows, &mut index, kind, pivot_fraction)?;
    let order = index.order.len();
    // Even with C = 0, eliminate the constraints first to detect singular
    // systems and retain the constant determinant for the transfer gain.
    if order == 0 {
        return Ok((Vec::new(), lead));
    }
    if order > 2048 {
        return Err(error("pole-zero dense QR exceeds 2048 finite modes"));
    }
    // Save det(C) while C is triangular in both pencils. Reversing the
    // pencil can mix a tiny junction into a much larger capacitor and
    // lose the fast pole or zero even when the storage rank is correct.
    let mut det = Leading::one();
    let pivots = || {
        index
            .order
            .iter()
            .zip(&index.columns)
            .map(|(&i, j)| rows[i].c[j].value)
    };
    let mut max = 0_f64;
    for value in pivots() {
        max = max.max(value.abs());
        det.multiply(value);
    }
    let small = pivots().any(|v| below_xf_precision(v, max));
    let det_c = small.then_some(det);
    if small && matches!(kind, Pencil::Bordered) {
        isolate_plate_voltages(&mut rows, &mut index)?;
    }
    // Even one small pivot can put several poles beyond the accuracy
    // of the inverse solve. Keep triangular C for the direct solve.
    let forward = (small && matches!(kind, Pencil::System))
        .then(|| reduced_matrices(&rows, &index, kind))
        .transpose()?;
    // Infinity in C+tG corresponds to s=0. Deflate it algebraically too,
    // since QR can split a multiple origin root by O(sqrt(eps) * shift).
    for &id in &index.order {
        let row = &mut rows[id];
        std::mem::swap(&mut row.g, &mut row.c);
    }
    let reverse = deflate(&mut rows, &mut index, kind, 1.)?;
    let n = index.order.len();
    if n == 0 {
        return Ok((vec![Z::default(); order], lead));
    }
    let mut shift = f64::INFINITY;
    for (&id, col) in index.order.iter().zip(&index.columns) {
        let row = &rows[id];
        if let Some((_, v)) = largest(&row.g) {
            let diagonal = row.c.get(col).ok_or_else(|| kind.singular())?;
            shift = shift.min((diagonal.value / v.value).abs() * 0.125);
        }
    }
    let (c, g) = reduced_matrices(&rows, &index, kind)?;
    drop(index);
    drop(rows);
    // A very slow mode can be representable even when its time constant
    // overflows. Use the direct pencil before inverting the shift. All
    // exact origin modes have already been removed by the second deflation.
    if shift < f64::MIN_POSITIVE {
        let mut roots = direct_roots(&g, &c, workers)?;
        if roots.contains(&Z::default()) {
            return Err(error("pole-zero root underflow"));
        }
        roots.resize(order, Z::default());
        return Ok((roots, lead));
    }
    if !shift.is_finite() {
        shift = 1.;
    }
    // Retry away from a coincident root, sharing the G+σC pattern.
    let mut pool = AdjointPool::new(1);
    let (sigma, lu) = [shift, -shift, 0., 2.5 * shift]
        .into_iter()
        .find_map(|s| pool.linearize(&g, &c, s, &[]).ok().map(|lu| (s, lu)))
        .ok_or_else(|| error("no regular pole-zero shift"))?;
    let mut inverse = solve_eigenvalues(&lu, &c, workers)?;
    let determinants = det_c.map(|det| (det, reverse));
    let fast = direct_fast_roots(&g, &c, sigma, &mut inverse, workers, determinants, forward)?;
    for value in &mut inverse {
        if *value == Z::default() {
            return Err(error("invalid pole-zero eigenvalue in shifted inverse"));
        }
        let root = Z::new(sigma, 0.) - ONE / *value;
        if !root.is_finite() {
            return Err(error("non-finite pole-zero root"));
        }
        if root == Z::default() {
            return Err(error("pole-zero root underflow"));
        }
        *value = root;
    }
    inverse.extend(fast);
    inverse.resize(order, Z::default());
    Ok((inverse, lead))
}

fn solve_eigenvalues(lu: &AdjointLu, rhs_matrix: &Matrix, workers: usize) -> Result<Vec<Z>> {
    let n = rhs_matrix.dim();
    // Scatter each sparse row once into the transposed QR input. Each
    // contiguous group of columns shares one RHS and one LU workspace.
    let mut a = vec![vec![Z::default(); n]; n];
    for (i, row) in (0..n).map(|i| rhs_matrix.row(i)).enumerate() {
        for &(j, value) in row {
            a[j][i].re = value;
        }
    }
    parallel_jobs(a.chunks_mut(n.div_ceil(workers)), workers, |chunk| {
        let mut rhs = vec![0.; n];
        let mut work = Vec::new();
        for col in chunk {
            for (v, z) in rhs.iter_mut().zip(&*col) {
                *v = z.re;
            }
            lu.solve(&mut rhs, &mut work)?;
            for (z, &v) in col.iter_mut().zip(&rhs) {
                z.re = v;
            }
        }
        Ok(())
    })?;
    let values = eigen(a)?;
    if values.iter().any(|z| !z.is_finite()) {
        return Err(error("non-finite pole-zero eigenvalue"));
    }
    Ok(values)
}

fn direct_roots(g: &Matrix, c: &Matrix, workers: usize) -> Result<Vec<Z>> {
    let lu = AdjointPool::new(1).linearize(c, g, 0., &[])?;
    let mut roots = solve_eigenvalues(&lu, g, workers)?;
    for z in &mut roots {
        *z = Z::default() - *z;
    }
    Ok(roots)
}

// For m nonzero roots, their product is (-1)^m times the leading
// coefficient of det(C+tG) divided by det(C). Divide out the known
// roots, including conjugate pairs, retaining logs for large products.
fn recover_fast_root(
    known: impl Iterator<Item = Z>,
    (mut det_c, reverse): (Leading, Leading),
) -> Option<Z> {
    let mut m = 1;
    let mut phase = ONE;
    for root in known {
        let norm = root.abs();
        if !norm.is_normal() {
            return None;
        }
        det_c.multiply(norm);
        phase = phase * Z::new(root.re / norm, root.im / norm);
        m += 1;
    }
    if phase.im.abs() > rank_threshold(m) {
        return None;
    }
    let parity = if m.is_multiple_of(2) { 1. } else { -1. };
    let magnitude = match (reverse.product, det_c.product) {
        (Some(g), Some(c)) => g / c,
        _ => (reverse.log_abs - det_c.log_abs).exp(),
    };
    let fast = parity * reverse.sign * det_c.sign * phase.re.signum() * magnitude;
    fast.is_normal().then_some(Z::new(fast, 0.))
}

// A single shift can miss poles on opposite sides of a wide gap.
// Center each shift geometrically in a window of at most 12 decades:
// even at its edges, μ·shift stays about 1e-6 or more from both 0
// and 1. Stop when the determinant can supply the last real pole.
fn gap_roots(
    g: &Matrix,
    c: &Matrix,
    sigma: f64,
    workers: usize,
    (mut lower, upper): (f64, f64),
    missing: usize,
) -> Result<Vec<Z>> {
    let mut pool = AdjointPool::new(1);
    let mut roots = Vec::new();
    let limit = f64::EPSILON.sqrt();
    while lower > 0. && lower < upper && roots.len() + 1 < missing {
        let end = (lower * 1e12).min(upper);
        let shift = lower.sqrt() * end.sqrt();
        let lu = pool.linearize(g, c, shift, &[])?;
        for mu in solve_eigenvalues(&lu, c, workers)? {
            let z = mu * shift;
            if z.abs() <= limit || (z - ONE).abs() <= limit {
                continue;
            }
            let s = Z::new(shift, 0.) - ONE / mu;
            // Use the original shift for every (lower, end] test so a
            // pole belongs to just one window, including at a boundary.
            let r = (s - Z::new(sigma, 0.)).abs();
            if lower < r && r <= end {
                roots.push(s);
            }
        }
        lower = end;
    }
    Ok(roots)
}

// Even balanced QR can lose small eigenvalues of (G + σC)^-1 C to
// roundoff on the scale of the largest. These are the fastest modes.
// Once more than half the significand is at risk, also solve -C^-1 G
// directly. C is nonsingular after deflation of the infinite modes.
fn direct_fast_roots(
    g: &Matrix,
    c: &Matrix,
    sigma: f64,
    inverse: &mut Vec<Z>,
    workers: usize,
    determinants: Option<(Leading, Leading)>,
    forward: Option<(Matrix, Matrix)>,
) -> Result<Vec<Z>> {
    let largest = |values: &[Z]| values.iter().map(|z| z.abs()).fold(0., f64::max);
    let max_inverse = largest(inverse);
    // Use the same dimension-dependent QR error bound here and when
    // merging the spectra. Otherwise a fast cluster can lose precision
    // in the shifted inverse before we even try the direct solve.
    let order = forward.as_ref().map_or(g.dim(), |(g, _)| g.dim());
    let resolution = rank_threshold(order).sqrt();
    let mut unresolved = inverse
        .iter()
        .enumerate()
        .filter(|(_, z)| z.abs() < resolution * max_inverse);
    let Some((missing, _)) = unresolved.next() else {
        return Ok(Vec::new());
    };
    // Only the bordered pencil lacks a saved triangular C when a pivot
    // is small. Recover a lone zero there without refactoring rounded C.
    // For poles, first merge the two independently resolved groups.
    let unshift = |&mu: &Z| Z::new(sigma, 0.) - ONE / mu;
    if forward.is_none() && unresolved.next().is_none() {
        let known = inverse
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != missing)
            .map(|(_, mu)| unshift(mu));
        if let Some(fast) = determinants.and_then(|d| recover_fast_root(known, d)) {
            inverse.remove(missing);
            return Ok(vec![fast]);
        }
    }
    let (g, c) = forward.as_ref().map_or((g, c), |(g, c)| (g, c));
    let mut direct = match direct_roots(g, c, workers) {
        Ok(roots) => roots,
        Err(_) if forward.is_none() => return Ok(Vec::new()),
        Err(cause) => return Err(cause),
    };
    // Mapping μ back to s = σ - 1/μ amplifies absolute error by
    // |s - σ|². Split where the two estimated QR errors are equal.
    // At extreme scale separations the crossover can be below the
    // roundoff floor of both solves. Reject unresolved values on each
    // side so they cannot be counted a second time as physical modes.
    let max_direct = largest(&direct);
    let cutoff = max_direct.sqrt() / max_inverse.sqrt();
    // Reserve half the significand for relative accuracy, including
    // the dimension dependence of the QR roundoff bound.
    let floor = if forward.is_some() { resolution } else { 0. };
    let direct_min = cutoff.max(floor * max_direct);
    let inverse_min = cutoff.recip().max(floor * max_inverse);
    direct.retain(|&s| s != Z::default() && (s - Z::new(sigma, 0.)).abs() > direct_min);
    let slow = |mu: &Z| mu.abs() >= inverse_min;
    let slow_count = inverse.iter().filter(|z| slow(z)).count();
    let needed = inverse.len() - slow_count;
    if forward.is_some() {
        if direct.len() + 1 < needed {
            let gap = (inverse_min.recip(), direct_min);
            let missing = needed - direct.len();
            direct.extend(gap_roots(g, c, sigma, workers, gap, missing)?);
        }
        if direct.len() + 1 == needed {
            let known = inverse
                .iter()
                .filter(|z| slow(z))
                .map(unshift)
                .chain(direct.iter().copied());
            if let Some(root) = determinants.and_then(|d| recover_fast_root(known, d)) {
                direct.push(root);
            }
        }
        if direct.len() != needed {
            return Err(error(format!(
                "pole-zero pole count mismatch (expected {}, resolved {})",
                inverse.len(),
                slow_count + direct.len()
            )));
        }
    } else if direct.len() != needed {
        // Keep multiplicities intact if the two solves disagree at the cut.
        return Ok(Vec::new());
    }
    inverse.retain(slow);
    Ok(direct)
}

#[cfg(test)]
#[path = "pole_zero_tests.rs"]
mod floating_base_tests;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn audit_fast_lowpass_has_finite_xf_check_frequencies() -> Result<()> {
        let c = crate::parse_netlist("Vin in 0 0\nR1 in out 1e-150\nC1 out 0 1e-158")?;
        let pz = c.pole_zero(
            Some(XfSource::Voltage("vin".into())),
            (c.node("out").unwrap(), crate::GROUND),
        )?;
        assert_eq!(pz.poles.len(), 1);
        assert!((pz.poles[0].re / -1e308 - 1.).abs() < 1e-13);
        assert!(pz.max_relative_error.unwrap() < 1e-12);
        Ok(())
    }

    #[test]
    fn duplicate_all_pass_poles_preserve_multiplicity_and_zero_transfer_errors() -> Result<()> {
        let c = crate::parse_netlist("Vin in 0 0\nR1 in a 1k\nC1 a 0 1n\nE1 b in a in 2\nR2 b c 1k\nC2 c 0 1n\nE2 out b c b 2\nC3 out 0 0\nR3 isolated 0 1k")?;
        let input = Some(XfSource::Voltage("vin".into()));
        let result = c.pole_zero(input.clone(), (c.node("out").unwrap(), crate::GROUND))?;
        // H(s) = ((1 - s RC)/(1 + s RC))².
        assert_eq!(result.poles.len(), 2);
        assert_eq!(result.zeros.len(), 2);
        for (p, z) in result.poles.iter().zip(&result.zeros) {
            assert!((*p - Z::new(-1e6, 0.)).abs() < 1e-8);
            assert!((*z - Z::new(1e6, 0.)).abs() < 1e-8);
        }
        assert!((result.gain.unwrap() - 1.).abs() < 1e-13);
        let e = c
            .pole_zero(input, (c.node("isolated").unwrap(), crate::GROUND))
            .unwrap_err();
        assert!(e.to_string().contains("zero transfer"), "{e}");
        Ok(())
    }

    #[test]
    fn audit_high_q_parallel_tank() -> Result<()> {
        // The parallel tank has s² + s/(RC) + 1/(LC) = 0.
        let c = crate::parse_netlist("I1 0 out 0\nR1 out 0 1e14\nL1 out 0 1u\nC1 out 0 1p")?;
        let result = c.pole_zero(
            Some(XfSource::Current("i1".into())),
            (c.node("out").unwrap(), crate::GROUND),
        )?;
        assert_eq!(result.zeros, [Z::default()]);
        assert_eq!(result.poles.len(), 2);
        let [lo, hi] = result.poles[..] else {
            unreachable!()
        };
        assert!((lo.re + 0.005).abs() < 1e-10, "{result:?}");
        assert!((lo.im + 1e9).abs() < 1e-5 && hi == lo.conj(), "{result:?}");
        Ok(())
    }

    #[test]
    fn audit_slow_rc_pole() -> Result<()> {
        let c = crate::parse_netlist("R1 out 0 1e200\nC1 out 0 1e110")?;
        let result = c.pole_zero(None, (c.node("out").unwrap(), crate::GROUND))?;
        assert_eq!(result.poles, [Z::new(-1e-310, 0.)]);
        let c = crate::parse_netlist("R1 out 0 1e200\nC1 out 0 1e110\nR2 x 0 1\nC2 x 0 1")?;
        let result = c.pole_zero(None, (c.node("out").unwrap(), crate::GROUND))?;
        assert_eq!(result.poles, [Z::new(-1., 0.), Z::new(-1e-310, 0.)]);
        Ok(())
    }

    #[test]
    fn algebraic_pencil_retains_its_signed_determinant() -> Result<()> {
        let mut rows = vec![Row::default(); 2];
        rows[0].g.insert(1, Entry::new(2.));
        rows[1].g.insert(0, Entry::new(1.));
        let (roots, lead) = spectrum(rows, 1, Pencil::System)?;
        assert!(roots.is_empty());
        assert_eq!(lead.sign, -1.);
        assert_eq!(lead.log_abs, 2_f64.ln());
        Ok(())
    }

    #[test]
    fn dependent_equations_exposed_by_storage_elimination_are_singular() {
        // Two identical x + s y = 0 rows. Neither starts as a constraint.
        let mut row = Row::default();
        row.g.insert(0, Entry::new(1.));
        row.c.insert(1, Entry::new(1.));
        let result = spectrum(vec![row; 2], 1, Pencil::System);
        assert_eq!(result.err(), Some(Pencil::System.singular()));
    }

    #[test]
    fn underflowed_inverse_eigenvalue_is_rejected_before_division() {
        let mut row = Row::default();
        row.g.insert(0, Entry::new(4.));
        row.c.insert(0, Entry::new(f64::from_bits(1)));
        let result = spectrum(vec![row], 1, Pencil::System);
        let err = result.err().expect("the pole is outside binary64 range");
        assert!(
            err.to_string().contains("invalid pole-zero eigenvalue"),
            "{err}"
        );
    }

    #[test]
    fn successive_windows_preserve_pole_multiplicities() -> Result<()> {
        // Two distinct windows contribute poles before the product
        // supplies the last one. The repeated pole belongs to just one.
        let rates = [1., 1e12, 1e12, 1e24, 1e36, 1e48];
        let mut rows = vec![Row::default(); rates.len()];
        for (i, row) in rows.iter_mut().enumerate() {
            row.g.insert(i, Entry::new(1.));
            row.c.insert(i, Entry::new(1. / rates[i]));
        }
        let (mut poles, _) = spectrum(rows, 1, Pencil::System)?;
        sort_roots(&mut poles);
        assert_eq!(poles.len(), rates.len());
        for (pole, rate) in poles.iter().zip(rates.into_iter().rev()) {
            assert!((*pole + Z::new(rate, 0.)).abs() < 1e-9 * rate, "{pole:?}");
        }
        Ok(())
    }

    #[test]
    fn inconsistent_forward_pole_count_is_an_error() {
        let mut g = Matrix::new(3);
        let mut c = Matrix::new(3);
        let mut det = Leading::one();
        for (i, cap) in [1., 1e-20, 1e-20].into_iter().enumerate() {
            g.add(i, i, 1.);
            c.add(i, i, cap);
            det.multiply(cap);
        }
        // Simulate an inverse solve reporting a spurious second slow
        // mode in addition to the two fast poles in the direct solve.
        let mut inverse = vec![ONE, Z::new(1e-5, 0.), Z::default()];
        let err = direct_fast_roots(
            &g,
            &c,
            0.,
            &mut inverse,
            1,
            Some((det, Leading::one())),
            Some((g.clone(), c.clone())),
        )
        .unwrap_err();
        assert!(err.to_string().contains("pole count mismatch"), "{err}");
    }

    #[test]
    fn passive_pole_check_uses_local_frequency() -> Result<()> {
        let fast = Z::new(-1e18, 0.);
        for unstable in [Z::new(1e-20, 0.), Z::new(1e-6, -1.)] {
            let err = check_passive_poles(&mut [fast, unstable]).unwrap_err();
            assert!(err.to_string().contains("passive RLC"));
        }

        let mut poles = [fast, Z::default(), Z::new(f64::EPSILON, 1.)];
        check_passive_poles(&mut poles)?;
        assert_eq!(poles, [fast, Z::default(), Z::new(0., 1.)]);
        Ok(())
    }

    #[test]
    fn floating_conductance_has_an_exact_origin_pole() -> Result<()> {
        // G is a weighted path Laplacian. Test the reversed pencil directly
        // because the circuit has no unique DC operating point.
        let g = 1e-5;
        let mut rows = vec![Row::default(); 3];
        for (i, values) in [[1., -1., 0.], [-1., 1. + g, -g], [0., -g, g]]
            .into_iter()
            .enumerate()
        {
            rows[i].c.insert(i, Entry::new(1.));
            for (j, value) in values.into_iter().enumerate() {
                if value != 0. {
                    rows[i].g.insert(j, Entry::new(value));
                }
            }
        }
        let (roots, _) = spectrum(rows, 1, Pencil::System)?;
        assert_eq!(roots.len(), 3);
        assert_eq!(roots.iter().filter(|&&z| z == Z::default()).count(), 1);
        assert_eq!(roots.iter().filter(|z| z.re < 0.).count(), 2);
        Ok(())
    }

    #[test]
    fn tiny_algebraic_constraint_does_not_overflow_substitution() -> Result<()> {
        // 2x = y, 1e200 x + s y = 0. Forming 1e200 / 2e-200
        // overflows even though all reduced coefficients are representable.
        let mut rows = vec![Row::default(); 2];
        rows[0].g.insert(0, Entry::new(2e-200));
        rows[0].g.insert(1, Entry::new(-1e-200));
        rows[1].g.insert(0, Entry::new(1e200));
        rows[1].c.insert(1, Entry::new(1.));
        let (roots, lead) = spectrum(rows, 1, Pencil::System)?;
        assert_eq!(roots.len(), 1);
        assert!((roots[0].re / -5e199 - 1.).abs() < 1e-12);
        assert_eq!(lead.sign, 1.);
        assert_eq!(lead.log_abs, 2e-200_f64.ln());
        Ok(())
    }
}
