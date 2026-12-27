//! Incremental small-signal sweeps for edits to a fixed MNA layout.
//!
//! [AcDeltaCache] owns one cold factor per frequency. Every ECO is relative
//! to that immutable baseline, including after a fallback. The Merkle leaves
//! are individual linear stamps in assembly order, before parallel elements
//! are summed. The check on the result uses the independently assembled live
//! Jacobians and all KCL and branch equations, including for every RF drive.
//!
//! The DC test establishes that the cached bias is still an equilibrium to
//! the original solver's accuracy. It cannot prove uniqueness of a nonlinear
//! equilibrium. A failed gate discards the entire speculative sweep.

use super::{Circuit, Node, RfPort, GROUND};
use crate::{
    complex::ComplexSum,
    disk_io::Encoder,
    error,
    linear::{Backend, Csc},
    sparse_lu::{
        woodbury::MAX_RANK, ComplexGpLu, ComplexSymbolicCache, CscPattern, SparseLuBackend,
    },
    BranchPool, Complex64 as Z, Result,
};
use std::f64::consts::TAU;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps its portable hash module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;
use portable_sha::{hex, sha256_bytes};

type Hash = [u8; 32];
type Pair = (Node, Node);
type Trial<T> = std::result::Result<T, AcDeltaFallback>;
const ONE: Z = Z::new(1., 0.);
const CONDITION_TOL: f64 = 1e-12;
/// Maximum normwise backward error for any published right-hand side.
pub const RESIDUAL_TOL: f64 = 1e-12;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AcDeltaMode {
    ColdBaseline,
    WoodburyReuse,
    ColdFallback { reason: AcDeltaFallback },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum AcDeltaFallback {
    LayoutChanged,
    OperatingPointChanged,
    LinearizationChanged,
    RankExceeded,
    IllConditioned,
    ResidualExceeded,
}

#[derive(Debug)]
pub struct AcDeltaRun {
    pub mode: AcDeltaMode,
    /// Number of rank-one stamp changes, before frequency-dependent zeros.
    pub rank: usize,
    /// Successful full complex sparse factorizations, including repivots.
    pub full_factorizations: u64,
    pub op_sha256: String,
    pub stamp_root: String,
    pub certificate_sha256: String,
    pub points: Vec<AcDeltaPoint>,
}

#[derive(Debug)]
pub struct AcDeltaPoint {
    pub frequency_hz: f64,
    /// Deck excitation, in the same MNA order as [crate::AcPoint].
    pub x: Vec<Z>,
    /// Power waves `[output][input]` for all registered real-reference ports.
    pub s: Vec<Vec<Z>>,
    /// Largest certified relative residual across the deck and port drives.
    pub residual: f64,
}

impl AcDeltaPoint {
    /// Differential voltage gain in dB and principal phase in degrees.
    /// A zero output has minus-infinite gain and phase zero by convention.
    pub fn bode(&self, output: Pair, input: Pair) -> Result<(f64, f64)> {
        if [output.0, output.1, input.0, input.1]
            .iter()
            .any(|&p| p != GROUND && p.0 >= self.x.len())
        {
            return Err(error("Bode probe outside AC solution"));
        }
        let gain = voltage(&self.x, output) / voltage(&self.x, input);
        if !gain.is_finite() {
            return Err(error("undefined Bode transfer"));
        }
        if gain == Z::default() {
            return Ok((f64::NEG_INFINITY, 0.));
        }
        Ok((
            20. * gain.abs().log10(),
            gain.im.atan2(gain.re).to_degrees(),
        ))
    }
}

fn voltage(x: &[Z], (p, n): Pair) -> Z {
    let at = |i: Node| if i == GROUND { Z::default() } else { x[i.0] };
    at(p) - at(n)
}

fn inject(x: &mut [Z], (p, n): Pair, value: Z) {
    if p != GROUND {
        x[p.0] += value;
    }
    if n != GROUND {
        x[n.0] -= value;
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    Conductance,
    Capacitance,
    Inductance,
}

// Each stamp is a scalar times u vᵀ. A controlled source can have completely
// different row and column terminals. L contributes -jωL on its current row.
#[derive(Clone, Copy)]
struct Stamp {
    kind: Kind,
    u: Pair,
    v: Pair,
    value: f64,
}

impl Stamp {
    fn layout(self) -> (Kind, Pair, Pair) {
        (self.kind, self.u, self.v)
    }

    fn hash(self) -> Hash {
        let mut bytes = [0; 41];
        bytes[0] = self.kind as u8;
        for (dst, pin) in bytes[1..33]
            .as_chunks_mut::<8>()
            .0
            .iter_mut()
            .zip([self.u.0, self.u.1, self.v.0, self.v.1])
        {
            let id = if pin == GROUND {
                u64::MAX
            } else {
                pin.0 as u64
            };
            dst.copy_from_slice(&id.to_le_bytes());
        }
        bytes[33..].copy_from_slice(&self.value.to_le_bytes());
        sha256_bytes(&bytes)
    }

    fn at(self, hz: f64) -> Z {
        match self.kind {
            Kind::Conductance => Z::new(self.value, 0.),
            Kind::Capacitance | Kind::Inductance => Z::new(0., self.value * hz * TAU),
        }
    }
}

struct StampTree {
    elements: Vec<Stamp>,
    hashes: Vec<Hash>,
}

impl StampTree {
    fn new(c: &Circuit, base: Option<&Self>) -> Self {
        let core = &c.core;
        // R, G, port terminations and promoted series resistors are already
        // expressed in their actual MNA coordinates in linear_branches.
        let mut elements = Vec::with_capacity(
            core.linear_branches.len() + core.capacitors.len() + core.inductors.len(),
        );
        let rows = |p, n| (c.residual_row(p), c.residual_row(n));
        for &(p, n, a, b, value) in &core.linear_branches {
            elements.push(Stamp {
                kind: Kind::Conductance,
                u: rows(p, n),
                v: (a, b),
                value,
            });
        }
        for &(p, n, value) in &core.capacitors {
            elements.push(Stamp {
                kind: Kind::Capacitance,
                u: rows(p, n),
                v: (p, n),
                value,
            });
        }
        for &(_, _, branch, l) in &core.inductors {
            if !core.flux_loops.contains_key(&branch) {
                elements.push(Stamp {
                    kind: Kind::Inductance,
                    u: (branch, GROUND),
                    v: (branch, GROUND),
                    value: -l,
                });
            }
        }
        // The builder gives us a complete circuit. Scan its linear stamps
        // once, rehashing only changed leaves and their paths to the root.
        let base = base.filter(|b| b.elements.len() == elements.len());
        let first = elements.len().next_power_of_two();
        let mut hashes = vec![[0; 32]; 2 * first];
        for (i, &element) in elements.iter().enumerate() {
            let unchanged = base.filter(|b| {
                let old = b.elements[i];
                old.layout() == element.layout() && old.value.to_bits() == element.value.to_bits()
            });
            hashes[first + i] = unchanged.map_or_else(|| element.hash(), |b| b.hashes[first + i]);
        }
        for i in (1..first).rev() {
            let children = 2 * i..2 * i + 2;
            let pair = &hashes[children.clone()];
            hashes[i] = match base {
                Some(b) if b.hashes[children] == *pair => b.hashes[i],
                _ => sha256_bytes(pair.as_flattened()),
            };
        }
        Self { elements, hashes }
    }

    fn diff(&self, edited: &Self) -> Trial<Vec<Stamp>> {
        if self.elements.len() != edited.elements.len() {
            return Err(AcDeltaFallback::LayoutChanged);
        }
        let first = self.hashes.len() / 2;
        let mut changes = Vec::new();
        let mut pending = vec![1];
        while let Some(i) = pending.pop() {
            if self.hashes[i] == edited.hashes[i] {
                continue;
            }
            if i < first {
                pending.extend([2 * i + 1, 2 * i]);
                continue;
            }
            let old = self.elements[i - first];
            let new = edited.elements[i - first];
            if old.layout() != new.layout() {
                return Err(AcDeltaFallback::LayoutChanged);
            }
            changes.push(Stamp {
                value: new.value - old.value,
                ..new
            });
        }
        Ok(changes)
    }
}

// Keep G and C in the same CSC order used by the general AC sweep. These
// values come from the circuit, independently of the Merkle stamp list.
struct Pencil {
    pattern: CscPattern,
    g: Vec<f64>,
    c: Vec<f64>,
    dc_chords: Vec<usize>,
    // Per-frequency additions that cannot be represented by G + jωC.
    overlays: Vec<Vec<(usize, Z)>>,
    rhs: Vec<Z>,
    ports: Vec<(RfPort, Pair)>,
}

impl Pencil {
    fn new(circuit: &Circuit, bias: &[f64], frequencies: &[f64]) -> Result<Self> {
        let core = &circuit.core;
        let mut delays = Vec::new();
        let (g, c) = circuit.bias_jacobians(
            0.,
            bias,
            super::Analysis::Ac,
            None,
            core.osdi_absdelay.then_some(&mut delays),
        )?;
        let mut flow = Csc::from(&g);
        let pattern = CscPattern {
            n: g.dim(),
            col_ptr: flow.offsets,
            row_idx: flow.row_indices,
        };
        let mut charge = Vec::with_capacity(flow.values.len());
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                charge.push(c.get(i, j));
            }
        }
        let dc_chords = core
            .dc_chords
            .iter()
            .map(|&i| slot(&pattern, i, i).ok_or_else(|| error("missing DC inductor constraint")))
            .collect::<Result<_>>()?;
        // Use the same instantaneous and remote laws as the direct AC sweep.
        // Freeze non-polynomial terms in grid order so a change to any of
        // them invalidates the reuse trial, even for an undriven port.
        let mut overlays = vec![Vec::new(); frequencies.len()];
        let position = |r, col| {
            slot(&pattern, r, col).ok_or_else(|| error("missing frequency-dependent AC entry"))
        };
        let mut delay = |td: f64, terms: &[(Node, Node, f64)], in_g: bool| -> Result<()> {
            let slots = terms
                .iter()
                .filter(|&&(r, col, _)| r != GROUND && col != GROUND)
                .map(|&(r, col, gain)| Ok((position(r, col)?, gain)))
                .collect::<Result<Vec<_>>>()?;
            for (&hz, add) in frequencies.iter().zip(&mut overlays) {
                let (sin, cos) = (-(hz * td) * TAU).sin_cos();
                let phase = Z::new(if in_g { cos - 1. } else { cos }, sin);
                add.extend(slots.iter().map(|&(i, gain)| (i, phase * gain)));
            }
            Ok(())
        };
        core.for_each_delay_stamp(|td, terms| delay(td, terms, false))?;
        for (z, y, td) in delays {
            delay(td, &[(Node(z), Node(y), -1.)], false)?;
        }
        for bjt in &core.bjts {
            if bjt.excess_delay() != 0. {
                let mut terms = bjt.excess_stamp(&super::terminal_bias(bjt.as_ref(), bias));
                for (r, _, _) in &mut terms {
                    *r = circuit.residual_row(*r);
                }
                delay(bjt.excess_delay(), &terms, true)?;
            }
        }
        for channel in circuit.channels.iter() {
            let mut slots = Vec::new();
            for &r in channel.waves.iter() {
                for &col in channel.waves.iter() {
                    slots.push(position(r, col)?);
                }
            }
            for (&i, dc) in slots.iter().zip(channel.dc_gain()) {
                flow.values[i] -= dc;
            }
            for (&hz, add) in frequencies.iter().zip(&mut overlays) {
                add.extend(slots.iter().copied().zip(channel.scattering(hz)?));
            }
        }
        let rhs = circuit.ac_rhs(None)?;
        if rhs.iter().any(|z| !z.is_finite())
            || (core.rf_ports.is_empty()
                && core.named_sources.values().all(|s| s.ac == Z::default()))
        {
            return Err(error("AC delta requires a finite excitation or RF ports"));
        }
        let ports = core
            .rf_ports
            .iter()
            .map(|&p| (p, (circuit.residual_row(p.p), circuit.residual_row(p.n))))
            .collect();
        Ok(Self {
            pattern,
            g: flow.values,
            c: charge,
            dc_chords,
            overlays,
            rhs,
            ports,
        })
    }

    fn at(&self, index: usize, hz: f64) -> Vec<Z> {
        let mut y: Vec<_> = self
            .g
            .iter()
            .zip(&self.c)
            .map(|(&g, &c)| Z::new(g, c * hz * TAU))
            .collect();
        if hz == 0. {
            for &i in &self.dc_chords {
                y[i].re = -1.;
            }
        }
        for &(i, value) in &self.overlays[index] {
            y[i] += value;
        }
        y
    }

    // Reject unexplained tangent changes even if the drives would leave the
    // affected subnetwork unexcited. Allow rounding in shared diagonal sums.
    fn matches(&self, edited: &Self, changes: &[Stamp]) -> bool {
        if self.pattern.col_ptr != edited.pattern.col_ptr
            || self.pattern.row_idx != edited.pattern.row_idx
            || self.dc_chords != edited.dc_chords
            || self.overlays != edited.overlays
        {
            return false;
        }
        let mut dg = vec![0.; self.g.len()];
        let mut dc = vec![0.; self.c.len()];
        for &s in changes {
            let delta = if s.kind == Kind::Conductance {
                &mut dg
            } else {
                &mut dc
            };
            for (p, sign) in [(s.u.0, 1.), (s.u.1, -1.)] {
                for (q, v) in [(s.v.0, sign), (s.v.1, -sign)] {
                    if p != GROUND && q != GROUND {
                        let Some(i) = slot(&self.pattern, p, q) else {
                            return false;
                        };
                        delta[i] += v * s.value;
                    }
                }
            }
        }
        let agrees = |a: f64, b: f64, d: f64| {
            if d == 0. {
                return a == b;
            }
            let scale = a.abs().max(b.abs()).max(d.abs());
            d.is_finite() && ((b - a) - d).abs() <= 16. * f64::EPSILON * scale
        };
        (0..dg.len())
            .all(|i| agrees(self.g[i], edited.g[i], dg[i]) && agrees(self.c[i], edited.c[i], dc[i]))
    }
}

fn slot(pattern: &CscPattern, row: Node, col: Node) -> Option<usize> {
    let start = pattern.col_ptr[col.0];
    pattern.row_idx[start..pattern.col_ptr[col.0 + 1]]
        .binary_search(&row.0)
        .ok()
        .map(|k| start + k)
}

// NaNs must fail the gate even when another row has a larger finite value.
fn norm(x: &[Z]) -> Option<f64> {
    x.iter().try_fold(0_f64, |m, z| {
        let a = z.abs();
        a.is_finite().then_some(m.max(a))
    })
}

// ||Y x - b||∞ / (||Y||∞ ||x||∞ + ||b||∞). Accumulate both quadratures
// and product tails in column order. Never certify against the small system.
fn residual(pattern: &CscPattern, y: &[Z], x: &[Z], b: &[Z]) -> Option<f64> {
    let mut r: Vec<_> = b.iter().map(|&z| ComplexSum::from(z * -1.)).collect();
    let mut sums = vec![0.; pattern.n];
    for (&v, col) in x.iter().zip(pattern.col_ptr.windows(2)) {
        for k in col[0]..col[1] {
            let i = pattern.row_idx[k];
            r[i].add_product(y[k], v);
            sums[i] += y[k].abs();
        }
    }
    let mut matrix = 0_f64;
    let mut largest = 0_f64;
    for (row, sum) in r.into_iter().zip(sums) {
        let mag = row.value().abs();
        if !mag.is_finite() || !sum.is_finite() {
            return None;
        }
        largest = largest.max(mag);
        matrix = matrix.max(sum);
    }
    let scale = matrix * norm(x)? + norm(b)?;
    if !scale.is_finite() {
        return None;
    }
    let eta = if largest == 0. { 0. } else { largest / scale };
    (eta <= RESIDUAL_TOL).then_some(eta)
}

// Z = Y₀⁻¹ U C, S = I + Vᵀ Z. Absorb C before the triangular solves so
// capacitive and inductive updates at DC need no inverse of a zero scalar.
struct Woodbury {
    z: Vec<Vec<Z>>,
    lu: Vec<[Z; MAX_RANK]>,
    perm: Vec<usize>,
}

impl Woodbury {
    fn factor(base: &ComplexGpLu, changes: &[Stamp], hz: f64, work: &mut [Z]) -> Option<Self> {
        let k = changes.len();
        let mut z = Vec::with_capacity(k);
        let mut lu = vec![[Z::default(); MAX_RANK]; k];
        let mut perm: Vec<_> = (0..k).collect();
        let mut scale = 1_f64;
        for (j, stamp) in changes.iter().enumerate() {
            let mut col = vec![Z::default(); work.len()];
            inject(&mut col, stamp.u, stamp.at(hz));
            base.solve(&mut col, work);
            norm(&col)?;
            let mut sum = 0.;
            for (i, row) in changes.iter().enumerate() {
                let mut v = ComplexSum::from(if i == j { ONE } else { Z::default() });
                let (p, n) = row.v;
                if p != GROUND {
                    v.add(col[p.0]);
                }
                if n != GROUND {
                    v.add(col[n.0] * -1.);
                }
                lu[i][j] = v.value();
                sum += lu[i][j].abs();
            }
            if !sum.is_finite() {
                return None;
            }
            scale = scale.max(sum);
            z.push(col);
        }
        // Deterministic partial pivoting, shared by every excitation.
        for j in 0..k {
            let p = (j..k).max_by_key(|&i| lu[i][j].abs().to_bits())?;
            lu.swap(j, p);
            perm.swap(j, p);
            let pivot = lu[j];
            if !pivot[j].is_finite() || pivot[j].abs() <= CONDITION_TOL * scale {
                return None;
            }
            for row in &mut lu[j + 1..] {
                let multiplier = row[j] / pivot[j];
                row[j] = multiplier;
                for l in j + 1..k {
                    row[l] -= multiplier * pivot[l];
                }
            }
        }
        let update = Self { z, lu, perm };
        // At rank <= 32 we can check the inverse 1-norm directly. The
        // identity floor in scale also catches cancellation at rank one.
        for j in 0..k {
            let column = update.solve_small(|i| if i == j { ONE } else { Z::default() });
            let bound = scale * column[..k].iter().map(|z| z.abs()).sum::<f64>();
            if !bound.is_finite() || bound * CONDITION_TOL >= 1. {
                return None;
            }
        }
        Some(update)
    }

    fn solve_small(&self, rhs: impl Fn(usize) -> Z) -> [Z; MAX_RANK] {
        let mut t = [Z::default(); MAX_RANK];
        for (i, row) in self.lu.iter().enumerate() {
            let mut value = rhs(self.perm[i]);
            for (&a, &b) in row.iter().zip(&t[..i]) {
                value -= a * b;
            }
            t[i] = value;
        }
        for (i, row) in self.lu.iter().enumerate().rev() {
            t[i] = t[i] / row[i];
            for j in 0..i {
                t[j] -= self.lu[j][i] * t[i];
            }
        }
        t
    }

    // x ← x₀ − Z (I + Vᵀ Z)⁻¹ Vᵀ x₀. No complex conjugation.
    fn correct(&self, changes: &[Stamp], x: &mut [Z]) {
        let t = self.solve_small(|i| voltage(x, changes[i].v));
        for (i, value) in x.iter_mut().enumerate() {
            let mut sum = ComplexSum::from(*value);
            for (col, &weight) in self.z.iter().zip(&t) {
                sum.add_product(col[i], weight * -1.);
            }
            *value = sum.value();
        }
    }
}

impl Pencil {
    fn solve(
        &self,
        hz: f64,
        y: &[Z],
        lu: &ComplexGpLu,
        changes: &[Stamp],
        baseline: Option<&[Z]>,
    ) -> Trial<AcDeltaPoint> {
        let mut work = vec![Z::default(); self.pattern.n];
        let update =
            Woodbury::factor(lu, changes, hz, &mut work).ok_or(AcDeltaFallback::IllConditioned)?;
        let mut worst = 0_f64;
        let mut solve = |b: &[Z], cached: Option<&[Z]>| -> Trial<Vec<Z>> {
            let mut x = cached.unwrap_or(b).to_vec();
            if cached.is_none() {
                lu.solve(&mut x, &mut work);
            }
            if !changes.is_empty() {
                update.correct(changes, &mut x);
            }
            let eta = residual(&self.pattern, y, &x, b).ok_or(AcDeltaFallback::ResidualExceeded)?;
            worst = worst.max(eta);
            Ok(x)
        };
        let x = solve(&self.rhs, baseline)?;
        let mut s = vec![vec![Z::default(); self.ports.len()]; self.ports.len()];
        // Each Norton termination is already in G. A normalized drive has
        // incident amplitude 1/2, hence Sij = 2 Vij / sqrt(Zi) - δij.
        for (j, &(port, rows)) in self.ports.iter().enumerate() {
            let mut rhs = vec![Z::default(); self.pattern.n];
            inject(&mut rhs, rows, ONE * port.inv_root());
            let response = solve(&rhs, None)?;
            for (i, &(out, _)) in self.ports.iter().enumerate() {
                let v = voltage(&response, (out.p, out.n)) * out.inv_root();
                let incident = if i == j { ONE } else { Z::default() };
                s[i][j] = v - (incident - v);
                if !s[i][j].is_finite() {
                    return Err(AcDeltaFallback::ResidualExceeded);
                }
            }
        }
        Ok(AcDeltaPoint {
            frequency_hz: hz,
            x,
            s,
            residual: worst,
        })
    }
}

impl AcDeltaRun {
    fn certified(
        mode: AcDeltaMode,
        rank: usize,
        full_factorizations: u64,
        tree: &StampTree,
        bias: &[f64],
        pencil: &Pencil,
        points: Vec<AcDeltaPoint>,
    ) -> Self {
        let mut bytes = Encoder(Vec::new());
        bytes.blob(b"zams/ac-delta/op/v1");
        bytes.floats(bias);
        let op_sha256 = hex(&sha256_bytes(&bytes.0));
        let stamp_root = hex(&tree.hashes[1]);
        bytes.0.clear();
        bytes.blob(b"zams/ac-delta/v1");
        bytes.blob(stamp_root.as_bytes());
        bytes.blob(op_sha256.as_bytes());
        bytes.word(match mode {
            AcDeltaMode::ColdBaseline => 0,
            AcDeltaMode::WoodburyReuse => 1,
            AcDeltaMode::ColdFallback { reason } => 2 + reason as u64,
        });
        bytes.word(rank as u64);
        bytes.word(full_factorizations);
        bytes.float(RESIDUAL_TOL);
        // Bind the live linearization too, including nonlinear derivatives.
        for indices in [
            &pencil.pattern.col_ptr,
            &pencil.pattern.row_idx,
            &pencil.dc_chords,
        ] {
            bytes.word(indices.len() as u64);
            for &i in indices {
                bytes.word(i as u64);
            }
        }
        bytes.floats(&pencil.g);
        bytes.floats(&pencil.c);
        let phasors = |w: &mut Encoder, values: &[Z]| {
            w.word(values.len() as u64);
            for z in values {
                w.float(z.re);
                w.float(z.im);
            }
        };
        phasors(&mut bytes, &pencil.rhs);
        bytes.word(pencil.ports.len() as u64);
        for (port, _) in &pencil.ports {
            bytes.word(port.p.0 as u64);
            bytes.word(port.n.0 as u64);
            bytes.float(port.z0);
        }
        // Fold in frequency order, independent of lane completion order.
        bytes.word(points.len() as u64);
        let mut point = Encoder(Vec::new());
        for (p, overlay) in points.iter().zip(&pencil.overlays) {
            point.0.clear();
            point.float(p.frequency_hz);
            point.float(p.residual);
            point.word(overlay.len() as u64);
            for &(i, value) in overlay {
                point.word(i as u64);
                point.float(value.re);
                point.float(value.im);
            }
            phasors(&mut point, &p.x);
            for row in &p.s {
                phasors(&mut point, row);
            }
            bytes.blob(&sha256_bytes(&point.0));
        }
        let certificate_sha256 = hex(&sha256_bytes(&bytes.0));
        Self {
            mode,
            rank,
            full_factorizations,
            op_sha256,
            stamp_root,
            certificate_sha256,
            points,
        }
    }
}

impl Pencil {
    fn cold(
        &self,
        frequencies: &[f64],
        workers: usize,
        mut cache: Option<&mut Vec<ComplexGpLu>>,
    ) -> Result<(Vec<AcDeltaPoint>, u64)> {
        let symbolic = ComplexSymbolicCache::default();
        let retain = cache.is_some();
        let rows = BranchPool::map_sweep(
            frequencies.len(),
            workers,
            || Ok(()),
            |_, i| {
                let hz = frequencies[i];
                let y = self.at(i, hz);
                let mut lu = symbolic.workspace(&self.pattern)?;
                lu.factor_frequency(&y)
                    .map_err(|e| error(format!("AC delta at {hz} Hz: {e}")))?;
                let point = self
                    .solve(hz, &y, &lu, &[], None)
                    .map_err(|_| error(format!("uncertified cold AC solution at {hz} Hz")))?;
                Ok((point, lu.stats().factor_calls, retain.then_some(lu)))
            },
        )?;
        let mut count = 0;
        let mut points = Vec::with_capacity(rows.len());
        for (point, factors, lu) in rows {
            points.push(point);
            count += factors;
            if let (Some(saved), Some(lu)) = (&mut cache, lu) {
                saved.push(lu);
            }
        }
        Ok((points, count))
    }
}

/// Frozen sparse LU factors for a circuit and an ordered frequency grid.
pub struct AcDeltaCache {
    backend: Backend,
    frequencies: Vec<f64>,
    bias: Vec<f64>,
    dc_residual: Vec<f64>,
    tree: StampTree,
    pencil: Pencil,
    factors: Vec<ComplexGpLu>,
    baseline: AcDeltaRun,
}

impl AcDeltaCache {
    /// Solve the DC bias and factor each G + jωC once. Frequencies are in Hz
    /// and may include DC, repeated points and descending sweeps.
    pub fn new(
        circuit: &Circuit,
        frequencies: &[f64],
        workers: usize,
        backend: &Backend,
    ) -> Result<Self> {
        if frequencies.is_empty()
            || frequencies
                .iter()
                .any(|f| !f.is_finite() || *f < 0. || f.is_subnormal())
        {
            return Err(error("invalid AC delta frequency grid"));
        }
        validate_workers(workers)?;
        let (bias, dc_residual, tree, pencil) = circuit.with_sweep_state(|c| {
            let bias = c.operating_point(None, None, backend)?;
            let pencil = Pencil::new(c, &bias, frequencies)?;
            let balance = c.dc_residual(0., &bias)?;
            Ok((bias, balance, StampTree::new(c, None), pencil))
        })?;
        let mut factors = Vec::with_capacity(frequencies.len());
        let (points, count) = pencil.cold(frequencies, workers, Some(&mut factors))?;
        let baseline = AcDeltaRun::certified(
            AcDeltaMode::ColdBaseline,
            0,
            count,
            &tree,
            &bias,
            &pencil,
            points,
        );
        Ok(Self {
            backend: backend.clone(),
            frequencies: frequencies.to_vec(),
            bias,
            dc_residual,
            tree,
            pencil,
            factors,
            baseline,
        })
    }

    pub fn baseline(&self) -> &AcDeltaRun {
        &self.baseline
    }

    /// Apply value edits to R, C, L and controlled conductances. A new deck
    /// excitation is allowed. All port drives share each Woodbury factor.
    /// An uncertifiable cold solution is an error.
    pub fn delta(&self, edited: &Circuit, workers: usize) -> Result<AcDeltaRun> {
        validate_workers(workers)?;
        let tree = StampTree::new(edited, Some(&self.tree));
        let changes = self.tree.diff(&tree);
        let rank = changes.as_ref().map_or(0, Vec::len);
        let reason = match changes {
            Err(reason) => reason,
            Ok(_) if rank > MAX_RANK => AcDeltaFallback::RankExceeded,
            Ok(changes) => match self.reuse(edited, workers, &tree, &changes)? {
                Ok(run) => return Ok(run),
                Err(reason) => reason,
            },
        };
        let (bias, pencil) = edited.with_sweep_state(|c| {
            let bias = c.operating_point(None, None, &self.backend)?;
            let pencil = Pencil::new(c, &bias, &self.frequencies)?;
            Ok((bias, pencil))
        })?;
        let (points, count) = pencil.cold(&self.frequencies, workers, None)?;
        Ok(AcDeltaRun::certified(
            AcDeltaMode::ColdFallback { reason },
            rank,
            count,
            &tree,
            &bias,
            &pencil,
            points,
        ))
    }

    fn reuse(
        &self,
        edited: &Circuit,
        workers: usize,
        tree: &StampTree,
        changes: &[Stamp],
    ) -> Result<Trial<AcDeltaRun>> {
        let pencil = edited.with_sweep_state(|c| {
            // Compare every full-strength DC row to the accepted baseline,
            // preserving the original Newton roundoff without a drift budget.
            // A voltage vector alone cannot restore stateful model history.
            if c.stateful()
                || c.has_discrete_switches()
                || !c
                    .dc_residual(0., &self.bias)
                    .is_ok_and(|r| r == self.dc_residual)
            {
                return Ok(None);
            }
            Pencil::new(c, &self.bias, &self.frequencies).map(Some)
        })?;
        let Some(pencil) = pencil else {
            return Ok(Err(AcDeltaFallback::OperatingPointChanged));
        };
        if !self.pencil.matches(&pencil, changes) {
            return Ok(Err(AcDeltaFallback::LinearizationChanged));
        }
        let same_drive = pencil.rhs == self.pencil.rhs;
        let attempts = BranchPool::map_sweep(
            self.frequencies.len(),
            workers,
            || Ok(()),
            |_, i| {
                let hz = self.frequencies[i];
                let cached = same_drive.then(|| self.baseline.points[i].x.as_slice());
                Ok(pencil.solve(hz, &pencil.at(i, hz), &self.factors[i], changes, cached))
            },
        )?;
        // Select the first failing frequency in grid order, never by race.
        Ok(attempts
            .into_iter()
            .collect::<Trial<Vec<_>>>()
            .map(|points| {
                AcDeltaRun::certified(
                    AcDeltaMode::WoodburyReuse,
                    changes.len(),
                    0,
                    tree,
                    &self.bias,
                    &pencil,
                    points,
                )
            }))
    }
}

fn validate_workers(workers: usize) -> Result<()> {
    if !(1..=super::lti::SWEEP_CHUNKS).contains(&workers) {
        return Err(error("AC delta requires 1..=20 workers"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AcScale, AcSweep, CircuitBuilder, Source};
    use AcDeltaFallback::*;

    const GRID: AcSweep = AcSweep {
        scale: AcScale::Lin,
        start: 0.,
        stop: 2e8,
        points: 9,
    };

    fn deterministic(a: &AcDeltaRun, b: &AcDeltaRun) {
        assert_eq!(a.mode, b.mode);
        assert_eq!(a.rank, b.rank);
        assert_eq!(a.full_factorizations, b.full_factorizations);
        assert_eq!(a.op_sha256, b.op_sha256);
        assert_eq!(a.stamp_root, b.stamp_root);
        assert_eq!(a.certificate_sha256.len(), 64);
        assert_eq!(a.certificate_sha256, b.certificate_sha256);
        assert_eq!(a.points.len(), b.points.len());
        let bits = |z: &Z| [z.re.to_bits(), z.im.to_bits()];
        for (u, v) in a.points.iter().zip(&b.points) {
            assert_eq!(u.frequency_hz.to_bits(), v.frequency_hz.to_bits());
            assert_eq!(u.residual.to_bits(), v.residual.to_bits());
            assert!(u.residual <= RESIDUAL_TOL);
            assert!(u.x.iter().map(bits).eq(v.x.iter().map(bits)));
            assert!(u
                .s
                .iter()
                .flatten()
                .map(bits)
                .eq(v.s.iter().flatten().map(bits)));
        }
    }

    fn parity(run: &AcDeltaRun, edited: &Circuit, grid: AcSweep, tol: f64) -> Result<f64> {
        let cold = edited.ac_sweep(&grid, &Backend::Sparse)?;
        assert_eq!(cold.len(), run.points.len());
        let mut worst = 0_f64;
        for (point, reference) in run.points.iter().zip(cold) {
            assert_eq!(point.frequency_hz, reference.frequency_hz);
            assert_eq!(point.x.len(), reference.x.len());
            assert!(point.residual <= RESIDUAL_TOL);
            for (row, (&x, y)) in point.x.iter().zip(reference.x).enumerate() {
                let err = (x - y).abs();
                assert!(err <= tol, "{} Hz row {row}: {err:e}", point.frequency_hz);
                worst = worst.max(err);
            }
        }
        Ok(worst)
    }

    // A doubly terminated, lossy LC ladder. Bridging capacitors couple
    // nonadjacent sections. All 64 voltages precede the 32 branch currents.
    fn filter(tuned: bool) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..64).map(|i| b.node(&format!("n{i}"))).collect();
        b.named_voltage("vin", nodes[0], GROUND, Source::Dc(0.), Z::new(0.8, -0.6))?;
        b.resistor(nodes[0], nodes[1], 50.);
        for i in 0..31 {
            let a = 1 + 2 * i;
            b.inductor(
                nodes[a],
                nodes[a + 1],
                if tuned && i == 9 { 7.8e-9 } else { 6.8e-9 },
            );
            b.resistor(nodes[a + 1], nodes[a + 2], 0.75);
            b.capacitor(nodes[a + 2], GROUND, 2.7e-12);
            if i < 28 {
                b.capacitor(
                    nodes[a],
                    nodes[a + 6],
                    if tuned && i == 16 { 0.35e-12 } else { 0.15e-12 },
                );
            }
        }
        b.capacitor(nodes[55], GROUND, if tuned { 1.4e-12 } else { 0.7e-12 });
        b.resistor(nodes[63], GROUND, if tuned { 56. } else { 50. });
        b.build()
    }

    #[test]
    fn coupled_rlc_64_nodes_60_frequencies() -> Result<()> {
        let grid = AcSweep {
            points: 60,
            start: 1e5,
            stop: 1.2e9,
            ..GRID
        };
        let frequencies = grid.frequencies()?;
        let original = filter(false)?;
        let edited = filter(true)?;
        let serial = AcDeltaCache::new(&original, &frequencies, 1, &Backend::Sparse)?;
        let parallel = AcDeltaCache::new(&original, &frequencies, 4, &Backend::Sparse)?;
        deterministic(serial.baseline(), parallel.baseline());
        let before = edited.sparse_calls();
        let run = serial.delta(&edited, 1)?;
        deterministic(&run, &parallel.delta(&edited, 4)?);
        assert_eq!(before, edited.sparse_calls());
        assert_eq!(run.mode, AcDeltaMode::WoodburyReuse);
        assert_eq!(run.rank, 4);
        assert_eq!(run.full_factorizations, 0);
        assert_eq!(run.points.len(), 60);
        assert!(run.points.iter().all(|p| p.x.len() == 96));
        assert_eq!(run.op_sha256, serial.baseline().op_sha256);
        assert_ne!(run.stamp_root, serial.baseline().stamp_root);
        assert!((run.points[0].x[63] - serial.baseline().points[0].x[63]).abs() > 0.01);
        let cold = AcDeltaCache::new(&edited, &frequencies, 4, &Backend::Sparse)?;
        assert_eq!(cold.baseline().full_factorizations, 60);
        assert_eq!(cold.baseline().stamp_root, run.stamp_root);
        let err = parity(&run, &edited, grid, 1e-12)?;
        let eta = run.points.iter().map(|p| p.residual).fold(0., f64::max);
        println!("64-node RLC, 60 points, rank {}, LU {} vs {}, max absolute error {err:e}, max residual {eta:e}",
            run.rank, run.full_factorizations, cold.baseline().full_factorizations);
        Ok(())
    }

    fn fallback(
        cache: &AcDeltaCache,
        edited: &Circuit,
        reason: AcDeltaFallback,
    ) -> Result<AcDeltaRun> {
        let run = cache.delta(edited, 1)?;
        assert_eq!(run.mode, AcDeltaMode::ColdFallback { reason });
        assert_eq!(run.full_factorizations, GRID.points as u64);
        deterministic(&run, &cache.delta(edited, 4)?);
        let err = parity(&run, edited, GRID, 1e-13)?;
        println!(
            "{reason:?}, {} cold LU, max absolute error {err:e}",
            run.full_factorizations
        );
        Ok(run)
    }

    fn diode(r: f64, cap: f64) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let input = b.node("drive");
        let out = b.node("junction");
        b.named_voltage("vin", input, GROUND, Source::Dc(0.85), ONE)?;
        b.resistor(input, out, r);
        b.diode(out, GROUND, 1e-12, 0.026);
        b.capacitor(out, GROUND, cap);
        b.build()
    }

    #[test]
    fn diode_bias_shift_relinearizes_and_preserves_baseline() -> Result<()> {
        let original = diode(1000., 1e-11)?;
        let cache = AcDeltaCache::new(&original, &GRID.frequencies()?, 4, &Backend::Sparse)?;
        let shifted = fallback(&cache, &diode(3300., 1e-11)?, OperatingPointChanged)?;
        assert_ne!(cache.baseline().op_sha256, shifted.op_sha256);
        assert!((shifted.points[0].x[1] - cache.baseline().points[0].x[1]).abs() > 1e-3);
        let tuned = diode(1000., 2e-11)?;
        let run = cache.delta(&tuned, 4)?;
        assert_eq!(run.mode, AcDeltaMode::WoodburyReuse);
        assert_eq!(run.rank, 1);
        assert_eq!(run.full_factorizations, 0);
        parity(&run, &tuned, GRID, 1e-13)?;
        let (db, degrees) = run.points[8].bode((Node(1), GROUND), (Node(0), GROUND))?;
        assert!(db < 0. && degrees < 0.);
        Ok(())
    }

    #[test]
    fn delayed_matching_network_uses_live_phase_and_excitation() -> Result<()> {
        let line = |load, td, drive| {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let mid = b.node("mid");
            let z = b.node("z");
            b.named_current("stim", GROUND, a, Source::Dc(0.), drive)?;
            b.resistor(a, GROUND, 50.);
            b.tline(crate::Tline {
                p1: a,
                n1: GROUND,
                p2: mid,
                n2: GROUND,
                z0: 50.,
                td,
            })?;
            let model = crate::passive::PassiveModel::from_modes(
                vec![1e-9, 2e-9],
                vec![0., 0.8, 0.8, 0.],
                vec![],
            )?;
            b.passive_channel(&[mid, z], 50., model.into())?;
            b.resistor(z, GROUND, load);
            b.build()
        };
        let base = line(50., 2e-9, ONE * 0.01)?;
        let cache = AcDeltaCache::new(&base, &GRID.frequencies()?, 1, &Backend::Sparse)?;
        let tuned = line(60., 2e-9, Z::new(0.01, 0.02))?;
        let run = cache.delta(&tuned, 4)?;
        assert_eq!(run.mode, AcDeltaMode::WoodburyReuse);
        assert_eq!(run.rank, 1);
        parity(&run, &tuned, GRID, 1e-13)?;
        fallback(&cache, &line(50., 3e-9, ONE * 0.01)?, LinearizationChanged)?;
        Ok(())
    }

    #[test]
    fn parallel_elements_have_independent_merkle_leaves() -> Result<()> {
        let pair = |resistances| {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.named_current("in", GROUND, p, Source::Dc(0.), ONE * 0.01)?;
            for r in resistances {
                b.resistor(p, GROUND, r);
            }
            b.build()
        };
        let original = pair([100., 200.])?;
        let cache = AcDeltaCache::new(&original, &GRID.frequencies()?, 1, &Backend::Sparse)?;
        let hit = cache.delta(&original, 4)?;
        assert_eq!(hit.rank, 0);
        assert_eq!(hit.stamp_root, cache.baseline().stamp_root);
        let swapped = pair([200., 100.])?;
        let run = cache.delta(&swapped, 4)?;
        assert_eq!(run.mode, AcDeltaMode::WoodburyReuse);
        assert_eq!(run.rank, 2);
        assert_ne!(run.stamp_root, hit.stamp_root);
        assert_ne!(run.certificate_sha256, hit.certificate_sha256);
        parity(&run, &swapped, GRID, 1e-13)?;
        fallback(&cache, &diode(1000., 1e-11)?, LayoutChanged)?;
        Ok(())
    }

    #[test]
    fn residual_uses_row_sums_and_both_quadratures() {
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 1, 3],
            row_idx: vec![0, 0, 1],
        };
        let j = Z::new(0., 1.);
        let y = [ONE * 2., j * 3., j * -1.];
        let x = [ONE, j];
        // Yx = (-1, 1), ||Y||∞ = 5. Only the last row has an error.
        let check = |e| residual(&pattern, &y, &x, &[ONE * -1., Z::new(1., e)]);
        assert_eq!(check(5e-12), Some(5e-12 / 6.));
        assert_eq!(check(7e-12), None);
        assert_eq!(check(f64::NAN), None);
        assert_eq!(check(f64::INFINITY), None);
        assert_eq!(
            residual(&pattern, &y, &[Z::default(); 2], &[Z::default(); 2]),
            Some(0.)
        );
    }

    #[test]
    fn rank_limit_and_nearly_cancelled_shunt() -> Result<()> {
        let shunts = |n: usize| {
            let mut b = CircuitBuilder::new();
            for i in 0..33 {
                let p = b.node(&format!("p{i}"));
                b.named_current(
                    &format!("i{i}"),
                    GROUND,
                    p,
                    Source::Dc(0.),
                    Z::new(0., 1e-3),
                )?;
                b.resistor(p, GROUND, if i < n { 75. } else { 50. });
                b.capacitor(p, GROUND, 10e-12);
            }
            b.build()
        };
        let cache = AcDeltaCache::new(&shunts(0)?, &GRID.frequencies()?, 1, &Backend::Sparse)?;
        let changed = shunts(32)?;
        let run = cache.delta(&changed, 4)?;
        assert_eq!(run.mode, AcDeltaMode::WoodburyReuse);
        assert_eq!(run.rank, MAX_RANK);
        parity(&run, &changed, GRID, 1e-13)?;
        assert_eq!(fallback(&cache, &shunts(33)?, RankExceeded)?.rank, 33);

        // Only the DC point loses the pivot. Discard the whole trial.
        let shunt = |r| {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.named_current("i", GROUND, p, Source::Dc(0.), Z::new(1e-14, 0.))?;
            b.resistor(p, GROUND, r);
            b.capacitor(p, GROUND, 1e-9);
            b.build()
        };
        let cache = AcDeltaCache::new(&shunt(1.)?, &GRID.frequencies()?, 1, &Backend::Sparse)?;
        fallback(&cache, &shunt(1e14)?, IllConditioned)?;
        Ok(())
    }

    #[test]
    fn rf_ports_share_nonsymmetric_update_and_certify_each_drive() -> Result<()> {
        let network = |gm: f64| {
            let mut b = CircuitBuilder::new();
            let p = b.node("in");
            let q = b.node("out");
            let r = b.node("return");
            b.rf_port(p, GROUND, 50., 0.)?;
            b.rf_port(q, r, 75., 0.)?;
            b.resistor(r, GROUND, 13.);
            b.resistor(p, q, 20.);
            b.capacitor(q, GROUND, 12e-12);
            b.vccs(q, r, p, GROUND, gm);
            b.build()
        };
        let freqs = GRID.frequencies()?;
        let mut cache = AcDeltaCache::new(&network(0.002)?, &freqs, 1, &Backend::Sparse)?;
        let edited = network(0.007)?;
        let run = cache.delta(&edited, 4)?;
        deterministic(&run, &cache.delta(&edited, 1)?);
        assert_eq!(run.mode, AcDeltaMode::WoodburyReuse);
        assert_eq!(run.rank, 1);
        assert_eq!(run.full_factorizations, 0);
        let cold = edited.two_port_sweep(&freqs, 1, false, &Backend::Sparse)?;
        for (p, (reference, _)) in run.points.iter().zip(&cold) {
            assert_eq!(p.s.len(), 2);
            for (&x, &y) in p.s.iter().flatten().zip(reference.s.iter().flatten()) {
                assert!((x - y).abs() <= 1e-13);
            }
        }
        // Deliberately give two points stale factors. The deck RHS is zero,
        // so only checking the full RF drives can detect the mismatch.
        cache.factors.swap(2, 7);
        let rejected = cache.delta(&edited, 4)?;
        assert_eq!(
            rejected.mode,
            AcDeltaMode::ColdFallback {
                reason: ResidualExceeded
            }
        );
        assert_eq!(rejected.full_factorizations, freqs.len() as u64);
        deterministic(&rejected, &cache.delta(&edited, 1)?);
        for (p, (reference, _)) in rejected.points.iter().zip(cold) {
            for (&x, &y) in p.s.iter().flatten().zip(reference.s.iter().flatten()) {
                assert!((x - y).abs() <= 1e-13);
            }
        }
        Ok(())
    }
}
