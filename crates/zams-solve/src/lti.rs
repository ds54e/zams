//! Small-signal analyses share the same frozen complex MNA matrix.
use super::reduced::rom_export::RcRom;
use super::{terminal_bias, AcPoint, Analysis, Circuit, Node, GROUND};
use crate::complex::ComplexSum;
use crate::detmath;
use crate::linear::complex_ldl::{ComplexLdlWorkspace, ComplexSymPlan};
use crate::linear::noise_stream::{NoiseStreamPlan, SWEEP_CHUNKS as NS_SWEEP_CHUNKS};
use crate::linear::{parallel, two_sum, Backend, Csc, Matrix};
use crate::passive::Channel;
use crate::sparse_lu::{ComplexGpLu, CscPattern, NoiseAdjointScratch, SparseLuBackend};
use crate::{error, Complex64 as Z, PowerLaw, Result};

use std::sync::Arc;
use zams_lin::linear::two_prod_err;

#[path = "lti/margins.rs"]
mod margins;
#[path = "port.rs"]
mod port;
pub use port::PortPoint;
#[path = "pole_zero.rs"]
mod pole_zero;
pub use pole_zero::PoleZero;

type GroupKeys<'a> = dyn FnMut(&[Arc<str>]) -> std::result::Result<Vec<String>, String> + 'a;
struct NoiseGroups {
    names: Vec<Arc<str>>,
    slot: Vec<usize>,
}
impl NoiseGroups {
    fn new(keys: Vec<String>) -> Self {
        let mut map = std::collections::BTreeMap::new();
        for key in &keys {
            map.insert(key, 0);
        }
        let names = map
            .iter_mut()
            .enumerate()
            .map(|(i, (key, index))| {
                *index = i;
                Arc::from(key.as_str())
            })
            .collect();
        let slot = keys.iter().map(|key| map[key]).collect();
        Self { names, slot }
    }
}
pub(super) struct BiasNoise {
    pub(super) p: Node,
    pub(super) n: Node,
    white: f64,
    flicker: PowerLaw,
}

impl BiasNoise {
    pub(super) fn density(&self, hz: f64) -> Result<f64> {
        // Even a zero-power law validates hz. Keep the addition for signed zero.
        if self.flicker.pwr == 0. && hz.is_finite() && hz > 0. {
            return Ok(self.white + 0.);
        }
        Ok(self.white + self.flicker.density(hz)?)
    }
}

pub(super) const SWEEP_CHUNKS: usize = 20;
/// Most memory one LDLᵀ sweep may hold in solutions awaiting projection.
const LDL_SWEEP_BUFFER_BYTES: usize = 256 << 20;
/// The LDLᵀ sweep has no pivot search. It must not amplify rounding errors
/// more than the threshold pivoting of the LU that it replaces. A source or
/// inductor row next to a weakly loaded node is the usual reason to decline.
const LDL_SWEEP_MAX_MULTIPLIER: f64 = 1. / crate::policy::LU_PIVOT_TOL;
// Keep the local SWEEP_CHUNKS in lockstep with the shared noise_stream leaf
// so a NoiseStreamPlan built here partitions frequencies the same way the
// inner `FrequencySweep::run` schedules its lanes.
const _: () = assert!(SWEEP_CHUNKS == NS_SWEEP_CHUNKS);

/// Which complex factor the symmetry of a circuit's AC Jacobian admits.
/// A sweep still uses LU for small systems and unstable pivots.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AcDispatchKind {
    /// Non-conjugate complex-symmetric LDLᵀ (`linear::complex_ldl`).
    Ldl,
    /// General pivoted complex LU (`sparse_lu::ComplexGpLu`).
    Lu,
}

const ONE: Z = Z::new(1., 0.);

#[derive(Clone, Copy, Debug)]
pub struct NoisePoint {
    pub frequency_hz: f64,
    /// One-sided voltage power spectral density, V²/Hz.
    pub output_psd: f64,
    /// Referred to a unit phasor of the selected independent source.
    pub input_psd: f64,
}
/// Largest independent source contributions to this frequency's output PSD.
#[derive(Debug)]
pub struct RankedNoisePoint {
    pub point: NoisePoint,
    /// (source label, V²/Hz), largest first. Equal powers retain assembly order.
    pub contributors: Vec<(Arc<str>, f64)>,
}
#[derive(Clone, Copy, Debug)]
pub struct StabilityPoint {
    pub frequency_hz: f64,
    /// Complex loop gain in the negative-feedback sign convention.
    pub return_ratio: Z,
}

impl StabilityPoint {
    // S = sum(Y) for the opened two-port. Voltage injection gives Vp, Vn,
    // Iv. The shorted current injections give Ib_p, Ib_n and common voltage.
    // Reconstruct (Y12 + Y21)/(Y11 + Y22) without dividing by a port gain.
    pub(crate) fn tian_ratio(voltage: [Z; 3], current: [Z; 3]) -> Z {
        Self::tian_parts(voltage, current).0
    }

    pub(super) fn tian_parts([vp, vn, iv]: [Z; 3], [ib_p, ib_n, vshort]: [Z; 3]) -> (Z, Z) {
        let twice_det = (iv * -1.) * vshort * 2.; // 2 det(Y)/S²
        let diagonal = ib_n * vn + ib_p * vp + twice_det;
        let cross = vp * ib_n * -1. - vn * ib_p - twice_det;
        (cross / diagonal, diagonal)
    }
}

/// Unit excitations for a differential voltage readout.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum XfSource {
    /// One volt in the independent voltage source's positive direction (gain in V/V).
    Voltage(String),
    /// One ampere from the source's positive to negative terminal (gain in V/A).
    Current(String),
    /// One volt open circuit at the RF port's reference impedance (gain in V/V).
    /// The index is the one returned by `CircuitBuilder::rf_port`.
    RfPort(usize),
}

impl XfSource {
    fn index(&self, sources: &[Self]) -> Result<usize> {
        sources
            .iter()
            .position(|s| match (s, self) {
                (Self::Voltage(a), Self::Voltage(b)) | (Self::Current(a), Self::Current(b)) => {
                    a.eq_ignore_ascii_case(b)
                }
                _ => s == self,
            })
            .ok_or_else(|| error(format!("unknown XF source {self:?}")))
    }
}

#[derive(Debug)]
pub struct XfTable {
    /// Named independent sources in lexical order, then RF ports in registration order.
    pub sources: Vec<XfSource>,
    /// One row per frequency in the caller's order.
    pub points: Vec<XfPoint>,
}

#[derive(Debug)]
pub struct XfPoint {
    pub frequency_hz: f64,
    /// Complex output phasor per unit excitation, in `XfTable::sources` order.
    pub gains: Vec<Z>,
}

pub(crate) struct XfDrive {
    rows: (Node, Node),
    scale: f64,
}

impl XfDrive {
    pub(super) fn project_noise(&self, h: &[ComplexSum]) -> Z {
        noise_weight(h, self.rows.0).difference(noise_weight(h, self.rows.1)) * self.scale
    }

    pub(crate) fn project_parts(&self, re: &[f64], im: &[f64]) -> Z {
        let at = |n: Node| {
            if n == GROUND {
                Z::default()
            } else {
                Z::new(re[n.0], im[n.0])
            }
        };
        (at(self.rows.0) - at(self.rows.1)) * self.scale
    }

    pub(crate) fn project(&self, x: &[Z]) -> Z {
        (value(x, self.rows.0) - value(x, self.rows.1)) * self.scale
    }
}

struct DelayStamp {
    delay: f64,
    slots: Vec<(usize, f64)>,
    // BJT transport is already in G. Propagation stamps are purely additive.
    in_static_jacobian: bool,
}

impl DelayStamp {
    fn apply(&self, hz: f64, values: &mut [Z]) {
        let (sin, cos) = detmath::sin_cos(-(hz * self.delay) * std::f64::consts::TAU);
        let phase = Z::new(
            if self.in_static_jacobian {
                cos - 1.
            } else {
                cos
            },
            sin,
        );
        for &(k, g) in &self.slots {
            values[k] += phase * g;
        }
    }
}

pub struct FeedbackBias {
    pub x: Vec<f64>,
    pub pinned: Vec<bool>,
}

/// Independent DC and small-signal linearizations at the same settled bias.
/// All indices are in the original MNA order, before factor permutations.
pub struct OperatingPointJacobian {
    bias: Vec<f64>,
    dc: (crate::linear::Matrix, crate::linear::Matrix),
    ac: FrozenMatrix,
}

impl Circuit {
    /// Inspect a cold operating point at time zero. Use a private numerical
    /// generation so even a failed inspection leaves the caller's switches,
    /// native history, convergence trace and attached DC cache alone.
    pub fn inspect_operating_point(&self, backend: &Backend) -> Result<OperatingPointJacobian> {
        let mut worker = self.clone();
        worker.doctor = None;
        worker.observations = Default::default();
        worker.invalidate_caches()?;
        let bias = worker.operating_point(None, None, backend)?;
        let ac = FrozenMatrix::new(&worker, &bias)?;
        let dc = worker.jacobians(0., &bias)?;
        Ok(OperatingPointJacobian { bias, dc, ac })
    }
}

impl OperatingPointJacobian {
    pub fn bias(&self) -> &[f64] {
        &self.bias
    }

    /// Residual and charge derivatives evaluated with the DC device laws.
    pub fn dc_jacobians(&self) -> (&crate::linear::Matrix, &crate::linear::Matrix) {
        (&self.dc.0, &self.dc.1)
    }

    /// CSC pattern and aligned G and C slots for G + jωC. Delays,
    /// scattering and DC-only chords require additional frequency stamps.
    pub fn ac_pencil(&self) -> Option<(&CscPattern, &[f64], &[f64])> {
        let m = &self.ac;
        if !m.line_delays.is_empty() || !m.channels.is_empty() || !m.dc_chords.is_empty() {
            return None;
        }
        Some((&m.pattern, &m.conductance, &m.capacitance))
    }

    /// Apply the sweep's exact symmetry checks and build a separate plan.
    pub fn complex_sym_plan(&self) -> Option<Arc<ComplexSymPlan>> {
        self.ac.complex_sym_plan()
    }
}

// A byte per CSC entry is enough for circuits with repeated extracted
// capacitances. Key by the entire word to keep signs of zero distinct.
struct TailIndex {
    slots: Vec<u8>,
    caps: Vec<f64>,
}

impl TailIndex {
    fn new(capacitance: &[f64], active: &[usize]) -> Option<Self> {
        if active.len() < 512 {
            return None;
        }
        let mut slots = vec![0; capacitance.len()];
        let mut caps = vec![0.];
        let mut index = std::collections::BTreeMap::new();
        for &k in active {
            let c = capacitance[k];
            let slot = index.entry(c.to_bits()).or_insert_with(|| {
                caps.push(c);
                caps.len() - 1
            });
            slots[k] = u8::try_from(*slot).ok()?;
        }
        Some(Self { slots, caps })
    }
}

pub(super) struct FrozenMatrix {
    symbolic: crate::sparse_lu::ComplexSymbolicCache,
    pattern: CscPattern,
    current_rows: Vec<bool>,
    conductance: Vec<f64>,
    capacitance: Vec<f64>,
    cap_entries: Vec<usize>,
    tail_index: std::sync::OnceLock<Option<TailIndex>>,
    channels: std::sync::Arc<[Channel]>,
    channel_slots: Vec<Vec<usize>>,
    dc_chords: Vec<(usize, f64)>,
    line_delays: Vec<DelayStamp>,
}

// Merge the CSC columns with the sorted charge rows. Each cursor moves
// forward only, even when the two sparsity patterns differ.
fn align_capacitance(pattern: &CscPattern, c: &crate::linear::Matrix) -> (Vec<f64>, Vec<usize>) {
    let mut rows: Vec<_> = (0..pattern.n).map(|i| c.row(i)).collect();
    let mut values = vec![0.; pattern.row_idx.len()];
    let mut cap_entries = Vec::new();
    for (j, col) in pattern.col_ptr.windows(2).enumerate() {
        for k in col[0]..col[1] {
            let row = &mut rows[pattern.row_idx[k]];
            while let Some((&(column, value), rest)) = row.split_first() {
                if column > j {
                    break;
                }
                *row = rest;
                if column == j {
                    values[k] = value;
                    // Explicit -0 must still take part in both multiplications.
                    if value.to_bits() != 0 {
                        cap_entries.push(k);
                    }
                    break;
                }
            }
        }
    }
    (values, cap_entries)
}

impl FrozenMatrix {
    // Compare both sparse supports, including live IR entries outside the
    // frozen pattern. Frequency-dependent overlays require their own laws.
    pub(super) fn matches_dae(&self, a: &crate::dae_ir::Assembly) -> bool {
        use crate::dae_ir::Entry;
        if !a.unlimited_ac(self.pattern.n)
            || !self.line_delays.is_empty()
            || !self.channels.is_empty()
            || !self.dc_chords.is_empty()
        {
            return false;
        }
        let mut live = 0;
        for &(key, value) in a.entries() {
            let (i, j, values) = match key {
                Entry::J(i, j) => (i, j, &self.conductance),
                Entry::C(i, j) => (i, j, &self.capacitance),
                _ => continue,
            };
            if value != 0. {
                let col = self.pattern.column(j);
                let Ok(k) = self.pattern.row_idx[col.clone()].binary_search(&i) else {
                    return false;
                };
                if values[col.start + k] != value {
                    return false;
                }
                live += 1;
            }
        }
        live == self
            .conductance
            .iter()
            .chain(&self.capacitance)
            .filter(|&&v| v != 0.)
            .count()
    }

    fn new(circuit: &Circuit, bias: &[f64]) -> Result<Self> {
        Self::at(circuit, 0., bias)
    }

    // Linearize at an arbitrary instant and state, e.g. a frozen transient
    // snapshot. `new` is exactly `at(circuit, 0., bias)`.
    fn at(circuit: &Circuit, t: f64, bias: &[f64]) -> Result<Self> {
        Self::freeze(circuit, t, bias, Analysis::Ac, None, false, |_, _, _| {})
    }

    // The PZ pencil and its independent XF check must use the same rational model.
    fn at_with(
        circuit: &Circuit,
        t: f64,
        bias: &[f64],
        prepare: impl FnOnce(&mut Matrix, &mut Matrix, &[super::PreparedDevice]),
    ) -> Result<Self> {
        Self::freeze(circuit, t, bias, Analysis::Ac, None, true, prepare)
    }

    fn freeze(
        circuit: &Circuit,
        t: f64,
        bias: &[f64],
        analysis: Analysis,
        mesh: Option<&super::star_mesh::Mesh>,
        rational_phase: bool,
        prepare: impl FnOnce(&mut Matrix, &mut Matrix, &[super::PreparedDevice]),
    ) -> Result<Self> {
        let mut ac_delays = Vec::new();
        let (g, c) = circuit.bias_jacobians_with(
            t,
            bias,
            analysis,
            None,
            circuit.core.osdi_absdelay.then_some(&mut ac_delays),
            |g, c, devices| {
                if rational_phase {
                    for bjt in &circuit.core.bjts {
                        let Some([y, z]) = bjt.phase_rows() else {
                            continue;
                        };
                        let td = bjt.excess_delay();
                        // AC starts with identity state rows. Drive y+z by
                        // (gm+go)*Vbe, with z=s*td*y and s*td*z/3 in row y.
                        let local = terminal_bias(bjt.as_ref(), bias);
                        let terms = bjt.excess_stamp(&local);
                        let [(collector, _, _), (_, _, _), (emitter, _, _), _] = terms;
                        for (row, col, gain) in terms {
                            super::stamp(g, circuit.residual_row(row), col, -gain);
                        }
                        for (_, col, gain) in &terms[..2] {
                            super::stamp(g, y, *col, -*gain);
                        }
                        super::stamp(g, circuit.residual_row(collector), y, 1.);
                        super::stamp(g, circuit.residual_row(emitter), y, -1.);
                        g.add(y.0, z.0, 1.);
                        c.add(y.0, z.0, td / 3.);
                        c.add(z.0, y.0, -td);
                    }
                }
                prepare(g, c, devices);
            },
        )?;
        let (g, c) = match mesh {
            Some(m) => m.pencil(&g, &c),
            None => (g, c),
        };
        let local = |i: usize| mesh.map_or(i, |m| m.local[i]);
        let csc = Csc::from(&g);
        let pattern = CscPattern {
            n: g.dim(),
            col_ptr: csc.offsets,
            row_idx: csc.row_indices,
        };
        let (capacitance, cap_entries) = align_capacitance(&pattern, &c);
        let mut conductance = csc.values;
        // The AC Jacobian contains the instantaneous branch law. Stamp the
        // opposite port at each frequency using the exact propagation phase.
        let mut line_delays = Vec::new();
        let mut add_delay =
            |delay, stamp: &[(Node, Node, f64)], in_static_jacobian| -> Result<()> {
                let mut slots = Vec::new();
                for &(row, col, g) in stamp {
                    if row == GROUND || col == GROUND {
                        continue;
                    }
                    let col = local(col.0);
                    let range = pattern.col_ptr[col]..pattern.col_ptr[col + 1];
                    let k = range.start
                        + pattern.row_idx[range]
                            .binary_search(&local(row.0))
                            .map_err(|_| error("missing propagation AC slot"))?;
                    slots.push((k, g));
                }
                line_delays.push(DelayStamp {
                    delay,
                    slots,
                    in_static_jacobian,
                });
                Ok(())
            };
        circuit
            .core
            .for_each_delay_stamp(&mut |td, stamp: &[(Node, Node, f64)]| {
                add_delay(td, stamp, false)
            })?;
        for (z, y, td) in ac_delays {
            add_delay(td, &[(Node(z), Node(y), -1.)], false)?;
        }
        for bjt in &circuit.core.bjts {
            if !rational_phase && bjt.excess_delay() != 0. {
                let local = terminal_bias(bjt.as_ref(), bias);
                let mut stamp = bjt.excess_stamp(&local);
                for (row, _, _) in &mut stamp {
                    *row = circuit.residual_row(*row);
                }
                add_delay(bjt.excess_delay(), &stamp, true)?;
            }
        }
        let mut dc_chords = Vec::new();
        // At zero frequency the two wave rows on a chord both reduce to
        // -Z0 (I1 + I2) = 0 once the tree enforces V1 = V2. Dropping the
        // first -Z0 diagonal pins both currents, independently of Z0.
        let core = &circuit.core;
        let inductors = core.dc_chords.iter().map(|&i| (i, -1.));
        let lines = core
            .tlines
            .iter()
            .filter(|line| line.dc_chord)
            .map(|line| (line.currents[0], 0.));
        for (Node(i), diagonal) in inductors.chain(lines) {
            let i = local(i);
            let range = pattern.col_ptr[i]..pattern.col_ptr[i + 1];
            let slot = range.start
                + pattern.row_idx[range]
                    .binary_search(&i)
                    .map_err(|_| error("missing DC chord slot"))?;
            dc_chords.push((slot, diagonal));
        }
        let mut channel_slots = Vec::new();
        for channel in circuit.channels.iter() {
            let mut slots = Vec::new();
            let dc = channel.dc_gain();
            for i in channel.waves.iter() {
                for j in channel.waves.iter() {
                    let j = local(j.0);
                    let col = pattern.col_ptr[j]..pattern.col_ptr[j + 1];
                    let pos = col.start
                        + pattern.row_idx[col]
                            .binary_search(&local(i.0))
                            .map_err(|_| error("missing scattering AC slot"))?;
                    conductance[pos] -= dc[slots.len()];
                    slots.push(pos);
                }
            }
            channel_slots.push(slots);
        }
        Ok(Self {
            symbolic: Default::default(),
            pattern,
            current_rows: match mesh {
                Some(m) => m.restrict(&circuit.core.current_rows),
                None => circuit.core.current_rows.clone(),
            },
            conductance,
            capacitance,
            cap_entries,
            tail_index: Default::default(),
            channels: circuit.channels.clone(),
            channel_slots,
            dc_chords,
            line_delays,
        })
    }

    fn noise_tails(&self, hz: f64) -> impl ExactSizeIterator<Item = Z> + '_ {
        let index = self
            .tail_index
            .get_or_init(|| TailIndex::new(&self.capacitance, &self.cap_entries));
        let tail = move |c| crate::complex::product_tail(c, hz, std::f64::consts::TAU);
        let mut tails = [0.; 256];
        if let Some(table) = index {
            for (dst, &c) in tails.iter_mut().zip(&table.caps).skip(1) {
                *dst = tail(c);
            }
        }
        self.capacitance.iter().enumerate().map(move |(k, &c)| {
            let low = match index {
                Some(table) => tails[usize::from(table.slots[k])],
                None if c.to_bits() != 0 => tail(c),
                None => 0.,
            };
            Z::new(0., low)
        })
    }

    /// True when this frozen matrix is a candidate for the non-conjugate
    /// complex-symmetric LDLᵀ fast path: structurally symmetric MNA pattern,
    /// numerically symmetric `G` and `C`, and no asymmetric overlays
    /// (channel scattering, transmission-line delays, DC inductor chords).
    /// Returning `false` here steers the outer solver to the general complex
    /// LU so an active transconductance never mis-dispatches.
    pub(super) fn is_complex_symmetric_candidate(&self) -> bool {
        if !self.channel_slots.iter().all(|s| s.is_empty())
            || !self.line_delays.is_empty()
            || !self.dc_chords.is_empty()
        {
            return false;
        }
        let n = self.pattern.n;
        let col_ptr = &self.pattern.col_ptr;
        let row_idx = &self.pattern.row_idx;
        // Numeric symmetry: for each (row=i, col=j) look up (row=j, col=i)
        // and verify the stamp values match exactly in both `G` and `C`.
        for j in 0..n {
            for k in col_ptr[j]..col_ptr[j + 1] {
                let i = row_idx[k];
                if i == j {
                    continue;
                }
                let mirror = col_ptr[i]..col_ptr[i + 1];
                let Ok(off) = row_idx[mirror.clone()].binary_search(&j) else {
                    return false;
                };
                let k2 = mirror.start + off;
                if self.conductance[k] != self.conductance[k2]
                    || self.capacitance[k] != self.capacitance[k2]
                {
                    return false;
                }
            }
        }
        true
    }

    /// Build the one-shot complex-symmetric symbolic plan reused across
    /// every frequency of a sweep. Returns `None` when the pattern is
    /// rejected — the caller must fall back to unsymmetric complex LU.
    pub(super) fn complex_sym_plan(&self) -> Option<Arc<ComplexSymPlan>> {
        if !self.is_complex_symmetric_candidate() {
            return None;
        }
        // Eliminating a rail first can turn its loads into a clique. Budget
        // strict L against all input CSC slots, including both triangles.
        let a = &self.pattern;
        let cap = a.row_idx.len().saturating_mul(8).max(4096);
        ComplexSymPlan::build_with_branches(a.n, &a.col_ptr, &a.row_idx, &self.current_rows, cap)
            .ok()
    }

    /// Fail-closed factor + solve of `A(hz) · x = rhs` via
    /// non-conjugate complex symmetric LDLᵀ. Returns `Ok(None)` when the
    /// symmetric path is not applicable or hit a singular / non-finite
    /// pivot so the caller can retry with the general complex LU; the
    /// numeric contract matches `ComplexGpLu` to within `< 1e-13`.
    pub(super) fn try_symmetric_complex_solve(&self, hz: f64, rhs: &[Z]) -> Result<Option<Vec<Z>>> {
        if !hz.is_finite() || hz < 0. {
            return Err(error("frequency must be finite and nonnegative"));
        }
        if rhs.len() != self.pattern.n {
            return Err(error("rhs length mismatch for complex symmetric solve"));
        }
        let Some(plan) = self.complex_sym_plan() else {
            return Ok(None);
        };
        let omega = hz * std::f64::consts::TAU;
        let values: Vec<Z> = self
            .conductance
            .iter()
            .zip(&self.capacitance)
            .map(|(&g, &c)| Z::new(g, c * omega))
            .collect();
        let mut ws = ComplexLdlWorkspace::new(&plan);
        let mut x = vec![Z::default(); rhs.len()];
        let zero_rails = self.zero_ac_rails(rhs);
        Ok(self
            .solve_ldl(&plan, &mut ws, &values, rhs, &zero_rails, &mut x)
            .then_some(x))
    }

    // A grounded, unexcited ideal source imposes exactly ±V = 0 across
    // the sweep. Symmetry lets us inspect the column for that equation.
    // Check G and C separately so a winding never qualifies at low frequency.
    fn zero_ac_rails(&self, rhs: &[Z]) -> Vec<usize> {
        let mut rails = Vec::new();
        for (j, &current) in self.current_rows.iter().enumerate() {
            if !current || rhs[j] != Z::default() {
                continue;
            }
            let mut entries = (self.pattern.col_ptr[j]..self.pattern.col_ptr[j + 1])
                .filter(|&k| self.conductance[k] != 0. || self.capacitance[k] != 0.);
            if let (Some(k), None) = (entries.next(), entries.next()) {
                let rail = self.pattern.row_idx[k];
                if !self.current_rows[rail]
                    && self.capacitance[k] == 0.
                    && self.conductance[k].abs() == 1.
                {
                    rails.push(rail);
                }
            }
        }
        rails
    }

    fn solve_ldl(
        &self,
        plan: &Arc<ComplexSymPlan>,
        ws: &mut ComplexLdlWorkspace,
        values: &[Z],
        rhs: &[Z],
        zero_rails: &[usize],
        x: &mut [Z],
    ) -> bool {
        x.copy_from_slice(rhs);
        if !(plan.factor_into(values, ws).is_ok()
            && ws.max_multiplier() <= LDL_SWEEP_MAX_MULTIPLIER
            && plan.apply_into(ws, x).is_ok()
            && x.iter().all(|v| v.is_finite()))
        {
            return false;
        }
        // Even roundoff gives ±V = 0 unit relative error. Restore that
        // exact constraint, then certify every original equation including KCL.
        for &rail in zero_rails {
            x[rail] = Z::default();
        }
        certified_residual(&self.pattern, values, x, rhs, false).is_ok_and(|error| error <= 1e-12)
    }

    // Plain transpose contraction with the very same C used to factor G+jωC.
    pub(super) fn charge_product(&self, lambda: &[Z], x: &[Z]) -> Z {
        let mut sum = Z::default();
        for (col, &v) in self.pattern.col_ptr.windows(2).zip(x) {
            for k in col[0]..col[1] {
                sum += lambda[self.pattern.row_idx[k]] * (v * self.capacitance[k]);
            }
        }
        sum
    }

    fn lane(&self, lu: ComplexGpLu) -> SweepLane {
        SweepLane {
            lu,
            work: vec![Z::default(); self.pattern.n],
            values: vec![Z::default(); self.conductance.len()],
            scattering: Vec::with_capacity(self.channels.len()),
        }
    }

    fn factor_at(&self, lane: &mut SweepLane, hz: f64) -> Result<()> {
        let SweepLane {
            lu,
            values,
            scattering,
            ..
        } = lane;
        self.stamp_at(hz, values, scattering)?;
        lu.factor_frequency(values)
            .map_err(|e| error(format!("AC at {hz} Hz: {e}")))
    }

    fn stamp_at(&self, hz: f64, values: &mut [Z], scattering: &mut Vec<Vec<Z>>) -> Result<()> {
        if !hz.is_finite() || hz < 0. {
            return Err(error("frequency must be finite and nonnegative"));
        }
        // G and C were merged in CSC order at freeze time. Restore even
        // structural zeros (including at -0 Hz) before adding overlays.
        // LU rounds C*f before multiplying by tau, unlike symmetric LDLᵀ.
        for ((v, &g), &c) in values
            .iter_mut()
            .zip(&self.conductance)
            .zip(&self.capacitance)
        {
            *v = Z::new(g, (c * hz) * std::f64::consts::TAU);
        }
        if hz == 0. {
            for &(k, diagonal) in &self.dc_chords {
                values[k].re = diagonal;
            }
        }
        for delay in &self.line_delays {
            delay.apply(hz, values);
        }
        scattering.clear();
        for (channel, slots) in self.channels.iter().zip(&self.channel_slots) {
            let s = channel.scattering(hz)?;
            for (&k, &entry) in slots.iter().zip(&s) {
                values[k] += entry;
            }
            scattering.push(s);
        }
        Ok(())
    }

    pub(super) fn sampler<'a, T>(
        &'a self,
        mut sample: impl FnMut(usize, f64, &ComplexGpLu, &mut [Z], &[Vec<Z>]) -> Result<T> + 'a,
    ) -> Result<impl FnMut(f64) -> Result<T> + 'a> {
        let mut lane = self.lane(self.symbolic.workspace(&self.pattern)?);
        let mut i = 0;
        Ok(move |hz| {
            self.factor_at(&mut lane, hz)?;
            let point = sample(i, hz, &lane.lu, &mut lane.work, &lane.scattering)?;
            i += 1;
            Ok(point)
        })
    }

    fn frequency_sweep(&self, workers: usize) -> Result<FrequencySweep<'_>> {
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("frequency sweep requires 1..=20 workers"));
        }
        Ok(FrequencySweep {
            matrix: self,
            workers,
            lanes: Vec::new(),
        })
    }

    pub(super) fn parallel_sweep<T: Send>(
        &self,
        frequencies: &[f64],
        workers: usize,
        sample: impl Fn(f64, &ComplexGpLu, &mut [Z]) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        self.frequency_sweep(workers)?
            .indexed_sweep(frequencies, |_, hz, lu, work, _| sample(hz, lu, work))
    }

    /// Parallel fail-closed LDLᵀ dispatch for the AC sweep path.
    ///
    /// Returns `Ok(None)` when the matrix is not a complex-symmetric
    /// candidate or any lane hit a singular / non-finite pivot; the
    /// caller then retries the whole sweep on the general complex LU.
    /// Successful lanes are deterministic by construction — plan
    /// factorisation and solve both have fixed op order — so bit-exact
    /// output across `workers = 1..=20` is preserved.
    ///
    /// `project` runs only once every frequency has been solved. A caller's
    /// projection may count or accumulate, so a fallback must not have
    /// invoked it for points that the LU sweep will visit again.
    ///
    /// The solutions wait in memory only while the whole grid fits in
    /// [`LDL_SWEEP_BUFFER_BYTES`]. A larger sweep first checks every frequency
    /// without keeping its solution, then solves again while projecting. Both
    /// ways run the same operations, so the budget never changes a bit.
    pub(super) fn try_ldl_ac_sweep<T: Send>(
        &self,
        frequencies: &[f64],
        rhs: &[Z],
        workers: usize,
        project: &(impl Fn(&mut AcPoint) -> T + Sync),
    ) -> Result<Option<Vec<T>>> {
        // Sensitivity, noise and port sweeps factor with LU. There is nothing
        // to gain on a small system, so keep its phasors identical to theirs.
        if rhs.len() <= crate::linear::DENSE_MAX {
            return Ok(None);
        }
        self.ldl_ac_sweep_within(LDL_SWEEP_BUFFER_BYTES, frequencies, rhs, workers, project)
    }

    fn ldl_ac_sweep_within<T: Send>(
        &self,
        budget: usize,
        frequencies: &[f64],
        rhs: &[Z],
        workers: usize,
        project: &(impl Fn(&mut AcPoint) -> T + Sync),
    ) -> Result<Option<Vec<T>>> {
        self.ldl_ac_sweep_replaying(budget, frequencies, rhs, workers, project, &|_| true)
    }

    /// `replays(hz)` false treats the unbuffered second solve at `hz` as
    /// diverged; tests use it to exercise the LU fallback for that point.
    fn ldl_ac_sweep_replaying<T: Send>(
        &self,
        budget: usize,
        frequencies: &[f64],
        rhs: &[Z],
        workers: usize,
        project: &(impl Fn(&mut AcPoint) -> T + Sync),
        replays: &(impl Fn(f64) -> bool + Sync),
    ) -> Result<Option<Vec<T>>> {
        let Some(plan) = self.complex_sym_plan() else {
            return Ok(None);
        };
        if rhs.len() != self.pattern.n {
            return Err(error("rhs length mismatch for complex symmetric solve"));
        }
        let zero_rails = self.zero_ac_rails(rhs);
        use std::sync::atomic::{AtomicBool, Ordering};
        let fallback = AtomicBool::new(false);
        let lanes = workers.min(frequencies.len()).clamp(1, SWEEP_CHUNKS);
        // Each lane owns one contiguous, ascending range of the grid, with any
        // buffered solutions packed end to end.
        let n = rhs.len();
        let buffered = n
            .checked_mul(frequencies.len())
            .and_then(|len| len.checked_mul(std::mem::size_of::<Z>()))
            .is_some_and(|bytes| bytes <= budget);
        struct Lane<T> {
            ws: ComplexLdlWorkspace,
            values: Vec<Z>,
            solved: Vec<Z>,
            projected: Vec<T>,
        }
        let mut rows: Vec<Lane<T>> = (0..lanes)
            .map(|_| Lane {
                ws: ComplexLdlWorkspace::new(&plan),
                values: vec![Z::default(); self.conductance.len()],
                solved: Vec::new(),
                projected: Vec::new(),
            })
            .collect();
        let grid = |lane: usize| {
            // LDLᵀ has no pivot history. Split by points so 8 lanes do
            // equal work on a 400-point grid, even though 8 doesn't divide 20.
            let point = |lane: usize| {
                lane * (frequencies.len() / lanes) + lane.min(frequencies.len() % lanes)
            };
            &frequencies[point(lane)..point(lane + 1)]
        };
        // Overwrite `x` with the solution at `hz`. False sends the sweep to LU.
        let solve = |ws: &mut ComplexLdlWorkspace, values: &mut [Z], hz: f64, x: &mut [Z]| {
            let omega = hz * std::f64::consts::TAU;
            for ((out, &g), &c) in values
                .iter_mut()
                .zip(&self.conductance)
                .zip(&self.capacitance)
            {
                *out = Z::new(g, c * omega);
            }
            self.solve_ldl(&plan, ws, values, rhs, &zero_rails, x)
        };
        parallel(&mut rows, lanes, 1, |lane_idx, lane| {
            let grid = grid(lane_idx);
            let kept = if buffered { grid.len() } else { 1 };
            lane.solved = vec![Z::default(); kept * n];
            for (i, &hz) in grid.iter().enumerate() {
                let row = if buffered { i * n } else { 0 };
                if fallback.load(Ordering::Relaxed)
                    || !solve(
                        &mut lane.ws,
                        &mut lane.values,
                        hz,
                        &mut lane.solved[row..row + n],
                    )
                {
                    fallback.store(true, Ordering::Relaxed);
                    return Ok(());
                }
            }
            Ok(())
        })?;
        if fallback.load(Ordering::Relaxed) {
            return Ok(None);
        }
        parallel(&mut rows, lanes, 1, |lane_idx, lane| {
            let grid = grid(lane_idx);
            lane.projected.reserve_exact(grid.len());
            // One `AcPoint` per lane, as on the LU path. Callers of
            // `map_ac_frequencies_ref` rely on its storage being reused.
            let mut point = AcPoint {
                frequency_hz: 0.,
                x: Vec::with_capacity(n),
            };
            for (i, &hz) in grid.iter().enumerate() {
                let row = if buffered { i * n } else { 0 };
                let x = &mut lane.solved[row..row + n];
                // The first pass already accepted this very computation. Should
                // it ever not repeat, earlier points of this lane are already
                // projected, so solve just this one with a fresh complex LU
                // rather than abort the sweep or project any point twice.
                if !buffered && !(solve(&mut lane.ws, &mut lane.values, hz, x) && replays(hz)) {
                    let mut lu = self.lane(self.symbolic.workspace(&self.pattern)?);
                    self.factor_at(&mut lu, hz)?;
                    x.copy_from_slice(rhs);
                    lu.lu.solve(x, &mut lu.work);
                    if !x.iter().all(|z| z.is_finite()) {
                        return Err(error(format!("non-finite AC solution at {hz} Hz")));
                    }
                }
                point.frequency_hz = hz;
                point.x.clear();
                point.x.extend_from_slice(x);
                lane.projected.push(project(&mut point));
            }
            lane.solved = Vec::new();
            Ok(())
        })?;
        let mut result = Vec::with_capacity(frequencies.len());
        for lane in rows {
            result.extend(lane.projected);
        }
        debug_assert_eq!(result.len(), frequencies.len());
        Ok(Some(result))
    }

    pub(super) fn sweep_with_workers<T: Send, W>(
        &self,
        frequencies: &[f64],
        workers: usize,
        init: impl Fn() -> Result<W> + Sync,
        sample: impl Fn(&mut W, usize, f64, &ComplexGpLu, &mut [Z], &[Vec<Z>]) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        self.frequency_sweep(workers)?
            .run(frequencies, init, |worker, i, hz, lane| {
                sample(worker, i, hz, &lane.lu, &mut lane.work, &lane.scattering)
            })
    }
}

// A long sweep can reuse more than the AMD order. Record the
// Gilbert–Peierls reach and scatter G,C directly into pivot coordinates.
// Only admit this schedule while the ordinary LU would make *the same*
// pivot choices. In particular, a chunk begins with a fresh pivot search.
struct FixedLuPlan {
    columns: Vec<FixedColumn>,
    stamps: Vec<(usize, f64, f64)>,
    lower: Vec<usize>,
    upper: Vec<usize>,
}

#[derive(Clone)]
struct FixedColumn {
    // Original factor slot. A port sweep may share an earlier matched
    // column after proving its whole elimination component identical.
    numeric: usize,
    input: usize,
    pivot: usize,
    matched: usize,
    stamps: std::ops::Range<usize>,
    lower: std::ops::Range<usize>,
    upper: std::ops::Range<usize>,
    growth_limit: f64,
}

struct FixedFactors {
    l: Vec<Z>,
    u: Vec<Z>,
    d: Vec<Z>,
    x: Vec<Z>,
}

impl FixedLuPlan {
    fn build(matrix: &FrozenMatrix, hz: f64) -> Option<Self> {
        use crate::sparse_lu::{match_columns, ordering};
        let pattern = &matrix.pattern;
        let n = pattern.n;
        let matched = match_columns(pattern).ok()?;
        let order = ordering::amd(pattern, &matched);
        let mut rank = vec![0; n];
        for (k, &j) in order.iter().enumerate() {
            rank[matched[j]] = k;
        }

        let nnz = pattern.row_idx.len();
        let mut plan = Self {
            columns: Vec::with_capacity(n),
            stamps: Vec::with_capacity(nnz),
            lower: Vec::with_capacity(nnz),
            upper: Vec::with_capacity(nnz),
        };
        let mut position = vec![n; n];
        let mut mark = vec![n; n];
        let mut stack = Vec::new();
        let mut reach = Vec::new();
        let mut x = vec![Z::default(); n];
        let mut l = Vec::with_capacity(nnz);
        for (k, &j) in order.iter().enumerate() {
            let start = plan.stamps.len();
            let mut scale = 0_f64;
            for slot in pattern.col_ptr[j]..pattern.col_ptr[j + 1] {
                let row = pattern.row_idx[slot];
                let g = matrix.conductance[slot];
                let c = matrix.capacitance[slot];
                plan.stamps.push((row, g, c));
                x[row] = Z::new(g, c * hz * std::f64::consts::TAU);
                scale = scale.max(g.abs());
            }
            // G alone lower-bounds the input column norm at every f.
            // Decline purely reactive columns and extreme scales.
            let growth_limit = scale * (crate::linear::BACKWARD_LIMIT / f64::EPSILON * 0.5);
            if !growth_limit.is_normal() {
                return None;
            }
            let stamps = start..plan.stamps.len();
            plan.stamps[stamps.clone()].sort_unstable_by_key(|&(row, ..)| rank[row]);

            // Reverse postorder must include structural zeros. Traverse the
            // original matched row order, even after an off-diagonal pivot.
            reach.clear();
            let edges = |i: usize| {
                plan.columns
                    .get(position[i])
                    .map_or(0..0, |col| col.lower.clone())
            };
            for &(row, ..) in plan.stamps[stamps.clone()].iter().rev() {
                if mark[row] == k {
                    continue;
                }
                mark[row] = k;
                stack.push((row, edges(row)));
                while let Some((i, remaining)) = stack.last_mut() {
                    if let Some(slot) = remaining.next() {
                        let next = plan.lower[slot];
                        if mark[next] != k {
                            mark[next] = k;
                            stack.push((next, edges(next)));
                        }
                    } else {
                        reach.push(*i);
                        stack.pop();
                    }
                }
            }

            let upper = plan.upper.len();
            let mut best = n;
            let mut max = 0.;
            for &i in reach.iter().rev() {
                let v = x[i];
                let p = position[i];
                if p < k {
                    plan.upper.push(p);
                    for slot in plan.columns[p].lower.clone() {
                        x[plan.lower[slot]] -= l[slot] * v;
                    }
                    x[i] = Z::default();
                } else {
                    let a = v.abs();
                    if a > max || (a == max && i < best) {
                        best = i;
                        max = a;
                    }
                }
            }
            if max == 0. || !max.is_finite() {
                return None;
            }
            let m = matched[j];
            let pivot = if position[m] == n && x[m].abs() >= crate::policy::LU_PIVOT_TOL * max {
                m
            } else {
                best
            };
            position[pivot] = k;
            let d = std::mem::take(&mut x[pivot]);
            let lower = plan.lower.len();
            for &i in reach.iter().rev() {
                if position[i] == n {
                    plan.lower.push(i);
                    l.push(std::mem::take(&mut x[i]) / d);
                }
            }
            // Keep the plan for sparse fills. Dense fronts use the general LU.
            if plan.lower.len() + plan.upper.len() > nnz.saturating_mul(4) {
                return None;
            }
            plan.columns.push(FixedColumn {
                numeric: k,
                input: j,
                pivot,
                matched: m,
                stamps,
                lower: lower..plan.lower.len(),
                upper: upper..plan.upper.len(),
                growth_limit,
            });
        }
        // Eliminate row permutations from the numeric inner loops.
        for col in &mut plan.columns {
            col.matched = position[col.matched];
        }
        for (i, ..) in &mut plan.stamps {
            *i = position[*i];
        }
        for i in &mut plan.lower {
            *i = position[*i];
        }
        Some(plan)
    }

    fn workspace(&self) -> FixedFactors {
        FixedFactors {
            l: vec![Z::default(); self.lower.len()],
            u: vec![Z::default(); self.upper.len()],
            d: vec![Z::default(); self.columns.len()],
            x: vec![Z::default(); self.columns.len()],
        }
    }

    // Reject a possible pivot change or excessive growth. The caller
    // restores the reference pivot history before solving the failed point.
    fn factor(&self, f: &mut FixedFactors, hz: f64, fresh: bool) -> bool {
        let below = |v: Z, limit| v.re.abs() + v.im.abs() < limit;
        let FixedFactors { l, u, d, x } = f;
        if fresh {
            x.fill(Z::default());
        }
        for (k, col) in self.columns.iter().enumerate() {
            if col.numeric != k {
                let source = &self.columns[col.numeric];
                l.copy_within(source.lower.clone(), col.lower.start);
                u.copy_within(source.upper.clone(), col.upper.start);
                d[k] = d[col.numeric];
                continue;
            }
            for &(i, g, c) in &self.stamps[col.stamps.clone()] {
                x[i] = Z::new(g, c * hz * std::f64::consts::TAU);
            }
            for slot in col.upper.clone() {
                let p = self.upper[slot];
                let v = std::mem::take(&mut x[p]);
                if !below(v, col.growth_limit) {
                    return false;
                }
                u[slot] = v;
                for t in self.columns[p].lower.clone() {
                    x[self.lower[t]] -= l[t] * v;
                }
            }
            let diag = std::mem::take(&mut x[k]);
            let peak = diag.re.abs().max(diag.im.abs());
            if !peak.is_normal() || !below(diag, col.growth_limit) {
                return false;
            }
            d[k] = diag;
            // A fresh off-diagonal must still win the maximum (including
            // original-row tie breaks), with no eligible matched diagonal.
            if fresh && col.matched != k {
                let max = diag.abs();
                if col.matched > k && x[col.matched].abs() >= crate::policy::LU_PIVOT_TOL * max {
                    return false;
                }
                for &i in &self.lower[col.lower.clone()] {
                    let a = x[i].abs();
                    if a > max || (a == max && self.columns[i].pivot < col.pivot) {
                        return false;
                    }
                }
            }
            // max(|Re|,|Im|) <= |z| <= |Re|+|Im|. Leave a factor
            // of two for rounding. Near the threshold defer to pivoted LU.
            let limit = peak * (0.5 / crate::policy::LU_PIVOT_TOL);
            for t in col.lower.clone() {
                let v = std::mem::take(&mut x[self.lower[t]]);
                if !below(v, limit) {
                    return false;
                }
                l[t] = v / diag;
            }
        }
        true
    }

    fn solve(&self, f: &FixedFactors, rhs: &mut [Z], work: &mut [Z]) {
        self.solve_columns(f, rhs, work, 0..self.columns.len())
    }

    fn solve_columns(
        &self,
        f: &FixedFactors,
        rhs: &mut [Z],
        work: &mut [Z],
        columns: impl DoubleEndedIterator<Item = usize> + Clone,
    ) {
        for k in columns.clone() {
            work[k] = rhs[self.columns[k].pivot];
        }
        for k in columns.clone() {
            let col = &self.columns[k];
            let v = work[k];
            for t in col.lower.clone() {
                work[self.lower[t]] -= f.l[t] * v;
            }
        }
        for k in columns.rev() {
            let col = &self.columns[k];
            let v = work[k] / f.d[k];
            rhs[col.input] = v;
            for t in col.upper.clone() {
                work[self.upper[t]] -= f.u[t] * v;
            }
        }
    }

    // Same Uᵀ then Lᵀ gather as ComplexGpLu::solve_transpose. The
    // recorded lower indices already include the inverse row permutation.
    fn transpose(&self, f: &FixedFactors, rhs: &mut [Z], work: &mut [Z]) {
        for (k, col) in self.columns.iter().enumerate() {
            let mut v = rhs[col.input];
            for t in col.upper.clone() {
                v -= f.u[t] * work[self.upper[t]];
            }
            work[k] = v / f.d[col.numeric];
        }
        for (k, col) in self.columns.iter().enumerate().rev() {
            let mut v = work[k];
            for t in col.lower.clone() {
                v -= f.l[t] * work[self.lower[t]];
            }
            work[k] = v;
            rhs[col.pivot] = v;
        }
    }

    // Keep ComplexGpLu's growth test, compensated residual order and
    // stopping rule. Bind the original RHS row and both stamp words once,
    // before the correction loop. The low word is purely imaginary.
    fn adjoint<'a>(
        &self,
        f: &FixedFactors,
        hz: f64,
        rhs: &[Z],
        work: &mut [Z],
        scratch: &'a mut AdjointWork,
    ) -> Result<&'a [ComplexSum]> {
        self.prepare_adjoint(f, hz, false, scratch);
        self.solve_adjoint::<false>(f, rhs, work, scratch, !scratch.residuals.is_empty())
    }

    // The growth test and both words of each coefficient are independent
    // of the selector. A multi-port point prepares them once for all RHSs.
    fn prepare_adjoint(&self, f: &FixedFactors, hz: f64, force: bool, scratch: &mut AdjointWork) {
        let residuals = &mut scratch.residuals;
        residuals.clear();
        // Late pivots often trigger refinement. Testing in reverse
        // changes only where this existential check short-circuits.
        const GROWTH: f64 = 256.;
        if !force
            && !self.columns.iter().rev().any(|col| {
                let scale = self.stamps[col.stamps.clone()]
                    .iter()
                    .fold(0f64, |m, &(_, g, c)| {
                        m.max(Z::new(g, c * hz * std::f64::consts::TAU).abs())
                    });
                let p = f.d[col.numeric].abs();
                p * GROWTH < scale
                    || p > scale * GROWTH
                    || f.u[col.upper.clone()]
                        .iter()
                        .any(|u| u.abs() > p.min(scale) * GROWTH)
            })
        {
            return;
        }
        residuals.reserve(self.stamps.len());
        for &(i, g, c) in &self.stamps {
            let row = self.columns[i].pivot;
            let coefficient = Z::new(g, c * hz * std::f64::consts::TAU) * -1.;
            let low = if c == 0. {
                0.
            } else {
                -crate::complex::product_tail(c, hz, std::f64::consts::TAU)
            };
            residuals.push((row, coefficient, low));
        }
    }

    fn solve_adjoint<'a, const PORT: bool>(
        &self,
        f: &FixedFactors,
        rhs: &[Z],
        work: &mut [Z],
        scratch: &'a mut AdjointWork,
        refine: bool,
    ) -> Result<&'a [ComplexSum]> {
        let AdjointWork {
            correction,
            h,
            residuals,
            ..
        } = scratch;
        correction.resize(rhs.len(), Z::default());
        h.resize(rhs.len(), ComplexSum::default());
        correction.copy_from_slice(rhs);
        self.transpose(f, correction, work);
        for (x, &v) in h.iter_mut().zip(correction.iter()) {
            *x = ComplexSum::from(v);
        }
        if !refine {
            return Ok(h);
        }
        for pass in 0..3 {
            for col in &self.columns {
                if PORT && pass < 2 {
                    let entries = &residuals[col.stamps.clone()];
                    let b = rhs[col.input];
                    correction[col.input] = if pass == 0 {
                        port::port_residual::<true>(b, entries, h)
                    } else {
                        port::port_residual::<false>(b, entries, h)
                    };
                    continue;
                }
                let mut residual = ComplexSum::from(rhs[col.input]);
                for &(i, scale, low) in &residuals[col.stamps.clone()] {
                    let v = h[i];
                    residual.add_scaled(v, scale);
                    if low != 0. {
                        residual.add_scaled(v, Z::new(-0., low));
                    }
                }
                correction[col.input] = residual.value();
            }
            self.transpose(f, correction, work);
            let mut converged = true;
            for (x, &d) in h.iter_mut().zip(correction.iter()) {
                if converged {
                    let v = x.value();
                    // A strict factor-of-two gap certifies a small correction
                    // without calling hypot. Preserve the test at the boundary.
                    converged = d.re.abs() + d.im.abs()
                        < (0.5 * f64::EPSILON) * v.re.abs().max(v.im.abs())
                        || d.abs() <= f64::EPSILON * v.abs();
                }
                x.add(d);
                if !x.value().is_finite() {
                    return Err(error("non-finite noise adjoint"));
                }
            }
            if converged {
                break;
            }
        }
        Ok(h)
    }
}

#[derive(Default)]
struct AdjointWork {
    general: Option<NoiseAdjointScratch>,
    correction: Vec<Z>,
    h: Vec<ComplexSum>,
    residuals: Vec<(usize, Z, f64)>,
}

enum Factors<'a> {
    Planned(&'a FixedLuPlan, &'a FixedFactors, &'a mut [Z]),
    Pivoted(&'a mut SweepLane),
}

impl Factors<'_> {
    fn solve(&mut self, rhs: &mut [Z]) {
        match self {
            Self::Planned(plan, factors, work) => plan.solve(factors, rhs, work),
            Self::Pivoted(lane) => lane.lu.solve(rhs, &mut lane.work),
        }
    }
}

// The pivoted solver remains the authority on ambiguous multipliers,
// growth, and matrices with frequency-dependent overlays.
struct PlannedSweep<'a> {
    matrix: &'a FrozenMatrix,
    plan: Option<FixedLuPlan>,
    // Serialize only cold workspace creation on fallback.
    fallback: std::sync::Mutex<()>,
}

struct PlannedLane {
    factors: Option<FixedFactors>,
    general: Option<SweepLane>,
    work: Vec<Z>,
    first: Option<f64>,
    fallback: bool,
}

impl PlannedLane {
    fn start_chunk(&mut self) {
        self.first = None;
        self.fallback = false;
    }
}

impl<'a> PlannedSweep<'a> {
    fn new(matrix: &'a FrozenMatrix, frequencies: &[f64]) -> Self {
        let plan = if frequencies.len() >= SWEEP_CHUNKS
            && matrix.pattern.n > crate::linear::DENSE_MAX
            && matrix.line_delays.is_empty()
            && matrix.channels.is_empty()
            && matrix.dc_chords.is_empty()
            && frequencies.iter().all(|f| f.is_finite() && *f >= 0.)
        {
            FixedLuPlan::build(matrix, frequencies[0])
        } else {
            None
        };
        Self {
            matrix,
            plan,
            fallback: std::sync::Mutex::new(()),
        }
    }

    fn lane(&self) -> PlannedLane {
        PlannedLane {
            factors: self.plan.as_ref().map(FixedLuPlan::workspace),
            general: None,
            work: self
                .plan
                .as_ref()
                .map_or_else(Vec::new, |_| vec![Z::default(); self.matrix.pattern.n]),
            first: None,
            fallback: false,
        }
    }

    fn at<'b>(&'b self, lane: &'b mut PlannedLane, hz: f64) -> Result<Factors<'b>> {
        if let (Some(plan), Some(f)) = (&self.plan, &mut lane.factors) {
            if !lane.fallback && plan.factor(f, hz, lane.first.is_none()) {
                lane.first.get_or_insert(hz);
                return Ok(Factors::Planned(plan, f, &mut lane.work));
            }
        }
        let general = match &mut lane.general {
            Some(general) => general,
            slot @ None => {
                let _guard = self.fallback.lock().unwrap();
                let lu = self.matrix.symbolic.workspace(&self.matrix.pattern)?;
                slot.insert(self.matrix.lane(lu))
            }
        };
        if !lane.fallback {
            general.lu.start_frequency_chunk();
            // The accepted prefix used exactly the first point's pivots.
            // Reinstall those pivots once. A refactor overwrites all numeric
            // values, so no intervening solve or projection is repeated.
            if let Some(first) = lane.first {
                self.matrix.factor_at(general, first)?;
            }
            lane.fallback = true;
        }
        self.matrix.factor_at(general, hz)?;
        Ok(Factors::Pivoted(general))
    }

    fn run<T: Send, W>(
        &self,
        frequencies: &[f64],
        workers: usize,
        init: impl Fn() -> Result<W> + Sync,
        sample: impl Fn(&mut W, f64, Factors<'_>) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        if self.plan.is_none() {
            return self.matrix.frequency_sweep(workers)?.run(
                frequencies,
                init,
                |worker, _, hz, lane| sample(worker, hz, Factors::Pivoted(lane)),
            );
        }
        self.run_chunks(frequencies, workers, init, |worker, lane, grid, points| {
            for &hz in grid {
                points.push(sample(worker, hz, self.at(lane, hz)?)?);
            }
            Ok(())
        })
    }

    fn run_chunks<T: Send, W>(
        &self,
        frequencies: &[f64],
        workers: usize,
        init: impl Fn() -> Result<W> + Sync,
        run: impl Fn(&mut W, &mut PlannedLane, &[f64], &mut Vec<T>) -> Result<()> + Sync,
    ) -> Result<Vec<T>> {
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("frequency sweep requires 1..=20 workers"));
        }
        let count = workers.min(frequencies.len().max(1));
        let mut jobs = [(); SWEEP_CHUNKS];
        schedule_chunks(
            &mut jobs[..count],
            frequencies,
            || Ok((self.lane(), init()?)),
            |(lane, worker), _, _, grid, points| {
                lane.start_chunk();
                run(worker, lane, grid, points)
            },
        )
    }
}

struct SweepLane {
    lu: ComplexGpLu,
    work: Vec<Z>,
    values: Vec<Z>,
    scattering: Vec<Vec<Z>>,
}

// A noise sweep can span several bounded native density tables. Keep the
// numeric workspaces for the next batch, but restart the chunk schedule.
struct FrequencySweep<'a> {
    matrix: &'a FrozenMatrix,
    workers: usize,
    lanes: Vec<SweepLane>,
}

impl FrequencySweep<'_> {
    fn indexed_sweep<T: Send>(
        &mut self,
        frequencies: &[f64],
        sample: impl Fn(usize, f64, &ComplexGpLu, &mut [Z], &[Vec<Z>]) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        self.run(
            frequencies,
            || Ok(()),
            |_, i, hz, lane| sample(i, hz, &lane.lu, &mut lane.work, &lane.scattering),
        )
    }

    // Each lane initializes its own context once. Fix LU refactor boundaries
    // independently of scheduling width and collect results in caller order.
    fn run<T: Send, W>(
        &mut self,
        frequencies: &[f64],
        init: impl Fn() -> Result<W> + Sync,
        sample: impl Fn(&mut W, usize, f64, &mut SweepLane) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        let matrix = self.matrix;
        let lanes = self.workers.min(frequencies.len().max(1));
        self.lanes
            .reserve_exact(lanes.saturating_sub(self.lanes.len()));
        // Publish the symbolic analysis before entering the worker pool.
        // Concurrent cold lookups could otherwise each run AMD.
        while self.lanes.len() < lanes {
            let lu = match self.lanes.first() {
                Some(first) => first.lu.new_workspace()?,
                None => self.matrix.symbolic.workspace(&self.matrix.pattern)?,
            };
            self.lanes.push(self.matrix.lane(lu));
        }
        schedule_chunks(
            &mut self.lanes[..lanes],
            frequencies,
            init,
            |worker, lane, start, grid, points| {
                lane.lu.start_frequency_chunk();
                for (offset, &hz) in grid.iter().enumerate() {
                    matrix.factor_at(lane, hz)?;
                    points.push(sample(worker, start + offset, hz, lane)?);
                }
                Ok(())
            },
        )
    }
}

// NoiseStreamPlan and the original pivoted LU each use min(n, 20)
// contiguous chunks. Assign whole chunks so worker count never changes
// numeric history, even on an unsorted grid with duplicate frequencies.
fn schedule_chunks<T: Send, W, L: Send>(
    lanes: &mut [L],
    frequencies: &[f64],
    init: impl Fn() -> Result<W> + Sync,
    run: impl Fn(&mut W, &mut L, usize, &[f64], &mut Vec<T>) -> Result<()> + Sync,
) -> Result<Vec<T>> {
    let count = lanes.len();
    let chunks = frequencies.len().clamp(1, SWEEP_CHUNKS);
    let point = |k: usize| k * (frequencies.len() / chunks) + k.min(frequencies.len() % chunks);
    // Choose the closest chunk boundary to each worker's point quota.
    // In particular, avoid putting all the longer chunks on the first workers.
    let mut bounds = [0; SWEEP_CHUNKS + 1];
    let mut k = 0;
    for (i, end) in bounds[1..=count].iter_mut().enumerate() {
        let target = (i + 1) * (frequencies.len() / count) + (i + 1).min(frequencies.len() % count);
        k += 1;
        while k < chunks - (count - i - 1)
            && point(k + 1).abs_diff(target) < point(k).abs_diff(target)
        {
            k += 1;
        }
        *end = k;
    }
    let mut rows: Vec<_> = lanes.iter_mut().map(|lane| (lane, Vec::new())).collect();
    parallel(&mut rows, count, 1, |index, (lane, points)| {
        let mut worker = init()?;
        let assigned = bounds[index]..bounds[index + 1];
        points.reserve_exact(point(assigned.end) - point(assigned.start));
        for k in assigned {
            let start = point(k);
            run(
                &mut worker,
                lane,
                start,
                &frequencies[start..point(k + 1)],
                points,
            )?;
        }
        Ok(())
    })?;
    let mut rows = rows.into_iter();
    let (_, mut result) = rows.next().unwrap();
    result.reserve_exact(frequencies.len() - result.len());
    for (_, points) in rows {
        result.extend(points);
    }
    Ok(result)
}

fn value(x: &[Z], node: Node) -> Z {
    if node == GROUND {
        Z::default()
    } else {
        x[node.0]
    }
}

fn noise_weight(h: &[ComplexSum], row: Node) -> ComplexSum {
    h.get(row.0).copied().unwrap_or_default()
}

// A mode injects coherently across all wave rows.
fn wave_transfer(h: &[ComplexSum], rows: &[Node], mode: &[Z]) -> Z {
    let mut gain = ComplexSum::default();
    for (row, &a) in rows.iter().zip(mode) {
        gain.add_scaled(h[row.0], a);
    }
    gain.value()
}

/// A projection in input frequency order. Zero interior rows means the
/// complete sweep ran on the ordinary full system.
#[derive(Debug)]
pub struct ModalSweep<T> {
    pub points: Vec<T>,
    pub interior_rows: usize,
    pub modes: usize,
    /// Points retried by full LU after reduction. A static bypass counts zero.
    pub fallback_count: usize,
    /// Maxima over accepted points only, zero for an unused certificate.
    pub worst_primal_residual: f64,
    pub worst_adjoint_residual: f64,
}

impl<T> ModalSweep<T> {
    fn direct(points: Vec<T>) -> Self {
        Self {
            points,
            interior_rows: 0,
            modes: 0,
            fallback_count: 0,
            worst_primal_residual: 0.,
            worst_adjoint_residual: 0.,
        }
    }
}

struct ModalTrial<T> {
    points: Vec<Option<(T, f64, f64)>>,
    interior_rows: usize,
    modes: usize,
}

impl<T> ModalTrial<T> {
    // Keep repeated frequencies distinct and never replay a successful projection.
    fn finish(
        self,
        grid: &[f64],
        direct: impl FnOnce(&[f64]) -> Result<Vec<T>>,
    ) -> Result<ModalSweep<T>> {
        let failed: Vec<_> = grid
            .iter()
            .zip(&self.points)
            .filter_map(|(&hz, p)| p.is_none().then_some(hz))
            .collect();
        let mut replacements = if failed.is_empty() {
            Vec::new()
        } else {
            direct(&failed)?
        }
        .into_iter();
        let mut sweep = ModalSweep::direct(Vec::with_capacity(grid.len()));
        sweep.interior_rows = self.interior_rows;
        sweep.modes = self.modes;
        sweep.fallback_count = failed.len();
        for sample in self.points {
            let point = if let Some((point, p, a)) = sample {
                sweep.worst_primal_residual = sweep.worst_primal_residual.max(p);
                sweep.worst_adjoint_residual = sweep.worst_adjoint_residual.max(a);
                point
            } else {
                replacements.next().unwrap()
            };
            sweep.points.push(point);
        }
        Ok(sweep)
    }
}

// Order retained rows as [RC ports, other active MNA rows]. The port
// model uses [RC ports, interior]. Mx retains already bound probes.
struct ModalCut {
    index: Vec<usize>,
    kept: Vec<usize>,
    ports: usize,
}

impl ModalCut {
    fn new(circuit: &Circuit, output: (Node, Node)) -> Option<Self> {
        let c = &circuit.core;
        // DeviceEval supplies only Jf and Jq. Require its declarations of
        // time independence and a memoryless law (including built-in QS BSIM4).
        // Reject all propagation, scattering (including skin/RLGC) and DC
        // overrides before biasing. A frozen tangent cannot prove affinity.
        if c.devices
            .iter()
            .any(|d| !d.0.is_time_invariant() || d.0.checkpoint_fingerprint().is_none())
            || c.osdi_absdelay
            || !c.dc_chords.is_empty()
            || !c.lumped_channels.is_empty()
            || !c.tlines.is_empty()
            || !c.delay_taps.is_empty()
            || c.recipes.iter().any(|(r, _)| {
                let nqs = |s: &str| s.to_ascii_lowercase().ends_with("nqsmod");
                !r.model.eq_ignore_ascii_case("bsim4_ecl")
                    || !r.library.has_time_independent_stamp()
                    || !r.inputs.strings.is_empty()
                    || r.inputs
                        .numeric
                        .iter()
                        .any(|(k, v)| nqs(k) && f64::from_bits(*v) != 0.)
                    || r.instance.iter().any(|(k, v)| nqs(k) && *v != 0.)
            })
            || c.bjts.iter().any(|b| b.excess_delay() != 0.)
            || !c.temperature_rows.is_empty()
            || c.resistor_temperatures
                .values()
                .any(|&t| t != c.temperature)
            || c.resistor_models.values().any(|m| !m.enabled || m.kf != 0.)
            || !c.resistor_branches.is_empty()
            || !c.numerical_shunts.is_empty()
            || c.has_negative_capacitance
            || !c.inductors.is_empty()
            || !c.shorts.is_empty()
            || !c.groups.is_empty()
            || !c.smooth.is_empty()
            || !c.norton_ports.is_empty()
            || !circuit.switches.is_empty()
            || !circuit.drivers.is_empty()
            || !circuit.norton_drives.is_empty()
            || !circuit.transitions.is_empty()
            || circuit.has_delay_history()
            || circuit.evolution.is_some()
            || circuit.run_inputs.is_some()
        {
            return None;
        }
        if let Some(native) = &circuit.workspace.lock().unwrap().native {
            let pool = native.pool.lock().unwrap();
            if pool.devices.iter().any(|a| !a.supports_bsim4_noise()) {
                return None;
            }
        }
        let mut active = c.current_rows.clone();
        let mut keep = |v: Node| {
            if v != GROUND {
                active[v.0] = true;
            }
        };
        for &(a, b, x, y, g) in &c.linear_branches {
            if a != x || b != y || g <= 0. {
                [a, b, x, y].into_iter().for_each(&mut keep);
            }
        }
        for &(a, b, _) in &c.sources {
            keep(a);
            keep(b);
        }
        for d in &c.diodes {
            keep(d.p);
            keep(d.n);
        }
        for d in &c.devices {
            d.0.nodes().iter().copied().for_each(&mut keep);
        }
        for layout in c.layouts.iter() {
            layout.rows().iter().for_each(|&i| keep(Node(i)));
        }
        if circuit.modal_default() {
            keep(output.0);
            keep(output.1);
            for &i in &circuit.observations.bindings.lock().unwrap().rows {
                keep(Node(i));
            }
        }
        let n = active.len();
        let inside = |v: Node| v != GROUND && !active[v.0];
        if inside(output.0) || inside(output.1) {
            return None;
        }
        let mut port = vec![false; n];
        for &(a, b, v) in c.resistors.iter().chain(&c.capacitors) {
            if !(v > 0. && v.is_finite()) || a == b {
                return None;
            }
            if a != GROUND && b != GROUND && active[a.0] != active[b.0] {
                port[if active[a.0] { a.0 } else { b.0 }] = true;
            }
        }
        let mut kept: Vec<_> = (0..n).filter(|&i| port[i]).collect();
        let ports = kept.len();
        kept.extend((0..n).filter(|&i| active[i] && !port[i]));
        // Bound the dense inverse audit below and amortize the projection.
        if ports == 0 || kept.len() > 128 || n - kept.len() < 4 * kept.len().max(16) {
            return None;
        }
        let mut index = vec![0; n];
        for (j, i) in kept
            .iter()
            .copied()
            .chain((0..n).filter(|&i| !active[i]))
            .enumerate()
        {
            index[i] = j;
        }
        let cut = Self { index, kept, ports };
        cut.unobserved(circuit).then_some(cut)
    }

    fn unobserved(&self, circuit: &Circuit) -> bool {
        let bindings = circuit.observations.bindings.lock().unwrap();
        !bindings.full
            && bindings
                .rows
                .iter()
                .all(|&i| self.index[i] < self.kept.len())
    }

    fn retained(&self, v: Node) -> Option<Node> {
        if v == GROUND {
            return Some(v);
        }
        let i = self.index[v.0];
        (i < self.kept.len()).then_some(Node(i))
    }

    // Only physical branches incident on the interior belong to the
    // reciprocal network. Leave boundary-only loads in the active matrix
    // and in the ordinary source list. Replay the builder's summation order.
    fn passive<const CHARGE: bool>(
        &self,
        edges: &[(Node, Node, f64)],
    ) -> Result<crate::linear::Matrix> {
        let offset = self.kept.len() - self.ports;
        let local = |v: Node| {
            if v == GROUND {
                return v;
            }
            let i = self.index[v.0];
            Node(if i < self.ports { i } else { i - offset })
        };
        let mut entries = Vec::new();
        for &(a, b, v) in edges {
            if self.retained(a).is_some() && self.retained(b).is_some() {
                continue;
            }
            let (a, b) = (local(a), local(b));
            let weight = if CHARGE { v } else { v.recip() };
            entries.extend(super::CircuitBuilder::quad(a, b, a, b, weight));
        }
        super::assemble_linear::<CHARGE>(self.index.len() - offset, entries)
    }

    fn reduce(
        &self,
        circuit: &Circuit,
        full: &FrozenMatrix,
        high: f64,
        workers: usize,
    ) -> Result<ModalNetwork> {
        if !full.line_delays.is_empty() || !full.channels.is_empty() || !full.dc_chords.is_empty() {
            return Err(error("frequency-dependent AC overlay"));
        }
        let g = self.passive::<false>(&circuit.core.resistors)?;
        let c = self.passive::<true>(&circuit.core.capacitors)?;
        let n = self.kept.len();
        let p = self.ports;
        let mut active = vec![(0., 0.); n * n];
        // Verify both directions, including missing slots. A controlled
        // current, extra shunt or altered charge row must never silently
        // become a Johnson source. Only diagonal taps belong to both bb's.
        let local = |i| {
            if i < p {
                i
            } else if i >= n {
                i - (n - p)
            } else {
                g.dim()
            }
        };
        let mut seen = 0;
        for (col, slots) in full.pattern.col_ptr.windows(2).enumerate() {
            let j = self.index[col];
            for k in slots[0]..slots[1] {
                let i = self.index[full.pattern.row_idx[k]];
                let (a, b) = (full.conductance[k], full.capacitance[k]);
                if i < n && j < n {
                    active[j * n + i] = (a, b);
                } else if a != 0. || b != 0. {
                    let (u, v) = (local(i), local(j));
                    if u >= g.dim() || v >= g.dim() || g.get(u, v) != a || c.get(u, v) != b {
                        return Err(error("unowned RC interior stamp"));
                    }
                    seen += usize::from(a != 0.) + usize::from(b != 0.);
                }
            }
        }
        for i in 0..p {
            active[i * n + i].0 -= g.get(i, i);
            active[i * n + i].1 -= c.get(i, i);
            seen += usize::from(g.get(i, i) != 0.) + usize::from(c.get(i, i) != 0.);
        }
        if seen != g.nnz() + c.nnz() {
            return Err(error("incomplete RC interior stamp"));
        }
        // The export API owns the imaginary-axis certificate for the
        // DC lift and G-orthonormal block Krylov projection (lanczos3d
        // border). Its evaluation eliminates the modal rows analytically.
        let rom = super::PassiveSchur::export_rc(&g, &c, p, high, 2e-8, 12, workers)?;
        if rom.order() >= self.index.len() - n {
            return Err(error("unreduced RC interior"));
        }
        let lifts = PortLift::build(&g, &c, p, 2 * rom.order().div_ceil(p) + 2)?;
        Ok(ModalNetwork { active, rom, lifts })
    }

    fn sources(&self, circuit: &Circuit, bias: &[f64]) -> Result<Vec<BiasNoise>> {
        let mut retained = Vec::new();
        for (i, mut src) in circuit
            .stationary_noise(bias, None)?
            .into_iter()
            .enumerate()
        {
            match (self.retained(src.p), self.retained(src.n)) {
                (Some(p), Some(n)) => {
                    src.p = p;
                    src.n = n;
                    retained.push(src);
                }
                // bias_sources emits exactly one source per resistor first.
                _ if i < circuit.core.resistors.len() => (),
                _ => return Err(error("independent noise in RC interior")),
            }
        }
        Ok(retained)
    }
}

struct ModalNetwork {
    // Column-major active G,C with the mesh taps removed.
    active: Vec<(f64, f64)>,
    rom: RcRom,
    lifts: Vec<PortLift>,
}

// RcRom exports port admittance only. Recover physical rows independently
// using Lanczos on Gii^-1 Cii in the Gii inner product, one start per port.
// The interior and both couplings are reciprocal, so A^T uses the same lift.
struct PortLift {
    dc: Vec<f64>,
    modes: Vec<(f64, f64, Vec<f64>)>, // subdiagonal, diagonal, basis vector
}

impl PortLift {
    fn build(
        g: &crate::linear::Matrix,
        c: &crate::linear::Matrix,
        p: usize,
        order: usize,
    ) -> Result<Vec<Self>> {
        use super::schur::lanczos3d::Border;
        use crate::linear::ldl_railless::{LdlWorkspace, Plan};
        let (g, gb) = Border::split(g, p)?;
        let (c, cb) = Border::split(c, p)?;
        let a = Csc::from(&g);
        let fail = |_| error("singular modal lift");
        let plan = Plan::build_interior(g.dim(), &a.offsets, &a.row_indices).map_err(fail)?;
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&a.values, &mut ws).map_err(fail)?;
        let dot = |x: &[f64], y: &[f64]| x.iter().zip(y).map(|(a, b)| a * b).sum::<f64>();
        let mut lifts = Vec::new();
        for (mut dc, mut rhs) in gb.ib.into_iter().zip(cb.ib) {
            plan.apply_into(&ws, &mut dc).map_err(fail)?;
            dc.iter_mut().for_each(|v| *v = -*v);
            for (r, v) in rhs.iter_mut().zip(c.product_rows(&dc)) {
                *r += v;
            }
            let mut modes = Vec::new();
            let mut prev = vec![0.; g.dim()];
            for _ in 0..order {
                let mut q = rhs.clone();
                plan.apply_into(&ws, &mut q).map_err(fail)?;
                let beta = detmath::sqrt(dot(&q, &rhs));
                if beta == 0. {
                    break;
                }
                q.iter_mut().for_each(|x| *x /= beta);
                let mut next = c.product(&q);
                let alpha = dot(&q, &next);
                for ((v, r), old) in next.iter_mut().zip(&mut rhs).zip(&prev) {
                    *r /= beta;
                    *v -= alpha * *r + beta * old;
                }
                modes.push((beta, alpha, q));
                prev = rhs;
                rhs = next;
            }
            lifts.push(Self { dc, modes });
        }
        Ok(lifts)
    }

    fn add(&self, hz: f64, port: Z, interior: &mut [Z]) {
        // Eliminate I + s T from the far end, then propagate from the port.
        let s = Z::new(0., hz * std::f64::consts::TAU);
        let mut ratios = vec![Z::default(); self.modes.len()];
        let mut d = ONE;
        for ((b, a, _), ratio) in self.modes.iter().zip(&mut ratios).rev() {
            *ratio = (s * -*b) / (d + s * *a);
            d = ONE + s * *b * *ratio;
        }
        let mut weight = port;
        for (x, v) in interior.iter_mut().zip(&self.dc) {
            *x += port * *v;
        }
        for ((_, _, q), ratio) in self.modes.iter().zip(ratios) {
            weight = weight * ratio;
            for (x, v) in interior.iter_mut().zip(q) {
                *x += weight * *v;
            }
        }
    }
}

// All norms in the perturbation test are Euclidean or Frobenius upper
// bounds. Leave headroom for the final power and input referral operations.
const MODAL_RELATIVE: f64 = 9e-7;

fn phasor_norm(values: impl Iterator<Item = Z>) -> f64 {
    values.fold(0., |s, z| detmath::hypot(s, z.abs()))
}

fn phasor_dot(a: &[Z], b: &[Z]) -> Z {
    let mut sum = ComplexSum::default();
    for (&x, &y) in a.iter().zip(b) {
        sum.add_product(x, y);
    }
    sum.value()
}

#[derive(Default)]
struct ModalResponse {
    hz: f64,
    x: Vec<Z>,
    gain: Z,
    gain_error: f64,
    // B approximates A^-1. The exact output adjoint is h + delta^T B.
    inverse: Vec<Vec<Z>>,
    h: Vec<Z>,
    delta: f64,
    y: Vec<Z>,
    y_error: f64,
    port_norm: f64,
}

impl ModalNetwork {
    fn lift(&self, cut: &ModalCut, hz: f64, kept: &[Z]) -> Vec<Z> {
        let mut all = kept.to_vec();
        all.resize(cut.index.len(), Z::default());
        for (port, &v) in self.lifts.iter().zip(kept) {
            port.add(hz, v, &mut all[kept.len()..]);
        }
        cut.index.iter().map(|&i| all[i]).collect()
    }

    fn at(
        &self,
        hz: f64,
        lu: &mut ComplexGpLu,
        output: (Node, Node),
        drive: &[Z],
    ) -> Result<ModalResponse> {
        let n = drive.len();
        let p = self.rom.ports();
        let y = self.rom.evaluate(hz, None)?.y;
        let mut a: Vec<_> = self
            .active
            .iter()
            .map(|&(g, c)| Z::new(g, c * hz * std::f64::consts::TAU))
            .collect();
        for j in 0..p {
            for i in 0..p {
                a[j * n + i] += y[i * p + j];
            }
        }
        lu.factor_frequency(&a)?;
        let mut work = vec![Z::default(); n];
        let mut primal = drive.to_vec();
        lu.solve(&mut primal, &mut work);
        // Full AC has no specified output. It needs only the forward solve.
        if output.0 == output.1 {
            return Ok(ModalResponse {
                hz,
                x: primal,
                ..Default::default()
            });
        }
        let mut inverse = vec![vec![Z::default(); n]; n];
        let mut residual = 0_f64;
        for (i, row) in inverse.iter_mut().enumerate() {
            row[i] = ONE;
            lu.solve_transpose(row, &mut work);
            for (j, col) in a.chunks_exact(n).enumerate() {
                let r = phasor_dot(row, col) - Z::new(f64::from(i == j), 0.);
                let scale: f64 = row.iter().zip(col).map(|(x, y)| x.abs() * y.abs()).sum();
                residual = detmath::hypot(residual, r.abs() + 16. * f64::EPSILON * scale);
            }
        }
        let read = |v: Node, j| {
            if v == GROUND {
                Z::default()
            } else {
                inverse[v.0][j]
            }
        };
        let h: Vec<_> = (0..n)
            .map(|j| read(output.0, j) - read(output.1, j))
            .collect();
        // A port certificate alone does not bound amplifier gain near
        // cancellation or feedback poles. Write A_full = A + E D E^T
        // after exact interior elimination, with E selecting the ports.
        // For L = I - B A_full, ||L|| <= ||I-BA|| + ||BE|| ||D||.
        // Bound ||e^T L (I-L)^-1|| for the differential selector e.
        let relative = self.rom.relative_bound();
        let y_error = phasor_norm(y.iter().copied()) * relative / (1. - relative);
        let port_norm = phasor_norm(inverse.iter().flat_map(|row| row[..p].iter().copied()));
        let margin = 1. - residual - port_norm * y_error;
        let hp = phasor_norm(h[..p].iter().copied());
        let delta = (2. * residual + hp * y_error) / margin;
        let gain = phasor_dot(&h, drive);
        // Only port voltages excite D. In particular a unit input at
        // an ideal source should not dominate the bound on a small load.
        // Use delta^T = (e + delta)^T L before contracting with B drive.
        let x: Vec<_> = inverse.iter().map(|row| phasor_dot(row, drive)).collect();
        let forward = value(&primal, output.0) - value(&primal, output.1);
        let gain_error = ((forward - gain).abs()
            + (2. + delta) * residual * phasor_norm(x.iter().copied())
            + (hp + delta * port_norm) * y_error * phasor_norm(x[..p].iter().copied()))
            / gain.abs();
        if !(margin > 0.
            && gain.is_finite()
            && gain.abs().is_normal()
            && (0. ..MODAL_RELATIVE).contains(&gain_error))
        {
            return Err(error("unresolved modal transfer"));
        }
        Ok(ModalResponse {
            hz,
            x: primal,
            gain,
            gain_error,
            inverse,
            h,
            delta,
            y,
            y_error,
            port_norm,
        })
    }
}

impl ModalResponse {
    fn noise(
        &self,
        sources: &[BiasNoise],
        thermal: f64,
        native: impl Fn(&[Z]) -> Result<f64>,
    ) -> Result<NoisePoint> {
        let p = self.y.len().isqrt();
        let port = &self.h[..p];
        // Twiss/Nyquist after eliminating the unit-conductance modes:
        // Re Y = S0 + Z^H Z, where Z maps port voltages to modal
        // voltages. This includes all cross-port correlations, even for
        // a floating resistor graph. No per-resistor AC solves or samples.
        let dissipated = |voltages: &[Z]| -> Result<f64> {
            let mut loss = ComplexSum::default();
            for (row, &v) in self.y.chunks_exact(p).zip(voltages) {
                for (&y, &w) in row.iter().zip(voltages) {
                    loss.add_product(v.conj(), w * y.re);
                }
            }
            let power = thermal * loss.value().re;
            if power < 0. || !power.is_finite() {
                return Err(error("invalid modal dissipation"));
            }
            Ok(power)
        };
        let mut power = dissipated(port)? + native(&self.h)?;
        // Trace of B S B^H bounds the squared response of the noise
        // covariance S to a unit adjoint perturbation.
        let mut trace = 0.;
        for row in &self.inverse {
            trace += dissipated(&row[..p])? + native(row)?;
        }
        for src in sources {
            let psd = src.density(self.hz)?;
            let transfer = |row: &[Z]| value(row, src.p) - value(row, src.n);
            power += transfer(&self.h).power().weighted(psd).value();
            trace +=
                psd * detmath::powi(phasor_norm(self.inverse.iter().map(|row| transfer(row))), 2);
        }
        // First change the adjoint, then the passive covariance. Bound
        // the input referral using the same gain uncertainty as AC.
        let dh = self.delta * detmath::sqrt(trace);
        let hp = phasor_norm(port.iter().copied()) + self.delta * self.port_norm;
        let dp = (dh * (2. * detmath::sqrt(power) + dh) + thermal * self.y_error * hp * hp) / power;
        let input_psd = crate::complex::ScaledPower::from(power).ratio(self.gain.power());
        if !(power.is_normal()
            && power > 0.
            && input_psd.is_normal()
            && input_psd > 0.
            && (0. ..MODAL_RELATIVE).contains(&dp)
            && detmath::powi(1. + self.gain_error, 2) < (1. + MODAL_RELATIVE) * (1. - dp))
        {
            return Err(error("unresolved modal noise"));
        }
        Ok(NoisePoint {
            frequency_hz: self.hz,
            output_psd: power,
            input_psd,
        })
    }
}

// Componentwise backward error for M = A or A^T. Normalize each MNA
// equation by its own (|M||x| + |b|) entry, in that equation's units.
fn certified_residual(
    pattern: &CscPattern,
    stamp: &[Z],
    x: &[Z],
    b: &[Z],
    transpose: bool,
) -> Result<f64> {
    let mut sums = vec![ComplexSum::default(); b.len()];
    let mut mag = vec![0.; b.len()];
    for (j, col) in pattern.col_ptr.windows(2).enumerate() {
        for k in col[0]..col[1] {
            let i = pattern.row_idx[k];
            let (r, c) = if transpose { (j, i) } else { (i, j) };
            sums[r].add_product(stamp[k], x[c]);
            mag[r] += stamp[k].abs() * x[c].abs();
        }
    }
    let mut worst = 0_f64;
    for ((mut sum, magnitude), &rhs) in sums.into_iter().zip(mag).zip(b) {
        // Even finite inputs can overflow A*x. Reject the row before
        // subtracting the RHS or letting f64::max discard a NaN.
        if !sum.value().is_finite() {
            return Err(error("non-finite matrix-vector product"));
        }
        sum.add(rhs * -1.);
        let r_mag = sum.value().abs();
        let denom = magnitude + rhs.abs();
        if !denom.is_finite() || !r_mag.is_finite() || (denom == 0. && r_mag != 0.) {
            return Err(error("invalid full modal residual"));
        }
        if denom != 0. {
            worst = worst.max(r_mag / denom);
        }
    }
    if worst <= 1e-9 {
        Ok(worst)
    } else {
        Err(error("uncertified full modal residual"))
    }
}

struct ModalRequest<'a> {
    frequencies: &'a [f64],
    workers: usize,
    output: (Node, Node),
    rhs: Vec<Z>,
}

impl ModalRequest<'_> {
    fn sweep<T: Send>(
        &self,
        cut: &ModalCut,
        circuit: &Circuit,
        matrix: &FrozenMatrix,
        project: impl Fn(ModalResponse) -> Result<T> + Sync,
    ) -> Result<ModalTrial<T>> {
        let high = self.frequencies.iter().copied().fold(0., f64::max);
        let high = if high == 0. { 1. } else { high };
        let network = cut.reduce(circuit, matrix, high, self.workers)?;
        let output = (
            cut.retained(self.output.0).unwrap(),
            cut.retained(self.output.1).unwrap(),
        );
        let drive: Vec<_> = cut.kept.iter().map(|&i| self.rhs[i]).collect();
        let n = drive.len();
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|i| i * n).collect(),
            row_idx: (0..n).cycle().take(n * n).collect(),
        };
        let symbolic = ComplexGpLu::analyze(&pattern)?;
        let selector = circuit.output_selector(self.output)?;
        let mut lanes = (0..self.workers.min(self.frequencies.len()))
            .map(|_| symbolic.new_workspace())
            .collect::<Result<Vec<_>>>()?;
        let points = schedule_chunks(
            &mut lanes,
            self.frequencies,
            || Ok(vec![Z::default(); matrix.conductance.len()]),
            |stamp, lu, _, grid, points| {
                lu.start_frequency_chunk();
                for &hz in grid {
                    let mut sample = || -> Result<_> {
                        matrix.stamp_at(hz, stamp, &mut Vec::new())?;
                        let mut point = network.at(hz, lu, output, &drive)?;
                        point.x = network.lift(cut, hz, &point.x);
                        let primal =
                            certified_residual(&matrix.pattern, stamp, &point.x, &self.rhs, false)?;
                        let mut adjoint = 0.;
                        if output.0 != output.1 {
                            let z = network.lift(cut, hz, &point.h);
                            adjoint =
                                certified_residual(&matrix.pattern, stamp, &z, &selector, true)?;
                        }
                        Ok((project(point)?, primal, adjoint))
                    };
                    points.push(sample().ok());
                }
                Ok(())
            },
        )?;
        // A sibling may have bound an interior probe during a projection.
        // Full AC already supplies every row and must never replay callbacks.
        if output.0 != output.1 && !cut.unobserved(circuit) {
            return Err(error("late modal interior observation"));
        }
        Ok(ModalTrial {
            points,
            interior_rows: cut.index.len() - n,
            modes: network.rom.order(),
        })
    }
}

impl Circuit {
    fn modal_default(&self) -> bool {
        matches!(self.reduced_preset, Some(super::ReducedPreset::Mx { .. }))
    }

    /// Opt in to a certified RC projection of V(output.0) - V(output.1).
    /// Also certifies the transpose response of this selector.
    pub fn modal_ac_sweep(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: Option<&str>,
        workers: usize,
        backend: &Backend,
    ) -> Result<ModalSweep<Z>> {
        self.modal_ac_points(frequencies, output, source, workers, backend, |point| {
            value(&point.x, output.0) - value(&point.x, output.1)
        })
    }

    fn modal_ac_points<T: Send>(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: Option<&str>,
        workers: usize,
        backend: &Backend,
        project: impl Fn(&mut AcPoint) -> T + Sync,
    ) -> Result<ModalSweep<T>> {
        let rhs = self.validated_ac_rhs(frequencies, source, workers)?;
        self.output_selector(output)?;
        if let Some(cut) = ModalCut::new(self, output) {
            let request = ModalRequest {
                frequencies,
                workers,
                output,
                rhs,
            };
            let matrix = self.with_phase_sweep(backend, |_, _, matrix| Ok(matrix))?;
            if let Ok(sweep) = request.sweep(&cut, self, &matrix, |point| {
                Ok(project(&mut AcPoint {
                    frequency_hz: point.hz,
                    x: point.x,
                }))
            }) {
                return sweep.finish(frequencies, |grid| {
                    Self::ac_lu(matrix, grid, workers, request.rhs, project)
                });
            }
        }
        self.map_ac_points_with(frequencies, source, workers, None, backend, project)
            .map(ModalSweep::direct)
    }

    /// Opt in to total noise using the reciprocal RC port covariance.
    /// Individual source rankings still require the physical network.
    /// Only failed frequencies retry the full transpose solve.
    pub fn modal_noise_sweep(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        workers: usize,
        backend: &Backend,
    ) -> Result<ModalSweep<NoisePoint>> {
        self.validate_noise_sweep(frequencies, workers)?;
        let rhs = self.ac_rhs(Some(source))?;
        self.output_selector(output)?;
        if output.0 != output.1 {
            if let Some(cut) = ModalCut::new(self, output) {
                let request = ModalRequest {
                    frequencies,
                    workers,
                    output,
                    rhs,
                };
                let attempt = self.with_sweep(backend, Analysis::Noise, |c, bias, matrix| {
                    let thermal = crate::device::thermal_noise(c.core.temperature, 1.);
                    Ok(cut
                        .sources(c, bias)
                        .and_then(|sources| {
                            request.sweep(&cut, c, &matrix, |point| {
                                point.noise(&sources, thermal, |row| {
                                    if !c.core.traits.osdi {
                                        return Ok(0.);
                                    }
                                    c.native_noise_power(0., bias, point.hz, |r| {
                                        cut.retained(c.noise_tape_row(r))
                                            .map_or(Z::new(f64::NAN, 0.), |node| value(row, node))
                                            .into()
                                    })
                                })
                            })
                        })
                        .ok())
                })?;
                if let Some(sweep) = attempt {
                    return sweep.finish(frequencies, |grid| {
                        self.direct_noise(grid, output, source, workers, backend)
                    });
                }
            }
        }
        self.direct_noise(frequencies, output, source, workers, backend)
            .map(ModalSweep::direct)
    }
}

impl Circuit {
    pub(super) fn with_lti<T>(
        &self,
        backend: &Backend,
        run: impl FnOnce(&Self, &[f64], FrozenMatrix) -> Result<T>,
    ) -> Result<T> {
        self.reject_osdi_delay()?;
        self.with_phase_sweep(backend, run)
    }

    fn with_phase_sweep<T>(
        &self,
        backend: &Backend,
        run: impl FnOnce(&Self, &[f64], FrozenMatrix) -> Result<T>,
    ) -> Result<T> {
        self.with_sweep(backend, Analysis::Ac, run)
    }

    // Keep the operating point in DC. The transfer matrix must use the
    // same analysis as the native source densities, including modal sweeps.
    fn with_sweep<T>(
        &self,
        backend: &Backend,
        analysis: Analysis,
        run: impl FnOnce(&Self, &[f64], FrozenMatrix) -> Result<T>,
    ) -> Result<T> {
        self.with_sweep_state(|circuit| {
            let bias = circuit.operating_point(None, None, backend)?;
            let matrix =
                FrozenMatrix::freeze(circuit, 0., &bias, analysis, None, false, |_, _, _| {})?;
            run(circuit, &bias, matrix)
        })
    }

    // Same as `with_phase_sweep`, but freeze the Jacobians at a supplied
    // (time, state) pair instead of solving the DC operating point.
    fn with_frozen_state<T>(
        &self,
        t: f64,
        state: &[f64],
        run: impl FnOnce(&Self, &[f64], FrozenMatrix) -> Result<T>,
    ) -> Result<T> {
        if state.len() != self.core.init.len() {
            return Err(error(format!(
                "frozen AC state has {} rows, circuit has {}",
                state.len(),
                self.core.init.len()
            )));
        }
        if !t.is_finite() || !state.iter().all(|v| v.is_finite()) {
            return Err(error("frozen AC state must be finite"));
        }
        self.with_preserved_state(|circuit| {
            run(circuit, state, FrozenMatrix::at(circuit, t, state)?)
        })
    }

    fn named_drive(&self, source: &str) -> Result<(&str, usize)> {
        self.core
            .named_sources
            .get_key_value(&source.to_ascii_lowercase())
            .map(|(name, drive)| (name.as_str(), drive.index))
            .ok_or_else(|| error(format!("unknown independent source {source}")))
    }

    pub(super) fn drive_rows(&self, source: &str) -> Result<(Node, Node)> {
        let (_, index) = self.named_drive(source)?;
        Ok(self.source_rows(index))
    }

    /// Resolve a unit transfer or mismatch drive from the assembled circuit.
    /// Includes sources added by a front end after parsing the SPICE deck.
    pub fn xf_source(&self, name: &str) -> Result<XfSource> {
        let (name, _) = self.named_drive(name)?;
        Ok(self.source_kind(name))
    }

    fn source_kind(&self, name: &str) -> XfSource {
        if self.core.branches.contains_key(name) {
            XfSource::Voltage(name.to_owned())
        } else {
            XfSource::Current(name.to_owned())
        }
    }

    pub(super) fn source_rows(&self, index: usize) -> (Node, Node) {
        let (p, n, _) = self.core.sources[index];
        (self.residual_row(p), self.residual_row(n))
    }

    pub(super) fn ac_rhs(&self, source: Option<&str>) -> Result<Vec<Z>> {
        if let Some(name) = source {
            let mut rhs = vec![Z::default(); self.core.init.len()];
            let (p, n) = self.drive_rows(name)?;
            if p != GROUND {
                rhs[p.0] += ONE;
            }
            if n != GROUND {
                rhs[n.0] -= ONE;
            }
            return Ok(rhs);
        }
        if self.core.netlist {
            // The name map visits canonical hierarchical paths. Project
            // both pins before adding, even when they collapse to one row.
            let mut rhs = vec![Z::default(); self.core.init.len()];
            for drive in self.core.named_sources.values() {
                let (p, n) = self.source_rows(drive.index);
                if p != GROUND {
                    rhs[p.0] += drive.ac;
                }
                if n != GROUND {
                    rhs[n.0] -= drive.ac;
                }
            }
            return Ok(rhs);
        }
        self.sum_drives(
            self.core
                .named_sources
                .values()
                .map(|s| Ok((self.source_rows(s.index), s.ac))),
        )
    }

    pub(super) fn xf_rhs(&self, terms: &[(XfSource, Z)]) -> Result<Vec<Z>> {
        if terms.is_empty() {
            return Err(error("empty XF excitation"));
        }
        let (sources, drives) = self.xf_drives();
        self.sum_drives(terms.iter().map(|(source, weight)| {
            let i = source.index(&sources)?;
            let drive = &drives[i];
            let value = *weight * drive.scale;
            if !value.is_finite() {
                return Err(error("non-finite XF excitation"));
            }
            Ok((drive.rows, value))
        }))
    }

    fn sum_drives(
        &self,
        drives: impl Iterator<Item = Result<((Node, Node), Z)>>,
    ) -> Result<Vec<Z>> {
        let mut rhs = vec![Z::default(); self.core.init.len()];
        // Keep the low words of both quadratures until all sources sharing
        // a residual row have been summed in input order.
        let mut tail = vec![Z::default(); rhs.len()];
        for drive in drives {
            let ((p, n), z) = drive?;
            for (row, v) in [(p, z), (n, z * -1.)] {
                if row == GROUND {
                    continue;
                }
                let sum = &mut rhs[row.0];
                let (re, dr) = two_sum(sum.re, v.re);
                let (im, di) = two_sum(sum.im, v.im);
                *sum = Z::new(re, im);
                tail[row.0] += Z::new(dr, di);
            }
        }
        for (sum, correction) in rhs.iter_mut().zip(tail) {
            *sum += correction;
        }
        Ok(rhs)
    }

    /// Probe which complex factor path the symmetry of this circuit's AC
    /// Jacobian admits, without actually running a sweep. Passive RC/RLC blocks
    /// without asymmetric transconductance or scattering return `Ldl`;
    /// anything with a `gm` source, transmission-line delay, DC chord or
    /// nonzero wave channel falls back to `Lu` so determinism is preserved.
    pub fn ac_dispatch_kind(&self, backend: &Backend) -> Result<AcDispatchKind> {
        self.with_lti(backend, |_, _, matrix| {
            Ok(if matrix.is_complex_symmetric_candidate() {
                AcDispatchKind::Ldl
            } else {
                AcDispatchKind::Lu
            })
        })
    }

    /// Solve one AC frequency via the non-conjugate complex-symmetric LDLᵀ
    /// fast path, returning `Ok(None)` when the matrix is not a symmetric
    /// candidate or the factorisation hits a fail-closed pivot — the
    /// caller is expected to retry with the general [`Self::map_ac_frequencies`]
    /// path in that case. Preserves exact parity (`< 1e-13`) with the
    /// complex LU and fixed per-frequency op order (`0 ULP` across
    /// `1..=20` worker threads).
    pub fn ac_solve_symmetric(
        &self,
        hz: f64,
        source: Option<&str>,
        backend: &Backend,
    ) -> Result<Option<AcPoint>> {
        let rhs = self.ac_rhs(source)?;
        self.with_lti(backend, |_, _, matrix| {
            if let Some(x) = matrix.try_symmetric_complex_solve(hz, &rhs)? {
                Ok(Some(AcPoint {
                    frequency_hz: hz,
                    x,
                }))
            } else {
                Ok(None)
            }
        })
    }

    /// Solve DC and positive normal frequencies in input order.
    /// Supply a nonzero deck AC excitation or name a source to override
    /// deck excitations with one unit phasor. The callback owns each solution.
    /// Use [`Self::map_ac_frequencies_ref`] for projections that can borrow it.
    pub fn map_ac_frequencies<T: Send>(
        &self,
        frequencies: &[f64],
        source: Option<&str>,
        workers: usize,
        backend: &Backend,
        project: impl Fn(AcPoint) -> T + Sync,
    ) -> Result<Vec<T>> {
        self.map_ac_with_report(frequencies, source, workers, backend, |point| {
            project(AcPoint {
                frequency_hz: point.frequency_hz,
                x: std::mem::take(&mut point.x),
            })
        })
        .map(|s| s.points)
    }

    /// Like [`Self::map_ac_frequencies`], but linearize `G(x) + j 2πf C(x)`
    /// at a frozen `(t, state)` pair (for example an accepted transient
    /// endpoint) instead of the DC operating point. `state` uses the same
    /// row order as the DC solution.
    pub fn map_ac_frequencies_at_state<T: Send>(
        &self,
        frequencies: &[f64],
        frozen: (f64, &[f64]),
        workers: usize,
        backend: &Backend,
        project: impl Fn(AcPoint) -> T + Sync,
    ) -> Result<Vec<T>> {
        self.map_ac_points_with(frequencies, None, workers, Some(frozen), backend, |point| {
            project(AcPoint {
                frequency_hz: point.frequency_hz,
                x: std::mem::take(&mut point.x),
            })
        })
    }

    /// Like [`Self::map_ac_frequencies`], borrowing each solution so its
    /// storage can be reused as soon as the projection returns.
    pub fn map_ac_frequencies_ref<T: Send>(
        &self,
        frequencies: &[f64],
        source: Option<&str>,
        workers: usize,
        backend: &Backend,
        project: impl Fn(&AcPoint) -> T + Sync,
    ) -> Result<Vec<T>> {
        self.map_ac_with_report(frequencies, source, workers, backend, |point| {
            project(point)
        })
        .map(|s| s.points)
    }

    /// Preset-dispatched AC with per-sweep certification statistics.
    pub fn map_ac_with_report<T: Send>(
        &self,
        frequencies: &[f64],
        source: Option<&str>,
        workers: usize,
        backend: &Backend,
        project: impl Fn(&mut AcPoint) -> T + Sync,
    ) -> Result<ModalSweep<T>> {
        if self.modal_default() {
            let full = (GROUND, GROUND);
            return self.modal_ac_points(frequencies, full, source, workers, backend, project);
        }
        self.map_ac_points_with(frequencies, source, workers, None, backend, project)
            .map(ModalSweep::direct)
    }

    fn validated_ac_rhs(
        &self,
        frequencies: &[f64],
        source: Option<&str>,
        workers: usize,
    ) -> Result<Vec<Z>> {
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("AC sweep requires 1..=20 workers"));
        }
        if frequencies.is_empty() {
            return Err(error("AC requires at least one frequency"));
        }
        // Validate the entire grid before biasing or invoking any projections.
        for (i, &hz) in frequencies.iter().enumerate() {
            if !hz.is_finite() || hz < 0. {
                return Err(error(format!(
                    "AC frequency[{i}] must be finite and nonnegative (got {hz} Hz)"
                )));
            }
            if hz.is_subnormal() {
                return Err(error(format!(
                    "AC frequency[{i}] is subnormal (got {hz:?} Hz)"
                )));
            }
        }
        // Active sources can cancel exactly. Check the drives before summing,
        // and leave ac_rhs usable for sensitivities at zero AC amplitude.
        if source.is_none()
            && self
                .core
                .named_sources
                .values()
                .all(|s| s.ac == Z::default())
        {
            return Err(error(
                "AC sweep requires a nonzero AC excitation or a named unit source",
            ));
        }
        let rhs = self.ac_rhs(source)?;
        if rhs.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite sum of AC excitations"));
        }
        Ok(rhs)
    }

    fn map_ac_points_with<T: Send>(
        &self,
        frequencies: &[f64],
        source: Option<&str>,
        workers: usize,
        frozen: Option<(f64, &[f64])>,
        backend: &Backend,
        project: impl Fn(&mut AcPoint) -> T + Sync,
    ) -> Result<Vec<T>> {
        let rhs = self.validated_ac_rhs(frequencies, source, workers)?;
        let mesh = self
            .star_mesh
            .as_deref()
            .filter(|_| frozen.is_none() && !frequencies.contains(&0.));
        let rhs = match mesh {
            Some(m) => m.restrict(&rhs),
            None => rhs,
        };
        let project = |point: &mut AcPoint| {
            if let Some(m) = mesh {
                m.expand(point);
            }
            project(point)
        };
        let matrix = match frozen {
            None if self.charge_closure.is_some() && !frequencies.contains(&0.) => self
                .with_sweep_state(|c| {
                    let bias = c.ac_bias(backend)?;
                    FrozenMatrix::freeze(c, 0., &bias, Analysis::Ac, mesh, false, |_, _, _| {})
                })?,
            None => self.with_phase_sweep(backend, |_, _, matrix| Ok(matrix))?,
            Some((t, state)) => self.with_frozen_state(t, state, |_, _, matrix| Ok(matrix))?,
        };
        // Fail-closed LDLᵀ fast path. The symbolic probe rules out any
        // Jacobian that carries a dc chord, transmission-line stamp or
        // non-reciprocal transconductance, so the non-conjugate complex
        // symmetric leaf is applicable at every frequency of the sweep,
        // including DC. If any lane hits a singular pivot we drop the
        // partial result and retry the whole sweep on the general
        // complex LU below so the output stays numerically consistent.
        if let Some(points) = matrix.try_ldl_ac_sweep(frequencies, &rhs, workers, &project)? {
            return Ok(points);
        }
        Self::ac_lu(matrix, frequencies, workers, rhs, project)
    }

    fn ac_lu<T: Send>(
        matrix: FrozenMatrix,
        frequencies: &[f64],
        workers: usize,
        rhs: Vec<Z>,
        project: impl Fn(&mut AcPoint) -> T + Sync,
    ) -> Result<Vec<T>> {
        PlannedSweep::new(&matrix, frequencies).run(
            frequencies,
            workers,
            || {
                Ok(AcPoint {
                    frequency_hz: 0.,
                    x: Vec::with_capacity(rhs.len()),
                })
            },
            |point, hz, mut factors| {
                // The solve overwrites its RHS. Restore every row, including
                // zeros, before reusing this lane's storage across chunks.
                point.frequency_hz = hz;
                point.x.clone_from(&rhs);
                factors.solve(&mut point.x);
                if !point.x.iter().all(|z| z.is_finite()) {
                    return Err(error(format!("non-finite AC solution at {hz} Hz")));
                }
                Ok(project(point))
            },
        )
    }

    /// Transfer from every unit excitation to V(output.0) - V(output.1) at
    /// each frequency in Hz, including DC. Deck AC amplitudes are ignored.
    pub fn xf_sweep(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        backend: &Backend,
    ) -> Result<XfTable> {
        self.xf_sweep_with_workers(frequencies, output, SWEEP_CHUNKS, backend)
    }

    /// As `xf_sweep`, using 1 to 20 frequency workers.
    pub fn xf_sweep_with_workers(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        workers: usize,
        backend: &Backend,
    ) -> Result<XfTable> {
        if frequencies.is_empty() || !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("XF requires frequencies and 1..=20 workers"));
        }
        let selector = self.output_selector(output)?;
        let (sources, drives) = self.xf_drives();
        let matrix = self.with_lti(backend, |_, _, matrix| Ok(matrix))?;
        let points = matrix.parallel_sweep(frequencies, workers, |frequency_hz, lu, work| {
            let mut h = selector.clone();
            lu.solve_transpose(&mut h, work);
            // Each unit RHS has at most two entries. h^T b uses no conjugation.
            let gains: Vec<_> = drives.iter().map(|drive| drive.project(&h)).collect();
            if gains.iter().any(|gain| !gain.is_finite()) {
                return Err(error(format!("non-finite XF gain at {frequency_hz} Hz")));
            }
            Ok(XfPoint {
                frequency_hz,
                gains,
            })
        })?;
        Ok(XfTable { sources, points })
    }

    pub(super) fn xf_row_drive(&self, row: Node) -> XfDrive {
        XfDrive {
            rows: (self.residual_row(row), GROUND),
            scale: 1.,
        }
    }

    pub(crate) fn xf_drives(&self) -> (Vec<XfSource>, Vec<XfDrive>) {
        let mut sources = Vec::new();
        let mut drives = Vec::new();
        for (name, source) in &self.core.named_sources {
            sources.push(self.source_kind(name));
            drives.push(XfDrive {
                rows: self.source_rows(source.index),
                scale: 1.,
            });
        }
        for (i, port) in self.core.rf_ports.iter().enumerate() {
            sources.push(XfSource::RfPort(i));
            drives.push(XfDrive {
                rows: (self.residual_row(port.p), self.residual_row(port.n)),
                scale: port.z0.recip(),
            });
        }
        (sources, drives)
    }

    pub(super) fn output_selector(&self, (p, n): (Node, Node)) -> Result<Vec<Z>> {
        let mut selector = vec![Z::default(); self.core.init.len()];
        for (node, sign, role) in [(p, 1., "output"), (n, -1., "output reference")] {
            if node != GROUND {
                selector
                    .get_mut(node.0)
                    .ok_or_else(|| error(format!("invalid {role} node (row {})", node.0)))?
                    .re += sign;
            }
        }
        Ok(selector)
    }

    /// Output and input-referred PSD using one refined transpose adjoint per
    /// frequency. Both terminals of each source share a single noise realization.
    /// Supply at least one finite, positive frequency in Hz, in any order.
    pub fn noise_sweep(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        backend: &Backend,
    ) -> Result<Vec<NoisePoint>> {
        self.noise_sweep_with_workers(frequencies, output, source, SWEEP_CHUNKS, backend)
    }

    pub fn noise_sweep_with_workers(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<NoisePoint>> {
        self.noise_sweep_with_report(frequencies, output, source, workers, backend)
            .map(|s| s.points)
    }

    /// Preset-dispatched total noise with per-sweep certification statistics.
    pub fn noise_sweep_with_report(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        workers: usize,
        backend: &Backend,
    ) -> Result<ModalSweep<NoisePoint>> {
        if self.modal_default() {
            return self.modal_noise_sweep(frequencies, output, source, workers, backend);
        }
        self.direct_noise(frequencies, output, source, workers, backend)
            .map(ModalSweep::direct)
    }

    fn direct_noise(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<NoisePoint>> {
        Ok(self
            .ranked_noise_sweep(frequencies, output, source, 0, workers, backend)?
            .into_iter()
            .map(|ranked| ranked.point)
            .collect())
    }

    /// Rank individual sources by transferred output PSD at each frequency.
    /// K=0 returns totals only. Native labels include zero-based instance and
    /// descriptor indices so repeated model and source names stay distinguishable.
    /// Each `channel[i]` contribution includes all correlated waves from that channel.
    pub fn ranked_noise_sweep(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        top_k: usize,
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<RankedNoisePoint>> {
        self.noise_sweep_by(frequencies, output, source, top_k, workers, backend, None)
    }
    /// Resolve all source labels once, before parallel frequency assembly.
    pub fn grouped_noise_sweep(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        workers: usize,
        backend: &Backend,
        mut keys: impl FnMut(&[Arc<str>]) -> std::result::Result<Vec<String>, String>,
    ) -> Result<Vec<RankedNoisePoint>> {
        self.noise_sweep_by(
            frequencies,
            output,
            source,
            usize::MAX,
            workers,
            backend,
            Some(&mut keys),
        )
    }
    #[allow(clippy::too_many_arguments)]
    fn noise_sweep_by(
        &self,
        frequencies: &[f64],
        output: (Node, Node),
        source: &str,
        top_k: usize,
        workers: usize,
        backend: &Backend,
        mut group: Option<&mut GroupKeys<'_>>,
    ) -> Result<Vec<RankedNoisePoint>> {
        self.validate_noise_sweep(frequencies, workers)?;
        let input = self.drive_rows(source)?;
        let selector = self.output_selector(output)?;
        if output.0 == output.1 {
            return Err(error("noise output and reference nodes must be distinct"));
        }
        self.with_sweep(backend, Analysis::Noise, |circuit, bias, matrix| {
            let ranking = top_k != 0 || group.is_some();
            let mut labels = Vec::new();
            let sources = circuit.stationary_noise(bias, ranking.then_some(&mut labels))?;

            // A scalar total needs no persistent native table or source labels.
            let scalar = frequencies.len() == 1 && !ranking;
            let mut rows: Vec<(Node, Node)> = Vec::new();
            // The common sweep scheduler partitions frequencies exactly
            // as NoiseStreamPlan does. Subdivide only the live native tape
            // inside a chunk, keeping the pivot history across tape batches.
            let chunk_len = circuit.noise_chunk_len();

            // Bootstrap descriptor-ordered source rows and labels from a
            // single reference frequency. Tape structure (source names,
            // p/n rows, drain-gate presence) is invariant across
            // frequencies for a fixed bias, so one probe is enough even
            // when the live sub-chunk collapses to `chunk_len == 1`.
            // Every outer lane then sees the same descriptor layout.
            if !scalar {
                let probe = circuit.record_noise_tapes(bias, &frequencies[..1], workers)?;
                for (instance, tape) in probe.iter().enumerate() {
                    for (src, (name, p, n)) in tape.sources().iter().enumerate() {
                        rows.push((circuit.noise_tape_row(*p), circuit.noise_tape_row(*n)));
                        if ranking {
                            labels.push(format!("osdi[{instance}].{name}[{src}]").into());
                        }
                    }
                }
                if ranking {
                    for (i, t) in probe.iter().enumerate() {
                        if t.drain_gate.is_some() {
                            labels.push(format!("osdi[{i}].corl").into());
                        }
                    }
                    labels.extend(
                        (0..circuit.channels.len()).map(|i| format!("channel[{i}]").into()),
                    );
                }
            }
            let groups = if let Some(keys) = group.take() {
                let keys = keys(&labels).map_err(error)?;
                if keys.len() != labels.len() {
                    return Err(error("missing noise group keys"));
                }
                Some(NoiseGroups::new(keys))
            } else {
                None
            };
            let (names, slots): (&Vec<Arc<str>>, Option<&[usize]>) = groups
                .as_ref()
                .map_or((&labels, None), |g| (&g.names, Some(g.slot.as_slice())));

            let sweep = PlannedSweep::new(&matrix, frequencies);
            sweep.run_chunks(
                frequencies,
                workers,
                || Ok((AdjointWork::default(), Vec::with_capacity(names.len()), Vec::new())),
                |(scratch, contributions, grid), lane, coarse_freqs, acc| {
                    for sub_chunk in coarse_freqs.chunks(chunk_len) {
                        // Only the native tapes need a strictly increasing
                        // grid. Keep the requested order (including repeats)
                        // for the matrix sweep.
                        let sorted = (chunk_len != usize::MAX
                            && !sub_chunk.is_sorted_by(|a, b| a < b))
                        .then(|| {
                            grid.clear();
                            grid.extend_from_slice(sub_chunk);
                            grid.sort_unstable_by(f64::total_cmp);
                            grid.dedup();
                            grid.as_slice()
                        });
                        let native = if scalar {
                            Vec::new()
                        } else {
                            circuit.record_noise_tapes(
                                bias,
                                sorted.unwrap_or(sub_chunk),
                                1,
                            )?
                        };
                        for (index, &hz) in sub_chunk.iter().enumerate() {
                            let (h, scattering): (_, &[Vec<Z>]) = match sweep.at(lane, hz)? {
                                Factors::Pivoted(lane) => {
                                    let adjoint = scratch.general.get_or_insert_with(|| NoiseAdjointScratch::new(selector.len()));
                                    (adjoint.solve(&lane.lu, matrix.noise_tails(hz), &selector, &mut lane.work)?, &lane.scattering)
                                }
                                Factors::Planned(plan, factors, work) => {
                                    (plan.adjoint(factors, hz, &selector, work, scratch)?, &[])
                                }
                            };
                            let transfer = |p, n| {
                                noise_weight(h, p).difference(noise_weight(h, n)).power()
                            };
                            contributions.clear();
                            if slots.is_some() {
                                contributions.extend((0..names.len()).map(|i| (i, 0.)));
                            }
                            let mut next = 0;
                            let mut add = |value: f64| {
                                if let Some(slots) = slots {
                                    contributions[slots[next]].1 += value;
                                    next += 1;
                                } else if ranking {
                                    contributions.push((contributions.len(), value));
                                }
                            };
                            let mut contribute = |p, n, density| {
                                let power = transfer(p, n).weighted(density).value();
                                add(power);
                                power
                            };
                            let mut power: f64 = sources
                                .iter()
                                .map(|src| Ok(contribute(src.p, src.n, src.density(hz)?)))
                                .sum::<Result<f64>>()?;
                            // The streaming native kernel materializes |H|².
                            // Use it only when every possible row difference
                            // can be squared directly.
                            let (scalar_tapes, scalar_rows);
                            let (native_ref, rows_ref) = if scalar
                                && chunk_len != usize::MAX
                                && !h.iter().all(ComplexSum::direct_power_range)
                            {
                                scalar_tapes =
                                    circuit.record_noise_tapes(bias, sub_chunk, 1)?;
                                scalar_rows = scalar_tapes
                                    .iter()
                                    .flat_map(|tape| tape.sources())
                                    .map(|(_, p, n)| {
                                        (
                                            circuit.noise_tape_row(*p),
                                            circuit.noise_tape_row(*n),
                                        )
                                    })
                                    .collect::<Vec<_>>();
                                (&scalar_tapes, &scalar_rows)
                            } else {
                                (&native, &rows)
                            };
                            power = if scalar && native_ref.is_empty() {
                                circuit.native_noise_power(power, bias, hz, |r| {
                                    noise_weight(h, circuit.noise_tape_row(r))
                                })?
                            } else {
                                let tape_index = sorted.as_ref().map_or(index, |grid| {
                                    grid.partition_point(|&frequency| frequency < hz)
                                });
                                let psds = native_ref
                                    .iter()
                                    .flat_map(|tape| tape.densities(tape_index).unwrap());
                                power
                                    + rows_ref
                                        .iter()
                                        .zip(psds)
                                        .map(|(&(p, n), &psd)| contribute(p, n, psd))
                                        .fold(0., |sum, power| sum + power)
                            };
                            for pair in native_ref.iter().filter_map(|t| t.drain_gate) {
                                let p = circuit.pair_transfer(pair, h, hz).norm2();
                                add(p);
                                power += p;
                            }
                            for (channel, s) in circuit.channels.iter().zip(scattering.iter()) {
                                let modes =
                                    channel.noise_modes(s, circuit.core.temperature)?;
                                let channel_power = modes
                                    .iter()
                                    .map(|m| wave_transfer(h, &channel.waves, m).norm2())
                                    .sum::<f64>();
                                add(channel_power);
                                power += channel_power;
                            }
                            let gain2 = transfer(input.0, input.1);
                            if !power.is_finite() {
                                return Err(error(format!(
                                    "non-finite output noise PSD at {hz} Hz"
                                )));
                            }
                            if !gain2.is_positive_finite() {
                                return Err(error(format!(
                                    "undefined noise input referral at {hz} Hz: zero or non-finite gain from {source}"
                                )));
                            }
                            let input_psd =
                                crate::complex::ScaledPower::from(power).ratio(gain2);
                            if !input_psd.is_finite() {
                                return Err(error(format!(
                                    "non-finite noise input referral for {source} at {hz} Hz"
                                )));
                            }
                            let rank = |a: &(usize, f64), b: &(usize, f64)| {
                                b.1.total_cmp(&a.1).then(a.0.cmp(&b.0))
                            };
                            if contributions.len() > top_k {
                                contributions.select_nth_unstable_by(top_k, rank);
                                contributions.truncate(top_k);
                            }
                            contributions.sort_unstable_by(rank);
                            if slots.is_some() {
                                let residual =
                                    power - contributions.iter().map(|x| x.1).sum::<f64>();
                                let bound = (next + 1) as f64 * 8. * f64::EPSILON
                                    * power.max(f64::MIN_POSITIVE);
                                if residual.abs() > bound || !residual.is_finite() {
                                    return Err(error(
                                        "grouped noise exceeds rounding bound",
                                    ));
                                }
                            }
                            let point = RankedNoisePoint {
                                point: NoisePoint {
                                    frequency_hz: hz,
                                    output_psd: power,
                                    input_psd,
                                },
                                contributors: contributions
                                    .iter()
                                    .map(|&(i, psd)| (names[i].clone(), psd))
                                    .collect(),
                            };
                            acc.push(point);
                        }
                    }
                    Ok(())
                },
            )
        })
    }

    fn pair_transfer(&self, pair: zams_osdi::DrainGate, h: &[ComplexSum], hz: f64) -> Z {
        crate::noise::PairGain::new(pair, |r| noise_weight(h, self.noise_tape_row(r))).at(hz)
    }

    pub(crate) fn noise_tape_row(&self, row: u32) -> Node {
        if row == zams_osdi::abi::GROUND {
            GROUND
        } else {
            self.residual_row(Node(row as usize))
        }
    }

    pub(super) fn validate_noise_sweep(&self, frequencies: &[f64], workers: usize) -> Result<()> {
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("noise sweep requires 1..=20 workers"));
        }
        if frequencies.is_empty() {
            return Err(error(
                "noise requires positive finite frequencies (empty grid)",
            ));
        }
        for (i, &hz) in frequencies.iter().enumerate() {
            if !hz.is_finite() || hz <= 0. {
                return Err(error(format!(
                    "noise requires positive finite frequencies (frequency[{i}]={hz} Hz)"
                )));
            }
        }
        for (present, kind) in [
            (!self.drivers.is_empty(), "mixed-signal driver"),
            (!self.norton_drives.is_empty(), "Norton port"),
        ] {
            if present {
                return Err(error(format!("unsupported noise model for {kind}")));
            }
        }
        Ok(())
    }

    /// Total native OSDI noise-source population across every device arena,
    /// or `0` when the matrix has no native osdi state. Used both by the
    /// native density table sizer and by the two-axis streaming plan.
    pub fn noise_source_count(&self) -> usize {
        let workspace = self.workspace.lock().unwrap();
        let Some(native) = &workspace.native else {
            return 0;
        };
        let pool = native.pool.lock().unwrap();
        pool.devices
            .iter()
            .map(|arena| arena.noise_source_count())
            .sum()
    }

    // Bound the live native density table to 8 MiB (or one frequency for
    // circuits larger than that). Reuse labels across batches of up to 256
    // frequencies. Non-native sweeps need no density table.
    fn noise_chunk_len(&self) -> usize {
        let sources = self.noise_source_count();
        if sources == 0 {
            return usize::MAX;
        }
        (1usize << 20)
            .checked_div(sources)
            .unwrap_or(usize::MAX)
            .clamp(1, 256)
    }

    /// Two-axis bounded-RAM sweep plan for the noise path. Returns `None`
    /// for non-native matrices (no density table to bound) and for empty
    /// frequency grids. The plan's `freq_chunks().len()` is always
    /// `min(n_freqs, SWEEP_CHUNKS)`, independent of the noise-source
    /// population — it never collapses at the 49,933 / 52,429 / 524,289 /
    /// 1,000,000 source cliffs that the coupled `chunk_count` logic hit.
    pub fn noise_stream_plan(&self, n_freqs: usize) -> Option<NoiseStreamPlan> {
        if n_freqs == 0 {
            return None;
        }
        let sources = self.noise_source_count();
        if sources == 0 {
            return None;
        }
        // One `f64` density per source per retained frequency sample.
        NoiseStreamPlan::build(n_freqs, sources, std::mem::size_of::<f64>()).ok()
    }

    // Keep external terminations separate from the DUT covariance used by SP.
    // The Norton and series forms inject current and voltage respectively.
    pub(super) fn port_noise(
        &self,
    ) -> impl Iterator<Item = (Option<&super::sens::SeriesPort>, BiasNoise)> {
        use crate::device::thermal_noise;
        let source = |p, n, white| BiasNoise {
            p: self.residual_row(p),
            n: self.residual_row(n),
            white,
            flicker: PowerLaw::default(),
        };
        let norton = self.core.rf_ports.iter().map(move |port| {
            (
                None,
                source(port.p, port.n, thermal_noise(port.noise_kelvin, port.z0)),
            )
        });
        let series = self.core.sens_devices.ports.iter().map(move |port| {
            (
                Some(port),
                source(port.row, GROUND, thermal_noise(port.kelvin, 1.) * port.z0),
            )
        });
        norton.chain(series)
    }

    /// Port name, residual rows and one-sided thermal density, including silent ports.
    /// Norton ports come first in sweep order, followed by series voltage ports.
    /// Only anonymous Norton ports lack a name.
    pub fn rf_port_noise(&self) -> impl Iterator<Item = (Option<&str>, (Node, Node, f64))> {
        self.port_noise().enumerate().map(move |(i, (series, s))| {
            let name = match series {
                Some(port) => Some(port.name.as_str()),
                None => self.core.rf_port_names.get(&i).map(String::as_str),
            };
            (name, (s.p, s.n, s.white))
        })
    }

    pub(super) fn stationary_noise(
        &self,
        bias: &[f64],
        mut labels: Option<&mut Vec<Arc<str>>>,
    ) -> Result<Vec<BiasNoise>> {
        let mut sources = self.noise_at_bias(bias, labels.as_deref_mut())?;
        self.append_port_noise(&mut sources, labels)?;
        Ok(sources)
    }

    pub(super) fn append_port_noise(
        &self,
        sources: &mut Vec<BiasNoise>,
        mut labels: Option<&mut Vec<Arc<str>>>,
    ) -> Result<()> {
        for (i, (port, source)) in self.port_noise().enumerate() {
            if source.white == 0. {
                continue;
            }
            if !source.white.is_finite() {
                return Err(error("non-finite RF port noise density"));
            }
            if let Some(labels) = &mut labels {
                labels.push(port.map_or_else(
                    || format!("port[{i}]").into(),
                    |p| Arc::from(p.name.as_str()),
                ));
            }
            sources.push(source);
        }
        Ok(())
    }

    pub(super) fn noise_at_bias(
        &self,
        bias: &[f64],
        labels: Option<&mut Vec<Arc<str>>>,
    ) -> Result<Vec<BiasNoise>> {
        self.bias_sources(bias, labels, true)
    }

    /// Smooth switch names and the nonlinear conductance stamps added at
    /// build time, in parallel with their named off-state contacts.
    pub fn smooth_switch_noise_indices(&self) -> impl Iterator<Item = (&str, usize)> {
        let devices = &self.core.smooth_switch_devices;
        self.core.sens_devices.iter().filter_map(move |(name, d)| {
            let super::sens::Device::Switch(index) = d else {
                return None;
            };
            // The builder registers these in switch index order.
            let i = devices.binary_search_by_key(index, |&(s, _)| s).ok()?;
            Some((name.as_str(), devices[i].1))
        })
    }

    /// Named MOS1 noise contributors, including private series resistors.
    pub fn mos1_noise_indices(
        &self,
    ) -> impl Iterator<Item = (&str, usize, std::ops::Range<usize>)> {
        self.core.sens_devices.iter().filter_map(|(name, d)| {
            if let super::sens::Device::Mos1(_, _, stamps) = d {
                Some((name.as_str(), stamps.channel, stamps.series.clone()))
            } else {
                None
            }
        })
    }

    fn bias_sources(
        &self,
        bias: &[f64],
        mut labels: Option<&mut Vec<Arc<str>>>,
        model_flicker: bool,
    ) -> Result<Vec<BiasNoise>> {
        let mut sources = Vec::new();
        let mut push = |p: Node,
                        n: Node,
                        white: f64,
                        flicker: PowerLaw,
                        label: std::fmt::Arguments<'_>|
         -> Result<()> {
            if !super::valid_noise_nodes(p, n, bias.len())
                || !white.is_finite()
                || white < 0.
                || !flicker.pwr.is_finite()
                || flicker.pwr < 0.
            {
                return Err(error("invalid noise source density"));
            }
            sources.push(BiasNoise {
                p: self.residual_row(p),
                n: self.residual_row(n),
                white,
                flicker,
            });
            if let Some(labels) = &mut labels {
                labels.push(label.to_string().into());
            }
            Ok(())
        };
        for i in 0..self.core.resistors.len() {
            let (p, n, density) = self.resistor_noise(i);
            push(
                p,
                n,
                density,
                if model_flicker {
                    self.resistor_flicker(i, bias)
                } else {
                    PowerLaw::default()
                },
                format_args!("resistor[{i}]"),
            )?;
        }
        for (i, s) in self.switches.iter().enumerate() {
            let (p, n, power) = self.switch_noise(i, s);
            push(
                p,
                n,
                power,
                PowerLaw::default(),
                format_args!("switch[{i}]"),
            )?;
        }
        for (i, d) in self.core.diodes.iter().enumerate() {
            let current = d.current(bias);
            let flicker = if !model_flicker || d.kf == 0. {
                0.
            } else {
                d.kf * detmath::pow(current.abs(), d.af)
            };
            push(
                d.p,
                d.n,
                crate::device::shot_noise(current),
                PowerLaw {
                    pwr: flicker,
                    exp: if !model_flicker || d.kf == 0. { 0. } else { 1. },
                },
                format_args!("diode[{i}]"),
            )?;
        }
        for (i, d) in self.core.devices.iter().enumerate() {
            let local = terminal_bias(d.0.as_ref(), bias);
            for (j, (p, n, psd)) in d.0.white_noise_sources(&local)?.into_iter().enumerate() {
                push(
                    p,
                    n,
                    psd,
                    PowerLaw::default(),
                    format_args!("device[{i}].source[{j}]"),
                )?;
            }
            if !model_flicker && d.0.model_flicker() {
                continue;
            }
            for (j, (p, n, law)) in d
                .flicker_sources(&local, bias.len())?
                .into_iter()
                .enumerate()
            {
                push(p, n, 0., law, format_args!("device[{i}].flicker[{j}]"))?;
            }
        }

        if let Some(labels) = labels {
            for (name, device) in &self.core.sens_devices {
                use super::sens::Device;
                let index = match *device {
                    Device::Resistor(i, ..) | Device::DiodeSeries(i, _) => i,
                    Device::Switch(i) => self.core.resistors.len() + i,
                    Device::Diode { index, .. } => {
                        self.core.resistors.len() + self.switches.len() + index
                    }
                    _ => continue,
                };
                labels[index] = name.as_str().into();
            }
        }

        Ok(sources)
    }

    pub(super) fn hb_local_noise(
        &self,
        bias: &[f64],
        model_flicker: bool,
        mut ids: Option<&mut Vec<Arc<str>>>,
    ) -> Result<Vec<crate::floquet::NoiseSource>> {
        use crate::floquet::{NoiseSource, NoiseSpectrum};
        let mut sources = Vec::new();
        // Assign identity before dropping phase-silent densities.
        let mut labels = Vec::new();
        let mut local =
            self.bias_sources(bias, ids.is_some().then_some(&mut labels), model_flicker)?;
        self.append_port_noise(&mut local, ids.is_some().then_some(&mut labels))?;
        for (i, s) in local.into_iter().enumerate() {
            let white = if s.flicker.exp == 0. {
                s.density(1.)?
            } else {
                s.white
            };
            if white != 0. {
                if let Some(ids) = &mut ids {
                    ids.push(labels[i].clone())
                }
                sources.push(NoiseSource::between(s.p, s.n, NoiseSpectrum::White(white)));
            }
            if s.flicker.exp != 0. {
                if let Some(ids) = &mut ids {
                    ids.push(labels[i].clone())
                }
                sources.push(NoiseSource::between(
                    s.p,
                    s.n,
                    NoiseSpectrum::PowerLaw(s.flicker),
                ));
            }
        }
        Ok(sources)
    }

    /// One-sided white power projected onto an interval's residual adjoint.
    pub(crate) fn phase_noise_power(&self, t: f64, bias: &[f64], current: &[f64]) -> Result<f64> {
        if self.has_diode_flicker() {
            return Err(error(
                "phase diffusion does not support diode 1/f noise (nonzero KF)",
            ));
        }
        let mut power = 0.;
        for src in self.stationary_noise(bias, None)? {
            if src.flicker.pwr > 0. {
                return Err(error(
                    "phase diffusion does not support nonzero device flicker noise",
                ));
            }
            let gain = crate::voltage(current, src.p) - crate::voltage(current, src.n);
            power += Z::new(gain, 0.).power().weighted(src.white).value();
        }
        Ok(power + self.native_phase_noise_power(t, bias, current)?)
    }

    fn record_noise_tapes<'g>(
        &self,
        bias: &[f64],
        frequencies: &'g [f64],
        workers: usize,
    ) -> Result<Vec<zams_osdi::NoiseTape<'g>>> {
        let workspace = self.workspace.lock().unwrap();
        let Some(native) = &workspace.native else {
            return Ok(Vec::new());
        };
        let mut pool = native.pool.lock().unwrap();
        let mut jobs: Vec<_> = pool.devices.iter_mut().map(|arena| (arena, None)).collect();
        parallel(&mut jobs, workers, 1, |_, (arena, tape)| {
            let local: Vec<_> = arena
                .scatter()
                .local_to_external
                .iter()
                .map(|&row| bias[row as usize])
                .collect();
            *tape = Some(
                arena
                    .noise_tape(&local, frequencies)
                    .map_err(super::osdi::native_error)?,
            );
            Ok(())
        })?;
        Ok(jobs.into_iter().map(|(_, tape)| tape.unwrap()).collect())
    }

    /// Bidirectional Tian return ratio at a series zero-volt probe. The DC loop
    /// stays closed. Only the probe drives the two small-signal experiments.
    pub fn stb_sweep(
        &self,
        frequencies: &[f64],
        probe: &str,
        backend: &Backend,
    ) -> Result<Vec<StabilityPoint>> {
        self.stb_sweep_with_workers(frequencies, probe, SWEEP_CHUNKS, backend)
    }

    pub fn stb_sweep_with_workers(
        &self,
        frequencies: &[f64],
        probe: &str,
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<StabilityPoint>> {
        self.loop_gain(frequencies, probe, workers, backend, false)
    }

    /// Directed double-injection gain. Insert the positive terminal on the
    /// return side and the negative terminal on the drive side. Reciprocal
    /// feedthrough cancels in (Y12 - Y21)/(Y11 + Y22 + 2 Y21).
    pub fn directed_stb_sweep(
        &self,
        frequencies: &[f64],
        probe: &str,
        backend: &Backend,
    ) -> Result<Vec<StabilityPoint>> {
        self.directed_stb_sweep_with_workers(frequencies, probe, SWEEP_CHUNKS, backend)
    }

    pub fn directed_stb_sweep_with_workers(
        &self,
        frequencies: &[f64],
        probe: &str,
        workers: usize,
        backend: &Backend,
    ) -> Result<Vec<StabilityPoint>> {
        self.loop_gain(frequencies, probe, workers, backend, true)
    }

    // A dependent voltage source needs its output KCL to determine its
    // branch current. Leave that row intact in the probe remainder.
    pub(crate) fn voltage_driven(&self, terminal: Node, probe: Node) -> bool {
        self.core.kvl.iter().any(|law| {
            let (_, _, a, b, _) = self.core.linear_branches[law.voltage_term];
            law.row != probe && law.is_voltage_source && (a == terminal || b == terminal)
        })
    }

    /// DC operating point and ideal supplies excluded from the signal graph.
    pub fn feedback_bias(&self) -> Result<FeedbackBias> {
        self.with_lti(&Backend::Auto, |c, bias, _| {
            Ok(FeedbackBias {
                x: bias.to_vec(),
                pinned: c.pinned_supplies(bias.len()),
            })
        })
    }

    pub(crate) fn passive_loop(&self) -> bool {
        self.core.passive_rlc
    }
    pub(crate) fn pinned_supplies(&self, dim: usize) -> Vec<bool> {
        self.pinned_supplies_except(dim, None)
    }

    pub(crate) fn pinned_supplies_except(
        &self,
        dim: usize,
        open_branch: Option<Node>,
    ) -> Vec<bool> {
        // Ideal sources impose equal incremental voltages at their terminals.
        // Only the component containing ground is fixed. Keep a signal path
        // wherever another element senses the branch current.
        let owner = self.exclusive_branches();
        let mut fixed = super::circuit_components::Components::new(dim + 1);
        for (law, _) in self.startup_voltage_sources() {
            if Some(law.row) == open_branch || owner[law.row.0].is_none() {
                continue;
            }
            let (_, _, a, b, _) = self.core.linear_branches[law.voltage_term];
            let [p, n] = [a, b].map(|node| self.residual_row(node).0.min(dim));
            fixed.join(p, n);
        }
        let ground = fixed.root(dim);
        (0..dim).map(|row| fixed.root(row) == ground).collect()
    }

    pub(crate) fn stability_probe(
        &self,
        probe: &str,
    ) -> Result<(Node, Node, Node, &super::Source)> {
        let source = self
            .core
            .named_sources
            .get(&probe.to_ascii_lowercase())
            .ok_or_else(|| error(format!("unknown independent source {probe}")))?;
        let kvl = self
            .core
            .kvl
            .iter()
            .find(|k| k.source == Some(source.index))
            .ok_or_else(|| error("STB probe must be an independent voltage source"))?;
        let branch = kvl.row;
        let (_, _, p, n, _) = self.core.linear_branches[kvl.voltage_term];
        let (p, n) = (self.residual_row(p), self.residual_row(n));
        let waveform = &self.core.sources[source.index].2;
        if p == GROUND || n == GROUND || p == n {
            return Err(error(
                "STB requires a zero-volt probe between distinct non-ground ports",
            ));
        }
        if kvl.control_term.is_some() {
            return Err(error("STB probe must be an independent voltage source"));
        }
        if self.branch_used_by_other_element(kvl) {
            return Err(error(
                "STB probe branch current is used by another circuit element",
            ));
        }
        Ok((branch, p, n, waveform))
    }

    /// Check the DC STB probe and its branch users without solving for a bias.
    pub fn validate_stb_probe(&self, probe: &str) -> Result<()> {
        self.dc_stability_probe(probe).map(|_| ())
    }

    fn dc_stability_probe(&self, probe: &str) -> Result<(Node, Node, Node)> {
        let (branch, p, n, waveform) = self.stability_probe(probe)?;
        if waveform.value(0.) != 0. {
            return Err(error(
                "STB requires a zero-volt probe between distinct non-ground ports",
            ));
        }
        Ok((branch, p, n))
    }

    // A weak ground tie turns even the rounding of a summed diagonal
    // into an apparent return current. Recover the low words once per
    // sweep, only at coordinates owned entirely by fixed linear stamps.
    fn directed_tails(&self, matrix: &FrozenMatrix) -> Vec<DirectedTail> {
        if self.core.reciprocal_rlc {
            return Vec::new();
        }
        #[derive(Clone, Copy, Default)]
        struct Slot {
            sum: ComplexSum,
            has_g: bool,
            has_c: bool,
            excluded: bool,
        }

        let pattern = &matrix.pattern;
        let mut slots = vec![Slot::default(); matrix.conductance.len()];
        let index = |row, col: Node| {
            let row = self.residual_row(row);
            if row == GROUND || col == GROUND {
                return None;
            }
            let range = pattern.column(col.0);
            let k = pattern.row_idx[range.clone()].binary_search(&row.0).ok()?;
            Some(range.start + k)
        };
        // Use the assembly support even when a device derivative happens
        // to vanish at this bias or rounds away beside a linear term.
        let mut exclude = |row, col| {
            if let Some(k) = index(row, col) {
                slots[k].excluded = true;
            }
        };
        super::ContactStencils::new(&self.core, &self.switches, &self.drivers).visit_flow_slots(
            &self.core,
            None,
            &mut exclude,
        );
        for device in &self.core.devices {
            device.jacobian_support(|_, row, col| exclude(row, col));
        }
        for delay in &matrix.line_delays {
            for &(k, _) in &delay.slots {
                slots[k].excluded = true;
            }
        }
        for &k in matrix.channel_slots.iter().flatten() {
            slots[k].excluded = true;
        }
        for &(k, _) in &matrix.dc_chords {
            slots[k].excluded = true;
        }

        let mut stamp = |p, n, c, d, value: Z| {
            for (row, col, sign) in super::CircuitBuilder::quad(p, n, c, d, 1.) {
                if let Some(k) = index(row, col) {
                    slots[k].sum.add(value * sign);
                    slots[k].has_g |= value.re != 0.;
                    slots[k].has_c |= value.im != 0.;
                }
            }
        };
        for &(p, n, c, d, g) in &self.core.linear_branches {
            stamp(p, n, c, d, Z::new(g, 0.));
        }
        for &(p, n, c) in &self.core.capacitors {
            stamp(p, n, p, n, Z::new(0., c));
        }
        let mut tails = Vec::new();
        for col in 0..pattern.n {
            for k in pattern.column(col) {
                let slot = &slots[k];
                if slot.excluded {
                    continue;
                }
                // Sequential assembly can differ from the rounded compensated
                // sum. Subtract the frozen value before adding the low word.
                // Leave unreplayed terms (e.g. winding flux) intact.
                let assembled = Z::new(matrix.conductance[k], matrix.capacitance[k]);
                let residual = slot.sum.difference(assembled.into());
                let g = if slot.has_g { residual.re } else { 0. };
                let c = if slot.has_c { residual.im } else { 0. };
                // Even an exactly represented C can lose bits at frequency.
                if g != 0. || c != 0. || matrix.capacitance[k] != 0. {
                    tails.push(DirectedTail { k, col, g, c });
                }
            }
        }
        tails
    }

    fn loop_gain(
        &self,
        frequencies: &[f64],
        probe: &str,
        workers: usize,
        backend: &Backend,
        directed: bool,
    ) -> Result<Vec<StabilityPoint>> {
        self.reject_osdi_delay()?;
        let ports = self.dc_stability_probe(probe)?;
        self.with_lti(backend, |circuit, _, matrix| {
            let tails = if directed {
                circuit.directed_tails(&matrix)
            } else {
                Vec::new()
            };
            PlannedSweep::new(&matrix, frequencies).run(
                frequencies,
                workers,
                || Ok(vec![Z::default(); matrix.pattern.n]),
                |rhs, hz, factors| {
                    // In a reciprocal RLC network Y12 = Y21 identically. Avoid
                    // subtracting two rounded solves and assigning phase to noise.
                    if directed && self.core.reciprocal_rlc {
                        return Ok(StabilityPoint {
                            frequency_hz: hz,
                            return_ratio: Z::default(),
                        });
                    }
                    let kind = if directed {
                        Injection::Directed(&tails)
                    } else {
                        Injection::Tian
                    };
                    StabilityPoint::inject(ports, kind, hz, rhs, factors, &matrix)
                },
            )
        })
    }

    /// Bidirectional Tian gain at an accepted transient (time, MNA state).
    /// The caller checks settlement. Use the live simulator circuit so that
    /// accepted switch positions and native device histories are retained.
    /// Frequencies must be increasing. Only in-band crossings are reported.
    /// The worker count (1..=20) controls scheduling, never the chunk grid.
    /// A growing closed-loop pole or a nonpositive margin fails the check.
    /// A pass needs a resolved pole count and unity crossing. Pole counting
    /// covers lumped, DC-regular systems with at most 256 storage columns.
    /// Resolve narrow resonances on the supplied grid, as for `stb_values`.
    pub fn stb_sweep_at_state(
        &self,
        frequencies: &[f64],
        probe: &str,
        (t, state): (f64, &[f64]),
        workers: usize,
    ) -> Result<FrozenStability> {
        if frequencies.is_empty()
            || frequencies
                .iter()
                .any(|f| !f.is_finite() || *f < 0. || f.is_subnormal())
            || frequencies.windows(2).any(|w| w[0] >= w[1])
        {
            return Err(error(
                "frozen STB requires increasing finite nonnegative frequencies",
            ));
        }
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("frozen STB requires 1..=20 workers"));
        }
        if !t.is_finite() || t < 0. {
            return Err(error("invalid frozen STB time"));
        }
        let (branch, p, n, source) = self.stability_probe(probe)?;
        if source.value(0.) != 0. || source.value(t) != 0. {
            return Err(error(
                "STB probe must be zero volts at DC and at the snapshot",
            ));
        }
        let matrix = self.with_frozen_state(t, state, |_, _, matrix| Ok(matrix))?;
        if matrix
            .conductance
            .iter()
            .chain(&matrix.capacitance)
            .any(|x| !x.is_finite())
        {
            return Err(error("non-finite frozen STB Jacobian"));
        }
        let scratch = || vec![Z::default(); state.len()];
        let sweep = PlannedSweep::new(&matrix, frequencies);
        let sample = |rhs: &mut Vec<Z>, hz, factors: Factors<'_>| {
            StabilityPoint::inject(
                (branch, p, n),
                Injection::FrozenTian,
                hz,
                rhs,
                factors,
                &matrix,
            )
        };
        let points = sweep.run(frequencies, workers, || Ok(scratch()), sample)?;
        if points
            .iter()
            .all(|p| p.return_ratio.abs() <= 8. * f64::EPSILON)
        {
            return Err(error("open STB probe or unresolved loop gain"));
        }
        let mut rhs = scratch();
        let mut lane = sweep.lane();
        let poles = sweep.rhp_poles(&mut lane, self.fixed_capacitors())?;
        // The adaptive sampler has its own pivot history, independent of DC.
        lane.start_chunk();
        let refine = |hz| sample(&mut rhs, hz, sweep.at(&mut lane, hz)?);
        FrozenStability::measure(points, poles, refine)
    }
}

struct DirectedTail {
    k: usize,
    col: usize,
    g: f64,
    c: f64,
}

enum Injection<'a> {
    Directed(&'a [DirectedTail]),
    Tian,
    FrozenTian,
}

impl StabilityPoint {
    fn inject(
        (branch, p, n): (Node, Node, Node),
        kind: Injection<'_>,
        hz: f64,
        rhs: &mut [Z],
        mut factors: Factors<'_>,
        matrix: &FrozenMatrix,
    ) -> Result<Self> {
        // Each lane reuses one RHS for all injections and frequencies.
        let mut stamp = Vec::new();
        let mut solve = |row: Node, refine: bool| {
            rhs.fill(Z::default());
            rhs[row.0] = ONE;
            factors.solve(rhs);
            if refine {
                // In a nearly unilateral two-port, permutation-dependent
                // cancellation can swamp a tiny reverse transadmittance.
                // Recover the low words before taking the Tian quotient.
                if stamp.is_empty() {
                    stamp.resize(matrix.conductance.len(), Z::default());
                    matrix.stamp_at(hz, &mut stamp, &mut Vec::new())?;
                }
                let mut residual = vec![ComplexSum::default(); rhs.len()];
                residual[row.0].add(ONE);
                // A weak return can amplify the error of the correction
                // solve itself. Update the compensated residual with each
                // increment before it is lost in the large common mode.
                let mut increment = rhs.to_vec();
                for _ in 0..3 {
                    for (j, col) in matrix.pattern.col_ptr.windows(2).enumerate() {
                        for k in col[0]..col[1] {
                            residual[matrix.pattern.row_idx[k]]
                                .add_product(stamp[k] * -1., increment[j]);
                        }
                    }
                    if let Injection::Directed(tails) = kind {
                        for &DirectedTail { k, col, g, c } in tails {
                            // Match both rounded products in stamp_at, retaining
                            // their errors as well as the low word of the C sum.
                            let cap = matrix.capacitance[k];
                            let cf = cap * hz;
                            let tau = std::f64::consts::TAU;
                            let imag = two_prod_err(cf, tau, cf * tau)
                                + (two_prod_err(cap, hz, cf) + c * hz) * tau;
                            residual[matrix.pattern.row_idx[k]]
                                .add_product(Z::new(-g, -imag), increment[col]);
                        }
                    }
                    for (d, r) in increment.iter_mut().zip(&residual) {
                        *d = r.value();
                    }
                    factors.solve(&mut increment);
                    let mut small = true;
                    for (v, &d) in rhs.iter_mut().zip(&increment) {
                        small = small && d.abs() <= detmath::sqrt(f64::EPSILON) * v.abs();
                        *v += d;
                    }
                    if small || !matches!(kind, Injection::Directed(_)) {
                        break;
                    }
                }
            }
            if matches!(kind, Injection::FrozenTian) && rhs.iter().any(|z| !z.is_finite()) {
                return Err(error(format!("non-finite STB injection at {hz} Hz")));
            }
            Ok([rhs[p.0], rhs[n.0], rhs[branch.0]])
        };
        // A unit voltage across the probe, then 1 A into p with it shorted.
        // The current injection can lift the entire circuit by the
        // impedance of its only ground tie. A small directed gain gives
        // no bound on this common mode. Refine both responses before
        // subtracting, including in the stop band.
        let directed = matches!(kind, Injection::Directed(_));
        let [vp, vn, iv] = solve(branch, directed)?;
        let [_, _, ib] = solve(p, directed)?;
        // S = sum(Y) for the opened two-port. The experiments give
        // Vp=(Y12+Y22)/S, Vn=-(Y11+Y21)/S, Ib=(Y21+Y22)/S.
        // Read Vn directly so the directed denominator never needs 1-k.
        let return_ratio = if directed {
            let numerator = vp - ib;
            let ratio = numerator / (ib - vn);
            // A DC open can leave a few ulps of cancellation error
            // that would seed phase unwrapping at -180 degrees.
            // Require both a negligible ratio and cancellation in
            // the two solves so a resolved weak gain keeps its sign.
            const ROUNDOFF: f64 = 8. * f64::EPSILON;
            if hz == 0.
                && ratio.abs() <= ROUNDOFF
                && numerator.abs() <= ROUNDOFF * vp.abs().max(ib.abs())
            {
                Z::default()
            } else {
                ratio
            }
        } else {
            // Bidirectional Tian ratio. A current injection at n gives the
            // complementary branch response -(Y11+Y12)/S directly.
            let [_, vs, ineg] = solve(n, false)?;
            let (mut ratio, diagonal) = Self::tian_parts([vp, vn, iv], [ib, ineg, vs]);
            if matches!(kind, Injection::Tian) && ratio.abs() * detmath::sqrt(f64::EPSILON) > 1. {
                let first = solve(branch, true)?;
                let [_, _, ib] = solve(p, true)?;
                let [_, vs, ineg] = solve(n, true)?;
                ratio = Self::tian_parts(first, [ib, ineg, vs]).0;
            }
            if matches!(kind, Injection::FrozenTian) {
                // Both unit constraints must survive the solves. A cancellation
                // in Y11 + Y22 can otherwise turn a singular port into a huge
                // finite loop gain with a plausible-looking phase.
                let scale = (ib * vp).abs() + (ineg * vn).abs() + 2. * (iv * vs).abs();
                if !scale.is_finite()
                    || !diagonal.is_finite()
                    || diagonal.abs() <= 64. * f64::EPSILON * scale
                    || (vp - vn - ONE).abs() > detmath::sqrt(f64::EPSILON)
                    || (ib - ineg - ONE).abs() > detmath::sqrt(f64::EPSILON)
                {
                    return Err(error(format!("singular STB probe injection at {hz} Hz")));
                }
            }
            ratio
        };
        if !return_ratio.is_finite()
            || (matches!(kind, Injection::FrozenTian) && !return_ratio.abs().is_finite())
        {
            return Err(error(format!("undefined loop gain at {hz} Hz")));
        }
        Ok(StabilityPoint {
            frequency_hz: hz,
            return_ratio,
        })
    }
}

/// A single frozen Tian sweep. Crossings are refined on the original
/// linearization. Missing crossings have no numerical margin.
#[derive(Debug)]
pub struct FrozenStability {
    pub points: Vec<StabilityPoint>,
    /// Unwrapped phase on the requested grid, in the same order as `points`.
    pub phase_deg: Vec<f64>,
    /// Frequency of the lowest signed phase margin in the sweep.
    pub unity_gain_hz: Option<f64>,
    pub phase_margin_deg: Option<f64>,
    /// Frequency of the lowest signed gain margin in the sweep.
    pub phase_crossing_hz: Option<f64>,
    pub gain_margin_db: Option<f64>,
    /// Count of growing closed-loop modes, independent of probe observability.
    /// None for unresolved poles or a non-lumped or oversized pencil.
    pub rhp_poles: Option<usize>,
    /// A pass requires no growing modes and a complete unity-gain crossing.
    /// Individual margins need not be positive for a stable closed loop.
    pub stable: Option<bool>,
}

impl PlannedSweep<'_> {
    // Nonzero eigenvalues of G^-1 C are -1/s for finite closed-loop
    // poles s. Delete zero columns and the corresponding rows before QR.
    // Reuse the AC stamp, including native charge at this exact bias.
    fn rhp_poles(
        &self,
        lane: &mut PlannedLane,
        capacitors: &[(Node, Node, f64)],
    ) -> Result<Option<usize>> {
        let matrix = self.matrix;
        if !matrix.line_delays.is_empty()
            || !matrix.channels.is_empty()
            || !matrix.dc_chords.is_empty()
        {
            return Ok(None);
        }
        let column = |j: usize| {
            (matrix.pattern.col_ptr[j]..matrix.pattern.col_ptr[j + 1]).filter_map(|k| {
                let c = matrix.capacitance[k];
                (c != 0.).then_some((matrix.pattern.row_idx[k], c))
            })
        };
        // Bound dense work as in the transient growth check.
        const MAX_COLUMNS: usize = 256;
        let columns: Vec<_> = (0..matrix.pattern.n)
            .filter(|&j| column(j).next().is_some())
            .take(MAX_COLUMNS + 1)
            .collect();
        if columns.len() > MAX_COLUMNS {
            return Ok(None);
        }
        let Ok(mut factors) = self.at(lane, 0.) else {
            return Ok(None);
        };
        // A controlled charge can have opposite columns even when
        // unrelated controls share its row. Deflate those pairs first.
        let mut states: Vec<(usize, Option<usize>)> = Vec::new();
        for j in columns {
            if let Some((_, other)) = states.iter_mut().find(|(i, other)| {
                other.is_none() && column(*i).eq(column(j).map(|(row, c)| (row, -c)))
            }) {
                *other = Some(j);
            } else {
                states.push((j, None));
            }
        }
        // Group the remaining columns by shared charge rows. A common
        // voltage near the resolution limit may disappear even in QR.
        // Use the roundoff bound only to flag uncertainty, never as a
        // certificate that a column can be dropped.
        let mut group = super::circuit_components::Components::new(states.len());
        let mut rows = std::collections::BTreeMap::new();
        let mut index = std::collections::BTreeMap::new();
        for (k, &(j, other)) in states.iter().enumerate() {
            if other.is_some() {
                continue;
            }
            index.insert(Node(j), k);
            for (row, c) in column(j) {
                let (first, sum, scale) = rows.entry(row).or_insert((k, 0_f64, 0_f64));
                group.join(k, *first);
                *sum += c;
                *scale += c.abs();
            }
        }
        let mut uncertain = vec![true; states.len()];
        for (k, sum, scale) in rows.into_values() {
            if sum.abs() > states.len() as f64 * f64::EPSILON * scale {
                uncertain[group.root(k)] = false;
            }
        }

        // Certify a floating group from the original capacitor incidence.
        // Every branch must stay inside the group, and replaying those
        // stamps must reproduce each complete frozen column. The physical
        // matrix is symmetric, so its rows give the expected columns.
        let mut floating = vec![true; states.len()];
        let mut entries = Vec::new();
        for &(p, n, c) in capacitors {
            let ends = [p, n].map(|pin| index.get(&pin).map(|&k| group.root(k)));
            if ends[0] != ends[1] {
                for k in ends.into_iter().flatten() {
                    floating[k] = false;
                }
            }
            entries.extend(super::CircuitBuilder::quad(p, n, p, n, c));
        }
        let physical = super::assemble_linear::<true>(matrix.pattern.n, entries)?;
        for (Node(j), k) in index {
            let root = group.root(k);
            floating[root] &= column(j).eq(physical.row(j).iter().copied().filter(|e| e.1 != 0.));
            if uncertain[root] && !floating[root] {
                return Ok(None);
            }
        }
        // C = U Vᵀ. Drop the last column of each balanced group from
        // U and reference all its voltages to that column in V. QR on
        // Vᵀ G⁻¹ U then sees the finite poles without the redundant modes.
        let states: Vec<_> = states
            .iter()
            .enumerate()
            .filter_map(|(i, &(j, other))| {
                let k = group.root(i);
                let reference = other.or_else(|| floating[k].then_some(states[k].0));
                (reference != Some(j)).then_some((j, reference))
            })
            .collect();
        let mut inverse = Vec::with_capacity(states.len());
        let mut rhs = vec![Z::default(); matrix.pattern.n];
        for &(j, _) in &states {
            rhs.fill(Z::default());
            for (row, c) in column(j) {
                rhs[row].re = c;
            }
            factors.solve(&mut rhs);
            if rhs.iter().any(|z| !z.is_finite()) {
                return Err(error("non-finite frozen STB pole solve"));
            }
            // Store the transpose, which has the same eigenvalues.
            inverse.push(
                states
                    .iter()
                    .map(|&(i, other)| other.map_or(rhs[i], |k| rhs[i] - rhs[k]))
                    .collect(),
            );
        }
        let roots = crate::passive::eigen(inverse)?;
        let scale = roots.iter().map(|z| z.abs()).fold(0., f64::max);
        let mut rhp = 0;
        for z in roots {
            if !z.is_finite() {
                return Err(error("non-finite frozen STB pole"));
            }
            // Exact zero modes are algebraic. Do not certify a sign at
            // the resolution limit, including a marginal oscillation.
            if z != Z::default() && z.re.abs() <= 64. * f64::EPSILON * scale {
                return Ok(None);
            }
            rhp += usize::from(z.re < 0.);
        }
        Ok(Some(rhp))
    }
}

impl StabilityPoint {
    fn phase_near(self, last: f64) -> f64 {
        let phase = detmath::atan2(self.return_ratio.im, self.return_ratio.re).to_degrees();
        phase - phase_turn(phase - last)
    }

    fn unity_residual(z: Z) -> f64 {
        let mag = z.abs();
        (mag - 1.) / mag.max(1.)
    }

    fn phase_residual(z: Z) -> f64 {
        // An exact zero ends the search. The negative-ray test excludes it.
        if z == Z::default() {
            0.
        } else {
            z.im / z.abs()
        }
    }

    // At adjacent frequencies on opposite sides of a transmission zero
    // the phasors approach the origin from opposite directions. Require
    // collapse relative to the original bracket, not an absolute gain
    // cutoff that would erase genuine high gain margins.
    pub(super) fn brackets_zero(original: (Z, Z), relative_span: f64, a: Z, b: Z) -> bool {
        let tol = detmath::sqrt(f64::EPSILON);
        // One endpoint may already be the closest float to the zero.
        // Cap the reference at unity so a unity bracket can never qualify.
        let scale = original.0.abs().max(original.1.abs()).min(1.);
        let magnitude = a.abs().max(b.abs());
        if magnitude == 0. {
            return true;
        }
        if magnitude > tol * scale {
            return false;
        }
        // A balanced notch cancels two finite signals. At rounding level
        // even the direction of their difference is unreliable. Use the
        // original secant to estimate the gain change over a frequency ULP
        // and check the directions before cancellation instead.
        let resolution = f64::EPSILON * (original.1 - original.0).abs() / relative_span;
        if magnitude <= 16. * resolution && (original.0 / original.1).re < 0. {
            return true;
        }
        let ratio = a / b;
        ratio.re < 0. && ratio.im.abs() <= tol * ratio.re.abs()
    }

    // Count exact crossings only on arrival. Re-solve the bracket so a
    // coarse grid cannot turn interpolation across a pole into a margin.
    fn crossing(
        mut self,
        mut right: Self,
        residual: impl Fn(Z) -> f64,
        sample: &mut impl FnMut(f64) -> Result<Self>,
    ) -> Result<Option<Self>> {
        let left = residual(self.return_ratio);
        let end = residual(right.return_ratio);
        if end == 0. {
            return Ok(Some(right));
        }
        if left == 0. || left.signum() == end.signum() {
            return Ok(None);
        }
        let original = (self.return_ratio, right.return_ratio);
        let relative_span = (right.frequency_hz - self.frequency_hz) / right.frequency_hz;
        let zero = |a, b| Self::brackets_zero(original, relative_span, a, b);
        for _ in 0..80 {
            let hz = self.frequency_hz.midpoint(right.frequency_hz);
            if hz == self.frequency_hz || hz == right.frequency_hz {
                // Adjacent frequencies can straddle the root even when
                // roundoff in the injections prevents a 1e-12 residual.
                // Both residuals are relative to the phasor magnitude.
                let magnitude = |p: Self| residual(p.return_ratio).abs();
                let best = if magnitude(self) < magnitude(right) {
                    self
                } else {
                    right
                };
                if zero(self.return_ratio, right.return_ratio) {
                    return Ok(None);
                }
                if magnitude(best) <= detmath::sqrt(f64::EPSILON) {
                    return Ok(Some(best));
                }
                break;
            }
            let point = sample(hz)?;
            let value = residual(point.return_ratio);
            if value.abs() <= 1e-12 {
                return Ok((!zero(point.return_ratio, point.return_ratio)).then_some(point));
            }
            if value.signum() == left.signum() {
                self = point;
            } else {
                right = point;
            }
        }
        Err(error("unresolved frozen STB crossing"))
    }
}

fn phase_turn(phase: f64) -> f64 {
    360. * ((phase + 180.) / 360.).floor()
}

impl FrozenStability {
    fn measure(
        points: Vec<StabilityPoint>,
        rhp_poles: Option<usize>,
        mut sample: impl FnMut(f64) -> Result<StabilityPoint>,
    ) -> Result<Self> {
        let mut phase_deg = Vec::with_capacity(points.len());
        let stop = points.last().unwrap();
        let (mut unity, mut phase_crossing) = (None, None);
        let mut previous: Option<StabilityPoint> = None;
        let mut phase = 0.;
        let mut phase_origin = 0.;
        let mut pending_entry = None;
        // A rising crossing is finalized after its passband exit, so
        // explicitly prefer the earlier frequency on an exact tie.
        let mut consider_unity = |hz, angle: f64, origin: f64| {
            let pm = 180. - (angle - origin).abs();
            if unity.is_none_or(|(freq, best)| pm < best || (pm == best && hz < freq)) {
                unity = Some((hz, pm));
            }
        };
        let mut unity_plateau = false;
        for &point in &points {
            // Warm up unwrapping from below the requested band and fill
            // sparse intervals, without adding rows to the caller's sweep.
            let hi = point.frequency_hz;
            let lo = previous.map_or(0., |p| p.frequency_hz);
            let span = if lo > 0. {
                detmath::log10(hi) - detmath::log10(lo)
            } else if hi > 0. {
                12.
            } else {
                0.
            };
            let steps = ((span * 16.).ceil() as usize).max(1);
            for k in (0..steps).rev() {
                let b = if k == 0 {
                    point
                } else {
                    let hz = hi * detmath::pow(10., -span * (k as f64 / steps as f64));
                    if hz <= lo || hz >= hi || hz.is_subnormal() {
                        continue;
                    }
                    sample(hz)?
                };
                // DC STB starts negative real gain at -180 degrees. The
                // first warm-up sample can approach that ray from above,
                // where atan2 alone would start a full turn higher.
                if previous.is_none() && b.return_ratio.re < 0. {
                    phase = -180.;
                }
                let a = previous.replace(b).unwrap_or(b);
                let last = phase;
                let before = a.return_ratio.abs();
                let mag = b.return_ratio.abs();
                phase = if mag == 0. { 0. } else { b.phase_near(last) };
                // Like DC STB, anchor the turn at passband entry, including
                // during warm-up. Interpolate only the hidden entry in dB.
                // Leave the displayed phase continuous across turns.
                if b.frequency_hz <= points[0].frequency_hz && before < 1. && mag >= 1. {
                    let entry = if before == 0. {
                        phase
                    } else {
                        let left = detmath::log(before);
                        last - left / (detmath::log(mag) - left) * (phase - last)
                    };
                    phase_origin = phase_turn(entry);
                }
                if b.frequency_hz < points[0].frequency_hz {
                    continue;
                }
                let first = b.frequency_hz == points[0].frequency_hz;
                let a = if first { b } else { a };
                unity_plateau |= !first && before == 1. && mag == 1.;
                let mut exit_phase = if mag < 1. { last } else { phase };
                if let Some(p) = a.crossing(b, StabilityPoint::unity_residual, &mut sample)? {
                    let angle = p.phase_near(if first { phase } else { last });
                    if before < 1. {
                        phase_origin = phase_turn(angle);
                        pending_entry = Some((p.frequency_hz, angle));
                    } else {
                        exit_phase = angle;
                        consider_unity(p.frequency_hz, angle, phase_origin);
                    }
                }
                // Measure an outward crossing from the exit turn, just as
                // an inward crossing uses the entry turn. A change of turn
                // on the |T| >= 1 arc requires passing the ray left of -1.
                if mag < 1. || b.frequency_hz == stop.frequency_hz {
                    if let Some((hz, angle)) = pending_entry.take() {
                        consider_unity(hz, angle, phase_turn(exit_phase));
                    }
                }
                // A zero of T has no phase. Only the negative real ray
                // counts, regardless of which turn the phase has reached.
                if (a.return_ratio.re < 0. || b.return_ratio.re < 0.)
                    && a.return_ratio != Z::default()
                    && b.return_ratio != Z::default()
                {
                    if let Some(p) = a.crossing(b, StabilityPoint::phase_residual, &mut sample)? {
                        if p.return_ratio.re < 0. {
                            let gm = -20. * detmath::log10(p.return_ratio.abs());
                            // Frequencies increase, so retain the earlier crossing on ties.
                            if phase_crossing.is_none_or(|(_, best)| gm < best) {
                                phase_crossing = Some((p.frequency_hz, gm));
                            }
                        }
                    }
                }
            }
            phase_deg.push(phase);
        }
        if unity_plateau || points.len() == 1 {
            unity = None;
        }
        // A single ray crossing cannot decide the net encirclement of -1.
        // Use the closed-loop modes, retaining the sweep coverage requirement.
        let stable = match rhp_poles {
            Some(0) if unity.is_some() && stop.return_ratio.abs() <= 1. => Some(true),
            Some(1..) => Some(false),
            _ => None,
        };
        let (unity_gain_hz, phase_margin_deg) = unity.unzip();
        let (phase_crossing_hz, gain_margin_db) = phase_crossing.unzip();
        Ok(Self {
            points,
            phase_deg,
            unity_gain_hz,
            phase_margin_deg,
            phase_crossing_hz,
            gain_margin_db,
            rhp_poles,
            stable,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{api::AmsError, parse_netlist, AcScale, AcSweep, CircuitBuilder, Source};

    const TEMPERATURES: [f64; 3] = [-40., 27., 125.];

    // Compare the actual frequency sweep stamp, including missing CSC slots,
    // with independent, unlimited terminal samples. Use all pins (no ground).
    fn native_jacobians(
        name: &str,
        temp: f64,
        circuit: &Circuit,
        bias: &[f64],
        meyer_rates: Option<&Circuit>,
    ) -> Result<()> {
        let hz = 1.37e6;
        let omega = std::f64::consts::TAU * hz;
        let ac = FrozenMatrix::new(circuit, bias)?;
        let mut y = vec![Z::default(); ac.conductance.len()];
        ac.stamp_at(hz, &mut y, &mut Vec::new())?;

        // Legacy Meyer AC has no global terminal Q(V). Its local charge
        // increments follow from eliminating the three gate rate equations
        // r + dQ_aux/dt = 0 at zero rate. Difference both factors in
        // C_terminal = Q_V - I_r * Q_aux,V using the native rate model.
        let reference = meyer_rates.unwrap_or(circuit);
        let mut x = reference.initial();
        let n = bias.len();
        x[..n].copy_from_slice(bias);
        let h = 1e-6;
        let difference = |col: usize| -> Result<_> {
            let sample = |delta| -> Result<_> {
                let mut v = x.clone();
                v[col] += delta;
                Ok((reference.dc_residual(0., &v)?, reference.charges(&v)?))
            };
            let (ip, qp) = sample(h)?;
            let (im, qm) = sample(-h)?;
            let derivative = |plus: Vec<f64>, minus: Vec<f64>| {
                plus.into_iter()
                    .zip(minus)
                    .map(|(p, m)| (p - m) / (2. * h))
                    .collect::<Vec<_>>()
            };
            Ok((derivative(ip, im), derivative(qp, qm)))
        };
        let rates = (n..x.len()).map(difference).collect::<Result<Vec<_>>>()?;
        assert_eq!(rates.len(), if meyer_rates.is_some() { 3 } else { 0 });
        for col in 0..n {
            let (di, dq) = difference(col)?;
            let slots = ac.pattern.col_ptr[col]..ac.pattern.col_ptr[col + 1];
            for row in 0..n {
                let entry = slots
                    .clone()
                    .find(|&k| ac.pattern.row_idx[k] == row)
                    .map(|k| y[k])
                    .unwrap_or_default();
                let mut cap = dq[row];
                for (k, (dr, _)) in rates.iter().enumerate() {
                    cap -= dr[row] * dq[n + k];
                }
                // O(h²) truncation plus cancellation in the small entries
                // of a row containing milliamp currents or picocoulomb charges.
                for (law, actual, fd, atol) in [
                    ("G", entry.re, di[row], 2e-12),
                    ("C", entry.im / omega, cap, 2e-21),
                ] {
                    assert!(
                        (actual - fd).abs() <= 2e-8 * fd.abs() + atol,
                        "{name} at {temp} C, {bias:?}: {law}[{row},{col}] AC={actual:e}, FD={fd:e}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn native_jfet_diode_bjt_ac_dc_charge_across_temperature() -> Result<()> {
        for temp in TEMPERATURES {
            for (device, model, pins) in [
                (
                    "J1 d g s nj",
                    "nj njf(vto=-1.5 beta=1m lambda=0.03 cgs=3p cgd=1p bex=-1)",
                    &[("d", 0.6), ("g", -0.3), ("s", 0.1)][..],
                ),
                (
                    "D1 a k dm",
                    "dm d(is=1e-14 cjo=2p tt=3n)",
                    &[("a", 0.56), ("k", 0.1)],
                ),
                (
                    "Q1 c b e sub np",
                    "np npn(is=1e-16 vaf=80 cje=2p cjc=1p cjs=1p tf=1n)",
                    &[("c", 1.1), ("b", 0.62), ("e", 0.05), ("sub", -0.2)],
                ),
            ] {
                let c =
                    parse_netlist(&format!("* native\n.temp {temp}\n{device}\n.model {model}"))?;
                let mut x = c.initial();
                for &(pin, value) in pins {
                    x[c.node(pin).unwrap().0] = value;
                }
                native_jacobians(device, temp, &c, &x, None)?;
            }
        }
        Ok(())
    }

    #[test]
    fn native_switch_and_tables_ac_dc_charge_across_temperature() -> Result<()> {
        use crate::device::{SmoothSwitch, TabulatedPassive};
        for temp in TEMPERATURES {
            let kelvin = temp + 273.15;
            let mut b = CircuitBuilder::new();
            let nodes = ["p", "n", "cp", "cn"].map(|s| b.node(s)).to_vec();
            b.device(Box::new(SmoothSwitch {
                nodes,
                threshold: 0.5,
                width: 0.2,
                delta_g: 0.01,
                kelvin,
            }));
            native_jacobians("switch", temp, &b.build()?, &[0.4, 0.1, 0.65, 0.1], None)?;

            let mut b = CircuitBuilder::new();
            let pins = [b.node("p"), b.node("n")];
            let volts = [-1., 0., 1.];
            let temps = [230., 400.];
            b.device(Box::new(TabulatedPassive::resistor(
                pins,
                kelvin,
                &volts,
                &temps,
                &[800., 900., 1300., 1100., 1200., 1800.],
            )?));
            b.device(Box::new(TabulatedPassive::capacitor(
                pins,
                kelvin,
                &volts,
                &temps,
                &[-1e-12, 0., 3e-12, -2e-12, 0., 5e-12],
            )?));
            native_jacobians("tables", temp, &b.build()?, &[0.5, 0.1], None)?;
        }
        Ok(())
    }

    #[test]
    fn native_mos1_ward_dutton_and_meyer_ac_dc_charge_across_temperature() -> Result<()> {
        use crate::device::{Mos1, MosType};
        for temp in TEMPERATURES {
            let build = |xqc, rates| -> Result<_> {
                let mut b = CircuitBuilder::new();
                b.temp_c = Some(temp);
                let [d, g, s, bulk] = ["d", "g", "s", "b"].map(|pin| b.node(pin));
                let mut m = Mos1::new(MosType::Nmos, d, g, s, bulk);
                m.gamma = 0.35;
                m.xqc = xqc;
                if rates {
                    m.stamp_meyer(&mut b, temp, Default::default())?;
                }
                b.mos1(m);
                b.build()
            };
            let ward = build(0.4, false)?;
            let meyer = build(1., false)?;
            let rates = build(1., true)?;
            for x in [
                [0.35, 1.5, 0.1, -0.1],
                [1.6, 1.2, 0.1, 0.],
                [0.1, 1.4, 0.4, 0.],
            ] {
                native_jacobians("Ward-Dutton", temp, &ward, &x, None)?;
                native_jacobians(
                    "Meyer rates",
                    temp,
                    &rates,
                    &[x[0], x[1], x[2], x[3], 0., 0., 0.],
                    None,
                )?;
                native_jacobians("Meyer AC", temp, &meyer, &x, Some(&rates))?;
            }
        }
        Ok(())
    }

    // Uneven chunk lengths, repeats, and a grid that crosses several decades in both directions.
    fn test_grid() -> Vec<f64> {
        (0..47)
            .map(|i| 10_f64.powf(f64::from((i * 13) % 43) / 7.))
            .collect()
    }

    #[test]
    fn inspection_matches_dc_and_ac_slots_without_registering_probes() -> Result<()> {
        use crate::linear::Matrix;
        use std::sync::atomic::Ordering;

        let bits = |a: &[f64]| a.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let rows = |a: &Matrix| {
            (0..a.dim())
                .flat_map(|i| a.row(i).iter().map(move |&(j, v)| (i, j, v.to_bits())))
                .collect::<Vec<_>>()
        };
        for load in ["R2 out 0 2k", "D1 out 0 1p 25m\nG1 out 0 in 0 1u"] {
            let mut c = parse_netlist(&format!(
                "I1 0 in DC 0.3m AC 1\nR1 in out 1k\nC1 out 0 1n\nC2 in out 1p\n{load}"
            ))?;
            let cache = crate::DcopCache::new();
            cache.attach(&mut c);
            let version = c.observations.version.load(Ordering::Acquire);
            let out = c.inspect_node_index("OUT").unwrap();
            for name in ["Gnd", "0", "missing"] {
                assert_eq!(c.inspect_node_index(name), None);
            }
            let view = c.inspect_operating_point(&Backend::Sparse)?;
            assert_eq!(c.observations.version.load(Ordering::Acquire), version);
            assert_eq!((cache.hits(), cache.misses()), (0, 0));
            assert_eq!(c.dc_stats().iterations, 0);
            assert_eq!(c.probe_node("out"), Some(Node(out)));
            let bias = c.operating_point(None, None, &Backend::Sparse)?;
            assert_eq!(bits(view.bias()), bits(&bias));
            let (g, q) = c.jacobians(0., &bias)?;
            let (flow, charge) = view.dc_jacobians();
            assert_eq!(rows(flow), rows(&g));
            assert_eq!(rows(charge), rows(&q));
            let (pattern, conductance, capacitance) = view.ac_pencil().unwrap();
            let (g, q) = c.ac_jacobians(0., &bias)?;
            let csc = Csc::from(&g);
            assert_eq!(pattern.n, bias.len());
            assert_eq!(pattern.col_ptr, csc.offsets);
            assert_eq!(pattern.row_idx, csc.row_indices);
            assert_eq!(bits(conductance), bits(&csc.values));
            for (j, col) in pattern.col_ptr.windows(2).enumerate() {
                let slots = col[0]..col[1];
                for (&i, &v) in pattern.row_idx[slots.clone()]
                    .iter()
                    .zip(&capacitance[slots])
                {
                    assert_eq!(v.to_bits(), q.get(i, j).to_bits());
                }
            }
            let plan = view.complex_sym_plan();
            assert_eq!(plan.is_some(), load.starts_with('R'));
            if let Some(plan) = plan {
                assert_eq!(plan.dim(), bias.len());
                assert_eq!(plan.expected_values(), conductance.len());
                let hz = 1.25e6;
                let omega = hz * std::f64::consts::TAU;
                let values: Vec<_> = conductance
                    .iter()
                    .zip(capacitance)
                    .map(|(&g, &c)| Z::new(g, c * omega))
                    .collect();
                let mut ws = ComplexLdlWorkspace::new(&plan);
                let mut x = c.ac_rhs(None)?;
                plan.factor_into(&values, &mut ws).unwrap();
                plan.apply_into(&ws, &mut x).unwrap();
                let expected = c.ac_solve_symmetric(hz, None, &Backend::Sparse)?.unwrap();
                for (a, b) in x.iter().zip(expected.x) {
                    assert_eq!(
                        [a.re, a.im].map(f64::to_bits),
                        [b.re, b.im].map(f64::to_bits)
                    );
                }
            }
        }
        let line = parse_netlist("Vin in 0 1\nT1 in 0 out 0 Z0=50 TD=1n\nRl out 0 50")?;
        let view = line.inspect_operating_point(&Backend::Auto)?;
        assert!(view.ac_pencil().is_none());
        assert!(view.complex_sym_plan().is_none());
        Ok(())
    }

    #[test]
    fn inspection_isolates_switch_settling_and_failed_biases() -> Result<()> {
        let deck =
            "Vin in 0 1\nS1 in out in 0 sw\nR1 out 0 1k\n.model sw SW(ron=1 roff=1meg vt=0.5)";
        let mut c = parse_netlist(deck)?;
        let initial = c.switch_state_snapshot();
        let view = c.inspect_operating_point(&Backend::Auto)?;
        assert_eq!(c.switch_state_snapshot(), initial);
        let bias = c.operating_point(None, None, &Backend::Auto)?;
        assert_ne!(c.switch_state_snapshot(), initial);
        assert!(crate::sparse_lu::same_stamp(view.bias(), &bias));

        let mut floating = parse_netlist("I1 0 out 1m\nC1 out 0 1n")?;
        let cache = crate::DcopCache::new();
        cache.attach(&mut floating);
        assert!(floating.inspect_operating_point(&Backend::Auto).is_err());
        assert_eq!((cache.hits(), cache.misses()), (0, 0));
        assert_eq!(floating.dc_stats().iterations, 0);
        Ok(())
    }

    #[test]
    fn inspection_preserves_dc_ac_and_noise_bits_at_one_and_four_workers() -> Result<()> {
        for load in ["R2 out 0 2k", "D1 out 0 1p 25m\nG1 out 0 in 0 1u"] {
            let deck = format!("I1 0 in DC 0.3m AC 1\nR1 in out 1k\nC1 out 0 1n\n{load}");
            for backend in [Backend::Auto, Backend::Sparse] {
                let run = |observe, workers| -> Result<Vec<u64>> {
                    let mut c = parse_netlist(&deck)?;
                    c.set_osdi_workers(workers);
                    if observe {
                        let view = c.inspect_operating_point(&backend)?;
                        assert!(view.ac_pencil().is_some());
                        assert!(c.inspect_node_index("out").is_some());
                    }
                    let bias = c.operating_point(None, None, &backend)?;
                    let mut bits: Vec<_> = bias.into_iter().map(f64::to_bits).collect();
                    let grid = test_grid();
                    let ac = c.map_ac_frequencies(&grid, None, workers, &backend, |p| p.x)?;
                    bits.extend(
                        ac.iter()
                            .flatten()
                            .flat_map(|z| [z.re.to_bits(), z.im.to_bits()]),
                    );
                    let output = (c.node("out").unwrap(), GROUND);
                    let noise =
                        c.noise_sweep_with_workers(&grid, output, "i1", workers, &backend)?;
                    bits.extend(noise.into_iter().flat_map(noise_bits));
                    Ok(bits)
                };
                let expected = run(false, 1)?;
                for (observe, workers) in [(true, 1), (false, 4), (true, 4)] {
                    assert_eq!(run(observe, workers)?, expected);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn complex_ldl_rail_first_has_linear_fill_and_bit_exact_ac() -> Result<()> {
        const LOADS: usize = 4000;
        let grid = [0., 1., 1e6, 2e6, 4e6, 8e6];
        for ideal in [true, false] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("vdd");
            if ideal {
                // V1 vdd 0 DC 1 AC 1
                b.named_voltage("V1", rail, GROUND, Source::Dc(1.), ONE)?;
            } else {
                // A 1 ohm Norton drive also exercises the reordered numeric
                // LDL path without the ideal source's zero diagonal.
                b.named_current("i1", GROUND, rail, Source::Dc(1.), ONE)?;
                b.resistor(rail, GROUND, 1.);
            }
            for _ in 0..LOADS {
                let node = b.private_node();
                b.resistor(rail, node, 1000.);
                b.capacitor(node, GROUND, 1e-12);
            }
            let c = b.build()?;
            let rhs = c.ac_rhs(None)?;
            c.with_lti(&Backend::Auto, |_, _, matrix| {
                let plan = matrix.complex_sym_plan().unwrap();
                assert_eq!(plan.factor_nnz(), plan.dim() - 1);
                for workers in [1, 4] {
                    matrix
                        .try_ldl_ac_sweep(&grid, &rhs, workers, &|_| ())?
                        .expect("direct LDL");
                }
                Ok(())
            })?;
            let run = |workers| {
                c.set_osdi_workers(workers);
                c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                    if ideal {
                        assert_eq!(p.x[rail.0], ONE);
                    }
                    let r = 1000. + if ideal { 0. } else { LOADS as f64 };
                    let expected =
                        ONE / Z::new(1., std::f64::consts::TAU * p.frequency_hz * r * 1e-12);
                    for &v in &p.x[p.x.len() - LOADS..] {
                        assert!((v - expected).abs() < 1e-12, "{v:?} vs {expected:?}");
                    }
                    p.x.iter()
                        .map(|z| [z.re.to_bits(), z.im.to_bits()])
                        .collect::<Vec<_>>()
                })
            };
            assert_eq!(run(1)?, run(4)?);
        }
        Ok(())
    }

    const RC_MESH_HZ: [f64; 4] = [1e6, 2e6, 1e7, 1e8];

    fn driven_rc_mesh(side: usize) -> Result<(CircuitBuilder, Node)> {
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..side * side).map(|_| b.private_node()).collect();
        for (i, &node) in nodes.iter().enumerate() {
            b.capacitor(node, GROUND, 1e-12);
            if i >= side {
                b.resistor(node, nodes[i - side], 1000.);
            }
            if !i.is_multiple_of(side) {
                b.resistor(node, nodes[i - 1], 1000.);
            }
        }
        b.named_voltage("Vin", nodes[0], GROUND, Source::Dc(0.), ONE)?;
        Ok((b, nodes[0]))
    }

    fn check_rc_ldl(matrix: &FrozenMatrix, rhs: &[Z], quiet: &[Node]) -> Result<()> {
        let lu = matrix.parallel_sweep(&RC_MESH_HZ, 1, |_, lu, work| {
            let mut x = rhs.to_vec();
            lu.solve(&mut x, work);
            Ok(x)
        })?;
        let run = |workers| -> Result<_> {
            Ok(matrix
                .try_ldl_ac_sweep(&RC_MESH_HZ, rhs, workers, &|p| p.x.clone())?
                .expect("direct LDL"))
        };
        let one = run(1)?;
        let four = run(4)?;
        let bits = |z: Z| [z.re.to_bits(), z.im.to_bits()];
        for (k, &hz) in RC_MESH_HZ.iter().enumerate() {
            for &node in quiet {
                assert_eq!(one[k][node.0], Z::default());
            }
            for (i, &reference) in lu[k].iter().enumerate() {
                let v = one[k][i];
                assert_eq!(bits(v), bits(four[k][i]), "row {i} at {hz} Hz");
                assert!((v - reference).abs() <= 1e-12, "{v:?} vs {reference:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn complex_ldl_voltage_driven_rc_mesh_matches_pivoted_lu() -> Result<()> {
        let (b, _) = driven_rc_mesh(24)?;
        let c = b.build()?;
        c.with_lti(&Backend::Sparse, |_, _, matrix| {
            let p = &matrix.pattern;
            let amd = ComplexSymPlan::build_interior(p.n, &p.col_ptr, &p.row_idx).unwrap();
            assert!(amd.factor_nnz() > p.row_idx.len());
            let plan = matrix.complex_sym_plan().expect("deferred voltage source");
            assert!(plan.factor_nnz() > p.row_idx.len());
            assert!(plan.factor_nnz() <= 2 * amd.factor_nnz());
            check_rc_ldl(&matrix, &c.ac_rhs(None)?, &[])
        })
    }

    #[test]
    fn complex_ldl_quiet_rail_and_its_rc_load_stay_at_zero() -> Result<()> {
        for coupled in [false, true] {
            let (mut b, drive) = driven_rc_mesh(8)?;
            let rail = b.node("rail");
            let mid = b.node("mid");
            b.named_voltage("Vdc", rail, GROUND, Source::Dc(1.), Z::default())?;
            b.resistor(rail, mid, 1000.);
            b.capacitor(mid, GROUND, 1e-12);
            if coupled {
                b.resistor(drive, rail, 1000.);
            }
            let c = b.build()?;
            let rhs = c.ac_rhs(None)?;
            c.with_lti(&Backend::Sparse, |_, _, matrix| {
                let rails = matrix.zero_ac_rails(&rhs);
                assert_eq!(rails, [rail.0]);
                if !coupled {
                    return check_rc_ldl(&matrix, &rhs, &[rail, mid]);
                }
                // Restoring the rail leaves roundoff at mid, whose KCL
                // then has unit relative error despite a stable factor.
                let plan = matrix.complex_sym_plan().unwrap();
                let mut ws = ComplexLdlWorkspace::new(&plan);
                let mut stamp = vec![Z::default(); matrix.conductance.len()];
                matrix.stamp_at(1e7, &mut stamp, &mut Vec::new())?;
                let mut x = rhs.clone();
                assert!(!matrix.solve_ldl(&plan, &mut ws, &stamp, &rhs, &rails, &mut x));
                assert!(ws.is_factored() && ws.max_multiplier() <= LDL_SWEEP_MAX_MULTIPLIER);
                assert_eq!(x[rail.0], Z::default());
                assert_ne!(x[mid.0], Z::default());
                assert!(certified_residual(&matrix.pattern, &stamp, &x, &rhs, false).is_err());
                Ok(())
            })?;
            if coupled {
                check_ldl_fallback(&c, &RC_MESH_HZ)?;
                c.map_ac_frequencies(&RC_MESH_HZ, None, 1, &Backend::Sparse, |p| {
                    assert_eq!(p.x[rail.0], Z::default());
                    assert_eq!(p.x[mid.0], Z::default());
                })?;
            }
        }
        Ok(())
    }

    #[test]
    fn complex_ldl_low_frequency_inductors_match_pivoted_lu() -> Result<()> {
        let grid = [1., 2., 4., 8.];
        // Bridge weakly loaded rails, then short a rail to ground through
        // a reversed winding. Both have unit incidence against ~6 nΩ at 1 Hz.
        for (windings, rails) in [("L1 a b 1n\nL2 b c 1n", "abc"), ("L1 0 a 1n", "a")] {
            let mut deck = format!("I1 0 a AC 1\n{windings}\n");
            for rail in rails.chars() {
                deck += &format!("R{rail} {rail} 0 1k\n");
                for i in 0..64 {
                    deck += &format!("R{rail}{i} {rail} {rail}{i} 1k\nC{rail}{i} {rail}{i} 0 1p\n");
                }
            }
            let c = parse_netlist(&deck)?;
            let rhs = c.ac_rhs(None)?;
            c.with_lti(&Backend::Auto, |_, _, matrix| {
                let lu = matrix.parallel_sweep(&grid, 1, |_, lu, work| {
                    let mut x = rhs.clone();
                    lu.solve(&mut x, work);
                    Ok(x)
                })?;
                let run = |workers| -> Result<_> {
                    let points = matrix
                        .try_ldl_ac_sweep(&grid, &rhs, workers, &|p| p.x.clone())?
                        .expect("direct LDL");
                    for (a, b) in points.iter().flatten().zip(lu.iter().flatten()) {
                        assert!((*a - *b).abs() <= 1e-12 * b.abs(), "{a:?} vs {b:?}");
                    }
                    Ok(points
                        .into_iter()
                        .flatten()
                        .map(|z| [z.re.to_bits(), z.im.to_bits()])
                        .collect::<Vec<_>>())
                };
                assert_eq!(run(1)?, run(4)?);
                Ok(())
            })?;
        }
        Ok(())
    }

    fn check_ldl_fallback(c: &Circuit, grid: &[f64]) -> Result<()> {
        let rhs = c.ac_rhs(None)?;
        assert!(rhs.len() > crate::linear::DENSE_MAX);
        let bits = |x: Vec<Z>| {
            x.into_iter()
                .map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect::<Vec<_>>()
        };
        let lu = c.with_lti(&Backend::Sparse, |_, _, matrix| {
            for workers in [1, 4] {
                let project = |_: &mut AcPoint| -> () { panic!("projected before LU fallback") };
                assert!(matrix
                    .try_ldl_ac_sweep(grid, &rhs, workers, &project)?
                    .is_none());
            }
            matrix.parallel_sweep(grid, 1, |_, lu, work| {
                let mut x = rhs.clone();
                lu.solve(&mut x, work);
                Ok(bits(x))
            })
        })?;
        for workers in [1, 4] {
            let swept =
                c.map_ac_frequencies(grid, None, workers, &Backend::Sparse, |p| bits(p.x))?;
            assert_eq!(swept, lu);
        }
        Ok(())
    }

    #[test]
    fn complex_ldl_rejects_dense_branch_order_on_series_rlc_rail() -> Result<()> {
        check_series_rlc_rail(20)?;
        check_series_rlc_rail(512)
    }

    fn check_series_rlc_rail(loads: usize) -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        b.named_current("I1", GROUND, rail, Source::Dc(1.), ONE)?;
        b.resistor(rail, GROUND, 1.);
        for _ in 0..loads {
            let r = b.private_node();
            let l = b.private_node();
            b.resistor(rail, r, 1.);
            b.inductor(r, l, 1e-9);
            b.capacitor(l, GROUND, 1e-9);
        }
        let c = b.build()?;
        c.with_lti(&Backend::Sparse, |_, _, matrix| {
            assert!(matrix.is_complex_symmetric_candidate());
            let p = &matrix.pattern;
            let amd = ComplexSymPlan::build_interior(p.n, &p.col_ptr, &p.row_idx).unwrap();
            assert!(amd.factor_nnz() <= p.row_idx.len());
            assert!(p.row_idx.len().max(2 * amd.factor_nnz()) < loads * (loads - 1) / 2);
            assert!(matrix.complex_sym_plan().is_none());
            Ok(())
        })?;
        check_ldl_fallback(&c, &[1., 1e3, 1e6, 1e9])
    }

    #[test]
    fn complex_ldl_two_grounded_windings_reject_cancellation_at_one_hz() -> Result<()> {
        let mut b = CircuitBuilder::new();
        for name in ["a", "b"] {
            let rail = b.node(name);
            b.named_current(name, GROUND, rail, Source::Dc(0.), ONE)?;
            b.inductor(rail, GROUND, 1e-9);
            b.resistor(rail, GROUND, 1000.);
            for _ in 0..64 {
                let tap = b.private_node();
                b.resistor(rail, tap, 1000.);
                b.capacitor(tap, GROUND, 1e-12);
            }
        }
        let c = b.build()?;
        // Scaling keeps the multipliers small, but subtracting ~1 kV
        // terms to recover ~6 nV spoils the original winding equations.
        c.with_lti(&Backend::Sparse, |_, _, matrix| {
            let plan = matrix.complex_sym_plan().unwrap();
            let mut ws = ComplexLdlWorkspace::new(&plan);
            let mut stamp = vec![Z::default(); matrix.conductance.len()];
            matrix.stamp_at(1., &mut stamp, &mut Vec::new())?;
            let rhs = c.ac_rhs(None)?;
            assert!(matrix.zero_ac_rails(&rhs).is_empty());
            let mut x = rhs.clone();
            plan.factor_into(&stamp, &mut ws).unwrap();
            assert!(ws.max_multiplier() <= LDL_SWEEP_MAX_MULTIPLIER);
            plan.apply_into(&ws, &mut x).unwrap();
            assert!(x.iter().all(|v| v.is_finite()));
            assert!(certified_residual(&matrix.pattern, &stamp, &x, &rhs, false).is_err());
            assert!(matrix.try_symmetric_complex_solve(1., &rhs)?.is_none());
            Ok(())
        })?;
        check_ldl_fallback(&c, &[1., 2., 4., 8.])
    }

    #[test]
    fn complex_ldl_dc_supply_in_passive_mesh_keeps_zero_ac_voltage() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let drive = b.node("drive");
        let supply = b.node("supply");
        let (mut top, mut bottom) = (drive, supply);
        for _ in 0..20 {
            let a = b.private_node();
            let z = b.private_node();
            b.resistor(top, a, 1.);
            b.resistor(bottom, z, 2.);
            b.resistor(a, z, 3.);
            b.capacitor(a, GROUND, 1e-9);
            b.capacitor(z, GROUND, 2e-9);
            (top, bottom) = (a, z);
        }
        b.resistor(drive, GROUND, 1.);
        b.resistor(supply, GROUND, 1.);
        b.named_voltage("Vin", drive, GROUND, Source::Dc(0.), ONE)?;
        b.voltage(supply, GROUND, Source::Dc(1.));
        let c = b.build()?;
        let rhs = c.ac_rhs(None)?;
        let grid = [1., 1e3, 1e6, 1e8];
        c.with_lti(&Backend::Sparse, |_, _, matrix| {
            // In natural order the uncorrected backsolve leaves ~3e-17 V
            // on the DC-only supply at 1 kHz.
            assert_eq!(matrix.zero_ac_rails(&rhs), [supply.0]);
            let lu = matrix.parallel_sweep(&grid, 1, |_, lu, work| {
                let mut x = rhs.clone();
                lu.solve(&mut x, work);
                Ok(x)
            })?;
            let run = |workers| -> Result<_> {
                let points = matrix
                    .try_ldl_ac_sweep(&grid, &rhs, workers, &|p| p.x.clone())?
                    .expect("direct LDL");
                for (x, reference) in points.iter().zip(&lu) {
                    assert_eq!(x[supply.0], Z::default());
                    for (i, (&a, &b)) in x.iter().zip(reference).enumerate() {
                        let scale = if i == supply.0 { 1. } else { b.abs() };
                        assert!((a - b).abs() <= 1e-12 * scale, "{a:?} vs {b:?}");
                    }
                }
                Ok(points
                    .into_iter()
                    .flatten()
                    .map(|z| [z.re.to_bits(), z.im.to_bits()])
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(4)?);
            Ok(())
        })
    }

    #[test]
    fn complex_ldl_two_ideal_rails_fall_back_to_pivoted_lu() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let vdd = b.node("vdd");
        let vss = b.node("vss");
        b.named_voltage("Vdd", vdd, GROUND, Source::Dc(1.), ONE)?;
        b.voltage(GROUND, vss, Source::Dc(0.));
        for _ in 0..1000 {
            let tap = b.private_node();
            b.resistor(vdd, tap, 1000.);
            b.capacitor(tap, vss, 1e-12);
        }
        let c = b.build()?;
        // The taps reduce to [Y, -Y; -Y, Y]. A scalar pivot on the
        // second rail is unreliable even at nonzero frequency.
        assert!(c.ac_solve_symmetric(1e6, None, &Backend::Sparse)?.is_none());
        check_ldl_fallback(&c, &[0., 1., 1e6, 1e9])
    }

    #[test]
    fn complex_ldl_rejects_finite_solution_with_bad_original_residual() -> Result<()> {
        // The rail pivot is 8 S. Its voltage rounds to zero, so every
        // solution entry is finite but the original rail KCL has 100% error.
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        b.resistor(rail, GROUND, 0.125);
        for _ in 0..64 {
            let tap = b.private_node();
            b.resistor(rail, tap, 1.);
        }
        let c = b.build()?;
        c.with_lti(&Backend::Auto, |_, _, matrix| {
            let mut rhs = vec![Z::default(); matrix.pattern.n];
            rhs[rail.0].re = f64::from_bits(1);
            let project = |_: &mut AcPoint| -> () { panic!("projected an invalid solution") };
            assert!(matrix.try_ldl_ac_sweep(&[1.], &rhs, 1, &project)?.is_none());
            Ok(())
        })
    }

    #[test]
    fn complex_ldl_residual_rejects_nonfinite_x_and_overflowing_products() -> Result<()> {
        // [2, -1; -1, 1] x = [MAX, 0] has a finite solution [MAX, MAX],
        // but the first product in the original equations overflows.
        let c = parse_netlist("R1 a 0 1\nR2 a b 1")?;
        c.with_lti(&Backend::Sparse, |_, _, matrix| {
            let plan = matrix.complex_sym_plan().unwrap();
            let mut ws = ComplexLdlWorkspace::new(&plan);
            let mut stamp = vec![Z::default(); matrix.conductance.len()];
            matrix.stamp_at(1., &mut stamp, &mut Vec::new())?;
            let rhs = [Z::new(f64::MAX, 0.), Z::default()];
            let mut x = rhs;
            assert!(!matrix.solve_ldl(&plan, &mut ws, &stamp, &rhs, &[], &mut x));
            assert_eq!(x, [rhs[0]; 2]);
            for transpose in [false, true] {
                let residual =
                    |x: &[Z], b: &[Z]| certified_residual(&matrix.pattern, &stamp, x, b, transpose);
                assert!(residual(&x, &rhs).is_err());
                let unit = [ONE, Z::default()];
                assert_eq!(residual(&[ONE, ONE], &unit)?, 0.);
                for v in [Z::new(f64::NAN, 0.), Z::new(0., f64::INFINITY)] {
                    assert!(residual(&[v, ONE], &unit).is_err());
                }
            }
            Ok(())
        })
    }

    #[test]
    fn ldl_sweep_over_its_buffer_budget_keeps_every_bit() -> Result<()> {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let mut deck = String::from("I1 0 n0 AC 1\n");
        for i in 0..40 {
            let j = i + 1;
            deck += &format!("R{i} n{i} n{j} 10\nC{i} n{j} 0 1p\nG{i} n{j} 0 n{j} 0 1e-4\n");
        }
        let c = parse_netlist(&deck)?;
        let rhs = c.ac_rhs(None)?;
        let grid = test_grid();
        c.with_lti(&Backend::Auto, |_, _, matrix| {
            let full = rhs.len() * grid.len() * std::mem::size_of::<Z>();
            let run = |budget, workers| -> Result<Vec<Vec<u64>>> {
                let calls = AtomicUsize::new(0);
                let points = matrix
                    .ldl_ac_sweep_within(budget, &grid, &rhs, workers, &|p: &mut AcPoint| {
                        calls.fetch_add(1, Ordering::Relaxed);
                        // Callers may take the storage.
                        let x = std::mem::take(&mut p.x);
                        let bits = x.iter().flat_map(|z| [z.re.to_bits(), z.im.to_bits()]);
                        std::iter::once(p.frequency_hz.to_bits())
                            .chain(bits)
                            .collect()
                    })?
                    .expect("LDL applies");
                assert_eq!(calls.into_inner(), grid.len());
                Ok(points)
            };
            let expected = run(full, 1)?;
            for budget in [full, full - 1, 0] {
                for workers in [1, 3, 20] {
                    assert_eq!(run(budget, workers)?, expected, "{budget} B, {workers}T");
                }
            }
            Ok(())
        })
    }

    #[test]
    fn ldl_sweep_leaves_small_systems_and_unstable_pivots_to_lu() -> Result<()> {
        // The source row next to a 1 mS node needs a multiplier of 1000.
        for (drive, nodes, budgeted, public) in [
            ("I1 0 n0 AC 1", 40, true, true),
            ("I1 0 n0 AC 1", 4, true, false),
            ("V1 in 0 AC 1\nRs in n0 1k", 40, false, false),
        ] {
            let mut deck = format!("{drive}\n");
            for i in 0..nodes {
                let j = i + 1;
                deck += &format!("R{i} n{i} n{j} 10\nC{i} n{j} 0 1p\nRg{i} n{j} 0 10k\n");
            }
            let c = parse_netlist(&deck)?;
            let rhs = c.ac_rhs(None)?;
            let grid = test_grid();
            let project = |p: &mut AcPoint| p.x.clone();
            let (lu, ldl) = c.with_lti(&Backend::Auto, |_, _, matrix| {
                assert!(matrix.is_complex_symmetric_candidate());
                let ldl = matrix.ldl_ac_sweep_within(usize::MAX, &grid, &rhs, 1, &project)?;
                assert_eq!(ldl.is_some(), budgeted, "{drive}, {nodes} nodes");
                let used = matrix.try_ldl_ac_sweep(&grid, &rhs, 1, &project)?;
                assert_eq!(used.is_some(), public, "{drive}, {nodes} nodes");
                let lu = matrix.parallel_sweep(&grid, 1, |_, lu, work| {
                    let mut x = rhs.clone();
                    lu.solve(&mut x, work);
                    Ok(x)
                })?;
                Ok((lu, ldl))
            })?;
            let swept = c.map_ac_frequencies(&grid, None, 1, &Backend::Auto, |p| p.x)?;
            assert_eq!(swept, if public { ldl.unwrap() } else { lu.clone() });
            for (a, b) in swept.iter().flatten().zip(lu.iter().flatten()) {
                assert!((*a - *b).abs() <= 1e-12 * b.abs(), "{a:?} vs {b:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn unbuffered_ldl_sweep_projects_nothing_before_falling_back() -> Result<()> {
        // At the last frequency node `in` cannot eliminate the source row.
        let c = parse_netlist("V1 in 0 AC 1\nR1 in 0 1e19\nR2 in a 1e19\nR3 a 0 1k\nC1 in a 1u")?;
        let rhs = c.ac_rhs(None)?;
        c.with_lti(&Backend::Auto, |_, _, matrix| {
            for budget in [usize::MAX, 0] {
                for workers in [1, 4] {
                    let project =
                        |_: &mut AcPoint| -> () { panic!("projected before the grid passed") };
                    let grid = [1e6, 2e6, 3e6, 1e-20];
                    let points =
                        matrix.ldl_ac_sweep_within(budget, &grid, &rhs, workers, &project)?;
                    assert!(points.is_none());
                }
            }
            Ok(())
        })
    }

    #[test]
    fn unbuffered_ldl_second_pass_divergence_falls_back_to_lu_per_point() -> Result<()> {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let mut deck = String::from("I1 0 n0 AC 1\n");
        for i in 0..40 {
            let j = i + 1;
            deck += &format!("R{i} n{i} n{j} 10\nC{i} n{j} 0 1p\nG{i} n{j} 0 n{j} 0 1e-4\n");
        }
        let c = parse_netlist(&deck)?;
        let rhs = c.ac_rhs(None)?;
        let grid = test_grid();
        let bad = grid[5];
        c.with_lti(&Backend::Auto, |_, _, matrix| {
            let lu = matrix.parallel_sweep(&grid, 1, |_, lu, work| {
                let mut x = rhs.clone();
                lu.solve(&mut x, work);
                Ok(x)
            })?;
            let clean = matrix
                .ldl_ac_sweep_within(0, &grid, &rhs, 1, &|p: &mut AcPoint| p.x.clone())?
                .expect("LDL applies");
            for workers in [1, 3, 20] {
                let calls = AtomicUsize::new(0);
                let points = matrix
                    .ldl_ac_sweep_replaying(
                        0,
                        &grid,
                        &rhs,
                        workers,
                        &|p: &mut AcPoint| {
                            calls.fetch_add(1, Ordering::Relaxed);
                            p.x.clone()
                        },
                        &|hz| hz != bad,
                    )?
                    .expect("a diverged replay must not abort the sweep");
                assert_eq!(calls.into_inner(), grid.len(), "{workers}T");
                for (i, (&hz, x)) in grid.iter().zip(&points).enumerate() {
                    if hz == bad {
                        for (a, b) in x.iter().zip(&lu[i]) {
                            assert!((*a - *b).abs() <= 1e-12 * b.abs(), "{a:?} vs {b:?}");
                        }
                    } else {
                        assert_eq!(*x, clean[i], "{workers}T, point {i}");
                    }
                }
            }
            Ok(())
        })
    }

    #[test]
    fn symmetric_single_point_solve_declines_unstable_multipliers() -> Result<()> {
        // A source row beside a weakly loaded node: the same circuit the sweep
        // gate leaves to LU. The single-point path must decline it as well.
        let mut deck = String::from("V1 in 0 AC 1\nRs in n0 1k\n");
        for i in 0..40 {
            let j = i + 1;
            deck += &format!("R{i} n{i} n{j} 10\nC{i} n{j} 0 1p\nRg{i} n{j} 0 10k\n");
        }
        let c = parse_netlist(&deck)?;
        c.with_lti(&Backend::Auto, |_, _, matrix| {
            assert!(matrix.is_complex_symmetric_candidate());
            Ok(())
        })?;
        for hz in test_grid() {
            assert!(
                c.ac_solve_symmetric(hz, None, &Backend::Auto)?.is_none(),
                "{hz} Hz"
            );
        }
        // A stable passive ladder still takes the fast path.
        let mut deck = String::from("I1 0 n0 AC 1\n");
        for i in 0..40 {
            let j = i + 1;
            deck += &format!("R{i} n{i} n{j} 10\nC{i} n{j} 0 1p\nRg{i} n{j} 0 10k\n");
        }
        let c = parse_netlist(&deck)?;
        assert!(c.ac_solve_symmetric(1e6, None, &Backend::Auto)?.is_some());
        Ok(())
    }

    fn noise_bits(p: NoisePoint) -> [u64; 3] {
        [p.frequency_hz, p.output_psd, p.input_psd].map(f64::to_bits)
    }

    pub(super) fn four_way<T: std::fmt::Debug + PartialEq>(
        run: impl Fn(bool, usize) -> Result<Vec<T>>,
    ) -> Result<()> {
        let reference = run(true, 1)?;
        assert!(reference.len() >= 20);
        for (baseline, workers) in [(true, 20), (false, 1), (false, 20)] {
            let points = run(baseline, workers)?;
            assert_eq!(reference.len(), points.len());
            for (i, (a, b)) in reference.iter().zip(points).enumerate() {
                assert_eq!(*a, b, "baseline={baseline}, {workers}T, point {i}");
            }
        }
        Ok(())
    }

    // Rebuild every CSC slot, including structural zeros, and use fresh LU
    // storage for each of the original fixed pivot-search chunks.
    pub(super) fn baseline_sweep<T: Send>(
        matrix: &FrozenMatrix,
        grid: &[f64],
        workers: usize,
        sample: impl Fn(f64, &mut SweepLane) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        let mut chunks: Vec<Vec<T>> = (0..SWEEP_CHUNKS).map(|_| Vec::new()).collect();
        let boundary =
            |i: usize| i * (grid.len() / SWEEP_CHUNKS) + i.min(grid.len() % SWEEP_CHUNKS);
        parallel(&mut chunks, workers, 1, |i, points| {
            let mut lane = matrix.lane(ComplexGpLu::analyze(&matrix.pattern)?);
            for &hz in &grid[boundary(i)..boundary(i + 1)] {
                for ((v, &g), &c) in lane
                    .values
                    .iter_mut()
                    .zip(&matrix.conductance)
                    .zip(&matrix.capacitance)
                {
                    *v = Z::new(g, (c * hz) * std::f64::consts::TAU);
                }
                for delay in &matrix.line_delays {
                    delay.apply(hz, &mut lane.values);
                }
                if hz == 0. {
                    for &(k, diagonal) in &matrix.dc_chords {
                        lane.values[k].re = diagonal;
                    }
                }
                lane.scattering.clear();
                for (channel, slots) in matrix.channels.iter().zip(&matrix.channel_slots) {
                    let s = channel.scattering(hz)?;
                    for (&k, &entry) in slots.iter().zip(&s) {
                        lane.values[k] += entry;
                    }
                    lane.scattering.push(s);
                }
                lane.lu.factor_frequency(&lane.values)?;
                points.push(sample(hz, &mut lane)?);
            }
            Ok(())
        })?;
        Ok(chunks.into_iter().flatten().collect())
    }

    #[test]
    fn cap_entries_keep_negative_zero_and_skip_unmatched_charge() {
        let pattern = CscPattern {
            n: 3,
            col_ptr: vec![0, 2, 3, 5],
            row_idx: vec![0, 2, 1, 0, 2],
        };
        let mut c = crate::linear::Matrix::new(3);
        c.replace_row(0, vec![(1, 7.), (2, -0.)]);
        c.replace_row(1, vec![(1, 0.)]);
        c.replace_row(2, vec![(0, -1.), (2, 2.)]);
        let (values, active) = align_capacitance(&pattern, &c);
        assert_eq!(active, [1, 3, 4]);
        assert_eq!(
            values.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            [0., -1., 0., -0., 2.].map(f64::to_bits)
        );
    }

    #[test]
    fn cap_entries_four_way_zero_ulp() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [p, q] = ["p", "q"].map(|name| b.node(name));
        b.named_current("drive", GROUND, p, Source::Dc(0.), Z::new(1., -0.25))?;
        b.resistor(p, GROUND, 37.);
        b.resistor(q, GROUND, 81.);
        b.capacitor(p, GROUND, 1.7e-10);
        b.tline(crate::Tline {
            p1: p,
            n1: GROUND,
            p2: q,
            n2: GROUND,
            z0: 50.,
            td: 2e-9,
        })?;
        let circuit = b.build()?;
        let grid = [-0., 0., 7.1e8, 1., -0., 1e6, 1e6].repeat(7);
        circuit.with_lti(&Backend::Auto, |c, bias, matrix| {
            let (_, charge) = c.ac_jacobians(0., bias)?;
            for (j, col) in matrix.pattern.col_ptr.windows(2).enumerate() {
                for k in col[0]..col[1] {
                    assert_eq!(
                        matrix.capacitance[k].to_bits(),
                        charge.get(matrix.pattern.row_idx[k], j).to_bits()
                    );
                }
            }
            assert!(!matrix.cap_entries.is_empty());
            assert!(matrix.cap_entries.len() < matrix.conductance.len());
            for &hz in &grid {
                for (tail, &cap) in matrix.noise_tails(hz).zip(&matrix.capacitance) {
                    let expected = crate::complex::product_tail(cap, hz, std::f64::consts::TAU);
                    assert_eq!(tail.im.to_bits(), expected.to_bits());
                }
            }
            let rhs = c.ac_rhs(None)?;
            let sample = |hz: f64, lane: &mut SweepLane| {
                let mut x = rhs.clone();
                lane.lu.solve(&mut x, &mut lane.work);
                let mut bits = vec![hz.to_bits()];
                for z in lane.values.iter().chain(&x) {
                    bits.extend([z.re.to_bits(), z.im.to_bits()]);
                }
                Ok(bits)
            };
            four_way(|baseline, workers| {
                if baseline {
                    baseline_sweep(&matrix, &grid, workers, sample)
                } else {
                    matrix.frequency_sweep(workers)?.run(
                        &grid,
                        || Ok(()),
                        |_, _, hz, lane| sample(hz, lane),
                    )
                }
            })
        })
    }

    #[test]
    fn zero_flicker_still_validates_frequency_and_adds_signed_zero() {
        let source = BiasNoise {
            p: Node(0),
            n: GROUND,
            white: -0.,
            flicker: PowerLaw::default(),
        };
        for hz in [-1., -0., 0., f64::INFINITY, f64::NAN] {
            assert_eq!(
                source.density(hz).unwrap_err(),
                source.flicker.density(hz).unwrap_err()
            );
        }
        assert_eq!(
            source.density(1.).unwrap().to_bits(),
            (-0.0_f64 + 0.).to_bits()
        );
    }

    #[test]
    fn noise_four_way_zero_ulp() -> Result<()> {
        let c = parse_netlist("I1 0 a DC 500u AC 1\nRa a 0 1k\nRb b 0 1k\nC1 a b 1u\nD1 a 0 dmod\n.model dmod D(IS=1p KF=1e-14 AF=1)")?;
        let output = (c.node("a").unwrap(), c.node("b").unwrap());
        let grid = test_grid();
        four_way(|baseline, workers| {
            if !baseline {
                return Ok(c
                    .noise_sweep_with_workers(&grid, output, "i1", workers, &Backend::Auto)?
                    .into_iter()
                    .map(noise_bits)
                    .collect());
            }
            c.with_lti(&Backend::Auto, |c, bias, matrix| {
                let sources = c.noise_at_bias(bias, None)?;
                let selector = c.output_selector(output)?;
                let (p, n) = c.drive_rows("i1")?;
                baseline_sweep(&matrix, &grid, workers, |hz, lane| {
                    let factor = lane.lu.noise_factor(matrix.noise_tails(hz));
                    let h = factor.refined_adjoint(&selector, &mut lane.work)?;
                    let gain = |p, n| noise_weight(&h, p).difference(noise_weight(&h, n)).power();
                    let power = sources
                        .iter()
                        .map(|s| {
                            Ok(gain(s.p, s.n)
                                .weighted(s.white + s.flicker.density(hz)?)
                                .value())
                        })
                        .sum::<Result<f64>>()?
                        + 0.;
                    Ok([
                        hz,
                        power,
                        crate::complex::ScaledPower::from(power).ratio(gain(p, n)),
                    ]
                    .map(f64::to_bits))
                })
            })
        })
    }

    #[test]
    fn ac_requires_excitation_unless_using_a_unit_drive() -> Result<()> {
        let sweep = AcSweep {
            scale: AcScale::Lin,
            points: 1,
            start: 1.,
            stop: 2.,
        };
        for cards in ["R1 a 0 4", "V1 a 0 2", "I1 0 a AC 0 90\nR1 a 0 4"] {
            let c = parse_netlist(cards)?;
            assert!(matches!(
                c.ac_sweep(&sweep, &Backend::Auto),
                Err(AmsError::ProtocolViolation(msg)) if msg.contains("nonzero AC excitation")
            ));
        }
        let c = parse_netlist("I1 0 a DC 1 AC 0\nR1 a 0 4")?;
        let a = c.node("a").unwrap();
        assert!(matches!(
            c.map_ac_frequencies(&[1.], Some("absent"), 1, &Backend::Auto, |p| p),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("unknown independent source absent")
        ));
        let unit = c.map_ac_frequencies(&[1.], Some("I1"), 1, &Backend::Auto, |p| p.x[a.0])?;
        assert_eq!(unit, [Z::new(4., 0.)]);
        let noise = c.noise_sweep(&[1.], (a, GROUND), "i1", &Backend::Auto)?;
        assert!(noise[0].output_psd.is_finite() && noise[0].output_psd > 0.);
        assert_eq!(noise[0].input_psd, noise[0].output_psd / 16.);

        let c = parse_netlist("I1 0 a AC 1\nI2 a 0 AC 1\nR1 a 0 4")?;
        assert_eq!(c.ac_sweep(&sweep, &Backend::Auto)?[0].x, [Z::default()]);
        Ok(())
    }

    #[test]
    fn ac_validates_all_frequencies_and_drive_sum_before_projection() -> Result<()> {
        let c = parse_netlist("I1 0 a AC 1\nR1 a 0 1")?;
        let run = |c: &Circuit, grid: &[f64]| {
            c.map_ac_frequencies(grid, None, 1, &Backend::Auto, |_| {
                panic!("unexpected projection")
            })
        };
        assert!(
            matches!(run(&c, &[]), Err(AmsError::ProtocolViolation(msg)) if msg.contains("frequency"))
        );
        for hz in [-1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                run(&c, &[1., hz]),
                Err(AmsError::ProtocolViolation(msg)) if msg.contains("frequency[1]")
            ));
        }
        assert!(matches!(
            run(&c, &[0., f64::from_bits(1)]),
            Err(AmsError::ProtocolViolation(msg))
                if msg.contains("frequency[1]") && msg.contains("subnormal")
        ));
        let valid = [0., f64::MIN_POSITIVE];
        assert_eq!(
            c.map_ac_frequencies(&valid, None, 1, &Backend::Auto, |p| p.frequency_hz)?,
            valid
        );
        let c = parse_netlist("I1 0 a AC 1e308\nI2 0 a AC 1e308\nR1 a 0 1")?;
        assert!(matches!(
            run(&c, &[1.]),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("non-finite sum")
        ));
        // The input is representable, but the voltage across 4 ohms is not.
        let c = parse_netlist("I1 0 a AC 1e308\nR1 a 0 4")?;
        assert!(matches!(
            run(&c, &[1.]),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("non-finite AC solution")
        ));
        Ok(())
    }

    #[test]
    fn noise_checks_both_output_rows_before_solving() -> Result<()> {
        let c = parse_netlist("I1 0 a 1\nR1 a 0 4")?;
        let a = c.node("a").unwrap();
        let missing = Node(17);
        for (output, diagnostic) in [
            ((missing, GROUND), "output node (row 17)"),
            ((a, missing), "output reference node (row 17)"),
            ((a, a), "distinct"),
            ((GROUND, GROUND), "distinct"),
        ] {
            assert!(matches!(
                c.ranked_noise_sweep(&[1.], output, "i1", 1, 1, &Backend::Auto),
                Err(AmsError::ProtocolViolation(msg)) if msg.contains(diagnostic)
            ));
        }
        assert!(matches!(
            c.noise_sweep(&[1.], (a, GROUND), "absent", &Backend::Auto),
            Err(AmsError::ProtocolViolation(msg)) if msg.contains("unknown independent source absent")
        ));
        Ok(())
    }

    #[test]
    fn single_point_ac_and_noise_match_linear_and_nonlinear_sweeps_bitwise() -> Result<()> {
        for load in ["R2 out 0 2k", "D1 out 0 1p 25m"] {
            let c = parse_netlist(&format!(
                "V1 in 0 DC 0.5 AC 1 30\nR1 in out 1k\nC1 out 0 1u\n{load}"
            ))?;
            let output = (c.node("out").unwrap(), GROUND);
            let sweep = AcSweep {
                scale: AcScale::Lin,
                points: 3,
                start: 100.,
                stop: 300.,
            };
            let ac = c.ac_sweep(&sweep, &Backend::Auto)?;
            let noise = c.noise_sweep(&sweep.frequencies()?, output, "v1", &Backend::Auto)?;
            let bits = |point: &AcPoint| {
                point
                    .x
                    .iter()
                    .map(|z| [z.re.to_bits(), z.im.to_bits()])
                    .collect::<Vec<_>>()
            };
            let psd = |p: NoisePoint| [p.output_psd.to_bits(), p.input_psd.to_bits()];
            for scale in [AcScale::Lin, AcScale::Dec, AcScale::Oct] {
                let single = AcSweep {
                    scale,
                    points: 1,
                    start: 200.,
                    stop: if scale == AcScale::Lin { 300. } else { 200. },
                };
                let a = c.ac_sweep(&single, &Backend::Auto)?;
                let n = c.noise_sweep(&single.frequencies()?, output, "v1", &Backend::Auto)?;
                assert_eq!((a.len(), n.len()), (1, 1));
                assert_eq!((a[0].frequency_hz, n[0].frequency_hz), (200., 200.));
                assert!(a[0].x.iter().all(|v| v.is_finite()));
                assert!(n[0].output_psd.is_finite() && n[0].input_psd.is_finite());
                assert_eq!(bits(&a[0]), bits(&ac[1]));
                assert_eq!(psd(n[0]), psd(noise[1]));
            }
        }
        Ok(())
    }

    #[test]
    fn ac_magnitude_and_phase_match_owned_solutions_bitwise_across_decades() -> Result<()> {
        let c = parse_netlist(
            "V1 in 0 AC 2 35\nI1 in out AC 0.4m -20\nR1 in mid 330\nC1 mid 0 2n\nR2 mid out 1k\nC2 out 0 1u",
        )?;
        let out = c.node("out").unwrap().0;
        let grid = AcSweep {
            scale: AcScale::Dec,
            points: 17,
            start: 0.1,
            stop: 1e8,
        }
        .frequencies()?;
        let spectrum = |point: &AcPoint| {
            let z = point.x[out];
            [
                point.frequency_hz.to_bits(),
                z.re.to_bits(),
                z.im.to_bits(),
                z.abs().to_bits(),
                z.im.atan2(z.re).to_degrees().to_bits(),
            ]
        };
        for source in [None, Some("v1")] {
            let owned = c.map_ac_frequencies(&grid, source, 1, &Backend::Auto, |p| p)?;
            let expected: Vec<_> = owned.iter().map(spectrum).collect();
            assert_eq!(expected.len(), grid.len());
            assert_ne!(expected[0][3], expected[grid.len() - 1][3]);
            assert_ne!(expected[0][4], expected[grid.len() - 1][4]);
            for workers in [1, 20] {
                let actual =
                    c.map_ac_frequencies_ref(&grid, source, workers, &Backend::Auto, spectrum)?;
                assert_eq!(actual, expected, "source={source:?}, workers={workers}");
            }
        }
        Ok(())
    }

    #[test]
    fn ac_projections_reuse_one_solution_per_lane() -> Result<()> {
        let c = parse_netlist("I1 0 a AC 1 45\nR1 a 0 1k\nC1 a 0 2u")?;
        let grid = test_grid();
        let run = |workers| {
            c.map_ac_frequencies_ref(&grid, None, workers, &Backend::Auto, |p| {
                let z = p.x[0];
                (
                    p.x.as_ptr() as usize,
                    [z.abs().to_bits(), z.im.atan2(z.re).to_bits()],
                )
            })
        };
        let serial = run(1)?;
        let parallel = run(20)?;
        assert_eq!(parallel.len(), grid.len());
        assert!(serial.iter().all(|p| p.0 == serial[0].0));
        // 47 points split into seven chunks of three and thirteen of two.
        for (i, (a, b)) in serial.iter().zip(&parallel).enumerate() {
            assert_eq!(a.1, b.1, "frequency {} Hz", grid[i]);
            let start = if i < 21 { i - i % 3 } else { i - (i - 21) % 2 };
            assert_eq!(b.0, parallel[start].0);
        }
        Ok(())
    }

    #[test]
    fn sweep_reuses_lane_factors_across_chunks_and_batches() -> Result<()> {
        let c = parse_netlist("I1 0 a AC 1\nR1 a 0 1k\nC1 a 0 2u")?;
        c.with_lti(&Backend::Auto, |_, _, matrix| {
            let mut sweep = matrix.frequency_sweep(3)?;
            let grid = test_grid();
            let mut factors = 0;
            let mut refactors = 0;
            for batch in [&grid[..], &grid[..2], &grid[..1]] {
                let points = sweep.indexed_sweep(batch, |i, hz, _, _, _| Ok((i, hz)))?;
                assert_eq!(
                    points,
                    batch.iter().copied().enumerate().collect::<Vec<_>>()
                );
                let chunks = batch.len().min(SWEEP_CHUNKS);
                factors += chunks as u64;
                refactors += (batch.len() - chunks) as u64;
                assert_eq!(sweep.lanes.len(), 3);
                let stats = sweep.lanes.iter().map(|lane| lane.lu.stats());
                assert_eq!(stats.clone().map(|s| s.factor_calls).sum::<u64>(), factors);
                assert_eq!(stats.map(|s| s.refactor_calls).sum::<u64>(), refactors);
            }
            Ok(())
        })
    }

    #[test]
    fn noise_rejects_empty_and_invalid_grids_and_zero_input_gain() -> Result<()> {
        let c = parse_netlist("I1 0 a AC 1\nRa a 0 1\nRb b 0 1")?;
        let a = c.node("a").unwrap();
        let b = c.node("b").unwrap();
        let sweep = |grid: &[f64], node| c.noise_sweep(grid, (node, GROUND), "i1", &Backend::Auto);
        let invalid_grid = |grid: &[f64]| {
            assert!(matches!(
                sweep(grid, a),
                Err(crate::api::AmsError::ProtocolViolation(msg)) if msg.contains("positive finite frequencies")
            ));
        };
        invalid_grid(&[]);
        for hz in [0., -0., -0.25, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            invalid_grid(&[0.25, hz, 1.]);
        }
        // The isolated resistor has output noise but no transfer from I1.
        assert!(matches!(
            sweep(&[0.5], b),
            Err(crate::api::AmsError::ProtocolViolation(msg)) if msg.contains("input referral")
        ));
        Ok(())
    }

    #[test]
    fn diode_flicker_preserves_sub_hertz_grid_and_rejects_overflow() -> Result<()> {
        let c = parse_netlist("V1 a 0 .45 AC 1\nD1 a 0 z\n.model z D(IS=1p KF=1 AF=1)")?;
        let branch = c.branch("v1").unwrap();
        let current = c.dc(0., &Backend::Auto)?[branch.0].abs();
        let sweep =
            |grid: &[f64]| c.ranked_noise_sweep(grid, (branch, GROUND), "v1", 1, 2, &Backend::Auto);
        let grid = [1., 0.25, 0.5];
        let rows = sweep(&grid)?;
        assert_eq!(rows.len(), grid.len());
        for (row, hz) in rows.iter().zip(grid) {
            assert_eq!(row.point.frequency_hz, hz);
            assert!(row.point.input_psd.is_finite());
            let expected = crate::device::shot_noise(current) + current / hz;
            assert!((row.point.output_psd / expected - 1.).abs() < 1e-7);
        }
        assert!(matches!(
            sweep(&[f64::from_bits(1)]),
            Err(crate::api::AmsError::ProtocolViolation(msg)) if msg.contains("1/f noise density")
        ));
        Ok(())
    }

    #[test]
    fn planned_noise_matches_pivoted_adjoint_with_and_without_refinement() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let mut prev = input;
        // A resistive ladder with shunts is well conditioned at low f.
        // At high f the large floating capacitor nearly shorts its ends.
        for i in 0..64 {
            let next = b.private_node();
            b.resistor(prev, next, 10. + (i % 7) as f64);
            b.resistor(prev, GROUND, 100.);
            b.capacitor(prev, GROUND, 1e-14);
            prev = next;
        }
        b.capacitor(input, prev, 1e-6);
        let c = b.build()?;
        c.with_lti(&Backend::Auto, |_, _, matrix| {
            let plan = FixedLuPlan::build(&matrix, 1.).unwrap();
            let mut f = plan.workspace();
            let mut reference = matrix.lane(matrix.symbolic.workspace(&matrix.pattern)?);
            let selector = c.output_selector((prev, input))?;
            let mut work = vec![Z::default(); selector.len()];
            let mut scratch = AdjointWork::default();
            for (hz, refine) in [(1., false), (1e7, true), (10., false)] {
                matrix.factor_at(&mut reference, hz)?;
                let factor = reference.lu.noise_factor(matrix.noise_tails(hz));
                assert_eq!(factor.needs_refinement(), refine);
                let expected = factor.refined_adjoint(&selector, &mut reference.work)?;
                assert!(plan.factor(&mut f, hz, hz == 1.));
                let actual = plan.adjoint(&f, hz, &selector, &mut work, &mut scratch)?;
                for (a, b) in actual.windows(2).zip(expected.windows(2)) {
                    let bits = |pair: &[ComplexSum]| {
                        let z = pair[0].difference(pair[1]);
                        [z.re.to_bits(), z.im.to_bits()]
                    };
                    assert_eq!(bits(a), bits(b));
                }
            }
            Ok(())
        })
    }

    #[test]
    fn fixed_lu_follows_locked_pivots_and_falls_back_before_projection() -> Result<()> {
        // This two-row block changes its fresh pivot between 1 and 73 Hz.
        // At 73 Hz the locked off-diagonal is still valid. At 1 kHz the
        // conservative multiplier bound sends us to the general LU.
        // Pad past the dense threshold with independent RC nodes.
        let mut deck = String::from("I1 0 a AC 1\nRa a 0 100\nCa a 0 1m\nG1 b 0 a 0 1\nRb b 0 1.7\nG2 a 0 b 0 0.37\nCb b 0 2m\n");
        for i in 0..40 {
            deck += &format!("R{i} p{i} 0 47\nC{i} p{i} 0 1n\n");
        }
        let c = parse_netlist(&deck)?;
        let grid = [1., 73., 1e3, 73., 73., 12., -0., 0.].repeat(10);
        let rhs = c.ac_rhs(None)?;
        let bits = |x: &[Z]| {
            x.iter()
                .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect::<Vec<_>>()
        };
        let expected = c.with_lti(&Backend::Auto, |_, _, matrix| {
            let sweep = PlannedSweep::new(&matrix, &grid);
            assert!(sweep.plan.is_some());
            let mut lane = sweep.lane();
            for hz in [1., 73.] {
                sweep.at(&mut lane, hz)?;
                assert!(!lane.fallback);
            }
            sweep.at(&mut lane, 1e3)?;
            assert!(lane.fallback);
            baseline_sweep(&matrix, &grid, 1, |_, lane| {
                let mut x = rhs.clone();
                lane.lu.solve(&mut x, &mut lane.work);
                Ok(bits(&x))
            })
        })?;
        for workers in [1, 4, 8, 20] {
            let calls = std::sync::atomic::AtomicUsize::new(0);
            let actual = c.map_ac_frequencies_ref(&grid, None, workers, &Backend::Auto, |p| {
                calls.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                bits(&p.x)
            })?;
            assert_eq!(calls.into_inner(), grid.len());
            assert_eq!(actual, expected);
        }
        Ok(())
    }

    #[test]
    fn ac_and_noise_keep_chunk_pivot_rounding_across_workers() -> Result<()> {
        // At 1 Hz the first diagonal is too small. At 73 Hz both pivots
        // are acceptable. The first 73 Hz point inherits the off-diagonal
        // pivot, while the next starts a new two-point chunk.
        let c = parse_netlist("I1 0 a AC 1\nRa a 0 100\nCa a 0 1m\nG1 b 0 a 0 1\nRb b 0 1.7\nG2 a 0 b 0 0.37\nCb b 0 2m")?;
        let b = c.node("b").unwrap();
        let grid = [1., 73., 73., 73.].repeat(10);
        let run = |grid: &[f64], workers| -> Result<_> {
            let ac = c.map_ac_frequencies(grid, None, workers, &Backend::Auto, |p| {
                p.x.into_iter()
                    .map(|z| [z.re.to_bits(), z.im.to_bits()])
                    .collect::<Vec<_>>()
            })?;
            let noise =
                c.noise_sweep_with_workers(grid, (b, GROUND), "i1", workers, &Backend::Auto)?;
            let psd = noise
                .into_iter()
                .map(|p| [p.output_psd.to_bits(), p.input_psd.to_bits()])
                .collect::<Vec<_>>();
            Ok((ac, psd))
        };
        let serial = run(&grid, 1)?;
        assert_ne!(serial.0[1], serial.0[2]);
        let fresh = run(&[73.], 1)?;
        assert_eq!(serial.0[2], fresh.0[0]);
        assert_eq!(serial.1[2], fresh.1[0]);
        for workers in [3, 20] {
            assert_eq!(serial, run(&grid, workers)?);
        }
        Ok(())
    }

    #[test]
    fn ac_rhs_preserves_both_quadratures_between_cancelling_sources() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let (p, n) = (b.node("p"), b.node("n"));
        let large = Z::new(1e20, -1e20);
        let small = Z::new(1., -2.);
        b.named_current("ia", p, n, Source::Dc(0.), large)?;
        b.named_current("ib", p, n, Source::Dc(0.), small)?;
        b.named_current("ic", n, p, Source::Dc(0.), large)?;
        let c = b.build()?;
        let rhs = c.ac_rhs(None)?;
        assert_eq!(rhs[p.0], small * -1.);
        assert_eq!(rhs[n.0], small);
        let unit = c.ac_rhs(Some("ic"))?;
        assert_eq!(unit[p.0], ONE);
        assert_eq!(unit[n.0], ONE * -1.);
        Ok(())
    }

    #[test]
    fn matched_attenuator_noise_figure_at_290k() -> Result<()> {
        use crate::passive::PassiveModel;
        let z0 = 50.;
        let grid = test_grid();
        for gain in [0.25, 1.] {
            let model = Arc::new(PassiveModel::from_modes(
                vec![17e-9, 2e-9],
                vec![0., gain, gain, 0.],
                vec![],
            )?);
            for voltage_waves in [false, true] {
                let mut b = CircuitBuilder::new();
                b.temp_c = Some(290. - 273.15);
                let input = b.node("input");
                let output = b.node("output");
                b.named_current("source", GROUND, input, Source::Dc(0.), ONE)?;
                b.resistor(input, GROUND, z0);
                // The input resistor supplies the reference noise. Silence the load.
                b.rf_port_at(output, GROUND, z0, 0., 0.)?;
                if voltage_waves {
                    b.passive_channel(&[input, output], z0, model.clone())?;
                } else {
                    b.passive_nport(&[(input, GROUND, z0), (output, GROUND, z0)], model.clone())?;
                }
                let circuit = b.build()?;
                let sweep = |workers| {
                    circuit.ranked_noise_sweep(
                        &grid,
                        (output, GROUND),
                        "source",
                        2,
                        workers,
                        &Backend::Auto,
                    )
                };
                let serial = sweep(1)?;
                let parallel = sweep(20)?;
                for (a, b) in serial.iter().zip(parallel) {
                    assert_eq!(a.point.output_psd.to_bits(), b.point.output_psd.to_bits());
                    assert_eq!(a.point.input_psd.to_bits(), b.point.input_psd.to_bits());
                    for ((label, psd), (other, replay)) in a.contributors.iter().zip(b.contributors)
                    {
                        assert_eq!(label, &other);
                        assert_eq!(psd.to_bits(), replay.to_bits());
                    }
                    let kt = 1.380649e-23 * 290.;
                    let nf = 10. * (a.point.input_psd / (4. * kt / z0)).log10();
                    assert!(
                        (nf + 20. * gain.log10()).abs() <= 0.02,
                        "gain {gain}, NF {nf} dB"
                    );
                    let (_, added) = a
                        .contributors
                        .iter()
                        .find(|(label, _)| &**label == "channel[0]")
                        .unwrap();
                    assert!((added / (kt * z0) - (1. - gain * gain)).abs() < 1e-12);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn white_and_flicker_noise_match_fresh_solves_across_workers() -> Result<()> {
        // The floating capacitor switches between direct and refined solves
        // over this grid. The shunts keep the same diagonal pivots throughout.
        let grid = test_grid();
        for load in ["", "D1 a 0 dmod\n.model dmod D(IS=1p KF=1e-14 AF=1)"] {
            let c = parse_netlist(&format!(
                "I1 0 a DC 500u AC 1\nRa a 0 1k\nRb b 0 1k\nC1 a b 1u\n{load}"
            ))?;
            let output = (c.node("a").unwrap(), c.node("b").unwrap());
            let sweep = |grid: &[f64], workers| {
                c.noise_sweep_with_workers(grid, output, "i1", workers, &Backend::Auto)
            };
            let serial = sweep(&grid, 1)?;
            let parallel = sweep(&grid, 20)?;
            assert_eq!((serial.len(), parallel.len()), (grid.len(), grid.len()));
            for (i, &hz) in grid.iter().enumerate() {
                let fresh = noise_bits(sweep(&[hz], 1)?[0]);
                assert_eq!(noise_bits(serial[i]), fresh, "serial at {hz} Hz, {load}");
                assert_eq!(
                    noise_bits(parallel[i]),
                    fresh,
                    "parallel at {hz} Hz, {load}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn well_conditioned_rc_noise_keeps_the_direct_solve_rounding() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [input, out] = ["in", "out"].map(|name| b.node(name));
        b.named_voltage("vin", input, GROUND, Source::Dc(2.), ONE)?;
        b.resistor(input, out, 1e3);
        b.capacitor(out, GROUND, 1e-6);
        let circuit = b.build()?;
        // These well-resolved transfers are part of the public numeric output.
        let expected = [
            (1.5087040664574975e-17, 1.6576071894000006e-17),
            (1.1884327467077707e-17, 1.6576071894e-17),
            (8.778469756805893e-18, 1.6576071894e-17),
        ];
        for workers in [1, 20] {
            let points = circuit.noise_sweep_with_workers(
                &[50., 100., 150.],
                (out, GROUND),
                "vin",
                workers,
                &Backend::Auto,
            )?;
            for (p, reference) in points.iter().zip(expected) {
                assert_eq!((p.output_psd, p.input_psd), reference);
            }
        }
        Ok(())
    }

    #[test]
    fn stiff_reactive_noise_resolves_a_small_differential_transfer() -> Result<()> {
        // A large floating capacitor makes the two adjoint voltages nearly
        // identical. The series RL shunt gives their difference both phases.
        let mut b = CircuitBuilder::new();
        let [a, d, mid] = ["a", "d", "mid"].map(|name| b.node(name));
        b.resistor(a, GROUND, 1.);
        b.resistor(mid, GROUND, 1.);
        b.inductor(d, mid, 1.);
        b.resistor(a, d, 4.);
        b.capacitor(a, d, 1e10);
        b.named_current("drive", d, a, Source::Dc(0.), ONE)?;
        let circuit = b.build()?;
        let grid: Vec<_> = test_grid().iter().map(|f| f.powf(0.1)).collect();
        let sweep = |workers| {
            circuit.ranked_noise_sweep(&grid, (a, GROUND), "drive", 3, workers, &Backend::Auto)
        };
        let thermal = crate::device::thermal_noise(300.15, 1.);
        for ((a, b), hz) in sweep(1)?.iter().zip(sweep(20)?).zip(grid) {
            let bits = |r: &RankedNoisePoint| {
                [r.point.frequency_hz, r.point.output_psd, r.point.input_psd].map(f64::to_bits)
            };
            assert_eq!(bits(a), bits(&b));
            assert_eq!(a.contributors, b.contributors);
            let w = std::f64::consts::TAU * hz;
            let shunt = ONE / Z::new(1., w);
            let bridge = Z::new(0.25, w * 1e10);
            let det = shunt + (ONE + shunt) * bridge;
            let gain2 = (shunt / det).norm2();
            let output = thermal
                * (((shunt + bridge) / det).norm2()
                    + (bridge * shunt / det).norm2()
                    + 0.25 * gain2);
            for (actual, expected) in [
                (a.point.output_psd, output),
                (a.point.input_psd, output / gain2),
                (a.contributors[2].1, 0.25 * thermal * gain2),
            ] {
                assert!(
                    (actual / expected - 1.).abs() < 1e-10,
                    "{hz}: {actual:e} vs {expected:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn stiff_reactive_noise_keeps_the_shunt_beside_a_floating_capacitor() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, d] = ["a", "d"].map(|name| b.node(name));
        b.resistor(a, GROUND, 1.);
        b.resistor(d, GROUND, 1.);
        b.capacitor(a, d, 1e9);
        b.capacitor(d, GROUND, 1.);
        b.named_current("drive", d, a, Source::Dc(0.), ONE)?;
        let circuit = b.build()?;
        let grid: Vec<_> = (1..=41).map(|i| f64::from(i) / 37.).collect();
        let sweep = |workers| {
            circuit.noise_sweep_with_workers(&grid, (a, GROUND), "drive", workers, &Backend::Auto)
        };
        for ((point, replay), hz) in sweep(1)?.iter().zip(sweep(20)?).zip(grid) {
            assert_eq!(point.output_psd.to_bits(), replay.output_psd.to_bits());
            assert_eq!(point.input_psd.to_bits(), replay.input_psd.to_bits());
            // Compute the parallel shunt and bridge admittances separately.
            let w = std::f64::consts::TAU * hz;
            let shunt = Z::new(1., w);
            let bridge = Z::new(0., w * 1e9);
            let det = shunt + (ONE + shunt) * bridge;
            let output = crate::device::thermal_noise(300.15, 1.)
                * (((shunt + bridge) / det).norm2() + (bridge / det).norm2());
            let input = output / (shunt / det).norm2();
            for (actual, expected) in [(point.output_psd, output), (point.input_psd, input)] {
                assert!(
                    (actual / expected - 1.).abs() < 1e-11,
                    "{hz}: {actual:e} vs {expected:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn noise_tape_parallel_psd_and_ranking() -> Result<()> {
        use crate::native;
        let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
        let lib = native::build_dir().join("noise-tape.osdi");
        native::compile(&fixture, &lib, &["-DVERSION_04"]);
        let mut builder = CircuitBuilder::new();
        unsafe { builder.load_osdi_library(&lib)? };
        let out = builder.node("out");
        builder.named_current("itest", GROUND, out, Source::Dc(0.006), ONE)?;
        builder.resistor(out, GROUND, 1000.);
        builder.capacitor(out, GROUND, 1e-6);
        for _ in 0..2 {
            builder.add_osdi_instance("resistor", &[], &[], &[], &[out, GROUND], 27.)?;
        }
        let circuit = builder.build()?;
        let grid = test_grid().repeat(6); // Cross a native tape batch boundary.
        let sweep = |k, workers| {
            circuit.ranked_noise_sweep(&grid, (out, GROUND), "itest", k, workers, &Backend::Auto)
        };
        let serial = sweep(usize::MAX, 1)?;
        let parallel = sweep(3, 20)?;
        let unranked = |workers| {
            circuit.noise_sweep_with_workers(&grid, (out, GROUND), "itest", workers, &Backend::Auto)
        };
        let totals = unranked(20)?;
        assert!(unranked(1)?
            .into_iter()
            .map(noise_bits)
            .eq(totals.iter().copied().map(noise_bits)));
        assert_eq!(
            (serial.len(), parallel.len(), totals.len()),
            (grid.len(), grid.len(), grid.len())
        );
        for (((&hz, all), top), total) in grid.iter().zip(serial).zip(parallel).zip(totals) {
            assert_eq!(noise_bits(all.point), noise_bits(top.point));
            assert_eq!(noise_bits(all.point), noise_bits(total));
            assert_eq!(total.frequency_hz.to_bits(), hz.to_bits());
            assert_eq!(all.contributors.len(), 11);
            assert_eq!(top.contributors.len(), 3);
            for (a, b) in all.contributors.iter().zip(&top.contributors) {
                assert_eq!((&a.0, a.1.to_bits()), (&b.0, b.1.to_bits()));
            }
            let expected_label = if 1e-15 / hz > 2.5e-18 {
                "igs[1]"
            } else {
                "idid[0]"
            };
            assert_eq!(&*top.contributors[0].0, format!("osdi[0].{expected_label}"));
            assert_eq!(&*top.contributors[1].0, format!("osdi[1].{expected_label}"));
            let input = 2. * (5e-18 + 1e-15 / hz) + 4. * 1.380649e-23 * 300.15 / 1000.;
            let output = input / (0.003_f64.powi(2) + (std::f64::consts::TAU * hz * 1e-6).powi(2));
            for (actual, expected) in [
                (total.input_psd, input),
                (total.output_psd, output),
                (all.contributors.iter().map(|(_, v)| v).sum(), output),
            ] {
                assert!(
                    (actual / expected - 1.).abs() <= 1e-9,
                    "{hz}: {actual:e} vs {expected:e}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn ranking_uses_transferred_power_and_deck_names() -> Result<()> {
        let c = parse_netlist("Vin in 0 1\nRshunt in 0 1\nRpath in out 1k\nCload out 0 1u")?;
        let out = c.node("out").unwrap();
        let ranked = c.ranked_noise_sweep(&[1e3], (out, GROUND), "vin", 2, 1, &Backend::Auto)?;
        let row = &ranked[0];
        assert_eq!(row.contributors[0], ("rpath".into(), row.point.output_psd));
        assert_eq!(row.contributors[1], ("rshunt".into(), 0.));
        Ok(())
    }

    // The test ports each contribute 1 mS. Unilateral buffered RC stages
    // drive an 8 mS feedback transconductor. A load diode changes Ypp,
    // while q(x) = C0 x + beta x^3 changes the individual stage poles.
    fn amplifier(order: usize, nonlinear: bool, gain: f64) -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.resistor(p, GROUND, 1e3);
        b.resistor(n, GROUND, 1e3);
        b.named_voltage("Vprobe", p, n, Source::Dc(0.), Z::new(1., -2.))?;
        let mut prev = n;
        for name in ["x", "y", "z"].into_iter().take(order) {
            let node = b.node(name);
            b.resistor(node, GROUND, 1e3);
            b.vccs(GROUND, node, prev, GROUND, 1e-3);
            if nonlinear {
                b.nonlinear_capacitor(crate::NonlinearCapacitor::new(node, GROUND, 1e-9, 2e-9));
            } else {
                b.capacitor(node, GROUND, 1e-9);
            }
            prev = node;
        }
        b.vccs(p, GROUND, prev, GROUND, gain * 2e-3);
        if nonlinear {
            b.diode(p, GROUND, 5e-6, 0.1);
        }
        b.current(
            GROUND,
            p,
            Source::Pwl(vec![
                (0., 0.),
                (1e-6, 0.),
                (2e-6, 1e-3),
                (350e-6, 1e-3),
                (351e-6, 3.5e-3),
            ]),
        );
        b.build()
    }

    fn startup(c: Circuit) -> Result<crate::Simulator> {
        crate::Simulator::new(
            c,
            crate::Config {
                initial_step: 1e-9,
                max_step: 0.25e-6,
                ..Default::default()
            },
            vec![],
            true,
        )
    }

    fn loop_grid() -> Result<Vec<f64>> {
        AcSweep {
            scale: AcScale::Dec,
            points: 17,
            start: 100.,
            stop: 10e6,
        }
        .frequencies()
    }

    fn check_poles(report: &FrozenStability, order: usize, gain: f64, tau: f64) {
        use std::f64::consts::TAU;
        for (point, &phase) in report.points.iter().zip(&report.phase_deg) {
            let w = TAU * point.frequency_hz * tau;
            let expected = (0..order).fold(Z::new(gain, 0.), |t, _| t / Z::new(1., w));
            let ratio = point.return_ratio / expected;
            assert!(
                (20. * ratio.abs().log10()).abs() < 1e-6,
                "{point:?} vs {expected:?}"
            );
            assert!((phase + order as f64 * w.atan().to_degrees()).abs() < 1e-4);
        }
        let wc = (gain.powf(2. / order as f64) - 1.).sqrt();
        let pm = 180. - order as f64 * wc.atan().to_degrees();
        assert!((report.unity_gain_hz.unwrap() * TAU * tau / wc - 1.).abs() < 1e-8);
        assert!((report.phase_margin_deg.unwrap() - pm).abs() < 1e-4);
        if order == 3 {
            let gm = 20. * (8. / gain).log10();
            assert!((report.gain_margin_db.unwrap() - gm).abs() < 1e-6);
            assert!((report.phase_crossing_hz.unwrap() * TAU * tau - 3_f64.sqrt()).abs() < 1e-8);
        } else {
            assert_eq!(report.gain_margin_db, None);
            assert_eq!(report.phase_crossing_hz, None);
        }
    }

    #[test]
    fn frozen_stb_does_not_deflate_a_rounded_charge_imbalance() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let [a, m, z] = ["a", "m", "z"].map(|name| b.node(name));
        b.capacitor(a, m, 1.);
        b.capacitor(m, z, 1.);
        b.vccs(a, m, a, GROUND, 1.);
        b.vccs(m, GROUND, z, GROUND, -1.);
        b.vccs(z, GROUND, m, GROUND, 1.);
        let circuit = b.build()?;
        // C = [[1,-1,0],[-1,2,-1],[-delta,-1,1]]. The controlled
        // term survives in its own slot even though 1 + delta == 1.
        // det(G + s C) = (1 + s)(1 - delta s²), so +2^24 grows.
        let matrix = FrozenMatrix::at_with(&circuit, 0., &circuit.initial(), |g, c, _| {
            g.replace_row(z.0, vec![(a.0, 0.), (m.0, 1.), (z.0, 0.)]);
            c.add(z.0, a.0, -2_f64.powi(-54));
        })?;
        let sweep = PlannedSweep::new(&matrix, &[1.]);
        let poles = sweep.rhp_poles(&mut sweep.lane(), circuit.fixed_capacitors())?;
        assert_eq!(poles, None);
        Ok(())
    }

    #[test]
    fn frozen_stb_settled_startup_matches_dc_and_analytic_tian() -> Result<()> {
        let grid = loop_grid()?;
        for order in [2, 3] {
            let mut sim = startup(amplifier(order, false, 4.)?)?;
            let p = sim.circuit.node("p").unwrap().0;
            assert_eq!(sim.x[p], 0.);
            sim.advance(300e-6)?;
            assert!((sim.x[p] - 0.1).abs() < 1e-10);
            let report = sim
                .circuit
                .stb_sweep_at_state(&grid, "Vprobe", (sim.time, &sim.x), 4)?;
            let dc = sim.circuit.stb_sweep(&grid, "vprobe", &Backend::Auto)?;
            assert_eq!(report.rhp_poles, Some(0));
            assert_eq!(report.stable, Some(true));
            assert_eq!(report.points.len(), grid.len());
            for (p, reference) in report.points.iter().zip(dc) {
                let ratio = p.return_ratio / reference.return_ratio;
                assert!((20. * ratio.abs().log10()).abs() < 1e-6);
                assert!(ratio.im.atan2(ratio.re).to_degrees().abs() < 1e-4);
            }
            check_poles(&report, order, 4., 1e-6);
        }
        Ok(())
    }

    #[test]
    fn frozen_stb_resolves_both_nonlinear_load_states_bitwise() -> Result<()> {
        let mut sim = startup(amplifier(2, true, 4.)?)?;
        let grid = loop_grid()?;
        let mut results = Vec::new();
        for t in [300e-6, 600e-6] {
            sim.advance(t)?;
            let v = sim.x[sim.circuit.node("p").unwrap().0];
            assert!((v - sim.x[sim.circuit.node("y").unwrap().0]).abs() < 1e-10);
            let sweep = |workers| {
                sim.circuit
                    .stb_sweep_at_state(&grid, "vprobe", (t, &sim.x), workers)
            };
            let one = sweep(1)?;
            let four = sweep(4)?;
            let bits = |s: &FrozenStability| {
                let mut values = Vec::new();
                for (p, phase) in s.points.iter().zip(&s.phase_deg) {
                    values.extend(
                        [p.frequency_hz, p.return_ratio.re, p.return_ratio.im, *phase]
                            .map(f64::to_bits),
                    );
                }
                (
                    values,
                    [
                        s.unity_gain_hz,
                        s.phase_margin_deg,
                        s.phase_crossing_hz,
                        s.gain_margin_db,
                    ]
                    .map(|x| x.map(f64::to_bits)),
                    s.rhp_poles,
                    s.stable,
                )
            };
            assert_eq!(bits(&one), bits(&four));
            let gain = 8e-3 / (2e-3 + 5e-5 * (v / 0.1).exp());
            check_poles(&one, 2, gain, 1e-6 * (1. + 6. * v * v));
            results.push((
                one.points[0].return_ratio.abs(),
                one.phase_margin_deg.unwrap(),
            ));
        }
        assert!(results[0].0 - results[1].0 > 1.);
        assert!(results[1].1 - results[0].1 > 10.);
        Ok(())
    }

    #[test]
    fn frozen_stb_rejects_bad_state_grid_and_probe_injections() -> Result<()> {
        let c = amplifier(2, false, 4.)?;
        let mut x = c.initial();
        let run = |t, x: &[f64], f: &[f64], n| c.stb_sweep_at_state(f, "vprobe", (t, x), n);
        for grid in [
            &[][..],
            &[2., 1.],
            &[1., 1.],
            &[-1.],
            &[f64::NAN],
            &[f64::INFINITY],
        ] {
            assert!(run(0., &x, grid, 1).is_err());
        }
        for workers in [0, 21] {
            assert!(run(0., &x, &[1.], workers).is_err());
        }
        assert!(run(f64::NAN, &x, &[1.], 1).is_err());
        assert!(run(0., &x[1..], &[1.], 1).is_err());
        assert!(c.stb_sweep_at_state(&[1.], "unknown", (0., &x), 1).is_err());
        for v in [f64::NAN, f64::INFINITY] {
            x[0] = v;
            assert!(run(0., &x, &[1.], 1).is_err());
        }
        for deck in [
            "Rp p 0 1k\nVprobe p 0 0",
            "Rp p 0 1k\nVprobe p dangling 0",
            "Rp p 0 1k\nRn n 0 1k\nG1 p 0 n 0 1\nVprobe p n 1",
            "Rp p 0 1k\nRn n 0 1k\nG1 p 0 n 0 1\nVprobe p n PWL(0 0 1u 1)",
            "Rp p 0 1k\nRn n 0 1k\nG1 p 0 n 0 1\nIprobe p n 0",
            "Rp p 0 1k\nRn n 0 1k\nG1 p 0 n 0 1\nVprobe p n 0\nVshort p n 0",
            // Regular closed system but zero Y11 + Y22.
            "Rp p 0 1\nGn n 0 n 0 -1\nGcross p 0 n 0 1\nVprobe p n 0",
        ] {
            let c = parse_netlist(deck)?;
            let probe = if deck.contains("Iprobe") {
                "Iprobe"
            } else {
                "Vprobe"
            };
            assert!(
                c.stb_sweep_at_state(&[1.], probe, (1e-5, &c.initial()), 1)
                    .is_err(),
                "{deck}"
            );
        }
        // Finite voltage, overflowing nonlinear charge derivative.
        let c = amplifier(2, true, 4.)?;
        let mut x = c.initial();
        x[c.node("x").unwrap().0] = 1e200;
        assert!(c.stb_sweep_at_state(&[1.], "vprobe", (0., &x), 1).is_err());
        Ok(())
    }

    #[test]
    fn frozen_stb_crossing_accepts_roundoff_but_rejects_a_jump() -> Result<()> {
        // Model a solve whose last digits round to either side of unity.
        // The bracket converges to 1.125 Hz but no sample hits 1e-12.
        let sweep = |gap: f64| {
            let point = |frequency_hz: f64| {
                let offset = frequency_hz - 1.125;
                StabilityPoint {
                    frequency_hz,
                    return_ratio: Z::new(1. - offset - gap.copysign(offset), 0.),
                }
            };
            FrozenStability::measure(vec![point(1.), point(1.25)], Some(0), |hz| Ok(point(hz)))
        };
        let report = sweep(1e-10)?;
        assert!((report.unity_gain_hz.unwrap() - 1.125).abs() <= f64::EPSILON);
        assert_eq!(report.stable, Some(true));
        assert!(sweep(0.1).is_err());
        Ok(())
    }

    #[test]
    fn frozen_stb_distinguishes_a_zero_from_a_small_negative_real_crossing() -> Result<()> {
        let sweep = |law: fn(f64) -> Z| {
            let point = |frequency_hz| StabilityPoint {
                frequency_hz,
                return_ratio: law(frequency_hz),
            };
            FrozenStability::measure(vec![point(1.), point(1.125)], Some(0), |hz| Ok(point(hz)))
        };
        // The zero is between adjacent floats. The phase jumps, but no
        // negative real gain exists at the sign change.
        let zero = sweep(|hz| Z::new(1., -1.) * (15. * (hz - 1.) - 1.))?;
        assert!(zero.gain_margin_db.is_none());
        for small in [
            sweep(|hz| Z::new(-1e-12, 1e-12 * (hz - 1.0625)))?,
            sweep(|hz| Z::new(-1e-12, hz - 1.0625))?,
        ] {
            assert_eq!(small.phase_crossing_hz, Some(1.0625));
            assert_eq!(small.gain_margin_db, Some(240.));
        }
        assert!(sweep(|hz| Z::new(-1e-12, 1e-12_f64.copysign(hz - 1.0625))).is_err());
        Ok(())
    }

    #[test]
    fn balanced_twin_t_notch_has_no_negative_real_crossing() -> Result<()> {
        // The two T sections cancel at 1/(2 pi RC), about 159.155 kHz.
        // The load changes the denominator but leaves that zero in place.
        for (gain, load) in [(0.3, 2000), (0.3, 4500), (2., 10000)] {
            let c = parse_netlist(&format!(
                "E1 src 0 fb 0 {gain}\nR1 src r 1k\nR2 r out 1k\nC3 r 0 2n\n\
                 C1 src c 1n\nC2 c out 1n\nR3 c 0 500\nRL out 0 {load}\nVpr out fb 0"
            ))?;
            let grid = [150e3, 165e3];
            let frozen = c.stb_sweep_at_state(&grid, "vpr", (0., &c.initial()), 1)?;
            assert!(frozen.points[0].return_ratio.im > 0.);
            assert!(frozen.points[1].return_ratio.im < 0.);
            assert!(frozen.gain_margin_db.is_none(), "{gain} {load}: {frozen:?}");
            let nominal = c.stb_values(&grid, "vpr", &Backend::Auto)?;
            assert!(
                nominal.gain_margin_db.is_none(),
                "{gain} {load}: {nominal:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn frozen_stb_pairs_lowest_gain_margin_with_its_phase_crossing() -> Result<()> {
        let grid = AcSweep {
            scale: AcScale::Dec,
            points: 400,
            start: 100e3,
            stop: 100e6,
        }
        .frequencies()?;
        // A 10 MHz parasitic resonance adds two crossings after the main
        // roll-off. The last has the least margin, even when it goes negative.
        for (gain, resonance, mhz, db, poles) in [
            (1000, 27, 10.014, 2.53, 0),
            (1360, 27, 10.014, -0.14, 2),
            (1000, 0, 3.001, 15.57, 0),
        ] {
            let c = parse_netlist(&format!(
                "E1 a 0 0 fb {gain}
R1 a b 1k
C1 b 0 159.155n
E2 c 0 b 0 1
R2 c d 1k
C2 d 0 53.0516p
E3 e 0 d 0 1
R3 e f 1k
C3 f 0 53.0516p
G5 0 h1 d 0 {gm}
R5 h1 0 5k
L5 h1 0 795.775n
C5 h1 0 318.31p
E6 out x f 0 1
E7 x 0 h1 0 1
Vp out fb 0
Rl fb 0 1k",
                gm = resonance as f64 / 5000.
            ))?;
            let mut sim = startup(c)?;
            sim.advance(90e-6)?;
            let sweep = |workers| {
                sim.circuit
                    .stb_sweep_at_state(&grid, "vp", (sim.time, &sim.x), workers)
            };
            let one = sweep(1)?;
            let four = sweep(4)?;
            let metrics = |s: &FrozenStability| {
                [s.phase_crossing_hz.unwrap(), s.gain_margin_db.unwrap()].map(f64::to_bits)
            };
            assert_eq!(metrics(&one), metrics(&four));
            assert_eq!(one.rhp_poles, Some(poles));
            assert_eq!(one.stable, Some(poles == 0));
            let hz = one.phase_crossing_hz.unwrap();
            let margin = one.gain_margin_db.unwrap();
            assert!((hz - mhz * 1e6).abs() < 1e3, "{gain} {resonance}: {hz}");
            assert!((margin - db).abs() < 0.01, "{gain} {resonance}: {margin}");
        }
        Ok(())
    }

    #[test]
    fn frozen_stb_resonant_loop_has_two_positive_phase_margins() -> Result<()> {
        // T = 0.5 / (1 + s/(4 w0) + (s/w0)^2). The closed-loop
        // quadratic has real part -w0/8 at both poles.
        let c = parse_netlist(
            "Vprobe p n 0\nRp p 0 1k\nRn n 0 1k\nE1 a 0 n 0 1\n\
             R1 a b 250\nL1 b x 1m\nC1 x 0 1n\nGreturn p 0 x 0 1m",
        )?;
        let f0 = 1e6 / std::f64::consts::TAU;
        let grid = [0.5 * f0, f0, 2. * f0];
        // Unity requires 16 x^4 - 31 x^2 + 12 = 0. Check each crossing
        // in isolation, then the smaller margin across the full band.
        for (band, sign) in [(&grid[..2], -1.), (&grid[1..], 1.), (&grid[..], 1.)] {
            let report = c.stb_sweep_at_state(band, "vprobe", (0., &c.initial()), 1)?;
            let x = ((31. + sign * 193_f64.sqrt()) / 32.).sqrt();
            let pm = 180. - (x / 4.).atan2(1. - x * x).to_degrees();
            assert_eq!(report.rhp_poles, Some(0));
            assert!((report.unity_gain_hz.unwrap() / f0 - x).abs() < 1e-8);
            assert!(
                (report.phase_margin_deg.unwrap() - pm).abs() < 1e-4,
                "{report:?}"
            );
            assert_eq!(report.stable, (sign > 0.).then_some(true));
        }
        Ok(())
    }

    const HIGH_PASS: &str = "Vprobe p n 0
Rp p 0 1k
Rn n 0 1k
E1 a 0 n 0 1
C1 a x 10u
R1 x 0 1k
E2 b 0 x 0 1
C2 b y 10u
R2 y 0 1k
E3 c 0 y 0 1
C3 c z 10u
R3 z 0 1k";

    #[test]
    fn frozen_stb_rising_unity_detects_unstable_phase_lead() -> Result<()> {
        // T = 10 (s/(s + 100))^3. At unity the lead exceeds 180 degrees
        // and (1 + u)^3 + 10 u^3 has two RHP roots for u = s/100.
        let c = parse_netlist(&format!("{HIGH_PASS}\nGreturn p 0 z 0 20m"))?;
        let report = c.stb_sweep_at_state(&[1., 100.], "vprobe", (0., &c.initial()), 1)?;
        let pm = 180. - 3. * (10_f64.powf(2. / 3.) - 1.).sqrt().atan().to_degrees();
        assert_eq!(report.rhp_poles, Some(2));
        assert!(
            (report.phase_margin_deg.unwrap() - pm).abs() < 1e-4,
            "{report:?}"
        );
        assert_eq!(report.stable, Some(false));
        Ok(())
    }

    #[test]
    fn frozen_stb_ac_coupled_margin_uses_the_passband_phase_origin() -> Result<()> {
        // Three AC couplings followed by two buffered 1 us poles. The
        // rising crossing is below the sweep, on the previous phase turn.
        let c = parse_netlist(&format!(
            "{HIGH_PASS}\nG4 0 u z 0 1m\nR4 u 0 1k\nC4 u 0 1n\n\
             G5 0 v u 0 1m\nR5 v 0 1k\nC5 v 0 1n\nGreturn p 0 v 0 6m"
        ))?;
        for start in [100., 1e4] {
            let report = c.stb_sweep_at_state(&[start, 1e6], "vprobe", (0., &c.initial()), 1)?;
            let w = std::f64::consts::TAU * report.unity_gain_hz.unwrap();
            let pm =
                180. + 3. * (100. / w).atan().to_degrees() - 2. * (w * 1e-6).atan().to_degrees();
            assert_eq!(report.rhp_poles, Some(0));
            assert!((pm - 70.5).abs() < 0.05);
            assert!(
                (report.phase_margin_deg.unwrap() - pm).abs() < 1e-4,
                "{report:?}"
            );
            assert_eq!(report.stable, Some(true));
        }
        Ok(())
    }

    #[test]
    fn frozen_stb_detects_growing_pair_and_missing_crossings() -> Result<()> {
        let c = amplifier(3, false, 10.)?;
        let run = |grid: &[f64]| c.stb_sweep_at_state(grid, "vprobe", (0., &c.initial()), 1);
        let unstable = run(&loop_grid()?)?;
        check_poles(&unstable, 3, 10., 1e-6);
        assert_eq!(unstable.rhp_poles, Some(2));
        assert_eq!(unstable.stable, Some(false));
        // Even a sweep missing both crossings must see the RHP modes.
        assert_eq!(run(&[1.])?.stable, Some(false));
        let c = amplifier(3, false, 4.)?;
        let narrow = c.stb_sweep_at_state(&[1., 10.], "vprobe", (0., &c.initial()), 1)?;
        assert_eq!(narrow.unity_gain_hz, None);
        assert_eq!(narrow.stable, None);
        Ok(())
    }

    #[test]
    fn stability_sweeps_are_bit_exact_across_workers() -> Result<()> {
        let c = parse_netlist("Rp p 0 1k\nRn n 0 2k\nCp p 0 10n\nCcross p n 2n\nG1 p 0 n 0 5m\nG2 n 0 p 0 0.8m\nVprobe p n 0")?;
        let grid = test_grid();
        for sweep in [
            Circuit::stb_sweep_with_workers,
            Circuit::directed_stb_sweep_with_workers,
        ] {
            let sample = |workers| sweep(&c, &grid, "vprobe", workers, &Backend::Auto);
            let bits = |p: StabilityPoint| {
                [p.frequency_hz, p.return_ratio.re, p.return_ratio.im].map(f64::to_bits)
            };
            assert_eq!(
                sample(1)?.into_iter().map(bits).collect::<Vec<_>>(),
                sample(20)?.into_iter().map(bits).collect::<Vec<_>>()
            );
        }
        Ok(())
    }

    #[test]
    fn phase_noise_rejects_diode_flicker_when_current_power_underflows() -> Result<()> {
        let circuit = parse_netlist("D1 p 0 dmod\n.model dmod D(IS=1e-14 KF=1e-10 AF=100)")?;
        let bias = [-1.];
        let sources = circuit.noise_at_bias(&bias, None)?;
        assert!(sources[0].white > 0.);
        assert_eq!(sources[0].flicker.pwr, 0.);
        let err = circuit.phase_noise_power(0., &bias, &[1.]).unwrap_err();
        assert!(err.to_string().contains("1/f"), "{err}");
        Ok(())
    }

    #[test]
    fn bjt_prime_nodes_receive_independent_johnson_noise() -> Result<()> {
        use crate::{Bjt, BjtModel, BjtType, DeviceEval};
        let mut builder = CircuitBuilder::new();
        let mut model = BjtModel::default();
        let resistances = [12., 350., 5.];
        for (key, r) in ["rc", "rb", "re"].into_iter().zip(resistances) {
            model.set(key, r)?;
        }
        let device = Bjt::with_prime_nodes(BjtType::Pnp, [GROUND; 4], model, 300.15, 1., || {
            builder.private_node()
        })?;
        let primes = [device.nodes()[0], device.nodes()[1], device.nodes()[2]];
        builder.bjt(device);
        // With all terminals grounded and no bias, each prime sees its own R
        // to ground. The junction shot sources have zero density.
        for (name, prime) in ["ic", "ib", "ie"].into_iter().zip(primes) {
            builder.named_current(name, prime, GROUND, Source::Dc(0.), ONE)?;
        }
        let circuit = builder.build()?;
        for ((name, prime), r) in ["ic", "ib", "ie"].into_iter().zip(primes).zip(resistances) {
            let points = circuit.noise_sweep(&[1., 1e6], (prime, GROUND), name, &Backend::Auto)?;
            for point in points {
                let expected = 4. * 1.380649e-23 * 300.15 * r;
                assert!((point.output_psd / expected - 1.).abs() < 1e-9);
            }
        }
        Ok(())
    }

    #[test]
    fn pnpmpa_phase_diffusion_projection_matches_device_attribution() -> Result<()> {
        let model = include_str!("../tests/support/pnpmpa.lib");
        let deck =
            format!("* phase noise\n{model}\nXq c b 0 pnpMPA\nVc c 0 -1.5\nVb b 0 -.86\n.end");
        // This fixture contains only the built-in SGP model and ideal sources.
        let circuit = unsafe { crate::parse_spice_str(&deck, None)?.build_circuit()? };
        let bias = circuit.dc(0., &Backend::Auto)?;
        let adjoint: Vec<_> = (1..=bias.len()).map(|i| i as f64).collect();
        let attributed: f64 = circuit
            .bjt_white_noise(0, &bias)
            .map(|(p, n, density)| {
                let gain = crate::voltage(&adjoint, p) - crate::voltage(&adjoint, n);
                density * gain * gain
            })
            .sum();
        assert!(attributed > 0.);
        assert_eq!(circuit.phase_noise_power(0., &bias, &adjoint)?, attributed);
        Ok(())
    }

    #[test]
    fn unsupported_device_noise_is_reported() -> Result<()> {
        let mut builder = CircuitBuilder::new();
        let node = builder.node("out");
        builder.named_voltage("vin", node, GROUND, Source::Dc(1.), ONE)?;
        // An opaque device with no noise declaration must still be rejected.
        struct Opaque([Node; 1]);
        impl crate::DeviceEval for Opaque {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                false
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(
                &self,
                _: &crate::EvalPoint<'_>,
                out: &mut crate::LocalStamp,
            ) -> crate::EvalFlags {
                out.clear(1);
                crate::EvalFlags::default()
            }
        }
        builder.device(Box::new(Opaque([node])));
        let error = builder
            .build()?
            .noise_sweep(&[1e3], (node, GROUND), "vin", &Backend::Auto)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("unsupported noise model") && error.contains("Opaque"),
            "{error}"
        );
        Ok(())
    }

    #[test]
    fn directed_tails_exclude_only_shared_device_slots() -> Result<()> {
        // Even a zero tangent owns (p,p). The other three Cpn slots,
        // including both coordinates sharing a pin with it, stay linear.
        for diode in [true, false] {
            let mut builder = CircuitBuilder::new();
            let p = builder.node("p");
            let n = builder.node("n");
            builder.resistor(p, GROUND, 1e3);
            builder.resistor(n, GROUND, 1e3);
            builder.capacitor(p, n, 1e-6);
            builder.vccs(p, GROUND, n, GROUND, 1.);
            if diode {
                builder.diode(p, GROUND, 1e-14, 0.026);
            } else {
                builder.nonlinear_capacitor(crate::NonlinearCapacitor::new(p, GROUND, 0., 1e-9));
            }
            builder.build()?.with_lti(&Backend::Auto, |c, _, matrix| {
                let (p, n) = (p.0, n.0);
                let tails = c.directed_tails(&matrix);
                let present = |row, col| {
                    tails
                        .iter()
                        .any(|t| t.col == col && matrix.pattern.row_idx[t.k] == row)
                };
                assert!(!present(p, p), "diode={diode}");
                assert!(
                    present(n, n) && present(p, n) && present(n, p),
                    "diode={diode}"
                );
                Ok(())
            })?;
        }
        Ok(())
    }

    #[test]
    fn high_gain_refinement_resolves_directed_and_tian_denominators() -> Result<()> {
        // Y12 = 1, Y21 = 1e-13 and Y11 + Y22 = 2e-12. The reverse
        // transadmittance enters the directed denominator twice.
        let circuit = parse_netlist(
            "Gforward p 0 n 0 1
             Greverse n 0 p 0 1e-13
             Rp p 0 1t
             Rn n 0 1t
             Vprobe p n 0",
        )?;
        let directed = circuit.directed_stb_sweep(&[1.], "Vprobe", &Backend::Auto)?;
        let tian = circuit.stb_sweep(&[1.], "Vprobe", &Backend::Auto)?;
        for (points, expected) in [
            (directed, (1. - 1e-13) / 2.2e-12),
            (tian, (1. + 1e-13) / 2e-12),
        ] {
            let ratio = points[0].return_ratio;
            assert!((ratio.re / expected - 1.).abs() < 1e-10, "{ratio:?}");
            assert_eq!(ratio.im, 0.);
        }
        Ok(())
    }

    #[test]
    fn bilateral_ratio_retains_both_transadmittances() -> Result<()> {
        for probe in ["p n", "n p"] {
            let circuit = parse_netlist(&format!(
                "Rp p 0 1t\nRn n 0 1t\nG1 p 0 n 0 1\nG2 n 0 p 0 1e-14\nVprobe {probe} 0"
            ))?;
            let t = circuit.stb_sweep(&[1.], "Vprobe", &Backend::Auto)?[0].return_ratio;
            assert!((t.re / ((1. + 1e-14) / 2e-12) - 1.).abs() < 1e-6, "{t:?}");
        }
        Ok(())
    }
}
