//! Fixed-grid DC and implicit transients for corners of one MNA topology.
//!
//! One HELIX factor eliminates the rows common to all Newton matrices. Only
//! the KCL rows touched by varying resistors, storage or nonlinear devices
//! need fresh pivots. Their exact Schur complement uses dense scratch per
//! worker, quadratic in the number of such rows. This suits small nonlinear
//! cores with a shared, potentially much larger, linear network.
//!
//! State, charge, current and CSC slots are tiled by corner. A tile advances
//! one sample at a time, compacting just its list of active lane indices.
//! No trial value from a failed lane is published or used as history.

use crate::{
    device::{diode_tangent, junction_critical, BOLTZMANN},
    error,
    linear::all_finite,
    pnjlim,
    sparse_lu::{CscPattern, HelixLu, PackedPlan},
    BranchPool, DeviceEval, LocalStamp, Method, Mos1, MosType, Node, Result, Source, GROUND,
};
use std::{array::from_fn, sync::Arc};

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

pub const W: usize = 8;
pub const MAX_CORNERS: usize = 256;
type Row = [f64; W];

// A full tile is always in natural order. Expose consecutive elements to
// the vectorizer, switching to indexed loads only after a lane retires.
#[inline]
fn for_active(active: &[usize], mut apply: impl FnMut(usize)) {
    if active.len() == W {
        for l in 0..W {
            apply(l);
        }
    } else {
        for &l in active {
            apply(l);
        }
    }
}

/// Node indices are zero-based, with [GROUND] outside the unknowns. Pairs
/// are positive/negative, including positive-to-negative current sources.
/// MOS terminals are in drain, gate, source, bulk order.
#[derive(Clone, Debug, Default)]
pub struct Topology {
    pub nodes: usize,
    pub resistors: Vec<[Node; 2]>,
    pub capacitors: Vec<[Node; 2]>,
    pub voltages: Vec<[Node; 2]>,
    pub currents: Vec<[Node; 2]>,
    pub diodes: Vec<[Node; 2]>,
    pub mos: Vec<([Node; 4], MosType)>,
}

/// Shockley saturation current at the corner temperature and ideality factor.
/// Zero saturation current opens this branch without changing the pattern.
#[derive(Clone, Copy, Debug)]
pub struct DiodeParams {
    pub is: f64,
    pub n: f64,
}

impl DiodeParams {
    fn vt(self, temp_c: f64) -> f64 {
        self.n * (BOLTZMANN / 1.602_176_634e-19) * (temp_c + 273.15)
    }
}

/// SI parameters at 27 °C. Both polarities use positive enhancement VTO.
/// Other parameters, including intrinsic and junction charge, follow [Mos1::new].
#[derive(Clone, Copy, Debug)]
pub struct MosParams {
    pub w: f64,
    pub l: f64,
    pub vto: f64,
    pub kp: f64,
    pub lambda: f64,
}

/// One value per device in topology order. Sources are sampled at the grid
/// points, including t = 0 for DC. Include waveform breakpoints in the grid.
#[derive(Clone, Debug)]
pub struct Corner {
    pub temp_c: f64,
    pub resistances: Vec<f64>,
    pub capacitances: Vec<f64>,
    pub voltages: Vec<Source>,
    pub currents: Vec<Source>,
    pub diodes: Vec<DiodeParams>,
    pub mos: Vec<MosParams>,
}

impl Default for Corner {
    fn default() -> Self {
        Self {
            temp_c: 27.,
            resistances: Vec::new(),
            capacitances: Vec::new(),
            voltages: Vec::new(),
            currents: Vec::new(),
            diodes: Vec::new(),
            mos: Vec::new(),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub method: Method,
    pub workers: usize,
    /// Per operating point or time step, including the final residual check.
    pub max_iters: usize,
    /// Absolute bounds on the full MNA residual and undamped correction.
    pub residual_tol: f64,
    pub correction_tol: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            method: Method::BackwardEuler,
            workers: 1,
            max_iters: 100,
            residual_tol: 1e-12,
            correction_tol: 1e-14,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaneStatus {
    Converged,
    NonConverged,
}

#[derive(Debug, PartialEq)]
pub struct LaneResult {
    pub status: LaneStatus,
    /// Accepted samples only, time-major. Each row contains node voltages
    /// followed by voltage-source branch currents in declaration order.
    pub waveform: Vec<f64>,
    /// One count per attempted sample, including a failed last attempt.
    pub newton_iters: Vec<usize>,
    /// Infinity norm at the last evaluated state, infinite on arithmetic failure.
    pub residual_inf: f64,
}

impl LaneResult {
    fn new(n: usize, samples: usize) -> Self {
        Self {
            status: LaneStatus::Converged,
            waveform: Vec::with_capacity(n * samples),
            newton_iters: Vec::with_capacity(samples),
            residual_inf: 0.,
        }
    }
}

#[derive(Debug, PartialEq)]
pub struct BatchResult {
    pub lanes: Vec<LaneResult>,
    pub symbolic_analyses: usize,
    pub total_newton_iters: usize,
    /// Rounds skipped after convergence within the same tile and sample.
    /// Neither padding nor failed lanes earn credit.
    pub saved_lane_iters: usize,
    /// Lowercase hex over the grid, results and work counts in corner order.
    pub sha256: String,
}

fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.
}

fn valid_source(source: &Source) -> bool {
    match source {
        Source::Dc(v) => v.is_finite(),
        Source::Pulse(p) => p.valid(),
        Source::Pwl(p) => {
            !p.is_empty()
                && p.iter()
                    .all(|&(t, v)| t.is_finite() && t >= 0. && v.is_finite())
                && p.windows(2).all(|a| a[0].0 <= a[1].0)
        }
        // Both types have checked constructors and private fields.
        Source::Analytic(_) | Source::RepeatingPwl(_) => true,
    }
}

impl Corner {
    fn validate(&self, t: &Topology, index: usize) -> Result<()> {
        if self.resistances.len() != t.resistors.len()
            || self.capacitances.len() != t.capacitors.len()
            || self.voltages.len() != t.voltages.len()
            || self.currents.len() != t.currents.len()
            || self.diodes.len() != t.diodes.len()
            || self.mos.len() != t.mos.len()
        {
            return Err(error(format!(
                "corner {index} parameter counts differ from topology"
            )));
        }
        if !positive(self.temp_c + 273.15)
            || !self
                .resistances
                .iter()
                .all(|&r| positive(r) && positive(r.recip()))
            || !self.capacitances.iter().all(|&c| c.is_finite() && c >= 0.)
            || !self.voltages.iter().chain(&self.currents).all(valid_source)
            || !self.diodes.iter().all(|d| {
                d.is.is_finite() && d.is >= 0. && positive(d.n) && positive(d.vt(self.temp_c))
            })
            || !self.mos.iter().all(|m| {
                positive(m.w)
                    && positive(m.l)
                    && positive(m.kp)
                    && m.vto.is_finite()
                    && m.lambda.is_finite()
                    && m.lambda >= 0.
            })
        {
            return Err(error(format!(
                "invalid device or source parameter in corner {index}"
            )));
        }
        Ok(())
    }
}

impl Topology {
    fn dimension(&self) -> Result<usize> {
        let pairs = self
            .resistors
            .iter()
            .chain(&self.capacitors)
            .chain(&self.voltages)
            .chain(&self.currents)
            .chain(&self.diodes);
        let pins = pairs
            .flatten()
            .chain(self.mos.iter().flat_map(|(pins, _)| pins));
        let n = self
            .nodes
            .checked_add(self.voltages.len())
            .ok_or_else(|| error("batch dimension overflow"))?;
        if self.nodes == 0
            || pins.clone().any(|&p| p != GROUND && p.0 >= self.nodes)
            || self.nodes > pins.filter(|&&p| p != GROUND).count()
        {
            return Err(error("invalid or unconnected batch node"));
        }
        Ok(n)
    }
}

// Reserve a ground row and a discarded CSC slot so tied and grounded
// terminals can use the same scatter as ordinary pins.
struct Stamp<const D: usize> {
    pins: [usize; D],
    slots: [[usize; D]; D],
}

impl<const D: usize> Stamp<D> {
    fn bind(a: &CscPattern, pins: [Node; D]) -> Self {
        let pins = pins.map(|p| if p == GROUND { a.n } else { p.0 });
        Self {
            pins,
            slots: pins.map(|i| {
                pins.map(|j| {
                    if i == a.n || j == a.n {
                        a.row_idx.len()
                    } else {
                        let start = a.col_ptr[j];
                        start
                            + a.row_idx[start..a.col_ptr[j + 1]]
                                .binary_search(&i)
                                .unwrap()
                    }
                })
            }),
        }
    }
}

impl Stamp<2> {
    fn add(&self, values: &mut [Row], lane: usize, g: f64) {
        let [[pp, pn], [np, nn]] = self.slots;
        values[pp][lane] += g;
        values[pn][lane] -= g;
        values[np][lane] -= g;
        values[nn][lane] += g;
    }
}

struct Plan {
    pattern: CscPattern,
    fixed: Vec<f64>,
    varying_r: Vec<(usize, Stamp<2>)>,
    capacitors: Vec<Stamp<2>>,
    diodes: Vec<Stamp<2>>,
    mos: Vec<Stamp<4>>,
    lu: Arc<PackedPlan>,
    factors: Vec<f64>,
    ports: Vec<usize>,
    // Row-wise nonzeros of Z = H^-1 E, where E selects the changing rows.
    response: Vec<Vec<(usize, f64)>>,
    // Original CSC slot, reduced row, original column.
    projected: Vec<(usize, usize, usize)>,
}

impl Plan {
    fn compile(t: &Topology, n: usize, corners: &[Corner], analyses: &mut usize) -> Result<Self> {
        let mut entries = Vec::new();
        let mut changing = vec![false; n];
        let mut varying_r = Vec::new();
        let mut block = |pins: &[Node], fixed_g: Option<f64>| {
            for (i, &p) in pins.iter().enumerate().filter(|(_, p)| **p != GROUND) {
                changing[p.0] |= fixed_g.is_none();
                for (j, &q) in pins.iter().enumerate().filter(|(_, q)| **q != GROUND) {
                    let g = fixed_g.unwrap_or(0.);
                    entries.push((p.0, q.0, if i == j { g } else { -g }));
                }
            }
        };
        for (i, pins) in t.resistors.iter().enumerate() {
            let r = corners[0].resistances[i];
            let common = corners.iter().all(|c| c.resistances[i] == r);
            if !common {
                varying_r.push(i);
            }
            block(pins, common.then(|| r.recip()));
        }
        for pins in t.capacitors.iter().chain(&t.diodes) {
            block(pins, None);
        }
        for (pins, _) in &t.mos {
            block(pins, None);
        }
        for (i, &[p, q]) in t.voltages.iter().enumerate() {
            let b = t.nodes + i;
            for (pin, sign) in [(p, 1.), (q, -1.)] {
                if pin != GROUND {
                    entries.extend([(pin.0, b, sign), (b, pin.0, sign)]);
                }
            }
        }
        let (pattern, fixed) = CscPattern::try_from_triplets::<false>(n, &entries)?;
        let ports: Vec<_> = (0..n).filter(|&i| changing[i]).collect();
        let mut index = vec![None; n];
        for (i, &row) in ports.iter().enumerate() {
            index[row] = Some(i);
        }
        // Anchor only rows that will be replaced in full. The unit shunts
        // are absent from both the physical residual and its Jacobian.
        let mut h = fixed.clone();
        let mut projected = Vec::new();
        for j in 0..n {
            for s in pattern.col_ptr[j]..pattern.col_ptr[j + 1] {
                let row = pattern.row_idx[s];
                if let Some(i) = index[row] {
                    projected.push((s, i, j));
                    if row == j {
                        h[s] += 1.;
                    }
                }
            }
        }

        *analyses += 1;
        let mut factor = HelixLu::analyze(&pattern, &h, 1)?;
        factor.factor(&h)?;
        if factor.rank_warning(n) {
            return Err(error("singular shared linear network"));
        }
        // Packing freezes all solve metadata (including segmented BTF rows)
        // here. All workers borrow the very same immutable numeric factor.
        let mut factors = Vec::new();
        let lu = factor.pack(&mut factors);
        let mut response = vec![Vec::new(); n];
        let (mut b, mut x, mut work) = (vec![0.; n], vec![0.; n], vec![0.; n]);
        for (j, &row) in ports.iter().enumerate() {
            b[row] = 1.;
            lu.solve(&factors, &b, &mut x, &mut work);
            b[row] = 0.;
            if !all_finite(&x) {
                return Err(error("non-finite shared port response"));
            }
            for (r, &v) in response.iter_mut().zip(&x) {
                if v != 0. {
                    r.push((j, v));
                }
            }
        }
        let pair = |&pins: &[Node; 2]| Stamp::bind(&pattern, pins);
        Ok(Self {
            varying_r: varying_r
                .into_iter()
                .map(|i| (i, pair(&t.resistors[i])))
                .collect(),
            capacitors: t.capacitors.iter().map(pair).collect(),
            diodes: t.diodes.iter().map(pair).collect(),
            mos: t
                .mos
                .iter()
                .map(|&(pins, _)| Stamp::bind(&pattern, pins))
                .collect(),
            fixed,
            pattern,
            ports,
            projected,
            response,
            lu,
            factors,
        })
    }
}

// A worker reuses one augmented matrix for every active lane. Partial
// pivoting here never changes the shared sparse ordering.
struct Correction {
    rhs: Vec<f64>,
    dx: Vec<f64>,
    work: Vec<f64>,
    reduced: Vec<f64>,
}

impl Correction {
    fn new(plan: &Plan) -> Result<Self> {
        let n = plan.pattern.n;
        let r = plan.ports.len();
        let size = r
            .checked_mul(r + 1)
            .ok_or_else(|| error("batch port dimension overflow"))?;
        let mut reduced = Vec::new();
        reduced
            .try_reserve_exact(size)
            .map_err(|_| error("batch port workspace too large"))?;
        reduced.resize(size, 0.);
        Ok(Self {
            rhs: vec![0.; n],
            dx: vec![0.; n + 1],
            work: vec![0.; n],
            reduced,
        })
    }

    // Let b = -F. First solve the unchanged rows with zero RHS at
    // the ports, giving y. Every solution of those rows is y + Z u.
    // Impose the *actual* port equations J_p Z u = b_p - J_p y.
    // This is a full Newton step even when all device tangents change.
    fn solve(&mut self, plan: &Plan, jac: &[Row], lane: usize) -> bool {
        let n = plan.pattern.n;
        let r = plan.ports.len();
        let stride = r + 1;
        self.reduced.fill(0.);
        for (i, &row) in plan.ports.iter().enumerate() {
            self.reduced[i * stride + r] = self.rhs[row];
            self.rhs[row] = 0.;
        }
        let dx = &mut self.dx[..n];
        plan.lu.solve(&plan.factors, &self.rhs, dx, &mut self.work);
        self.work[..r].fill(0.);
        for &(s, i, j) in &plan.projected {
            let g = jac[s][lane];
            let row = &mut self.reduced[i * stride..][..stride];
            row[r] -= g * dx[j];
            for &(k, z) in &plan.response[j] {
                let term = g * z;
                self.work[i] = self.work[i].max(term.abs());
                row[k] += term;
            }
        }
        if !eliminate(&mut self.reduced, &mut self.work[..r]) {
            return false;
        }
        for (v, row) in dx.iter_mut().zip(&plan.response) {
            for &(k, z) in row {
                *v += z * self.work[k];
            }
        }
        all_finite(dx)
    }
}

fn eliminate(a: &mut [f64], x: &mut [f64]) -> bool {
    let n = x.len();
    let stride = n + 1;
    // Don't magnify roundoff left after an entire floating row cancels
    // in the projection. x initially holds the largest term in each row.
    for (row, &peak) in a.chunks_exact_mut(stride).zip(x.iter()) {
        let scale = norm(&row[..n]);
        if !scale.is_finite() || scale <= n as f64 * f64::EPSILON * peak {
            return false;
        }
        for v in row {
            *v /= scale;
        }
    }
    // Test pivots against the equilibrated column scales even for zero RHS.
    x.fill(0.);
    for row in a.chunks_exact(stride) {
        for (m, v) in x.iter_mut().zip(row) {
            *m = m.max(v.abs());
        }
    }
    for k in 0..n {
        let p = (k..n)
            .max_by_key(|i| a[i * stride + k].abs().to_bits())
            .unwrap();
        let pivot = a[p * stride + k];
        if !pivot.is_finite() || pivot.abs() <= n as f64 * f64::EPSILON * x[k] {
            return false;
        }
        if p != k {
            let (top, bottom) = a.split_at_mut(p * stride);
            top[k * stride..][..stride].swap_with_slice(&mut bottom[..stride]);
        }
        let (top, bottom) = a.split_at_mut((k + 1) * stride);
        let upper = &top[k * stride + k + 1..];
        for row in bottom.chunks_exact_mut(stride) {
            let m = row[k] / pivot;
            for (v, u) in row[k + 1..].iter_mut().zip(upper) {
                *v -= m * u;
            }
        }
    }
    for k in (0..n).rev() {
        let row = &a[k * stride..][..stride];
        let mut v = row[n];
        for j in k + 1..n {
            v -= row[j] * x[j];
        }
        x[k] = v / row[k];
    }
    all_finite(x)
}

fn norm(values: &[f64]) -> f64 {
    crate::sparse_lu::max_abs(0., values.iter().copied())
}

struct DiodeColumns {
    is: Row,
    vt: Row,
}

// Store the temperature-adjusted columns once. Materialize only the active
// cards in the stack-sized input pack expected by Mos1::evaluate_batch.
struct MosColumns {
    w: Row,
    l: Row,
    kp: Row,
    vth: Row,
    lambda: Row,
    phi: Row,
    isat: Row,
    cj: Row,
    pb: Row,
    temp_c: Row,
}

impl MosColumns {
    fn new(pins: [Node; 4], kind: MosType, i: usize, corners: &[Corner]) -> Result<Self> {
        let mut cards = from_fn::<_, W, _>(|_| Mos1::new(kind, pins[0], pins[1], pins[2], pins[3]));
        for (m, c) in cards.iter_mut().zip(corners) {
            let p = c.mos[i];
            m.w = p.w;
            m.l = p.l;
            m.kp = p.kp;
            m.vth = p.vto;
            m.lambda = p.lambda;
            m.apply_temperature(c.temp_c)?;
            if !positive(m.kp * m.w / m.l) || !all_finite(&[m.kp, m.vth, m.phi, m.isat, m.cj, m.pb])
            {
                return Err(error("invalid temperature-adjusted MOS1 parameters"));
            }
        }
        Ok(Self {
            w: cards.each_ref().map(|m| m.w),
            l: cards.each_ref().map(|m| m.l),
            kp: cards.each_ref().map(|m| m.kp),
            vth: cards.each_ref().map(|m| m.vth),
            lambda: cards.each_ref().map(|m| m.lambda),
            phi: cards.each_ref().map(|m| m.phi),
            isat: cards.each_ref().map(|m| m.isat),
            cj: cards.each_ref().map(|m| m.cj),
            pb: cards.each_ref().map(|m| m.pb),
            temp_c: cards.each_ref().map(|m| m.tnom.unwrap_or(27.)),
        })
    }

    fn load(&self, m: &mut Mos1, lane: usize) {
        m.w = self.w[lane];
        m.l = self.l[lane];
        m.kp = self.kp[lane];
        m.vth = self.vth[lane];
        m.lambda = self.lambda[lane];
        m.phi = self.phi[lane];
        m.isat = self.isat[lane];
        m.cj = self.cj[lane];
        m.pb = self.pb[lane];
        m.tnom = Some(self.temp_c[lane]);
    }
}

struct Tile<'a> {
    plan: &'a Plan,
    topology: &'a Topology,
    g: Vec<Row>,
    c: Vec<Row>,
    diodes: Vec<DiodeColumns>,
    mos: Vec<MosColumns>,
    cards: [Mos1; W],
    stamps: [LocalStamp; W],
    x: Vec<Row>,
    source: Vec<Row>,
    f: Vec<Row>,
    q: Vec<Row>,
    old_f: Vec<Row>,
    old_q: Vec<Row>,
    residual: Vec<Row>,
    jac: Vec<Row>,
    correction: Correction,
}

impl<'a> Tile<'a> {
    fn new(plan: &'a Plan, topology: &'a Topology) -> Result<Self> {
        let n = plan.pattern.n;
        let nnz = plan.pattern.row_idx.len();
        Ok(Self {
            plan,
            topology,
            g: vec![[0.; W]; nnz + 1],
            c: vec![[0.; W]; nnz + 1],
            diodes: Vec::with_capacity(topology.diodes.len()),
            mos: Vec::with_capacity(topology.mos.len()),
            cards: from_fn(|_| Mos1::new(MosType::Nmos, GROUND, GROUND, GROUND, GROUND)),
            stamps: from_fn(|_| LocalStamp::with_capacity(4)),
            x: vec![[0.; W]; n + 1],
            source: vec![[0.; W]; n + 1],
            f: vec![[0.; W]; n + 1],
            q: vec![[0.; W]; n + 1],
            old_f: vec![[0.; W]; n],
            old_q: vec![[0.; W]; n],
            residual: vec![[0.; W]; n],
            jac: vec![[0.; W]; nnz + 1],
            correction: Correction::new(plan)?,
        })
    }

    // A worker can take any subsequent tile, including a partial one.
    // Reuse allocations only. No previous bias or integration history survives.
    fn load(&mut self, corners: &[Corner]) -> Result<()> {
        self.x.fill([0.; W]);
        self.old_q.fill([0.; W]);
        self.old_f.fill([0.; W]);
        for (dst, &v) in self.g.iter_mut().zip(&self.plan.fixed) {
            *dst = [v; W];
        }
        self.g[self.plan.fixed.len()] = [0.; W];
        self.c.fill([0.; W]);
        for (lane, corner) in corners.iter().enumerate() {
            for (i, stamp) in &self.plan.varying_r {
                stamp.add(&mut self.g, lane, corner.resistances[*i].recip());
            }
            for (stamp, &value) in self.plan.capacitors.iter().zip(&corner.capacitances) {
                stamp.add(&mut self.c, lane, value);
            }
        }
        self.diodes.clear();
        for i in 0..self.topology.diodes.len() {
            let mut d = DiodeColumns {
                is: [0.; W],
                vt: [0.; W],
            };
            for (lane, corner) in corners.iter().enumerate() {
                d.is[lane] = corner.diodes[i].is;
                d.vt[lane] = corner.diodes[i].vt(corner.temp_c);
            }
            self.diodes.push(d);
        }
        self.mos.clear();
        for (i, &(pins, kind)) in self.topology.mos.iter().enumerate() {
            self.mos.push(MosColumns::new(pins, kind, i, corners)?);
        }
        Ok(())
    }

    fn sources(&mut self, corners: &[Corner], time: f64, live: &[usize]) -> Result<()> {
        self.source.fill([0.; W]);
        for &l in live {
            let c = &corners[l];
            for (i, s) in c.voltages.iter().enumerate() {
                self.source[self.topology.nodes + i][l] = -s.value(time);
            }
            for (&[p, q], s) in self.topology.currents.iter().zip(&c.currents) {
                let v = s.value(time);
                if p != GROUND {
                    self.source[p.0][l] += v;
                }
                if q != GROUND {
                    self.source[q.0][l] -= v;
                }
            }
            if self.source.iter().any(|row| !row[l].is_finite()) {
                return Err(error("non-finite batch source sample"));
            }
        }
        Ok(())
    }

    fn evaluate(&mut self, active: &[usize], alpha: f64, trap: bool) {
        let a = &self.plan.pattern;
        self.jac[a.row_idx.len()] = [0.; W];
        for i in 0..=a.n {
            for_active(active, |l| {
                self.f[i][l] = self.source[i][l];
                self.q[i][l] = 0.;
            });
        }
        for j in 0..a.n {
            for s in a.col_ptr[j]..a.col_ptr[j + 1] {
                let i = a.row_idx[s];
                for_active(active, |l| {
                    self.f[i][l] += self.g[s][l] * self.x[j][l];
                    self.q[i][l] += self.c[s][l] * self.x[j][l];
                    self.jac[s][l] = self.g[s][l] + alpha * self.c[s][l];
                });
            }
        }
        for (stamp, d) in self.plan.diodes.iter().zip(&self.diodes) {
            let [p, q] = stamp.pins;
            for &l in active {
                let v = self.x[p][l] - self.x[q][l];
                let (_, current, g) = diode_tangent(v, d.is[l], d.vt[l]);
                self.f[p][l] += current;
                self.f[q][l] -= current;
                stamp.add(&mut self.jac, l, g);
            }
        }
        for (i, (stamp, m)) in self.plan.mos.iter().zip(&self.mos).enumerate() {
            for (card, &l) in self.cards.iter_mut().zip(active) {
                (card.terminals, card.kind) = self.topology.mos[i];
                m.load(card, l);
            }
            let mut outputs = self.stamps.iter_mut();
            let mut group: [_; W] = from_fn(|k| {
                let v = active
                    .get(k)
                    .map_or([0.; 4], |&l| stamp.pins.map(|p| self.x[p][l]));
                (&self.cards[k], v, outputs.next().unwrap())
            });
            Mos1::evaluate_batch(&mut group[..active.len()], true);
            for (&l, out) in active.iter().zip(&self.stamps) {
                for (r, &pin) in stamp.pins.iter().enumerate() {
                    self.f[pin][l] += out.f[r];
                    self.q[pin][l] += out.q[r];
                    for (c, &s) in stamp.slots[r].iter().enumerate() {
                        let j = 4 * r + c;
                        self.jac[s][l] += out.jf[j] + alpha * out.jq[j];
                    }
                }
            }
        }
        // BE uses the backward charge difference. Trap also includes
        // the static flow at the previous accepted point (equal to -Q').
        for (i, row) in self.residual.iter_mut().enumerate() {
            for_active(active, |l| {
                let storage = alpha * (self.q[i][l] - self.old_q[i][l]);
                let history = if trap { self.old_f[i][l] } else { 0. };
                row[l] = self.f[i][l] + storage + history;
            });
        }
    }

    fn damping(&mut self, l: usize) -> f64 {
        let dx = &self.correction.dx;
        let mut fraction = 1_f64;
        for (stamp, d) in self.plan.diodes.iter().zip(&self.diodes) {
            let [p, q] = stamp.pins;
            let old = self.x[p][l] - self.x[q][l];
            let step = dx[p] - dx[q];
            if d.is[l] > 0. && step > 2. * d.vt[l] {
                let critical = junction_critical(d.is[l], d.vt[l]);
                let limit = pnjlim(old + step, old, d.vt[l], critical);
                fraction = fraction.min((limit - old) / step);
            }
        }
        let card = &mut self.cards[0];
        for (i, (stamp, m)) in self.plan.mos.iter().zip(&self.mos).enumerate() {
            (card.terminals, card.kind) = self.topology.mos[i];
            m.load(card, l);
            let old = stamp.pins.map(|p| self.x[p][l]);
            let new = stamp.pins.map(|p| self.x[p][l] + dx[p]);
            fraction = fraction.min(card.damping(&old, &new));
        }
        fraction.max(1e-12)
    }

    fn run(
        &mut self,
        corners: &[Corner],
        times: &[f64],
        options: Options,
        results: &mut [LaneResult],
    ) -> Result<usize> {
        self.load(corners)?;
        let n = self.plan.pattern.n;
        let mut live: [usize; W] = from_fn(|i| i);
        let mut count = corners.len();
        let mut saved = 0;
        for (sample, &time) in times.iter().enumerate() {
            if count == 0 {
                break;
            }
            self.sources(corners, time, &live[..count])?;
            let trap = sample != 0 && options.method == Method::Trapezoidal;
            let alpha = if sample == 0 {
                0.
            } else {
                (if trap { 2. } else { 1. }) / (time - times[sample - 1])
            };
            let mut active = live;
            let mut width = count;
            let mut iters = [0; W];
            let mut rounds = 0;
            while width != 0 {
                rounds += 1;
                self.evaluate(&active[..width], alpha, trap);
                let mut next = 0;
                for k in 0..width {
                    let l = active[k];
                    iters[l] += 1;
                    let result = &mut results[l];
                    for (b, row) in self.correction.rhs.iter_mut().zip(&self.residual) {
                        *b = -row[l];
                    }
                    result.residual_inf = norm(&self.correction.rhs);
                    if !result.residual_inf.is_finite() {
                        result.residual_inf = f64::INFINITY;
                        result.status = LaneStatus::NonConverged;
                        continue;
                    }
                    // A homogeneous singular system also has F(0) = 0.
                    // Always check the tangent before retiring a lane.
                    if !self.correction.solve(self.plan, &self.jac, l) {
                        result.status = LaneStatus::NonConverged;
                        continue;
                    }
                    if result.residual_inf <= options.residual_tol
                        && norm(&self.correction.dx) <= options.correction_tol
                    {
                        continue;
                    }
                    if rounds == options.max_iters {
                        result.status = LaneStatus::NonConverged;
                        continue;
                    }
                    let fraction = self.damping(l);
                    for (x, dx) in self.x[..n].iter_mut().zip(&self.correction.dx) {
                        x[l] += fraction * dx;
                    }
                    active[next] = l;
                    next += 1;
                }
                width = next;
            }

            // Only accepted states advance the integration history.
            let mut next = 0;
            for k in 0..count {
                let l = live[k];
                let result = &mut results[l];
                result.newton_iters.push(iters[l]);
                if result.status == LaneStatus::Converged {
                    saved += rounds - iters[l];
                    for i in 0..n {
                        result.waveform.push(self.x[i][l]);
                        self.old_q[i][l] = self.q[i][l];
                        self.old_f[i][l] = self.f[i][l];
                    }
                    live[next] = l;
                    next += 1;
                }
            }
            count = next;
        }
        Ok(saved)
    }
}

fn digest(result: &BatchResult, times: &[f64], n: usize, method: Method) -> String {
    let mut bytes = b"zams.batch_soa/1".to_vec();
    bytes.push(u8::from(method == Method::Trapezoidal));
    for v in [
        n,
        times.len(),
        result.lanes.len(),
        result.symbolic_analyses,
        result.total_newton_iters,
        result.saved_lane_iters,
    ] {
        bytes.extend_from_slice(&(v as u64).to_le_bytes());
    }
    for t in times {
        bytes.extend_from_slice(&t.to_le_bytes());
    }
    for lane in &result.lanes {
        bytes.push(u8::from(lane.status == LaneStatus::Converged));
        bytes.extend_from_slice(&lane.residual_inf.to_le_bytes());
        bytes.extend_from_slice(&(lane.newton_iters.len() as u64).to_le_bytes());
        for &v in &lane.newton_iters {
            bytes.extend_from_slice(&(v as u64).to_le_bytes());
        }
        bytes.extend_from_slice(&(lane.waveform.len() as u64).to_le_bytes());
        for v in &lane.waveform {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
    }
    portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
}

/// Solve 1 through 256 corners in caller order. Use `&[0.]` for DC alone,
/// or append strictly increasing times in seconds for backward Euler or
/// trapezoidal integration. The DC state initializes charge and flow.
/// Invalid inputs and a singular common network are errors. A singular
/// corner tangent, arithmetic failure or iteration limit retires only that
/// corner with [LaneStatus::NonConverged] and its accepted waveform prefix.
pub fn solve(
    topology: &Topology,
    corners: &[Corner],
    times: &[f64],
    options: Options,
) -> Result<BatchResult> {
    if !(1..=MAX_CORNERS).contains(&corners.len()) {
        return Err(error("batch needs 1..=256 corners"));
    }
    if options.workers == 0
        || options.max_iters == 0
        || !positive(options.residual_tol)
        || !positive(options.correction_tol)
        || !matches!(options.method, Method::BackwardEuler | Method::Trapezoidal)
    {
        return Err(error("invalid batch Newton or integration options"));
    }
    let factor = if options.method == Method::Trapezoidal {
        2.
    } else {
        1.
    };
    if times.first() != Some(&0.)
        || times
            .windows(2)
            .any(|p| !p[1].is_finite() || p[1] <= p[0] || !(factor / (p[1] - p[0])).is_finite())
    {
        return Err(error("invalid batch time grid"));
    }
    let n = topology.dimension()?;
    if n > isize::MAX as usize / size_of::<f64>() / times.len() {
        return Err(error("batch waveform dimension overflow"));
    }
    for (i, c) in corners.iter().enumerate() {
        c.validate(topology, i)?;
    }
    let mut symbolic_analyses = 0;
    let plan = Plan::compile(topology, n, corners, &mut symbolic_analyses)?;
    let tiles = BranchPool::map_sweep(
        corners.len().div_ceil(W),
        options.workers,
        || Tile::new(&plan, topology),
        |tile, i| {
            let chunk = &corners[i * W..corners.len().min((i + 1) * W)];
            let mut lanes: Vec<_> = chunk
                .iter()
                .map(|_| LaneResult::new(n, times.len()))
                .collect();
            let saved = tile.run(chunk, times, options, &mut lanes)?;
            Ok((lanes, saved))
        },
    )?;
    let mut result = BatchResult {
        lanes: Vec::with_capacity(corners.len()),
        symbolic_analyses,
        total_newton_iters: 0,
        saved_lane_iters: 0,
        sha256: String::new(),
    };
    for (lanes, saved) in tiles {
        result.saved_lane_iters += saved;
        for lane in lanes {
            result.total_newton_iters += lane.newton_iters.iter().sum::<usize>();
            result.lanes.push(lane);
        }
    }
    result.sha256 = digest(&result, times, n, options.method);
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, Simulator};

    // Inverter with an RC interconnect, a diode clamp and a fixed resistive
    // tap. Alternate initially high and low inputs within every tile.
    fn inverter() -> (Topology, Vec<Corner>, Vec<f64>) {
        let [vdd, gate, drain, load, tap] = from_fn(Node);
        let t = Topology {
            nodes: 5,
            resistors: vec![[drain, load], [load, tap], [tap, GROUND]],
            capacitors: vec![[load, GROUND], [drain, load]],
            voltages: vec![[vdd, GROUND], [gate, GROUND]],
            currents: vec![[load, GROUND]],
            diodes: vec![[load, GROUND]],
            mos: vec![
                ([drain, gate, GROUND, GROUND], MosType::Nmos),
                ([drain, gate, vdd, vdd], MosType::Pmos),
            ],
        };
        let times: Vec<_> = (0..=24).map(|i| f64::from(i) * 25e-12).collect();
        let corners = (0..64)
            .map(|i| {
                let f = f64::from(i) / 63.;
                let skew = f64::from((i * 13) % 17) / 16.;
                let rail = 0.91 + 0.24 * skew;
                let (a, b) = if i % 2 == 0 { (rail, 0.) } else { (0., rail) };
                let drive = Source::Pwl(vec![
                    (0., a),
                    (times[2], a),
                    (times[8], b),
                    (times[13], b),
                    (times[20], a),
                    (times[24], a),
                ]);
                Corner {
                    temp_c: -20. + 120. * f,
                    resistances: vec![550. + 500. * f, 8e3, 32e3],
                    capacitances: vec![24e-15 + 18e-15 * skew, (3. + f) * 1e-15],
                    voltages: vec![Source::Dc(rail), drive],
                    currents: vec![Source::Dc((0.3 + skew) * 1e-6)],
                    diodes: vec![DiodeParams {
                        is: (0.5 + f) * 1e-13,
                        n: 1.02 + 0.15 * skew,
                    }],
                    mos: vec![
                        MosParams {
                            w: (3. + skew) * 1e-6,
                            l: (0.7 + 0.2 * f) * 1e-6,
                            vto: 0.28 + 0.08 * skew,
                            kp: (1.7 + f) * 1e-4,
                            lambda: 0.04 + 0.05 * f,
                        },
                        MosParams {
                            w: (5. + f) * 1e-6,
                            l: (0.8 + 0.12 * skew) * 1e-6,
                            vto: 0.32 + 0.04 * f,
                            kp: (0.8 + 0.4 * skew) * 1e-4,
                            lambda: 0.02 + 0.04 * skew,
                        },
                    ],
                }
            })
            .collect();
        (t, corners, times)
    }

    // Build an independent scalar circuit, including its own device
    // temperature scaling, DC initialization, Newton and integration history.
    fn scalar(t: &Topology, c: &Corner, times: &[f64], method: Method) -> Result<Vec<f64>> {
        let mut b = CircuitBuilder::new();
        b.temp_c = Some(c.temp_c);
        b.set_newton_tolerances(1e-12, 1e-17, 1e-14)?;
        for i in 0..t.nodes {
            assert_eq!(b.node(&format!("n{i}")), Node(i));
        }
        for (&[p, n], &r) in t.resistors.iter().zip(&c.resistances) {
            b.resistor(p, n, r);
        }
        for (&[p, n], &cap) in t.capacitors.iter().zip(&c.capacitances) {
            b.capacitor(p, n, cap);
        }
        for (&[p, n], v) in t.voltages.iter().zip(&c.voltages) {
            b.voltage(p, n, v.clone());
        }
        for (&[p, n], v) in t.currents.iter().zip(&c.currents) {
            b.current(p, n, v.clone());
        }
        for (&[p, n], d) in t.diodes.iter().zip(&c.diodes) {
            let vt = BOLTZMANN * (273.15 + c.temp_c) / 1.602_176_634e-19;
            b.diode(p, n, d.is, d.n * vt);
        }
        for (&([d, g, s, bulk], kind), p) in t.mos.iter().zip(&c.mos) {
            b.mos1(Mos1 {
                vth: p.vto,
                w: p.w,
                l: p.l,
                kp: p.kp,
                lambda: p.lambda,
                ..Mos1::new(kind, d, g, s, bulk)
            });
        }
        let cfg = Config {
            method,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mut out = sim.x.to_vec();
        for &time in &times[1..] {
            sim.frozen_adjoint_step(time, method)?;
            out.extend_from_slice(&sim.x);
        }
        Ok(out)
    }

    fn max_error(lane: &LaneResult, reference: &[f64]) -> f64 {
        assert_eq!(lane.status, LaneStatus::Converged, "{lane:?}");
        assert_eq!(lane.waveform.len(), reference.len());
        assert!(lane.residual_inf <= 1e-12);
        let mut peak = 0_f64;
        for (i, (&x, &y)) in lane.waveform.iter().zip(reference).enumerate() {
            assert!((x - y).abs() <= 1e-12, "value {i}: batch {x}, scalar {y}");
            peak = peak.max((x - y).abs());
        }
        peak
    }

    #[test]
    fn preallocated_tile_solves_dc_and_all_steps_without_allocations() -> Result<()> {
        use crate::circuit::workspace_tests::ALLOCATIONS;

        let (t, corners, times) = inverter();
        let n = t.dimension()?;
        let mut analyses = 0;
        let plan = Plan::compile(&t, n, &corners, &mut analyses)?;
        let mut tile = Tile::new(&plan, &t)?;
        for method in [Method::BackwardEuler, Method::Trapezoidal] {
            let options = Options {
                method,
                ..Options::default()
            };
            for chunk in corners.chunks(W) {
                let mut lanes: [_; W] = from_fn(|_| LaneResult::new(n, times.len()));
                ALLOCATIONS.set(Some(0));
                let result = tile.run(chunk, &times, options, &mut lanes);
                let allocations = ALLOCATIONS.take();
                assert!(result? > 0);
                assert_eq!(allocations, Some(0), "{method:?}");
                assert!(lanes.iter().all(|l| l.waveform.len() == n * times.len()));
            }
        }
        assert_eq!(analyses, 1);
        Ok(())
    }

    #[test]
    fn cmos_diode_64_corners_vs_independent_scalar_dc_and_transients() -> Result<()> {
        let (t, corners, times) = inverter();
        for method in [Method::BackwardEuler, Method::Trapezoidal] {
            let options = Options {
                method,
                workers: 4,
                ..Options::default()
            };
            let batch = solve(&t, &corners, &times, options)?;
            assert_eq!(batch.symbolic_analyses, 1);
            assert_eq!(batch.lanes.len(), 64);
            let mut peak = 0_f64;
            for (i, (lane, corner)) in batch.lanes.iter().zip(&corners).enumerate() {
                let reference = scalar(&t, corner, &times, method)
                    .map_err(|e| error(format!("scalar {method:?} corner {i}: {e}")))?;
                peak = peak.max(max_error(lane, &reference));
                assert_eq!(lane.newton_iters.len(), times.len());
            }
            // The input switches both ways and the clamp conducts.
            let load = |sample: usize| batch.lanes[1].waveform[7 * sample + 3];
            assert!(load(0) > 0.4 && load(13) < 0.25 && load(24) > 0.4);
            assert!(batch.lanes[0].newton_iters[0] < batch.lanes[1].newton_iters[0]);
            let actual: usize = batch.lanes.iter().flat_map(|l| &l.newton_iters).sum();
            let mut unmasked = 0;
            for tile in batch.lanes.chunks(W) {
                for j in 0..times.len() {
                    unmasked += tile.len() * tile.iter().map(|l| l.newton_iters[j]).max().unwrap();
                }
            }
            assert_eq!(batch.total_newton_iters, actual);
            assert_eq!(batch.saved_lane_iters, unmasked - actual);
            assert!(batch.saved_lane_iters > 0);
            eprintln!("{method:?} 64 corners, max error {peak:e}, {actual} iterations, {} saved, SHA-256 {}",
                batch.saved_lane_iters, batch.sha256);
        }
        Ok(())
    }

    fn same_bits(a: &BatchResult, b: &BatchResult) {
        assert_eq!(a, b);
        assert_eq!(a.sha256.len(), 64);
        for (x, y) in a.lanes.iter().zip(&b.lanes) {
            assert_eq!(x.residual_inf.to_bits(), y.residual_inf.to_bits());
            assert!(x
                .waveform
                .iter()
                .zip(&y.waveform)
                .all(|(p, q)| p.to_bits() == q.to_bits()));
        }
    }

    #[test]
    fn canonical_across_worker_counts_and_singular_lane_isolation() -> Result<()> {
        let (mut t, mut corners, times) = inverter();
        let mut options = Options::default();
        for method in [Method::BackwardEuler, Method::Trapezoidal] {
            options.method = method;
            let one = solve(&t, &corners, &times, options)?;
            let four = solve(
                &t,
                &corners,
                &times,
                Options {
                    workers: 4,
                    ..options
                },
            )?;
            same_bits(&one, &four);
        }
        // Opening the sole path from this node gives a zero tangent, even
        // though its initial KCL residual is exactly zero.
        corners.truncate(16);
        t.diodes.push([Node(t.nodes), GROUND]);
        t.nodes += 1;
        for c in &mut corners {
            c.diodes.push(DiodeParams { is: 1e-9, n: 1. });
        }
        corners[3].diodes[1].is = 0.;
        let batch = solve(&t, &corners, &times, options)?;
        let parallel = solve(
            &t,
            &corners,
            &times,
            Options {
                workers: 4,
                ..options
            },
        )?;
        same_bits(&batch, &parallel);
        assert_eq!(batch.symbolic_analyses, 1);
        assert_eq!(batch.lanes.len(), 16);
        for (i, (lane, c)) in batch.lanes.iter().zip(&corners).enumerate() {
            if i == 3 {
                assert_eq!(lane.status, LaneStatus::NonConverged);
                assert!(lane.waveform.is_empty());
                assert_eq!(lane.newton_iters, [1]);
            } else {
                max_error(lane, &scalar(&t, c, &times, options.method)?);
            }
        }
        Ok(())
    }

    #[test]
    fn failed_transient_keeps_dc_and_freezes_only_its_lane() -> Result<()> {
        let t = Topology {
            nodes: 1,
            resistors: vec![[Node(0), GROUND]],
            capacitors: vec![[Node(0), GROUND]],
            currents: vec![[GROUND, Node(0)]],
            diodes: vec![[Node(0), GROUND]],
            ..Topology::default()
        };
        let rc = Corner {
            resistances: vec![1.],
            capacitances: vec![1.],
            currents: vec![Source::Pwl(vec![(0., 0.), (1., 1.)])],
            diodes: vec![DiodeParams { is: 0., n: 1. }],
            ..Corner::default()
        };
        let mut corners = vec![rc; W + 1];
        corners[0].currents[0] = Source::Dc(0.);
        corners[3].diodes[0].is = 1.;
        let times = [0., 1., 3.];
        for (method, exact) in [
            (Method::BackwardEuler, [0., 0.5, 5. / 6.]),
            (Method::Trapezoidal, [0., 1. / 3., 1.]),
        ] {
            // Two evaluations suffice for a linear step. Only the conducting
            // diode needs a third, after its successful zero-bias DC solve.
            let opts = Options {
                method,
                max_iters: 2,
                ..Options::default()
            };
            let batch = solve(&t, &corners, &times, opts)?;
            same_bits(
                &batch,
                &solve(&t, &corners, &times, Options { workers: 4, ..opts })?,
            );
            assert_eq!(batch.saved_lane_iters, 2);
            assert_eq!(batch.total_newton_iters, 3 + 3 + 7 * 5);
            assert_eq!(batch.lanes[0].newton_iters, [1, 1, 1]);
            assert_eq!(batch.lanes[0].waveform, [0., 0., 0.]);
            let bad = &batch.lanes[3];
            assert_eq!(bad.status, LaneStatus::NonConverged);
            assert_eq!(bad.waveform, [0.]);
            assert_eq!(bad.newton_iters, [1, 2]);
            assert!(bad.residual_inf > opts.residual_tol);
            for (i, lane) in batch.lanes.iter().enumerate() {
                if i != 0 && i != 3 {
                    max_error(lane, &exact);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn bounds_partial_tiles_and_fail_closed_inputs() -> Result<()> {
        let (mut t, corners, times) = inverter();
        let opts = Options::default();
        assert!(solve(&t, &[], &times, opts).is_err());
        assert!(solve(&t, &vec![corners[0].clone(); 257], &times, opts).is_err());
        assert!(solve(&t, &corners, &times, Options { workers: 0, ..opts }).is_err());
        assert!(solve(
            &t,
            &corners,
            &times,
            Options {
                max_iters: 0,
                ..opts
            }
        )
        .is_err());
        for grid in [&[][..], &[1.], &[0., 0.], &[0., f64::INFINITY]] {
            assert!(solve(&t, &corners, grid, opts).is_err());
        }
        let mut c = corners[0].clone();
        c.mos.pop();
        assert!(solve(&t, &[c], &times, opts).is_err());
        let mut c = corners[0].clone();
        c.capacitances[0] = f64::NAN;
        assert!(solve(&t, &[c], &times, opts).is_err());
        let mut c = corners[0].clone();
        c.voltages[1] = Source::Pwl(vec![(0., 0.), (1., f64::INFINITY)]);
        assert!(solve(&t, &[c], &times, opts).is_err());
        let mut c = corners[0].clone();
        c.mos[1].lambda = f64::NAN;
        assert!(solve(&t, &[c], &times, opts).is_err());
        let floating = Topology {
            nodes: 2,
            resistors: vec![[Node(0), Node(1)]],
            ..Topology::default()
        };
        let open = Corner {
            resistances: vec![1e3],
            ..Corner::default()
        };
        assert!(solve(&floating, &[open], &[0.], opts).is_err());
        for k in [1, 9, 15, 256] {
            let inputs: Vec<_> = corners.iter().cycle().take(k).cloned().collect();
            let dc = solve(&t, &inputs, &[0.], opts)?;
            assert_eq!(dc.lanes.len(), k);
            assert_eq!(dc.symbolic_analyses, 1);
            max_error(
                &dc.lanes[k - 1],
                &scalar(&t, &inputs[k - 1], &[0.], opts.method)?,
            );
        }
        t.resistors[0][0] = Node(t.nodes);
        assert!(solve(&t, &corners, &times, opts).is_err());
        Ok(())
    }
}
