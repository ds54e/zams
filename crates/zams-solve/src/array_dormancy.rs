//! Opt-in backward Euler for rectangular MOS1 6T arrays with ideal rails and
//! driven wordlines. Columns share no unknowns. Each column has a two-node
//! border (BL, BLB) and one private two-node block per active latch.
//!
//! The accepted voltages specify *all* MOS and capacitor charges. Frozen
//! cells use a tangent only for charge differences. Each template keeps
//! physical Q at the last accepted bias for the next audit or wake.
//! Voltages, currents, capacitances and time are in SI units.

use crate::{
    error, voltage, DeviceEval, EvalPoint, LocalStamp, Mos1, MosType, Node, Result, GROUND,
};
use std::collections::{BTreeMap, BTreeSet};

type Pair = [f64; 2];
const SIDES: [usize; 2] = [0, 1];
pub const Q: Node = Node(0);
pub const QB: Node = Node(1);
pub const BL: Node = Node(2);
pub const BLB: Node = Node(3);
pub const WL: Node = Node(4);
pub const VDD: Node = Node(5);

/// Local pins, in drain, gate, source, bulk order. Each half has a pull-down,
/// pull-up and pass gate. Device order is immaterial. Reversed drain and
/// source connections are accepted and retain their distinct model identity.
pub const PINS: [[Node; 4]; 6] = [
    [Q, QB, GROUND, GROUND],
    [Q, QB, VDD, VDD],
    [Q, WL, BL, GROUND],
    [QB, Q, GROUND, GROUND],
    [QB, Q, VDD, VDD],
    [QB, WL, BLB, GROUND],
];

fn slot(m: &Mos1) -> Option<usize> {
    let [d, g, s, b] = m.terminals;
    PINS.iter()
        .position(|&p| p == m.terminals || p == [s, g, d, b])
}

#[derive(Clone, Debug)]
pub struct Cell6T {
    pub mos: [Mos1; 6],
    /// Additional grounded capacitance at each storage node.
    pub storage_cap: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct DormancyConfig {
    /// Only a static WL below this voltage is eligible for sleep.
    pub v_wake: f64,
    /// Maximum excursion of either bitline from the frozen bias.
    pub v_bl_wake: f64,
    pub v_dormant_tol: f64,
    pub i_dormant_tol: f64,
    pub wake_i_tol: f64,
    /// Number of steps per rollback interval (positive, default 1). Every
    /// step checks exact template KCL and pass-gate cutoff. A failure replays
    /// the entire interval with the affected column awake.
    pub audit_interval: usize,
    pub max_newton: usize,
}

impl Default for DormancyConfig {
    fn default() -> Self {
        Self {
            v_wake: 0.1,
            v_bl_wake: 0.2,
            v_dormant_tol: 1e-6,
            i_dormant_tol: 1e-10,
            wake_i_tol: 1e-8,
            audit_interval: 1,
            max_newton: 24,
        }
    }
}

/// End-of-step drives. Omitted wordlines are at ground. Initially both
/// bitlines are at VDD and all wordlines and the PMOS precharge gate are low.
#[derive(Clone, Debug, Default)]
pub struct ArrayStep {
    pub dt: f64,
    pub wordlines: BTreeMap<usize, f64>,
    pub precharge_n: f64,
    /// Optional external BL and BLB sink currents, e.g. for a write.
    pub sink: Pair,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct DormancyAudit {
    /// Fraction of accepted cell-steps solved with a frozen load.
    pub dormant_fraction: f64,
    pub wake_events: usize,
    /// Discarded column steps, including the failed trial and any rolled-back prefix.
    pub rollback_steps: usize,
    /// Worst exact residual checked, including trials that caused a retry.
    pub max_audit_kcl_defect: f64,
    /// Worst active and frozen KCL defect across all returned steps.
    pub max_accepted_kcl_defect: f64,
    /// Active 6T cell stamps across all Newton iterations, including retries.
    pub active_cell_evaluations: usize,
    /// Number of template loads used on accepted column steps.
    pub template_convolutions: usize,
}

#[derive(Debug, PartialEq)]
pub struct ArraySample {
    pub bitlines: Pair,
    /// Row and (Q, QB) for every latch solved nonlinearly on this step.
    pub active: Vec<(usize, Pair)>,
}

#[derive(Debug, PartialEq)]
pub struct ArrayTrace {
    /// Column-major, one sample per requested endpoint.
    pub columns: Vec<Vec<ArraySample>>,
    pub audit: DormancyAudit,
}

pub struct DormancyArrayFx {
    vdd: f64,
    cap: f64,
    precharge: [Mos1; 2],
    models: Vec<Cell6T>,
    columns: Vec<Vec<(usize, bool)>>,
}

fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.
}

// Include every parameter, even ones that vanish at the initial bias. The
// validated slot fixes the device kind and pins, so no digest is needed.
fn parameters(m: &mut Mos1, key: &mut Vec<u64>) -> Result<()> {
    m.validate_parameters()?;
    m.apply_temperature(m.tnom.unwrap_or(27.))?;
    // Keep this pattern exhaustive so a new MOS1 field requires a key decision.
    let Mos1 {
        terminals: _,
        kind: _,
        vth,
        kp,
        tnom,
        phi,
        gamma,
        isat,
        js,
        ad,
        asrc,
        w,
        l,
        lambda,
        cox,
        kf,
        af,
        nlev,
        xqc,
        cgso,
        cgdo,
        cgbo,
        cj,
        mj,
        pb,
        gmin,
        multiplier,
        meyer_cox,
    } = *m;
    let t = tnom.unwrap_or(27.);
    let channel = [vth, kp, t, phi, gamma, lambda];
    let geometry = [w, l, multiplier];
    let junction = [isat, js, ad, asrc, cj, mj, pb, gmin];
    let caps = [cox, xqc, cgso, cgdo, cgbo, meyer_cox];
    let noise = [kf, af, f64::from(nlev)];
    if t <= -273.15 || phi <= 0. || kp <= 0. || junction.iter().chain(&caps).any(|&v| v < 0.) {
        return Err(error("invalid array MOS1 parameters"));
    }
    for values in [&channel[..], &geometry, &junction, &caps, &noise] {
        finite(values)?;
        key.extend(values.iter().map(|v| v.to_bits()));
    }
    Ok(())
}

impl DormancyArrayFx {
    /// Each column contains (cell, initial Q high) in wordline order.
    /// The precharge PMOS model is wired from each bitline to VDD.
    pub fn new(
        vdd: f64,
        bitline_cap: f64,
        mut precharge: Mos1,
        columns: Vec<Vec<(Cell6T, bool)>>,
    ) -> Result<Self> {
        let rows = columns.first().map_or(0, Vec::len);
        if rows == 0
            || !positive(vdd)
            || !positive(bitline_cap)
            || precharge.kind != MosType::Pmos
            || columns.iter().any(|c| c.len() != rows)
        {
            return Err(error(
                "invalid array dimensions, supply, capacitance or precharge",
            ));
        }
        parameters(&mut precharge, &mut Vec::new())?;
        let precharge = [BL, BLB].map(|bl| Mos1 {
            terminals: [bl, WL, VDD, VDD],
            ..precharge.clone()
        });
        let mut ids = BTreeMap::new();
        let mut models = Vec::new();
        let mut layout = Vec::new();
        for column in columns {
            let mut cells = Vec::new();
            for (mut cell, bit) in column {
                if !positive(cell.storage_cap) {
                    return Err(error("invalid storage capacitance"));
                }
                cell.mos.sort_by_key(slot);
                let mut key = Vec::with_capacity(1 + 6 * 27);
                key.push(cell.storage_cap.to_bits());
                for (i, m) in cell.mos.iter_mut().enumerate() {
                    if slot(m) != Some(i) || (m.kind == MosType::Pmos) != (i % 3 == 1) {
                        return Err(error("unsupported 6T topology"));
                    }
                    key.push(u64::from(m.terminals != PINS[i]));
                    parameters(m, &mut key)?;
                }
                let id = ids.entry(key).or_insert_with(|| {
                    models.push(cell);
                    models.len() - 1
                });
                cells.push((*id, bit));
            }
            layout.push(cells);
        }
        Ok(Self {
            vdd,
            cap: bitline_cap,
            precharge,
            models,
            columns: layout,
        })
    }

    /// Independent columns execute in parallel. Merge in column order so
    /// neither floating point reductions nor diagnostics depend on scheduling.
    pub fn run(
        &self,
        steps: &[ArrayStep],
        cfg: DormancyConfig,
        workers: usize,
    ) -> Result<ArrayTrace> {
        let rows = self.columns[0].len();
        if steps.is_empty()
            || !(1..=256).contains(&workers)
            || cfg.audit_interval == 0
            || cfg.max_newton == 0
            || ![
                cfg.v_wake,
                cfg.v_bl_wake,
                cfg.v_dormant_tol,
                cfg.i_dormant_tol,
                cfg.wake_i_tol,
            ]
            .into_iter()
            .all(positive)
        {
            return Err(error("invalid array transient configuration"));
        }
        for s in steps {
            if !positive(s.dt)
                || !s.dt.recip().is_normal()
                || !s.precharge_n.is_finite()
                || s.sink.iter().any(|v| !v.is_finite())
                || s.wordlines
                    .iter()
                    .any(|(&r, v)| r >= rows || !v.is_finite())
            {
                return Err(error("invalid array step"));
            }
        }
        let mut audit = DormancyAudit::default();
        let mut columns = Vec::new();
        let mut active = 0;
        std::thread::scope(|scope| -> Result<()> {
            let mut jobs = Vec::new();
            for group in self.columns.chunks(self.columns.len().div_ceil(workers)) {
                let solve = move || {
                    group
                        .iter()
                        .map(|cells| Column::new(self, cfg, cells)?.transient(steps))
                        .collect::<Result<Vec<_>>>()
                };
                jobs.push(
                    std::thread::Builder::new()
                        .spawn_scoped(scope, solve)
                        .map_err(|e| error(e.to_string()))?,
                );
            }
            for job in jobs {
                for (samples, a) in job.join().map_err(|_| error("array worker failed"))?? {
                    active += samples.iter().map(|s| s.active.len()).sum::<usize>();
                    columns.push(samples);
                    audit.wake_events += a.wake_events;
                    audit.rollback_steps += a.rollback_steps;
                    audit.active_cell_evaluations += a.active_cell_evaluations;
                    audit.template_convolutions += a.template_convolutions;
                    audit.max_audit_kcl_defect =
                        audit.max_audit_kcl_defect.max(a.max_audit_kcl_defect);
                    audit.max_accepted_kcl_defect =
                        audit.max_accepted_kcl_defect.max(a.max_accepted_kcl_defect);
                }
            }
            Ok(())
        })?;
        audit.dormant_fraction = 1. - active as f64 / (columns.len() * rows * steps.len()) as f64;
        Ok(ArrayTrace { columns, audit })
    }
}

type Matrix = [[f64; 4]; 4];
type Row = [f64; 5]; // Jacobian followed by KCL residual

#[derive(Default)]
struct Stamp {
    i: [f64; 4],
    q: [f64; 4],
    g: Matrix,
    c: Matrix,
    off: bool,
}

#[derive(Clone, Copy)]
struct Bias {
    x: Pair,
    bl: Pair,
    wl: f64,
}

// Distinguish opposite bits and also two copies of the same bit that have
// different recovery histories. Never round a latch voltage to a rail.
type Key = (usize, [u64; 5]);

impl Bias {
    fn key(self, id: usize) -> Key {
        (
            id,
            [self.x[0], self.x[1], self.bl[0], self.bl[1], self.wl].map(f64::to_bits),
        )
    }

    fn stamp<const FULL_JACOBIAN: bool>(
        self,
        mos: &[Mos1],
        cap: f64,
        vdd: f64,
        tmp: &mut LocalStamp,
    ) -> Result<Stamp> {
        let v = [self.x[0], self.x[1], self.bl[0], self.bl[1], self.wl, vdd];
        if !v.iter().all(|x| x.is_finite()) {
            return Err(error("nonfinite array trial"));
        }
        let mut s = Stamp {
            off: true,
            ..Stamp::default()
        };
        for j in SIDES {
            s.q[j] = cap * self.x[j];
            s.c[j][j] = cap;
        }
        for m in mos {
            let x = m.terminals.map(|n| voltage(&v, n));
            // An audit needs physical I and Q on all six devices, but only
            // the two pass gates contribute to the next bitline tangent.
            let linearize = FULL_JACOBIAN || m.terminals[1] == WL;
            if linearize {
                let point = EvalPoint {
                    x: &x,
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: true,
                };
                m.evaluate(&point, tmp);
                tmp.validate(4, true)?;
            } else {
                m.flow(&x, tmp);
                finite(&tmp.f)?;
                finite(&tmp.q)?;
            }
            if m.terminals[1] == WL && m.op_bias(&x).2 >= 0. {
                s.off = false;
            }
            for (p, Node(i)) in m.terminals.into_iter().enumerate().filter(|(_, n)| n.0 < 4) {
                s.i[i] += tmp.f[p];
                s.q[i] += tmp.q[p];
                if !linearize {
                    continue;
                }
                for (k, Node(j)) in m.terminals.into_iter().enumerate().filter(|(_, n)| n.0 < 4) {
                    s.g[i][j] += tmp.jf[4 * p + k];
                    s.c[i][j] += tmp.jq[4 * p + k];
                }
            }
        }
        Ok(s)
    }
}

impl Stamp {
    fn kcl(&self, old: [f64; 4], rate: f64) -> [f64; 4] {
        std::array::from_fn(|i| self.i[i] + rate * (self.q[i] - old[i]))
    }

    fn equations(&self, old: [f64; 4], rate: f64) -> Result<[Row; 4]> {
        let mut a = [[0.; 5]; 4];
        let kcl = self.kcl(old, rate);
        for i in 0..4 {
            for j in 0..4 {
                a[i][j] = self.g[i][j] + rate * self.c[i][j];
            }
            a[i][4] = kcl[i];
        }
        finite(a.as_flattened())?;
        Ok(a)
    }
}

fn finite(values: &[f64]) -> Result<()> {
    if values.iter().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(error("nonfinite array stamp or correction"))
    }
}

// Pivot the two private rows, leaving their affine back-substitution and
// the two Schur rows. The final border uses the same solve starting at BL.
fn eliminate(a: &mut [Row], first: usize) -> Result<()> {
    for k in SIDES {
        let j = first + k;
        if k == 0 && a[1][j].abs() > a[0][j].abs() {
            a.swap(0, 1);
        }
        let pivot = a[k][j];
        if !pivot.is_normal() {
            return Err(error("singular array Newton block"));
        }
        for v in &mut a[k][j..] {
            *v /= pivot;
        }
        let row = a[k];
        for (i, r) in a.iter_mut().enumerate() {
            if i != k {
                let f = r[j];
                for p in j..5 {
                    r[p] -= f * row[p];
                }
            }
        }
    }
    finite(a.as_flattened())
}

// The physical charge and bitline tangent belong to the same endpoint.
// The wake radius remains relative to the original frozen bias.
#[derive(Clone, Copy)]
struct Template {
    q: [f64; 4],
    leak: Pair,
    g: Pair,
    c: Pair,
}

impl Template {
    fn new(s: &Stamp) -> Self {
        Self {
            q: s.q,
            leak: [s.i[2], s.i[3]],
            g: [s.g[2][2], s.g[3][3]],
            c: [s.c[2][2], s.c[3][3]],
        }
    }

    fn load(&self, j: usize, bl: Pair, prev: Pair, rate: f64) -> f64 {
        self.leak[j] + (self.g[j] + rate * self.c[j]) * (bl[j] - prev[j])
    }
}

#[derive(Clone)]
struct Frozen {
    bias: Bias,
    rows: BTreeSet<usize>,
    accepted: Template,
    trial: Template,
}

#[derive(Clone)]
struct Active {
    id: usize,
    x: Pair,
    q: [f64; 4],
}

struct Trial {
    x: Pair,
    stamp: Stamp,
    back: [Row; 2],
}

#[derive(Clone)]
struct Column<'a> {
    array: &'a DormancyArrayFx,
    cfg: DormancyConfig,
    audit: DormancyAudit,
    bl: Pair,
    precharge_q: [f64; 4],
    active: BTreeMap<usize, Active>,
    frozen: BTreeMap<Key, Frozen>,
    tmp: LocalStamp,
}

impl<'a> Column<'a> {
    fn new(
        array: &'a DormancyArrayFx,
        cfg: DormancyConfig,
        cells: &[(usize, bool)],
    ) -> Result<Self> {
        let bl = [array.vdd; 2];
        let mut col = Self {
            array,
            cfg,
            bl,
            precharge_q: [0.; 4],
            audit: DormancyAudit::default(),
            active: BTreeMap::new(),
            frozen: BTreeMap::new(),
            tmp: LocalStamp::default(),
        };
        col.precharge_q = col.precharge(bl, &ArrayStep::default())?.q;
        let mut groups = BTreeMap::<_, BTreeSet<_>>::new();
        for (r, &cell) in cells.iter().enumerate() {
            groups.entry(cell).or_default().insert(r);
        }
        for ((id, bit), rows) in groups {
            let mut x = [0.; 2];
            x[usize::from(!bit)] = array.vdd;
            let bias = Bias { x, bl, wl: 0. };
            let s = col.cell(id, bias)?;
            s.equations(s.q, 0.)?;
            col.classify(id, bias, rows, &s, true);
        }
        Ok(col)
    }

    fn cell(&mut self, id: usize, bias: Bias) -> Result<Stamp> {
        let m = &self.array.models[id];
        bias.stamp::<true>(&m.mos, m.storage_cap, self.array.vdd, &mut self.tmp)
    }

    fn classify(
        &mut self,
        id: usize,
        bias: Bias,
        rows: impl IntoIterator<Item = usize>,
        s: &Stamp,
        quiet: bool,
    ) {
        if quiet
            && s.off
            && bias.wl < self.cfg.v_wake
            && SIDES
                .iter()
                .all(|&j| s.i[j].abs() < self.cfg.i_dormant_tol.min(self.cfg.wake_i_tol))
        {
            let group = self.frozen.entry(bias.key(id)).or_insert_with(|| Frozen {
                bias,
                rows: BTreeSet::new(),
                accepted: Template::new(s),
                trial: Template::new(s),
            });
            group.rows.extend(rows);
        } else {
            for r in rows {
                self.active.insert(
                    r,
                    Active {
                        id,
                        x: bias.x,
                        q: s.q,
                    },
                );
            }
        }
    }

    fn wake(&mut self, key: Key, row: Option<usize>) {
        let mut group = self.frozen.remove(&key).unwrap();
        let id = key.0;
        let x = group.bias.x;
        let q = group.accepted.q;
        let rows = if let Some(r) = row {
            group.rows.remove(&r);
            if !group.rows.is_empty() {
                self.frozen.insert(key, group);
            }
            BTreeSet::from([r])
        } else {
            group.rows
        };
        self.audit.wake_events += rows.len();
        for r in rows {
            self.active.insert(r, Active { id, x, q });
        }
    }

    fn transient(mut self, steps: &[ArrayStep]) -> Result<(Vec<ArraySample>, DormancyAudit)> {
        let mut samples = Vec::with_capacity(steps.len());
        let initial = ArrayStep::default();
        let mut prev = &initial;
        for interval in steps.chunks(self.cfg.audit_interval) {
            let start = samples.len();
            // A single trial leaves accepted voltages and charges intact on
            // failure. Only longer intervals need a copy of the column.
            let snapshot = (interval.len() > 1).then(|| self.clone());
            if !self.solve_interval(interval, prev, &mut samples, false)? {
                if let Some(mut saved) = snapshot {
                    // Retain work and rejected peaks, discard provisional results.
                    saved.audit.max_audit_kcl_defect = self.audit.max_audit_kcl_defect;
                    saved.audit.active_cell_evaluations = self.audit.active_cell_evaluations;
                    self = saved;
                }
                self.audit.rollback_steps += samples.len() - start + 1;
                samples.truncate(start);
                // BL and BLB are shared. Replay the whole column from the
                // same preceding drives, keeping all rows awake to the end.
                while let Some(&key) = self.frozen.keys().next() {
                    self.wake(key, None);
                }
                if !self.solve_interval(interval, prev, &mut samples, true)? {
                    return Err(error("unrecovered array KCL defect"));
                }
            }
            prev = interval.last().unwrap();
        }
        Ok((samples, self.audit))
    }

    fn solve_interval<'s>(
        &mut self,
        steps: &'s [ArrayStep],
        mut prev: &'s ArrayStep,
        samples: &mut Vec<ArraySample>,
        replay: bool,
    ) -> Result<bool> {
        for (i, step) in steps.iter().enumerate() {
            // Check both edges. Even a sub-threshold gate change injects
            // overlap charge, so wake conservatively on *any* WL motion.
            for &r in step.wordlines.keys().chain(prev.wordlines.keys()) {
                let v = step.wl(r);
                if let Some((&key, _)) = self
                    .frozen
                    .iter()
                    .find(|(_, f)| f.rows.contains(&r) && (v >= self.cfg.v_wake || v != f.bias.wl))
                {
                    self.wake(key, Some(r));
                }
            }
            let allow_sleep = !replay || i + 1 == steps.len();
            let Some(sample) = self.attempt(step, allow_sleep)? else {
                return Ok(false);
            };
            samples.push(sample);
            prev = step;
        }
        Ok(true)
    }

    fn precharge(&mut self, bl: Pair, step: &ArrayStep) -> Result<Stamp> {
        Bias {
            x: [0.; 2],
            bl,
            wl: step.precharge_n,
        }
        .stamp::<true>(&self.array.precharge, 0., self.array.vdd, &mut self.tmp)
    }

    fn attempt(&mut self, step: &ArrayStep, allow_sleep: bool) -> Result<Option<ArraySample>> {
        let mut bl = self.bl;
        let rate = step.dt.recip();
        let mut trials: Vec<_> = self
            .active
            .values()
            .map(|a| Trial {
                x: a.x,
                stamp: Stamp::default(),
                back: [[0.; 5]; 2],
            })
            .collect();
        for _ in 0..self.cfg.max_newton {
            if self.frozen.values().any(|f| {
                SIDES
                    .iter()
                    .any(|&j| (bl[j] - f.bias.bl[j]).abs() > self.cfg.v_bl_wake)
            }) {
                return Ok(None);
            }
            let precharge = self.precharge(bl, step)?;
            let [_, _, l, r] = precharge.equations(self.precharge_q, rate)?;
            let mut border = [l, r];
            for j in SIDES {
                let g = rate * self.array.cap;
                border[j][2 + j] += g;
                border[j][4] += step.sink[j] + g * (bl[j] - self.bl[j]);
                for f in self.frozen.values() {
                    let n = f.rows.len() as f64;
                    border[j][2 + j] += n * (f.accepted.g[j] + rate * f.accepted.c[j]);
                    border[j][4] += n * f.accepted.load(j, bl, self.bl, rate);
                }
            }
            let mut residual = [border[0][4], border[1][4]];
            let mut defect = 0_f64;
            self.audit.active_cell_evaluations += self.active.len();
            for ((&row, a), t) in self.active.iter().zip(&mut trials) {
                let bias = Bias {
                    x: t.x,
                    bl,
                    wl: step.wl(row),
                };
                let m = &self.array.models[a.id];
                t.stamp =
                    bias.stamp::<true>(&m.mos, m.storage_cap, self.array.vdd, &mut self.tmp)?;
                let mut mat = t.stamp.equations(a.q, rate)?;
                // Check *uneliminated* KCL, including every BL contribution.
                for j in SIDES {
                    residual[j] += mat[2 + j][4];
                    defect = defect.max(mat[j][4].abs());
                }
                eliminate(&mut mat, 0)?;
                for j in SIDES {
                    t.back[j] = mat[j];
                    for p in 2..5 {
                        border[j][p] += mat[2 + j][p];
                    }
                }
            }
            finite(&residual)?;
            finite(border.as_flattened())?;
            defect = defect.max(residual[0].abs()).max(residual[1].abs());
            if defect <= self.cfg.wake_i_tol.min(1e-12) {
                let (defect, valid) = self.verify(bl, rate, residual, defect)?;
                if !valid || defect > self.cfg.wake_i_tol {
                    return Ok(None);
                }
                for f in self.frozen.values_mut() {
                    f.accepted = f.trial;
                }
                self.audit.max_accepted_kcl_defect = self.audit.max_accepted_kcl_defect.max(defect);
                self.audit.template_convolutions += self.frozen.len();
                let mut active = Vec::with_capacity(trials.len());
                for ((row, a), t) in std::mem::take(&mut self.active).into_iter().zip(trials) {
                    active.push((row, t.x));
                    let bias = Bias {
                        x: t.x,
                        bl,
                        wl: step.wl(row),
                    };
                    let quiet = SIDES.iter().all(|&j| {
                        (a.x[j] - t.x[j]).abs() < self.cfg.v_dormant_tol
                            && (t.stamp.i[j] + rate * (t.stamp.q[j] - a.q[j])).abs()
                                < self.cfg.i_dormant_tol
                    });
                    self.classify(a.id, bias, [row], &t.stamp, allow_sleep && quiet);
                }
                self.bl = bl;
                self.precharge_q = precharge.q;
                return Ok(Some(ArraySample {
                    bitlines: bl,
                    active,
                }));
            }
            eliminate(&mut border, 2)?;
            let delta = border.map(|row| row[4]);
            for j in SIDES {
                bl[j] -= delta[j];
                for t in &mut trials {
                    let b = t.back[j];
                    t.x[j] -= b[4] - b[2] * delta[0] - b[3] * delta[1];
                }
            }
            finite(&bl)?;
        }
        Err(error("array Newton did not converge within KCL budget"))
    }

    fn verify(
        &mut self,
        bl: Pair,
        rate: f64,
        mut residual: Pair,
        mut defect: f64,
    ) -> Result<(f64, bool)> {
        let mut valid = true;
        for (&(id, _), f) in &mut self.frozen {
            let model = &self.array.models[id];
            let s = Bias { bl, ..f.bias }.stamp::<false>(
                &model.mos,
                model.storage_cap,
                self.array.vdd,
                &mut self.tmp,
            )?;
            let kcl = s.kcl(f.accepted.q, rate);
            finite(&kcl)?;
            f.trial = Template::new(&s);
            valid &= s.off && SIDES.iter().all(|&j| kcl[j].abs() < self.cfg.i_dormant_tol);
            for j in SIDES {
                let err =
                    f.rows.len() as f64 * (kcl[j + 2] - f.accepted.load(j, bl, self.bl, rate));
                residual[j] += err;
                defect = defect.max(kcl[j].abs()).max(err.abs());
            }
        }
        finite(&residual)?;
        defect = defect.max(residual[0].abs()).max(residual[1].abs());
        self.audit.max_audit_kcl_defect = self.audit.max_audit_kcl_defect.max(defect);
        Ok((defect, valid))
    }
}

impl ArrayStep {
    fn wl(&self, row: usize) -> f64 {
        self.wordlines.get(&row).copied().unwrap_or_default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cell() -> Cell6T {
        let mos = std::array::from_fn(|i| {
            let kind = if i % 3 == 1 {
                MosType::Pmos
            } else {
                MosType::Nmos
            };
            Mos1::level1(kind, PINS[i])
        });
        Cell6T {
            mos,
            storage_cap: 2e-15,
        }
    }

    #[test]
    fn canonical_order_requires_matching_pins_and_parameters() -> Result<()> {
        let a = cell();
        let mut b = a.clone();
        b.mos.reverse();
        let mut c = a.clone();
        c.mos[2].w = c.mos[2].w.next_up();
        let make = |cells| DormancyArrayFx::new(1., 1e-14, a.mos[1].clone(), vec![cells]);
        let fx = make(vec![
            (a.clone(), false),
            (b, false),
            (a.clone(), true),
            (c, false),
        ])?;
        assert_eq!(fx.models.len(), 2);
        let mut bad = a.clone();
        bad.mos[2].terminals[2] = BLB;
        assert!(make(vec![(bad, false)]).is_err());
        Ok(())
    }

    #[test]
    fn template_audit_matches_full_stamp() -> Result<()> {
        let mut latch = cell();
        for m in &mut latch.mos {
            let [d, g, s, b] = m.terminals;
            *m = Mos1::new(m.kind, d, g, s, b);
            m.gamma = 0.3;
        }
        latch.mos[2].terminals.swap(0, 2);
        let mut tmp = LocalStamp::default();
        for wl in [0., 1.] {
            let bias = Bias {
                x: [0.01, 0.99],
                bl: [0.91, 0.93],
                wl,
            };
            let full = bias.stamp::<true>(&latch.mos, latch.storage_cap, 1., &mut tmp)?;
            let audit = bias.stamp::<false>(&latch.mos, latch.storage_cap, 1., &mut tmp)?;
            assert_eq!(audit.i, full.i);
            assert_eq!(audit.q, full.q);
            assert_eq!(audit.off, full.off);
            assert_eq!(audit.g[2..], full.g[2..]);
            assert_eq!(audit.c[2..], full.c[2..]);
        }
        Ok(())
    }

    #[test]
    fn pivot_and_singular_blocks() -> Result<()> {
        let mut rows = [[0., 2., 0., 0., -4.], [1., 3., 0., 0., -3.]];
        eliminate(&mut rows, 0)?;
        assert_eq!([rows[0][4], rows[1][4]], [3., -2.]);
        assert!(eliminate(&mut [rows[1]; 2], 0).is_err());
        Ok(())
    }
}
