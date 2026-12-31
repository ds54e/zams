//! Compiled, backward-Euler device stamps for a fixed topology.
//!
//! Voltages include every node, including any fixed rails. The two evaluators
//! overwrite the device contribution F = I(v) + (Q(v) - Q(v_prev))/h, positive
//! into each terminal. The Newton correction solves J dx = -F. Add linear
//! loads and impose boundary conditions after assembly.
//!
//! The reduced models use SI units. The MOS channel follows MOS1, with an
//! insulated gate and three fixed gate capacitors. Diodes have a series
//! resistance in the conduction branch and a lumped shunt capacitance.
//! Output lanes are all MOS instances followed by all diodes in input order.

use super::MosType;
use crate::{detmath, error, linear::all_finite, sparse_lu::CscPattern, Result};

const TILE: usize = 256;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EvalMode {
    ResidualOnly,
    ResidualAndJacobian,
}

/// One enhancement-mode MOS. Beta includes W/L, threshold is polarity
/// normalized and the three capacitances are per copy.
#[derive(Clone, Copy, Debug)]
pub struct MosInstance {
    /// Drain, gate, source, bulk. Tied terminals are allowed.
    pub pins: [usize; 4],
    pub kind: MosType,
    pub beta: f64,
    pub vth: f64,
    pub lambda: f64,
    pub gamma: f64,
    pub phi: f64,
    pub cgs: f64,
    pub cgd: f64,
    pub cgb: f64,
    pub m_scale: f64,
}

/// One Shockley diode. inv_nvt is 1/(ideality factor * thermal voltage).
#[derive(Clone, Copy, Debug)]
pub struct DiodeInstance {
    /// Anode, cathode.
    pub pins: [usize; 2],
    pub is: f64,
    pub inv_nvt: f64,
    pub rs: f64,
    pub cj0: f64,
    pub m_scale: f64,
}

// Reserve once per column. Forming equal-length views before a device
// loop lets the compiler hoist column bounds checks out of the hot path.
macro_rules! model_columns {
    ($name:ident { $($field:ident),+ }) => {
        struct $name<T = Vec<f64>> {
            $($field: T),+
        }

        impl $name {
            fn with_capacity(n: usize) -> Self {
                Self { $($field: Vec::with_capacity(n)),+ }
            }

            #[inline(always)]
            fn prefix(&self, n: usize) -> $name<&[f64]> {
                $name { $($field: &self.$field[..n]),+ }
            }
        }
    };
}

model_columns! {
    MosColumns {
        d_idx, g_idx, s_idx, b_idx, sign, beta, vth, lambda,
        gamma, phi, root, cgs, cgd, cgb
    }
}
model_columns! { DiodeColumns { a_idx, c_idx, is, inv_nvt, rs, cj0, k } }

// Keep one flat allocation per output across tile and worker boundaries.
// Splitting the mutable slices gives each worker exclusive lanes in every
// column without splitting the underlying allocation.
macro_rules! output_columns {
    ($(#[$meta:meta])* $name:ident { $($field:ident),+ }) => {
        $(#[$meta])*
        #[derive(Debug, Default, Clone, Copy)]
        pub struct $name<T = Vec<f64>> {
            $(pub $field: T),+
        }

        impl $name<Vec<f64>> {
            fn zeros(len: usize) -> Self {
                Self { $($field: vec![0.; len]),+ }
            }

            #[inline(always)]
            fn lane(&self, i: usize) -> $name<f64> {
                $name { $($field: self.$field[i]),+ }
            }

            #[inline(always)]
            fn slices(&mut self, n: usize) -> $name<&mut [f64]> {
                $name { $($field: &mut self.$field[..n]),+ }
            }
        }

        impl<'a> $name<&'a mut [f64]> {
            fn take(&mut self, n: usize) -> Self {
                Self { $($field: self.$field.split_off_mut(..n).unwrap()),+ }
            }

            #[inline(always)]
            fn write(&mut self, i: usize, lane: $name<f64>) {
                $(self.$field[i] = lane.$field;)+
            }
        }
    };
}

output_columns! {
    /// Physical terminal currents and charges. A diode uses ids and qd for
    /// the anode, qs for the cathode. An insulated gate has igs = 0.
    TerminalValues { ids, igs, qd, qg, qs, qb }
}
output_columns! {
    /// Derivatives in physical pin order, also for inverse operation.
    /// gm, gds and gmbs differentiate ids by gate, drain and bulk voltage.
    /// cxy = dQx/dVy. A diode uses gds and cdd for its anode derivatives.
    Partials { gm, gds, gmbs, cgg, cgd, cdg, cdd }
}

// In local row order D,G,S,B and A,C. Bulk only couples to G and B.
fn mos_entries([d, g, s, b]: [usize; 4]) -> [(usize, usize); 14] {
    [
        (d, d),
        (d, g),
        (d, s),
        (d, b),
        (g, d),
        (g, g),
        (g, s),
        (g, b),
        (s, d),
        (s, g),
        (s, s),
        (s, b),
        (b, g),
        (b, b),
    ]
}

fn diode_entries([a, c]: [usize; 2]) -> [(usize, usize); 4] {
    [(a, a), (a, c), (c, a), (c, c)]
}

struct Models {
    mos: MosColumns,
    diodes: DiodeColumns,
    m_scale: Vec<f64>,
}

/// Validated device columns, reusable outputs and immutable CSC scatter plan.
pub struct SoaDeviceBank {
    models: Models,
    pattern: CscPattern,
    mos_slots: Vec<[usize; 14]>,
    diode_slots: Vec<[usize; 4]>,
    terminals: TerminalValues,
    partials: Partials,
    threads: usize,
    last_mode: Option<EvalMode>,
}

fn positive(xs: &[f64]) -> bool {
    xs.iter().all(|&x| x.is_finite() && x > 0.)
}

fn nonnegative(xs: &[f64]) -> bool {
    xs.iter().all(|&x| x.is_finite() && x >= 0.)
}

impl SoaDeviceBank {
    /// Compile once. The channel coefficient, normalized threshold, surface
    /// potential, saturation current, inverse thermal voltage and multiplicity
    /// must be positive. Parasitics and body/modulation coefficients may be zero.
    pub fn new(nodes: usize, mos: &[MosInstance], diodes: &[DiodeInstance]) -> Result<Self> {
        // Every integer pin must survive storage in a binary64 column exactly.
        if nodes == 0 || nodes as u128 > 1u128 << 53 {
            return Err(error("invalid SoA node count"));
        }
        let mut m = MosColumns::with_capacity(mos.len());
        let mut d = DiodeColumns::with_capacity(diodes.len());
        let len = mos.len() + diodes.len();
        let mut m_scale = Vec::with_capacity(len);
        let mut entries = Vec::with_capacity(14 * mos.len() + 4 * diodes.len());
        for (i, p) in mos.iter().enumerate() {
            let beta = p.beta * p.m_scale;
            let [cgs, cgd, cgb] = [p.cgs, p.cgd, p.cgb].map(|c| c * p.m_scale);
            if p.pins.iter().any(|&j| j >= nodes)
                || !positive(&[p.m_scale, beta, p.vth, p.phi])
                || !nonnegative(&[p.lambda, p.gamma, p.cgs, p.cgd, p.cgb, cgs + cgd + cgb])
            {
                return Err(error(format!("invalid SoA MOS instance {i}")));
            }
            let [drain, gate, source, bulk] = p.pins.map(|x| x as f64);
            m.d_idx.push(drain);
            m.g_idx.push(gate);
            m.s_idx.push(source);
            m.b_idx.push(bulk);
            m.sign.push(if p.kind == MosType::Nmos { 1. } else { -1. });
            m.beta.push(beta);
            m.vth.push(p.vth);
            m.lambda.push(p.lambda);
            m.gamma.push(p.gamma);
            m.phi.push(p.phi);
            m.root.push(detmath::sqrt(p.phi));
            m.cgs.push(cgs);
            m.cgd.push(cgd);
            m.cgb.push(cgb);
            m_scale.push(p.m_scale);
            entries.extend(mos_entries(p.pins).map(|(r, c)| (r, c, 0.)));
        }
        for (i, p) in diodes.iter().enumerate() {
            let is = p.is * p.m_scale;
            let rs = p.rs / p.m_scale;
            let cj0 = p.cj0 * p.m_scale;
            let k = rs * is * p.inv_nvt;
            if p.pins.iter().any(|&j| j >= nodes)
                || !positive(&[p.m_scale, is, p.inv_nvt])
                || !nonnegative(&[p.rs, p.cj0, rs, cj0, k])
                || (p.rs > 0. && k == 0.)
            {
                return Err(error(format!("invalid SoA diode instance {i}")));
            }
            d.a_idx.push(p.pins[0] as f64);
            d.c_idx.push(p.pins[1] as f64);
            d.is.push(is);
            d.inv_nvt.push(p.inv_nvt);
            d.rs.push(rs);
            d.cj0.push(cj0);
            d.k.push(k);
            m_scale.push(p.m_scale);
            entries.extend(diode_entries(p.pins).map(|(r, c)| (r, c, 0.)));
        }
        let (pattern, _) = CscPattern::try_from_triplets::<false>(nodes, &entries)?;
        // All coordinates were inserted above. Tied pins and shared rails
        // intentionally bind multiple local entries to the same slot.
        let slot = |(r, c): (usize, usize)| {
            let start = pattern.col_ptr[c];
            let column = &pattern.row_idx[start..pattern.col_ptr[c + 1]];
            start + column.binary_search(&r).unwrap()
        };
        let mos_slots = mos.iter().map(|p| mos_entries(p.pins).map(slot)).collect();
        let diode_slots = diodes
            .iter()
            .map(|p| diode_entries(p.pins).map(slot))
            .collect();
        Ok(Self {
            models: Models {
                mos: m,
                diodes: d,
                m_scale,
            },
            pattern,
            mos_slots,
            diode_slots,
            terminals: TerminalValues::zeros(len),
            partials: Partials::zeros(len),
            threads: 1,
            last_mode: None,
        })
    }

    /// The caller supplies one value per row index of this CSC pattern.
    pub fn pattern(&self) -> &CscPattern {
        &self.pattern
    }

    /// Parallel copies per output lane, already folded into the model columns.
    pub fn multipliers(&self) -> &[f64] {
        &self.models.m_scale
    }

    /// Set the worker budget. Small banks use at most one worker per tile.
    pub fn set_threads(&mut self, threads: usize) -> Result<()> {
        if !(1..=256).contains(&threads) {
            return Err(error("SoA evaluation requires 1..=256 workers"));
        }
        self.threads = threads;
        Ok(())
    }

    /// None before evaluation or after a failed evaluation.
    pub fn last_mode(&self) -> Option<EvalMode> {
        self.last_mode
    }

    pub fn terminals(&self) -> Option<&TerminalValues> {
        self.last_mode.map(|_| &self.terminals)
    }

    /// Never expose stale derivatives after a residual-only evaluation.
    pub fn partials(&self) -> Option<&Partials> {
        (self.last_mode == Some(EvalMode::ResidualAndJacobian)).then_some(&self.partials)
    }
}

// Validation guarantees exact nonnegative integers below 2^53. Convert
// through the signed range so a gather needs no u64 high-bit correction.
#[inline(always)]
fn pin(x: f64) -> usize {
    x as i64 as usize
}

#[inline(always)]
fn gather(v: &[f64], [d, g, s, b]: [usize; 4]) -> [f64; 4] {
    [v[d], v[g], v[s], v[b]]
}

impl MosColumns<&[f64]> {
    #[inline(always)]
    fn pins(&self, i: usize) -> [usize; 4] {
        [
            pin(self.d_idx[i]),
            pin(self.g_idx[i]),
            pin(self.s_idx[i]),
            pin(self.b_idx[i]),
        ]
    }

    #[inline(always)]
    fn caps(&self, i: usize) -> [f64; 3] {
        [self.cgs[i], self.cgd[i], self.cgb[i]]
    }
}

impl DiodeColumns<&[f64]> {
    #[inline(always)]
    fn pins(&self, i: usize) -> [usize; 2] {
        [pin(self.a_idx[i]), pin(self.c_idx[i])]
    }
}

#[inline(always)]
fn charges([d, g, s, b]: [f64; 4], [cgs, cgd, cgb]: [f64; 3]) -> [f64; 4] {
    let qd = cgd * (d - g);
    let qs = cgs * (s - g);
    let qb = cgb * (b - g);
    [qd, -(qd + qs + qb), qs, qb]
}

#[derive(Clone, Copy)]
struct Channel {
    sign: f64,
    beta: f64,
    vth: f64,
    lambda: f64,
    gamma: f64,
    phi: f64,
    root: f64,
}

impl Channel {
    #[inline(always)]
    fn eval<const JAC: bool>(
        self,
        x: [f64; 4],
        caps: [f64; 3],
    ) -> (TerminalValues<f64>, Option<Partials<f64>>) {
        let [d, g, s, b] = x;
        let reverse = self.sign * (d - s) < 0.;
        let source = if reverse { d } else { s };
        let vds = (d - s).abs();
        let vbs = self.sign * (b - source);
        // Continue the MOS1 square root along its tangent under forward bias.
        let body = if vbs <= 0. {
            detmath::sqrt(self.phi - vbs)
        } else {
            (self.root - 0.5 * vbs / self.root).max(0.)
        };
        let threshold = self.vth + self.gamma * (body - self.root);
        let u = self.sign * (g - source) - threshold;
        let drop = vds.min(u.max(0.));
        let modulation = 1. + self.lambda * vds;
        let channel = self.beta * drop * (u - 0.5 * drop);
        let direction = if reverse { -self.sign } else { self.sign };
        let ids = direction * channel * modulation;
        let [qd, qg, qs, qb] = charges(x, caps);
        let values = TerminalValues {
            ids,
            igs: 0.,
            qd,
            qg,
            qs,
            qb,
        };
        let partials = JAC.then(|| {
            let gm = self.beta * modulation * drop;
            let gd = self.beta * modulation * (u - drop).max(0.) + self.lambda * channel;
            let gb = if body == 0. {
                0.
            } else {
                gm * self.gamma * 0.5 / if vbs <= 0. { body } else { self.root }
            };
            // In inverse mode the physical drain is the internal source.
            let (gm, gds, gmbs) = if reverse {
                (-gm, gd + gm + gb, -gb)
            } else {
                (gm, gd, gb)
            };
            let [cgs, cgd, cgb] = caps;
            Partials {
                gm,
                gds,
                gmbs,
                cgg: cgs + cgd + cgb,
                cgd: -cgd,
                cdg: -cgd,
                cdd: cgd,
            }
        });
        (values, partials)
    }
}

// Solve z + k*expm1(z) = u for the normalized junction voltage, where
// k = Rs*Is/(nVt). The monotone bracket and secant steps need only values.
// In particular no diode conductance is evaluated during a residual pass.
fn junction(u: f64, k: f64) -> Result<(f64, f64)> {
    if !u.is_finite() {
        return Err(error("nonfinite SoA diode voltage"));
    }
    if k == 0. || u == 0. {
        return Ok((u, detmath::expm1(u)));
    }
    let mut z = if u > 0. {
        u.min(detmath::log1p(u / k))
    } else {
        u
    };
    let (mut lo, mut hi) = (z.min(0.), z.max(0.));
    let (mut prev, mut f_prev) = (0., -u);
    let tolerance = 4. * f64::EPSILON * u.abs();
    for _ in 0..80 {
        let em1 = detmath::expm1(z);
        let f = (z - u) + k * em1;
        if f.abs() <= tolerance {
            return Ok((z, em1));
        }
        if f > 0. {
            hi = z;
        } else {
            lo = z;
        }
        let next = z - f * ((z - prev) / (f - f_prev));
        // At high injection rounding z can change expm1(z) by several ulps.
        // If the secant stalls or the bracket has no interior float, still
        // require the series equation to hold to that rounding accuracy.
        if (next == z || lo.next_up() >= hi)
            && f.is_finite()
            && f.abs() <= tolerance * z.abs().max(1.)
        {
            return Ok((z, em1));
        }
        (prev, f_prev) = (z, f);
        z = if lo < next && next < hi {
            next
        } else {
            lo + 0.5 * (hi - lo)
        };
    }
    Err(error("SoA diode series solve did not converge"))
}

#[inline(always)]
fn diode<const JAC: bool>(
    v: f64,
    is: f64,
    inv_nvt: f64,
    rs: f64,
    cj0: f64,
    k: f64,
) -> Result<(TerminalValues<f64>, Option<Partials<f64>>)> {
    let (z, em1) = junction(v * inv_nvt, k)?;
    let qd = cj0 * v;
    let values = TerminalValues {
        ids: is * em1,
        qd,
        qs: -qd,
        ..Default::default()
    };
    let partials = JAC.then(|| {
        let g = is * detmath::exp(z) * inv_nvt;
        Partials {
            gds: g / (1. + rs * g),
            cdd: cj0,
            ..Default::default()
        }
    });
    Ok((values, partials))
}

// The same reduction is used inline on one thread and after parallel
// evaluation. Neither path regroups contributions to tied pins.
struct Assembly<'a> {
    prev: &'a [f64],
    inv_h: f64,
    rhs: &'a mut [f64],
    jac: &'a mut [f64],
    mos_slots: &'a [[usize; 14]],
    diode_slots: &'a [[usize; 4]],
}

impl Assembly<'_> {
    #[inline(always)]
    fn mos(
        &mut self,
        i: usize,
        pins: [usize; 4],
        caps: [f64; 3],
        y: TerminalValues<f64>,
        j: Option<Partials<f64>>,
    ) {
        let old = charges(gather(self.prev, pins), caps);
        scatter(self.rhs, pins, mos_residual(y, old, self.inv_h));
        if let Some(j) = j {
            scatter(
                self.jac,
                self.mos_slots[i],
                mos_jacobian(j, caps, self.inv_h),
            );
        }
    }

    #[inline(always)]
    fn diode(
        &mut self,
        i: usize,
        [a, c]: [usize; 2],
        cj0: f64,
        y: TerminalValues<f64>,
        j: Option<Partials<f64>>,
    ) {
        let old = cj0 * (self.prev[a] - self.prev[c]);
        let f = y.ids + (y.qd - old) * self.inv_h;
        scatter(self.rhs, [a, c], [f, -f]);
        if let Some(j) = j {
            let g = j.gds + j.cdd * self.inv_h;
            scatter(self.jac, self.diode_slots[i], [g, -g, -g, g]);
        }
    }
}

impl Models {
    #[inline(always)]
    fn fill<const JAC: bool>(
        &self,
        start: usize,
        v: &[f64],
        mut values: TerminalValues<&mut [f64]>,
        mut partials: Option<Partials<&mut [f64]>>,
        mut direct: Option<&mut Assembly<'_>>,
    ) -> Result<()> {
        let end = start + values.ids.len();
        let split = self.mos.beta.len();
        let m = self.mos.prefix(end.min(split));
        let d = self.diodes.prefix(end.saturating_sub(split));
        for i in start..end.min(split) {
            let channel = Channel {
                sign: m.sign[i],
                beta: m.beta[i],
                vth: m.vth[i],
                lambda: m.lambda[i],
                gamma: m.gamma[i],
                phi: m.phi[i],
                root: m.root[i],
            };
            let pins = m.pins(i);
            let caps = m.caps(i);
            let (y, j) = channel.eval::<JAC>(gather(v, pins), caps);
            if let Some(out) = &mut direct {
                out.mos(i, pins, caps, y, j);
            }
            values.write(i - start, y);
            if let Some(j) = j {
                partials.as_mut().unwrap().write(i - start, j);
            }
        }
        for i in start.max(split)..end {
            let k = i - split;
            let [a, c] = d.pins(k);
            let (y, j) = diode::<JAC>(
                v[a] - v[c],
                d.is[k],
                d.inv_nvt[k],
                d.rs[k],
                d.cj0[k],
                d.k[k],
            )?;
            if let Some(out) = &mut direct {
                out.diode(k, [a, c], d.cj0[k], y, j);
            }
            values.write(i - start, y);
            if let Some(j) = j {
                partials.as_mut().unwrap().write(i - start, j);
            }
        }
        Ok(())
    }

    fn run<const JAC: bool>(
        &self,
        v: &[f64],
        threads: usize,
        terminals: &mut TerminalValues,
        derivatives: &mut Partials,
        out: &mut Assembly<'_>,
    ) -> Result<()> {
        let len = self.m_scale.len();
        let mut values = terminals.slices(len);
        let mut partials = JAC.then(|| derivatives.slices(len));
        let tiles = len.div_ceil(TILE);
        let workers = threads.min(tiles);
        if workers <= 1 {
            // Scatter while pins, coefficients and values are still live.
            return self.fill::<JAC>(0, v, values, partials, Some(out));
        }

        // Divide whole tiles as evenly as possible. Run the final range on
        // the calling thread. There is no shared numerical accumulator.
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(workers - 1);
            let mut start = 0;
            for worker in 0..workers - 1 {
                let n = (tiles / workers + usize::from(worker < tiles % workers)) * TILE;
                let dst = values.take(n);
                let jac = partials.as_mut().map(|j| j.take(n));
                let handle = std::thread::Builder::new()
                    .spawn_scoped(scope, move || self.fill::<JAC>(start, v, dst, jac, None))
                    .map_err(|e| error(format!("cannot start SoA worker: {e}")))?;
                handles.push(handle);
                start += n;
            }
            let tail = self.fill::<JAC>(start, v, values, partials, None);
            for handle in handles {
                handle.join().map_err(|_| error("SoA worker panicked"))??;
            }
            tail
        })?;

        // Walk tiles in ascending order, independent of the worker count.
        let split = self.mos.beta.len();
        let m = self.mos.prefix(split);
        let d = self.diodes.prefix(len - split);
        let lane = |i| JAC.then(|| derivatives.lane(i));
        for start in (0..len).step_by(TILE) {
            let end = (start + TILE).min(len);
            for i in start..end.min(split) {
                out.mos(i, m.pins(i), m.caps(i), terminals.lane(i), lane(i));
            }
            for i in start.max(split)..end {
                let k = i - split;
                out.diode(k, d.pins(k), d.cj0[k], terminals.lane(i), lane(i));
            }
        }
        Ok(())
    }
}

impl SoaDeviceBank {
    fn evaluate<const JAC: bool>(
        &mut self,
        v: &[f64],
        prev: &[f64],
        h: f64,
        rhs: &mut [f64],
        jac: &mut [f64],
    ) -> Result<()> {
        self.last_mode = None;
        let n = self.pattern.n;
        if v.len() != n
            || prev.len() != n
            || rhs.len() != n
            || (JAC && jac.len() != self.pattern.row_idx.len())
            || !positive(&[h, h.recip()])
            || !all_finite(v)
            || !all_finite(prev)
        {
            return Err(error(
                "invalid SoA evaluation dimensions, voltage or timestep",
            ));
        }
        rhs.fill(0.);
        if JAC {
            jac.fill(0.);
        }
        let mut out = Assembly {
            prev,
            inv_h: h.recip(),
            rhs,
            jac,
            mos_slots: &self.mos_slots,
            diode_slots: &self.diode_slots,
        };
        self.models.run::<JAC>(
            v,
            self.threads,
            &mut self.terminals,
            &mut self.partials,
            &mut out,
        )?;
        if !all_finite(rhs) || (JAC && !all_finite(jac)) {
            return Err(error("nonfinite SoA device stamp"));
        }
        self.last_mode = Some(if JAC {
            EvalMode::ResidualAndJacobian
        } else {
            EvalMode::ResidualOnly
        });
        Ok(())
    }
}

#[inline(always)]
fn scatter<const N: usize>(out: &mut [f64], slots: [usize; N], values: [f64; N]) {
    for (slot, value) in slots.into_iter().zip(values) {
        out[slot] += value;
    }
}

#[inline(always)]
fn mos_residual(y: TerminalValues<f64>, old: [f64; 4], inv_h: f64) -> [f64; 4] {
    [
        y.ids + (y.qd - old[0]) * inv_h,
        y.igs + (y.qg - old[1]) * inv_h,
        -y.ids - y.igs + (y.qs - old[2]) * inv_h,
        (y.qb - old[3]) * inv_h,
    ]
}

#[inline(always)]
fn mos_jacobian(j: Partials<f64>, [cgs, _, cgb]: [f64; 3], inv_h: f64) -> [f64; 14] {
    let gs = -(j.gds + j.gm + j.gmbs);
    let gs_cap = cgs * inv_h;
    let gb_cap = cgb * inv_h;
    [
        j.gds + j.cdd * inv_h,
        j.gm + j.cdg * inv_h,
        gs,
        j.gmbs,
        j.cgd * inv_h,
        j.cgg * inv_h,
        -gs_cap,
        -gb_cap,
        -j.gds,
        -j.gm - gs_cap,
        -gs + gs_cap,
        -j.gmbs,
        -gb_cap,
        gb_cap,
    ]
}

/// Overwrite the node residual without reading or writing any derivatives or
/// matrix slots. Output buffers are unspecified on evaluation failure.
pub fn eval_residual_only(
    bank: &mut SoaDeviceBank,
    v: &[f64],
    v_prev: &[f64],
    h: f64,
    rhs_out: &mut [f64],
) -> Result<()> {
    bank.evaluate::<false>(v, v_prev, h, rhs_out, &mut [])
}

/// Overwrite the same residual and its exact voltage Jacobian in
/// [`SoaDeviceBank::pattern`] order. Outputs are unspecified on failure.
pub fn eval_residual_and_jacobian(
    bank: &mut SoaDeviceBank,
    v: &[f64],
    v_prev: &[f64],
    h: f64,
    rhs_out: &mut [f64],
    jac_out: &mut [f64],
) -> Result<()> {
    bank.evaluate::<true>(v, v_prev, h, rhs_out, jac_out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse_lu::{same_stamp, HelixLu};
    use std::{hint::black_box, time::Instant};

    fn mos(pins: [usize; 4], kind: MosType) -> MosInstance {
        MosInstance {
            pins,
            kind,
            beta: 1.6e-3,
            vth: 0.37,
            lambda: 0.08,
            gamma: 0.35,
            phi: 0.63,
            cgs: 24e-15,
            cgd: 7e-15,
            cgb: 3e-15,
            m_scale: 1.75,
        }
    }

    fn junction_device(pins: [usize; 2]) -> DiodeInstance {
        DiodeInstance {
            pins,
            is: 2e-14,
            inv_nvt: 32.,
            rs: 80.,
            cj0: 40e-15,
            m_scale: 1.5,
        }
    }

    #[test]
    fn rejects_bad_indices_parameters_and_evaluation_inputs() -> Result<()> {
        let m = mos([0, 1, 2, 3], MosType::Nmos);
        let d = junction_device([1, 3]);
        let bad_mos = |m| assert!(SoaDeviceBank::new(4, &[m], &[]).is_err());
        let bad_diode = |d| assert!(SoaDeviceBank::new(4, &[], &[d]).is_err());
        assert!(SoaDeviceBank::new(usize::MAX, &[], &[]).is_err());
        assert!(SoaDeviceBank::new(0, &[], &[]).is_err());
        for i in 0..4 {
            let mut invalid = m;
            invalid.pins[i] = 4;
            bad_mos(invalid);
        }
        for i in 0..2 {
            let mut invalid = d;
            invalid.pins[i] = usize::MAX;
            bad_diode(invalid);
        }
        for x in [f64::NAN, f64::INFINITY, -1., 0.] {
            bad_mos(MosInstance { beta: x, ..m });
            bad_mos(MosInstance { vth: x, ..m });
            bad_mos(MosInstance { phi: x, ..m });
            bad_mos(MosInstance { m_scale: x, ..m });
            bad_diode(DiodeInstance { is: x, ..d });
            bad_diode(DiodeInstance { inv_nvt: x, ..d });
            bad_diode(DiodeInstance { m_scale: x, ..d });
            if x != 0. {
                bad_mos(MosInstance { gamma: x, ..m });
                bad_mos(MosInstance { lambda: x, ..m });
                bad_mos(MosInstance { cgs: x, ..m });
                bad_mos(MosInstance { cgd: x, ..m });
                bad_mos(MosInstance { cgb: x, ..m });
                bad_diode(DiodeInstance { rs: x, ..d });
                bad_diode(DiodeInstance { cj0: x, ..d });
            }
        }
        bad_mos(MosInstance {
            beta: f64::MAX,
            ..m
        });
        bad_mos(MosInstance { cgd: f64::MAX, ..m });
        bad_diode(DiodeInstance { is: f64::MAX, ..d });
        let mut bank = SoaDeviceBank::new(4, &[m], &[d])?;
        assert!(bank.set_threads(0).is_err());
        assert!(bank.set_threads(257).is_err());
        let v = [0.; 4];
        let mut rhs = [1.; 4];
        for h in [0., -1., f64::NAN, f64::INFINITY, f64::from_bits(1)] {
            assert!(eval_residual_only(&mut bank, &v, &v, h, &mut rhs).is_err());
        }
        for invalid in [&v[..3], &[f64::NAN; 4], &[f64::INFINITY; 4]] {
            assert!(eval_residual_only(&mut bank, invalid, &v, 1., &mut rhs).is_err());
            assert!(eval_residual_only(&mut bank, &v, invalid, 1., &mut rhs).is_err());
        }
        assert!(eval_residual_only(&mut bank, &v, &v, 1., &mut rhs[..3]).is_err());
        assert!(eval_residual_and_jacobian(&mut bank, &v, &v, 1., &mut rhs, &mut []).is_err());
        assert_eq!(rhs, [1.; 4]);
        assert!(bank.terminals().is_none());
        Ok(())
    }

    fn relative(analytical: f64, numerical: f64) -> f64 {
        if analytical == numerical {
            return 0.;
        }
        let rel = ((analytical - numerical) / numerical).abs();
        assert!(
            rel <= 1e-8,
            "analytical {analytical:e}, FD {numerical:e}, relative {rel:e}"
        );
        rel
    }

    fn check_bias<const N: usize>(
        bank: &mut SoaDeviceBank,
        v: [f64; N],
        prev: [f64; N],
    ) -> Result<f64> {
        let h = 2e-10;
        let mut rhs = [f64::NAN; N];
        let mut jac = vec![f64::NAN; bank.pattern().row_idx.len()];
        eval_residual_and_jacobian(bank, &v, &prev, h, &mut rhs, &mut jac)?;
        let y = bank.terminals().unwrap().lane(0);
        let j = bank.partials().unwrap().lane(0);
        let mut residual = [f64::NAN; N];
        eval_residual_only(bank, &v, &prev, h, &mut residual)?;
        assert!(same_stamp(&residual, &rhs));
        assert!(bank.partials().is_none());
        let scale = rhs.iter().map(|x| x.abs()).sum::<f64>();
        assert!(rhs.iter().sum::<f64>().abs() <= 4. * f64::EPSILON * scale);
        let new = bank.terminals().unwrap().lane(0);
        assert!(same_stamp(
            &[y.ids, y.igs, y.qd, y.qg, y.qs, y.qb],
            &[new.ids, new.igs, new.qd, new.qg, new.qs, new.qb]
        ));

        let mut worst = 0_f64;
        for col in 0..N {
            let mut sample = |delta| -> Result<_> {
                let mut trial = v;
                trial[col] += delta;
                let mut f = [0.; N];
                eval_residual_only(bank, &trial, &prev, h, &mut f)?;
                Ok((f, bank.terminals().unwrap().lane(0)))
            };
            let step = 2e-6;
            let (plus, yp) = sample(step)?;
            let (minus, ym) = sample(-step)?;
            let fd = |a, b| (a - b) / (2. * step);
            // Check every row, including zeros omitted by the sparse pattern.
            let p = bank.pattern();
            let mut column = [0.; N];
            for slot in p.col_ptr[col]..p.col_ptr[col + 1] {
                column[p.row_idx[slot]] = jac[slot];
            }
            for row in 0..N {
                worst = worst.max(relative(column[row], fd(plus[row], minus[row])));
            }
            // Also check each uncombined derivative independently of h.
            let mut check = |x, a, b| worst = worst.max(relative(x, fd(a, b)));
            if col == 0 {
                check(j.gds, yp.ids, ym.ids);
                check(j.cdd, yp.qd, ym.qd);
                check(j.cgd, yp.qg, ym.qg);
            } else if col == 1 && N == 4 {
                check(j.gm, yp.ids, ym.ids);
                check(j.cdg, yp.qd, ym.qd);
                check(j.cgg, yp.qg, ym.qg);
            } else if col == 3 {
                check(j.gmbs, yp.ids, ym.ids);
            }
        }
        // None of the perturbed residual evaluations may touch the tangents.
        let after = bank.partials.lane(0);
        assert!(same_stamp(
            &[j.gm, j.gds, j.gmbs, j.cgg, j.cgd, j.cdg, j.cdd],
            &[after.gm, after.gds, after.gmbs, after.cgg, after.cgd, after.cdg, after.cdd]
        ));
        Ok(worst)
    }

    #[test]
    fn analytical_partials_and_csc_match_residual_central_differences() -> Result<()> {
        let mut worst = 0_f64;
        for kind in [MosType::Nmos, MosType::Pmos] {
            let mut bank = SoaDeviceBank::new(4, &[mos([0, 1, 2, 3], kind)], &[])?;
            for v in [
                [0.71, 0.22, 0.05, -0.12], // cutoff
                [0.20, 0.94, 0.04, -0.11], // triode
                [0.99, 0.83, 0.08, -0.20], // saturation
                [0.05, 0.91, 0.28, -0.04], // inverse triode
                [0.07, 0.77, 0.88, 0.15],  // inverse saturation, forward body bias
            ] {
                let x = v.map(|a| if kind == MosType::Nmos { a } else { 1. - a });
                worst = worst.max(check_bias(&mut bank, x, [0.28, 0.36, 0.1, 0.])?);
            }
        }
        for rs in [0., 80.] {
            let d = DiodeInstance {
                rs,
                ..junction_device([0, 1])
            };
            let mut bank = SoaDeviceBank::new(2, &[], &[d])?;
            for v in [-0.08, 0., 0.55, 0.84] {
                worst = worst.max(check_bias(&mut bank, [v, 0.], [0.18, 0.01])?);
                eval_residual_only(&mut bank, &[v, 0.], &[0.; 2], 2e-10, &mut [0.; 2])?;
                let y = bank.terminals().unwrap().lane(0);
                let vj = v - y.ids * rs / d.m_scale;
                relative(y.ids, d.m_scale * d.is * (vj * d.inv_nvt).exp_m1());
            }
        }
        println!("SoA maximum relative central difference error {worst:.4e}");
        Ok(())
    }

    #[test]
    fn series_diode_handles_adjacent_bracket_endpoints() -> Result<()> {
        // In particular u = 83.75, k = 1e-18 can exhaust the bracket
        // with neither endpoint meeting a four-epsilon residual bound.
        let mut worst = 0_f64;
        for k in [
            0., 1e-18, 1e-15, 1e-12, 1e-11, 1e-9, 1e-7, 1e-5, 1e-3, 1e-2, 0.5, 1., 10., 1e2, 1e3,
            1e6,
        ] {
            for step in -5000..=11000 {
                let u = f64::from(step) / 100.;
                let (z, em1) = junction(u, k)?;
                let defect = ((z - u) + k * em1).abs();
                assert!(defect <= 5e-14 * u.abs(), "u={u}, k={k}, error {defect:e}");
                if u != 0. {
                    worst = worst.max(defect / u.abs());
                }
            }
        }
        println!("SoA maximum relative series equation defect {worst:.4e}");
        Ok(())
    }

    #[test]
    fn tied_pins_and_history_match_scalar_mos1() -> Result<()> {
        use crate::{DeviceEval, EvalPoint, LocalStamp, Mos1, Node};

        let pins = [2, 1, 0, 0];
        let p = mos(pins, MosType::Nmos);
        let mut scalar = Mos1::level1(p.kind, pins.map(Node));
        scalar.kp = p.beta;
        scalar.gamma = p.gamma;
        scalar.phi = p.phi;
        scalar.lambda = p.lambda;
        scalar.vth = p.vth;
        scalar.cgdo = p.cgd / scalar.w;
        scalar.cgso = p.cgs / scalar.w;
        scalar.cgbo = p.cgb / scalar.l;
        scalar.multiplier = p.m_scale;
        scalar.isat = 0.;
        scalar.gmin = 0.;
        let stamp = |v: &[f64; 3]| {
            let mut s = LocalStamp::default();
            let point = EvalPoint {
                x: &pins.map(|i| v[i]),
                time: 0.,
                init_lim: false,
                enable_lim: false,
                tran: true,
            };
            scalar.evaluate(&point, &mut s);
            s
        };
        let (prev, v, h) = ([0., 0.21, 0.94], [0.01, 0.91, 0.25], 1.7e-10);
        let old = stamp(&prev);
        let new = stamp(&v);
        let mut expected = [0.; 3];
        let mut dense = [[0.; 3]; 3];
        for (i, r) in pins.into_iter().enumerate() {
            expected[r] += new.f[i] + (new.q[i] - old.q[i]) / h;
            for (j, c) in pins.into_iter().enumerate() {
                dense[r][c] += new.jf[4 * i + j] + new.jq[4 * i + j] / h;
            }
        }
        let mut bank = SoaDeviceBank::new(3, &[p], &[])?;
        assert_eq!(bank.multipliers(), &[p.m_scale]);
        let mut rhs = [0.; 3];
        let mut jac = [0.; 9];
        eval_residual_and_jacobian(&mut bank, &v, &prev, h, &mut rhs, &mut jac)?;
        for c in 0..3 {
            assert!(relative(rhs[c], expected[c]) < 1e-13);
            for r in 0..3 {
                assert!(relative(jac[3 * c + r], dense[r][c]) < 1e-13);
            }
        }
        Ok(())
    }

    #[test]
    fn finite_residual_survives_overflow_in_jacobian_only() -> Result<()> {
        let m = MosInstance {
            beta: 1e308,
            m_scale: 1.,
            ..mos([0, 1, 2, 3], MosType::Nmos)
        };
        let mut bank = SoaDeviceBank::new(4, &[m], &[])?;
        let v = [0., 3., 0., 0.]; // zero Vds, finite zero Id, overflowing gds
        let mut rhs = [0.; 4];
        let mut jac = vec![0.; bank.pattern().row_idx.len()];
        eval_residual_only(&mut bank, &v, &v, 1., &mut rhs)?;
        assert_eq!(rhs, [0.; 4]);
        assert!(eval_residual_and_jacobian(&mut bank, &v, &v, 1., &mut rhs, &mut jac).is_err());
        assert!(bank.terminals().is_none() && bank.partials().is_none());
        Ok(())
    }

    #[derive(Debug, Default, PartialEq)]
    struct Passes {
        newton: usize,
        chord: usize,
        trials: usize,
        defects: usize,
        full: usize,
    }

    // Two cascaded CMOS inverters, diode loads, and resistive supply,
    // ground and input drivers. Keep all five nodes in the sparse solve.
    fn transient(always_full: bool) -> Result<(Vec<[f64; 5]>, Passes)> {
        let mos = [
            mos([3, 2, 0, 0], MosType::Nmos),
            mos([3, 2, 1, 1], MosType::Pmos),
            mos([4, 3, 0, 0], MosType::Nmos),
            mos([4, 3, 1, 1], MosType::Pmos),
        ];
        let diodes = [junction_device([3, 0]), junction_device([4, 1])];
        let mut bank = SoaDeviceBank::new(5, &mos, &diodes)?;
        let pattern = bank.pattern().clone();
        let diagonal: [usize; 5] = std::array::from_fn(|c| {
            (pattern.col_ptr[c]..pattern.col_ptr[c + 1])
                .find(|&s| pattern.row_idx[s] == c)
                .unwrap()
        });
        let mut jac = vec![0.; pattern.row_idx.len()];
        let norm = |f: &[f64; 5]| f.iter().fold(0_f64, |a, b| a.max(b.abs()));
        let mut history = vec![[0., 1., 0., 0.75, 0.]];
        let mut passes = Passes::default();
        for drive in [0., 0.32, 0.72, 1., 1., 0.55, 0.19, 0., 0.] {
            let prev = *history.last().unwrap();
            let mut x = prev;
            let mut eval = |mode: EvalMode, v: &[f64; 5], jac: &mut [f64]| -> Result<_> {
                let mut f = [0.; 5];
                let h = 2.5e-10;
                let full = always_full || mode == EvalMode::ResidualAndJacobian;
                if full {
                    eval_residual_and_jacobian(&mut bank, v, &prev, h, &mut f, jac)?;
                    passes.full += 1;
                } else {
                    eval_residual_only(&mut bank, v, &prev, h, &mut f)?;
                }
                for (i, target, g) in [(0, 0., 0.2), (1, 1., 0.1), (2, drive, 0.01)] {
                    f[i] += g * (v[i] - target);
                    if full {
                        jac[diagonal[i]] += g;
                    }
                }
                Ok(f)
            };
            let mut factor = None;
            let mut converged = false;
            for iter in 0..40 {
                // Refresh at least every third correction. The reference
                // recomputes all matrices but uses the identical frozen LU.
                let refresh = iter % 3 == 0 || factor.is_none();
                let mut f = if refresh {
                    passes.newton += 1;
                    let f = eval(EvalMode::ResidualAndJacobian, &x, &mut jac)?;
                    factor = Some(HelixLu::factor_with_policy(
                        &pattern,
                        &jac,
                        1,
                        Default::default(),
                    )?);
                    f
                } else {
                    passes.chord += 1;
                    eval(EvalMode::ResidualOnly, &x, &mut jac)?
                };
                let initial = norm(&f);
                factor.as_ref().unwrap().solve(&mut f, &mut [0.; 5]);
                let mut alpha = 1.;
                let mut accepted = false;
                for _ in 0..10 {
                    let trial = std::array::from_fn(|i| x[i] - alpha * f[i]);
                    passes.trials += 1;
                    let defect = norm(&eval(EvalMode::ResidualOnly, &trial, &mut jac)?);
                    if defect < initial || defect <= 1e-13 {
                        x = trial;
                        accepted = true;
                        if defect <= 1e-13 {
                            passes.defects += 1;
                            let check = eval(EvalMode::ResidualOnly, &x, &mut jac)?;
                            assert!(norm(&check) <= 1e-13);
                            converged = true;
                        }
                        break;
                    }
                    alpha *= 0.5;
                }
                if converged {
                    break;
                }
                if !accepted {
                    assert!(!refresh, "Newton line search stalled at {x:?}");
                    factor = None;
                }
            }
            assert!(converged, "failed to converge at drive {drive}");
            history.push(x);
        }
        Ok((history, passes))
    }

    #[test]
    fn chord_line_search_and_defects_match_always_full_trajectory() -> Result<()> {
        let (split, counts) = transient(false)?;
        let (reference, all) = transient(true)?;
        assert_eq!(counts.full, counts.newton);
        assert!(counts.chord > 0 && counts.trials > 0 && counts.defects == split.len() - 1);
        assert_eq!(
            all.full,
            counts.newton + counts.chord + counts.trials + counts.defects
        );
        assert!(same_stamp(split.as_flattened(), reference.as_flattened()));
        assert!(split.iter().any(|v| v[4] > 0.5));
        println!(
            "SoA transient {counts:?}, always-full evaluations {}, 0 ULP",
            all.full
        );
        Ok(())
    }

    // CMOS inverter and NMOS pass gate per cell, loaded by a clamp diode.
    // Neighbouring cells share signals and every tile touches the same rails.
    struct Array {
        mos: Vec<MosInstance>,
        diodes: Vec<DiodeInstance>,
        v: Vec<f64>,
        prev: Vec<f64>,
    }

    impl Array {
        fn new(cells: usize) -> Self {
            let mut devices = Vec::new();
            let mut diodes = Vec::new();
            let mut v = vec![0., 1.];
            let mut prev = vec![0.002, 0.998];
            for i in 0..cells {
                let out = 2 + 2 * i;
                let input = 2 + 2 * ((i + cells - 1) % cells);
                let enable = 2 + 2 * ((i + 17) % cells);
                let mut n = mos([out, input, 0, 0], MosType::Nmos);
                n.m_scale = 1. + (i % 5) as f64 * 0.25;
                devices.push(n);
                devices.push(mos([out, input, 1, 1], MosType::Pmos));
                devices.push(mos([out + 1, enable, out, 0], MosType::Nmos));
                let mut d = junction_device(if i % 4 == 0 {
                    [out + 1, 0]
                } else {
                    [out + 1, 1]
                });
                if i % 3 == 1 {
                    d.rs = 0.;
                }
                diodes.push(d);
                let signal = |j| ((j * 761 + 37) % 4093) as f64 / 4093.;
                v.extend([signal(i), signal(i * 7 + 1)]);
                prev.extend([signal(i + 11), signal(i * 7 + 12)]);
            }
            Self {
                mos: devices,
                diodes,
                v,
                prev,
            }
        }

        fn bank(&self) -> Result<SoaDeviceBank> {
            SoaDeviceBank::new(self.v.len(), &self.mos, &self.diodes)
        }
    }

    fn hash(xs: &[f64]) -> u64 {
        xs.iter()
            .fold(crate::FNV_OFFSET, |h, x| crate::fnv1a(h, &x.to_le_bytes()))
    }

    #[test]
    fn shared_rails_and_partial_tiles_are_bit_exact_across_workers() -> Result<()> {
        for cells in [581, 4096] {
            let data = Array::new(cells);
            let mut bank = data.bank()?;
            let mut expected = None;
            for threads in [1, 4, 8] {
                bank.set_threads(threads)?;
                let mut residual = vec![f64::NAN; data.v.len()];
                let mut rhs = vec![f64::NAN; data.v.len()];
                let mut jac = vec![f64::NAN; bank.pattern().row_idx.len()];
                eval_residual_only(&mut bank, &data.v, &data.prev, 1.3e-10, &mut residual)?;
                assert_eq!(bank.last_mode(), Some(EvalMode::ResidualOnly));
                eval_residual_and_jacobian(
                    &mut bank, &data.v, &data.prev, 1.3e-10, &mut rhs, &mut jac,
                )?;
                assert!(same_stamp(&residual, &rhs));
                let hashes = (hash(&rhs), hash(&jac));
                println!(
                    "SoA {} devices {threads}T rhs={:016x} jac={:016x}",
                    cells * 4,
                    hashes.0,
                    hashes.1
                );
                let (r, j, h) = expected.get_or_insert_with(|| (rhs.clone(), jac.clone(), hashes));
                assert_eq!(*h, hashes);
                assert!(same_stamp(r, &rhs) && same_stamp(j, &jac));
            }
        }
        Ok(())
    }

    // Equivalent prebound AoS, with the same scalar laws, stored outputs,
    // slot order, finite checks and fused single-thread scatter as the SoA.
    struct Instance<P, const N: usize, const S: usize> {
        pins: [usize; N],
        model: P,
        slots: [usize; S],
        values: TerminalValues<f64>,
        partials: Partials<f64>,
    }

    struct Aos {
        mos: Vec<Instance<(Channel, [f64; 3]), 4, 14>>,
        diodes: Vec<Instance<[f64; 5], 2, 4>>,
    }

    impl Aos {
        fn new(data: &Array, bank: &SoaDeviceBank) -> Self {
            let mos = data
                .mos
                .iter()
                .zip(&bank.mos_slots)
                .map(|(p, &slots)| {
                    let channel = Channel {
                        sign: if p.kind == MosType::Nmos { 1. } else { -1. },
                        beta: p.beta * p.m_scale,
                        vth: p.vth,
                        lambda: p.lambda,
                        gamma: p.gamma,
                        phi: p.phi,
                        root: p.phi.sqrt(),
                    };
                    Instance {
                        pins: p.pins,
                        model: (channel, [p.cgs, p.cgd, p.cgb].map(|c| c * p.m_scale)),
                        slots,
                        values: Default::default(),
                        partials: Default::default(),
                    }
                })
                .collect();
            let diodes = data
                .diodes
                .iter()
                .zip(&bank.diode_slots)
                .map(|(p, &slots)| Instance {
                    pins: p.pins,
                    model: [
                        p.is * p.m_scale,
                        p.inv_nvt,
                        p.rs / p.m_scale,
                        p.cj0 * p.m_scale,
                        (p.rs / p.m_scale) * (p.is * p.m_scale) * p.inv_nvt,
                    ],
                    slots,
                    values: Default::default(),
                    partials: Default::default(),
                })
                .collect();
            Self { mos, diodes }
        }

        fn eval<const JAC: bool>(
            &mut self,
            v: &[f64],
            prev: &[f64],
            h: f64,
            rhs: &mut [f64],
            jac: &mut [f64],
        ) -> Result<()> {
            assert!(all_finite(v) && all_finite(prev) && positive(&[h, h.recip()]));
            let inv_h = h.recip();
            rhs.fill(0.);
            if JAC {
                jac.fill(0.);
            }
            for m in &mut self.mos {
                let (channel, caps) = m.model;
                let (y, j) = channel.eval::<JAC>(gather(v, m.pins), caps);
                m.values = y;
                let old = charges(gather(prev, m.pins), caps);
                scatter(rhs, m.pins, mos_residual(y, old, inv_h));
                if let Some(j) = j {
                    m.partials = j;
                    scatter(jac, m.slots, mos_jacobian(j, caps, inv_h));
                }
            }
            for d in &mut self.diodes {
                let [a, c] = d.pins;
                let [is, inv_nvt, rs, cj0, k] = d.model;
                let (y, j) = diode::<JAC>(v[a] - v[c], is, inv_nvt, rs, cj0, k)?;
                d.values = y;
                let old = cj0 * (prev[a] - prev[c]);
                let f = y.ids + (y.qd - old) * inv_h;
                scatter(rhs, d.pins, [f, -f]);
                if let Some(j) = j {
                    d.partials = j;
                    let g = j.gds + j.cdd * inv_h;
                    scatter(jac, d.slots, [g, -g, -g, g]);
                }
            }
            assert!(all_finite(rhs) && (!JAC || all_finite(jac)));
            Ok(())
        }
    }

    #[test]
    fn throughput_diagnostic() -> Result<()> {
        benchmark(4096, 6)?;
        benchmark(32768, 2)
    }

    fn benchmark(cells: usize, reps: usize) -> Result<()> {
        let data = Array::new(cells);
        let count = data.mos.len() + data.diodes.len();
        let mut bank = data.bank()?;
        let mut aos = Aos::new(&data, &bank);
        let mut rhs = vec![0.; data.v.len()];
        let mut jac = vec![0.; bank.pattern().row_idx.len()];
        let (v, prev, h) = (&data.v, &data.prev, 1.3e-10);
        eval_residual_and_jacobian(&mut bank, v, prev, h, &mut rhs, &mut jac)?;
        let (expected, matrix) = (rhs.clone(), jac.clone());
        // Rotate the four cases. Report median ns/device after a warm-up.
        // No construction, allocation or correctness comparison is timed.
        let mut samples = [[0.; 9]; 4];
        for round in 0..=9 {
            for offset in 0..4 {
                let case = (round + offset) % 4;
                jac.fill(f64::NAN);
                let start = Instant::now();
                for _ in 0..reps {
                    let v = black_box(v);
                    match case {
                        0 => eval_residual_only(&mut bank, v, prev, h, &mut rhs)?,
                        1 => eval_residual_and_jacobian(&mut bank, v, prev, h, &mut rhs, &mut jac)?,
                        2 => aos.eval::<false>(v, prev, h, &mut rhs, &mut jac)?,
                        _ => aos.eval::<true>(v, prev, h, &mut rhs, &mut jac)?,
                    }
                    black_box((&rhs, &jac, &bank, &aos));
                }
                let ns = start.elapsed().as_nanos() as f64 / (reps * count) as f64;
                assert!(same_stamp(&expected, &rhs));
                if case % 2 == 1 {
                    assert!(same_stamp(&matrix, &jac));
                } else {
                    assert!(jac.iter().all(|x| x.is_nan()));
                }
                if round > 0 {
                    samples[case][round - 1] = ns;
                }
            }
        }
        let [residual, full, aos_residual, aos_full] = samples.map(|mut times| {
            times.sort_by(f64::total_cmp);
            times[times.len() / 2]
        });
        println!(
            "{count} devices 1T ns/device: SoA residual {residual:.6}, full {full:.6}, \
             AoS residual {aos_residual:.6}, full {aos_full:.6}. \
             SoA residual speedup vs SoA full {:.4}x, AoS residual {:.4}x, AoS full {:.4}x",
            full / residual,
            aos_residual / residual,
            aos_full / residual
        );
        Ok(())
    }
}
