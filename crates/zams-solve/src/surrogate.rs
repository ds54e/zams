//! Speculative MOS stamps and a Newton driver with a single acceptance path.
//!
//! Only the exact oracle can supply endpoint state (including charges and
//! limiter history). Interpolation error checks are scheduling hints, never
//! convergence tests. Neither a rejected stamp nor an inner iterate commits
//! state to the caller.
#![forbid(unsafe_code)]
// The solver integration is a separate change. Keep this crate-private.
#![cfg_attr(not(test), allow(dead_code))]

use crate::linear::{self, Backend, Matrix};
use crate::{error, Result};
use std::collections::BTreeMap;

type Bias = [f64; 3]; // Vgs, Vds, Vbs

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Field {
    pub value: f64,
    pub gradient: Bias,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct DevicePoint {
    pub id: Field,
    /// Gate, drain, source, bulk. Each column sums to zero in this order.
    pub q: [Field; 4],
}

impl DevicePoint {
    fn finite(&self) -> bool {
        std::iter::once(&self.id)
            .chain(&self.q)
            .all(|f| f.value.is_finite() && f.gradient.iter().all(|v| v.is_finite()))
    }
}

/// The bin identifies a fully configured model, including polarity, corner
/// and layout options. Use the same bin only for interchangeable devices.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub(crate) struct Geometry {
    model_bin: u64,
    dimensions: [u64; 3],
    nf: u32,
}

impl Geometry {
    pub(crate) fn new(model_bin: u64, w: f64, l: f64, nf: u32, kelvin: f64) -> Option<Self> {
        let dimensions = [w, l, kelvin];
        (nf > 0 && dimensions.iter().all(|v| v.is_finite() && *v > 0.)).then(|| Self {
            model_bin,
            dimensions: dimensions.map(f64::to_bits),
            nf,
        })
    }
}

/// One bank per grid policy. Build before sharing the immutable tables with workers.
#[derive(Default)]
pub(crate) struct SurrogateBank(BTreeMap<Geometry, Option<DeviceSurrogate3D>>);

impl SurrogateBank {
    pub(crate) fn get_or_build(
        &mut self,
        key: Geometry,
        build: impl FnOnce() -> Option<DeviceSurrogate3D>,
    ) -> Option<&DeviceSurrogate3D> {
        self.0.entry(key).or_insert_with(build).as_ref()
    }
}

/// Absolute validation limits in A, S, C, F. Test the slopes too, so a
/// near-zero crossing with the wrong conductance can disable a cell.
#[derive(Clone, Copy)]
pub(crate) struct ErrorLimits {
    pub current: f64,
    pub conductance: f64,
    pub charge: f64,
    pub capacitance: f64,
}

impl ErrorLimits {
    fn valid(self) -> bool {
        [
            self.current,
            self.conductance,
            self.charge,
            self.capacitance,
        ]
        .iter()
        .all(|v| v.is_finite() && *v > 0.)
    }

    fn max_error(self, a: DevicePoint, b: DevicePoint) -> f64 {
        let compare = |x: Field, y: Field, value: f64, slope: f64| {
            (0..3).fold((x.value - y.value).abs() / value, |worst, i| {
                worst.max((x.gradient[i] - y.gradient[i]).abs() / slope)
            })
        };
        let id = compare(a.id, b.id, self.current, self.conductance);
        a.q.into_iter().zip(b.q).fold(id, |worst, (x, y)| {
            worst.max(compare(x, y, self.charge, self.capacitance))
        })
    }
}

// Lanes are Id, Qg, Qd, Qs. Each vertex holds the values and the seven
// partials indexed by a bit set (G=1, D=2, B=4). A cell reads eight shared
// vertices, 2 KiB total. No per-cell coefficient copies or per-query allocation.
type Lanes = [f64; 4];
type Vertex = [Lanes; 8];
const G: usize = 1;
const D: usize = 2;
const B: usize = 4;

pub(crate) struct DeviceSurrogate3D {
    axes: [Vec<f64>; 3],
    vertices: Vec<Vertex>,
    // Independent validation for the two orientations. Asymmetric junctions
    // can make reversal inaccurate even where the forward fit is excellent.
    usable: Vec<[bool; 2]>,
    pub(crate) max_error: [f64; 2],
}

#[derive(Clone, Copy)]
struct Basis {
    value: Lanes,
    derivative: Lanes,
}

impl Basis {
    #[inline]
    fn new(lo: f64, hi: f64, x: f64) -> Self {
        let h = hi - lo;
        let t = (x - lo) / h;
        let s = 1. - t;
        let v = t * t * (1. + 2. * s);
        let dv = 6. * t * s / h;
        Self {
            value: [1. - v, h * t * s * s, v, -h * t * t * s],
            derivative: [-dv, s * (1. - 3. * t), dv, t * (3. * t - 2.)],
        }
    }
}

#[inline]
fn blend(w: Lanes, a: Lanes, da: Lanes, b: Lanes, db: Lanes) -> Lanes {
    std::array::from_fn(|i| (w[0] * a[i] + w[1] * da[i]) + (w[2] * b[i] + w[3] * db[i]))
}

#[inline]
fn contract(w: Lanes, row: [Lanes; 4]) -> Lanes {
    blend(w, row[0], row[1], row[2], row[3])
}

// Reference G and B to the lower terminal, smoothing min(Vs,Vd) just in
// the first drain interval. h and h' vanish at its far end. At zero bias
// h'=1/2, so the reference has the *same* derivative from either side.
// A plain swap with |Vds| would leave a kink even with shared vertex slopes.
#[inline]
fn shift(d: f64, drains: &[f64]) -> (f64, f64) {
    let width = drains[1];
    if d >= width || drains[0] > 0. {
        return (0., 0.);
    }
    let t = d / width;
    (
        0.5 * d * (1. - t) * (1. - t),
        0.5 * (1. - t) * (1. - 3. * t),
    )
}

fn vertex(point: DevicePoint, seam: bool) -> Vertex {
    let mut v = [[0.; 4]; 8];
    let [gate, drain, source, _] = point.q;
    for (i, f) in [point.id, gate, drain, source].into_iter().enumerate() {
        let [g, d, b] = f.gradient;
        v[0][i] = f.value;
        v[G][i] = g;
        v[D][i] = if seam { d + 0.5 * (g + b) } else { d };
        v[B][i] = b;
    }
    if seam {
        // Id and Qd-Qs are odd, Qg and Qd+Qs even. Project the entire
        // face, including tangential derivatives, onto those parities.
        for mask in [0, G, B] {
            v[mask][0] = 0.;
            let mean = 0.5 * (v[mask][2] + v[mask][3]);
            v[mask][2] = mean;
            v[mask][3] = mean;
        }
        v[D][1] = 0.;
        let diff = 0.5 * (v[D][2] - v[D][3]);
        v[D][2] = diff;
        v[D][3] = -diff;
    }
    v
}

impl DeviceSurrogate3D {
    /// Nonuniform knots in source-referenced volts. The drain axis is
    /// nonnegative and may start above zero for a local table. A table
    /// spanning zero uses the smooth reference in its first drain interval.
    /// The sampler supplies exact signed data for both bias orientations.
    pub(crate) fn build(
        mut axes: [Vec<f64>; 3],
        limits: ErrorLimits,
        refinements: usize,
        max_vertices: usize,
        mut exact: impl FnMut(Bias) -> Option<DevicePoint>,
    ) -> Option<Self> {
        if !limits.valid()
            || axes.iter().any(|a| {
                a.len() < 2
                    || a.windows(2).any(|w| {
                        let h = w[1] - w[0];
                        !h.is_finite() || h <= 0. || !h.recip().is_finite()
                    })
            })
            || axes[1][0] < 0.
        {
            return None;
        }
        let count =
            |axes: &[Vec<f64>; 3]| axes.iter().try_fold(1usize, |n, a| n.checked_mul(a.len()));
        if count(&axes)? > max_vertices {
            return None;
        }
        for pass in 0..=refinements {
            let [ng, nd, nb] = axes.each_ref().map(Vec::len);
            let mut vertices = Vec::new();
            vertices.try_reserve_exact(ng * nd * nb).ok()?;
            for &b in &axes[2] {
                for &d in &axes[1] {
                    for &g in &axes[0] {
                        vertices.push(vertex(
                            exact([g, d, b]).filter(DevicePoint::finite)?,
                            d == 0.,
                        ));
                    }
                }
            }
            let mut table = Self {
                axes,
                vertices,
                usable: vec![[true; 2]; (ng - 1) * (nd - 1) * (nb - 1)],
                max_error: [0.; 2],
            };
            // Differentiate along the face for every mixed partial involving
            // D. This preserves the parity constraints on the whole seam.
            table.differentiate(0, 1, D);
            table.differentiate(2, ng * nd, G);
            table.differentiate(2, ng * nd, D);
            table.differentiate(2, ng * nd, G | D);
            let split = table.screen(limits, &mut exact);
            if pass == refinements || !split.iter().flatten().any(|&v| v) {
                return Some(table);
            }
            // Bisect only marked intervals. Continue each knot plane through
            // its neighbors so no hanging face can break C¹ continuity.
            axes = std::array::from_fn(|i| {
                let mut next = vec![table.axes[i][0]];
                for (w, &bad) in table.axes[i].windows(2).zip(&split[i]) {
                    let mid = w[0].midpoint(w[1]);
                    if bad && w[0] < mid && mid < w[1] {
                        next.push(mid);
                    }
                    next.push(w[1]);
                }
                next
            });
            if axes == table.axes || count(&axes)? > max_vertices {
                return Some(table);
            }
        }
        unreachable!()
    }

    fn differentiate(&mut self, axis: usize, stride: usize, mask: usize) {
        let x = &self.axes[axis];
        for i in 0..self.vertices.len() {
            let k = (i / stride) % x.len();
            let lo = k.saturating_sub(1);
            let hi = (k + 1).min(x.len() - 1);
            let a = self.vertices[i - (k - lo) * stride][mask];
            let b = self.vertices[i + (hi - k) * stride][mask];
            self.vertices[i][mask | (1 << axis)] =
                std::array::from_fn(|j| (b[j] - a[j]) / (x[hi] - x[lo]));
        }
    }

    #[inline]
    fn cell(&self, [g, d, b]: [usize; 3]) -> usize {
        g + (self.axes[0].len() - 1) * (d + (self.axes[1].len() - 1) * b)
    }

    fn screen(
        &mut self,
        limits: ErrorLimits,
        exact: &mut impl FnMut(Bias) -> Option<DevicePoint>,
    ) -> [Vec<bool>; 3] {
        let mut split = self.axes.each_ref().map(|a| vec![false; a.len() - 1]);
        for b in 0..split[2].len() {
            for d in 0..split[1].len() {
                for g in 0..split[0].len() {
                    let index = [g, d, b];
                    let cell = self.cell(index);
                    let center: Bias = std::array::from_fn(|i| {
                        let j = index[i];
                        self.axes[i][j].midpoint(self.axes[i][j + 1])
                    });
                    // Cell center and all six face centers. Shared faces have
                    // identical values and slopes. Sample each only once,
                    // applying its result to both incident cells.
                    for n in 0..7 {
                        let mut x = center;
                        let mut neighbor = None;
                        if n < 6 {
                            let i = n / 2;
                            let face = index[i] + n % 2;
                            if n % 2 == 0 && face > 0 {
                                continue;
                            }
                            x[i] = self.axes[i][face];
                            if face > 0 && face < split[i].len() {
                                let mut next = index;
                                next[i] = face;
                                neighbor = Some(self.cell(next));
                            }
                        }
                        let offset = shift(x[1], &self.axes[1]).0;
                        for reverse in [false, true] {
                            let [g, d, b] = x;
                            let bias = if reverse {
                                [g + offset - d, -d, b + offset - d]
                            } else {
                                [g + offset, d, b + offset]
                            };
                            let fit = self.interpolate(index, x, reverse);
                            let error = exact(bias)
                                .filter(DevicePoint::finite)
                                .filter(|_| fit.finite())
                                .map_or(f64::INFINITY, |p| limits.max_error(fit, p));
                            let side = usize::from(reverse);
                            self.max_error[side] = self.max_error[side].max(error);
                            if error > 1. {
                                self.usable[cell][side] = false;
                                if let Some(other) = neighbor {
                                    self.usable[other][side] = false;
                                }
                            }
                        }
                    }
                    if self.usable[cell] != [true; 2] {
                        for (s, j) in split.iter_mut().zip(index) {
                            s[j] = true;
                        }
                    }
                }
            }
        }
        split
    }

    /// No clamping, extrapolation or use of a failed cell.
    #[inline]
    pub(crate) fn eval(&self, [g, d, b]: Bias) -> Option<DevicePoint> {
        let reverse = d < 0.;
        let offset = d.min(0.) + shift(d.abs(), &self.axes[1]).0;
        let x = [g - offset, d.abs(), b - offset];
        let mut index = [0; 3];
        for (i, a) in self.axes.iter().enumerate() {
            if !(a[0] <= x[i] && x[i] <= a[a.len() - 1]) {
                return None;
            }
            index[i] = a[1..a.len() - 1].partition_point(|&v| v <= x[i]);
        }
        if !self.usable[self.cell(index)][usize::from(reverse)] {
            return None;
        }
        let point = self.interpolate(index, x, reverse);
        point.finite().then_some(point)
    }

    #[inline]
    fn interpolate(&self, index: [usize; 3], x: Bias, reverse: bool) -> DevicePoint {
        let [g, d, b] = std::array::from_fn(|i| {
            let j = index[i];
            Basis::new(self.axes[i][j], self.axes[i][j + 1], x[i])
        });
        let ng = self.axes[0].len();
        let plane = ng * self.axes[1].len();
        let start = index[0] + ng * index[1] + plane * index[2];
        let mut values = [[0.; 4]; 4];
        let mut dg = values;
        let mut dd = values;
        for k in 0..4 {
            let mut row = [[0.; 4]; 4];
            let mut gradient = row;
            for j in 0..4 {
                let i = start + (k / 2) * plane + (j / 2) * ng;
                let [a, z] = self.vertices[i..i + 2].first_chunk::<2>().unwrap();
                let m = (k % 2) * B + (j % 2) * D;
                row[j] = blend(g.value, a[m], a[m | G], z[m], z[m | G]);
                gradient[j] = blend(g.derivative, a[m], a[m | G], z[m], z[m | G]);
            }
            values[k] = contract(d.value, row);
            dg[k] = contract(d.value, gradient);
            dd[k] = contract(d.derivative, row);
        }
        let value = contract(b.value, values);
        let gate = contract(b.value, dg);
        let drain = contract(b.value, dd);
        let bulk = contract(b.derivative, values);
        let sign = if reverse { -1. } else { 1. };
        let slope = shift(x[1], &self.axes[1]).1;
        let reference = if reverse { 1. - slope } else { slope };
        let field = |i: usize, factor: f64| Field {
            value: factor * value[i],
            gradient: [
                factor * gate[i],
                factor * (sign * drain[i] - reference * (gate[i] + bulk[i])),
                factor * bulk[i],
            ],
        };
        let id = field(0, sign);
        let qg = field(1, 1.);
        let qd = field(if reverse { 3 } else { 2 }, 1.);
        let qs = field(if reverse { 2 } else { 3 }, 1.);
        let qb = Field {
            value: -(qg.value + qd.value + qs.value),
            gradient: std::array::from_fn(|j| -(qg.gradient[j] + qd.gradient[j] + qs.gradient[j])),
        };
        DevicePoint {
            id,
            q: [qg, qd, qs, qb],
        }
    }
}

/// R(x) and dR/dx for the *same* iterate. A failed certification can use
/// the exact tangent immediately without a second evaluation at that point.
pub(crate) struct Linearization {
    pub residual: Vec<f64>,
    pub jacobian: Matrix,
}

impl Linearization {
    fn valid(&self, n: usize) -> bool {
        self.residual.len() == n
            && self.jacobian.dim() == n
            && linear::all_finite(&self.residual)
            && (0..n).all(|i| {
                self.jacobian
                    .row(i)
                    .iter()
                    .all(|&(j, a)| j < n && a.is_finite())
            })
    }

    fn step(&self, x: &[f64]) -> Result<Vec<f64>> {
        let (mut correction, _) = linear::solve(&self.jacobian, &self.residual, &Backend::Auto)?;
        for (v, &base) in correction.iter_mut().zip(x) {
            *v = base - *v;
        }
        if !linear::all_finite(&correction) {
            return Err(error("nonfinite Newton iterate"));
        }
        Ok(correction)
    }
}

/// A predictor is read-only. Only the exact oracle may advance trial limiter
/// history. The caller owns rollback on error and commits only returned state.
pub(crate) trait NewtonSystem {
    type State;

    fn surrogate(&self, x: &[f64]) -> Option<Linearization>;
    fn exact(&mut self, x: &[f64]) -> Result<(Linearization, Self::State)>;

    /// Stateful oracles must preserve the seed's limiter history across a
    /// failed prediction and its exact continuation. Keep work counters live.
    fn save_trial(&mut self) {}
    fn restore_trial(&mut self) {}

    /// Apply the native update, KCL, charge, and limiter tests without
    /// changing their tolerances. The voltage pair describes an exact Newton
    /// update. For prediction, `exact` and `state` belong to its starting
    /// point, otherwise to its endpoint. Only the seed has no update.
    fn accepts(
        &self,
        x: &[f64],
        previous: Option<&[f64]>,
        exact: &Linearization,
        state: &Self::State,
    ) -> bool;
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct NewtonCounters {
    pub surrogate_steps: usize,
    pub exact_evals: usize,
    pub one_pass_accepts: usize,
    pub exact_fallbacks: usize,
}

pub(crate) struct SurrogateNewtonDriver {
    steps: usize,
    exact_budget: usize,
    pub counters: NewtonCounters,
}

impl SurrogateNewtonDriver {
    /// Zero predictor steps selects the exact-only reference path. The
    /// certification counts against the prediction's exact budget. A retry
    /// from the seed gets the same full budget as the exact-only path.
    pub(crate) fn new(steps: usize, exact_budget: usize) -> Result<Self> {
        if !matches!(steps, 0 | 2..=4) || exact_budget == 0 {
            return Err(error("invalid surrogate Newton iteration budget"));
        }
        Ok(Self {
            steps,
            exact_budget,
            counters: NewtonCounters::default(),
        })
    }

    pub(crate) fn solve<S: NewtonSystem>(
        &mut self,
        system: &mut S,
        seed: &[f64],
    ) -> Result<(Vec<f64>, S::State)> {
        if seed.is_empty() || !linear::all_finite(seed) {
            return Err(error("invalid Newton seed"));
        }
        if self.steps != 0 {
            if let Some(x) = self.predict(system, seed) {
                system.save_trial();
                if let Ok(solution) = self.solve_exact(system, x, true) {
                    return Ok(solution);
                }
                // A failed probe, tangent or continuation says nothing about
                // convergence from the original seed and limiter history.
                system.restore_trial();
            }
            self.counters.exact_fallbacks += 1;
        }
        self.solve_exact(system, seed.to_vec(), false)
    }

    fn predict(&mut self, system: &impl NewtonSystem, seed: &[f64]) -> Option<Vec<f64>> {
        let mut x = seed.to_vec();
        for _ in 0..self.steps {
            let stamp = system.surrogate(&x).filter(|stamp| stamp.valid(x.len()))?;
            x = stamp.step(&x).ok()?;
            self.counters.surrogate_steps += 1;
        }
        Some(x)
    }

    fn solve_exact<S: NewtonSystem>(
        &mut self,
        system: &mut S,
        mut x: Vec<f64>,
        predicted: bool,
    ) -> Result<(Vec<f64>, S::State)> {
        let mut previous = None;
        for pass in 0..self.exact_budget {
            self.counters.exact_evals += 1;
            let (exact, state) = system.exact(&x)?;
            if !exact.valid(x.len()) {
                return Err(error("invalid exact Newton stamp"));
            }
            let next = if predicted && pass == 0 {
                // A sub-abstol residual can still move a weak node by volts.
                // Test the exact correction, keeping the sampled endpoint on
                // success and reusing the solve for continuation on a miss.
                let next = exact.step(&x)?;
                if system.accepts(&next, Some(&x), &exact, &state) {
                    self.counters.one_pass_accepts += 1;
                    return Ok((x, state));
                }
                next
            } else {
                if system.accepts(&x, previous.as_deref(), &exact, &state) {
                    if predicted {
                        self.counters.exact_fallbacks += 1;
                    }
                    return Ok((x, state));
                }
                if pass + 1 == self.exact_budget {
                    break;
                }
                exact.step(&x)?
            };
            previous = Some(std::mem::replace(&mut x, next));
        }
        Err(error("exact Newton iteration budget exhausted"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid() -> [Vec<f64>; 3] {
        [
            vec![-0.4, 0.2, 0.7, 1.8],
            vec![0., 0.1, 0.35, 1.],
            vec![-0.8, -0.3, 0., 0.4],
        ]
    }

    const LIMITS: ErrorLimits = ErrorLimits {
        current: 1e-4,
        conductance: 1e-3,
        charge: 1e-16,
        capacitance: 1e-15,
    };

    // A nonlinear, reversible law written independently in midpoint biases.
    fn model([g, d, b]: Bias) -> DevicePoint {
        let u = g - 0.5 * d;
        let v = b - 0.5 * d;
        let f = |scale: f64, y: f64, du: f64, dd: f64, dv: f64| Field {
            value: scale * y,
            gradient: [du, dd - 0.5 * (du + dv), dv].map(|z| scale * z),
        };
        let a = 1. + 0.5 * u * u + 0.2 * v + 0.1 * u * v;
        let id = f(
            1e-3,
            d * (a + 0.2 * d * d),
            d * (u + 0.1 * v),
            a + 0.6 * d * d,
            d * (0.2 + 0.1 * u),
        );
        let end = |s: f64| {
            let r = s * (0.2 + 0.1 * u);
            f(
                1e-15,
                -0.7 * u + 0.1 * v + d * r,
                -0.7 + 0.1 * d * s,
                r,
                0.1,
            )
        };
        let gate = f(1e-15, 2. * u + 0.25 * d * d + 0.3 * v, 2., 0.5 * d, 0.3);
        let body = f(
            1e-15,
            -0.6 * u - 0.25 * d * d - 0.5 * v,
            -0.6,
            -0.5 * d,
            -0.5,
        );
        DevicePoint {
            id,
            q: [gate, end(1.), end(-1.), body],
        }
    }

    fn table() -> DeviceSurrogate3D {
        let t = DeviceSurrogate3D::build(grid(), LIMITS, 0, 64, |x| Some(model(x))).unwrap();
        assert!(t.max_error.iter().all(|e| *e < 1.), "{:?}", t.max_error);
        t
    }

    fn fields(p: DevicePoint) -> [Field; 5] {
        [p.id, p.q[0], p.q[1], p.q[2], p.q[3]]
    }

    fn bits(p: DevicePoint) -> [[u64; 4]; 5] {
        fields(p).map(|f| {
            let [g, d, b] = f.gradient;
            [f.value, g, d, b].map(f64::to_bits)
        })
    }

    #[test]
    fn c1_faces_and_consistent_conservative_jacobians() {
        let t = table();
        for axis in 0..3 {
            for j in 1..t.axes[axis].len() - 1 {
                let mut x = [0.34, 0.27, -0.17];
                x[axis] = t.axes[axis][j];
                let mut index = [1; 3];
                index[axis] = j - 1;
                let left = t.interpolate(index, x, false);
                index[axis] = j;
                let right = t.interpolate(index, x, false);
                for (a, b) in fields(left).into_iter().zip(fields(right)) {
                    assert_eq!(a.value, b.value);
                    assert_eq!(a.gradient, b.gradient);
                }
            }
        }
        let h = 1e-7;
        for x in [
            [0.35, 0.03, -0.2],
            [0.35, 0., -0.2],
            [0.7, 0.35, 0.],
            [1.01, 0.77, -0.52],
            [0.12, -0.05, 0.03],
            [0.15, -0.37, -0.42],
        ] {
            let p = t.eval(x).unwrap();
            assert_eq!(p.q.iter().map(|q| q.value).sum::<f64>(), 0.);
            for j in 0..3 {
                assert_eq!(p.q.iter().map(|q| q.gradient[j]).sum::<f64>(), 0.);
                let sample = |delta| {
                    let mut y = x;
                    y[j] += delta;
                    fields(t.eval(y).unwrap())
                };
                let (lo, hi) = (sample(-h), sample(h));
                for (i, f) in fields(p).into_iter().enumerate() {
                    let fd = (hi[i].value - lo[i].value) / (2. * h);
                    let tolerance = if i == 0 { 1e-8 } else { 1e-21 };
                    assert!(
                        (fd - f.gradient[j]).abs() < tolerance,
                        "{x:?} field {i} axis {j} fd {fd:e} analytic {:e}",
                        f.gradient[j]
                    );
                }
            }
        }
    }

    #[test]
    fn reversal_transforms_all_partials_and_is_smooth_at_zero() {
        let t = table();
        for d in [0.04, 0.25, 0.75] {
            let p = fields(t.eval([0.625, d, -0.125]).unwrap());
            let r = fields(t.eval([0.625 - d, -d, -0.125 - d]).unwrap());
            for (i, j) in [0, 1, 3, 2, 4].into_iter().enumerate() {
                let sign = if i == 0 { -1. } else { 1. };
                let tol = if i == 0 { 1e-17 } else { 1e-29 };
                assert!((p[i].value - sign * r[j].value).abs() < tol);
                let [g, d, b] = p[i].gradient;
                for (a, z) in [g, -(g + d + b), b].into_iter().zip(r[j].gradient) {
                    assert!((a - sign * z).abs() < tol);
                }
            }
        }
        // Check the two limiting face polynomials directly, away from knots.
        let x = [0.41, 0., -0.08];
        let left = t.interpolate([1, 0, 1], x, true);
        let right = t.interpolate([1, 0, 1], x, false);
        assert!(LIMITS.max_error(left, right) < 1e-14);
    }

    #[test]
    fn refinement_splits_failed_intervals_and_screens_kinks_and_asymmetry() {
        let axes = [vec![-1., 1.], vec![0., 0.5, 1.], vec![-1., 1.]];
        let limits = ErrorLimits {
            current: 0.007,
            conductance: 1.,
            ..LIMITS
        };
        let smooth = |[_, d, _]: Bias| {
            Some(DevicePoint {
                id: Field {
                    value: d.powi(5),
                    gradient: [0., 5. * d.powi(4), 0.],
                },
                ..DevicePoint::default()
            })
        };
        let coarse = DeviceSurrogate3D::build(axes.clone(), limits, 2, 12, smooth).unwrap();
        assert!(coarse.eval([0., 0.25, 0.]).is_some());
        assert!(coarse.eval([0., 0.75, 0.]).is_none());
        let fine = DeviceSurrogate3D::build(axes.clone(), limits, 1, 36, smooth).unwrap();
        assert_eq!(fine.axes[1], [0., 0.5, 0.75, 1.]);
        assert!(fine.max_error[0] < 1.);
        assert!(fine.eval([0., 0.76, 0.]).is_some());
        let kink = DeviceSurrogate3D::build(axes, LIMITS, 1, 100, |[_, d, _]| {
            let mut p = DevicePoint::default();
            p.id.value = if d < -0.66 { -1. } else { 0. };
            Some(p)
        })
        .unwrap();
        assert!(kink.eval([0., -0.66, 0.]).is_none());
        assert!(kink.eval([0., 0.66, 0.]).is_some());
    }

    #[test]
    fn domain_nonfinite_and_geometry_guards() {
        let key = Geometry::new(1, 1e-6, 0.15e-6, 2, 300.).unwrap();
        let other = Geometry::new(1, 1e-6, 0.15e-6, 2, 301.).unwrap();
        assert!(Geometry::new(1, 1e-6, 0., 0, f64::NAN).is_none());
        let mut bank = SurrogateBank::default();
        assert!(bank.get_or_build(key, || Some(table())).is_some());
        assert!(bank.get_or_build(other, || None).is_none());
        let t = bank.get_or_build(key, || panic!("duplicate fit")).unwrap();
        for x in [
            [f64::NAN, 0., 0.],
            [0., f64::INFINITY, 0.],
            [0., 0., f64::NAN],
            [0., 1.1, 0.],
            [1., -1., 0.],
            [0., 0., -1.],
            [-0.5, 0., 0.],
        ] {
            assert!(t.eval(x).is_none());
        }
        assert!(t.eval([1.8, 1., 0.4]).is_some());
        let mut invalid = grid();
        invalid[0][1] = invalid[0][0];
        assert!(DeviceSurrogate3D::build(invalid, LIMITS, 0, 64, |x| Some(model(x))).is_none());
        assert!(DeviceSurrogate3D::build(grid(), LIMITS, 0, 64, |x| {
            let mut p = model(x);
            p.q[3].gradient[1] = f64::NAN;
            Some(p)
        })
        .is_none());
        let t =
            DeviceSurrogate3D::build(grid(), LIMITS, 0, 64, |x| (x[1] != 0.05).then(|| model(x)))
                .unwrap();
        assert!(t.eval([0., 0.02, 0.]).is_none());
    }

    fn cubic([_, d, _]: Bias) -> DevicePoint {
        DevicePoint {
            id: Field {
                value: d * (1. + d * d),
                gradient: [0., 1. + 3. * d * d, 0.],
            },
            ..DevicePoint::default()
        }
    }

    fn load_line(factor: f64) -> DeviceSurrogate3D {
        let mut t = DeviceSurrogate3D::build(grid(), LIMITS, 0, 64, |v| Some(cubic(v))).unwrap();
        scale_current(&mut t, factor);
        t
    }

    fn scale_current(table: &mut DeviceSurrogate3D, factor: f64) {
        // Corrupt every current value and mixed partial *after* validation.
        for vertex in &mut table.vertices {
            for lane in vertex {
                lane[0] *= factor;
            }
        }
    }

    const GATE: f64 = 1.25;

    struct Load<'a, F> {
        table: &'a DeviceSurrogate3D,
        oracle: F,
        tolerance: f64,
        target: f64,
        probes: Vec<f64>,
        vetoes: usize,
    }

    fn dc_stamp(current: f64, conductance: f64) -> Linearization {
        let mut jacobian = Matrix::new(1);
        jacobian.add(0, 0, conductance);
        Linearization {
            residual: vec![current],
            jacobian,
        }
    }

    impl<F> Load<'_, F> {
        fn stamp(&self, id: Field) -> Linearization {
            dc_stamp(id.value - self.target, id.gradient[1])
        }
    }

    impl<F: FnMut(Bias) -> DevicePoint> NewtonSystem for Load<'_, F> {
        type State = usize;

        fn surrogate(&self, x: &[f64]) -> Option<Linearization> {
            Some(self.stamp(self.table.eval([GATE, x[0], 0.])?.id))
        }

        fn exact(&mut self, x: &[f64]) -> Result<(Linearization, usize)> {
            self.probes.push(x[0]);
            let id = (self.oracle)([GATE, x[0], 0.]).id;
            Ok((self.stamp(id), self.probes.len()))
        }

        fn accepts(
            &self,
            _: &[f64],
            _: Option<&[f64]>,
            exact: &Linearization,
            state: &usize,
        ) -> bool {
            *state > self.vetoes && exact.residual[0].abs() <= self.tolerance
        }
    }

    struct WeakNode<F> {
        oracle: F,
        history: Vec<f64>,
        saved: usize,
    }

    impl<F: Fn(f64) -> Result<Linearization>> NewtonSystem for WeakNode<F> {
        type State = f64;

        fn surrogate(&self, x: &[f64]) -> Option<Linearization> {
            Some(dc_stamp(1e-12 * x[0] + 5e-13, 1e-12))
        }

        fn exact(&mut self, x: &[f64]) -> Result<(Linearization, f64)> {
            self.history.push(x[0]);
            Ok(((self.oracle)(x[0])?, x[0]))
        }

        fn save_trial(&mut self) {
            self.saved = self.history.len();
        }

        fn restore_trial(&mut self) {
            self.history.truncate(self.saved);
        }

        fn accepts(
            &self,
            x: &[f64],
            previous: Option<&[f64]>,
            exact: &Linearization,
            _: &f64,
        ) -> bool {
            let [rel, abstol, vntol] = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES;
            exact.residual[0].abs() <= abstol
                && previous.is_none_or(|old| (x[0] - old[0]).abs() <= vntol + rel * x[0].abs())
        }
    }

    #[test]
    fn sub_abstol_weak_node_requires_the_exact_voltage_correction() -> Result<()> {
        // The surrogate stalls at -0.5 V. KCL passes there, but the exact
        // 1 pS tangent still calls for a +0.5 V update.
        let mut node = WeakNode {
            oracle: |v| Ok(dc_stamp(1e-12 * v, 1e-12)),
            history: vec![],
            saved: 0,
        };
        let mut driver = SurrogateNewtonDriver::new(2, 3)?;
        let (x, state) = driver.solve(&mut node, &[0.])?;
        assert_eq!(x, [0.]);
        assert_eq!(state, 0.);
        assert_eq!(node.history, [-0.5, 0., 0.]);
        assert_eq!(driver.counters.surrogate_steps, 2);
        assert_eq!(driver.counters.exact_evals, node.history.len());
        assert_eq!(driver.counters.one_pass_accepts, 0);
        assert_eq!(driver.counters.exact_fallbacks, 1);
        Ok(())
    }

    #[test]
    fn small_exact_correction_keeps_the_sampled_voltage_and_state() -> Result<()> {
        let mut node = WeakNode {
            oracle: |v| Ok(dc_stamp(1e-12 * (v + 0.5 - 1e-7), 1e-12)),
            history: vec![],
            saved: 0,
        };
        let mut driver = SurrogateNewtonDriver::new(2, 1)?;
        let (x, state) = driver.solve(&mut node, &[0.])?;
        assert_eq!(x, [-0.5]);
        assert_eq!(state, x[0]);
        assert_eq!(node.history, x);
        assert_eq!(driver.counters.exact_evals, 1);
        assert_eq!(driver.counters.one_pass_accepts, 1);
        Ok(())
    }

    #[test]
    fn failed_prediction_restores_history_and_full_seed_budget() -> Result<()> {
        fn check(
            negative: impl Fn(f64) -> Result<Linearization>,
            failed_evals: usize,
        ) -> Result<()> {
            let mut node = WeakNode {
                oracle: |v| {
                    if v < 0. {
                        negative(v)
                    } else {
                        Ok(dc_stamp(1e-12 * v, 1e-12))
                    }
                },
                history: vec![1.],
                saved: 0,
            };
            // From 2 V, exact Newton needs the full three probes to certify 0 V.
            let mut driver = SurrogateNewtonDriver::new(2, 3)?;
            let (x, state) = driver.solve(&mut node, &[2.])?;
            assert_eq!(x, [0.]);
            assert_eq!(state, 0.);
            assert_eq!(node.history, [1., 2., 0., 0.]);
            assert_eq!(driver.counters.exact_evals, failed_evals + 3);
            assert_eq!(driver.counters.one_pass_accepts, 0);
            assert_eq!(driver.counters.exact_fallbacks, 1);
            Ok(())
        }

        check(|_| Err(error("bad bias")), 1)?;
        check(|_| Ok(dc_stamp(f64::NAN, 1e-12)), 1)?;
        check(|v| Ok(dc_stamp(1e-12 * v, 0.)), 1)?;
        // R = -v² below zero halves the negative iterate on each exact step.
        check(|v| Ok(dc_stamp(-v * v, -2. * v)), 3)
    }

    #[test]
    fn twenty_percent_corruption_rejects_every_candidate_and_recovers_exact_root() -> Result<()> {
        // Dyadic roots and exact-zero acceptance require bitwise recovery.
        verify_corruption(&load_line(1.2), cubic, 0.75, 32., 0.)
    }

    #[cfg(target_os = "linux")]
    pub(super) fn corrupt_native(
        table: &mut DeviceSurrogate3D,
        oracle: impl FnMut(Bias) -> DevicePoint,
    ) -> Result<()> {
        scale_current(table, 1.2);
        // Current-driven drain, fixed gate, linear region of each TT card.
        verify_corruption(table, oracle, 0.12, 100., 1e-17)
    }

    fn verify_corruption(
        table: &DeviceSurrogate3D,
        mut oracle: impl FnMut(Bias) -> DevicePoint,
        seed: f64,
        denominator: f64,
        tolerance: f64,
    ) -> Result<()> {
        let mut predictor = SurrogateNewtonDriver::new(4, 12)?;
        let mut native = SurrogateNewtonDriver::new(0, 12)?;
        for i in 1..=31 {
            let root = f64::from(i) / denominator;
            let mut system = Load {
                table,
                target: oracle([GATE, root, 0.]).id.value,
                oracle: &mut oracle,
                tolerance,
                probes: vec![],
                vetoes: 0,
            };
            let (reference, _) = native.solve(&mut system, &[seed])?;
            system.probes.clear();
            let (solved, accepted) = predictor.solve(&mut system, &[seed])?;
            if tolerance == 0. {
                assert_eq!(solved, reference);
                assert_eq!(solved[0].to_bits(), root.to_bits());
            } else {
                assert!((solved[0] - reference[0]).abs() < 1e-12);
                assert!((solved[0] - root).abs() < 1e-12);
            }
            assert_eq!(accepted, system.probes.len());
            let bad = system.probes[0];
            assert!((bad - root).abs() > 1e-3);
            // The next probe must use the exact Newton correction from x*.
            let p = (system.oracle)([GATE, bad, 0.]).id;
            assert_eq!(
                system.probes[1],
                bad - (p.value - system.target) / p.gradient[1]
            );
        }
        assert_eq!(predictor.counters.exact_fallbacks, 31);
        assert_eq!(predictor.counters.one_pass_accepts, 0);
        assert_eq!(predictor.counters.surrogate_steps, 4 * 31);
        Ok(())
    }

    #[test]
    fn one_pass_and_fail_closed_exact_only_recovery() -> Result<()> {
        let table = load_line(1.);
        let mut system = Load {
            oracle: cubic,
            tolerance: 0.,
            table: &table,
            target: 0.625,
            probes: vec![],
            vetoes: 0,
        };
        let mut driver = SurrogateNewtonDriver::new(2, 12)?;
        driver.solve(&mut system, &[0.5])?;
        assert_eq!(
            driver.counters,
            NewtonCounters {
                surrogate_steps: 2,
                exact_evals: 1,
                one_pass_accepts: 1,
                exact_fallbacks: 0
            }
        );
        system.probes.clear();
        system.vetoes = 2;
        assert_eq!(driver.solve(&mut system, &[0.5])?.1, 3);
        assert_eq!(driver.counters.exact_fallbacks, 1);
        for (t, seed) in [
            (&table, 2.),
            (&load_line(0.), 0.3),
            (&load_line(f64::NAN), 0.3),
        ] {
            let mut system = Load {
                oracle: cubic,
                tolerance: 0.,
                table: t,
                target: 0.625,
                probes: vec![],
                vetoes: 0,
            };
            let (v, _) = driver.solve(&mut system, &[seed])?;
            assert_eq!(system.probes[0], seed);
            assert_eq!(v, [0.5]);
        }
        assert_eq!(driver.counters.exact_fallbacks, 4);
        assert_eq!(driver.counters.one_pass_accepts, 1);
        system.vetoes = usize::MAX;
        for (steps, attempts) in [(0, 1), (3, 2)] {
            let mut short = SurrogateNewtonDriver::new(steps, 1)?;
            assert!(short.solve(&mut system, &[0.5]).is_err());
            assert_eq!(short.counters.exact_evals, attempts);
        }
        system.target = f64::NAN;
        assert!(driver.solve(&mut system, &[0.5]).is_err());
        assert!(SurrogateNewtonDriver::new(1, 3).is_err());
        assert!(SurrogateNewtonDriver::new(2, 0).is_err());
        Ok(())
    }

    #[test]
    fn zero_ulp_across_1_4_8_20_workers() {
        let table = table();
        let corrupted = load_line(1.2);
        let run = |threads: usize| {
            let mut output = vec![([[0; 4]; 5], 0, Vec::new(), NewtonCounters::default()); 480];
            let chunk = output.len() / threads;
            std::thread::scope(|scope| {
                for (k, part) in output.chunks_mut(chunk).enumerate() {
                    let (t, load) = (&table, &corrupted);
                    scope.spawn(move || {
                        for (i, slot) in part.iter_mut().enumerate() {
                            let n = k * chunk + i;
                            let d = (n % 99) as f64 / 100.;
                            let g = 0.1 + (n % 71) as f64 / 50.;
                            let b = -0.5 + (n % 61) as f64 / 100.;
                            let x = if n.is_multiple_of(2) {
                                [g, d, b]
                            } else {
                                [g - d, -d, b - d]
                            };
                            let root = (1 + n % 31) as f64 / 32.;
                            let mut system = Load {
                                oracle: cubic,
                                tolerance: 0.,
                                table: load,
                                target: cubic([0., root, 0.]).id.value,
                                probes: vec![],
                                vetoes: 0,
                            };
                            let mut driver = SurrogateNewtonDriver::new(3, 12).unwrap();
                            let result = driver.solve(&mut system, &[0.5]).unwrap();
                            *slot = (
                                bits(t.eval(x).unwrap()),
                                result.0[0].to_bits(),
                                system.probes.into_iter().map(f64::to_bits).collect(),
                                driver.counters,
                            );
                        }
                    });
                }
            });
            output
        };
        let serial = run(1);
        for n in [4, 8, 20] {
            assert_eq!(serial, run(n), "{n} threads");
        }
    }
}

#[cfg(all(test, target_os = "linux"))]
mod sky130 {
    use super::*;
    use std::fs;
    use std::hint::black_box;
    use std::io::{Read, Write};
    use std::os::unix::fs::DirBuilderExt;
    use std::path::{Path, PathBuf};
    use std::process::{Child, Command, Stdio};
    use std::time::Instant;

    // Keep native loading in the existing Berkeley benchmark host, outside
    // the solver process. Reuse its full TT card reader (bins 62 and 71).
    // The timer surrounds the hot native loop, excluding pipe traffic.
    // The four-terminal requests never enable bypass or reuse stale stamps.
    // The four-terminal benchmark uses BSIM4 rbodymod=0 and tnoimod=0,
    // equal junction areas, and no external series resistances. Check that
    // the descriptor really collapsed all seven private nodes before use.
    const HOST: &str = r#"
#define main ax_bench_main
#include "bsim4_ecl_ax_bench.c"
#undef main
int main(int argc, char **argv) {
    assert(argc==3);
    Model m=load(argv[1],argv[2]);
    // Also time the unmodified foundry bins with the stock 16-lane AX fixture.
    int cpu=-1;
    double runs[7];
    for (int i=0;i<7;i++) runs[i]=1e9*timed(&m,1,true,&cpu);
    qsort(runs,7,sizeof(double),compare);
    fprintf(stderr,"Stock TT 16-lane AX forced misses, median %.2f ns/device\n",runs[3]);
    OsdiSimParas params={0};
    unsigned char *dev[2];
    for (int p=0;p<2;p++) {
        set(&m,m.card[p],NULL,"tnoimod",0);
        OsdiInitInfo model={0};
        m.d->setup_model(NULL,m.card[p],&params,&model);
        assert(!model.flags && !model.num_errors);
        dev[p]=calloc(1,m.d->instance_size);
        set(&m,m.card[p],dev[p],"w",1.1e-6);
        set(&m,m.card[p],dev[p],"l",0.16e-6);
        set(&m,m.card[p],dev[p],"rbodymod",0);
        set(&m,m.card[p],dev[p],"ad",3e-13);
        set(&m,m.card[p],dev[p],"as",3e-13);
        set(&m,m.card[p],dev[p],"nrs",0);
        set(&m,m.card[p],dev[p],"nrd",0);
        OsdiInitInfo init={0};
        m.d->setup_instance(NULL,dev[p],m.card[p],300.15,4,&params,&init);
        assert(!init.flags && !init.num_errors);
        bool *collapsed=(bool *)(dev[p]+m.d->collapsed_offset);
        for (int i=0;i<7;i++) assert(collapsed[i]);
        uint32_t *map=(uint32_t *)(dev[p]+m.d->node_mapping_offset);
        uint32_t *state=(uint32_t *)(dev[p]+m.d->state_idx_off);
        for (int i=0;i<PINS;i++) map[i]=i;
        for (int i=0;i<STATES;i++) state[i]=i;
    }
    const int pin[]={0,1,2,3,0,2,1,1,3,3,3}, col[]={1,0,-1,2};
    double previous[16][STATES]={0}, saved[16][STATES]={0}, request[6];
    while (fread(request,sizeof request,1,stdin)==1) {
        int p=request[0], n=request[4], slot=request[5];
        // Zero samples save or restore the limiter bank without calling BSIM4.
        if (n==0) {
            if (p) memcpy(previous,saved,sizeof previous);
            else memcpy(saved,previous,sizeof previous);
            continue;
        }
        assert((p==0 || p==1) && n>0 && slot>=-1 && slot<16);
        double sign=p ? -1. : 1., v[PINS], out[26]={0};
        Result r;
        BatchLane l=lane(&m,p,dev[p],v,&r);
        uint32_t flags=ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|
                       CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN;
        if (slot>=0) {
            l.prev=previous[slot];
            flags|=ENABLE_LIM|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
        }
        double start=now();
        for (int i=0;i<n;i++) {
            bias(v,p,request[1]+(i%64)*0.001,request[2],request[3]);
            memset(&r,0,sizeof r);
            m.batch(&l,1,&params,0.,flags,1);
            assert(!(l.ret & ~EVAL_RET_FLAG_LIM));
        }
        out[24]=(now()-start)*1e9/n;
        out[25]=l.ret;
        if (slot>=0) memcpy(previous[slot],l.next,sizeof previous[slot]);
        // Rows Id, Qg, Qd, Qs, Qb, Ig. Each has value, gm, gds, gmb
        // in polarity-normalized coordinates. Both signs cancel in J.
        const int row[]={0,1,0,2,3,1};
        for (int k=0;k<6;k++) {
            int q=k>0 && k<5;
            for (int i=0;i<PINS;i++) if (pin[i]==row[k])
                out[k*4]+=sign*(r.y[q*PINS+i]-r.y[(2+q)*PINS+i]);
            for (int j=0;j<NJ;j++) {
                OsdiNodePair pair=m.d->jacobian_entries[j].nodes;
                int axis=col[pin[pair.node_2]];
                if (pin[pair.node_1]==row[k] && axis>=0)
                    out[k*4+1+axis]+=r.y[BASE+q*NJ+j];
            }
        }
        assert(fwrite(out,sizeof out,1,stdout)==1);
        fflush(stdout);
    }
    return 0;
}
"#;

    struct Native {
        child: Child,
        dir: PathBuf,
        calls: usize,
    }

    impl Native {
        fn start() -> Self {
            let root = Path::new(env!("CARGO_MANIFEST_DIR"));
            let models = std::env::var_os("SKY130_MODELS")
                .map(PathBuf::from)
                .unwrap_or_else(|| root.join("../../../../tier3/pdks/sky130A-ext2b"));
            assert!(
                models.join("models/parameters/lod.spice").is_file(),
                "set SKY130_MODELS to the SKY130 TT model tree"
            );
            let dir = std::env::temp_dir().join(format!("surrogate-{}", std::process::id()));
            fs::DirBuilder::new().mode(0o700).create(&dir).unwrap();
            let library = dir.join("bsim4.osdi");
            fs::copy("/tmp/bsim4_ecl_v37_compact.osdi", &library).unwrap();
            let hash = Command::new("sha256sum").arg(&library).output().unwrap();
            assert!(
                hash.status.success()
                    && hash.stdout.starts_with(
                        b"b6c8034fdcd9a804f6cdee922160ab7d254ab577c93d84fe3899c44c06482846 "
                    )
            );
            let osdi = root.join("../zams-osdi");
            fs::copy(osdi.join("tests/osdi_mock/osdi_0_4.h"), dir.join("osdi.h")).unwrap();
            let bin = dir.join("device");
            let mut cc = Command::new("cc")
                .args(["-std=c11", "-O3", "-ffp-contract=off", "-pthread", "-I"])
                .arg(&dir)
                .arg("-I")
                .arg(osdi.join("pdk"))
                .args(["-x", "c", "-", "-ldl", "-lm", "-o"])
                .arg(&bin)
                .stdin(Stdio::piped())
                .spawn()
                .unwrap();
            cc.stdin.take().unwrap().write_all(HOST.as_bytes()).unwrap();
            assert!(cc.wait().unwrap().success());
            let child = Command::new(bin)
                .arg(library)
                .arg(models)
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .spawn()
                .unwrap();
            Self {
                child,
                dir,
                calls: 0,
            }
        }

        fn request(&mut self, words: [f64; 6]) {
            let request = words.map(f64::to_ne_bytes);
            self.child
                .stdin
                .as_mut()
                .unwrap()
                .write_all(request.as_flattened())
                .unwrap();
        }

        fn sample(
            &mut self,
            p: usize,
            [g, d, b]: Bias,
            n: usize,
            slot: i32,
        ) -> (DevicePoint, f64, bool) {
            self.request([p as f64, g, d, b, n as f64, f64::from(slot)]);
            let mut bytes = [[0; 8]; 26];
            self.child
                .stdout
                .as_mut()
                .unwrap()
                .read_exact(bytes.as_flattened_mut())
                .unwrap();
            let data = bytes.map(f64::from_ne_bytes);
            self.calls += n;
            assert!(linear::all_finite(&data));
            assert_eq!(data[20..24], [0.; 4], "chain requires zero gate leakage");
            let field = |i: usize| Field {
                value: data[4 * i],
                gradient: std::array::from_fn(|j| data[4 * i + 1 + j]),
            };
            (
                DevicePoint {
                    id: field(0),
                    q: [field(1), field(2), field(3), field(4)],
                },
                data[24],
                data[25] != 0.,
            )
        }
    }

    impl Drop for Native {
        fn drop(&mut self) {
            self.child.stdin.take();
            let _ = self.child.wait();
            let _ = fs::remove_dir_all(&self.dir);
        }
    }

    const LIMITS: ErrorLimits = ErrorLimits {
        current: 1e-6,
        conductance: 1e-4,
        charge: 1e-17,
        capacitance: 1e-16,
    };

    fn fit(native: &mut Native, p: usize) -> DeviceSurrogate3D {
        let gates = (-5..=95).map(|i| f64::from(i) * 0.02).collect();
        // The BSIM charge partition has different one-sided slopes at
        // reversal. Isolate that seam so its failed screen stays local.
        let drains = [0., 1e-8, 0.0001, 0.001, 0.004, 0.01]
            .into_iter()
            .chain((1..=20).map(|i| f64::from(i) * 0.02))
            .chain((9..=20).map(|i| f64::from(i) * 0.05))
            .chain((11..=19).map(|i| f64::from(i) * 0.1))
            .collect();
        let axes = [gates, drains, vec![0., 0.08]];
        let table = DeviceSurrogate3D::build(axes, LIMITS, 0, 10_000, |bias| {
            Some(native.sample(p, bias, 1, -1).0)
        })
        .unwrap();
        eprintln!(
            "polarity {p} vertices {} screened cells {}/{} worst normalized errors {:?}",
            table.vertices.len(),
            table.usable.iter().filter(|v| !v[0]).count(),
            table.usable.len(),
            table.max_error
        );
        table
    }

    fn check_device(native: &mut Native, table: &DeviceSurrogate3D, p: usize) {
        let mut worst = 0.0_f64;
        for i in 0..128 {
            // Held-out biases, including subthreshold and both polarities of Vds.
            let g = 0.017 + 0.014 * f64::from(i);
            let d = 0.003 + 0.014 * f64::from((i * 73) % 128);
            let b = 0.001 + 0.001 * f64::from((i * 13) % 76);
            for x in [[g, d, b], [g - d, -d, b - d]] {
                let reference = native.sample(p, x, 1, -1).0;
                let fit = table.eval(x).unwrap();
                worst = worst.max(LIMITS.max_error(fit, reference));
            }
        }
        eprintln!("polarity {p} held-out maximum {worst:.4} of error limits");
        assert!(worst <= 1.);
    }

    fn latency(native: &mut Native, table: &DeviceSurrogate3D) {
        // Also measure a complete L1-sized local table using the same TT
        // oracle, bias stream, and validation rules as the full grid.
        let axes = [
            (45..=52).map(|i| f64::from(i) * 0.02).collect(),
            vec![0.75, 0.8, 0.85, 0.9],
            vec![-0.04, 0., 0.04],
        ];
        let local =
            DeviceSurrogate3D::build(axes, LIMITS, 0, 96, |v| Some(native.sample(0, v, 1, -1).0))
                .unwrap();
        assert_eq!(std::mem::size_of_val(local.vertices.as_slice()), 24 * 1024);
        let mut small = [0.; 7];
        let mut exact = [0.; 7];
        let mut surrogate = [0.; 7];
        let n = 32_768;
        for trial in 0..7 {
            exact[trial] = native.sample(0, [0.94, 0.83, 0.], n, -1).1;
            for (fit, measurements) in [(table, &mut surrogate), (&local, &mut small)] {
                let start = Instant::now();
                for i in 0..n {
                    let x = [0.94 + (i % 64) as f64 * 0.001, 0.83, 0.];
                    black_box(fit.eval(black_box(x)).unwrap());
                }
                measurements[trial] = start.elapsed().as_secs_f64() * 1e9 / n as f64;
            }
        }
        small.sort_by(f64::total_cmp);
        exact.sort_by(f64::total_cmp);
        surrogate.sort_by(f64::total_cmp);
        eprintln!(
            "SKY130 TT F/Q + Jacobians, median 7 x {n}, ns/device: exact {:.2}, full grid {:.2} ({:.2}x), 24 KiB local {:.2}",
            exact[3], surrogate[3], exact[3]/surrogate[3], small[3]
        );
        assert!(surrogate[3] < exact[3] && small[3] < exact[3]);
    }

    const STAGES: usize = 4;
    const VDD: f64 = 1.8;
    const LOAD: f64 = 6e-15;
    const STEPS: usize = 24_000;

    struct Endpoint {
        charge: [f64; STAGES],
        tolerance: [f64; STAGES],
        limited: bool,
    }

    struct Chain<'a> {
        devices: &'a mut Native,
        tables: &'a [DeviceSurrogate3D; 2],
        input: f64,
        k: f64,
        history: [f64; STAGES],
        first_slot: usize,
    }

    // One coupled backward Euler system. Every output sees both drains,
    // a grounded load capacitor and the next inverter's two gate charges.
    // The PMOS uses polarity-normalized biases, so dF/dx and dQ/dx lose
    // both signs. The ideal rails and input source are eliminated.
    fn stamp(
        x: &[f64],
        input: f64,
        k: f64,
        history: &[f64; STAGES],
        mut eval: impl FnMut(usize, Bias) -> Option<(DevicePoint, bool)>,
    ) -> Option<(Linearization, Endpoint)> {
        let mut jacobian = Matrix::new(STAGES);
        let mut residual = vec![0.; STAGES];
        let mut charge = [0.; STAGES];
        let mut scale = [0.; STAGES];
        let mut limited = false;
        for i in 0..STAGES {
            let gate = if i == 0 { input } else { x[i - 1] };
            jacobian.add(i, i, k * LOAD);
            for p in 0..2 {
                let (sign, bias) = if p == 0 {
                    (1., [gate, x[i], 0.])
                } else {
                    (-1., [VDD - gate, VDD - x[i], 0.])
                };
                let (point, lim) = eval(2 * i + p, bias)?;
                limited |= lim;
                residual[i] += sign * point.id.value;
                scale[i] += point.id.value.abs();
                let mut add = |row: usize, f: Field, factor: f64| {
                    if i > 0 {
                        jacobian.add(row, i - 1, factor * f.gradient[0]);
                    }
                    jacobian.add(row, i, factor * f.gradient[1]);
                };
                add(i, point.id, 1.);
                add(i, point.q[1], k);
                charge[i] += sign * point.q[1].value;
                if i > 0 {
                    add(i - 1, point.q[0], k);
                    charge[i - 1] += sign * point.q[0].value;
                }
            }
        }
        // Electrical rows of Circuit::native_balanced. Subtract the exact
        // accepted history *before* scaling the dynamic current.
        let [rel, abs, _] = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES;
        let tolerance = std::array::from_fn(|i| {
            charge[i] += LOAD * x[i];
            let stored = k * charge[i];
            let dynamic = stored - history[i];
            residual[i] += dynamic;
            let roundoff = 8. * f64::EPSILON * stored.abs().max(history[i].abs());
            abs + rel * (scale[i] + dynamic.abs()) + roundoff
        });
        Some((
            Linearization { residual, jacobian },
            Endpoint {
                charge,
                tolerance,
                limited,
            },
        ))
    }

    impl NewtonSystem for Chain<'_> {
        type State = Endpoint;

        fn save_trial(&mut self) {
            self.devices.request([0.; 6]);
        }

        fn restore_trial(&mut self) {
            self.devices.request([1., 0., 0., 0., 0., 0.]);
        }

        fn surrogate(&self, x: &[f64]) -> Option<Linearization> {
            stamp(x, self.input, self.k, &self.history, |i, bias| {
                Some((self.tables[i % 2].eval(bias)?, false))
            })
            .map(|(stamp, _)| stamp)
        }

        fn exact(&mut self, x: &[f64]) -> Result<(Linearization, Endpoint)> {
            Ok(stamp(x, self.input, self.k, &self.history, |i, bias| {
                let (point, _, limited) =
                    self.devices
                        .sample(i % 2, bias, 1, (self.first_slot + i) as i32);
                Some((point, limited))
            })
            .unwrap())
        }

        fn accepts(
            &self,
            x: &[f64],
            previous: Option<&[f64]>,
            exact: &Linearization,
            state: &Endpoint,
        ) -> bool {
            let [rel, _, vntol] = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES;
            !state.limited
                && (0..STAGES).all(|i| {
                    previous.is_none_or(|old| (x[i] - old[i]).abs() <= vntol + rel * x[i].abs())
                        && state.tolerance[i].is_finite()
                        && exact.residual[i].abs() <= state.tolerance[i]
                })
        }
    }

    fn transient(
        native: &mut Native,
        tables: &[DeviceSurrogate3D; 2],
        steps: usize,
    ) -> Result<(Vec<Vec<f64>>, NewtonCounters)> {
        let mut stage = Chain {
            devices: native,
            tables,
            input: 0.,
            k: 0.,
            history: [0.; STAGES],
            // Disjoint, initially zero native limiter histories in the host.
            first_slot: if steps == 0 { 0 } else { 2 * STAGES },
        };
        let (mut x, mut accepted) =
            SurrogateNewtonDriver::new(0, 20)?.solve(&mut stage, &[VDD, 0., VDD, 0.])?;
        let initial_calls = stage.devices.calls;
        let mut driver = SurrogateNewtonDriver::new(steps, 20)?;
        let mut trace = Vec::with_capacity(STEPS);
        stage.k = 1. / 2e-12;
        for n in 1..=STEPS {
            // 100 ps edges, 800 ps period, 60 complete switching cycles.
            let phase = (n % 400) as f64;
            stage.input = VDD * (phase / 50.).min(1.).min((250. - phase) / 50.).max(0.);
            stage.history = accepted.charge.map(|q| stage.k * q);
            (x, accepted) = driver.solve(&mut stage, &x)?;
            trace.push(x.clone());
        }
        let calls = stage.devices.calls - initial_calls;
        assert_eq!(calls, driver.counters.exact_evals * 2 * STAGES);
        eprintln!(
            "k={steps} {calls} exact device calls over {STEPS} timesteps, {:.4} sweeps/step, {:?}",
            driver.counters.exact_evals as f64 / STEPS as f64,
            driver.counters
        );
        Ok((trace, driver.counters))
    }

    // Run with cargo test --release -p zams-solve --lib surrogate::sky130 -- --ignored --nocapture
    // Requires cc, sha256sum, the pinned adapter in /tmp, and the SkyWater
    // cells/ and models/ trees under SKY130_MODELS or the local tier3 kit.
    #[test]
    #[ignore = "release microbenchmark requiring the compact Berkeley adapter and SKY130_MODELS"]
    fn sky130_bsim4_inverter_chain() -> Result<()> {
        let mut native = Native::start();
        let mut table = [fit(&mut native, 0), fit(&mut native, 1)];
        let setup = native.calls;
        eprintln!("offline sampling calls {setup}");
        for (p, t) in table.iter().enumerate() {
            check_device(&mut native, t, p);
        }
        latency(&mut native, &table[0]);
        let (baseline, exact) = transient(&mut native, &table, 0)?;
        let (trace, fast) = transient(&mut native, &table, 3)?;
        let reduction = exact.exact_evals as f64 / fast.exact_evals as f64;
        let max_mv = baseline
            .iter()
            .flatten()
            .zip(trace.iter().flatten())
            .map(|(a, b)| 1e3 * (a - b).abs())
            .fold(0., f64::max);
        let overall = (exact.exact_evals * 2 * STAGES) as f64
            / (setup + fast.exact_evals * 2 * STAGES) as f64;
        eprintln!("SKY130 inverter chain {reduction:.3}x fewer transient calls ({overall:.3}x including setup), max difference {max_mv:.2} mV ({max_mv:.6e} mV)");
        assert!(
            trace.iter().any(|x| x[STAGES - 1] > 1.7) && trace.iter().any(|x| x[STAGES - 1] < 0.1)
        );
        assert!(fast.one_pass_accepts * 10 > STEPS * 9, "{fast:?}");
        assert!(max_mv < 0.005);
        assert!(reduction >= 2.2 && overall >= 2.2);
        for (p, t) in table.iter_mut().enumerate() {
            super::tests::corrupt_native(t, |v| native.sample(p, v, 1, -1).0)?;
        }
        eprintln!("20% current corruption rejected 62/62 SKY130 candidates, recovered within 1 pV");
        Ok(())
    }
}
