//! Speculative MOS stamps and a Newton driver with a single acceptance path.
//!
//! Only the exact oracle can supply endpoint state (including charges and
//! limiter history). Interpolation error checks are scheduling hints, never
//! convergence tests. Neither a rejected stamp nor an inner iterate commits
//! state to the caller.
#![forbid(unsafe_code)]
// The solver integration is a separate change. Keep the driver and tables crate-private.
#![cfg_attr(not(test), allow(dead_code))]

use crate::dormancy::{ChargeStep, Curvature, DormancyManager};
use crate::linear::{self, Backend, Matrix};
use crate::{error, LocalStamp, Result};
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
    /// Intrinsic substrate current, excluding both physical junctions. The
    /// channel has no gate leakage. Is = -Id - Ib, also in reverse mode.
    pub ib: Field,
    /// Gate, drain, source, bulk. Each column sums to zero in this order.
    pub q: [Field; 4],
}

impl DevicePoint {
    fn finite(&self) -> bool {
        let valid = |f: &Field| {
            let [g, d, b] = f.gradient;
            f.value.is_finite() & g.is_finite() & d.is_finite() & b.is_finite()
        };
        valid(&self.id) && valid(&self.ib) && self.q.iter().all(valid)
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
pub(crate) struct SurrogateBank<T = DeviceSurrogate3D> {
    bins: BTreeMap<Geometry, usize>,
    tables: Vec<Option<T>>,
    last: Option<(Geometry, usize)>,
}

impl<T> Default for SurrogateBank<T> {
    fn default() -> Self {
        Self {
            bins: BTreeMap::new(),
            tables: Vec::new(),
            last: None,
        }
    }
}

impl<T> SurrogateBank<T> {
    #[inline]
    pub(crate) fn get_or_build(
        &mut self,
        key: Geometry,
        build: impl FnOnce() -> Option<T>,
    ) -> Option<&T> {
        // Adjacent instances often share a bin, including a failed fit.
        // Keep only a slot number across insertions into the dense store.
        if let Some((previous, slot)) = &self.last {
            if previous == &key {
                return self.tables[*slot].as_ref();
            }
        }
        let slot = *self.bins.entry(key).or_insert_with(|| {
            let slot = self.tables.len();
            self.tables.push(build());
            slot
        });
        self.last = Some((key, slot));
        self.tables[slot].as_ref()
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
        let id = compare(a.id, b.id, self.current, self.conductance).max(compare(
            a.ib,
            b.ib,
            self.current,
            self.conductance,
        ));
        a.q.into_iter().zip(b.q).fold(id, |worst, (x, y)| {
            worst.max(compare(x, y, self.charge, self.capacitance))
        })
    }
}

// Lanes are (Id-Is)/2, Qg, Qd, Qs, Ib. Each vertex holds the values and the seven
// partials indexed by a bit set (G=1, D=2, B=4). A cell reads eight shared
// vertices, 2.5 KiB total. No per-cell coefficient copies or per-query allocation.
type Lanes = [f64; 5];
type Weights = [f64; 4];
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
    bounds: Vec<Bounds>,
}

#[derive(Clone, Copy)]
struct Basis {
    value: Weights,
    derivative: Weights,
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
fn dot(w: Weights, [a, da, b, db]: Weights) -> f64 {
    (w[0] * a + w[1] * da) + (w[2] * b + w[3] * db)
}

#[inline]
fn contract(w: Weights, [a, da, b, db]: [Lanes; 4]) -> Lanes {
    std::array::from_fn(|i| dot(w, [a[i], da[i], b[i], db[i]]))
}

// Clamp the *cell index* at the last knot. Ordered comparisons against
// finite endpoints exclude NaN, infinities and out-of-domain coordinates.
#[inline]
fn interval(axis: &[f64], x: f64) -> Option<usize> {
    let &[lo, ref inner @ .., hi] = axis else {
        return None;
    };
    if !(lo <= x && x <= hi) {
        return None;
    }
    Some(match inner {
        [] => 0,
        [a] => usize::from(*a <= x),
        [a, b] => usize::from(*a <= x) + usize::from(*b <= x),
        _ => inner.partition_point(|&v| v <= x),
    })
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
    let mut v = [[0.; 5]; 8];
    let [gate, drain, source, _] = point.q;
    let odd = Field {
        value: point.id.value + 0.5 * point.ib.value,
        gradient: std::array::from_fn(|i| point.id.gradient[i] + 0.5 * point.ib.gradient[i]),
    };
    for (i, f) in [odd, gate, drain, source, point.ib].into_iter().enumerate() {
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
        v[D][4] = 0.;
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
                bounds: vec![Bounds::default(); (ng - 1) * (nd - 1) * (nb - 1)],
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
                    // A valid narrow interval can have unrepresentable
                    // reciprocal half-widths. Keep it screened in that case.
                    if bad && (mid - w[0]).recip().is_finite() && (w[1] - mid).recip().is_finite() {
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
        let mut residual = vec![[0_f64; 2]; self.usable.len()];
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
                        let (offset, slope) = shift(x[1], &self.axes[1]);
                        let fit = self.hermite(index, x);
                        for reverse in [false, true] {
                            let [g, d, b] = x;
                            let bias = if reverse {
                                [g + offset - d, -d, b + offset - d]
                            } else {
                                [g + offset, d, b + offset]
                            };
                            let fit = Self::orient(fit, slope, reverse);
                            let error = linear::all_finite(&bias)
                                .then(|| exact(bias))
                                .flatten()
                                .filter(DevicePoint::finite)
                                .filter(|_| fit.finite())
                                .map_or(f64::INFINITY, |p| limits.max_error(fit, p));
                            let side = usize::from(reverse);
                            self.max_error[side] = self.max_error[side].max(error);
                            for k in [Some(cell), neighbor].into_iter().flatten() {
                                residual[k][side] = residual[k][side].max(error);
                                self.usable[k][side] &= error <= 1.;
                            }
                        }
                    }
                    if self.usable[cell].contains(&true) {
                        let error = (0..2)
                            .filter(|&j| self.usable[cell][j])
                            .map(|j| residual[cell][j])
                            .fold(0., f64::max);
                        let bounds = self.cell_bounds(index, limits, error);
                        if bounds.finite() {
                            self.bounds[cell] = bounds;
                        } else {
                            self.usable[cell] = [false; 2];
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
    pub(crate) fn eval(&self, bias: Bias) -> Option<DevicePoint> {
        let (index, x, reverse, slope) = self.locate(bias)?;
        let point = Self::orient(self.hermite(index, x), slope, reverse);
        point.finite().then_some(point)
    }

    // Keep the cell coordinates and seam slope in the caller.
    #[inline(always)]
    fn locate(&self, [g, d, b]: Bias) -> Option<([usize; 3], Bias, bool, f64)> {
        let reverse = d < 0.;
        let (delta, slope) = shift(d.abs(), &self.axes[1]);
        let offset = d.min(0.) + delta;
        let x = [g - offset, d.abs(), b - offset];
        let mut index = [0; 3];
        for (i, a) in self.axes.iter().enumerate() {
            index[i] = interval(a, x[i])?;
        }
        if !self.usable[self.cell(index)][usize::from(reverse)] {
            return None;
        }
        Some((index, x, reverse, slope))
    }

    #[cfg(test)]
    fn interpolate(&self, index: [usize; 3], x: Bias, reverse: bool) -> DevicePoint {
        Self::orient(
            self.hermite(index, x),
            shift(x[1], &self.axes[1]).1,
            reverse,
        )
    }

    #[inline]
    fn hermite(&self, index: [usize; 3], x: Bias) -> [Lanes; 4] {
        let [g, d, b] = std::array::from_fn(|i| {
            let &[lo, hi] = self.axes[i][index[i]..].first_chunk().unwrap();
            Basis::new(lo, hi, x[i])
        });
        let ng = self.axes[0].len();
        let plane = ng * self.axes[1].len();
        let start = index[0] + ng * index[1] + plane * index[2];
        // Check each contiguous pair once. Values and all mixed partials
        // share the same four pairs, even on the last face of the grid.
        let pair = |i: usize| self.vertices[i..].first_chunk::<2>().unwrap();
        let planes = [
            [pair(start), pair(start + ng)],
            [pair(start + plane), pair(start + plane + ng)],
        ];
        let mut values = [[0.; 5]; 4];
        let mut dg = values;
        let mut dd = values;
        for k in 0..4 {
            let mut row = [[0.; 5]; 4];
            let mut gradient = row;
            for j in 0..4 {
                let [a, z] = planes[k / 2][j / 2];
                let m = (k % 2) * B + (j % 2) * D;
                let input = [a[m], a[m | G], z[m], z[m | G]];
                row[j] = contract(g.value, input);
                gradient[j] = contract(g.derivative, input);
            }
            values[k] = contract(d.value, row);
            dg[k] = contract(d.value, gradient);
            dd[k] = contract(d.derivative, row);
        }
        let value = contract(b.value, values);
        let gate = contract(b.value, dg);
        let drain = contract(b.value, dd);
        let bulk = contract(b.derivative, values);
        [value, gate, drain, bulk]
    }

    #[inline]
    fn orient([value, gate, drain, bulk]: [Lanes; 4], slope: f64, reverse: bool) -> DevicePoint {
        let sign = if reverse { -1. } else { 1. };
        let reference = if reverse { 1. - slope } else { slope };
        let field = |i: usize, factor: f64| Field {
            value: factor * value[i],
            gradient: [
                factor * gate[i],
                factor * (sign * drain[i] - reference * (gate[i] + bulk[i])),
                factor * bulk[i],
            ],
        };
        let odd = field(0, sign);
        let ib = field(4, 1.);
        let id = Field {
            value: odd.value - 0.5 * ib.value,
            gradient: std::array::from_fn(|i| odd.gradient[i] - 0.5 * ib.gradient[i]),
        };
        let qg = field(1, 1.);
        let qd = field(if reverse { 3 } else { 2 }, 1.);
        let qs = field(if reverse { 2 } else { 3 }, 1.);
        let qb = Field {
            value: -(qg.value + qd.value + qs.value),
            gradient: std::array::from_fn(|j| -(qg.gradient[j] + qd.gradient[j] + qs.gradient[j])),
        };
        DevicePoint {
            id,
            ib,
            q: [qg, qd, qs, qb],
        }
    }
}

// Directed enclosures are needed even in the change of basis. A rounded
// control polygon can lose all curvature to cancellation on a narrow cell.
#[derive(Clone, Copy)]
struct Interval(f64, f64);

impl Interval {
    fn point(x: f64) -> Self {
        Self(x, x)
    }

    fn minus(self, other: Self) -> Self {
        Self((self.0 - other.1).next_down(), (self.1 - other.0).next_up())
    }

    fn magnitude(self) -> f64 {
        if self.0.is_finite() && self.1.is_finite() {
            self.0.abs().max(self.1.abs())
        } else {
            f64::INFINITY
        }
    }

    fn bezier(self, [lo, dl, hi, dh]: [Self; 4]) -> [Self; 4] {
        let scale = |x: Self| {
            let a = if x.0 < 0. { self.1 } else { self.0 };
            let b = if x.1 < 0. { self.0 } else { self.1 };
            Self(
                ((x.0 * a).next_down() / 3.).next_down(),
                ((x.1 * b).next_up() / 3.).next_up(),
            )
        };
        let left = scale(dl);
        [
            lo,
            lo.minus(Self(-left.1, -left.0)),
            hi.minus(scale(dh)),
            hi,
        ]
    }
}

// All arguments here are nonnegative. Map arithmetic failures to a failed
// screen, including overflow followed by multiplication by zero.
fn up(x: f64) -> f64 {
    if x.is_finite() {
        x.next_up()
    } else {
        f64::INFINITY
    }
}

#[derive(Clone, Copy, Default, Debug)]
struct Bounds {
    i: f64,
    q: f64,
}

impl Bounds {
    fn finite(self) -> bool {
        self.i.is_finite() && self.q.is_finite()
    }

    fn plus(self, other: Self) -> Self {
        Self {
            i: up(self.i + other.i),
            q: up(self.q + other.q),
        }
    }

    fn maximum(bounds: &[Self]) -> Self {
        bounds.iter().fold(Self::default(), |a, b| Self {
            i: a.i.max(b.i),
            q: a.q.max(b.q),
        })
    }

    // Inflate for the observed grid mismatch in both value and slope,
    // converted to curvature units using the smallest interval. This is
    // extra headroom, not a proof about an unsampled black-box oracle.
    fn padded(self, limits: ErrorLimits, residual: f64, width: f64) -> Self {
        let pad = |value, slope| {
            let v = up(up(value * up(residual)) / width);
            let d = up(slope * up(residual));
            up(8. * up(up(v + d) / width))
        };
        self.plus(Self {
            i: pad(limits.current, limits.conductance),
            q: pad(limits.charge, limits.capacitance),
        })
    }
}

impl DeviceSurrogate3D {
    /// Upper bounds for the validated piecewise polynomial in *terminal*
    /// coordinates. Use only inside covered cells. Never infer an exact BSIM
    /// Hessian from samples. The exact endpoint still has to pass certification.
    pub(crate) fn curvature_bounds(&self) -> (f64, f64) {
        if !self.usable.iter().flatten().any(|&ok| ok) {
            return (f64::INFINITY, f64::INFINITY);
        }
        let bounds = Bounds::maximum(&self.bounds);
        (bounds.i, bounds.q)
    }

    // A quiet rail often lies exactly on a knot. Include all incident
    // cells, including the opposite orientation at d=0. One failed screen
    // permits prediction on the good side but forbids a sleep cube here.
    fn neighborhood(&self, index: [usize; 3], x: Bias, reverse: bool) -> (Bounds, f64) {
        let own = self.bounds[self.cell(index)];
        let mut margin = f64::INFINITY;
        let mut low = index;
        for j in 0..3 {
            let axis = &self.axes[j];
            if low[j] > 0 && x[j] == axis[low[j]] {
                low[j] -= 1;
            }
            if j != 1 || x[j] != 0. {
                margin = margin.min(x[j] - axis[low[j]]);
            }
            margin = margin.min(axis[index[j] + 1] - x[j]);
        }
        if low == index && x[1] != 0. {
            return (own, margin);
        }
        let mut local = own;
        for b in low[2]..=index[2] {
            for d in low[1]..=index[1] {
                for g in low[0]..=index[0] {
                    let k = self.cell([g, d, b]);
                    if !self.usable[k][usize::from(reverse)]
                        || (x[1] == 0. && self.usable[k] != [true; 2])
                    {
                        return (own, 0.);
                    }
                    local = Bounds::maximum(&[local, self.bounds[k]]);
                }
            }
        }
        (local, margin)
    }

    fn cell_bounds(&self, index: [usize; 3], limits: ErrorLimits, residual: f64) -> Bounds {
        let width: [Interval; 3] = std::array::from_fn(|j| {
            let a = &self.axes[j];
            Interval::point(a[index[j] + 1]).minus(Interval::point(a[index[j]]))
        });
        let seam = index[1] == 0 && self.axes[1][0] == 0.;
        let ng = self.axes[0].len();
        let plane = ng * self.axes[1].len();
        let start = index[0] + ng * index[1] + plane * index[2];
        let lane = |l: usize| {
            let mut net: [Interval; 64] = std::array::from_fn(|k| {
                let v = start + (k >> 1 & 1) + ng * (k >> 3 & 1) + plane * (k >> 5);
                let m = (k & 1) | (k >> 1 & 2) | (k >> 2 & 4);
                Interval::point(self.vertices[v][m][l])
            });
            // Apply the 1-D Hermite -> Bernstein map along each fiber.
            let strides = [1, 4, 16];
            for (s, w) in strides.into_iter().zip(width) {
                for k in (0..64).filter(|k| k / s % 4 == 0) {
                    let row = w.bezier(std::array::from_fn(|j| net[k + j * s]));
                    for (j, value) in row.into_iter().enumerate() {
                        net[k + j * s] = value;
                    }
                }
            }
            // Bernstein basis functions are nonnegative and sum to one.
            // A pure second derivative has coefficients 6 Δ²/h² and a
            // mixed one 9 Δ_i Δ_j/(h_i h_j). Bound the full absolute sum.
            let mut total = 0.;
            for (i, s) in strides.into_iter().enumerate() {
                let delta = |k: usize| net[k + s].minus(net[k]);
                let hi = width[i].0;
                for (j, t) in strides.into_iter().enumerate().skip(i) {
                    let mut max = 0_f64;
                    for k in 0..64 {
                        if k / s % 4 < 3 && (k + s) / t % 4 < 3 {
                            max = max.max(delta(k + t).minus(delta(k)).magnitude());
                        }
                    }
                    let factor = if i == j { 6. } else { 18. };
                    let hessian = up(up(up(max * factor) / hi) / width[j].0);
                    // Each bias is a difference of two terminals (row
                    // 1-norm 2). In the seam, shift' in [-1/6,1/2] gives
                    // row norm <= 7/3 in either orientation.
                    total = up(total + up(hessian * if seam { 9. } else { 4. }));
                }
                if seam && i != 1 {
                    // Hessian of the coordinate map itself. |shift''| <= 2/h_d.
                    let max = (0..64)
                        .filter(|k| k / s % 4 < 3)
                        .map(|k| delta(k).magnitude())
                        .fold(0., f64::max);
                    total = up(total + up(up(up(24. * max) / hi) / width[1].0));
                }
            }
            total
        };
        // Include both reconstructed source current and dependent bulk charge.
        Bounds {
            i: up(lane(0) + lane(4)),
            q: up(up(lane(1) + lane(2)) + lane(3)),
        }
        .padded(
            limits,
            residual,
            width.into_iter().map(|w| w.0).fold(f64::INFINITY, f64::min),
        )
    }
}

/// Bulk-to-diffusion voltage, positive in forward bias. Slopes use that
/// same signed voltage. Source and drain may have different layout areas.
#[derive(Clone, Copy, Debug)]
pub(crate) struct JunctionPoint {
    pub i: f64,
    pub g: f64,
    pub q: f64,
    pub c: f64,
}

impl JunctionPoint {
    fn finite(&self) -> bool {
        [self.i, self.g, self.q, self.c]
            .into_iter()
            .all(f64::is_finite)
    }

    fn interpolate(self, right: Self, basis: Basis) -> Self {
        let current = [self.i, self.g, right.i, right.g];
        let charge = [self.q, self.c, right.q, right.c];
        Self {
            i: dot(basis.value, current),
            g: dot(basis.derivative, current),
            q: dot(basis.value, charge),
            c: dot(basis.derivative, charge),
        }
    }
}

pub(crate) struct JunctionTable {
    axis: Vec<f64>,
    points: Vec<JunctionPoint>,
    bounds: Vec<Option<Bounds>>,
}

impl JunctionTable {
    pub fn build(
        axis: Vec<f64>,
        limits: ErrorLimits,
        mut exact: impl FnMut(f64) -> Option<JunctionPoint>,
    ) -> Option<Self> {
        if !limits.valid()
            || axis.len() < 2
            || axis.windows(2).any(|w| {
                let h = w[1] - w[0];
                h <= 0. || !h.is_finite() || !h.recip().is_finite()
            })
        {
            return None;
        }
        let points = axis
            .iter()
            .map(|&v| exact(v).filter(JunctionPoint::finite))
            .collect::<Option<Vec<_>>>()?;
        let bounds = axis
            .windows(2)
            .zip(points.windows(2))
            .map(|(x, p)| {
                let (lo, hi) = (x[0], x[1]);
                let (left, right) = (p[0], p[1]);
                let mut residual = 0_f64;
                let mid = lo.midpoint(hi);
                for v in [lo.midpoint(mid), mid, mid.midpoint(hi)] {
                    let a = left.interpolate(right, Basis::new(lo, hi, v));
                    let b = exact(v).filter(JunctionPoint::finite)?;
                    if !a.finite() {
                        return None;
                    }
                    residual = residual
                        .max((a.i - b.i).abs() / limits.current)
                        .max((a.g - b.g).abs() / limits.conductance)
                        .max((a.q - b.q).abs() / limits.charge)
                        .max((a.c - b.c).abs() / limits.capacitance);
                }
                if residual > 1. {
                    return None;
                }
                let h = Interval::point(hi).minus(Interval::point(lo));
                let curvature = |a, da, b, db| {
                    let [a, b, c, d] = h.bezier([a, da, b, db].map(Interval::point));
                    let delta = c.minus(b);
                    let max = delta
                        .minus(b.minus(a))
                        .magnitude()
                        .max(d.minus(c).minus(delta).magnitude());
                    // Both terminals can move. 4 * max |d²f/dv²|.
                    up(up(up(24. * max) / h.0) / h.0)
                };
                let bound = Bounds {
                    i: curvature(left.i, left.g, right.i, right.g),
                    q: curvature(left.q, left.c, right.q, right.c),
                }
                .padded(limits, residual, h.0);
                bound.finite().then_some(bound)
            })
            .collect::<Vec<_>>();
        bounds.iter().any(Option::is_some).then_some(Self {
            axis,
            points,
            bounds,
        })
    }

    fn eval(&self, v: f64) -> Option<(JunctionPoint, Bounds, f64)> {
        let axis = &self.axis;
        let k = interval(axis, v)?;
        let mut bound = self.bounds[k]?;
        let mut left = axis[k];
        if k > 0 && v == left {
            if let Some(other) = self.bounds[k - 1] {
                bound = Bounds::maximum(&[bound, other]);
                left = axis[k - 1];
            }
        }
        let p = self.points[k].interpolate(self.points[k + 1], Basis::new(axis[k], axis[k + 1], v));
        p.finite()
            .then_some((p, bound, (v - left).min(axis[k + 1] - v)))
    }
}

/// Conductances from the configured instance, including multipliers and
/// body gmin. Pin order D G S B Di Si Bi SB DB. No port equivalents here.
#[derive(Clone, Copy, Debug)]
pub(crate) struct BodyNetwork {
    pub gd: f64,
    pub gs: f64,
    pub gbps: f64,
    pub gbpd: f64,
    pub gbpb: f64,
    pub gbsb: f64,
    pub gbdb: f64,
}

impl BodyNetwork {
    fn branches(self) -> [(usize, usize, f64); 7] {
        [
            (0, 4, self.gd),
            (2, 5, self.gs),
            (6, 7, self.gbps),
            (6, 8, self.gbpd),
            (3, 6, self.gbpb),
            (3, 7, self.gbsb),
            (3, 8, self.gbdb),
        ]
    }
}

pub(crate) struct IntrinsicBridge {
    pub channel: DeviceSurrogate3D,
    pub junctions: [JunctionTable; 2], // source, drain
    pub pmos: bool,
}

// Assemble on the stack, including during certification. Complete the
// dependent rows before exposing any of a prediction to the caller.
struct Rows<const N: usize> {
    f: [f64; N],
    q: [f64; N],
    jf: [[f64; N]; N],
    jq: [[f64; N]; N],
}

impl IntrinsicBridge {
    /// Sample a configured nine-row instance without limiting, bypass or
    /// history. Both geometries can use the same fit for the same model bin
    /// and junction layout. Unsupported gate leakage fails qualification.
    pub fn build(
        pmos: bool,
        axes: [Vec<f64>; 3],
        junction_axis: Vec<f64>,
        limits: ErrorLimits,
        max_vertices: usize,
        mut oracle: impl FnMut([f64; 9]) -> Option<LocalStamp>,
    ) -> Option<(Self, BodyNetwork)> {
        let sign = if pmos { -1. } else { 1. };
        let mut sample = |x: [f64; 9]| {
            let stamp = oracle(x.map(|v| sign * v))?;
            stamp.validate(9, true).ok()?;
            (stamp.dq_dt.is_empty() && stamp.f[1] == 0. && stamp.jf[9..18] == [0.; 9])
                .then_some(stamp)
        };
        let zero = sample([0.; 9])?;
        let network = BodyNetwork {
            gd: -zero.jf[4],
            gs: -zero.jf[2 * 9 + 5],
            gbps: -zero.jf[6 * 9 + 7],
            gbpd: -zero.jf[6 * 9 + 8],
            gbpb: -zero.jf[3 * 9 + 6],
            gbsb: -zero.jf[3 * 9 + 7],
            gbdb: -zero.jf[3 * 9 + 8],
        };
        if network.branches().iter().any(|&(_, _, g)| g <= 0.) {
            return None;
        }
        // Bias-dependent access resistances cannot be pulled outside the fit.
        let mut sample = |x| {
            let stamp = sample(x)?;
            network
                .branches()
                .into_iter()
                .all(|(a, z, g)| {
                    stamp.jf[9 * a + z] == -g
                        && stamp.jf[9 * z + a] == -g
                        && stamp.jq[9 * a + z] == 0.
                        && stamp.jq[9 * z + a] == 0.
                })
                .then_some(stamp)
        };
        let channel = DeviceSurrogate3D::build(axes, limits, 0, max_vertices, |[g, d, b]| {
            // Short each junction and access resistor at the sampling point.
            // Di and Si now see only the channel. Recover Ib by conservation,
            // avoiding subtraction of potentially large linear body currents.
            let stamp = sample([d, g, 0., b, d, 0., b, 0., d])?;
            let current = |row: usize| {
                let j = &stamp.jf[row * 9..];
                // Differentiate along the shorted terminals, avoiding
                // cancellation with the large series diagonal.
                let gd = if row == 4 {
                    -(j[1] + j[5] + j[6])
                } else {
                    j[4]
                };
                Field {
                    value: sign * stamp.f[row],
                    gradient: [j[1], gd, j[6]],
                }
            };
            let id = current(4);
            let source = current(5);
            let ib = Field {
                value: -(id.value + source.value),
                gradient: std::array::from_fn(|k| -(id.gradient[k] + source.gradient[k])),
            };
            let q = [1, 4, 5, 6].map(|row| {
                let j = &stamp.jq[9 * row..];
                Field {
                    value: sign * stamp.q[row],
                    gradient: [j[1], j[4] + j[8], j[6]],
                }
            });
            Some(DevicePoint { id, ib, q })
        })?;
        if !channel.usable.iter().flatten().any(|&ok| ok) {
            return None;
        }
        let mut junction = |row: usize, diffusion: usize, axis| {
            JunctionTable::build(axis, limits, |v| {
                // Short all five body resistors. The off-diagonal gives
                // the junction slope without the two body conductances.
                let s = sample([0., 0., 0., v, 0., 0., v, v, v])?;
                Some(JunctionPoint {
                    i: sign * s.f[row],
                    g: -s.jf[9 * row + diffusion],
                    q: sign * s.q[row],
                    c: -s.jq[9 * row + diffusion],
                })
            })
        };
        let junctions = [
            junction(7, 5, junction_axis.clone())?,
            junction(8, 4, junction_axis)?,
        ];
        Some((
            Self {
                channel,
                junctions,
                pmos,
            },
            network,
        ))
    }

    pub fn curvature_bounds(&self) -> (f64, f64) {
        let (i, q) = self.channel.curvature_bounds();
        let mut total = Bounds { i, q };
        for table in &self.junctions {
            let mut peak = Bounds::default();
            for &b in table.bounds.iter().flatten() {
                peak = Bounds::maximum(&[peak, b]);
            }
            total = total.plus(peak);
        }
        (total.i, total.q)
    }

    /// The only approximation is intrinsic. Neither a step coefficient nor
    /// accepted charge may enter the model bin or its lookup coordinates.
    pub fn stamp<const N: usize>(
        &self,
        x: [f64; N],
        network: Option<BodyNetwork>,
        out: &mut LocalStamp,
    ) -> Option<Curvature> {
        let (rows, curvature) = self.assemble(x, network)?;
        rows.f.as_slice().clone_into(&mut out.f);
        rows.q.as_slice().clone_into(&mut out.q);
        rows.jf.as_flattened().clone_into(&mut out.jf);
        rows.jq.as_flattened().clone_into(&mut out.jq);
        out.dq_dt.clear();
        Some(curvature)
    }

    fn assemble<const N: usize>(
        &self,
        x: [f64; N],
        network: Option<BodyNetwork>,
    ) -> Option<(Rows<N>, Curvature)> {
        let (d, s, b, sb, db) = match (N, network) {
            (4, None) => (0, 2, 3, 3, 3),
            (9, Some(_)) => (4, 5, 6, 7, 8),
            _ => return None,
        };
        if !linear::all_finite(&x) {
            return None;
        }
        let sign = if self.pmos { -1. } else { 1. };
        let bias = [1, d, b].map(|j| sign * (x[j] - x[s]));
        let (index, u, reverse, slope) = self.channel.locate(bias)?;
        let channel = DeviceSurrogate3D::orient(self.channel.hermite(index, u), slope, reverse);
        if !channel.finite() {
            return None;
        }
        let (mut bounds, mut margin) = self.channel.neighborhood(index, u, reverse);
        let mut out = Rows {
            f: [0.; N],
            q: [0.; N],
            jf: [[0.; N]; N],
            jq: [[0.; N]; N],
        };
        // All channel rows share a source reference. The two polarity
        // signs cancel in the terminal Jacobians.
        let branch = |row: usize, field: Field, y: &mut [f64; N], jac: &mut [[f64; N]; N]| {
            y[row] += sign * field.value;
            y[s] -= sign * field.value;
            for (col, slope) in [1, d, b].into_iter().zip(field.gradient) {
                jac[row][col] += slope;
                jac[row][s] -= slope;
                jac[s][col] -= slope;
                jac[s][s] += slope;
            }
        };
        branch(d, channel.id, &mut out.f, &mut out.jf);
        branch(b, channel.ib, &mut out.f, &mut out.jf);
        for (row, field) in [1, d, b]
            .into_iter()
            .zip([channel.q[0], channel.q[1], channel.q[3]])
        {
            branch(row, field, &mut out.q, &mut out.jq);
        }
        let mut two_pin = |a: usize, z: usize, i: f64, g: f64, q: f64, c: f64| {
            for (row, factor) in [(a, 1.), (z, -1.)] {
                out.f[row] += factor * i;
                out.q[row] += factor * q;
                out.jf[row][a] += factor * g;
                out.jf[row][z] -= factor * g;
                out.jq[row][a] += factor * c;
                out.jq[row][z] -= factor * c;
            }
        };
        for (table, (a, z)) in self.junctions.iter().zip([(sb, s), (db, d)]) {
            let (point, local, distance) = table.eval(sign * (x[a] - x[z]))?;
            margin = margin.min(distance);
            bounds = bounds.plus(local);
            two_pin(a, z, sign * point.i, point.g, sign * point.q, point.c);
        }
        if let Some(network) = network {
            for (a, z, g) in network.branches() {
                if !g.is_finite() || g <= 0. {
                    return None;
                }
                two_pin(a, z, g * (x[a] - x[z]), g, 0., 0.);
            }
        }
        // The last row is the negative prefix sum in the same order as
        // LocalStamp::validate. Thus every finite column sums to exact zero.
        for (values, jac) in [(&mut out.f, &mut out.jf), (&mut out.q, &mut out.jq)] {
            values[N - 1] = -values[..N - 1].iter().sum::<f64>();
            jac[N - 1] = std::array::from_fn(|j| -jac[..N - 1].iter().map(|r| r[j]).sum::<f64>());
            if !linear::all_finite(values) || !linear::all_finite(jac.as_flattened()) {
                return None;
            }
        }
        if !bounds.finite() {
            return None;
        }
        // Bias infinity norm grows by at most 7/3 (including reversal).
        // Leave headroom for forming the bias differences. A domain
        // boundary may predict, but cannot seed a local sleep cube.
        let scale = x.iter().map(|v| v.abs()).fold(1., f64::max);
        let radius_v = (margin * 0.25 - 32. * f64::EPSILON * scale)
            .next_down()
            .max(0.);
        Some((
            out,
            Curvature {
                l_i: bounds.i,
                l_q: bounds.q,
                radius_v,
            },
        ))
    }
}

/// A predictor cache is anchored on the C¹ law whose curvature is known.
/// The native law is checked independently at the proposed endpoint.
pub(crate) struct BridgeTrial<'a, const N: usize> {
    pub bridge: &'a IntrinsicBridge,
    pub network: Option<BodyNetwork>,
    pub x: [f64; N],
    pub step: ChargeStep,
}

impl<const N: usize> BridgeTrial<'_, N> {
    pub fn predict(
        &self,
        cache: &mut DormancyManager<N>,
        device: usize,
        tol: f64,
        out: &mut LocalStamp,
    ) -> Result<f64> {
        cache.evaluate_step(device, self.x, self.step, tol, out, |s| {
            let curvature = self
                .bridge
                .stamp(self.x, self.network, s)
                .ok_or_else(|| error("outside qualified intrinsic bridge"))?;
            Ok(Some(curvature))
        })?;
        Ok(cache.pending_bound(device).unwrap_or(0.))
    }

    /// Check the full row budget before accepting a prediction. Use the
    /// measured, unlimited oracle discrepancy at this very point, never
    /// substitute validation-grid residuals for an oracle error bound.
    pub fn certify(
        &self,
        exact: &LocalStamp,
        predicted: &LocalStamp,
        dormancy: f64,
        tol: f64,
    ) -> Option<f64> {
        if !self.step.valid()
            || !tol.is_finite()
            || tol <= 0.
            || !dormancy.is_finite()
            || dormancy < 0.
        {
            return None;
        }
        let limit = (0.1 * tol).next_down();
        if dormancy > limit {
            return None;
        }
        let (table, _) = self.bridge.assemble(self.x, self.network)?;
        let discrepancy = |stamp: &LocalStamp| {
            if stamp.f.len() != N
                || stamp.q.len() != N
                || stamp.jf.len() != N * N
                || stamp.jq.len() != N * N
                || !stamp.dq_dt.is_empty()
                || !linear::all_finite(&stamp.f)
                || !linear::all_finite(&stamp.q)
                || !linear::all_finite(&stamp.jf)
                || !linear::all_finite(&stamp.jq)
            {
                return None;
            }
            // Both inputs are finite. A difference can overflow but cannot
            // be NaN, so monotone outward rounding commutes with max.
            let delta = |a: &[f64], b: &[f64]| {
                up(a.iter()
                    .zip(b)
                    .map(|(x, y)| (x - y).abs())
                    .fold(0., f64::max))
            };
            Some(up(
                delta(&stamp.f, &table.f) + up(self.step.0[0] * delta(&stamp.q, &table.q))
            ))
        };
        let oracle = discrepancy(exact)?;
        if oracle > limit {
            return None;
        }
        let total = up(dormancy.max(discrepancy(predicted)?) + oracle);
        (total <= limit).then_some(total)
    }
}

/// Companion equation J dx = -r. The input history is the weighted sum
/// of accepted charges in amperes. Build a fresh Schur complement for
/// every stage, including a change in a0 with identical I,Q,G,C.
#[derive(Clone, Debug)]
pub(crate) struct Companion<const N: usize> {
    pub residual: [f64; N],
    pub jacobian: [[f64; N]; N],
}

impl<const N: usize> Companion<N> {
    pub fn new(stamp: &LocalStamp, a0: f64, history: &[f64; N]) -> Option<Self> {
        if !matches!(N, 4 | 9) || !a0.is_finite() || a0 < 0. || !stamp.dq_dt.is_empty() {
            return None;
        }
        stamp.validate(N, false).ok()?;
        let result = Self {
            residual: std::array::from_fn(|i| stamp.f[i] + (a0 * stamp.q[i] + history[i])),
            jacobian: std::array::from_fn(|i| {
                std::array::from_fn(|j| {
                    let k = i * N + j;
                    stamp.jf[k] + a0 * stamp.jq[k]
                })
            }),
        };
        result.finite().then_some(result)
    }

    fn finite(&self) -> bool {
        linear::all_finite(&self.residual) && linear::all_finite(self.jacobian.as_flattened())
    }

    /// Pivot only in the private 5x5 block. The top four rows become the
    /// port system. Keep the last five rows for exact back-substitution.
    pub fn condense(mut self) -> Option<Self> {
        for k in 4..N {
            let pivot = (k..N).max_by(|&a, &b| {
                self.jacobian[a][k]
                    .abs()
                    .total_cmp(&self.jacobian[b][k].abs())
            })?;
            self.jacobian.swap(k, pivot);
            self.residual.swap(k, pivot);
            let d = self.jacobian[k][k];
            if !d.is_normal() {
                return None;
            }
            for v in &mut self.jacobian[k] {
                *v /= d;
            }
            self.residual[k] /= d;
            for i in 0..N {
                if i == k {
                    continue;
                }
                let multiplier = self.jacobian[i][k];
                for j in 0..N {
                    self.jacobian[i][j] -= multiplier * self.jacobian[k][j];
                }
                self.residual[i] -= multiplier * self.residual[k];
            }
        }
        self.finite().then_some(self)
    }

    pub fn expand(&self, ports: [f64; 4]) -> [f64; N] {
        std::array::from_fn(|i| {
            if i < 4 {
                return ports[i];
            }
            (0..4).fold(-self.residual[i], |r, j| r - self.jacobian[i][j] * ports[j])
        })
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

/// A predictor may update speculative caches, never native limiter or
/// charge history. The caller commits only the exact returned state.
pub(crate) trait NewtonSystem {
    type State;

    fn surrogate(&mut self, x: &[f64]) -> Option<Linearization>;
    fn exact(&mut self, x: &[f64]) -> Result<(Linearization, Self::State)>;

    /// A condensed system solves only the ports and expands the update
    /// into the full iterate before testing convergence.
    fn order(&self, full: usize) -> usize {
        full
    }
    fn advance(&self, x: &[f64], stamp: &Linearization) -> Result<Vec<f64>> {
        stamp.step(x)
    }

    /// Require the exact correction at *every* proposed endpoint, including
    /// the seed and exact continuations after a failed prediction.
    fn check_correction(&self) -> bool {
        false
    }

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
            system.save_trial();
            if let Some(x) = self.predict(system, seed) {
                if let Ok(solution) = self.solve_exact(system, x, true) {
                    return Ok(solution);
                }
            }
            // A failed probe, tangent or continuation says nothing about
            // convergence from the original seed and limiter history.
            system.restore_trial();
            self.counters.exact_fallbacks += 1;
        }
        self.solve_exact(system, seed.to_vec(), false)
    }

    fn predict(&mut self, system: &mut impl NewtonSystem, seed: &[f64]) -> Option<Vec<f64>> {
        let mut prediction = None;
        for _ in 0..self.steps {
            let x = prediction.as_deref().unwrap_or(seed);
            let stamp = system.surrogate(x)?;
            if !stamp.valid(system.order(x.len())) {
                return None;
            }
            let next = system.advance(x, &stamp).ok()?;
            if next.len() != seed.len() || !linear::all_finite(&next) {
                return None;
            }
            prediction = Some(next);
            self.counters.surrogate_steps += 1;
        }
        prediction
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
            if !exact.valid(system.order(x.len())) {
                return Err(error("invalid exact Newton stamp"));
            }
            let advance = || {
                let next = system.advance(&x, &exact)?;
                if next.len() != x.len() || !linear::all_finite(&next) {
                    return Err(error("invalid expanded Newton update"));
                }
                Ok(next)
            };
            let next = if (predicted && pass == 0) || system.check_correction() {
                // A sub-abstol residual can still move a weak node by volts.
                // Test the exact correction, keeping the sampled endpoint on
                // success and reusing the solve for continuation on a miss.
                let next = advance()?;
                if system.accepts(&next, Some(&x), &exact, &state) {
                    if predicted && pass == 0 {
                        self.counters.one_pass_accepts += 1;
                    } else if predicted {
                        self.counters.exact_fallbacks += 1;
                    }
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
                advance()?
            };
            previous = Some(std::mem::replace(&mut x, next));
        }
        Err(error("exact Newton iteration budget exhausted"))
    }
}

// Narrow adapter for integration benchmarks. Keep the model bin, fitting
// policy, solver state and speculative driver out of the public solver API.
#[doc(hidden)]
pub struct SurrogateProbe(IntrinsicBridge, BodyNetwork);

impl LocalStamp {
    #[doc(hidden)]
    pub fn surrogate_probe(
        axes: [Vec<f64>; 3],
        junction: Vec<f64>,
        [current, conductance, charge, capacitance]: [f64; 4],
        max_vertices: usize,
        oracle: impl FnMut([f64; 9]) -> Option<Self>,
    ) -> Option<SurrogateProbe> {
        let limits = ErrorLimits {
            current,
            conductance,
            charge,
            capacitance,
        };
        let (bridge, network) =
            IntrinsicBridge::build(false, axes, junction, limits, max_vertices, oracle)?;
        Some(SurrogateProbe(bridge, network))
    }
}

impl SurrogateProbe {
    pub fn grid(&self) -> (&[Vec<f64>; 3], &[Vertex], &[[bool; 2]]) {
        let t = &self.0.channel;
        (&t.axes, &t.vertices, &t.usable)
    }

    pub fn eval(&self, x: Bias) -> Option<[[f64; 4]; 6]> {
        let DevicePoint {
            id,
            ib,
            q: [g, d, s, b],
        } = self.0.channel.eval(x)?;
        Some([id, ib, g, d, s, b].map(|f| {
            let [g, d, b] = f.gradient;
            [f.value, g, d, b]
        }))
    }

    pub fn stamp(&self, x: [f64; 9], out: &mut LocalStamp) -> Option<f64> {
        Some(self.0.stamp(x, Some(self.1), out)?.radius_v)
    }

    pub fn certify(
        &self,
        x: [f64; 9],
        h: f64,
        exact: &LocalStamp,
        predicted: &LocalStamp,
        dormancy: f64,
        tol: f64,
    ) -> Option<f64> {
        BridgeTrial {
            bridge: &self.0,
            network: Some(self.1),
            x,
            step: ChargeStep::euler(h),
        }
        .certify(exact, predicted, dormancy, tol)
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
            ib: Field::default(),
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
        assert!(bank
            .get_or_build(other, || panic!("duplicate failed fit"))
            .is_none());
        assert!(bank.get_or_build(key, || panic!("lost bin")).is_some());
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

    fn diode(v: f64, scale: f64) -> JunctionPoint {
        let i = scale * v * (1. + v * v);
        let g = scale * (1. + 3. * v * v);
        JunctionPoint {
            i,
            g,
            q: 1e-10 * i,
            c: 1e-10 * g,
        }
    }

    fn bridge() -> IntrinsicBridge {
        IntrinsicBridge {
            channel: table(),
            junctions: [1e-6, 3e-6].map(|scale| {
                JunctionTable::build(vec![-2., -0.7, -0.1, 0.2, 0.8], LIMITS, |v| {
                    Some(diode(v, scale))
                })
                .unwrap()
            }),
            pmos: false,
        }
    }

    const NETWORK: BodyNetwork = BodyNetwork {
        gd: 1.1,
        gs: 1.7,
        gbps: 0.02,
        gbpd: 0.03,
        gbpb: 0.04,
        gbsb: 0.05,
        gbdb: 0.06,
    };
    const BIAS: [f64; 9] = [0.301, 0.43, 0.002, -0.12, 0.295, 0.001, -0.13, -0.14, -0.11];

    #[test]
    fn bernstein_enclosure_covers_mixed_partials_reversal_and_diode_extrema() {
        let cubic = load_line(1.);
        let (li, _) = cubic.curvature_bounds();
        // d³+d at d=1, with D and S moving in opposite directions.
        assert!((24. ..24.001).contains(&li), "{li:e}");
        let t = bridge();
        for (diode, scale) in t.junctions.iter().zip([1e-6, 3e-6]) {
            assert!(diode.eval(-2.).unwrap().1.i >= 4. * 6. * 2. * scale);
            for (k, &v) in diode.axis.iter().enumerate().skip(1).take(3) {
                let left = diode.points[k - 1]
                    .interpolate(diode.points[k], Basis::new(diode.axis[k - 1], v, v));
                let right = diode.eval(v).unwrap().0;
                assert_eq!(
                    [left.i, left.g, left.q, left.c],
                    [right.i, right.g, right.q, right.c]
                );
            }
            assert!(diode.eval(-2.01).is_none());
        }
        let bad = JunctionTable::build(vec![-1., 0., 1.], LIMITS, |v| {
            (v != -0.25).then(|| diode(v, 1e-6))
        })
        .unwrap();
        assert!(bad.eval(-0.2).is_none());
        assert!(bad.eval(0.2).is_some());
        assert!(bad.eval(f64::NAN).is_none());

        // Check local infinity-norm bounds, including the chain rule in
        // both halves of the shifted first interval and all dependent rows.
        let (li, lq) = t.curvature_bounds();
        for d in [0.295, 0.051, -0.027, -0.155] {
            let mut x = BIAS;
            x[4] = d;
            let mut anchor = LocalStamp::default();
            let cert = t.stamp(x, Some(NETWORK), &mut anchor).unwrap();
            assert!(cert.l_i <= li && cert.l_q <= lq && cert.radius_v > 0.);
            let delta = 0.4 * cert.radius_v;
            for mask in 0..512 {
                let y = std::array::from_fn::<_, 9, _>(|k| {
                    x[k] + if mask & (1 << k) == 0 { delta } else { -delta }
                });
                let mut next = LocalStamp::default();
                t.stamp(y, Some(NETWORK), &mut next).unwrap();
                for (a, b, l) in [
                    (&anchor.jf, &next.jf, cert.l_i),
                    (&anchor.jq, &next.jq, cert.l_q),
                ] {
                    for (left, right) in a.as_chunks::<9>().0.iter().zip(b.as_chunks::<9>().0) {
                        let change = left
                            .iter()
                            .zip(right)
                            .map(|(x, y)| (x - y).abs())
                            .sum::<f64>();
                        assert!(
                            change <= delta * l,
                            "d={d} change={change:e} bound={:e}",
                            delta * l
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn nine_row_shadow_covers_every_skip_at_shared_knots() -> Result<()> {
        use crate::dormancy::{DormancyConfig, DormancyMode};
        let key = Geometry::new(62, 1.1e-6, 0.16e-6, 1, 300.15).unwrap();
        let mut bank = SurrogateBank::<IntrinsicBridge>::default();
        let bridge = bank.get_or_build(key, || Some(bridge())).unwrap();
        let mut x = [0., 0.7, 0., 0., 0., 0., 0., -0.1, -0.1];
        let mut stamp = LocalStamp::default();
        let certificate = bridge.stamp(x, Some(NETWORK), &mut stamp).unwrap();
        assert!(certificate.radius_v > 0.);
        let manager = |mode| {
            DormancyManager::new(
                1,
                DormancyConfig {
                    mode,
                    ..Default::default()
                },
            )
        };
        let mut live = manager(DormancyMode::Enabled)?;
        let mut shadow = manager(DormancyMode::Shadow)?;
        for n in 0..24 {
            if n == 8 {
                x[4] = -1e-9;
            }
            if n == 16 {
                x[4] = 1e-9;
            }
            let step = ChargeStep::euler(if n % 2 == 0 { 1e-9 } else { 1e-10 });
            let trial = BridgeTrial {
                bridge,
                network: Some(NETWORK),
                x,
                step,
            };
            let live_cost = trial.predict(&mut live, 0, 1e-8, &mut stamp)?;
            let audit_cost = trial.predict(&mut shadow, 0, 1e-8, &mut stamp)?;
            assert_eq!(live_cost.to_bits(), audit_cost.to_bits());
            live.on_step_accepted();
            shadow.on_step_accepted();
            assert_eq!(live.stats(0).skipped_evals, shadow.stats(0).eligible_evals);
        }
        assert_eq!(live.stats(0).skipped_evals, 20);
        assert_eq!(shadow.stats(0).false_sleeps, 0);
        assert_eq!(shadow.stats(0).exact_evals, 24);
        Ok(())
    }

    #[test]
    fn intrinsic_bridge_jacobian_and_current_step_schur_match_full_rows() -> Result<()> {
        let t = bridge();
        let mut stamp = LocalStamp::default();
        t.stamp(BIAS, Some(NETWORK), &mut stamp).unwrap();
        for (a, b, g) in NETWORK.branches() {
            assert!((stamp.jf[9 * a + b] + g).abs() < 2e-15);
            assert!((stamp.jf[9 * b + a] + g).abs() < 2e-15);
        }
        for col in 0..9 {
            let [lo, hi] = [-1e-6, 1e-6].map(|h| {
                let mut y = BIAS;
                y[col] += h;
                let mut s = LocalStamp::default();
                t.stamp(y, Some(NETWORK), &mut s).unwrap();
                s
            });
            for (a, b, j, tol) in [
                (&lo.f, &hi.f, &stamp.jf, 1e-9),
                (&lo.q, &hi.q, &stamp.jq, 1e-23),
            ] {
                for row in 0..9 {
                    assert!(((b[row] - a[row]) / 2e-6 - j[9 * row + col]).abs() < tol);
                }
            }
        }
        let mut prior = None;
        for a0 in [0., 1e10, 4e10, 16e10] {
            let history = std::array::from_fn(|i| -a0 * stamp.q[i] * 0.993);
            let full = Companion::new(&stamp, a0, &history).unwrap();
            let reduced = full.clone().condense().unwrap();
            assert_ne!(prior, Some(reduced.jacobian[0][0]));
            prior = Some(reduced.jacobian[0][0]);
            let solve = |n: usize, system: &Companion<9>| -> Result<Vec<f64>> {
                let mut matrix = Matrix::new(n);
                let mut rhs = vec![0.; n];
                for (i, v) in rhs.iter_mut().enumerate() {
                    *v = -system.residual[i];
                    for (j, &v) in system.jacobian[i][..n].iter().enumerate() {
                        matrix.add(i, j, v);
                    }
                    if i < 4 {
                        matrix.add(i, i, 0.1);
                    }
                }
                Ok(linear::solve(&matrix, &rhs, &Backend::Auto)?.0)
            };
            let reference = solve(9, &full)?;
            let ports = solve(4, &reduced)?;
            let dx = reduced.expand(ports.try_into().unwrap());
            for (a, b) in reference.iter().zip(dx) {
                assert!((a - b).abs() < 2e-15);
            }
        }
        let mut zero = LocalStamp::default();
        zero.clear(9);
        assert!(Companion::new(&zero, 0., &[0.; 9])
            .unwrap()
            .condense()
            .is_none());
        assert!(t.stamp(BIAS, None, &mut zero).is_none());
        assert!(t.stamp([0.; 4], Some(NETWORK), &mut zero).is_none());
        Ok(())
    }

    #[test]
    fn whole_device_dormancy_rebuilds_companions_and_wakes_on_any_pin() -> Result<()> {
        use crate::dormancy::{DormancyConfig, DormancyMode};
        let bridge = bridge();
        let mut cache = DormancyManager::new(
            1,
            DormancyConfig {
                mode: DormancyMode::Enabled,
                min_quiet_steps: 2,
                drift_budget: 1e-6,
                ..Default::default()
            },
        )?;
        let mut stamp = LocalStamp::default();
        let mut trial = BridgeTrial {
            bridge: &bridge,
            network: Some(NETWORK),
            x: BIAS,
            step: ChargeStep::euler(1e-10),
        };
        let tol = 1e-8;
        for _ in 0..3 {
            trial.predict(&mut cache, 0, tol, &mut stamp)?;
            cache.on_step_accepted();
        }
        let restart = cache.checkpoint();
        assert!(restart.is_dormant(0));
        let base = stamp.clone();
        for h in [1e-10, 2.5e-11, 6.25e-12] {
            trial.step = ChargeStep::euler(h);
            let bound = trial.predict(&mut cache, 0, tol, &mut stamp)?;
            assert_eq!(bound, 0.);
            assert_eq!(cache.stats(0).exact_evals, 3);
            let history = std::array::from_fn(|k| -base.q[k] / h);
            let rebuilt = Companion::<9>::new(&stamp, h.recip(), &history).unwrap();
            let direct = Companion::new(&base, h.recip(), &history).unwrap();
            assert_eq!(rebuilt.jacobian, direct.jacobian);
            assert_eq!(rebuilt.residual, direct.residual);
            cache.on_step_accepted();
        }
        assert_eq!(cache.stats(0).skipped_evals, 3);
        trial.x[7] += 1e-8;
        let bound = trial.predict(&mut cache, 0, tol, &mut stamp)?;
        assert!(bound > 0. && bound < 0.1 * tol);
        let mut oracle = LocalStamp::default();
        bridge.stamp(trial.x, trial.network, &mut oracle).unwrap();
        assert!(trial.certify(&oracle, &stamp, bound, tol).unwrap() <= 0.1 * tol);
        oracle.f[6] += tol;
        assert!(trial.certify(&oracle, &stamp, bound, tol).is_none());
        for pin in 0..9 {
            cache.restore(&restart);
            let mut x = BIAS;
            x[pin] += 0.02;
            cache.evaluate(0, x, 1e-10, tol, &mut stamp, |s| {
                s.clear(9);
                s.f[pin] = 42.;
                Ok(None)
            })?;
            assert_eq!(stamp.f[pin], 42.);
            assert_eq!(cache.stats(0).skipped_evals, 0);
            assert_eq!(cache.stats(0).wakeups_by_voltage, 1);
            assert!(!cache.is_dormant(0));
        }
        Ok(())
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

        fn surrogate(&mut self, x: &[f64]) -> Option<Linearization> {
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

        fn surrogate(&mut self, x: &[f64]) -> Option<Linearization> {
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
    // The original benchmark uses rbodymod=0 and tnoimod=0, equal
    // junction areas, and no external series resistances. Check that
    // the descriptor really collapsed all seven private nodes before use.
    const HOST: &str = r#"
#define main ax_bench_main
#include "bsim4_ecl_ax_bench.c"
#undef main
int main(int argc, char **argv) {
    assert(argc==3);
    Model m=load(argv[1],argv[2],false);
    // Also time the unmodified foundry bins with the stock 16-lane AX fixture.
    int cpu=-1;
    double runs[7];
    for (int i=0;i<7;i++) runs[i]=1e9*timed(&m,1,true,&cpu);
    qsort(runs,7,sizeof(double),compare);
    fprintf(stderr,"Stock TT 16-lane AX forced misses, median %.2f ns/device\n",runs[3]);
    OsdiSimParas params={0};
    // Keep an unmodified card for the real nine-row geometry. The flat
    // comparison has the same unequal junction areas but no series nodes.
    Model stock=load(argv[1],argv[2],false);
    unsigned char *dev[2], *body[2], *flat[2];
    for (int p=0;p<2;p++) {
        body[p]=device(&stock,p,300.15,3);
        bool *ties=(bool *)(body[p]+stock.d->collapsed_offset);
        for (int i=0;i<7;i++) assert(ties[i]==(i==2 || i==3));
        set(&m,m.card[p],NULL,"tnoimod",0);
        OsdiInitInfo model={0};
        m.d->setup_model(NULL,m.card[p],&params,&model);
        assert(!model.flags && !model.num_errors);
        for (int variant=0;variant<2;variant++) {
            dev[p]=calloc(1,m.d->instance_size);
            set(&m,m.card[p],dev[p],"w",1.1e-6);
            set(&m,m.card[p],dev[p],"l",0.16e-6);
            set(&m,m.card[p],dev[p],"rbodymod",0);
            set(&m,m.card[p],dev[p],"ad",3e-13);
            set(&m,m.card[p],dev[p],"as",variant ? 3e-13 : 4e-13);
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
            if (!variant) flat[p]=dev[p];
        }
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
        if (n==-4 || n==-9) {
            // Whole-device, unlimited, stateless exact F/Q/G/C at physical
            // volts. Fold only the pins proven collapsed at instance setup.
            int rows=-n;
            const int wide[]={0,1,2,3,4,5,1,1,6,7,8};
            const int *map=rows==9 ? wide : pin;
            Model *model=rows==9 ? &stock : &m;
            double x[9], v[PINS], data[180]={0};
            assert(fread(x,sizeof(double),rows,stdin)==(size_t)rows);
            for (int i=0;i<PINS;i++) v[i]=x[map[i]];
            Result r={0};
            BatchLane l=lane(model,p,rows==9 ? body[p] : flat[p],v,&r);
            model->batch(&l,1,&params,0.,ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|
                CALC_REACT_RESIDUAL|CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN,1);
            assert(!l.ret);
            for (int q=0;q<2;q++) {
                for (int i=0;i<PINS;i++) data[q*rows+map[i]]+=r.y[q*PINS+i];
                for (int j=0;j<NJ;j++) {
                    OsdiNodePair e=model->d->jacobian_entries[j].nodes;
                    data[2*rows+q*rows*rows+rows*map[e.node_1]+map[e.node_2]]
                        +=r.y[BASE+q*NJ+j];
                }
            }
            assert(fwrite(data,2*rows*(1+rows)*sizeof(double),1,stdout)==1);
            fflush(stdout);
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
            let dir = std::env::temp_dir().join(format!(
                "surrogate-{}-{:?}",
                std::process::id(),
                std::thread::current().id()
            ));
            fs::DirBuilder::new().mode(0o700).create(&dir).unwrap();
            let library = dir.join("bsim4.osdi");
            let osdi = root.join("../zams-osdi");
            let pinned = std::env::temp_dir().join("bsim4_ecl_v37_compact.osdi");
            if pinned.is_file() {
                fs::copy(pinned, &library).unwrap();
            } else {
                // Rebuild from the repository's hash-checked Berkeley
                // sources when the pinned binary is not in this run's TMPDIR.
                assert!(Command::new("python3")
                    .arg("-B")
                    .arg(osdi.join("pdk/prepare_bsim4_ecl.py"))
                    .args(["--march", "x86-64"])
                    .arg(root.join("../../../../osdi"))
                    .arg(&library)
                    .status()
                    .unwrap()
                    .success());
            }
            let hash = Command::new("sha256sum").arg(&library).output().unwrap();
            assert!(
                hash.status.success()
                    && [
                        b"b6c8034fdcd9a804f6cdee922160ab7d254ab577c93d84fe3899c44c06482846 ",
                        b"25b90073cf5f48990f362cc13e4834b0bf913117a56e2d73844a07e56d00f0b8 "
                    ]
                    .iter()
                    .any(|digest| hash.stdout.starts_with(*digest))
            );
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

        fn whole<const N: usize>(&mut self, p: usize, x: [f64; N]) -> LocalStamp {
            assert!(matches!(N, 4 | 9) && p < 2);
            self.request([p as f64, 0., 0., 0., -(N as f64), 0.]);
            self.child
                .stdin
                .as_mut()
                .unwrap()
                .write_all(x.map(f64::to_ne_bytes).as_flattened())
                .unwrap();
            let mut bytes = [[0; 8]; 180];
            self.child
                .stdout
                .as_mut()
                .unwrap()
                .read_exact(bytes[..2 * N * (1 + N)].as_flattened_mut())
                .unwrap();
            let data = bytes.map(f64::from_ne_bytes);
            self.calls += 1;
            let stamp = LocalStamp {
                f: data[..N].to_vec(),
                q: data[N..2 * N].to_vec(),
                jf: data[2 * N..2 * N + N * N].to_vec(),
                jq: data[2 * N + N * N..2 * N * (1 + N)].to_vec(),
                ..Default::default()
            };
            stamp.validate(N, true).unwrap();
            stamp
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
                    ib: Field::default(),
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
        assert_eq!(std::mem::size_of_val(local.vertices.as_slice()), 30 * 1024);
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
            "SKY130 TT F/Q + Jacobians, median 7 x {n}, ns/device: exact {:.2}, full grid {:.2} ({:.2}x), 30 KiB local {:.2}",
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

        fn surrogate(&mut self, x: &[f64]) -> Option<Linearization> {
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

    fn fit_bridge(native: &mut Native, p: usize) -> (IntrinsicBridge, BodyNetwork) {
        let gates = [-0.12, -0.02, -1e-4, 1e-4]
            .into_iter()
            .chain((1..60).map(|k| f64::from(k) * 0.03))
            .chain([1.7999, 1.8001, 1.83, 1.92])
            .collect();
        let drains = [0., 1e-10, 1e-8, 1e-7, 1e-6, 1e-4, 0.001, 0.004, 0.01]
            .into_iter()
            .chain((1..=15).map(|k| f64::from(k) * 0.02))
            .chain((7..=20).map(|k| f64::from(k) * 0.05))
            .chain((11..=17).map(|k| f64::from(k) * 0.1))
            .chain([1.79, 1.7999, 1.8001, 1.82, 1.95])
            .collect();
        let bulk = vec![-0.012, -1e-4, 1e-4, 0.012, 0.12];
        let mut junctions: Vec<_> = (-110..=10).map(|k| f64::from(k) * 0.02 + 0.01).collect();
        junctions.extend([-1.8001, -1.7999, -1e-5, 1e-5]);
        junctions.sort_by(f64::total_cmp);
        let (bridge, body) = IntrinsicBridge::build(
            p == 1,
            [gates, drains, bulk],
            junctions,
            LIMITS,
            18_000,
            |x| Some(native.whole(p, x)),
        )
        .unwrap();
        let (li, lq) = bridge.curvature_bounds();
        assert!(li.is_normal() && lq.is_normal());
        let ch = &bridge.channel;
        eprintln!(
            "TT {p} intrinsic vertices {}, usable {}/{}, curvature ({li:e}, {lq:e}), {body:?}",
            ch.vertices.len(),
            ch.usable.iter().filter(|v| v[0]).count(),
            ch.usable.len()
        );
        // Hold out both orientations, asymmetric junction voltages, nonzero
        // access drops, and unequal body potentials. Compare every matrix cell.
        for (g, d) in [
            (0.117, 1.62),
            (1.344, 0.115),
            (0.751, 0.68),
            (0.413, -0.006),
        ] {
            let sign = if p == 0 { 1. } else { -1. };
            let x = [d + 0.001, g, 0.0007, -0.002, d, 0., 0.001, 0.003, -0.004].map(|v| v * sign);
            check_bridge(native, p, &bridge, Some(body), x);
            check_bridge(native, p, &bridge, None, [x[0], x[1], x[2], x[3]]);
        }
        (bridge, body)
    }

    fn check_bridge<const N: usize>(
        native: &mut Native,
        p: usize,
        bridge: &IntrinsicBridge,
        network: Option<BodyNetwork>,
        x: [f64; N],
    ) {
        let exact = native.whole(p, x);
        let mut stamp = LocalStamp::default();
        let cert = bridge.stamp(x, network, &mut stamp).unwrap();
        assert!(cert.l_i > 0. && cert.l_q > 0. && cert.radius_v > 0.);
        for (a, b, limit) in [
            (&stamp.f, &exact.f, LIMITS.current),
            (&stamp.q, &exact.q, LIMITS.charge),
            (&stamp.jf, &exact.jf, LIMITS.conductance),
            (&stamp.jq, &exact.jq, LIMITS.capacitance),
        ] {
            for (j, (u, v)) in a.iter().zip(b).enumerate() {
                assert!(
                    (u - v).abs() <= limit,
                    "TT {p} {x:?} entry {j} fit {u:e} exact {v:e}"
                );
            }
        }
    }

    use crate::dormancy::{DormancyConfig, DormancyMode};

    // Twenty independent device jobs per sweep. Only the test host pipe
    // serializes native calls. Fold all contributions in fixed device order.
    const OUTPUTS: usize = 10;
    const DEVICES: usize = OUTPUTS * 2;
    const N_STEPS: usize = 240;
    // Two drain and two gate stamps can share one output row. Allocate
    // only the absolute floor, even if the relative term is much larger.
    const SHARE: f64 = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES[1] / 4.;

    type Bins = [(IntrinsicBridge, BodyNetwork); 2];

    #[derive(Clone, Debug, PartialEq)]
    struct Accepted<const N: usize> {
        x: Vec<f64>,
        q: Vec<[f64; N]>,
        caches: Vec<DormancyManager<N>>,
    }

    impl<const N: usize> Accepted<N> {
        fn checkpoint(&self) -> Self {
            Self {
                x: self.x.clone(),
                q: self.q.clone(),
                caches: self
                    .caches
                    .iter()
                    .map(DormancyManager::checkpoint)
                    .collect(),
            }
        }

        fn initial(fast: bool) -> Result<Self> {
            let mode = if fast {
                DormancyMode::Enabled
            } else {
                DormancyMode::Off
            };
            let cfg = DormancyConfig {
                mode,
                ..Default::default()
            };
            let mut x = Vec::new();
            for i in 0..OUTPUTS {
                x.push(if i % 2 == 0 { VDD } else { 0. });
            }
            if N == 9 {
                for id in 0..DEVICES {
                    let rail = VDD * (id % 2) as f64;
                    x.extend([x[id / 2], rail, rail, rail, rail]);
                }
            }
            Ok(Self {
                x,
                q: vec![[0.; N]; DEVICES],
                caches: vec![DormancyManager::new(1, cfg)?; DEVICES],
            })
        }
    }

    struct PhaseChain<'a, const N: usize> {
        native: &'a mut Native,
        bins: &'a Bins,
        workers: usize,
        input: f64,
        a0: f64,
        accepted: &'a Accepted<N>,
        trial: Vec<DormancyManager<N>>,
        reduced: Vec<Companion<N>>,
        predicting: bool,
    }

    struct PhaseEndpoint<const N: usize> {
        q: Vec<[f64; N]>,
        balanced: bool,
        certified: bool,
        error: f64,
    }

    impl<const N: usize> PhaseChain<'_, N> {
        fn sweep(&mut self, x: &[f64], exact: bool) -> Result<(Linearization, PhaseEndpoint<N>)> {
            let a0 = self.a0;
            let bins = self.bins;
            let input = self.input;
            let accepted = self.accepted;
            let native = std::sync::Mutex::new(&mut *self.native);
            let mut stamps = vec![None; DEVICES];
            linear::parallel_indexed_jobs(
                self.trial.iter_mut().zip(stamps.iter_mut()),
                self.workers,
                |id, (cache, result)| {
                    let i = id / 2;
                    let p = id % 2;
                    let rail = VDD * p as f64;
                    let gate = if i == 0 { input } else { x[i - 1] };
                    let pins = std::array::from_fn(|j| match j {
                        0 => x[i],
                        1 => gate,
                        2 | 3 => rail,
                        _ => x[OUTPUTS + id * 5 + j - 4],
                    });
                    let trial = BridgeTrial {
                        bridge: &bins[p].0,
                        network: (N == 9).then_some(bins[p].1),
                        x: pins,
                        step: ChargeStep([a0, -a0, 0.]),
                    };
                    let mut stamp = LocalStamp::default();
                    let mut budget = None;
                    if exact {
                        stamp = native.lock().unwrap().whole(p, pins);
                        if a0 > 0. && cache.enabled() {
                            let mut estimate = LocalStamp::default();
                            if let Ok(bound) = trial.predict(cache, 0, SHARE, &mut estimate) {
                                budget = trial.certify(&stamp, &estimate, bound, SHARE);
                            }
                        }
                    } else if trial.predict(cache, 0, SHARE, &mut stamp).is_err() {
                        // A failed cell wakes this entire device. Count the
                        // native miss, including in speculative sweeps.
                        stamp = native.lock().unwrap().whole(p, pins);
                    }
                    let history = accepted.q[id].map(|q| -a0 * q);
                    let full = Companion::new(&stamp, a0, &history)
                        .ok_or_else(|| error("bad companion"))?;
                    let reduced = full
                        .clone()
                        .condense()
                        .ok_or_else(|| error("bad private block"))?;
                    *result = Some((stamp, full, reduced, budget));
                    Ok(())
                },
            )?;
            let [rel, abs, _] = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES;
            let mut endpoint = PhaseEndpoint {
                q: Vec::new(),
                balanced: true,
                certified: true,
                error: 0.,
            };
            let mut residual = vec![0.; OUTPUTS];
            let mut jacobian = Matrix::new(OUTPUTS);
            let mut raw = [0.; OUTPUTS];
            let mut scale = [0.; OUTPUTS];
            for i in 0..OUTPUTS {
                raw[i] = a0 * LOAD * (x[i] - accepted.x[i]);
                residual[i] = raw[i];
                scale[i] = raw[i].abs();
                jacobian.add(i, i, a0 * LOAD);
            }
            self.reduced.clear();
            for (id, stamp) in stamps.into_iter().enumerate() {
                let (s, full, reduced, budget) = stamp.unwrap();
                endpoint.q.push(s.q[..].try_into().unwrap());
                if self.predicting && exact {
                    if let Some(cost) = budget {
                        endpoint.error = endpoint.error.max(cost);
                    } else {
                        endpoint.certified = false;
                    }
                }
                // Test original KCL on every private node and every shared
                // electrical row. The Schur residual alone is insufficient.
                let magnitude = |j: usize| s.f[j].abs() + (full.residual[j] - s.f[j]).abs();
                for (j, r) in full.residual.iter().enumerate().skip(4) {
                    endpoint.balanced &= r.abs() <= abs + rel * magnitude(j);
                }
                let i = id / 2;
                for j in 0..=usize::from(i > 0) {
                    let row = i - j;
                    raw[row] += full.residual[j];
                    scale[row] += magnitude(j);
                    residual[row] += reduced.residual[j];
                    jacobian.add(row, i, reduced.jacobian[j][0]);
                    if i > 0 {
                        jacobian.add(row, i - 1, reduced.jacobian[j][1]);
                    }
                }
                self.reduced.push(reduced);
            }
            endpoint.balanced &= raw.iter().zip(scale).all(|(r, m)| r.abs() <= abs + rel * m);
            self.predicting = !exact;
            Ok((Linearization { residual, jacobian }, endpoint))
        }
    }

    impl<const N: usize> NewtonSystem for PhaseChain<'_, N> {
        type State = PhaseEndpoint<N>;
        fn surrogate(&mut self, x: &[f64]) -> Option<Linearization> {
            self.sweep(x, false).ok().map(|(l, _)| l)
        }
        fn exact(&mut self, x: &[f64]) -> Result<(Linearization, Self::State)> {
            self.sweep(x, true)
        }
        fn restore_trial(&mut self) {
            self.trial.clone_from(&self.accepted.caches);
            self.predicting = false;
        }
        fn order(&self, _: usize) -> usize {
            OUTPUTS
        }
        fn check_correction(&self) -> bool {
            true
        }
        fn advance(&self, x: &[f64], stamp: &Linearization) -> Result<Vec<f64>> {
            let mut next = stamp.step(&x[..OUTPUTS])?;
            if N == 9 {
                for (id, local) in self.reduced.iter().enumerate() {
                    let i = id / 2;
                    let gate = if i == 0 { 0. } else { next[i - 1] - x[i - 1] };
                    let delta = local.expand([next[i] - x[i], gate, 0., 0.]);
                    for &d in &delta[4..] {
                        next.push(x[next.len()] + d);
                    }
                }
            }
            Ok(next)
        }
        fn accepts(
            &self,
            next: &[f64],
            previous: Option<&[f64]>,
            _: &Linearization,
            state: &Self::State,
        ) -> bool {
            let [rel, _, vntol] = crate::CircuitBuilder::DEFAULT_NEWTON_TOLERANCES;
            // The same 10 nV update cap on both trajectories resolves
            // the requested 0.005 mV waveform comparison on a long chain.
            state.balanced
                && state.certified
                && state.error <= 0.1 * SHARE
                && previous
                    .unwrap()
                    .iter()
                    .zip(next)
                    .all(|(x, y)| (x - y).abs() <= (vntol + rel * x.abs()).min(1e-8))
        }
    }

    #[derive(Debug, PartialEq)]
    struct PhaseRun<const N: usize> {
        trace: Vec<Vec<u64>>,
        final_state: Accepted<N>,
        counters: NewtonCounters,
        calls: usize,
        peak: f64,
    }

    fn phase_run<const N: usize>(
        native: &mut Native,
        bins: &Bins,
        workers: usize,
        fast: bool,
        restart: bool,
        periods: usize,
    ) -> Result<PhaseRun<N>> {
        let mut accepted = Accepted::<N>::initial(fast)?;
        let mut driver = SurrogateNewtonDriver::new(0, 20)?;
        let mut trace = Vec::new();
        let mut peak = 0_f64;
        let mut start = native.calls;
        for n in 0..=N_STEPS * periods {
            let phase = n % N_STEPS;
            let ramp = |at: i32| ((phase as f64 - f64::from(at)) / 25.).clamp(0., 1.);
            let input = VDD * (ramp(20) - ramp(128));
            let a0 = match (n, phase) {
                (0, _) => 0.,
                (_, 11) => 1e12,
                (_, 12) => 4e12,
                _ => 2.5e11,
            };
            if n == 1 {
                driver = SurrogateNewtonDriver::new(if fast { 3 } else { 0 }, 20)?;
                start = native.calls;
            }
            if restart && n == 10 {
                assert!(accepted.caches.iter().any(|m| m.is_dormant(0)));
                let image = accepted.checkpoint();
                assert_eq!(accepted, image);
                // Reject an unbalanced trial after a real voltage wake,
                // speculative cache writes and a native Q evaluation.
                let mut reject = PhaseChain {
                    native,
                    bins,
                    workers,
                    input,
                    a0,
                    accepted: &accepted,
                    trial: accepted.caches.clone(),
                    reduced: Vec::new(),
                    predicting: false,
                };
                let mut kicked = image.x.clone();
                kicked[0] -= 0.05;
                reject.surrogate(&kicked).unwrap();
                let (_, draft) = reject.exact(&kicked)?;
                assert!(!draft.balanced);
                assert_ne!(draft.q, image.q);
                assert_ne!(reject.trial, image.caches);
                for m in &mut reject.trial {
                    m.on_step_reject();
                }
                reject.restore_trial();
                assert_eq!(reject.trial, image.caches);
                assert_eq!(accepted, image);
                accepted = image;
            }
            let mut chain = PhaseChain {
                native,
                bins,
                workers,
                input,
                a0,
                accepted: &accepted,
                trial: accepted.caches.clone(),
                reduced: Vec::new(),
                predicting: false,
            };
            let (x, state) = driver.solve(&mut chain, &accepted.x)?;
            assert!(state.balanced && state.certified && state.error <= 0.1 * SHARE);
            peak = peak.max(state.error);
            for cache in &mut chain.trial {
                cache.on_step_accepted();
            }
            let mut record = x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
            record.extend(state.q.as_flattened().iter().map(|v| v.to_bits()));
            trace.push(record);
            accepted = Accepted {
                x,
                q: state.q,
                caches: chain.trial,
            };
        }
        Ok(PhaseRun {
            trace,
            final_state: accepted,
            counters: driver.counters,
            calls: native.calls - start,
            peak,
        })
    }

    fn verify_phase<const N: usize>(
        native: &mut Native,
        bins: &Bins,
        periods: usize,
        setup: usize,
    ) -> Result<()> {
        let baseline = phase_run::<N>(native, bins, 1, false, false, periods)?;
        let fast = phase_run::<N>(native, bins, 1, true, false, periods)?;
        let mut max_mv = 0_f64;
        let mut swing = [VDD, 0.];
        for (a, b) in baseline.trace.iter().zip(&fast.trace) {
            for j in 0..OUTPUTS {
                max_mv = max_mv.max(1e3 * (f64::from_bits(a[j]) - f64::from_bits(b[j])).abs());
            }
            let last = f64::from_bits(b[OUTPUTS - 1]);
            swing = [swing[0].min(last), swing[1].max(last)];
        }
        let skips: u64 = fast
            .final_state
            .caches
            .iter()
            .map(|m| m.stats(0).skipped_evals)
            .sum();
        eprintln!("{N} rows: {} / {} exact calls, {skips} dormant skips, max {max_mv:.2} mV ({max_mv:e} mV), swing {swing:?}, peak {:e}, {:?}",fast.calls,baseline.calls,fast.peak,fast.counters);
        assert!(swing[0] < 0.1 && swing[1] > 1.7);
        assert!(max_mv < 0.0001);
        assert!(fast.peak > 0. && fast.peak < 0.1 * SHARE);
        assert!(fast.counters.one_pass_accepts >= 20);
        assert!(skips >= 2900 && fast.calls * 9 < baseline.calls * 5);
        assert_eq!(baseline.calls, baseline.counters.exact_evals * DEVICES);
        if periods == 1 {
            assert_eq!(fast.calls, 9200);
            assert_eq!(baseline.calls, if N == 4 { 17080 } else { 17180 });
            for workers in [4, 8, 20] {
                let replay = phase_run::<N>(native, bins, workers, true, true, 1)?;
                assert!(replay.calls >= fast.calls + DEVICES); // rejected sweep
                assert_eq!(fast.counters, replay.counters);
                assert_eq!(fast.peak.to_bits(), replay.peak.to_bits());
                assert_eq!(fast.final_state, replay.final_state);
                assert_eq!(fast.trace.len(), replay.trace.len());
                for (n, (a, b)) in fast.trace.iter().zip(&replay.trace).enumerate() {
                    assert_eq!(a, b, "{workers} workers at step {n}");
                }
            }
        } else {
            // Charge the entire two-bin fit to each topology independently.
            assert!(fast.calls + setup < baseline.calls);
        }
        Ok(())
    }

    #[test]
    #[ignore = "release whole-device bridge benchmark requiring Berkeley BSIM4 and SKY130_MODELS"]
    fn sky130_phase2_composed_dormancy() -> Result<()> {
        let mut native = Native::start();
        let bins = [fit_bridge(&mut native, 0), fit_bridge(&mut native, 1)];
        let setup = native.calls;
        eprintln!("TT bridge build and held-out verification {setup} native calls");
        for periods in [1, 48] {
            verify_phase::<4>(&mut native, &bins, periods, setup)?;
            verify_phase::<9>(&mut native, &bins, periods, setup)?;
        }
        Ok(())
    }

    // Run with cargo test --release -p zams-solve --lib surrogate::sky130 -- --ignored --nocapture
    // Requires cc, sha256sum, the pinned adapter in TMPDIR or build inputs, and the SkyWater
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
