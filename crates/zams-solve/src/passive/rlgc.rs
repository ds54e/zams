//! Uniform single and coupled transmission lines. Each end has one differential
//! terminal pair per conductor. Port order is near conductors, then far conductors.
mod cascade;
mod minors;
mod modal;
pub use modal::ModalLine;

use super::{
    segmented::{Segmented, WaveTap, MAX_SECTIONS},
    PassiveModel,
};
use crate::detmath;
use crate::{error, CircuitBuilder, Complex64 as C, Node, Result, Tline};
use std::{f64::consts::TAU, ops::RangeInclusive, sync::Arc};

/// Per-unit-length matrices in row-major order (1 to 4 conductors). All
/// matrices use the same length unit as `length`. Frequencies are in Hz.
#[derive(Clone, Debug, PartialEq)]
pub struct RlgcLine {
    pub length: f64,
    pub r: Vec<f64>,
    pub l: Vec<f64>,
    pub g: Vec<f64>,
    pub c: Vec<f64>,
    /// Series impedance increment (1+j) Rs sqrt(f).
    pub rs: Option<Vec<f64>>,
    /// Shunt conductance increment Gd f.
    pub gd: Option<Vec<f64>>,
}

/// Wideband dielectric with logarithmically distributed Debye relaxation rates.
/// `RlgcLine::c` is C_inf. `delta_c` is C(0) - C_inf in the same units.
/// At s = j 2πf its contribution to C is delta_c times
/// log((f_high + jf)/(f_low + jf)) / log(f_high/f_low).
#[derive(Clone, Debug)]
pub struct DjordjevicSarkar {
    pub f_low: f64,
    pub f_high: f64,
    pub delta_c: Vec<f64>,
}

impl DjordjevicSarkar {
    fn validate(&self, m: usize) -> Result<()> {
        if !(self.f_low > 0. && self.f_high > self.f_low && self.f_high.is_finite()) {
            return Err(error(
                "expected finite dielectric corners 0 < f_low < f_high",
            ));
        }
        validate_matrix("delta_c", &self.delta_c, m, false)
    }

    fn dispersion(&self, f: f64) -> C {
        let (lo, hi) = (self.f_low, self.f_high);
        let width = hi - lo;
        let log_ratio = |a: f64, b: f64| {
            let q = (a - b) / b;
            if q.is_finite() {
                detmath::log1p(q)
            } else {
                detmath::log(a) - detmath::log(b)
            }
        };
        let span = log_ratio(hi, lo);
        let scale = f.max(lo);
        let (x, y) = (lo / scale, f / scale);
        // Separate scales keep the angle difference accurate both far above
        // the band and for adjacent floating-point corner frequencies.
        let top = f.max(hi);
        let angle = detmath::atan2(y * (width / top), x * (hi / top) + y * (f / top));
        let q = width / scale;
        let re = if q < 1e150 {
            0.5 * detmath::log1p(q * (hi / scale + x) / (x * x + y * y))
        } else {
            log_ratio(top, scale) + detmath::log(detmath::hypot(hi / top, f / top))
                - detmath::log(detmath::hypot(x, y))
        };
        C::new(re / span, -angle / span)
    }
}

fn validate_matrix(name: &str, a: &[f64], m: usize, strict: bool) -> Result<()> {
    if a.len() != m * m {
        return Err(error(format!(
            "RLGC-SHAPE {name} matrix must be {m}x{m} [entries={}]",
            a.len()
        )));
    }
    // Use one-based conductor indices, as on MTL model cards.
    if let Some(k) = a.iter().position(|v| !v.is_finite()) {
        return Err(error(format!(
            "RLGC-COEFFICIENT {name} matrix must be finite [{name}{}{}={:e}]",
            k / m + 1,
            k % m + 1,
            a[k]
        )));
    }
    let requirement = if strict {
        "positive definite"
    } else {
        "positive semidefinite"
    };
    // Bound the row sum with a power of two greater than the number
    // of off-diagonals. Keep exact minors if dominance isn't certain.
    let bound = m.next_power_of_two() as f64;
    let mut dominant = true;
    for i in 0..m {
        let d = a[i * m + i];
        let row = i + 1;
        if d < 0. || (strict && d == 0.) {
            return Err(error(format!(
                "RLGC-DEFINITENESS {name} matrix must be {requirement} [{name}{row}{row}={d:e}]"
            )));
        }
        for j in 0..i {
            let (lower, upper) = (a[i * m + j], a[j * m + i]);
            if lower != upper {
                let col = j + 1;
                return Err(error(format!(
                    "RLGC-SYMMETRY {name} matrix must be symmetric [{name}{row}{col}={lower:e}, {name}{col}{row}={upper:e}]"
                )));
            }
            dominant &= bound * lower.abs() <= d.min(a[j * m + j]);
        }
    }
    if !dominant && !minors::definite(a, m, strict) {
        return Err(error(format!(
            "RLGC-DEFINITENESS {name} matrix must be {requirement} [conductors={m}]"
        )));
    }
    Ok(())
}

fn validate_reference(z0: f64) -> Result<()> {
    if !z0.is_finite() || z0 <= 0. {
        return Err(error(format!(
            "RLGC-Z0 reference impedance must be finite and positive [Z0={z0:e}]"
        )));
    }
    Ok(())
}

// Keep the flight-phase samples and resolve the first interval down to
// the RC corner, even if a wider refit needs more than the usual 16 octaves.
fn refine_low_frequencies(hz: &mut Vec<f64>, corner: f64) {
    let first = hz[1];
    let mut octaves = 16;
    while first.is_finite() && first * detmath::powi(2_f64, -octaves) > corner {
        octaves += 1;
    }
    hz.splice(
        1..1,
        (1..=octaves)
            .rev()
            .map(|k| first * detmath::powi(2_f64, -k)),
    );
}

impl RlgcLine {
    pub fn single(length: f64, r: f64, l: f64, g: f64, c: f64) -> Self {
        Self {
            length,
            r: vec![r],
            l: vec![l],
            g: vec![g],
            c: vec![c],
            rs: None,
            gd: None,
        }
    }

    fn validate(&self) -> Result<usize> {
        let m = (1..=4)
            .find(|m| m * m == self.r.len())
            .ok_or_else(|| error("expected one to four RLGC conductors"))?;
        if !self.length.is_finite() || self.length <= 0. {
            return Err(error(format!(
                "RLGC-LENGTH line length must be finite and positive [length={:e}]",
                self.length
            )));
        }
        validate_matrix("R", &self.r, m, false)?;
        validate_matrix("L", &self.l, m, true)?;
        validate_matrix("G", &self.g, m, false)?;
        validate_matrix("C", &self.c, m, true)?;
        if let Some(rs) = &self.rs {
            validate_matrix("Rs", rs, m, false)?;
        }
        if let Some(gd) = &self.gd {
            validate_matrix("Gd", gd, m, false)?;
        }
        Ok(m)
    }

    fn scalar_impedance_delay(&self) -> Result<(f64, f64)> {
        // Neither L*C nor L/C need be representable. Apply a large length
        // to the smaller root first, and a small length to the larger one.
        let l = detmath::sqrt(self.l[0]);
        let c = detmath::sqrt(self.c[0]);
        let td = if self.length > 1. {
            (self.length * l.min(c)) * l.max(c)
        } else {
            (self.length * l.max(c)) * l.min(c)
        };
        let z0 = l / c;
        if !z0.is_finite() || z0 <= 0. {
            return Err(error(format!(
                "RLGC-Z0 derived characteristic impedance must be finite and positive [Z0={z0:e}]"
            )));
        }
        if !td.is_finite() || td <= 0. {
            return Err(error(format!(
                "RLGC-TD derived propagation delay must be finite and positive [TD={td:e}]"
            )));
        }
        Ok((z0, td))
    }

    // A linear loss slope requires a dispersive capacitance. Interpret C as
    // C_inf with the same fixed corners in AC and transient synthesis.
    fn dielectric(&self) -> Option<DjordjevicSarkar> {
        let gd = self.gd.as_ref().filter(|v| v.iter().any(|&v| v != 0.))?;
        let (f_low, f_high) = (1e3_f64, 1e12_f64);
        Some(DjordjevicSarkar {
            f_low,
            f_high,
            delta_c: gd
                .iter()
                .map(|g| g * detmath::log(f_high / f_low) / detmath::powi(std::f64::consts::PI, 2))
                .collect(),
        })
    }

    /// Realize a transient line at native modal impedances. Each scalar
    /// rational fit uses the LTRA automatic band of two cycles of flight phase.
    pub fn transient_model(&self, ds: Option<&DjordjevicSarkar>) -> Result<RlgcModel> {
        let m = self.validate_dielectric(ds)?;
        if m > 1 {
            return match ModalLine::synthesize(self, ds, m, Self::automatic_scalar) {
                Err(e) if e.to_string().contains("RLGC-NONMODAL") => {
                    let implicit = self.dielectric();
                    let mut line = self.clone();
                    line.gd = None;
                    cascade::Cascade::model(&line, ds.or(implicit.as_ref()), m, 50.)
                }
                result => result,
            };
        }
        self.automatic_scalar(ds)
    }

    pub(crate) fn ltra_model(&self) -> Result<RlgcModel> {
        self.transient_model(None)
    }

    fn rc_corner(&self) -> f64 {
        // R_total C_total = TD * R_total/Z0. A lossless line has no RC corner.
        let rc = (self.length * self.r[0]) * (self.length * self.c[0]);
        if rc > 0. {
            (TAU * rc).recip()
        } else {
            f64::INFINITY
        }
    }

    fn automatic_scalar(&self, ds: Option<&DjordjevicSarkar>) -> Result<RlgcModel> {
        let (z0, td) = self.scalar_impedance_delay()?;
        let band = 2. / td;
        let mut hz: Vec<_> = (0..=96).map(|k| band * (f64::from(k) / 96.)).collect();
        // When the RC rolloff falls below the first nonzero sample, even
        // the quarter-interval checks can miss it. Sample in octaves as
        // for the nonanalytic sqrt(f) skin term.
        let corner = self.rc_corner();
        let skin = self.rs.as_ref().is_some_and(|v| v[0] > 0.);
        if hz[1] > corner || skin {
            let first_holdout = 0.25 * hz[1];
            refine_low_frequencies(&mut hz, corner);
            // If the original quarter-interval check reaches the corner,
            // prefer the lowest resolved order to preserve the wavefront.
            // Deep RC rolloffs still need poles for the low-frequency tail.
            if !skin && first_holdout <= corner {
                return self.synthesize_scalar(z0, &hz, 12..=32, ds);
            }
            // Weak dispersion can leave the higher orders ill-conditioned.
            // Retry smaller fits on the same refined grid in that case.
            let orders = (28..=32).chain((12..28).rev());
            return self.synthesize_scalar(z0, &hz, orders, ds);
        }
        self.synthesize_scalar(z0, &hz, 12..=20, ds)
    }

    /// Exact distributed response at a common positive real reference impedance.
    pub fn scattering(&self, hz: f64, z0: f64) -> Result<Vec<C>> {
        let m = self.validate()?;
        self.response(m, hz, z0, self.dielectric().as_ref())
    }

    fn validate_dielectric(&self, ds: Option<&DjordjevicSarkar>) -> Result<usize> {
        let m = self.validate()?;
        if let Some(d) = ds {
            d.validate(m)?;
            if self.gd.iter().flatten().any(|&g| g != 0.) {
                return Err(error(
                    "select either Djordjevic-Sarkar or GD dielectric loss",
                ));
            }
        }
        Ok(m)
    }

    fn response(
        &self,
        m: usize,
        hz: f64,
        z0: f64,
        ds: Option<&DjordjevicSarkar>,
    ) -> Result<Vec<C>> {
        let mut out = vec![C::default(); 4 * m * m];
        self.response_into(m, hz, z0, ds, &mut out)?;
        Ok(out)
    }

    fn response_into(
        &self,
        m: usize,
        hz: f64,
        z0: f64,
        ds: Option<&DjordjevicSarkar>,
        out: &mut [C],
    ) -> Result<()> {
        validate_reference(z0)?;
        if !hz.is_finite() {
            return Err(error("invalid RLGC frequency"));
        }
        let negative = hz < 0.;
        let hz = hz.abs();
        let n = 2 * m;
        if hz == 0. && m > 1 && self.g.iter().all(|&g| g == 0.) {
            let (r, t) = minors::series_dc(&self.r, m, self.length, z0);
            return port_scattering(&r, &t, m, false, out);
        }
        // The dielectric current vanishes at DC, even if converting a
        // finite GD to a capacitance would overflow before multiplying by 0.
        let dispersion = ds.filter(|_| hz != 0.).map(|d| d.dispersion(hz));
        let sqrt_hz = detmath::sqrt(hz);
        let omega = TAU * hz;
        let z_scale = self.length / z0;
        let y_scale = self.length * z0;
        // Wave transfer acts on [forward; backward] with a common current
        // orientation. Its generator has blocks [-A, B; -B, A], where
        // A=(Z/Zref + Y Zref)/2 and B=(Z/Zref - Y Zref)/2.
        let mut k: Matrix = Matrix::default();
        for i in 0..m {
            for j in 0..m {
                let idx = i * m + j;
                let skin = self.rs.as_ref().map_or(0., |a| a[idx] * sqrt_hz);

                let z = C::new(self.r[idx] + skin, omega * self.l[idx] + skin);
                let mut y = C::new(self.g[idx], omega * self.c[idx]);
                if let Some((d, weight)) = ds.zip(dispersion) {
                    y += C::new(-weight.im, weight.re) * (omega * d.delta_c[idx]);
                }
                // A normalized length can overflow or underflow even when
                // the scaled impedance and admittance are representable.
                let dissipative = z.re > 0. || y.re > 0.;
                let z = if z_scale.is_normal() {
                    z * z_scale
                } else {
                    C::new(z.re * self.length / z0, z.im * self.length / z0)
                };
                let y = if y_scale.is_normal() {
                    y * y_scale
                } else {
                    (y * self.length) * z0
                };
                let a = z * 0.5 + y * 0.5;
                if i == j && dissipative && a.re == 0. {
                    return Err(error("RLGC propagation loss underflow"));
                }
                let b = z * 0.5 - y * 0.5;
                // Above the short-section limit a large mismatch would
                // repeatedly subtract nearly unit reflections in the star
                // product. Keep Z and Y separate before forming the generator.
                if m == 1 && b.abs() > 0.5 {
                    return scalar_scattering(z, y, negative, out);
                }
                k[i][j] = a * -1.;
                k[i][m + j] = b;
                k[m + i][j] = b * -1.;
                k[m + i][m + j] = a;
            }
        }
        if k[..n]
            .iter()
            .any(|row| row[..n].iter().any(|z| !z.is_finite()))
        {
            return Err(error("unrepresentable RLGC propagation"));
        }

        // Connected components of the symmetric series/shunt matrices
        // propagate independently. Extract both wave directions for each
        // component before choosing its section length and passivity scale.
        if m == 1 {
            scattering_block::<1, 2>(&k, &[0, 1], hz == 0. && self.g[0] == 0., out)?;
        } else {
            let mut seen = [false; 4];
            let mut scratch = [C::default(); 64];
            for root in 0..m {
                if seen[root] {
                    continue;
                }
                let mut ports = [0; 8];
                let count = component(&k, m, root, &mut seen, &mut ports);
                ports[..count].reverse();
                for i in 0..count {
                    ports[count + i] = m + ports[i];
                }
                let indices = &ports[..count];
                let ports = &ports[..2 * count];
                let scattering = &mut scratch[..4 * count * count];
                let series_dc = hz == 0. && indices.iter().all(|&i| self.g[i * m + i] == 0.);
                if series_dc && count > 1 {
                    let mut r = [0.; 16];
                    for (i, &row) in indices.iter().enumerate() {
                        for (j, &col) in indices.iter().enumerate() {
                            r[i * count + j] = self.r[row * m + col];
                        }
                    }
                    let (r, t) = minors::series_dc(&r, count, self.length, z0);
                    port_scattering(&r, &t, count, false, scattering)?;
                } else {
                    match count {
                        1 => scattering_block::<1, 2>(&k, ports, series_dc, scattering)?,
                        2 => scattering_block::<2, 4>(&k, ports, false, scattering)?,
                        3 => scattering_block::<3, 6>(&k, ports, false, scattering)?,
                        4 => scattering_block::<4, 8>(&k, ports, false, scattering)?,
                        _ => unreachable!(),
                    }
                }
                for (i, &row) in ports.iter().enumerate() {
                    for (j, &col) in ports.iter().enumerate() {
                        out[row * n + col] = scattering[i * ports.len() + j];
                    }
                }
            }
        }
        if negative {
            for v in out {
                *v = v.conj();
            }
        }
        Ok(())
    }
}

// For normalized total series impedance Z and shunt admittance Y, the
// ABCD matrix has A=D=cosh(g), B=Z sinh(g)/g, C=Y sinh(g)/g, g²=ZY.
// Scale all terms by exp(-Re(g)) so long attenuating lines stay finite.
fn scalar_scattering(z: C, y: C, negative: bool, out: &mut [C]) -> Result<()> {
    let square = z * y;
    let root = detmath::sqrt((square.abs() + square.re.abs()) * 0.5);
    let g = if root == 0. {
        C::default()
    } else if square.re >= 0. {
        C::new(root, square.im / (2. * root))
    } else {
        C::new(square.im / (2. * root), root)
    };
    if !g.is_finite() || g.im > detmath::powi(2_f64, 50) {
        return Err(error("unresolvable RLGC propagation"));
    }
    let (sin, cos) = detmath::sin_cos(g.im);
    let sh = -0.5 * detmath::expm1(-2. * g.re);
    let ch = 1. - sh;
    let a = C::new(ch * cos, sh * sin);
    let sinc = if root == 0. {
        C::new(1., 0.)
    } else {
        C::new(sh * cos, ch * sin) / g
    };
    let den = a + (z * 0.5 + y * 0.5) * sinc;
    let r = (z * 0.5 - y * 0.5) * sinc / den;
    let t = C::new(detmath::exp(-g.re), 0.) / den;
    let [r, t] = if negative {
        [r.conj(), t.conj()]
    } else {
        [r, t]
    };
    port_scattering(&[[r]], &[[t]], 1, false, out)
}

// Symmetry makes each DFS tree one component. Visit in ascending order,
// then reverse discovery order as in CscPattern::diagonal_blocks. Changing
// the permutation would change the summation order in the wave solve.
fn component(k: &Matrix, m: usize, i: usize, seen: &mut [bool; 4], order: &mut [usize]) -> usize {
    seen[i] = true;
    order[0] = i;
    let mut count = 1;
    for j in 0..m {
        if !seen[j] && (k[i][j] != C::default() || k[i][m + j] != C::default()) {
            count += component(k, m, j, seen, &mut order[count..]);
        }
    }
    count
}

// M conductors, N = 2M waves. Keep only the active matrix on the stack.
fn scattering_block<const M: usize, const N: usize>(
    k: &Matrix,
    ports: &[usize],
    series_dc: bool,
    out: &mut [C],
) -> Result<()> {
    debug_assert_eq!(N, 2 * M);
    let mut k: Matrix<N> = std::array::from_fn(|i| std::array::from_fn(|j| k[ports[i]][ports[j]]));
    let balanced = M == 2 && k[0][0] == k[1][1] && k[0][M] == k[1][M + 1];
    let (transfer, steps) = if series_dc {
        // A scalar series impedance has K²=0, so I+K is exact.
        for (i, row) in k.iter_mut().enumerate() {
            row[i].re += 1.;
        }
        (k, 0)
    } else {
        short_section(k)?
    };
    let (r, t) = cascade::<M, N>(&transfer, steps)?;
    port_scattering(&r, &t, M, balanced, out)
}

// An orthogonal change to even/odd end waves splits [R T; T R] into
// R+T and R-T. Bound each squared gain by the largest absolute row sum
// of its Gram matrix. Only skip Jacobi far from unit gain: reserve 1e-6
// for roundoff in both bounds (at most 8 ports and 32 Jacobi sweeps).
fn strictly_contractive(s: &[C], m: usize) -> bool {
    [1., -1.].into_iter().all(|sign| {
        let mut block = [[C::default(); 4]; 4];
        let mut sums = [0.; 4];
        for i in 0..m {
            let row = &s[2 * m * i..];
            for j in 0..m {
                block[i][j] = row[j] + row[m + j] * sign;
            }
            for j in 0..=i {
                let mut dot = C::default();
                for (&x, &y) in block[i][..m].iter().zip(&block[j]) {
                    dot += x * y.conj();
                }
                let bound = dot.re.abs() + dot.im.abs();
                sums[i] += bound;
                if i != j {
                    sums[j] += bound;
                }
            }
        }
        sums[..m].iter().all(|&sum| sum < 1. - 1e-6)
    })
}

fn port_scattering<const N: usize>(
    r: &Matrix<N>,
    t: &Matrix<N>,
    m: usize,
    balanced: bool,
    out: &mut [C],
) -> Result<()> {
    let n = 2 * m;
    for i in 0..n {
        for j in 0..n {
            let (a, b) = (i % m, j % m);
            let (a, b) = if balanced && a == b {
                (0, 0)
            } else {
                (a.min(b), a.max(b))
            };
            out[i * n + j] = if i / m == j / m { r[a][b] } else { t[a][b] };
        }
    }
    // The physical star product is contractive. Doubling can accumulate
    // roundoff on a nearly lossless mode, which would make its thermal
    // noise covariance indefinite. Only correct a numerical overshoot.
    let norm = if m == 1 {
        (r[0][0] + t[0][0]).abs().max((r[0][0] - t[0][0]).abs())
    } else if strictly_contractive(out, m) {
        return Ok(());
    } else {
        super::passivity::sigma(out, n)
    };
    if !norm.is_finite() || norm > 1. + 1e-9 {
        return Err(error("ill-conditioned RLGC scattering matrix"));
    }
    if norm > 1. {
        let scale = norm.recip().next_down();
        for v in out {
            *v = *v * scale;
        }
    }
    Ok(())
}

type Matrix<const N: usize = 8> = [[C; N]; N];

fn identity<const N: usize>() -> Matrix<N> {
    let mut a = [[C::default(); N]; N];
    for (i, row) in a.iter_mut().enumerate() {
        row[i].re = 1.;
    }
    a
}

fn product<const N: usize>(a: &Matrix<N>, b: &Matrix<N>) -> Matrix<N> {
    let mut c = [[C::default(); N]; N];
    for i in 0..N {
        for (k, row) in b.iter().enumerate() {
            for (v, &y) in c[i].iter_mut().zip(row) {
                *v += a[i][k] * y;
            }
        }
    }
    c
}

// Convert the short section to scattering before composing any long sections.
// [b_far; a_far] = transfer [a_near; b_near]. With identical ends the
// S-matrix is [R, T; T, R], with T = D^-1 and R = -T C for lower blocks C,D.
// End-exchange symmetry follows from longitudinal uniformity. Reciprocity
// makes each block symmetric even when no conductor matrices commute.
fn cascade<const M: usize, const N: usize>(
    transfer: &Matrix<N>,
    steps: i32,
) -> Result<(Matrix<M>, Matrix<M>)> {
    let m = M;
    let mut d = [[C::default(); M]; M];
    let mut minus_c = d;
    for i in 0..m {
        for j in 0..m {
            d[i][j] = transfer[m + i][m + j];
            minus_c[i][j] = transfer[m + i][j] * -1.;
        }
    }
    let mut t = solve(d, identity())?;
    let mut r = product(&t, &minus_c);
    // Redheffer star product of two identical sections. Eliminate the
    // internal waves with X = (I - R R)^-1 T, then double the length.
    for _ in 0..steps {
        let rr = product(&r, &r);
        let mut lhs = identity();
        for i in 0..m {
            for j in 0..m {
                lhs[i][j] -= rr[i][j];
            }
        }
        let x = solve(lhs, t)?;
        let reflected = product(&t, &product(&r, &x));
        t = product(&t, &x);
        for i in 0..m {
            for j in 0..m {
                r[i][j] += reflected[i][j];
            }
        }
    }
    Ok((r, t))
}

fn solve<const N: usize>(mut a: Matrix<N>, mut b: Matrix<N>) -> Result<Matrix<N>> {
    let n = N;
    for k in 0..n {
        let (p, magnitude) = (k..n)
            .map(|i| (i, a[i][k].abs()))
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        a.swap(k, p);
        b.swap(k, p);
        let d = a[k][k];
        if !d.is_finite() || magnitude == 0. {
            return Err(error("singular RLGC wave conversion"));
        }
        // Only future pivot columns of A are read again. Keep all of B.
        for v in &mut a[k][k + 1..] {
            *v = *v / d;
        }
        for v in &mut b[k] {
            *v = *v / d;
        }
        for i in 0..n {
            if i == k {
                continue;
            }
            let factor = a[i][k];
            for j in k + 1..n {
                a[i][j] -= a[k][j] * factor;
            }
            for j in 0..n {
                b[i][j] -= b[k][j] * factor;
            }
        }
    }
    if b.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("unrepresentable RLGC response"));
    }
    Ok(b)
}

// [6/6] Pade: exp(A) ~ P(-A)^-1 P(A). Scale the infinity norm to
// at most 1/2 so the first omitted (degree 13) term is below roundoff.
fn short_section<const N: usize>(mut a: Matrix<N>) -> Result<(Matrix<N>, i32)> {
    let n = N;
    let norm = a
        .iter()
        .map(|r| r.iter().map(|z| z.abs()).sum())
        .fold(0., f64::max);
    if !norm.is_finite() || norm > detmath::powi(2_f64, 50) {
        return Err(error("unresolvable RLGC propagation"));
    }
    // Halving is exact and the norm bound limits this to 51 iterations.
    let mut steps = 0;
    let mut scale = 1.;
    while norm * scale > 0.5 {
        scale *= 0.5;
        steps += 1;
    }
    for (i, row) in a.iter_mut().enumerate() {
        let loss = row[i].re.abs();
        let half_loss = 0.5 * (loss * scale);
        // Diagnose a loss resolvable on the full line that is erased by
        // scaling, rather than sub-roundoff loss of the full section.
        if (loss > f64::EPSILON && 1. - half_loss == 1.) || (loss > 0. && half_loss == 0.) {
            return Err(error("insufficient precision for RLGC short-section loss"));
        }
        for v in row {
            *v = *v * scale;
        }
    }
    // I*A starts each sum at +0, including for negative zero entries.
    let mut power = a.map(|row| row.map(|v| C::default() + v));
    let mut num = identity();
    let mut den = num;
    let mut coeff = 1.;
    for k in 1..=6 {
        coeff *= f64::from(7 - k) / f64::from(k * (13 - k));
        if k > 1 {
            power = product(&power, &a);
        }
        for i in 0..n {
            for j in 0..n {
                let term = power[i][j] * coeff;
                num[i][j] += term;
                den[i][j] += if k % 2 == 0 { term } else { term * -1. };
            }
        }
    }
    Ok((solve(den, num)?, steps))
}

#[derive(Clone, Debug)]
pub(super) struct Distributed {
    pub line: RlgcLine,
    pub reference: f64,
    pub dielectric: Option<DjordjevicSarkar>,
    // Keep the original GD card and explicit dielectric distinct for checkpoints.
    implicit: Option<DjordjevicSarkar>,
    transient: Transient,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum LegacyLines {
    HalfDelay,
    Mixed,
    Segmented,
}

#[derive(Clone, Debug)]
enum Transient {
    FrequencyOnly(Option<String>),
    LegacyPureDelay,
    PureDelay { tap: [WaveTap; 1] },
    Segmented(Segmented),
    Rational { band_hz: f64 },
    Nonmodal(Box<cascade::Cascade>),
}

/// Circuit realization of a physical line. A lossy wave model carries its
/// port reference impedance and a segmented or rational transient response.
/// A lossless Branin line carries its characteristic impedance.
#[derive(Clone, Debug)]
pub enum RlgcModel {
    Modal(ModalLine),
    Branin { z0: f64, td: f64 },
    Fitted { z0: f64, model: Arc<PassiveModel> },
}

impl RlgcModel {
    /// Connect near-end ports followed by far-end ports. Equal terminals
    /// short that port. An ideal line returns its two MNA branch currents
    /// for SPICE branch probes.
    pub fn stamp(
        &self,
        b: &mut CircuitBuilder,
        ports: &[(Node, Node)],
    ) -> Result<Option<[Node; 2]>> {
        match self {
            Self::Modal(line) => {
                line.stamp(b, ports)?;
                Ok(None)
            }
            Self::Branin { z0, td } => {
                let &[(p1, n1), (p2, n2)] = ports else {
                    return Err(error("expected two Branin ports"));
                };
                b.tline(Tline {
                    p1,
                    n1,
                    p2,
                    n2,
                    z0: *z0,
                    td: *td,
                })
                .map(Some)
            }
            Self::Fitted { z0, model } => {
                if let Some(p) = model.rlgc.as_deref() {
                    if let Transient::Nonmodal(line) = &p.transient {
                        line.stamp(b, ports, p)?;
                        return Ok(None);
                    }
                }
                if !b.valid_line_ports(ports, model.ports())
                    || !z0.is_finite()
                    || *z0 <= 0.
                    || !z0.recip().is_finite()
                {
                    return Err(error("invalid RLGC ports or reference impedance"));
                }
                let ports: Vec<_> = ports.iter().map(|&(p, n)| (p, n, *z0)).collect();
                b.passive_nport(&ports, model.clone())?;
                Ok(None)
            }
        }
    }
}

impl PassiveModel {
    // Skin loss vanishes at DC. Use the physical series resistance,
    // never a near-unit transmission coefficient from a fit.
    pub(crate) fn is_dc_through(&self) -> bool {
        self.rlgc.as_ref().is_some_and(|p| p.line.r == [0.])
    }

    /// Exact distributed line for operating-point, small-signal, noise and
    /// harmonic-balance analyses. No sampling grid or transient fit is needed.
    /// Stamp the resulting model at its common real port reference `z0`.
    pub fn from_rlgc_frequency(
        line: &RlgcLine,
        z0: f64,
        dielectric: Option<DjordjevicSarkar>,
    ) -> Result<Self> {
        let m = line.validate_dielectric(dielectric.as_ref())?;
        let implicit = line.dielectric();
        let dc = line.response(m, 0., z0, dielectric.as_ref().or(implicit.as_ref()))?;
        Ok(Self {
            delays: vec![0.; 2 * m],
            direct: dc.into_iter().map(|v| v.re).collect(),
            modes: Vec::new(),
            scale: 1.,
            delay_tap: None,
            through: None,
            sample_band: None,
            rlgc: Some(Box::new(Distributed {
                line: line.clone(),
                reference: z0,
                dielectric,
                implicit,
                transient: Transient::FrequencyOnly(None),
            })),
        })
    }

    pub(super) fn require_transient(&self) -> Result<()> {
        if matches!(
            self.rlgc.as_deref().map(|p| &p.transient),
            Some(Transient::Nonmodal(_))
        ) {
            return Err(error("nonmodal RLGC sections require RlgcModel::stamp"));
        }
        if let Some(Transient::FrequencyOnly(reason)) = self.rlgc.as_deref().map(|p| &p.transient) {
            if let Some(reason) = reason {
                return Err(error(format!("MTL transient realization: {reason}")));
            }
            return Err(error(
                "frequency-domain RLGC line requires a transient realization for time stepping",
            ));
        }
        Ok(())
    }

    pub(crate) fn transient_unavailable(&mut self, reason: String) {
        if let Some(p) = self.rlgc.as_deref_mut() {
            p.transient = Transient::FrequencyOnly(Some(reason));
        }
    }

    pub(super) fn frequency_only(&self) -> bool {
        matches!(
            self.rlgc.as_deref().map(|p| &p.transient),
            Some(Transient::FrequencyOnly(_) | Transient::Nonmodal(_))
        )
    }

    /// Physical S matrix used by circuit frequency analyses, including when
    /// the time-domain realization of an RLGC line is an approximation.
    pub fn frequency_scattering(&self, hz: f64) -> Result<Vec<C>> {
        match self.rlgc.as_deref() {
            Some(p) => p.line.response(
                self.ports() / 2,
                hz,
                p.reference,
                p.dielectric.as_ref().or(p.implicit.as_ref()),
            ),
            None if hz.is_finite() => Ok(self.realization_scattering(hz)),
            None => Err(error("non-finite scattering frequency")),
        }
    }

    pub(super) fn segmented(&self) -> Option<&Segmented> {
        match &self.rlgc.as_ref()?.transient {
            Transient::Segmented(line) => Some(line),
            _ => None,
        }
    }
    // Recreate the realization whose coefficients were bound into ZAMSCKP.
    // Old input cells must be interpreted by the operator that wrote them.
    pub(super) fn legacy_model(&self, version: LegacyLines) -> Result<Option<Self>> {
        let Some(p) = self.rlgc.as_deref() else {
            return Ok(None);
        };
        if version != LegacyLines::Segmented && matches!(p.transient, Transient::PureDelay { .. }) {
            // Earlier distortionless lines used two half-delay histories and
            // interval means. Preserve their in-flight waves and replay.
            let mut model = self.clone();
            model.rlgc.as_mut().unwrap().transient = Transient::LegacyPureDelay;
            return Ok(Some(model));
        }
        if version != LegacyLines::HalfDelay
            && p.dielectric.is_none()
            && p.line.r.len() == 1
            && !self.frequency_only()
            && p.line
                .rs
                .iter()
                .chain(&p.line.gd)
                .flatten()
                .all(|&v| v == 0.)
        {
            let (z0, td) = p.line.scalar_impedance_delay()?;
            let Some(line) = Segmented::legacy(&p.line, z0, td, p.reference)? else {
                return Ok(None);
            };
            let reflection = line.taps[0].1;
            let mut model =
                Self::from_modes(vec![0.; 2], vec![reflection, 0., 0., reflection], vec![])?;
            model.rlgc = self.rlgc.clone();
            model.rlgc.as_mut().unwrap().transient = Transient::Segmented(line);
            return Ok(Some(model));
        }
        Ok(None)
    }

    pub(super) fn refine_band(&self, hz: f64, pulse_band: f64) -> Result<Option<Arc<Self>>> {
        if let Some(p) = self.rlgc.as_deref() {
            if let Transient::Rational { band_hz } = p.transient {
                let band = hz.max(pulse_band);
                if band <= band_hz {
                    return Ok(None);
                }
                let (_, td) = p.line.scalar_impedance_delay()?;
                let cycles = band * td;
                if !band.is_finite() || cycles > 256. {
                    return Err(error(
                        "out-of-band RLGC transient: rational grid budget exceeded",
                    ));
                }
                let count = (8. * band * td).ceil().max(128.) as usize;
                let mut grid: Vec<_> = (0..=count)
                    .map(|i| band * (i as f64 / count as f64))
                    .collect();
                refine_low_frequencies(&mut grid, p.line.rc_corner());
                // Removing the through delay leaves a round trip in the
                // reflection. Allow a conjugate pair per round-trip cycle
                // plus up to two poles per low-frequency octave. Keep
                // the small fits first, then try nearby orders below the
                // estimate since excess poles can spoil the wavefront.
                let ripple = ((4. * cycles).ceil() as usize).next_multiple_of(8);
                let limit = (ripple + 32).min(256);
                let orders = (16..=64)
                    .step_by(8)
                    .chain((68..=limit).rev().step_by(4).take(7));
                let fit = p
                    .line
                    .synthesize_scalar(p.reference, &grid, orders, p.dielectric.as_ref())
                    .map_err(|e| {
                        error(format!(
                            "out-of-band RLGC transient: cannot verify {band:e} Hz: {e}"
                        ))
                    })?;
                if let RlgcModel::Fitted { model, .. } = fit {
                    return Ok(Some(model));
                }
            }
        }
        let Some(line) = self.segmented() else {
            return Ok(None);
        };
        let band = hz.max(pulse_band);
        if band <= line.band_hz {
            return Ok(None);
        }
        // Four sections per wavelength prevent a Bragg reflection, but
        // still bias weak echoes near the band edge. Aim for eight at the
        // pulse's third harmonic when the section and tap budgets permit.
        let limit = (MAX_SECTIONS as f64 / (4. * line.td)).next_down();
        let preferred = (2. * pulse_band).min(limit);
        for target in [preferred, band] {
            let cycles = target * line.td;
            if target < band || 4. * cycles > MAX_SECTIONS as f64 {
                continue;
            }
            let intervals = (4. * cycles).ceil().max(96.) as usize;
            let grid: Vec<_> = (0..=intervals)
                .map(|i| target * (i as f64 / intervals as f64))
                .collect();
            let physical = self.rlgc.as_ref().unwrap();
            if let Some(RlgcModel::Fitted { model, .. }) =
                physical.line.scalar_model(physical.reference, &grid)?
            {
                return Ok(Some(model));
            }
            if target == band {
                break;
            }
        }
        Err(error(format!("out-of-band RLGC transient: cannot verify segmented line through source bandwidth {band:e} Hz within the section budget")))
    }
    pub(super) fn transport_taps(&self) -> Option<(f64, &[WaveTap])> {
        // Explicit distributed realizations (including legacy checkpoints)
        // always retain their own history layout.
        let Some(physical) = &self.rlgc else {
            return self
                .delay_tap
                .as_ref()
                .map(|tap| (tap.0, std::slice::from_ref(tap)));
        };
        match &physical.transient {
            Transient::PureDelay { tap } => Some((tap[0].0, tap)),
            Transient::Segmented(line) => Some((line.td, &line.taps)),
            _ => None,
        }
    }
    pub fn fit_band_hz(&self) -> Option<f64> {
        if self.rlgc.is_none() {
            return self.sample_band.map(|(_, max)| max);
        }
        match self.rlgc.as_ref()?.transient {
            Transient::Rational { band_hz } => Some(band_hz),
            Transient::Segmented(ref s) => Some(s.band_hz),
            Transient::PureDelay { .. }
            | Transient::LegacyPureDelay
            | Transient::Nonmodal(_)
            | Transient::FrequencyOnly(_) => None,
        }
    }

    /// Synthesize on a strictly increasing grid beginning at DC. The order
    /// counts real poles and both members of each complex pair. Reject fits
    /// that require gain scaling or exceed 0.002 absolute S error at training
    /// frequencies or quarter-interval holdouts. Constant scalar lines use their
    /// native Branin impedance and lumped R/G sections when lossy. Coupled lines
    /// use a power-preserving transformer and independently synthesized scalar
    /// modes. For frequency analyses alone, use
    /// [`Self::from_rlgc_frequency`] to evaluate the distributed response directly.
    pub fn from_rlgc(line: &RlgcLine, z0: f64, hz: &[f64], order: usize) -> Result<RlgcModel> {
        line.synthesize(z0, hz, order..=order)
    }
}

impl RlgcLine {
    fn fitted(
        &self,
        z0: f64,
        mut model: PassiveModel,
        transient: Transient,
        ds: Option<&DjordjevicSarkar>,
    ) -> RlgcModel {
        model.rlgc = Some(Box::new(Distributed {
            line: self.clone(),
            reference: z0,
            dielectric: ds.cloned(),
            implicit: self.dielectric(),
            transient,
        }));
        RlgcModel::Fitted {
            z0,
            model: Arc::new(model),
        }
    }

    fn scalar_model(&self, reference: f64, hz: &[f64]) -> Result<Option<RlgcModel>> {
        let (z0, td) = self.scalar_impedance_delay()?;
        if self.rs.iter().chain(&self.gd).flatten().any(|&v| v != 0.) {
            return Ok(None);
        }
        if self.r[0] == 0. && self.g[0] == 0. {
            return Ok(Some(RlgcModel::Branin { z0, td }));
        }
        let matched = |a: f64, b: f64| {
            a.is_finite()
                && b.is_finite()
                && (a - b).abs() <= 4. * f64::EPSILON * a.abs().max(b.abs())
        };
        let alpha = self.r[0] / z0;
        if matched(reference, z0) && matched(alpha, self.g[0] * z0) {
            let gain = detmath::exp(-self.length * alpha);
            let model =
                PassiveModel::from_modes(vec![td * 0.5; 2], vec![0., gain, gain, 0.], vec![])?;
            return Ok(Some(self.fitted(
                reference,
                model,
                Transient::PureDelay {
                    tap: [(td, 0., gain)],
                },
                None,
            )));
        }
        let Some(segmented) = Segmented::new(self, z0, td, reference, hz)? else {
            return Ok(None);
        };
        let reflection = segmented.taps[0].1;
        let model =
            PassiveModel::from_modes(vec![0.; 2], vec![reflection, 0., 0., reflection], vec![])?;
        Ok(Some(self.fitted(
            reference,
            model,
            Transient::Segmented(segmented),
            None,
        )))
    }

    fn synthesize(&self, z0: f64, hz: &[f64], orders: RangeInclusive<usize>) -> Result<RlgcModel> {
        let m = self.validate()?;
        validate_reference(z0)?;
        if hz.len() < 2
            || hz[0] != 0.
            || hz.iter().any(|f| !f.is_finite())
            || hz.windows(2).any(|p| p[1] <= p[0])
        {
            return Err(error("invalid RLGC synthesis grid"));
        }
        if m > 1 {
            let modal = ModalLine::synthesize(self, None, m, |mode, _| {
                let (_, td) = mode.scalar_impedance_delay()?;
                if hz.windows(2).any(|p| (p[1] - p[0]) * td >= 0.5) {
                    return Err(error("frequency grid does not resolve RLGC flight times"));
                }
                mode.synthesize_scalar(z0, hz, orders.clone(), None)
            });
            return match modal {
                Err(e) if e.to_string().contains("RLGC-NONMODAL") => {
                    let mut line = self.clone();
                    line.gd = None;
                    cascade::Cascade::model(&line, self.dielectric().as_ref(), m, z0)
                }
                result => result,
            };
        }
        self.synthesize_scalar(z0, hz, orders, None)
    }

    fn synthesize_scalar(
        &self,
        z0: f64,
        hz: &[f64],
        orders: impl Iterator<Item = usize>,
        ds: Option<&DjordjevicSarkar>,
    ) -> Result<RlgcModel> {
        if ds.is_none_or(|d| d.delta_c[0] == 0.) {
            if let Some(model) = self.scalar_model(z0, hz)? {
                return Ok(model);
            }
        }
        let band = hz[hz.len() - 1];
        if !band.is_finite() {
            return Err(error("unrepresentable RLGC transient synthesis band"));
        }
        let flight = self.length
            * detmath::sqrt(self.l[0])
            * detmath::sqrt(self.c[0] + ds.map_or(0., |d| d.delta_c[0]));
        if hz.windows(2).any(|p| (p[1] - p[0]) * flight >= 0.5) {
            return Err(error("frequency grid does not resolve RLGC flight times"));
        }
        // C is C_inf for a Debye dielectric. Its wavefront precedes the
        // low-frequency flight used above to check the sampling grid.
        let dispersive = ds.is_some_and(|d| d.delta_c[0] != 0.)
            || self.rs.iter().chain(&self.gd).any(|v| v[0] != 0.);
        let (native, td) = if dispersive {
            self.scalar_impedance_delay()?
        } else {
            (z0, 0.)
        };
        // Fit at native impedance so the rational core need not approximate
        // the repeated round trips caused by a reference mismatch.
        let n = 2;
        let implicit = self.dielectric();
        let sample = |f, z, s: &mut [C]| self.response_into(1, f, z, ds.or(implicit.as_ref()), s);
        let mut data = vec![C::default(); hz.len() * n * n];
        for (&f, s) in hz.iter().zip(data.chunks_exact_mut(n * n)) {
            sample(f, native, s)?;
        }
        let through = dispersive.then(|| super::Through {
            td,
            mismatch: (native - z0) / (native + z0),
            dc: data[1].re,
        });
        let delays = [td * 0.5; 2];

        // Retry the LTRA card's automatic order on the same physical data.
        // Different orders can have different out-of-band feedthrough.
        let mut failure = error("unresolved RLGC fit");
        for order in orders {
            let model = match super::fit::fit(n, hz, &data, order, Some(&delays), through, None) {
                Ok(model) => model,
                Err(e) => {
                    failure = e;
                    continue;
                }
            };
            if model.passivity_scale() != 1. {
                failure = error(format!(
                    "RLGC fit requires passivity scaling ({})",
                    model.passivity_scale()
                ));
                continue;
            }
            // For G=0, a matched far end gives 2 Zref S11 = length R S21.
            // Check the inferred series drop separately: an absolute S tolerance
            // alone would allow substantial relative error on a low-ohm line.
            if self.g.iter().all(|&v| v == 0.) && self.r.iter().any(|&v| v != 0.) {
                let dc = model.scattering(0.);
                let drop = self.length * self.r[0] * dc[2].re;
                if (2. * z0 * dc[0].re - drop).abs() > 1e-9 * drop.abs() {
                    failure = error("unresolved RLGC DC series resistance");
                    continue;
                }
            }
            let agrees = |f, exact: &[C]| {
                model
                    .scattering(f)
                    .iter()
                    .zip(exact)
                    .all(|(&a, &b)| (a - b).abs() <= 2e-3)
            };
            let mut resolved = true;
            let mut external = [C::default(); 4];
            for (&f, s) in hz.iter().zip(data.chunks_exact(n * n)) {
                let exact = if native == z0 {
                    s
                } else {
                    sample(f, z0, &mut external)?;
                    &external
                };
                if !agrees(f, exact) {
                    resolved = false;
                    break;
                }
            }
            if !resolved {
                failure = error("unresolved RLGC fit on sample grid");
                continue;
            }
            'grid: for interval in hz.windows(2) {
                for fraction in [0.25, 0.5, 0.75] {
                    let f = interval[0] + (interval[1] - interval[0]) * fraction;
                    sample(f, z0, &mut external)?;
                    if !agrees(f, &external) {
                        resolved = false;
                        break 'grid;
                    }
                }
            }
            if resolved {
                return Ok(self.fitted(z0, model, Transient::Rational { band_hz: band }, ds));
            }
            failure = error("unresolved RLGC dispersion between samples");
        }
        Err(failure)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fast_scalar_refits_keep_the_distributed_response_and_band_limit() -> Result<()> {
        for (rs, gd) in [(1.5e-3, 0.), (0., 1.76e-11)] {
            let mut line = RlgcLine::single(0.2, 5., 350e-9, 0., 140e-12);
            line.rs = Some(vec![rs]);
            line.gd = Some(vec![gd]);
            let RlgcModel::Fitted { model, z0 } = line.transient_model(None)? else {
                panic!()
            };
            let band = 0.35 / 35e-12;
            let fit = model.refine_band(band, 0.)?.unwrap();
            assert_eq!(fit.fit_band_hz(), Some(band));
            assert_eq!(fit.passivity_scale(), 1.);
            assert_eq!(fit.delays(), model.delays());
            for k in 0..=257 {
                let f = band * f64::from(k) / 257.;
                for (a, b) in fit.scattering(f).into_iter().zip(line.scattering(f, z0)?) {
                    assert!((a - b).abs() <= 0.002, "Rs={rs} Gd={gd} at {f} Hz");
                }
            }
            assert!(model.refine_band(0.35 / 1e-12, 0.).is_err());
        }
        Ok(())
    }

    #[test]
    fn dispersive_transmission_waits_for_the_high_frequency_front() -> Result<()> {
        use crate::passive::WaveState;
        let dielectric = DjordjevicSarkar {
            f_low: 1e6,
            f_high: 1e10,
            delta_c: vec![10e-12],
        };
        for (rs, gd, ds) in [
            (1e-5, 0., None),
            (0., 1e-14, None),
            (0., 0., Some(&dielectric)),
        ] {
            let mut line = RlgcLine::single(1., 10., 250e-9, 0., 100e-12);
            line.rs = Some(vec![rs]);
            line.gd = Some(vec![gd]);
            let RlgcModel::Fitted { model, .. } = line.transient_model(ds)? else {
                panic!()
            };
            let td = 5e-9;
            assert_eq!(model.delays(), &[td * 0.5; 2]);
            assert_eq!(model.passivity_scale(), 1.);
            for launch in [0, 1] {
                let mut state = WaveState::new(model.clone());
                let mut u = [0.; 2];
                u[launch] = 1.;
                for fraction in [0.13, 0.57, 0.96, 1.] {
                    let y = state.advance(fraction * td, &u)?;
                    assert_eq!(y[1 - launch], 0.);
                    assert!(y[launch].abs() > 1e-5);
                }
                assert!(state.advance(1.03 * td, &u)?[1 - launch] > 0.2);
                assert!(state.supplied_energy() > 0.);
            }
        }
        Ok(())
    }

    #[test]
    fn coupled_dispersive_loss_keeps_a_passive_transient() -> Result<()> {
        let pair = |d, m| vec![d, m, m, d];
        for (rs, gd) in [(1e-3, 0.), (0., 1e-12)] {
            let line = RlgcLine {
                length: 0.1,
                r: pair(20., 0.),
                l: pair(250e-9, 40e-9),
                g: pair(0.004, 0.),
                c: pair(100e-12, -10e-12),
                rs: Some(pair(rs, 0.)),
                gd: Some(pair(gd, 0.)),
            };
            let RlgcModel::Modal(modes) = line.transient_model(None)? else {
                panic!()
            };
            for (_, mode) in modes.modes() {
                let RlgcModel::Fitted { model, .. } = mode else {
                    panic!()
                };
                assert_eq!(model.passivity_scale(), 1.);
                assert!(model.delays().iter().all(|&t| t > 0.));
            }
        }
        Ok(())
    }

    fn three_conductors() -> RlgcLine {
        let identity = vec![1., 0., 0., 0., 1., 0., 0., 0., 1.];
        RlgcLine {
            length: 1.,
            r: vec![0.; 9],
            l: identity.clone(),
            g: vec![0.; 9],
            c: identity,
            rs: None,
            gd: None,
        }
    }

    fn assert_invalid_line(line: &RlgcLine, reason: &str) {
        let err = line.transient_model(None).unwrap_err();
        assert!(
            matches!(&err, crate::api::AmsError::ProtocolViolation(msg)
            if msg.contains(reason)),
            "{err}"
        );
        // A rejected physical line must also fail the MTL frequency fallback.
        assert_eq!(
            PassiveModel::from_rlgc_frequency(line, 50., None).unwrap_err(),
            err
        );
    }

    #[test]
    fn invalid_length_and_reference_impedance() {
        for v in [0., -0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut line = RlgcLine::single(v, 0., 1., 0., 1.);
            assert_invalid_line(&line, &format!("[length={v:e}]"));
            line.length = 1.;
            let err = line.scattering(0., v).unwrap_err();
            assert!(
                matches!(&err, crate::api::AmsError::ProtocolViolation(msg)
                if msg.contains(&format!("[Z0={v:e}]"))),
                "{err}"
            );
            assert_eq!(
                PassiveModel::from_rlgc(&line, v, &[0., 1.], 0).unwrap_err(),
                err
            );
        }
    }

    #[test]
    fn unrepresentable_impedance_or_delay_fails_before_band_selection() {
        for (length, l, c, reason) in [
            (f64::MAX, 4., 1., "RLGC-TD"),
            (f64::from_bits(1), 0.25, 0.25, "RLGC-TD"),
            (1., f64::MAX, f64::from_bits(1), "RLGC-Z0"),
        ] {
            let line = RlgcLine::single(length, 0., l, 0., c);
            let err = line.transient_model(None).unwrap_err();
            assert!(
                matches!(&err, crate::api::AmsError::ProtocolViolation(msg)
                if msg.starts_with(reason)),
                "{err}"
            );
            assert_eq!(
                PassiveModel::from_rlgc(&line, 50., &[0., 1.], 0).unwrap_err(),
                err
            );
        }
    }

    #[test]
    fn coupled_storage_matrices_must_be_symmetric_and_positive_definite() {
        for name in ["L", "C"] {
            let check = |matrix: Vec<f64>, reason: &str| {
                let mut line = three_conductors();
                if name == "L" {
                    line.l = matrix;
                } else {
                    line.c = matrix;
                }
                assert_invalid_line(&line, reason);
            };
            let mut matrix = three_conductors().l;
            matrix[1] = 0.25;
            check(matrix, &format!("{name} matrix must be symmetric"));

            // All 2x2 principal minors are positive. The full determinant
            // vanishes at -1/2 and goes negative below it.
            for k in [-0.5, -0.75] {
                check(
                    vec![1., k, k, k, 1., k, k, k, 1.],
                    &format!("{name} matrix must be positive definite"),
                );
            }
            for d in [0., -1., f64::NAN, f64::INFINITY] {
                let mut matrix = three_conductors().l;
                matrix[4] = d;
                check(matrix, &format!("[{name}22={d:e}]"));
            }
        }
    }

    #[test]
    fn issue_1610_branch_line_ring_keeps_its_quarter_wave_response() -> Result<()> {
        use crate::{linear::Backend, GROUND};

        for skin in [false, true] {
            let mut b = CircuitBuilder::new();
            let ports = ["a", "b", "c", "d"].map(|name| (b.node(name), GROUND, 50.));
            for (i, &(p, n, z)) in ports.iter().enumerate() {
                b.rf_port(p, n, z, f64::from(i == 0))?;
            }
            for (i, j) in [(0, 1), (1, 2), (3, 2), (0, 3)] {
                let z = if i + j == 3 { 50. } else { 50. / 2_f64.sqrt() };
                let mut line = RlgcLine::single(0.05, 0., 5e-9 * z, 0., 5e-9 / z);
                line.rs = skin.then(|| vec![1e-4]);
                let model = PassiveModel::from_rlgc_frequency(&line, 50., None)?;
                b.passive_nport(&[ports[i], ports[j]], model.into())?;
            }
            let c = b.build()?;
            let bias = c.dc(0., &Backend::Auto)?;
            for (pin, _, _) in ports {
                assert!((bias[pin.0] - 0.25).abs() < 1e-12);
            }
            let sweep = c.port_sweep_with_workers(&[1e9], 1, &Backend::Auto)?;
            let expected = if skin { 0.70348 } else { 0.5_f64.sqrt() };
            assert!((sweep[0].s[1][0].abs() - expected).abs() < 1e-6);
        }
        Ok(())
    }

    #[test]
    fn matched_even_and_odd_modes_exchange_conductors_at_half_wave() -> Result<()> {
        use crate::{linear::Backend, GROUND};

        // Both modes see 50 ohms. The even mode (100 nH, 40 pF) takes 2 ns
        // and the odd mode (50 nH, 20 pF) takes 1 ns. At 500 MHz their sum
        // cancels on the driven conductor and all power crosses to the other.
        let line = RlgcLine {
            length: 1.,
            r: vec![0.; 4],
            l: vec![75e-9, 25e-9, 25e-9, 75e-9],
            g: vec![0.; 4],
            c: vec![30e-12, 10e-12, 10e-12, 30e-12],
            rs: None,
            gd: None,
        };
        let model = PassiveModel::from_rlgc_frequency(&line, 50., None)?;
        let mut builder = CircuitBuilder::new();
        let ports = ["a", "b", "x", "y"].map(|name| (builder.node(name), GROUND, 50.));
        builder.passive_nport(&ports, model.into())?;
        for (p, n, z) in ports {
            builder.rf_port(p, n, z, 0.)?;
        }
        let circuit = builder.build()?;
        let hz: Vec<_> = (1..=40).map(|k| f64::from(k) * 250e6).collect();
        let sweep = |workers| circuit.port_sweep_with_workers(&hz, workers, &Backend::Auto);
        let serial = sweep(1)?;
        let parallel = sweep(20)?;
        assert_eq!(serial.len(), hz.len());
        assert_eq!(parallel.len(), hz.len());
        let bits = |z: C| [z.re.to_bits(), z.im.to_bits()];
        for (k, (a, b)) in serial.iter().zip(&parallel).enumerate() {
            assert_eq!(a.frequency_hz, hz[k]);
            assert_eq!(b.frequency_hz, hz[k]);
            let (re, im) = [(0., -1.), (-1., 0.), (0., 1.), (1., 0.)][k % 4];
            let odd = C::new(re, im);
            let even = odd * odd;
            for i in 0..4 {
                for j in 0..4 {
                    let expected = if i / 2 == j / 2 {
                        C::default()
                    } else if i % 2 == j % 2 {
                        (even + odd) * 0.5
                    } else {
                        (even - odd) * 0.5
                    };
                    let value = a.s[i][j];
                    assert!(
                        (value - expected).abs() < 1e-12,
                        "S[{i},{j}] at {} Hz: {value:?}",
                        hz[k]
                    );
                    assert_eq!(bits(value), bits(b.s[i][j]));
                    assert_eq!(bits(a.c_b[i][j]), bits(b.c_b[i][j]));
                    for (left, right) in [(&a.y, &b.y), (&a.z, &b.z), (&a.c_y, &b.c_y)] {
                        assert_eq!(
                            left.as_ref().map(|m| bits(m[i][j])),
                            right.as_ref().map(|m| bits(m[i][j]))
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn independent_blocks_preserve_weak_attenuation_and_bosma_noise() -> Result<()> {
        let mut line = three_conductors();
        // Put the isolated, strongly attenuated conductor between the weak
        // conductors to exercise port ordering for a non-contiguous block.
        line.r = vec![0.125, 0., 0., 0., 2_f64.powi(50), 0., 0., 0., 0.125];
        for coupling in [0., 0.0625] {
            line.r[2] = coupling;
            line.r[6] = coupling;
            line.g = line.r.clone();
            let s = line.scattering(0., 1.)?;
            let noise = super::super::noise::bosma_modes(&s, 6, 1.)?;
            for (sign, attenuation) in [(1., 0.125 + coupling), (-1., 0.125 - coupling)] {
                let t = s[3] + s[5] * sign;
                assert!((t.re - (-attenuation).exp()).abs() < 2e-14);
                assert!(s[0].abs() + s[2].abs() < 1e-14);
                let power: f64 = noise
                    .iter()
                    .map(|v| (v[0] + v[2] * sign).abs().powi(2) / 2.)
                    .sum();
                assert!((power - (1. - (-2. * attenuation).exp())).abs() < 5e-14);
            }
            assert_eq!(s[10], C::default());
        }
        // In a coupled block the short section must signal precision loss
        // if its weak diagonal attenuation would disappear in the Pade sum.
        line.r[1] = 0.03125;
        line.r[3] = 0.03125;
        line.g = line.r.clone();
        assert!(line
            .scattering(0., 1.)
            .unwrap_err()
            .to_string()
            .contains("precision"));
        let subnormal = f64::from_bits(1);
        assert!(RlgcLine::single(1., subnormal, 1., subnormal, 1.)
            .scattering(0., 1.)
            .unwrap_err()
            .to_string()
            .contains("underflow"));
        Ok(())
    }

    #[test]
    fn dielectric_semidefinite_boundary_and_large_series_nullspace() -> Result<()> {
        let mut line = three_conductors();
        line.r.fill(2_f64.powi(54));
        let delta = |off| DjordjevicSarkar {
            f_low: 1e6,
            f_high: 1e9,
            delta_c: vec![1., off, 1., off, 1., 1., 1., 1., 2.],
        };
        // (1,1,-1) is a null vector at zero and has energy -2^-54
        // after the perturbation, despite a rounded zero Schur pivot.
        assert!(
            PassiveModel::from_rlgc_frequency(&line, 1., Some(delta(-2_f64.powi(-55)))).is_err()
        );
        let model = PassiveModel::from_rlgc_frequency(&line, 1., Some(delta(0.)))?;
        let s = model.frequency_scattering(0.)?;
        let rho = 1. / (3. + 2_f64.powi(-53));
        for i in 0..3 {
            for j in 0..3 {
                assert!((s[i * 6 + j].re - rho).abs() < 1e-15);
                assert!((s[i * 6 + j + 3].re - (f64::from(i == j) - rho)).abs() < 1e-15);
            }
        }
        Ok(())
    }

    #[test]
    fn sections_adapt_to_the_grid_and_report_the_bragg_frequency() -> Result<()> {
        let line = RlgcLine::single(1., 10., 250e-9, 0., 100e-12);
        let (reference, td) = line.scalar_impedance_delay()?;
        let mut bragg_frequencies = vec![];
        for cycles in [2., 48.] {
            let grid: Vec<_> = (0..=96)
                .map(|i| (f64::from(i) / 96.) * cycles / td)
                .collect();
            let RlgcModel::Fitted { model, .. } =
                PassiveModel::from_rlgc(&line, reference, &grid, 0)?
            else {
                panic!()
            };
            let s = model.segmented().unwrap();
            assert!(s.taps.len() <= 8193);
            // The first reflection travels two sections. Its round-trip time
            // is the reciprocal of the section Bragg frequency N/(2*td).
            let bragg_hz = 1. / s.taps[1].0;
            bragg_frequencies.push(bragg_hz);
            let verified_hz = model.fit_band_hz().unwrap();
            assert_eq!(Some(verified_hz), grid.last().copied());
            assert!(verified_hz < bragg_hz);
            for interval in grid.windows(2) {
                let f = interval[0] + 0.37 * (interval[1] - interval[0]);
                for (a, b) in model
                    .scattering(f)
                    .into_iter()
                    .zip(line.scattering(f, reference)?)
                {
                    assert!((a - b).abs() <= 0.002);
                }
            }
        }
        assert!(bragg_frequencies[1] > bragg_frequencies[0]);
        Ok(())
    }

    #[test]
    fn resistive_line_fit_resolves_transmission_near_the_rc_corner() -> Result<()> {
        for r in [40e6, 100e6, 300e6, 100e9] {
            let line = RlgcLine::single(500e-6, r, 400e-9, 0., 200e-12);
            let RlgcModel::Fitted { model, z0 } = line.transient_model(None)? else {
                panic!()
            };
            assert_eq!(model.passivity_scale(), 1.);
            // S21 itself can be smaller than the absolute fit tolerance.
            for scale in [0.1, 1., 3., 10.] {
                let f = scale / (TAU * (r * 500e-6) * 100e-15);
                let exact = line.scattering(f, z0)?[2];
                let fit = model.scattering(f)[2];
                assert!((fit - exact).abs() < 1e-4 * exact.abs(), "r={r} f={f}");
            }
        }
        Ok(())
    }

    #[test]
    fn diffusive_and_trapped_lines_bypass_segment_synthesis() -> Result<()> {
        let diffusive = RlgcLine::single(0.02, 3162. * 50. / 0.02, 250e-9, 0., 100e-12);
        let trapped = RlgcLine::single(1., 10., 250e-9, 0., 100e-12);
        for (line, reference) in [(&diffusive, 50.), (&trapped, 50_000.)] {
            assert!(line.scalar_model(reference, &[0., 1e6])?.is_none());
        }
        let RlgcModel::Fitted { model, .. } = diffusive.ltra_model()? else {
            panic!()
        };
        assert!(model.segmented().is_none() && model.pole_count() > 0);
        let grid: Vec<_> = (0..=96).map(|i| f64::from(i) * 1e4).collect();
        let RlgcModel::Fitted { model, .. } = PassiveModel::from_rlgc(&trapped, 50_000., &grid, 8)?
        else {
            panic!()
        };
        assert!(model.segmented().is_none() && model.pole_count() > 0);
        Ok(())
    }
}
