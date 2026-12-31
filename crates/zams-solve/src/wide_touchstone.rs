//! Touchstone 1.x and 2.0 networks with real, positive port references. Matrices are
//! row-major. Only frequencies run in parallel, with every reduction in index order.
//! [`parse_touchstone`] converts to S before [`audit_passivity`] or interpolation.
//! [`Touchstone::format_certified`] exports passive reciprocal samples.
//! Projection is opt-in. The audit covers the sampled grid, and the convexity
//! guarantee applies to linear interpolation in S at fixed references.
use crate::{complex::ComplexSum, error, BranchPool, Complex64 as C, Result};

pub const MAX_WIDE_PORTS: usize = 256;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TouchstoneVersion {
    V1,
    V2,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parameter {
    S,
    Y,
    Z,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Sample {
    pub freq_hz: f64,
    /// Power waves, indexed by outgoing port then incident port.
    pub s: Vec<C>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Touchstone {
    references: Vec<f64>,
    samples: Vec<Sample>,
}

/// The same in-memory network used by the Touchstone 2.0 reader.
pub type WideTouchstoneNetwork = Touchstone;

/// Convert open-circuit SPRIM impedances Z (ohms) to S = (Z − Z₀I)(Z + Z₀I)⁻¹.
/// Use current-injection ports and leave reference terminations out of the model.
/// The grid in Hz must be nonempty, nonnegative and strictly increasing.
/// All 1 to 256 ports share one finite positive reference impedance.
/// Use [`certify_sprim_touchstone`] to check the resulting samples.
pub fn export_sprim_touchstone(
    model: &crate::sprim_rlc::SprimModel,
    freqs_hz: &[f64],
    z0_ohm: f64,
) -> Result<WideTouchstoneNetwork> {
    let n = model.ports();
    if !(1..=MAX_WIDE_PORTS).contains(&n) {
        return Err(error("invalid SPRIM Touchstone port count"));
    }
    if !z0_ohm.is_finite() || z0_ohm <= 0. {
        return Err(error("expected a finite positive reference impedance"));
    }
    if freqs_hz.is_empty() {
        return Err(error("empty SPRIM frequency grid"));
    }
    let mut omega = Vec::with_capacity(freqs_hz.len());
    let mut samples = Vec::with_capacity(freqs_hz.len());
    for &freq_hz in freqs_hz {
        check_frequency(freq_hz, &samples)?;
        samples.push(Sample { freq_hz, s: vec![] });
        omega.push(std::f64::consts::TAU * freq_hz);
    }
    let sweep = model.sweep(&omega).map_err(|e| error(e.to_string()))?;
    if sweep.len() != freqs_hz.len() {
        return Err(error("inconsistent SPRIM sample count"));
    }
    let references = vec![z0_ohm; n];
    for (sample, z) in samples.iter_mut().zip(sweep) {
        sample.s = convert(&z, Parameter::Z, Parameter::S, &references)?;
    }
    Ok(Touchstone {
        references,
        samples,
    })
}

impl Touchstone {
    /// Build a sampled network from row-major S matrices decoded by another reader.
    pub fn from_samples(references: Vec<f64>, samples: Vec<Sample>) -> Result<Self> {
        if samples.is_empty() {
            return Err(error("empty Touchstone network"));
        }
        for (i, sample) in samples.iter().enumerate() {
            check_frequency(sample.freq_hz, &samples[..i])?;
            check_matrix(&sample.s, &references)?;
        }
        Ok(Self {
            references,
            samples,
        })
    }

    pub fn ports(&self) -> usize {
        self.references.len()
    }

    pub fn references(&self) -> &[f64] {
        &self.references
    }

    pub fn samples(&self) -> &[Sample] {
        &self.samples
    }

    /// Full S RI in Hz, with at most four pairs per line. Require sampled
    /// gain ≤ 1 + 1e-12 and absolute reciprocity error ≤ 1e-12 before export.
    /// Use v2 for distinct port impedances. V1 needs the .sNp count on read.
    pub fn format_certified(&self, version: TouchstoneVersion, workers: usize) -> Result<String> {
        use std::fmt::Write;
        const TOL: f64 = 1e-12;
        let n = self.ports();
        let v2 = version == TouchstoneVersion::V2;
        let Some(&z0) = self.references.first() else {
            return Err(error("missing reference impedance"));
        };
        let mixed = self.references.iter().any(|&r| r != z0);
        if self.samples.is_empty() || (mixed && !v2) {
            return Err(error("empty network or mixed references in v1"));
        }
        let failed = |_| error("Touchstone formatting failed");
        let mut text = String::new();
        if v2 {
            text.push_str("[Version] 2.0\n");
        }
        writeln!(text, "# Hz S RI R {z0:e}").map_err(failed)?;
        if v2 {
            writeln!(text, "[Number of Ports] {n}").map_err(failed)?;
            if n == 2 {
                text.push_str("[Two-Port Data Order] 21_12\n");
            }
            writeln!(text, "[Number of Frequencies] {}", self.samples.len()).map_err(failed)?;
            if mixed {
                text.push_str("[Reference]");
                for r in &self.references {
                    write!(text, " {r:e}").map_err(failed)?;
                }
                text.push('\n');
            }
            text.push_str("[Network Data]\n");
        }
        let points = BranchPool::map_sweep(
            self.samples.len(),
            workers,
            || Ok(()),
            |_, i| {
                let Sample { freq_hz, s } = &self.samples[i];
                check_frequency(*freq_hz, &self.samples[..i])?;
                check_matrix(s, &self.references)?;
                if max_skew(s, n) > TOL || gram_margin(s, n, 1. + TOL).is_none() {
                    return Err(error(format!(
                        "uncertified Touchstone sample at {freq_hz} Hz"
                    )));
                }
                let mut point = format!("{freq_hz:e}");
                let width = if n == 2 { 4 } else { n };
                for k in 0..s.len() {
                    let z = s[if n == 2 { [0, 2, 1, 3][k] } else { k }];
                    write!(point, " {:e} {:e}", z.re, z.im).map_err(failed)?;
                    if k % width == width - 1 || k % width % 4 == 3 {
                        point.push('\n');
                    }
                }
                Ok(point)
            },
        )?;
        text.extend(points);
        if v2 {
            text.push_str("[End]\n");
        }
        Ok(text)
    }

    /// Resample a strictly increasing in-band grid. Each interpolant lies in
    /// the convex spectral unit ball if its two neighbors do.
    pub fn interpolate(&self, grid_hz: &[f64]) -> Result<Self> {
        let mut samples = Vec::new();
        if grid_hz.is_empty() {
            return Err(error("empty interpolation grid"));
        }
        let mut hi = 0;
        for &freq_hz in grid_hz {
            check_frequency(freq_hz, &samples)?;
            while hi < self.samples.len() && self.samples[hi].freq_hz < freq_hz {
                hi += 1;
            }
            let outside = || error("Touchstone extrapolation is undefined");
            let b = self.samples.get(hi).ok_or_else(outside)?;
            if b.freq_hz == freq_hz {
                samples.push(b.clone());
                continue;
            }
            let a = &self.samples[hi.checked_sub(1).ok_or_else(outside)?];
            let t = (freq_hz - a.freq_hz) / (b.freq_hz - a.freq_hz);
            let s: Vec<_> =
                a.s.iter()
                    .zip(&b.s)
                    .map(|(&x, &y)| x * (1. - t) + y * t)
                    .collect();
            if s.iter().any(|z| !z.is_finite()) {
                return Err(error("nonfinite Touchstone interpolation"));
            }
            samples.push(Sample { freq_hz, s });
        }
        Ok(Self {
            references: self.references.clone(),
            samples,
        })
    }
}

fn check_frequency(hz: f64, previous: &[Sample]) -> Result<()> {
    if !hz.is_finite() || hz.is_sign_negative() || previous.last().is_some_and(|p| hz <= p.freq_hz)
    {
        return Err(error(
            "expected finite, increasing, nonnegative frequencies",
        ));
    }
    Ok(())
}

fn number(word: &str) -> Result<f64> {
    word.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| error(format!("invalid Touchstone number {word:?}")))
}

fn impedance(word: &str) -> Result<f64> {
    let z = number(word)?;
    if z <= 0. {
        return Err(error("nonpositive reference impedance"));
    }
    Ok(z)
}

fn header(line: &str) -> Result<(String, &str)> {
    let (key, value) = line
        .strip_prefix('[')
        .and_then(|s| s.split_once(']'))
        .filter(|(_, v)| v.is_empty() || v.starts_with(char::is_whitespace))
        .ok_or_else(|| error("malformed Touchstone header"))?;
    Ok((key.to_ascii_uppercase(), value.trim()))
}

fn count(value: &str) -> Result<usize> {
    value
        .parse()
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| error("expected a positive count"))
}

/// Read explicit options and full S matrices from v1 using the .sNp port
/// count. For v2, also allow Y (siemens) or Z (ohms) and optional filename
/// validation. Require port and frequency counts, network data and end marker.
/// The following header rules apply only to v2. Matrix format defaults to Full.
/// Two-port files must specify `[Two-Port Data Order]` as `12_21` or `21_12`.
/// All other port counts forbid this header.
pub fn parse_touchstone(text: &str, expected_ports: Option<usize>) -> Result<Touchstone> {
    let mut lines = text
        .lines()
        .map(|line| line.split('!').next().unwrap().trim())
        .filter(|line| !line.is_empty());
    let mut next = || {
        lines
            .next()
            .ok_or_else(|| error("unexpected end of Touchstone input"))
    };
    let mut options = next()?;
    let legacy = options.starts_with('#');
    if !legacy {
        let (version, value) = header(options)?;
        if version != "VERSION" || value != "2.0" {
            return Err(error("expected Touchstone [Version] 2.0"));
        }
        options = next()?;
    }
    let options = options.to_ascii_uppercase();
    let options: Vec<_> = options.split_whitespace().collect();
    let ["#", unit, kind, format, "R", z] = options[..] else {
        return Err(error("expected # unit parameter format R impedance"));
    };
    let default = impedance(z)?;
    let scale = match unit {
        "HZ" => 1.,
        "KHZ" => 1e3,
        "MHZ" => 1e6,
        "GHZ" => 1e9,
        _ => return Err(error("unsupported frequency unit")),
    };
    let from = match kind {
        "S" => Parameter::S,
        "Y" => Parameter::Y,
        "Z" => Parameter::Z,
        _ => return Err(error("expected S, Y or Z")),
    };
    let n = if legacy {
        if from != Parameter::S {
            return Err(error("expected S parameters in Touchstone v1"));
        }
        expected_ports.ok_or_else(|| error("missing .sNp port count"))?
    } else {
        let (key, value) = header(next()?)?;
        if key != "NUMBER OF PORTS" {
            return Err(error("missing [Number of Ports]"));
        }
        count(value)?
    };
    if !(1..=MAX_WIDE_PORTS).contains(&n) || expected_ports.is_some_and(|p| p != n) {
        return Err(error("invalid or inconsistent Touchstone port count"));
    }
    let (mut frequencies, mut references, mut matrix, mut order) = (None, None, None, None);
    loop {
        if legacy {
            order = Some(n == 2);
            break;
        }
        let (key, value) = header(next()?)?;
        let upper = value.to_ascii_uppercase();
        match key.as_str() {
            "NUMBER OF FREQUENCIES" if frequencies.is_none() => frequencies = Some(count(value)?),
            "TWO-PORT DATA ORDER"
                if n == 2 && order.is_none() && matches!(upper.as_str(), "12_21" | "21_12") =>
            {
                order = Some(upper == "21_12");
            }
            "REFERENCE" if references.is_none() => {
                let mut refs = Vec::with_capacity(n);
                let mut row = value;
                loop {
                    for word in row.split_whitespace() {
                        if refs.len() == n {
                            return Err(error("too many Touchstone references"));
                        }
                        refs.push(impedance(word)?);
                    }
                    if refs.len() == n {
                        break;
                    }
                    row = next()?;
                }
                references = Some(refs);
            }
            "MATRIX FORMAT"
                if matrix.is_none() && matches!(upper.as_str(), "FULL" | "LOWER" | "UPPER") =>
            {
                matrix = Some(upper);
            }
            "NETWORK DATA" if value.is_empty() => break,
            _ => return Err(error(format!("invalid or repeated Touchstone [{key}]"))),
        }
    }
    if n == 2 && order.is_none() {
        return Err(error("missing [Two-Port Data Order]"));
    }
    let references = references.unwrap_or_else(|| vec![default; n]);
    let matrix = matrix.as_deref().unwrap_or("FULL");
    // Never allocate based on the untrusted declared frequency count.
    let mut samples = Vec::new();
    if !legacy && frequencies.is_none() {
        return Err(error("missing [Number of Frequencies]"));
    }
    while frequencies != Some(samples.len()) {
        let line = match next() {
            Err(_) if legacy && !samples.is_empty() => break,
            line => line?,
        };
        let mut words = line.split_whitespace();
        let freq_hz = number(words.next().ok_or_else(|| error("missing frequency"))?)? * scale;
        check_frequency(freq_hz, &samples)?;
        let mut s = vec![C::default(); n * n];
        for i in 0..n {
            let columns = match matrix {
                "LOWER" => 0..i + 1,
                "UPPER" => i..n,
                _ => 0..n,
            };
            for j in columns {
                let a = number(match words.next() {
                    Some(word) => word,
                    None => {
                        words = next()?.split_whitespace();
                        words.next().unwrap()
                    }
                })?;
                let b = number(
                    words
                        .next()
                        .ok_or_else(|| error("truncated Touchstone pair"))?,
                )?;
                let x = match format {
                    "RI" => C::new(a, b),
                    "MA" if a >= 0. => C::unit_degrees(b) * a,
                    "DB" => C::unit_degrees(b) * 10f64.powf(a / 20.),
                    _ => return Err(error("invalid Touchstone format or magnitude")),
                };
                if !x.is_finite() {
                    return Err(error("nonfinite Touchstone entry"));
                }
                s[i * n + j] = x;
                if matrix != "FULL" {
                    s[j * n + i] = x;
                }
            }
        }
        if words.next().is_some() {
            return Err(error("extra Touchstone matrix entries"));
        }
        if order == Some(true) {
            s.swap(1, 2);
        }
        if from != Parameter::S {
            s = convert(&s, from, Parameter::S, &references)?;
        }
        samples.push(Sample { freq_hz, s });
    }
    if !legacy && (!next()?.eq_ignore_ascii_case("[End]") || lines.next().is_some()) {
        return Err(error("expected final [End] after declared frequencies"));
    }
    Ok(Touchstone {
        references,
        samples,
    })
}

fn symmetric(a: &[C], n: usize) -> bool {
    (0..n).all(|i| (0..i).all(|j| a[i * n + j] == a[j * n + i]))
}

// Both conversion and spectral projection commute with transposition.
// Remove asymmetric roundoff only for exactly reciprocal inputs.
fn symmetrize(a: &mut [C], n: usize) {
    for i in 0..n {
        for j in 0..i {
            let (x, y) = (a[i * n + j], a[j * n + i]);
            let z = C::new(x.re.midpoint(y.re), x.im.midpoint(y.im));
            a[i * n + j] = z;
            a[j * n + i] = z;
        }
    }
}

fn check_matrix(a: &[C], references: &[f64]) -> Result<()> {
    let n = references.len();
    if !(1..=MAX_WIDE_PORTS).contains(&n)
        || a.len() != n * n
        || references.iter().any(|&r| !r.is_finite() || r <= 0.)
        || a.iter().any(|z| !z.is_finite())
    {
        return Err(error("invalid matrix dimensions, entries or references"));
    }
    Ok(())
}

/// Convert a square matrix between S, Y (siemens) and Z (ohms) using one
/// partial-pivoted complex LU solve. No intermediate Y or Z must exist.
pub fn convert(a: &[C], from: Parameter, to: Parameter, references: &[f64]) -> Result<Vec<C>> {
    use Parameter::*;
    check_matrix(a, references)?;
    let n = references.len();
    if from == to {
        return Ok(a.to_vec());
    }
    // Keep a common Z₀ exact even on off-diagonal entries.
    let factor = |i: usize, j: usize| {
        if references[i] == references[j] {
            references[i]
        } else {
            references[i].sqrt() * references[j].sqrt()
        }
    };
    let waves = from == S || to == S;
    let mut rows = vec![vec![C::default(); 2 * n]; n];
    let mut scale = if waves { 1_f64 } else { 0. };
    for (i, row) in rows.iter_mut().enumerate() {
        for j in 0..n {
            let one = C::new(f64::from(i == j), 0.);
            let mut x = a[i * n + j];
            // (I + X)^{-1}(I - X) is also the right quotient since the
            // factors commute. Impedance uses -S on input or -S on output.
            if waves {
                x = match (from, to) {
                    (S, Z) => x * -1.,
                    (Y, S) => x * factor(i, j),
                    (Z, S) => C::new(x.re / factor(i, j), x.im / factor(i, j)),
                    _ => x,
                };
                row[j] = one + x;
                row[n + j] = one - x;
            } else {
                row[j] = x;
                row[n + j] = one;
            }
            scale = scale.max(row[j].abs());
        }
    }
    // Skip only exact zeros on both passes. A fixed bandwidth then needs
    // quadratic work including all right hand sides, even when S is dense.
    for k in 0..n {
        let p = (k..n)
            .max_by(|&i, &j| rows[i][k].abs().total_cmp(&rows[j][k].abs()))
            .unwrap();
        rows.swap(k, p);
        let (pivot, below) = rows[k..].split_first_mut().unwrap();
        if !pivot[k].is_finite() || pivot[k].abs() <= n as f64 * f64::EPSILON * scale {
            return Err(error("singular or ill-conditioned Touchstone conversion"));
        }
        for row in below {
            if row[k] == C::default() {
                continue;
            }
            let m = row[k] / pivot[k];
            for (x, &y) in row[k + 1..].iter_mut().zip(&pivot[k + 1..]) {
                *x -= m * y;
            }
        }
    }
    let mut out = vec![C::default(); n * n];
    for k in (0..n).rev() {
        let (above, rest) = rows.split_at_mut(k);
        let pivot = &rest[0];
        let solution = &mut out[k * n..(k + 1) * n];
        for (x, &y) in solution.iter_mut().zip(&pivot[n..]) {
            *x = y / pivot[k];
        }
        for row in above {
            let m = row[k];
            if m == C::default() {
                continue;
            }
            for (x, &y) in row[n..].iter_mut().zip(&*solution) {
                *x -= m * y;
            }
        }
    }
    for (k, z) in out.iter_mut().enumerate() {
        let r = factor(k / n, k % n);
        *z = match (from, to) {
            (S, Y) => C::new(z.re / r, z.im / r),
            (S, Z) => *z * r,
            (Z, S) => *z * -1.,
            _ => *z,
        };
        if !z.is_finite() {
            return Err(error("nonfinite Touchstone conversion"));
        }
    }
    if symmetric(a, n) {
        symmetrize(&mut out, n);
    }
    Ok(out)
}

struct Mode {
    sigma: f64,
    u: Vec<C>,
    v: Vec<C>,
}

fn rotate(x: &mut [C], y: &mut [C], c: f64, s: C) {
    for (a, b) in x.iter_mut().zip(y) {
        (*a, *b) = (*a * c - *b * s.conj(), *b * c + *a * s);
    }
}

fn power(x: &[C]) -> f64 {
    let mut sum = ComplexSum::default();
    for &z in x {
        sum.add_product(z.conj(), z);
    }
    sum.value().re
}

fn peak_component(a: &[C]) -> f64 {
    a.iter()
        .fold(0_f64, |m, z| m.max(z.re.abs()).max(z.im.abs()))
}

// One-sided cyclic Jacobi. The columns in u are (S / scale) V during
// the sweeps. Each rotation diagonalizes a 2x2 block of their Gram matrix.
fn svd(a: &[C], n: usize) -> Result<Vec<Mode>> {
    // Exact power-of-two normalization keeps all dot products in range.
    let scale = f64::from_bits(peak_component(a).to_bits() & (0x7ff << 52)).max(f64::MIN_POSITIVE);
    let scaled: Vec<_> = a
        .iter()
        .map(|z| C::new(z.re / scale, z.im / scale))
        .collect();
    let mut modes: Vec<_> = (0..n)
        .map(|j| {
            let u = scaled.chunks_exact(n).map(|row| row[j]).collect();
            let mut v = vec![C::default(); n];
            v[j].re = 1.;
            Mode { sigma: 0., u, v }
        })
        .collect();
    for _ in 0..64 {
        let mut changed = false;
        for q in 1..n {
            let (left, right) = modes.split_at_mut(q);
            let y = &mut right[0];
            for x in left {
                let (mut aa, mut bb, mut dot) = (0., 0., ComplexSum::default());
                let mut overlap = 0.;
                for (&p, &r) in x.u.iter().zip(&y.u) {
                    aa += p.re * p.re + p.im * p.im;
                    bb += r.re * r.re + r.im * r.im;
                    // Compensate cancellation against near-null columns.
                    dot.add(p.conj() * r);
                    overlap += (p.re.abs() + p.im.abs()) * (r.re.abs() + r.im.abs());
                }
                let ab = dot.value();
                let b = ab.abs();
                // Scale the roundoff floor by participating products. Tiny
                // coherent couplings between lossless ports can add up to gain.
                if b <= 4. * f64::EPSILON * overlap.max(f64::EPSILON) {
                    continue;
                }
                let d = 0.5 * (bb - aa);
                let t = b.copysign(d) / (d.abs() + d.hypot(b));
                let c = 1. / (1. + t * t).sqrt();
                let s = ab * (t * c / b);
                rotate(&mut x.u, &mut y.u, c, s);
                rotate(&mut x.v, &mut y.v, c, s);
                changed = true;
            }
        }
        if changed {
            continue;
        }
        // Re-evaluate the Rayleigh quotients against the input. Accumulated
        // rotation roundoff must not act as extra gain near unit transmission.
        for mode in &mut modes {
            for (u, row) in mode.u.iter_mut().zip(scaled.chunks_exact(n)) {
                let mut sum = ComplexSum::default();
                for (&a, &v) in row.iter().zip(&mode.v) {
                    sum.add_product(a, v);
                }
                *u = sum.value();
            }
            let (uu, vv) = (power(&mode.u), power(&mode.v));
            let mut norm = uu.sqrt();
            mode.sigma = if uu < f64::MIN_POSITIVE {
                // A finite passive mode beside a huge gain can disappear
                // when squared in the common normalization.
                norm = mode.u.iter().fold(0_f64, |m, z| m.hypot(z.abs()));
                scale * norm / vv.sqrt()
            } else {
                scale * (uu / vv).sqrt()
            };
            if !mode.sigma.is_finite() {
                return Err(error("nonfinite Touchstone singular value"));
            }
            if norm > 0. {
                for (u, v) in mode.u.iter_mut().zip(&mut mode.v) {
                    *u = C::new(u.re / norm, u.im / norm);
                    *v = *v * vv.sqrt().recip();
                }
            }
        }
        return Ok(modes);
    }
    Err(error("Touchstone Jacobi SVD did not converge"))
}

#[derive(Clone, Debug, PartialEq)]
pub struct SampleAudit {
    pub freq_hz: f64,
    pub max_sigma: f64,
    /// Relative Frobenius norm of S - S^T, defined as zero at S = 0.
    pub reciprocity_defect: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PassivityReport {
    pub samples: Vec<SampleAudit>,
    pub max_sigma: f64,
    pub worst_freq_hz: f64,
    pub max_reciprocity_defect: f64,
    /// Count of frequencies with an estimated singular value strictly greater than one.
    pub violation_count: usize,
}

fn max_sigma(modes: &[Mode]) -> f64 {
    modes.iter().fold(0_f64, |m, x| m.max(x.sigma))
}

fn max_skew(s: &[C], n: usize) -> f64 {
    s.iter()
        .enumerate()
        .fold(0_f64, |m, (k, &z)| m.max((z - s[k % n * n + k / n]).abs()))
}

// Smallest Cholesky pivot of bound² I - SᴴS, or None for a failed bound.
// Accumulate the diagonal shift with the products to retain near-unit losses.
fn gram_margin(s: &[C], n: usize, bound: f64) -> Option<f64> {
    let mut l = vec![C::default(); n * n];
    let mut min = f64::INFINITY;
    for i in 0..n {
        for j in 0..=i {
            let mut sum = ComplexSum::default();
            if i == j {
                sum.add_product(C::new(bound, 0.), C::new(-bound, 0.));
            }
            for row in s.chunks_exact(n) {
                sum.add_product(row[i].conj(), row[j]);
            }
            for k in 0..j {
                sum.add_product(l[i * n + k], l[j * n + k].conj());
            }
            let z = sum.value() * -1.;
            if !z.is_finite() {
                return None;
            }
            if i == j {
                if z.re < 0. {
                    return None;
                }
                min = min.min(z.re);
                l[i * n + j].re = z.re.sqrt();
            } else if z != C::default() {
                // A zero pivot requires a zero residual column.
                let d = l[j * n + j].re;
                if d == 0. {
                    return None;
                }
                l[i * n + j] = C::new(z.re / d, z.im / d);
            }
        }
    }
    Some(min)
}

#[derive(Clone, Debug, PartialEq)]
pub struct SprimTouchstoneCertificate {
    /// Largest absolute entry of S - Sᵀ over all samples.
    pub max_reciprocity_defect: f64,
    pub max_sigma: f64,
}

/// Require |Sᵢⱼ - Sⱼᵢ| ≤ tol and σ_max(S) ≤ 1 + tol on the sampled grid.
/// Measure the exported S matrices directly, without projecting them.
pub fn certify_sprim_touchstone(
    data: &WideTouchstoneNetwork,
    tol: f64,
) -> Result<SprimTouchstoneCertificate> {
    if !tol.is_finite() || tol < 0. || data.samples.is_empty() {
        return Err(error("invalid certificate tolerance or empty network"));
    }
    let n = data.ports();
    let mut cert = SprimTouchstoneCertificate {
        max_reciprocity_defect: 0.,
        max_sigma: 0.,
    };
    for (index, sample) in data.samples.iter().enumerate() {
        check_frequency(sample.freq_hz, &data.samples[..index])?;
        let s = &sample.s;
        check_matrix(s, &data.references)?;
        cert.max_reciprocity_defect = cert.max_reciprocity_defect.max(max_skew(s, n));
        if cert.max_reciprocity_defect > tol {
            return Err(error(format!(
                "reciprocity defect {} exceeds {tol} at {} Hz",
                cert.max_reciprocity_defect, sample.freq_hz
            )));
        }
        cert.max_sigma = cert.max_sigma.max(max_sigma(&svd(s, n)?));
        if cert.max_sigma > 1. + tol {
            return Err(error(format!(
                "singular value {} exceeds 1 + {tol} at {} Hz",
                cert.max_sigma, sample.freq_hz
            )));
        }
    }
    Ok(cert)
}

fn defect(a: &[C], n: usize) -> f64 {
    let scale = peak_component(a);
    if scale == 0. {
        return 0.;
    }
    let normalized = |z: C| C::new(z.re / scale, z.im / scale);
    let (mut skew, mut norm) = (0_f64, 0_f64);
    for (k, &z) in a.iter().enumerate() {
        let x = normalized(z);
        norm = norm.hypot(x.abs());
        skew = skew.hypot((x - normalized(a[k % n * n + k / n])).abs());
    }
    skew / norm
}

/// Compare each Jacobi SVD estimate of the largest singular value to one
/// without a gain tolerance. Roundoff can change the verdict near unity.
/// Ties for the maximum use the first frequency.
pub fn audit_passivity(data: &Touchstone, workers: usize) -> Result<PassivityReport> {
    let n = data.ports();
    let samples = BranchPool::map_sweep(
        data.samples.len(),
        workers,
        || Ok(()),
        |_, i| {
            let sample = &data.samples[i];
            Ok(SampleAudit {
                freq_hz: sample.freq_hz,
                max_sigma: max_sigma(&svd(&sample.s, n)?),
                reciprocity_defect: defect(&sample.s, n),
            })
        },
    )?;
    let mut report = PassivityReport {
        max_sigma: 0.,
        worst_freq_hz: samples[0].freq_hz,
        max_reciprocity_defect: 0.,
        violation_count: 0,
        samples,
    };
    for point in &report.samples {
        if point.max_sigma > report.max_sigma {
            report.max_sigma = point.max_sigma;
            report.worst_freq_hz = point.freq_hz;
        }
        report.max_reciprocity_defect = report.max_reciprocity_defect.max(point.reciprocity_defect);
        report.violation_count += usize::from(point.max_sigma > 1.);
    }
    Ok(report)
}

#[derive(Clone, Debug, PartialEq)]
pub struct Projection {
    pub network: Touchstone,
    /// Frobenius distance over all entries and frequencies together.
    pub frobenius_delta: f64,
}

fn project(sample: &Sample, n: usize, cap: f64) -> Result<Sample> {
    let modes = svd(&sample.s, n)?;
    let peak = max_sigma(&modes);
    if peak <= cap {
        return Ok(sample.clone());
    }
    // Subtract just the excess dyads, preserving the unmodified subspace.
    // For large gains reconstruct directly to avoid catastrophic cancellation.
    let rebuild = peak > 2. * cap;
    let mut out = sample.clone();
    let reciprocal = symmetric(&sample.s, n);
    let mut target = cap;
    for _ in 0..4 {
        if rebuild {
            out.s.fill(C::default());
        } else {
            out.s.copy_from_slice(&sample.s);
        }
        for mode in &modes {
            let change = match (rebuild, mode.sigma > cap) {
                (false, false) => continue,
                (false, true) => target - mode.sigma,
                (true, false) => mode.sigma,
                (true, true) => target,
            };
            for (row, &u) in out.s.chunks_exact_mut(n).zip(&mode.u) {
                for (z, &v) in row.iter_mut().zip(&mode.v) {
                    *z += u * change * v.conj();
                }
            }
        }
        if reciprocal {
            symmetrize(&mut out.s, n);
        }
        let excess = max_sigma(&svd(&out.s, n)?) - cap;
        if excess <= 0. {
            return Ok(out);
        }
        if excess > 32. * n as f64 * f64::EPSILON * cap {
            return Err(error("excessive residual in Touchstone projection"));
        }
        // A rounded cluster can straddle the boundary. Retry from the
        // original vectors, nudging only clipped modes inward by the residual.
        target -= excess + 4. * f64::EPSILON * cap;
    }
    Err(error("could not certify Touchstone projection"))
}

/// Project onto the spectral ball of radius `1 - epsilon` for `0 <= epsilon < 1`.
/// Mirsky's inequality, derived from von Neumann's trace inequality, bounds the
/// Frobenius distance from below by the Euclidean distance between singular
/// value vectors. Keeping the singular vectors and clipping each singular value
/// to the radius attains this bound in exact arithmetic.
/// The budget applies to the whole grid.
/// Failure leaves the original network intact and exposes no partial projection.
pub fn enforce_passivity(
    data: &Touchstone,
    epsilon: f64,
    max_frobenius_delta: f64,
    workers: usize,
) -> Result<Projection> {
    if !(0.0..1.0).contains(&epsilon)
        || !max_frobenius_delta.is_finite()
        || max_frobenius_delta < 0.
    {
        return Err(error("invalid passivity margin or Frobenius budget"));
    }
    let samples = BranchPool::map_sweep(
        data.samples.len(),
        workers,
        || Ok(()),
        |_, i| project(&data.samples[i], data.ports(), 1. - epsilon),
    )?;
    let mut frobenius_delta = 0_f64;
    for (a, b) in data.samples.iter().zip(&samples) {
        for (&x, &y) in a.s.iter().zip(&b.s) {
            frobenius_delta = frobenius_delta.hypot((x - y).abs());
        }
    }
    if !frobenius_delta.is_finite() || frobenius_delta > max_frobenius_delta {
        return Err(error(format!("Touchstone projection exceeds Frobenius budget ({frobenius_delta} > {max_frobenius_delta})")));
    }
    Ok(Projection {
        network: Touchstone {
            references: data.references.clone(),
            samples,
        },
        frobenius_delta,
    })
}

#[cfg(test)]
mod tests {
    use super::{Parameter::*, *};
    use TouchstoneVersion::{V1, V2};

    #[test]
    fn coupled_s128p_sprim_through_28_ghz() -> std::result::Result<(), Box<dyn std::error::Error>> {
        use crate::{linear::Matrix, sprim_rlc::Rlc};
        const N: usize = 128;
        // Two mutually coupled series sections per line, loaded by R || C.
        // Equal section currents allow SPRIM to remove the midpoint states.
        let (mut g, mut c) = (Matrix::new(3 * N), Matrix::new(3 * N));
        let (mut l, mut e) = (Matrix::new(2 * N), Matrix::new(2 * N));
        let mut b = vec![vec![0.; 3 * N]; N];
        for (i, port) in b.iter_mut().enumerate() {
            port[i] = 1.;
            let load = 2 * N + i;
            g.add(load, load, 1. / (40. + (i % 16) as f64));
            c.add(load, load, 50e-15);
            for j in [i, i + N] {
                e.add(j, j, 1.);
                e.add(j, j + N, -1.);
                l.add(j, j, 60e-12);
                if i > 0 {
                    l.add(j, j - 1, 9e-12);
                    l.add(j - 1, j, 9e-12);
                }
            }
        }
        let full = Rlc::new(g, c, l, e, b)?;
        let hz: [_; 8] = std::array::from_fn(|i| i as f64 * 4e9);
        let reference = full.sweep(&hz.map(|f| f * std::f64::consts::TAU))?;
        let bits = |net: &Touchstone| {
            net.samples
                .iter()
                .flat_map(|p| &p.s)
                .map(|z| (z.re.to_bits(), z.im.to_bits()))
                .collect::<Vec<_>>()
        };
        let mut baseline = None;
        for workers in [1, 4, 8] {
            let model = full.reduce(&[(0., 1)], 1e-11, workers)?;
            assert!(model.reduced().states() < full.states());
            let net = export_sprim_touchstone(&model, &hz, 50.)?;
            let files = [
                net.format_certified(V1, workers)?,
                net.format_certified(V2, workers)?,
            ];
            let raw = bits(&net);
            if let Some(expected) = &baseline {
                assert!(&(raw, files) == expected, "diverged at {workers} workers");
                continue;
            }
            assert_eq!(net.ports(), N);
            assert_eq!(net.samples.len(), hz.len());
            assert!(net.samples[7].s[126 * N + 127].abs() > 0.01);
            let cert = certify_sprim_touchstone(&net, 1e-12)?;
            assert!(cert.max_sigma < 1. && cert.max_reciprocity_defect < 1e-12);
            let mut worst = 0_f64;
            for (p, z) in net.samples.iter().zip(&reference) {
                assert_eq!(p.s.len(), N * N);
                assert!(gram_margin(&p.s, N, 1.).is_some_and(|d| d > 0.));
                let target = convert(z, Z, S, net.references())?;
                for (&a, b) in p.s.iter().zip(target) {
                    worst = worst.max((a - b).abs());
                }
            }
            eprintln!("{cert:?}, peak S error vs full MNA {worst:e}");
            assert!(worst < 1e-12);
            for file in &files {
                assert!(parse_touchstone(file, Some(N - 1)).is_err());
                let parsed = parse_touchstone(file, Some(N))?;
                assert!(parsed == net && bits(&parsed) == raw);
            }
            baseline = Some((raw, files));
        }
        Ok(())
    }

    #[test]
    fn reject_invalid_s128p_and_coherent_gain() {
        let mut net = Touchstone {
            references: vec![50.; 128],
            samples: vec![Sample {
                freq_hz: 28e9,
                s: vec![C::new(0., (1. + 2e-12) / 128.); 128 * 128],
            }],
        };
        let reject = |net: &Touchstone| {
            assert!(net.format_certified(V1, 1).is_err());
            assert!(certify_sprim_touchstone(net, 1e-12).is_err());
        };
        reject(&net);
        net.samples[0].s.fill(C::default());
        for x in [2e-12, f64::NAN, f64::INFINITY] {
            net.samples[0].s[127 * 128].im = x;
            reject(&net);
        }
        net.samples[0].s[127 * 128].im = 0.;
        for r in [0., -1., f64::NAN] {
            net.references.fill(r);
            reject(&net);
        }
        net.references.fill(50.);
        net.samples[0].s.pop();
        reject(&net);
    }

    #[test]
    fn legacy_order_and_mixed_references() -> Result<()> {
        let text = "# Hz S RI R 50\n1 0 0 1 0 0 0 0 0";
        assert!(parse_touchstone(text, None).is_err());
        let mut net = parse_touchstone(text, Some(2))?;
        assert_eq!(net.samples[0].s[2].re, 1.);
        net.samples[0].s[1].re = 1. + 5e-13;
        let file = net.format_certified(V1, 1)?;
        assert_eq!(parse_touchstone(&file, Some(2))?, net);
        net.references[1] = 75.;
        assert!(net.format_certified(V1, 1).is_err());
        let file = net.format_certified(V2, 1)?;
        assert_eq!(parse_touchstone(&file, None)?, net);
        Ok(())
    }

    fn two_port(s: [C; 4]) -> Result<Touchstone> {
        use std::fmt::Write;
        let mut text = String::from(
            "[Version] 2.0\n# Hz S RI R 50\n[Number of Ports] 2\n\
            [Two-Port Data Order] 12_21\n[Number of Frequencies] 2\n[Network Data]\n\
            0 0 0 0 0 0 0 0 0\n1e9",
        );
        for x in s {
            write!(text, " {} {}", x.re, x.im).unwrap();
        }
        text.push_str("\n[End]\n");
        parse_touchstone(&text, Some(2))
    }

    #[test]
    fn nonreciprocal_two_port_round_trip_12_21() -> Result<()> {
        let s = [0.1, -0.2, 0.3, -0.4].map(|x| C::new(x, x / 2.));
        assert_eq!(two_port(s)?.samples[1].s, s);
        Ok(())
    }

    #[test]
    fn sprim_certificate_checks_absolute_skew_and_coherent_gain() -> Result<()> {
        let mut net = two_port([C::new(0.6, 0.); 4])?;
        // Every entry is below unity but the common mode has gain 1.2.
        assert!(certify_sprim_touchstone(&net, 1e-12).is_err());
        assert!((certify_sprim_touchstone(&net, 0.21)?.max_sigma - 1.2).abs() < 1e-14);
        net.samples[1].s.fill(C::default());
        net.samples[1].s[1] = C::new(3e-8, -4e-8);
        assert!(certify_sprim_touchstone(&net, 4.9e-8).is_err());
        let cert = certify_sprim_touchstone(&net, 5.1e-8)?;
        assert!((cert.max_reciprocity_defect - 5e-8).abs() < 1e-22);
        assert!((cert.max_sigma - 5e-8).abs() < 1e-22);
        net.samples[1].s[1] = C::default();
        net.samples[0].s[0].re = 1. + 5e-13;
        certify_sprim_touchstone(&net, 1e-12)?;
        for tol in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(certify_sprim_touchstone(&net, tol).is_err());
        }
        net.samples[1].s.pop();
        assert!(certify_sprim_touchstone(&net, 1e-12).is_err());
        Ok(())
    }

    #[test]
    fn mixed_references_and_nonreciprocal_phase() -> Result<()> {
        // S² = 0, so normalized Y = I - 2S and normalized Z = I + 2S.
        let zero = C::default();
        let s = [zero, C::new(0., 0.5), zero, zero];
        let y = [C::new(0.04, 0.), C::new(0., -0.02), zero, C::new(0.01, 0.)];
        let z = [C::new(25., 0.), C::new(0., 50.), zero, C::new(100., 0.)];
        let cases = [(S, s), (Y, y), (Z, z)];
        for (from, matrix) in cases {
            for (to, expected) in cases {
                let actual = convert(&matrix, from, to, &[25., 100.])?;
                for (a, b) in actual.into_iter().zip(expected) {
                    assert!((a - b).abs() < 1e-13);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn pivot_and_singular_conversions() -> Result<()> {
        let r = [50., 50.];
        let (zero, one) = (C::default(), C::new(1., 0.));
        let swap = [zero, one, one, zero];
        assert_eq!(convert(&swap, Y, Z, &r)?, swap);
        for to in [Y, Z] {
            assert!(convert(&swap, S, to, &r).is_err());
        }
        for (from, to, x) in [(Y, S, -0.02), (Z, S, -50.), (Z, Y, 0.), (Y, Z, 0.)] {
            assert!(convert(&[C::new(x, 0.)], from, to, &[50.]).is_err());
        }
        assert_eq!(convert(&[zero], Y, S, &[50.])?, [one]);
        assert_eq!(convert(&[zero], Z, S, &[50.])?, [one * -1.]);
        assert!(convert(&[one], S, Y, &r).is_err());
        assert!(convert(&[], S, Y, &[]).is_err());
        assert!(convert(&[one], S, Y, &[f64::NAN]).is_err());
        assert!(convert(&[C::new(0., f64::INFINITY)], S, Z, &[50.]).is_err());
        Ok(())
    }

    #[test]
    fn scaled_rank_deficient_and_zero_spectra() -> Result<()> {
        for x in [0., 1e-220, 1., 1e220] {
            let a = [C::new(0., x), C::new(x, 0.), C::default(), C::default()];
            let peak = max_sigma(&svd(&a, 2)?);
            assert!((peak - x.hypot(x)).abs() <= x * 1e-14);
            assert_eq!(defect(&a, 2), if x == 0. { 0. } else { 1. });
        }
        assert!(svd(&[C::new(f64::MAX, f64::MAX)], 1).is_err());
        let mut s = vec![C::default(); 4];
        s[0].re = 1e220;
        s[3].im = 0.5;
        let projected = project(&Sample { freq_hz: 0., s }, 2, 1.)?;
        assert_eq!(projected.s[3], C::new(0., 0.5));
        Ok(())
    }
}
