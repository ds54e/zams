//! Independent Touchstone S-parameter reader and sampled network diagnostics.
use crate::Complex64 as C;
use std::collections::BTreeSet;

pub const MAX_PORTS: usize = 64;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TouchstoneError {
    pub code: &'static str,
    pub line: usize,
}

impl std::fmt::Display for TouchstoneError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} at line {}", self.code, self.line)
    }
}
impl std::error::Error for TouchstoneError {}
type Result<T> = std::result::Result<T, TouchstoneError>;

#[derive(Debug, Clone)]
pub struct Sample {
    pub freq_hz: f64,
    /// Row-major S[outgoing, incident].
    pub s: Vec<C>,
}

#[derive(Debug, Clone)]
pub struct Touchstone {
    references: Vec<f64>,
    samples: Vec<Sample>,
}

impl Touchstone {
    pub fn ports(&self) -> usize {
        self.references.len()
    }
    pub fn references(&self) -> &[f64] {
        &self.references
    }
    pub fn samples(&self) -> &[Sample] {
        &self.samples
    }
}

fn number(word: &str, line: usize) -> Result<f64> {
    let x = word.parse::<f64>().map_err(|_| TouchstoneError {
        code: "INVALID_NUMBER",
        line,
    })?;
    if !x.is_finite() {
        return Err(TouchstoneError {
            code: "NON_FINITE",
            line,
        });
    }
    Ok(x)
}

fn impedance(word: &str, line: usize) -> Result<f64> {
    let z = number(word, line)?;
    if z <= 0. {
        return Err(TouchstoneError {
            code: "INVALID_REFERENCE",
            line,
        });
    }
    Ok(z)
}

struct Options {
    scale: f64,
    format: String,
    reference: f64,
}

impl Options {
    fn parse(text: &str, line: usize) -> Result<Self> {
        let mut options = Self {
            scale: 1e9,
            format: "MA".into(),
            reference: 50.,
        };
        let invalid = TouchstoneError {
            code: "INVALID_OPTIONS",
            line,
        };
        let mut words = text.split_whitespace();
        let mut stage = 0;
        while let Some(word) = words.next() {
            match word {
                "HZ" | "KHZ" | "MHZ" | "GHZ" if stage == 0 => {
                    options.scale = match word {
                        "HZ" => 1.,
                        "KHZ" => 1e3,
                        "MHZ" => 1e6,
                        _ => 1e9,
                    };
                    stage = 1;
                }
                "S" if stage < 2 => stage = 2,
                "Y" | "Z" | "G" | "H" => {
                    return Err(TouchstoneError {
                        code: "UNSUPPORTED_PARAMETER",
                        line,
                    })
                }
                "RI" | "MA" | "DB" if stage < 3 => {
                    options.format = word.into();
                    stage = 3;
                }
                "R" if stage < 4 => {
                    options.reference = impedance(words.next().ok_or(invalid.clone())?, line)?;
                    stage = 4;
                }
                _ => return Err(invalid),
            }
        }
        Ok(options)
    }

    fn complex(&self, a: f64, b: f64, line: usize) -> Result<C> {
        let z = match self.format.as_str() {
            "RI" => C::new(a, b),
            "DB" => C::unit_degrees(b) * 10f64.powf(a / 20.),
            _ if a >= 0. => C::unit_degrees(b) * a,
            _ => {
                return Err(TouchstoneError {
                    code: "NEGATIVE_MAGNITUDE",
                    line,
                })
            }
        };
        if !z.is_finite() {
            return Err(TouchstoneError {
                code: "NON_FINITE",
                line,
            });
        }
        Ok(z)
    }
}

/// Supply the .sNp port count for v1. For v2 an optional count checks the header.
pub fn parse_touchstone(text: &str, expected_ports: Option<usize>) -> Result<Touchstone> {
    let mut ports = expected_ports;
    if ports.is_some_and(|n| !(1..=MAX_PORTS).contains(&n)) {
        return Err(TouchstoneError {
            code: "INVALID_PORT_COUNT",
            line: 1,
        });
    }
    let mut options = Options::parse("", 1)?;
    let mut headers = BTreeSet::new();
    let mut count = None;
    let mut references = Vec::new();
    let mut reading_refs = false;
    let mut matrix = String::from("FULL");
    let mut transpose = true;
    let mut network = false;
    let mut ended = false;
    let mut samples = Vec::new();
    let mut pairs = Vec::new();
    let mut freq = 0.;
    let mut line = 1;
    for (index, raw) in text.lines().enumerate() {
        line = index + 1;
        let err = |code| TouchstoneError { code, line };
        let data = raw.split('!').next().unwrap().trim();
        // Numeric rows, including exponent notation, need no case conversion.
        let upper;
        let data = if data.starts_with(['#', '[']) {
            upper = data.to_ascii_uppercase();
            &upper
        } else {
            data
        };
        if data.is_empty() {
            continue;
        }
        if ended {
            return Err(err("DATA_AFTER_END"));
        }
        if let Some(opt) = data.strip_prefix('#') {
            if network || !headers.insert("#".to_string()) {
                return Err(err("INVALID_OPTIONS"));
            }
            options = Options::parse(opt, line)?;
            reading_refs = false;
            continue;
        }
        let mut values = data;
        if let Some(rest) = data.strip_prefix('[') {
            let (key, value) = rest.split_once(']').ok_or(err("INVALID_HEADER"))?;
            let value = value.trim();
            if !headers.insert(key.into()) {
                return Err(err("DUPLICATE_HEADER"));
            }
            reading_refs = false;
            if network {
                if key != "END" || !value.is_empty() || !headers.contains("VERSION") {
                    return Err(err("UNEXPECTED_HEADER"));
                }
                ended = true;
                continue;
            }
            if !matches!(key, "VERSION" | "TWO-PORT DATA ORDER") && !headers.contains("VERSION") {
                return Err(err("MISSING_VERSION"));
            }
            match key {
                "VERSION" if value == "2.0" => {
                    if !headers.contains("TWO-PORT DATA ORDER") {
                        transpose = false;
                    }
                }
                "NUMBER OF PORTS" => {
                    let n = value
                        .parse::<usize>()
                        .map_err(|_| err("INVALID_PORT_COUNT"))?;
                    if !(1..=MAX_PORTS).contains(&n) {
                        return Err(err("INVALID_PORT_COUNT"));
                    }
                    if ports.is_some_and(|p| p != n) {
                        return Err(err("PORT_COUNT_MISMATCH"));
                    }
                    ports = Some(n);
                }
                "NUMBER OF FREQUENCIES" => {
                    count = Some(
                        value
                            .parse::<usize>()
                            .map_err(|_| err("INVALID_FREQUENCY_COUNT"))?,
                    )
                }
                "REFERENCE" => {
                    reading_refs = true;
                    values = value;
                }
                "TWO-PORT DATA ORDER" if matches!(value, "12_21" | "21_12") => {
                    transpose = value == "21_12"
                }
                "MATRIX FORMAT" if matches!(value, "FULL" | "LOWER" | "UPPER") => {
                    matrix = value.into()
                }
                "NETWORK DATA" if value.is_empty() => {
                    if !headers.contains("NUMBER OF PORTS") {
                        return Err(err("MISSING_PORT_COUNT"));
                    }
                    network = true;
                }
                _ => return Err(err("INVALID_HEADER")),
            }
            if !reading_refs {
                continue;
            }
        }
        if reading_refs {
            for word in values.split_whitespace() {
                if references.len() >= MAX_PORTS {
                    return Err(err("REFERENCE_COUNT_MISMATCH"));
                }
                references.push(impedance(word, line)?);
            }
            continue;
        }
        if !network && headers.contains("VERSION") {
            return Err(err("MISSING_NETWORK_DATA"));
        }
        network = true;
        let n = ports.ok_or(err("MISSING_PORT_COUNT"))?;
        if n != 2 && samples.is_empty() && headers.contains("TWO-PORT DATA ORDER") {
            return Err(err("PORT_COUNT_MISMATCH"));
        }
        let size = if matrix == "FULL" {
            n * n
        } else {
            n * (n + 1) / 2
        };
        let mut words = data.split_whitespace();
        if pairs.is_empty() {
            freq = number(words.next().unwrap(), line)? * options.scale;
            if !freq.is_finite() {
                return Err(err("NON_FINITE"));
            }
            if freq < 0. || samples.last().is_some_and(|s: &Sample| freq <= s.freq_hz) {
                return Err(err("INVALID_FREQUENCY"));
            }
            pairs.reserve_exact(size);
        }
        while let Some(a) = words.next() {
            let a = number(a, line)?;
            let b = number(words.next().ok_or(err("TRUNCATED_DATA"))?, line)?;
            if pairs.len() == size {
                return Err(err("PORT_COUNT_MISMATCH"));
            }
            pairs.push(options.complex(a, b, line)?);
        }
        if pairs.is_empty() {
            return Err(err("TRUNCATED_DATA"));
        }
        if pairs.len() == size {
            let s = if matrix == "FULL" {
                if n == 2 && transpose {
                    pairs.swap(1, 2);
                }
                std::mem::take(&mut pairs)
            } else {
                let mut s = vec![C::default(); n * n];
                let mut entries = pairs.drain(..);
                for i in 0..n {
                    let columns = if matrix == "LOWER" { 0..i + 1 } else { i..n };
                    for j in columns {
                        let z = entries.next().unwrap();
                        s[i * n + j] = z;
                        s[j * n + i] = z;
                    }
                }
                s
            };
            samples.push(Sample { freq_hz: freq, s });
        }
    }
    let err = |code| TouchstoneError { code, line };
    let n = ports.ok_or(err("MISSING_PORT_COUNT"))?;
    if !pairs.is_empty() {
        return Err(err("TRUNCATED_DATA"));
    }
    if headers.contains("VERSION") && !ended {
        return Err(err("MISSING_END"));
    }
    if samples.is_empty() {
        return Err(err("NO_DATA"));
    }
    if count.is_some_and(|c| c != samples.len()) {
        return Err(err("FREQUENCY_COUNT_MISMATCH"));
    }
    if !headers.contains("REFERENCE") {
        references = vec![options.reference; n];
    }
    if references.len() != n {
        return Err(err("REFERENCE_COUNT_MISMATCH"));
    }
    Ok(Touchstone {
        references,
        samples,
    })
}

#[derive(Debug, Clone, PartialEq)]
pub struct Violation {
    pub freq_hz: f64,
    pub sigma: f64,
}
#[derive(Debug, Clone, PartialEq)]
pub struct PassivityReport {
    pub max_sigma: f64,
    pub worst_freq_hz: f64,
    pub passive: bool,
    pub violations: Vec<Violation>,
}

fn peak_gain(s: &[C], n: usize, h: &mut Vec<C>) -> f64 {
    // Normalize before forming the Gram matrix to protect extreme finite inputs.
    let scale = s
        .iter()
        .fold(0f64, |m, z| m.max(z.re.abs()).max(z.im.abs()));
    if scale == 0. {
        return 0.;
    }
    // Store the upper triangle by columns. An odd stride avoids cache conflicts at
    // 64 ports. Each inner product still accumulates in input row order.
    let stride = n | 1;
    h.clear();
    h.resize(n * stride, C::default());
    let mut a = [C::default(); MAX_PORTS];
    for row in s.chunks_exact(n) {
        for (out, z) in a.iter_mut().zip(row) {
            *out = C::new(z.re / scale, z.im / scale);
        }
        for (q, col) in h.chunks_exact_mut(stride).enumerate() {
            if a[q] == C::default() {
                continue;
            }
            for (sum, &x) in col[..=q].iter_mut().zip(&a) {
                *sum += x.conj() * a[q];
            }
        }
    }
    let mut peak = 0f64;
    for p in 0..n {
        peak = peak.max(h[p * stride + p].re);
    }
    let threshold = f64::EPSILON * peak;
    for _ in 0..64 {
        let mut changed = false;
        for p in 0..n {
            for q in p + 1..n {
                let b = h[q * stride + p];
                let r = b.abs();
                if r <= threshold {
                    continue;
                }
                changed = true;
                // Unitary Jacobi rotation with phase b/|b| and |tan(theta)| <= 1.
                let d = (h[q * stride + q].re - h[p * stride + p].re) * 0.5;
                let t = r.copysign(d) / (d.abs() + d.hypot(r));
                let c = 1. / (1. + t * t).sqrt();
                let u = b * (c * t / r);
                // Rotate H[k,p] and H[k,q] in order. Below the diagonal,
                // read and write through the conjugate in the stored half.
                let (left, right) = h.split_at_mut(q * stride);
                let (hp, middle) = left[p * stride..].split_at_mut(stride);
                let (hq, after) = right.split_at_mut(stride);
                let rotate = |x: C, y: C| (x * c - y * u.conj(), y * c + x * u);
                for (x, y) in hp[..p].iter_mut().zip(&mut hq[..p]) {
                    (*x, *y) = rotate(*x, *y);
                }
                for (col, y) in middle.chunks_exact_mut(stride).zip(&mut hq[p + 1..q]) {
                    let (xp, yq) = rotate(col[p].conj(), *y);
                    col[p] = xp.conj();
                    *y = yq;
                }
                for col in after.chunks_exact_mut(stride) {
                    let (xp, yq) = rotate(col[p].conj(), col[q].conj());
                    col[p] = xp.conj();
                    col[q] = yq.conj();
                }
                hp[p].re -= t * r;
                hq[q].re += t * r;
                hq[p] = C::default();
            }
        }
        if !changed {
            break;
        }
    }
    let mut off_diag_sq = 0f64;
    for p in 0..n {
        for q in p + 1..n {
            off_diag_sq += h[q * stride + p].abs().powi(2);
        }
    }
    let diag_sq = (0..n).fold(0f64, |s, i| s + h[i * stride + i].re.powi(2));
    let rel_tol = (n as f64) * f64::EPSILON;
    if off_diag_sq > rel_tol * rel_tol * diag_sq.max(1e-300) {
        return scale * peak.sqrt();
    }
    let lambda = (0..n).fold(0f64, |m, i| m.max(h[i * stride + i].re));
    scale * lambda.sqrt()
}

pub fn check_passivity(data: &Touchstone, tol: f64) -> PassivityReport {
    if !tol.is_finite() || tol < 0.0 {
        return PassivityReport {
            max_sigma: f64::NAN,
            worst_freq_hz: f64::NAN,
            passive: false,
            violations: Vec::new(),
        };
    }
    let mut report = PassivityReport {
        max_sigma: 0.,
        worst_freq_hz: data.samples[0].freq_hz,
        passive: true,
        violations: Vec::new(),
    };
    let mut h = Vec::new();
    for point in &data.samples {
        let sigma = peak_gain(&point.s, data.ports(), &mut h);
        if sigma > report.max_sigma {
            report.max_sigma = sigma;
            report.worst_freq_hz = point.freq_hz;
        }
        if sigma > 1. + tol {
            report.passive = false;
            report.violations.push(Violation {
                freq_hz: point.freq_hz,
                sigma,
            });
        }
    }
    report
}

#[derive(Debug, Clone, PartialEq)]
pub struct ReciprocityReport {
    pub max_asymmetry: f64,
    pub worst_freq_hz: f64,
    pub reciprocal: bool,
}

pub fn check_reciprocity(data: &Touchstone, tol: f64) -> ReciprocityReport {
    let n = data.ports();
    let mut max_asymmetry = 0.;
    let mut worst_freq_hz = data.samples[0].freq_hz;
    for point in &data.samples {
        for i in 0..n {
            for j in i + 1..n {
                let delta = (point.s[i * n + j] - point.s[j * n + i]).abs();
                if delta > max_asymmetry {
                    max_asymmetry = delta;
                    worst_freq_hz = point.freq_hz;
                }
            }
        }
    }
    ReciprocityReport {
        max_asymmetry,
        worst_freq_hz,
        reciprocal: tol.is_finite() && max_asymmetry <= tol,
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct CausalityReport {
    pub max_phase_advance_rad: f64,
    pub max_phase_residual_rad: f64,
    pub max_magnitude_step: f64,
    pub causal: bool,
}

/// Sampled linear-delay screen on reflections and S21, not a proof of causality.
/// Assumes less than pi phase change per interval. Compare adjacent phase slopes
/// over the shorter interval (residual <= 2*pi), allowing nonuniform sampling.
/// Flag advances > 0.05 rad, residuals > 0.5 rad or steps > half the trace peak.
/// Ignore phase below 1e-10 of peak. A single sample gives insufficient evidence.
pub fn check_causality_delay(data: &Touchstone) -> CausalityReport {
    let n = data.ports();
    let mut advance = 0f64;
    let mut residual = 0f64;
    let mut step = 0f64;
    for index in (0..n).map(|i| i * n + i).chain((n > 1).then_some(n)) {
        let trace = || data.samples.iter().map(|p| p.s[index]);
        let scale = trace().fold(0f64, |m, z| m.max(z.re.abs()).max(z.im.abs()));
        if scale == 0. {
            continue;
        }
        let magnitude = |z: C| (z.re / scale).hypot(z.im / scale);
        let peak = trace().map(magnitude).fold(0f64, f64::max);
        let mut last_magnitude = magnitude(data.samples[0].s[index]) / peak;
        let mut previous: Option<(f64, f64, f64)> = None;
        for pair in data.samples.windows(2) {
            let a = pair[0].s[index];
            let b = pair[1].s[index];
            let (x, y) = (last_magnitude, magnitude(b) / peak);
            last_magnitude = y;
            step = step.max((x - y).abs());
            if x.min(y) < 1e-10 {
                previous = None;
                continue;
            }
            let end = b.im.atan2(b.re);
            let angle = end - previous.map_or_else(|| a.im.atan2(a.re), |(_, _, start)| start);
            let phase = angle.sin().atan2(angle.cos());
            advance = advance.max(phase);
            let df = pair[1].freq_hz - pair[0].freq_hz;
            if let Some((last, width, _)) = previous {
                let span = df.min(width);
                residual = residual.max((last * (span / width) - phase * (span / df)).abs());
            }
            previous = Some((phase, df, end));
        }
    }
    CausalityReport {
        max_phase_advance_rad: advance,
        max_phase_residual_rad: residual,
        max_magnitude_step: step,
        causal: data.samples.len() >= 2 && advance <= 0.05 && residual <= 0.5 && step <= 0.5,
    }
}

#[test]
fn wrapped_triangles_at_port_limit_preserve_signs_and_reset_scratch() {
    let n = MAX_PORTS;
    let padding = " 0 -0".repeat(n * (n + 1) / 2 - 1);
    for order in ["Lower", "Upper"] {
        let header = format!("[Version] 2.0\n# Hz S RI\n[Number of Ports] {n}\n[Matrix Format] {order}\n[Network Data]");
        let text =
            format!("{header}\n0 2 0\n{padding}\n1 0 0\n{padding}\n2 1e-2 0\n{padding}\n[End]");
        let d = parse_touchstone(&text, None).unwrap();
        assert_eq!(d.samples()[0].s[n].im.to_bits(), (-0_f64).to_bits());
        let report = check_passivity(&d, 0.);
        assert_eq!(report.max_sigma.to_bits(), 2_f64.to_bits());
        assert_eq!(report.violations.len(), 1);
        assert_eq!(report.worst_freq_hz.to_bits(), 0_f64.to_bits());
    }
}
