//! Decode complete frequency records before converting them to power waves.
use super::{Encoding, Result, Samples, Z};
use std::collections::HashSet;

#[derive(Clone, Copy, PartialEq)]
enum Parameter {
    S,
    Y,
    Z,
}

#[derive(Clone, Copy, PartialEq)]
enum Layout {
    Full,
    Lower,
    Upper,
}

struct Header {
    unit: f64,
    parameter: Parameter,
    encoding: Encoding,
    references: Vec<f64>,
    v2: bool,
    legacy_order: bool,
    layout: Layout,
    frequencies: Option<usize>,
    noise_frequencies: usize,
}

fn number(field: &str) -> Result<f64> {
    let n: f64 = field
        .parse()
        .map_err(|_| format!("invalid number {field:?}"))?;
    if !n.is_finite() {
        return Err(format!("non-finite value {field}").into());
    }
    Ok(n)
}

fn resistance(field: &str) -> Result<f64> {
    let r = number(field)?;
    if r <= 0. || !r.recip().is_finite() {
        return Err(format!("invalid reference resistance {r}").into());
    }
    Ok(r)
}

impl Header {
    fn options(line: &str, n: usize, v2: bool) -> Result<Self> {
        let mut header = Self {
            unit: 1e9,
            parameter: Parameter::S,
            encoding: Encoding::Ma,
            references: vec![50.; n],
            v2,
            legacy_order: n == 2,
            layout: Layout::Full,
            frequencies: None,
            noise_frequencies: 0,
        };
        let mut fields = line
            .strip_prefix('#')
            .ok_or("expected Touchstone option line (#)")?
            .split_whitespace()
            .peekable();
        let mut seen = HashSet::new();
        while let Some(field) = fields.next() {
            let option = field.to_ascii_uppercase();
            let category = match option.as_str() {
                "HZ" | "KHZ" | "MHZ" | "GHZ" => {
                    header.unit = match option.as_str() {
                        "HZ" => 1.,
                        "KHZ" => 1e3,
                        "MHZ" => 1e6,
                        _ => 1e9,
                    };
                    "frequency unit"
                }
                "S" | "Y" | "Z" => {
                    header.parameter = match option.as_str() {
                        "S" => Parameter::S,
                        "Y" => Parameter::Y,
                        _ => Parameter::Z,
                    };
                    "parameter type"
                }
                "MA" | "DB" | "RI" => {
                    header.encoding = Encoding::parse(field)?;
                    "encoding"
                }
                "R" => {
                    let mut refs = vec![resistance(
                        fields.next().ok_or("missing reference resistance")?,
                    )?];
                    while !v2 && fields.peek().is_some_and(|s| s.parse::<f64>().is_ok()) {
                        refs.push(resistance(fields.next().unwrap())?);
                    }
                    if refs.len() > 1 && fields.peek().is_some() {
                        return Err(
                            "per-port reference resistances must end the option line".into()
                        );
                    }
                    if refs.len() == 1 {
                        refs.resize(n, refs[0]);
                    }
                    if refs.len() != n {
                        return Err("expected one reference resistance per port".into());
                    }
                    header.references = refs;
                    "reference"
                }
                _ => return Err(format!("unsupported Touchstone option {field}").into()),
            };
            if !seen.insert(category) {
                return Err(format!("repeated {category} on option line").into());
            }
        }
        Ok(header)
    }

    fn record(&self, fields: &[f64], coords: &[(usize, usize)], data: &mut Samples) -> Result<()> {
        let hz = fields[0] * self.unit;
        if !hz.is_finite() || hz < 0. || data.hz.last().is_some_and(|&prev| hz <= prev) {
            return Err("expected finite, strictly increasing, nonnegative frequencies".into());
        }
        let n = self.references.len();
        let mut matrix = vec![Z::default(); n * n];
        for (&(i, j), &[a, b]) in coords.iter().zip(fields[1..].as_chunks::<2>().0) {
            let z = match self.encoding {
                Encoding::Ri => Z::new(a, b),
                Encoding::Ma | Encoding::Db => {
                    let magnitude = match self.encoding {
                        Encoding::Db => 10f64.powf(a / 20.),
                        _ if a >= 0. => a,
                        _ => return Err("negative Touchstone magnitude".into()),
                    };
                    let (sin, cos) = (b % 360.).to_radians().sin_cos();
                    Z::new(cos * magnitude, sin * magnitude)
                }
            };
            matrix[i * n + j] = z;
            if self.layout != Layout::Full {
                matrix[j * n + i] = z;
            }
        }
        if self.parameter != Parameter::S {
            // Legacy Y and Z are already normalized. In v2 they are in
            // siemens and ohms, including when [Reference] is present.
            if self.v2 {
                let roots: Vec<_> = self.references.iter().map(|r| r.sqrt()).collect();
                for (k, value) in matrix.iter_mut().enumerate() {
                    let (left, right) = (roots[k / n], roots[k % n]);
                    *value = if self.parameter == Parameter::Y {
                        *value * left * right
                    } else {
                        *value * left.recip() * right.recip()
                    };
                }
            }
            matrix = scattering(matrix, n, self.parameter)?;
        }
        if matrix.iter().any(|z| !z.is_finite()) {
            return Err("non-finite scattering matrix".into());
        }
        data.hz.push(hz);
        data.scattering.extend(matrix);
        Ok(())
    }
}

// Solve (I+A)S = I-A for normalized admittance, or A-I for normalized
// impedance. Pivoted elimination with all incident-wave columns as RHS
// also handles singular A (e.g. a floating resistor or an ideal short).
fn scattering(mut lhs: Vec<Z>, n: usize, parameter: Parameter) -> Result<Vec<Z>> {
    let sign = if parameter == Parameter::Y { -1. } else { 1. };
    let mut rhs = lhs.clone();
    for k in 0..n * n {
        let eye = Z::new(f64::from(k / n == k % n), 0.);
        rhs[k] = (lhs[k] - eye) * sign;
        lhs[k] += eye;
    }
    for col in 0..n {
        let pivot = (col..n)
            .max_by(|&i, &j| lhs[i * n + col].abs().total_cmp(&lhs[j * n + col].abs()))
            .unwrap();
        let d = lhs[pivot * n + col];
        if d == Z::default() || !d.is_finite() {
            return Err("singular Y/Z to S conversion".into());
        }
        for j in 0..n {
            lhs.swap(col * n + j, pivot * n + j);
            rhs.swap(col * n + j, pivot * n + j);
            lhs[col * n + j] = lhs[col * n + j] / d;
            rhs[col * n + j] = rhs[col * n + j] / d;
        }
        for i in 0..n {
            if i == col {
                continue;
            }
            let factor = lhs[i * n + col];
            for j in 0..n {
                lhs[i * n + j] = lhs[i * n + j] - factor * lhs[col * n + j];
                rhs[i * n + j] = rhs[i * n + j] - factor * rhs[col * n + j];
            }
        }
    }
    Ok(rhs)
}

fn keyword(line: &str) -> Result<(String, &str)> {
    let (key, args) = line
        .strip_prefix('[')
        .and_then(|l| l.split_once(']'))
        .ok_or("expected a Touchstone [keyword]")?;
    Ok((key.to_ascii_lowercase(), args.trim()))
}

pub(super) fn read(text: &str, n: usize) -> Result<Samples> {
    let mut lines = text
        .lines()
        .flat_map(|l| l.split('\r'))
        .enumerate()
        .filter_map(|(i, l)| {
            let s = l.split('!').next().unwrap().trim();
            (!s.is_empty()).then_some((i + 1, s))
        });
    let (_, first) = lines.next().ok_or("empty Touchstone file")?;
    let v2 = first.starts_with('[');
    let options = if v2 {
        if keyword(first)? != ("version".into(), "2.0") {
            return Err("expected [Version] 2.0".into());
        }
        lines.next().ok_or("missing option line")?.1
    } else {
        first
    };
    let mut header = Header::options(options, n, v2)?;
    if v2 {
        let (_, ports) = lines.next().ok_or("missing [Number of Ports]")?;
        let (key, value) = keyword(ports)?;
        if key != "number of ports" || value.parse::<usize>()? != n {
            return Err(format!("[Number of Ports] must match the .s{n}p extension").into());
        }
        let mut seen = HashSet::new();
        loop {
            let (line, s) = lines.next().ok_or("missing [Network Data]")?;
            let (key, value) = keyword(s)?;
            if !seen.insert(key.clone()) {
                return Err(format!("line {line}: repeated [{key}]").into());
            }
            match key.as_str() {
                "network data" if value.is_empty() => break,
                "number of frequencies" => header.frequencies = Some(value.parse()?),
                "number of noise frequencies" if n == 2 => {
                    header.noise_frequencies = value.parse()?
                }
                "two-port data order" if n == 2 => {
                    header.legacy_order = match value {
                        "12_21" => false,
                        "21_12" => true,
                        _ => return Err("invalid two-port data order".into()),
                    }
                }
                "matrix format" => {
                    header.layout = match value.to_ascii_lowercase().as_str() {
                        "full" => Layout::Full,
                        "lower" => Layout::Lower,
                        "upper" => Layout::Upper,
                        _ => return Err("invalid [Matrix Format]".into()),
                    }
                }
                "reference" => {
                    let mut refs = value
                        .split_whitespace()
                        .map(resistance)
                        .collect::<Result<Vec<_>>>()?;
                    while refs.len() < n {
                        let (_, more) = lines.next().ok_or("incomplete [Reference]")?;
                        refs.extend(
                            more.split_whitespace()
                                .map(resistance)
                                .collect::<Result<Vec<_>>>()?,
                        );
                    }
                    if refs.len() != n {
                        return Err("[Reference] requires one resistance per port".into());
                    }
                    header.references = refs;
                }
                "begin information" if value.is_empty() => {
                    if !lines
                        .by_ref()
                        .any(|(_, l)| l.eq_ignore_ascii_case("[End Information]"))
                    {
                        return Err("missing [End Information]".into());
                    }
                }
                _ => return Err(format!("line {line}: unsupported or misplaced [{key}]").into()),
            }
        }
        if n == 2 && !seen.contains("two-port data order") {
            return Err("missing [Two-Port Data Order]".into());
        }
        if header.frequencies.is_none() {
            return Err("missing [Number of Frequencies]".into());
        }
    }
    let mut coords = Vec::new();
    for i in 0..n {
        for j in 0..n {
            if (header.layout == Layout::Upper && j < i)
                || (header.layout == Layout::Lower && j > i)
            {
                continue;
            }
            coords.push((i, j));
        }
    }
    if header.legacy_order && header.layout == Layout::Full {
        coords.swap(1, 2);
    }
    let width = 1 + 2 * coords.len();
    let mut record = Vec::with_capacity(width);
    let mut data = Samples {
        hz: vec![],
        scattering: vec![],
        references: header.references.clone(),
    };
    let mut noise = false;
    let mut noise_rows = 0;
    let mut ended = false;
    for (line, s) in lines {
        if !v2 && s.starts_with('#') {
            continue;
        }
        if ended {
            return Err(format!("line {line}: data after [End]").into());
        }
        if v2 && s.eq_ignore_ascii_case("[End]") {
            ended = true;
            continue;
        }
        if v2 && n == 2 && !noise && s.eq_ignore_ascii_case("[Noise Data]") && record.is_empty() {
            noise = true;
            continue;
        }
        let row = s
            .split_whitespace()
            .map(number)
            .collect::<Result<Vec<_>>>()
            .map_err(|e| format!("line {line}: {e}"))?;
        // Legacy two-port noise starts a five-field record at or below the last network frequency.
        if !v2
            && n == 2
            && record.is_empty()
            && row.len() == 5
            && data.hz.last().is_some_and(|&f| row[0] * header.unit <= f)
        {
            noise = true;
        }
        if noise {
            if row.len() != 5 {
                return Err(format!("line {line}: invalid noise record").into());
            }
            noise_rows += 1;
            continue;
        }
        if !v2 && record.len() + row.len() > width {
            return Err(format!("line {line}: too many network fields").into());
        }
        // V2 records are delimited by matrix size, even when several
        // frequencies share a physical line.
        for value in row {
            record.push(value);
            if record.len() == width {
                header
                    .record(&record, &coords, &mut data)
                    .map_err(|e| format!("line {line}: {e}"))?;
                record.clear();
            }
        }
    }
    if !record.is_empty() || data.hz.is_empty() {
        return Err("incomplete or missing network data".into());
    }
    if header
        .frequencies
        .is_some_and(|count| count != data.hz.len())
        || (v2 && noise_rows != header.noise_frequencies)
    {
        return Err("Touchstone frequency count does not match data".into());
    }
    if v2 && !ended {
        return Err("missing [End]".into());
    }
    Ok(data)
}
