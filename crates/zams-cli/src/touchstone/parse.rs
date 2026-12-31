//! Decode complete frequency records before converting them to power waves.
use super::{mixed::Order, Encoding, Result, Samples, Version, Z};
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
    order: Option<Order>,
    frequencies: Option<usize>,
    noise_frequencies: Option<usize>,
}

fn number(field: &str) -> Result<f64> {
    let n: f64 = field
        .parse()
        .map_err(|_| format!("invalid number {:?}", preview(field)))?;
    if !n.is_finite() {
        return Err(format!("non-finite value {}", preview(field)).into());
    }
    Ok(n)
}

// A malformed token can occupy nearly the entire file. Don't duplicate it
// in diagnostics, especially when quoting control characters.
fn preview(field: &str) -> &str {
    &field[..field.floor_char_boundary(80)]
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
            order: None,
            frequencies: None,
            noise_frequencies: None,
        };
        let mut fields = line
            .strip_prefix('#')
            .ok_or("expected Touchstone option line (#)")?
            .split_whitespace()
            .peekable();
        let mut seen = HashSet::new();
        while let Some(field) = fields.next() {
            if field.len() > 3 {
                return Err(format!("unsupported Touchstone option {}", preview(field)).into());
            }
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
                    let first = resistance(fields.next().ok_or("missing reference resistance")?)?;
                    header.references.fill(first);
                    let mut count = 1;
                    while !v2 && fields.peek().is_some_and(|s| s.parse::<f64>().is_ok()) {
                        if count == n {
                            return Err("expected one reference resistance per port".into());
                        }
                        header.references[count] = resistance(fields.next().unwrap())?;
                        count += 1;
                    }
                    if count > 1 && fields.peek().is_some() {
                        return Err(
                            "per-port reference resistances must end the option line".into()
                        );
                    }
                    if count != 1 && count != n {
                        return Err("expected one reference resistance per port".into());
                    }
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
}

// Count full complex matrices even when only one triangle is stored.
const MAX_MATRIX_ELEMENTS: usize = 16_000_000;
const ELEMENT_LIMIT: &str = "Touchstone input exceeds 16,000,000 decoded complex entries";
const COUNT_MISMATCH: &str = "Touchstone frequency count does not match data";

fn matrix_elements(records: usize, cells: usize) -> Result<usize> {
    records
        .checked_mul(cells)
        .filter(|&count| count <= MAX_MATRIX_ELEMENTS)
        .ok_or_else(|| ELEMENT_LIMIT.into())
}

// A file has one record shape, even when physical lines split or pack records.
struct Decoder {
    header: Header,
    coords: Vec<(usize, usize)>,
    width: usize,
    fields: Vec<f64>,
    conversion: Option<Conversion>,
    noise: bool,
    noise_rows: usize,
    last_noise_hz: Option<f64>,
    hz: Vec<f64>,
    scattering: Vec<Z>,
}

impl Decoder {
    fn new(header: Header, text: &str) -> Result<Self> {
        let n = header.references.len();
        let cells = n.checked_mul(n).ok_or("matrix size overflow")?;
        let mut coords = Vec::with_capacity(cells);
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
        // At least one digit and one separator per field (the header covers
        // a missing final newline). Comments can inflate this estimate, so
        // reserve at most 1 MiB of complex samples before seeing any data.
        let min_rec = width.checked_mul(2).ok_or("record size overflow")?;
        let limit = (text.len() / min_rec).min(16_384).min(65_536 / cells);
        let records = header.frequencies.map_or(limit, |count| count.min(limit));
        let values = matrix_elements(records, cells)?;
        let conversion = Conversion::new(&header, cells);
        Ok(Self {
            header,
            coords,
            width,
            fields: Vec::with_capacity(width),
            conversion,
            noise: false,
            noise_rows: 0,
            last_noise_hz: None,
            hz: Vec::with_capacity(records),
            scattering: Vec::with_capacity(values),
        })
    }

    fn push(&mut self, field: &str) -> Result<()> {
        let value = number(field)?;
        // Preserve signed zero, but never silently turn a nonzero frequency
        // (including a negative one) into a DC sample on conversion to f64.
        if self.fields.is_empty()
            && value == 0.
            && field
                .bytes()
                .take_while(|b| !matches!(b, b'e' | b'E'))
                .any(|b| matches!(b, b'1'..=b'9'))
        {
            return Err("Touchstone frequency underflow".into());
        }
        self.fields.push(value);
        Ok(())
    }

    fn line(&mut self, s: &str) -> Result<()> {
        let mut values = s.split_whitespace().peekable();
        if self.noise {
            for value in values {
                self.push(value)?;
                if self.fields.len() > 5 {
                    return Err("invalid noise record".into());
                }
            }
            return self.noise_record();
        }

        let at_boundary = self.fields.is_empty();
        while let Some(value) = values.next() {
            self.push(value)?;
            if self.fields.len() != self.width {
                continue;
            }
            // Only v2 permits multiple network records on a line.
            let result = if !self.header.v2 && values.peek().is_some() {
                Err("too many network fields".into())
            } else {
                self.record()
            };
            if let Err(error) = result {
                // A malformed number anywhere on this line takes precedence.
                for remaining in values {
                    number(remaining)?;
                }
                return Err(error);
            }
        }
        // Legacy two-port noise starts with a five-field line at or below
        // the last network frequency. A partial continuation cannot start it.
        if !self.header.v2
            && self.header.references.len() == 2
            && at_boundary
            && self.fields.len() == 5
            && self
                .hz
                .last()
                .is_some_and(|&f| self.fields[0] * self.header.unit <= f)
        {
            self.noise = true;
            return self.noise_record();
        }
        Ok(())
    }

    fn noise_record(&mut self) -> Result<()> {
        if self.fields.len() != 5 {
            return Err("invalid noise record".into());
        }
        // Noise sweeps restart independently of the network frequency grid.
        let hz = self.fields[0] * self.header.unit;
        if !hz.is_finite() || hz < 0. || self.last_noise_hz.is_some_and(|prev| hz <= prev) {
            return Err(
                "expected finite, strictly increasing, nonnegative noise frequencies".into(),
            );
        }
        if self.last_noise_hz.is_none() && self.hz.last().is_none_or(|&last| hz > last) {
            return Err("first noise frequency exceeds the network sweep".into());
        }
        // The reflection coefficient is always magnitude/phase, even for
        // RI or DB network data. The last field is effective resistance.
        if self.fields[2] < 0. || self.fields[4] < 0. {
            return Err("negative noise reflection magnitude or noise resistance".into());
        }
        if self.header.noise_frequencies == Some(self.noise_rows) {
            return Err(COUNT_MISMATCH.into());
        }
        self.last_noise_hz = Some(hz);
        self.noise_rows += 1;
        self.fields.clear();
        Ok(())
    }

    fn record(&mut self) -> Result<()> {
        if self.header.frequencies == Some(self.hz.len()) {
            return Err(COUNT_MISMATCH.into());
        }
        let hz = self.fields[0] * self.header.unit;
        if !hz.is_finite() || hz < 0. || self.hz.last().is_some_and(|&prev| hz <= prev) {
            return Err("expected finite, strictly increasing, nonnegative frequencies".into());
        }
        let n = self.header.references.len();
        let start = self.scattering.len();
        let end = matrix_elements(self.hz.len() + 1, n * n)?;
        // Vec's geometric growth could otherwise reserve beyond the cap.
        let capacity = self.scattering.capacity();
        if end > capacity {
            let next = (capacity * 2).max(end).min(MAX_MATRIX_ELEMENTS);
            self.scattering.try_reserve_exact(next - start)?;
        }
        self.hz.try_reserve(1)?;
        self.scattering.resize(end, Z::default());
        let matrix = &mut self.scattering[start..];
        for (&(i, j), &[a, b]) in self.coords.iter().zip(self.fields[1..].as_chunks::<2>().0) {
            let z = self.header.encoding.decode(a, b)?;
            matrix[i * n + j] = z;
            if self.header.layout != Layout::Full {
                matrix[j * n + i] = z;
            }
        }
        if let Some(conversion) = &mut self.conversion {
            conversion.solve(matrix, n)?;
        }
        if let Some(order) = &mut self.header.order {
            order.single_ended(matrix);
        }
        if matrix.iter().any(|z| !z.is_finite()) {
            return Err("non-finite scattering matrix".into());
        }
        self.hz.push(hz);
        self.fields.clear();
        Ok(())
    }
}

struct Conversion {
    scales: Vec<f64>,
    sign: f64,
    lhs: Vec<Z>,
}

impl Conversion {
    fn new(header: &Header, cells: usize) -> Option<Self> {
        let sign = match header.parameter {
            Parameter::S => return None,
            Parameter::Y => -1.,
            Parameter::Z => 1.,
        };
        // Legacy Y/Z is already normalized. V2 supplies siemens or ohms.
        let mut scales = if !header.v2 {
            Vec::new()
        } else if let Some(order) = &header.order {
            order.roots(&header.references)
        } else {
            header.references.iter().map(|r| r.sqrt()).collect()
        };
        if header.parameter == Parameter::Z {
            for scale in &mut scales {
                *scale = scale.recip();
            }
        }
        Some(Self {
            scales,
            sign,
            lhs: vec![Z::default(); cells],
        })
    }

    // Solve (I+A)S = I-A for normalized admittance, or A-I for normalized
    // impedance. The output slice doubles as the right-hand side.
    fn solve(&mut self, rhs: &mut [Z], n: usize) -> Result<()> {
        let lhs = &mut self.lhs;
        for k in 0..rhs.len() {
            let (i, j) = (k / n, k % n);
            let eye = Z::new(f64::from(i == j), 0.);
            // Preserve both roundings, including the reversed order for
            // the mirrored half of a triangular matrix.
            let value = if self.scales.is_empty() {
                rhs[k]
            } else {
                rhs[k] * self.scales[i] * self.scales[j]
            };
            rhs[k] = (value - eye) * self.sign;
            lhs[k] = value + eye;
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
                    let pivot_lhs = lhs[col * n + j];
                    let pivot_rhs = rhs[col * n + j];
                    lhs[i * n + j] -= factor * pivot_lhs;
                    rhs[i * n + j] -= factor * pivot_rhs;
                }
            }
        }
        Ok(())
    }
}

fn keyword(line: &str) -> Result<(&str, &str)> {
    let (key, args) = line
        .strip_prefix('[')
        .and_then(|l| l.split_once(']'))
        .ok_or("expected a Touchstone [keyword]")?;
    if key.len() > "Number of Noise Frequencies".len() {
        return Err(format!("unsupported Touchstone keyword [{}]", preview(key)).into());
    }
    if !args.is_empty() && !args.starts_with([' ', '\t']) {
        return Err(format!("expected whitespace after [{key}]").into());
    }
    Ok((key, args.trim()))
}

// Both per-port lists may start on the following line and span comments.
// Bound storage by the validated port count even on malformed long lines.
fn port_fields<'a>(
    key: &str,
    mut part: &'a str,
    lines: &mut impl Iterator<Item = (usize, &'a str)>,
    n: usize,
) -> Result<Vec<&'a str>> {
    let mut fields = Vec::with_capacity(n);
    loop {
        for field in part.split_whitespace() {
            if fields.len() == n {
                return Err(format!("[{key}] requires one argument per port").into());
            }
            fields.push(field);
        }
        if fields.len() == n {
            return Ok(fields);
        }
        part = lines
            .next()
            .filter(|(_, s)| !s.starts_with('['))
            .ok_or_else(|| format!("incomplete [{key}]"))?
            .1;
    }
}

pub(super) fn read(text: &str, n: usize) -> Result<Samples<'_>> {
    if !(1..=super::TOUCHSTONE_PORTS).contains(&n) {
        return Err("expected .s1p through .s64p".into());
    }
    read_network(text, Some(n))
}

pub(super) fn read_network(text: &str, expected: Option<usize>) -> Result<Samples<'_>> {
    let mut lines = text
        .lines()
        .flat_map(|l| l.split('\r'))
        .enumerate()
        .filter_map(|(i, l)| {
            let s = l.split('!').next().unwrap().trim();
            (!s.is_empty()).then_some((i + 1, s))
        });
    let (_, first) = lines.next().ok_or("empty Touchstone file")?;
    let (version, options) = if first.starts_with('[') {
        let (key, version) = keyword(first)?;
        let version = match (key.eq_ignore_ascii_case("version"), version) {
            (true, "2.0") => Version::V20,
            (true, "2.1") => Version::V21,
            _ => return Err("expected [Version] 2.0 or 2.1".into()),
        };
        (version, lines.next().ok_or("missing option line")?.1)
    } else {
        (Version::Legacy, first)
    };
    let v2 = version != Version::Legacy;
    // Only the first option line applies, including across keyword and
    // record continuations. Keep the original line numbers for diagnostics.
    let mut raw = lines;
    let mut lines = raw.by_ref().filter(|(_, s)| !s.starts_with('#'));
    let n = if v2 {
        let (_, ports) = lines.next().ok_or("missing [Number of Ports]")?;
        let (key, value) = keyword(ports)?;
        let declared = key
            .eq_ignore_ascii_case("number of ports")
            .then(|| value.parse::<usize>())
            .transpose()?;
        if let Some(n) = expected.filter(|&n| declared != Some(n)) {
            return Err(format!("[Number of Ports] must match the .s{n}p extension").into());
        }
        declared.ok_or("missing [Number of Ports]")?
    } else {
        expected.ok_or("missing .sNp port count")?
    };
    // A standalone .ts has no extension count. Bound its dimensions before
    // allocating references or expanding a triangular matrix.
    if !(1..=zams_solve::wide_touchstone::MAX_WIDE_PORTS).contains(&n) {
        return Err("invalid Touchstone port count".into());
    }
    let mut header = Header::options(options, n, v2)?;
    if v2 {
        let mut seen: Vec<&str> = Vec::with_capacity(8);
        let mut modes = None;
        loop {
            let (line, s) = lines.next().ok_or("missing [Network Data]")?;
            let (key, value) = keyword(s)?;
            let is = |name: &str| key.eq_ignore_ascii_case(name);
            if seen.iter().copied().any(is) {
                return Err(format!("line {line}: repeated [{}]", key.to_ascii_lowercase()).into());
            }
            seen.push(key);
            if is("network data") && value.is_empty() {
                break;
            } else if is("number of frequencies") {
                header.frequencies = Some(value.parse()?);
            } else if n == 2 && is("number of noise frequencies") {
                header.noise_frequencies = Some(value.parse()?);
            } else if n == 2 && is("two-port data order") {
                header.legacy_order = match value {
                    "12_21" => false,
                    "21_12" => true,
                    _ => return Err("invalid two-port data order".into()),
                };
            } else if is("matrix format") {
                header.layout = if value.eq_ignore_ascii_case("full") {
                    Layout::Full
                } else if value.eq_ignore_ascii_case("lower") {
                    Layout::Lower
                } else if value.eq_ignore_ascii_case("upper") {
                    Layout::Upper
                } else {
                    return Err("invalid [Matrix Format]".into());
                };
            } else if is("reference") {
                let fields = port_fields(key, value, &mut lines, n)?;
                for (r, field) in header.references.iter_mut().zip(fields) {
                    *r = resistance(field)?;
                }
            } else if is("mixed-mode order") {
                modes = Some(port_fields(key, value, &mut lines, n)?);
            } else if is("begin information") && value.is_empty() {
                loop {
                    let (line, part) = lines.next().ok_or("missing [End Information]")?;
                    if part.eq_ignore_ascii_case("[End Information]") {
                        break;
                    }
                    if part.eq_ignore_ascii_case("[Begin Information]") {
                        return Err(format!("line {line}: nested [Begin Information]").into());
                    }
                }
            } else {
                return Err(format!(
                    "line {line}: unsupported or misplaced [{}]",
                    key.to_ascii_lowercase()
                )
                .into());
            }
        }
        if n == 2
            && !seen
                .iter()
                .any(|key| key.eq_ignore_ascii_case("two-port data order"))
        {
            return Err("missing [Two-Port Data Order]".into());
        }
        let count = header
            .frequencies
            .ok_or("missing [Number of Frequencies]")?;
        if count == 0 || header.noise_frequencies == Some(0) {
            return Err(COUNT_MISMATCH.into());
        }
        if count > MAX_MATRIX_ELEMENTS / (n * n) {
            return Err(ELEMENT_LIMIT.into());
        }
        // [Reference] can follow [Mixed-Mode Order].
        if let Some(fields) = modes {
            header.order = Some(Order::new(&fields, &header.references)?);
        }
    }
    let mut decoder = Decoder::new(header, text)?;
    let mut ended = false;
    for (line, s) in lines {
        if v2 && s.eq_ignore_ascii_case("[End]") {
            ended = true;
            break;
        }
        if v2
            && n == 2
            && !decoder.noise
            && s.eq_ignore_ascii_case("[Noise Data]")
            && decoder.fields.is_empty()
        {
            if decoder.header.noise_frequencies.is_none()
                || decoder.header.frequencies != Some(decoder.hz.len())
            {
                return Err(COUNT_MISMATCH.into());
            }
            decoder.noise = true;
            continue;
        }
        decoder.line(s).map_err(|e| format!("line {line}: {e}"))?;
    }
    // The option-line exception ends with the file. Only blank lines and
    // comments may follow [End].
    if let Some((line, _)) = raw.next() {
        return Err(format!("line {line}: data after [End]").into());
    }
    if !decoder.fields.is_empty() || decoder.hz.is_empty() {
        return Err("incomplete or missing network data".into());
    }
    if decoder
        .header
        .frequencies
        .is_some_and(|count| count != decoder.hz.len())
        || (v2 && decoder.noise.then_some(decoder.noise_rows) != decoder.header.noise_frequencies)
    {
        return Err(COUNT_MISMATCH.into());
    }
    if v2 && !ended {
        return Err("missing [End]".into());
    }
    Ok(Samples {
        source: text,
        version,
        hz: decoder.hz,
        scattering: decoder.scattering,
        references: decoder.header.references,
    })
}

#[cfg(test)]
mod parity {
    use super::*;

    const LEGACY: &str = "! split record\r\n# kHz S RI R 37 81\r1.125 -0 0 .2 -3\r\
        # ignored\r4.5 -6e-5 7 -8 ! comment\n1.125 3 .2 90 50";
    const PACKED: &str = "[Version] 2.0\n# GHz S DB\n[Number of Ports] 1\n\
        [Number of Frequencies] 3\n[Network Data]\n-0 -8000 -45 1.345 -6.2\n\
        395 2.5 -12 -117\n[End]";
    const Y: &str = "[Version] 2.0\n# MHz Y RI\n[Number of Ports] 2\n\
        [Number of Frequencies] 2\n[Two-Port Data Order] 12_21\n\
        [Reference] 37.5\n83\n[Network Data]\n\
        0 .013 .005 -.023 .007 .049 -.02 .05 .027 2 .03 0\n\
        .017 .2 -.005 -.007 .031 .042\n[End]";
    const Z_UPPER: &str = "[Version] 2.0\n# Hz Z MA\n[Number of Ports] 2\n\
        [Number of Frequencies] 2\n[Two-Port Data Order] 21_12\n\
        [Reference] 47 71\n[Matrix Format] Upper\n[Number of Noise Frequencies] 1\n\
        [Network Data]\n1 12 3 78 -115 19 22\n2 34 17 45 -67 89 21\n\
        [Noise Data]\n1 2 3 4 5\n[End]";
    const LOWER: &str = "[Version] 2.0\n# Hz S RI\n[Number of Ports] 3\n\
        [Number of Frequencies] 1\n[Matrix Format] Lower\n[Network Data]\n\
        2 1 -1 2 -2 3\n-3 4 -4 5 -5 6 -6\n[End]";

    // Round-trip decimals and diagnostics captured from e9468b99f53f before
    // changing the reader. Check both components, including the sign of zero.
    fn check(input: &str, hz: &[f64], refs: &[f64], baseline: &[(f64, f64)]) {
        let candidate = read(input, refs.len()).unwrap();
        assert_eq!(candidate.hz.len(), hz.len());
        assert_eq!(candidate.references.len(), refs.len());
        assert_eq!(candidate.scattering.len(), baseline.len());
        for (actual, expected) in candidate
            .hz
            .iter()
            .zip(hz)
            .chain(candidate.references.iter().zip(refs))
        {
            assert_eq!(actual.to_bits(), expected.to_bits());
        }
        for (actual, &(re, im)) in candidate.scattering.iter().zip(baseline) {
            #[cfg(all(target_os = "linux", target_env = "gnu"))]
            {
                assert_eq!(actual.re.to_bits(), re.to_bits());
                assert_eq!(actual.im.to_bits(), im.to_bits());
            }
            #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
            {
                for (got, want) in [(actual.re, re), (actual.im, im)] {
                    if want == 0. {
                        assert_eq!(got.to_bits(), want.to_bits());
                    } else {
                        assert!(
                            got.to_bits().abs_diff(want.to_bits()) <= 4,
                            "touchstone component drift > 4 ULP: got={got:?} ({}) want={want:?} ({})",
                            got.to_bits(),
                            want.to_bits()
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn baseline_network_bits() {
        check(
            LEGACY,
            &[1125.],
            &[37., 81.],
            &[(-0., 0.), (4.5, -6e-5), (0.2, -3.), (7., -8.)],
        );
        check(
            PACKED,
            &[-0., 1.345e9, 2.5e9],
            &[50.],
            &[
                (0., -0.),
                (0.40120332113511153, 0.28092558981357607),
                (-0.11403725763300208, -0.22381071984952738),
            ],
        );
        check(
            LOWER,
            &[2.],
            &[50.; 3],
            &[
                (1., -1.),
                (2., -2.),
                (4., -4.),
                (2., -2.),
                (3., -3.),
                (5., -5.),
                (4., -4.),
                (5., -5.),
                (6., -6.),
            ],
        );
    }

    #[test]
    fn baseline_conversion_bits() {
        check(
            Y,
            &[0., 2e6],
            &[37.5, 83.],
            &[
                (0.04287718499884319, 0.25261207560442134),
                (0.2286734819761964, -0.11564806626716273),
                (-0.477852037907583, 0.29979394005486165),
                (-0.7138828487411405, -0.013570602198493986),
                (-0.22861779132530935, -0.40827759867857094),
                (-1.9080295823525741, -0.438969217606747),
                (0.07992642682878993, -0.02554307066213105),
                (-0.8863336629865738, -0.35371697397726476),
            ],
        );
        check(
            Z_UPPER,
            &[1., 2.],
            &[47., 71.],
            &[
                (0.2739655655780211, -0.4059496850552497),
                (-0.005965568973895663, -0.8969797972346703),
                (-0.0059655689738956665, -0.8969797972346703),
                (0.24578426024702843, -0.3553731245550667),
                (-0.006163972505853543, 0.1919098148641742),
                (0.003185562696530475, -0.3600173582730376),
                (0.0031855626965304196, -0.3600173582730376),
                (0.24018120718446367, 0.20881921918156343),
            ],
        );
        for (parameter, sign) in [("Z", 1.), ("Y", -1.)] {
            check(
                &format!("# Hz {parameter} RI R 23\n0 .13 -.5\n3 .4 .7"),
                &[0., 3.],
                &[23.],
                &[
                    (-0.48012312528652834 * sign, -0.6549217368524461 * sign),
                    (-0.1428571428571429 * sign, 0.5714285714285715 * sign),
                ],
            );
        }
    }

    fn reject(input: &str, ports: usize, baseline: &str) {
        assert_eq!(read(input, ports).err().unwrap().to_string(), baseline);
    }

    #[test]
    fn decoded_matrix_limit_includes_the_last_complete_record() {
        let cells = 32 * 32;
        assert_eq!(matrix_elements(15_625, cells).unwrap(), 16_000_000);
        assert!(matrix_elements(15_626, cells).is_err());
        assert!(matrix_elements(MAX_MATRIX_ELEMENTS + 1, 1).is_err());
        assert!(matrix_elements(usize::MAX, 4).is_err());
    }

    #[test]
    fn baseline_header_counts() {
        let mismatch = "Touchstone frequency count does not match data";
        for (count, parse_error, network_error) in [
            (
                "-1".to_owned(),
                Some("invalid digit found in string"),
                mismatch,
            ),
            (
                format!("{}0", usize::MAX),
                Some("number too large to fit in target type"),
                mismatch,
            ),
            (usize::MAX.to_string(), None, ELEMENT_LIMIT),
            ("1000000000".to_owned(), None, ELEMENT_LIMIT),
            ("0".to_owned(), None, mismatch),
        ] {
            reject(
                &Y.replace("Frequencies] 2", &format!("Frequencies] {count}")),
                2,
                parse_error.unwrap_or(network_error),
            );
            reject(
                &Z_UPPER.replace(
                    "Noise Frequencies] 1",
                    &format!("Noise Frequencies] {count}"),
                ),
                2,
                parse_error.unwrap_or(mismatch),
            );
            reject(
                &Y.replace("Ports] 2", &format!("Ports] {count}")),
                2,
                parse_error.unwrap_or("[Number of Ports] must match the .s2p extension"),
            );
        }
    }

    #[test]
    fn reservations_ignore_excess_header_counts() {
        // A full two-port record needs nine fields, at least 18 bytes.
        for (bytes, expected) in [(17, 0), (179, 9), (18 * 20_000, 16_384)] {
            let mut header = Header::options("# Hz S RI", 2, true).unwrap();
            header.frequencies = Some(usize::MAX);
            let decoder = Decoder::new(header, &" ".repeat(bytes)).unwrap();
            assert_eq!(decoder.hz.capacity(), expected);
            assert_eq!(decoder.scattering.capacity(), expected * 4);
        }
        // A triangular record still produces a full matrix. Even a maximum
        // count cannot reserve one when the file is shorter than 273 fields.
        let mut header = Header::options("# Hz S RI", 16, true).unwrap();
        header.layout = Layout::Lower;
        header.frequencies = Some(usize::MAX);
        let decoder = Decoder::new(header, &" ".repeat(545)).unwrap();
        assert_eq!(decoder.hz.capacity(), 0);
        assert_eq!(decoder.scattering.capacity(), 0);
    }

    #[test]
    fn touchstone_matrix_limit_counts_expanded_records() {
        let cells = 64 * 64;
        let records = MAX_MATRIX_ELEMENTS / cells;
        assert_eq!(matrix_elements(records, cells).unwrap(), records * cells);
        assert!(matrix_elements(records + 1, cells).is_err());
        assert!(matrix_elements(usize::MAX, cells).is_err());
        let mut header = Header::options("# Hz S RI", 64, true).unwrap();
        header.layout = Layout::Lower;
        let mut decoder = Decoder::new(header, "").unwrap();
        // Simulate the full frequency grid without allocating 256 MiB.
        decoder.hz.resize(records, 0.);
        decoder.fields.resize(decoder.width, 0.);
        decoder.fields[0] = 1.;
        let error = decoder.record().unwrap_err().to_string();
        assert!(error.contains(ELEMENT_LIMIT));
        assert_eq!(decoder.scattering.capacity(), 0);
    }

    #[test]
    fn packed_records_can_grow_past_the_reservation_limit() {
        use std::fmt::Write as _;
        let mut text = String::from("[Version] 2.0\n# Hz S RI\n[Number of Ports] 1\n[Number of Frequencies] 16385\n[Network Data]\n");
        for i in 0..16_385 {
            write!(text, "{i} {i} -0 ").unwrap();
        }
        text.push_str("\n[End]");
        let data = read(&text, 1).unwrap();
        assert_eq!(data.hz.len(), 16_385);
        assert_eq!(data.scattering.len(), 16_385);
        for (i, (&hz, z)) in data.hz.iter().zip(&data.scattering).enumerate() {
            let bits = (i as f64).to_bits();
            assert_eq!(hz.to_bits(), bits);
            assert_eq!(z.re.to_bits(), bits);
            assert_eq!(z.im.to_bits(), (-0.0_f64).to_bits());
        }
    }

    #[test]
    fn baseline_line_errors() {
        reject("# Hz S RI\n1 0 0 42 NaN", 1, "line 2: non-finite value NaN");
        reject("# Hz S RI\n1 0\n0 42", 1, "line 3: too many network fields");
        reject(
            &PACKED.replace("-8000 -45 1.345", "10000 -45 bad"),
            1,
            "line 6: invalid number \"bad\"",
        );
        reject(
            &LEGACY.replace("90 50", "90 50\n2 3 4 5"),
            2,
            "line 7: invalid noise record",
        );
    }
}
