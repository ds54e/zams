use crate::{
    plan::{Limits, Signals},
    wave::Wave,
    Result,
};

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Accuracy {
    pub peak_mv: f64,
    pub rms_mv: f64,
    pub crossing_ps: Option<f64>,
    pub crossings: usize,
    pub codes: Option<usize>,
}

impl Accuracy {
    pub fn include(&mut self, run: Self) {
        self.peak_mv = self.peak_mv.max(run.peak_mv);
        self.rms_mv = self.rms_mv.max(run.rms_mv);
        if let Some(ps) = run.crossing_ps {
            self.crossing_ps = Some(ps.max(self.crossing_ps.unwrap_or_default()));
        }
        self.crossings = run.crossings;
        self.codes = run.codes;
    }

    fn check(&self, limits: &Limits) -> Result<()> {
        if limits.crossing_ps.is_some() && self.crossing_ps.is_none() {
            return Err("no crossing for the requested timing budget".into());
        }
        for (label, measured, limit) in [
            ("max mV", self.peak_mv, limits.peak_mv),
            ("RMS mV", self.rms_mv, limits.rms_mv),
            (
                "crossing ps",
                self.crossing_ps.unwrap_or(0.0),
                limits.crossing_ps.unwrap_or(0.0),
            ),
        ] {
            if !measured.is_finite() || measured > limit {
                return Err(format!("{label} {measured} exceeds budget {limit}").into());
            }
        }
        Ok(())
    }
}

fn finite(value: f64) -> Result<f64> {
    if !value.is_finite() {
        return Err("non-finite waveform arithmetic".into());
    }
    Ok(value)
}

fn interpolate(a: f64, b: f64, fraction: f64) -> Result<f64> {
    finite(a + fraction * finite(b - a)?)
}

// Native simulators can round a printed stop time to neighboring binary64 values.
// This allowance applies only to coverage and sample pairing, never bit parity.
fn same_time(a: f64, b: f64) -> bool {
    a.abs().to_bits().abs_diff(b.abs().to_bits()) <= 8
}

struct Cursor<'a> {
    remaining: std::iter::Peekable<std::slice::ChunksExact<'a, f64>>,
    left: &'a [f64],
}

impl<'a> Cursor<'a> {
    fn new(wave: &'a Wave) -> Self {
        Self {
            remaining: wave.rows().peekable(),
            left: wave.rows().next().unwrap(),
        }
    }

    fn next_time(&mut self) -> f64 {
        self.remaining.peek().map_or(f64::INFINITY, |row| row[0])
    }

    fn at(&mut self, t: f64) -> Result<f64> {
        if self.next_time() == t {
            self.left = self.remaining.next().unwrap();
        } else if t > self.left[0] {
            if let Some(right) = self.remaining.peek() {
                let fraction = (t - self.left[0]) / (right[0] - self.left[0]);
                return interpolate(self.left[1], right[1], fraction);
            }
        }
        Ok(self.left[1])
    }
}

fn voltage(golden: &Wave, candidate: &Wave) -> Result<Accuracy> {
    let (a0, a1) = (
        golden.rows().next().unwrap()[0],
        golden.rows().last().unwrap()[0],
    );
    let (b0, b1) = (
        candidate.rows().next().unwrap()[0],
        candidate.rows().last().unwrap()[0],
    );
    if !same_time(a0, b0) || !same_time(a1, b1) {
        return Err(format!("different time coverage [{a0}, {a1}] vs [{b0}, {b1}] s").into());
    }

    // The difference is linear between consecutive knots of the union grid.
    // Its peak is at a knot. Integrate the square exactly on each interval.
    let mut a = Cursor::new(golden);
    let mut b = Cursor::new(candidate);
    let mut peak: f64 = 0.0;
    let mut mean_square = 0.0;
    let (mut previous, mut left) = (a0.min(b0), 0.0);
    let duration = a1.max(b1) - previous;
    loop {
        let t = a.next_time().min(b.next_time());
        if !t.is_finite() {
            break;
        }
        let right = finite((a.at(t)? - b.at(t)?) * 1e3)?;
        peak = peak.max(right.abs());
        let weight = (t - previous) / duration;
        mean_square += weight * (left * left + left * right + right * right) / 3.0;
        (previous, left) = (t, right);
    }
    Ok(Accuracy {
        peak_mv: peak,
        rms_mv: finite(mean_square.sqrt())?,
        ..Accuracy::default()
    })
}

struct Edge {
    time: f64,
    rising: bool,
    code: u64,
}

fn edges(wave: &Wave, signals: &Signals) -> Result<Vec<Edge>> {
    let mut result = Vec::new();
    let level = signals.threshold;
    let mut rows = wave.rows();
    let mut a = rows.next().unwrap();
    for b in rows {
        let rising = a[1] < level;
        if rising != (b[1] < level) {
            let f = finite((level - a[1]) / finite(b[1] - a[1])?)?;
            let time = interpolate(a[0], b[0], f)?;
            let mut code = 0;
            if rising && !signals.bits.is_empty() {
                for (&x, &y) in a[2..].iter().zip(&b[2..]) {
                    code = (code << 1) | u64::from(interpolate(x, y, f)? >= level);
                }
            }
            result.push(Edge { time, rising, code });
        }
        a = b;
    }
    Ok(result)
}

pub(crate) fn compare(
    golden: &Wave,
    candidate: &Wave,
    signals: &Signals,
    limits: &Limits,
) -> Result<Accuracy> {
    let mut accuracy = voltage(golden, candidate)?;
    let a = edges(golden, signals)?;
    let b = edges(candidate, signals)?;
    if a.len() != b.len() {
        return Err(format!("crossing count mismatch: {} vs {}", a.len(), b.len()).into());
    }
    accuracy.crossings = a.len();
    let (mut matched, mut total) = (0, 0);
    for (x, y) in a.iter().zip(&b) {
        if x.rising != y.rising {
            return Err("crossing direction mismatch".into());
        }
        let delta = finite((x.time - y.time).abs() * 1e12)?;
        accuracy.crossing_ps = Some(delta.max(accuracy.crossing_ps.unwrap_or_default()));
        if x.rising && !signals.bits.is_empty() {
            total += 1;
            matched += usize::from(x.code == y.code);
        }
    }
    if signals.code.is_some() {
        if golden.rows().len() != candidate.rows().len() {
            return Err("code sample count mismatch".into());
        }
        for (x, y) in golden.rows().zip(candidate.rows()) {
            if !same_time(x[0], y[0]) {
                return Err("code sample times differ".into());
            }
            total += 1;
            matched += usize::from(x[2] == y[2]);
        }
    }
    if !signals.bits.is_empty() && total == 0 {
        return Err("no rising crossing for bit decoding".into());
    }
    if matched != total {
        return Err(format!("code mismatch: {matched}/{total} matched").into());
    }
    accuracy.codes = (total > 0).then_some(total);
    accuracy.check(limits)?;
    Ok(accuracy)
}
