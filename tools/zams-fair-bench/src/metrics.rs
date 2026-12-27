use crate::{
    plan::{Limits, Signals},
    wave::Wave,
    workload::Workload,
    Result,
};

#[derive(Clone, Copy, Debug)]
pub(crate) struct GridPeaks {
    pub drop_mv: f64,
    pub bounce_mv: f64,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Accuracy {
    pub peak_mv: f64,
    pub rms_mv: f64,
    pub crossing_ps: Option<f64>,
    pub crossings: usize,
    pub codes: Option<usize>,
    pub grid: Option<GridPeaks>,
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
        if let Some(peaks) = run.grid {
            let grid = self.grid.get_or_insert(peaks);
            grid.drop_mv = grid.drop_mv.max(peaks.drop_mv);
            grid.bounce_mv = grid.bounce_mv.max(peaks.bounce_mv);
        }
    }

    pub fn gate(&self, limits: &Limits) -> &'static str {
        match self.check(limits) {
            Ok(()) => "PASS",
            Err(_) => "FAIL",
        }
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
    column: usize,
    remaining: std::iter::Peekable<std::slice::ChunksExact<'a, f64>>,
    left: &'a [f64],
}

impl<'a> Cursor<'a> {
    fn new(wave: &'a Wave, column: usize) -> Result<Self> {
        Ok(Self {
            column,
            remaining: wave.rows().peekable(),
            left: wave.rows().next().ok_or("empty waveform")?,
        })
    }

    fn next_time(&mut self) -> f64 {
        self.remaining.peek().map_or(f64::INFINITY, |row| row[0])
    }

    fn at(&mut self, t: f64) -> Result<f64> {
        while let Some(row) = self.remaining.next_if(|row| row[0] <= t) {
            self.left = row;
        }
        if t > self.left[0] {
            if let Some(right) = self.remaining.peek() {
                let fraction = (t - self.left[0]) / (right[0] - self.left[0]);
                return interpolate(self.left[self.column], right[self.column], fraction);
            }
        }
        Ok(self.left[self.column])
    }
}

// Compare voltages on the same 100 clock edges even if a solver takes
// additional intermediate steps. A different time grid alone is insufficient.
pub(crate) fn clocked_samples(wave: &Wave) -> Result<Vec<f64>> {
    let mut out = Cursor::new(wave, 1)?;
    (1..=100).map(|i| out.at(f64::from(i) * 10e-12)).collect()
}

fn voltage(golden: &Wave, candidate: &Wave, column: usize) -> Result<Accuracy> {
    let (first, last) = golden.endpoints()?;
    let (a0, a1) = (first[0], last[0]);
    let (first, last) = candidate.endpoints()?;
    let (b0, b1) = (first[0], last[0]);
    if !same_time(a0, b0) || !same_time(a1, b1) {
        return Err(format!("different time coverage [{a0}, {a1}] vs [{b0}, {b1}] s").into());
    }

    // The difference is linear between consecutive knots of the union grid.
    // Its peak is at a knot. Integrate the square exactly on each interval.
    let mut a = Cursor::new(golden, column)?;
    let mut b = Cursor::new(candidate, column)?;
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
    let mut a = rows.next().ok_or("empty waveform")?;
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

// Absolute sanity checks also apply to the golden waveform. Agreement on a
// truncated run, a stuck latch or a linear (unmixed) RF output is insufficient.
fn domain(kind: Workload, wave: &Wave, edges: &[Edge]) -> Result<Option<GridPeaks>> {
    use Workload::*;
    let (first, last) = wave.endpoints()?;
    if kind == Core {
        return Ok(None);
    }
    let (_, _, stop) = kind.spec();
    if first[0] != 0. || !same_time(last[0], stop) {
        return Err("wrong transient time coverage".into());
    }
    let max_gap = match kind {
        Mixer => 8e-9,
        Buck => 1e-7,
        Pex | PexMesh(_) => 20e-12,
        Grid => 30e-12,
        RfBus => 5e-12,
        _ => stop / 16.,
    };
    let mut gaps = wave.rows().zip(wave.rows().skip(1));
    if gaps.any(|(a, b)| b[0] - a[0] > max_gap) {
        return Err("undersampled transient".into());
    }
    let bounds = |start, end, column: usize| {
        wave.rows()
            .filter(|r| r[0] >= start && r[0] <= end)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), r| {
                (lo.min(r[column]), hi.max(r[column]))
            })
    };
    let window = |start, end| bounds(start, end, 1);
    let (lo, hi) = window(0., last[0]);
    let mut grid = None;
    let n = edges.len();
    let edge = edges.first().map_or(0., |e| e.time);
    let valid = match kind {
        Core => unreachable!(),
        K7a(_) | K7b(_) => return Err("expected an RF table".into()),
        K7c(_, noise) => {
            // Before either input moves, a noisy run must have a visible
            // noise floor. Catch wrappers which silently ignore noise flags.
            let (a, b) = window(0., 80e-12);
            let noisy = noise != crate::k7::Noise::Noiseless;
            n == 1 && first[1] > 1.1 && last[1].abs() < 0.05 && hi < 1.35 && (b - a > 1e-6) == noisy
        }
        Mesh => {
            let (a, b) = window(6e-9, last[0]);
            n == 2 && (0.94..0.965).contains(&lo) && hi < 1.005 && a > 0.998 && b < 1.002
        }
        Sram => {
            let retained = window(3e-9, last[0]).1 < 0.05;
            let rails = first[1] > 1.1 && lo > -0.05 && hi < 1.3;
            n == 1 && (2e-9..2.5e-9).contains(&edge) && retained && rails
        }
        Buck => {
            let (a, b) = window(22e-6, 23e-6);
            let (c, d) = window(23e-6, last[0]);
            let settled = (a - c).abs().max((b - d).abs()) < 0.02;
            n == 1 && settled && c > 1.8 && d < 2.6 && (0.25..0.45).contains(&(d - c))
        }
        Mixer => {
            // Single-sided DFT mean-square volts on a uniform, half-open grid.
            let energy = |bin: f64| -> Result<f64> {
                let mut cursor = Cursor::new(wave, 1)?;
                let (mut re, mut im) = (0., 0.);
                for i in 0..256 {
                    let t = f64::from(i) / 256.;
                    let v = cursor.at(t * stop)?;
                    let (sin, cos) = (std::f64::consts::TAU * bin * t).sin_cos();
                    re += v * cos;
                    im += v * sin;
                }
                finite(2. * (re * re + im * im) / 256_f64.powi(2))
            };
            let band = 0.00025..0.0004;
            let harmonic = (0.00006..0.00015).contains(&energy(20.)?);
            n == 22 && harmonic && band.contains(&energy(3.)?) && band.contains(&energy(23.)?)
        }
        Bus => {
            let (a, b) = window(0., 2e-9);
            let xtalk = (0.12..0.25).contains(&a.abs().max(b.abs()));
            n == 1 && xtalk && (80e-12..150e-12).contains(&(edge - 2.05e-9))
        }
        PexMesh(_) => {
            n == 1
                && (400e-12..1.5e-9).contains(&edge)
                && lo > -0.001
                && hi < 1.001
                && window(0., 200e-12).1 < 0.001
                && last[1] > 0.99
        }
        Pex => {
            n == 1
                && (310e-12..340e-12).contains(&edge)
                && lo > -0.001
                && hi < 1.001
                && window(0., 200e-12).1 < 0.001
                && (0.92..0.96).contains(&window(0., 600e-12).1)
                && window(1.5e-9, last[0]).0 > 0.999
        }
        Grid => {
            let (ground, bounce) = bounds(0., last[0], 2);
            grid = Some(GridPeaks {
                drop_mv: (1. - lo) * 1e3,
                bounce_mv: bounce * 1e3,
            });
            n == 4
                && (0.50e-9..0.65e-9).contains(&edge)
                && (1.3e-9..1.4e-9).contains(&edges[1].time)
                && (2.0e-9..2.15e-9).contains(&edges[2].time)
                && (3.15e-9..3.3e-9).contains(&edges[3].time)
                && (0.97..0.975).contains(&window(0., 1.7e-9).0)
                && (0.94..0.95).contains(&lo)
                && hi < 1.002
                && ground > -0.001
                && (0.032..0.039).contains(&bounce)
                && (0.015..0.020).contains(&bounds(0., 1.7e-9, 2).1)
                && window(3.6e-9, last[0]).0 > 0.998
                && bounds(3.6e-9, last[0], 2).1 < 0.002
        }
        RfBus => {
            let (a, b) = window(2.5e-9, last[0]);
            n == 1
                && (1.11e-9..1.16e-9).contains(&edge)
                && (0.16..0.24).contains(&window(0., 1e-9).1)
                && (1.15..1.20).contains(&hi)
                && (0.94..0.98).contains(&window(1.35e-9, 1.56e-9).0)
                && a > 0.995
                && b < 1.005
        }
    };
    if !valid || lo < -0.1 || hi > 3.5 {
        return Err(format!("waveform failed workload envelope ({lo}..{hi} V, {n} edges)").into());
    }
    Ok(grid)
}

pub(crate) fn compare(
    golden: &Wave,
    candidate: &Wave,
    signals: &Signals,
    limits: &Limits,
) -> Result<Accuracy> {
    let mut accuracy = voltage(golden, candidate, 1)?;
    if signals.workload == Workload::Grid {
        // Enforce both budgets independently on the return rail as well.
        accuracy.include(voltage(golden, candidate, 2)?);
    }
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
    accuracy.grid = domain(signals.workload, candidate, &b)?;
    Ok(accuracy)
}

#[cfg(test)]
mod tests;
