use super::*;
use zams_solve::Complex64;

fn psd_unit(unit: &str) -> &str {
    match unit {
        "V/sqrt(Hz)" => "V/√Hz",
        "V^2/Hz" => "V²/Hz",
        _ => unit,
    }
}

impl Capture {
    fn complex(&self) -> bool {
        matches!(self.kind.as_str(), "complex" | "cmrr" | "psrr")
    }

    pub fn width(&self, grid: &[f64]) -> usize {
        match self.kind.as_str() {
            _ if self.complex() => 2 * grid.len(),
            "psd" | "levels" | "samples" | "strobe" => grid.len(),
            _ => 1,
        }
    }

    pub(super) fn direct_scalar(&self, grid: &[f64]) -> bool {
        // A carrier-relative density needs a calculator to supply its reference power.
        self.width(grid) == 1 && !(self.kind == "psd" && self.unit == "dBc/Hz")
    }

    // The ledger always stores linear power. Convert individual bins before
    // reducing them, including when a saved study is scored again.
    pub(super) fn sample(&self, value: f64, carrier: Option<f64>) -> f64 {
        if self.kind != "psd" {
            return value;
        }
        match psd_unit(&self.unit) {
            "V/√Hz" => value.sqrt(),
            "dBc/Hz" => 10. * (value.log10() - carrier.unwrap_or(f64::NAN).log10()),
            _ => value,
        }
    }

    fn level_db(&self, power: f64, carrier: Option<f64>) -> f64 {
        match psd_unit(&self.unit) {
            "V/√Hz" => 20. * power.sqrt().log10(),
            "dBc/Hz" => self.sample(power, carrier),
            _ => 10. * power.log10(),
        }
    }
}

fn sum(values: impl Iterator<Item = f64>) -> f64 {
    let (mut total, mut correction) = (0., 0.);
    for x in values {
        let y = x - correction;
        let next = total + y;
        correction = (next - total) - y;
        total = next;
    }
    total
}

impl Calc {
    fn lobes(&self, n: usize) -> Result<(usize, BTreeSet<usize>)> {
        if !(64..=16384).contains(&n)
            || !n.is_power_of_two()
            || self.bin.is_multiple_of(2)
            || self.bin >= n / 2
            || !(2..=16384).contains(&self.harmonics)
        {
            return Err(
                "spectrum requires N=64..16384 power of two and an odd coherent bin below Nyquist"
                    .into(),
            );
        }
        let radius = match self.window.as_str() {
            "rect" => 0,
            "hann" => 1,
            "bh4" => 3,
            _ => return Err("unknown spectral window".into()),
        };
        let harmonics: BTreeSet<_> = (2..=self.harmonics)
            .map(|h| {
                let k = h * self.bin % n;
                k.min(n - k)
            })
            .filter(|&k| k != 0 && k != self.bin)
            .collect();
        let mut occupied = BTreeSet::new();
        for &k in std::iter::once(&self.bin).chain(&harmonics) {
            if k <= radius
                || k + radius > n / 2
                || (k - radius..=k + radius).any(|i| !occupied.insert(i))
            {
                return Err("overlapping or truncated spectral lobes".into());
            }
        }
        Ok((radius, harmonics))
    }

    fn spectrum(&self, x: &[f64]) -> Result<f64> {
        let n = x.len();
        let (radius, harmonics) = self.lobes(n)?;
        // Center before windowing. Subtract an observed offset first to
        // preserve small voltage excursions on a large DC pedestal.
        let mean = sum(x.iter().map(|&v| v - x[0])) / n as f64;
        let mut bins: Vec<_> = x
            .iter()
            .enumerate()
            .map(|(i, &v)| {
                let a = std::f64::consts::TAU * i as f64 / n as f64;
                let w = match radius {
                    0 => 1.,
                    1 => 0.5 - 0.5 * a.cos(),
                    _ => {
                        0.35875 - 0.48829 * a.cos() + 0.14128 * (2. * a).cos()
                            - 0.01168 * (3. * a).cos()
                    }
                };
                Complex64::new(((v - x[0]) - mean) * w, 0.)
            })
            .collect();
        crate::four::fft(&mut bins);
        let mut power: Vec<_> = (0..=n / 2)
            .map(|i| bins[i].abs().powi(2) * if i == n / 2 { 1. } else { 2. })
            .collect();
        power[0] = 0.;
        let lobe = |p: &[f64], k: usize| sum(p[k - radius..=k + radius].iter().copied());
        let signal = lobe(&power, self.bin);
        power[self.bin - radius..=self.bin + radius].fill(0.);
        let residual = sum(power.iter().copied());
        let distortion = sum(harmonics.into_iter().map(|k| lobe(&power, k)));
        let spur = power
            .windows(2 * radius + 1)
            .map(|w| sum(w.iter().copied()))
            .fold(0., f64::max);
        let sndr = 10. * (signal / residual).log10();
        Ok(match self.op.as_str() {
            "sndr" => sndr,
            "enob" => (sndr - 1.76) / 6.02,
            "sfdr" => 10. * (signal / spur).log10(),
            _ => 10. * (distortion / signal).log10(),
        })
    }

    pub fn validate(&self, c: &Capture, g: &[f64]) -> Result<()> {
        if c.kind == "psd" {
            let explicit = self.op == "mask" || !self.unit.is_empty();
            if explicit && psd_unit(&self.unit) != psd_unit(&c.unit)
                || c.unit == "dBc/Hz" && self.carrier.is_none_or(|x| x <= 0.)
            {
                return Err(format!("{} unit mismatch or missing carrier power", self.op).into());
            }
        }
        match self.op.as_str() {
            "sndr" | "sfdr" | "thd" | "enob" if matches!(c.kind.as_str(), "samples" | "strobe") => {
                self.lobes(g.len())?;
            }
            "inl" | "dnl" if c.kind == "levels" => {
                if !(1..=15).contains(&self.bits)
                    || !matches!(self.fit.as_str(), "endpoint" | "best-fit")
                {
                    return Err("invalid ladder bits or fit".into());
                }
                let m = 1 << self.bits;
                match self.mode.as_str() {
                    "dac" if g.len() == m => (),
                    "adc"
                        if self.lsb > 0.
                            && g.len() > 1
                            && g.windows(2).all(|p| {
                                p[1] > p[0] && p[1] - p[0] <= self.lsb / 64. * (1. + 1e-10)
                            }) => {}
                    _ => return Err("expected 2^bits levels or ADC sweep step <= LSB/64".into()),
                }
                let indices = match (self.mode.as_str(), self.op.as_str()) {
                    ("adc", "dnl") => 1..m - 1,
                    ("dac", "inl") => 0..m,
                    _ => 0..m - 1,
                };
                if self.index.is_some_and(|i| !indices.contains(&i)) {
                    return Err("invalid ladder index".into());
                }
            }
            "cmrr" | "psrr" if c.kind == self.op || c.kind == "complex" => (),
            "mask" if c.kind == "psd" => {
                if self.mask.len() < 2
                    || self.mask[0][0] <= 0.
                    || self.mask.windows(2).any(|p| p[0][0] >= p[1][0])
                    || g.is_empty()
                    || self.mask[0][0] != g[0]
                    || self.mask.last().unwrap()[0] != g[g.len() - 1]
                    || self
                        .mask
                        .iter()
                        .any(|p| g.binary_search_by(|v| v.total_cmp(&p[0])).is_err())
                {
                    return Err("mask has uncovered span or unsolved breakpoint".into());
                }
            }
            "settling" if c.kind == "settling" => (),
            "value" | "min" | "max" | "mean" | "last" | "magnitude" | "db" => (),
            _ => return Err(format!("invalid calculator {} for {}", self.op, c.kind).into()),
        }
        if let Some(i) = self.index {
            let count = match self.op.as_str() {
                "magnitude" | "db" if c.complex() => g.len(),
                "value" | "magnitude" | "db" | "inl" | "dnl" => c.width(g),
                _ => return Err(format!("index is not supported for {}", self.op).into()),
            };
            if i >= count {
                return Err("invalid sample index".into());
            }
        }
        if c.complex() && matches!(self.op.as_str(), "min" | "max" | "mean") {
            return Err(format!(
                "{} cannot reduce complex samples from {}. Use a scalar capture or the magnitude calculator",
                self.op, c.name
            )
            .into());
        }
        Ok(())
    }

    pub fn evaluate(&self, c: &Capture, g: &[f64], x: &[f64]) -> Result<f64> {
        if x.iter().any(|v| {
            !v.is_finite() || c.kind == "psd" && (*v < 0. || *v == 0. && c.unit == "dBc/Hz")
        }) {
            return Ok(f64::NAN);
        }
        let samples = x.iter().map(|&v| c.sample(v, self.carrier));
        let result = match self.op.as_str() {
            "enob" | "sndr" | "sfdr" | "thd" => self.spectrum(x)?,
            "inl" | "dnl" => self.linearity(g, x),
            "mask" => {
                let mut i = 1;
                let mut worst = f64::INFINITY;
                for (&f, &psd) in g.iter().zip(x) {
                    while self.mask[i][0] < f {
                        i += 1
                    }
                    let [a, lo] = self.mask[i - 1];
                    let [b, hi] = self.mask[i];
                    let limit = lo + (hi - lo) * (f / a).log10() / (b / a).log10();
                    if psd <= 0. {
                        return Ok(f64::NAN);
                    }
                    let level = c.level_db(psd, self.carrier);
                    worst = worst.min(limit - level);
                }
                worst
            }
            "cmrr" | "psrr" => {
                let mut worst = f64::INFINITY;
                for z in x.as_chunks::<2>().0 {
                    let q = z[0].hypot(z[1]);
                    if q == 0. {
                        return Ok(f64::NAN);
                    }
                    worst = worst.min(-20. * q.log10());
                }
                worst
            }
            "min" => samples.fold(f64::INFINITY, f64::min),
            "max" => samples.fold(f64::NEG_INFINITY, f64::max),
            "mean" => sum(samples) / x.len() as f64,
            "magnitude" | "db" if c.kind == "psd" => {
                let power = x[self.index.unwrap_or(x.len() - 1)];
                if self.op == "db" {
                    c.level_db(power, self.carrier)
                } else {
                    c.sample(power, self.carrier)
                }
            }
            "magnitude" | "db" => {
                let v = if c.complex() {
                    let pairs = x.as_chunks::<2>().0;
                    let [re, im] = pairs[self.index.unwrap_or(pairs.len() - 1)];
                    re.hypot(im)
                } else {
                    x[self.index.unwrap_or(x.len() - 1)].abs()
                };
                if self.op == "db" {
                    20. * v.log10()
                } else {
                    v
                }
            }
            _ => c.sample(x[self.index.unwrap_or(x.len() - 1)], self.carrier),
        };
        Ok(result)
    }

    fn linearity(&self, g: &[f64], x: &[f64]) -> f64 {
        let m = 1usize << self.bits;
        let transitions;
        let adc = self.mode == "adc";
        let levels = if adc {
            if x[0] != 0.
                || x[x.len() - 1] != (m - 1) as f64
                || x.windows(2).any(|p| p[0] > p[1] || p[0].fract() != 0.)
            {
                return f64::NAN;
            }
            // A jump over a code places both transitions at the same voltage.
            transitions = (1..m)
                .map(|k| {
                    let j = x.partition_point(|&v| v < k as f64);
                    (g[j - 1] + g[j]) * 0.5
                })
                .collect::<Vec<_>>();
            transitions.as_slice()
        } else {
            x
        };
        let n = levels.len() as f64;
        let center = (n - 1.) / 2.;
        let y = |k: usize| levels[k] - levels[0];
        let (mid, lsb) = if self.fit == "endpoint" {
            let span = y(levels.len() - 1);
            (span / 2., span / (n - 1.))
        } else {
            let moment = sum((0..levels.len()).map(|k| (k as f64 - center) * y(k)));
            (
                sum((0..levels.len()).map(y)) / n,
                moment / (n * (n * n - 1.) / 12.),
            )
        };
        if !lsb.is_finite() || lsb <= 0. {
            return f64::NAN;
        }
        let mut peak = 0.0_f64;
        let dnl = self.op == "dnl";
        // Adjacent ADC transitions bound code k+1. Neither sweep limit
        // is a transition, so the two saturation codes have no width.
        let offset = usize::from(adc && dnl);
        for k in 0..levels.len() - usize::from(dnl) {
            let error = if dnl {
                (levels[k + 1] - levels[k]) / lsb - 1.
            } else {
                (y(k) - mid - (k as f64 - center) * lsb) / lsb
            };
            if self.index == Some(k + offset) {
                return error;
            }
            peak = peak.max(error.abs());
        }
        if self.index.is_some() {
            return f64::NAN;
        }
        peak
    }
}

// Piecewise-linear band entry on accepted solver endpoints. A re-exit
// invalidates every earlier entry, even within the last tenth of the window.
pub(super) struct Settling<'a> {
    capture: &'a Capture,
    band: f64,
    entry: f64,
    last: (f64, f64),
}
impl<'a> Settling<'a> {
    pub fn new(c: &'a Capture, first: f64) -> Self {
        let band = (c.target - c.initial).abs() * 2f64.powi(-(c.bits as i32 + 1));
        Self::with_band(c, first, band)
    }
    pub fn with_band(c: &'a Capture, first: f64, band: f64) -> Self {
        Self {
            capture: c,
            band,
            entry: c.start,
            last: (c.start, first),
        }
    }
    pub fn sample(&mut self, t: f64, v: f64) {
        let target = self.capture.target;
        let (previous, a) = self.last;
        if (v - target).abs() > self.band {
            self.entry = f64::INFINITY;
        } else if (a - target).abs() > self.band {
            let edge = target + self.band.copysign(a - target);
            self.entry = previous + (t - previous) * ((edge - a) / (v - a));
        }
        self.last = (t, v);
    }
    pub fn finish(self) -> f64 {
        let start = self.capture.start;
        if self.entry > start + 0.9 * (self.last.0 - start) {
            f64::NAN
        } else {
            self.entry - start
        }
    }
}
