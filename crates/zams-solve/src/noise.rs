//! Counter-addressed Wiener paths and clocked white and flicker currents.
//! Root intervals are [0, 2^-30] seconds and successive dyadic octaves.
//! Their partition is independent of the integrator, workers and retry order.
const FIRST_BLOCK: f64 = 1. / (1_u64 << 30) as f64;

pub(crate) fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

pub(crate) fn normal(key: u64) -> f64 {
    let uniform = |salt| ((mix(key ^ salt) >> 12) as f64 + 0.5) / (1_u64 << 52) as f64;
    detmath::sqrt(-2. * detmath::log(uniform(0)))
        * detmath::cos(std::f64::consts::TAU * uniform(0x49a7_7bd3_4910_c863))
}

// Fold the counters in order. XOR of separately mixed seed and source
// made them interchangeable in cell zero, cancelling equal pairs.
pub(crate) fn white_draws(seed: u64, index: u64) -> impl Fn(u64) -> f64 {
    let stream = mix(seed.wrapping_add(0x9e37_79b9_7f4a_7c15));
    let cell = mix(stream.wrapping_add(index));
    move |source| normal(mix(cell.wrapping_add(source)))
}

// Exact integer charges until the injection boundary. The 48-bit time
// bound leaves headroom for the bounded Box-Muller draw and octave sum.
const UNITS: f64 = (1_u128 << 96) as f64;

pub(crate) fn sqrt_seconds(units: i128) -> f64 {
    units as f64 / UNITS
}

// Given the parent increment, its left half is N(parent/2, width/4).
// Descend once while both endpoints are in the same half. At the split,
// subtract the omitted left prefix using exact integer charges. That call
// starts at zero, so it cannot recurse again.
fn interval(mut key: u64, mut width: f64, mut increment: i128, mut lo: f64, mut hi: f64) -> i128 {
    let mut sum = 0;
    while lo > 0. || hi < width {
        let z = (0.5 * UNITS * detmath::sqrt(width) * normal(key)).round() as i128;
        let left = (increment >> 1) + z;
        width *= 0.5;
        if hi <= width {
            increment = left;
            key = mix(key.wrapping_add(1));
        } else {
            if lo < width {
                sum += left;
                if lo > 0. {
                    sum -= interval(mix(key.wrapping_add(1)), width, left, 0., lo);
                }
                lo = 0.;
            } else {
                lo -= width;
            }
            increment -= left;
            hi -= width;
            key = mix(key.wrapping_add(2));
        }
    }
    sum + increment
}

pub(crate) fn wiener(seed: u64, source: u64, mut start: f64, end: f64) -> i128 {
    let stream = mix(seed ^ mix(source.wrapping_add(0x9e37_79b9_7f4a_7c15)));
    let mut sum = 0;
    while start < end {
        let (base, width) = if start < FIRST_BLOCK {
            (0., FIRST_BLOCK)
        } else {
            let base = f64::from_bits(start.to_bits() & (0x7ff << 52));
            (base, base)
        };
        let stop = end.min(base + width);
        let key = mix(stream ^ mix(base.to_bits()));
        let whole = (UNITS * detmath::sqrt(width) * normal(key)).round() as i128;
        let bridge = mix(key ^ 0x44cb_d12e_f462_b913);
        sum += interval(bridge, width, whole, start - base, stop - base);
        start = stop;
    }
    sum
}

// Two corners per decade, down to 1e-9 fmax (well below the lowest
// resolvable frequency even at the ten-million-cell horizon).
pub(crate) const POLES: usize = 19;
pub(crate) const LOG_STEP: f64 = std::f64::consts::LN_10 / 2.;
type Poles = [(f64, f64); POLES];
static POLE: std::sync::LazyLock<Poles> = std::sync::LazyLock::new(|| {
    std::array::from_fn(|j| {
        let r = detmath::exp(-LOG_STEP * j as f64);
        let dt = std::f64::consts::PI * r; // 2 pi fc / (2 fmax)
        (detmath::exp(-dt), detmath::sqrt(-detmath::expm1(-2. * dt)))
    })
});

// Shared by all sources on one clock. Only an explicit floor replaces the
// legacy poles. Keep both band endpoints, even for a fractional decade.
#[derive(Debug)]
pub(crate) struct FlickerBand {
    low: f64,
    high: f64,
    step: f64,
    poles: Poles,
}

impl FlickerBand {
    pub fn new(low: f64, high: f64) -> Self {
        let span = detmath::log1p((high - low) / low);
        let step = span / (POLES - 1) as f64;
        let poles = std::array::from_fn(|j| {
            let ratio = if j == POLES - 1 {
                low / high
            } else {
                detmath::exp(-step * j as f64)
            };
            let dt = std::f64::consts::PI * ratio;
            (detmath::exp(-dt), detmath::sqrt(-detmath::expm1(-2. * dt)))
        });
        Self {
            low,
            high,
            step,
            poles,
        }
    }

    // In u = ln(fmax/f), the variance per unit u is proportional to
    // exp((exponent - 1) * u). Keep the absolute scale out of the fit.
    fn weights(&self, exp: f64) -> [f64; POLES] {
        let slope = exp - 1.;
        let width = |j| {
            if j == 0 || j == POLES - 1 {
                0.5 * self.step
            } else {
                self.step
            }
        };
        if slope == 0. {
            return std::array::from_fn(|j| detmath::sqrt(width(j)));
        }
        let mut variance = std::array::from_fn(|j| {
            let start = (j as f64 - 0.5).max(0.) * self.step;
            detmath::exp(slope * start) * detmath::expm1(slope * width(j)) / slope
        });
        let span = self.step * (POLES - 1) as f64;
        self.fit_power_law(exp, span, &mut variance);
        // Remove accumulated roundoff in the conserved sum. exp_m1 also
        // keeps the integral accurate near exp = 1 and for narrow bands.
        let total = detmath::expm1(slope * span) / slope;
        let gain = detmath::pow(self.high, -0.5 * slope)
            * detmath::sqrt(total / variance.iter().sum::<f64>());
        variance.map(|v| gain * detmath::sqrt(v))
    }

    // Infinite-band OU quadrature needs sin(pi*exp/2). On a finite clock,
    // fit the exact sampled spectra instead, including aliases. As in
    // Bank::fit, minimize relative PSD error, but transfer variance between
    // pairs of poles so each update preserves the analytic band power.
    fn fit_power_law(&self, exp: f64, span: f64, variance: &mut [f64; POLES]) {
        const SAMPLES: usize = 2 * POLES - 1;
        // Log grid from 10*fmin to fmax/4, away from the corner roll-offs.
        // On narrow bands retain at least the central half of the log span.
        let start = (0.25 * span).min(std::f64::consts::LN_10) - span;
        let end = -(0.25 * span).min(detmath::log(4_f64));
        let mut residual = [1.; SAMPLES];
        let mut directions = [[0.; SAMPLES]; POLES];
        let mut norms = [0.; POLES];
        for (i, r) in residual.iter_mut().enumerate() {
            let f = detmath::exp(start + (end - start) * i as f64 / (SAMPLES - 1) as f64);
            let s = detmath::sin(std::f64::consts::FRAC_PI_2 * f);
            let scale = detmath::pow(f, exp);
            let row = self.poles.map(|(a, sigma)| {
                scale * sigma * sigma / (detmath::powi(1. - a, 2) + 4. * a * s * s)
            });
            for j in 0..POLES {
                *r -= variance[j] * row[j];
                let d = row[j] - row[(j + 1) % POLES];
                directions[j][i] = d;
                norms[j] += d * d;
            }
        }
        // Cyclic coordinate descent on adjacent pairs, including the two
        // endpoints. Bound the work even when the poles nearly coincide.
        for _ in 0..128 {
            if residual.iter().all(|r| r.abs() < 1e-3) {
                break;
            }
            for (j, direction) in directions.iter().enumerate() {
                if norms[j] == 0. {
                    continue;
                }
                let k = (j + 1) % POLES;
                let dot: f64 = residual.iter().zip(direction).map(|(r, d)| r * d).sum();
                let delta = (dot / norms[j]).clamp(-variance[j], variance[k]);
                variance[j] += delta;
                variance[k] -= delta;
                for (r, d) in residual.iter_mut().zip(direction) {
                    *r -= delta * d;
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Bank {
    state: [f64; POLES],
    pub(crate) weights: [f64; POLES],
    exp: f64,
}

impl Bank {
    pub(crate) fn new(exp: f64, fmax: f64) -> crate::Result<Self> {
        Self::for_band(exp, fmax, None)
    }

    fn for_band(exp: f64, fmax: f64, band: Option<&FlickerBand>) -> crate::Result<Self> {
        NoiseCell::width(fmax)?;
        if !(0.0..2.0).contains(&exp) {
            return Err(crate::error("transient flicker requires 0 <= exponent < 2"));
        }
        let mut bank = Self {
            state: [0.; POLES],
            weights: [0.; POLES],
            exp,
        };
        if exp == 0. {
            bank.weights[0] = detmath::sqrt(fmax);
            return Ok(bank);
        }
        if let Some(band) = band {
            bank.weights = band.weights(exp);
            return Ok(bank);
        }
        // A unit OU at corner c has one-sided density 2c / (pi (c²+f²)).
        // Integrating with variance sin(pi e/2) c^(1-e) d ln c gives f^-e.
        // Sum the omitted slow tail geometrically into the slowest pole.
        let gain = detmath::pow(fmax, 0.5 * (1. - exp));
        let variance = LOG_STEP * detmath::sin(std::f64::consts::FRAC_PI_2 * exp.min(2. - exp));
        let ratio = detmath::exp(LOG_STEP * (exp - 1.));
        let mut remaining = detmath::pow(2_f64, exp);
        for j in (0..POLES).rev() {
            let (a, sigma) = POLE[j];
            let mut v = variance * detmath::powi(ratio, j as i32);
            if j == POLES - 1 {
                v /= -detmath::expm1((exp - 2.) * LOG_STEP);
            }
            // Account for aliases near the top of the band. Close the fast
            // tail at fmax/2 using the exact sampled OU spectrum there.
            let density = sigma * sigma / (1. + a * a);
            if j == 0 {
                v = remaining / density;
            } else if j == 1 {
                v = v.min(remaining / density);
            }
            remaining = (remaining - v * density).max(0.);
            bank.weights[j] = gain * detmath::sqrt(v);
        }
        Ok(bank)
    }

    fn sample(&mut self, stream: u64, index: u64, previous: Option<u64>, poles: &Poles) -> f64 {
        // Stationary initial conditions. A normal freeze advances once,
        // a same-cell jump never does. Rebuild from counters only if the
        // public configuration was changed partway through a transient.
        for k in previous.map_or(0, |i| i + 1)..=index {
            let key = mix(stream ^ mix(k));
            for (j, (x, &(a, sigma))) in self.state.iter_mut().zip(poles).enumerate() {
                let z = normal(mix(key ^ mix(j as u64)));
                *x = if k == 0 { z } else { a * *x + sigma * z };
            }
        }
        if self.exp == 0. {
            let key = mix(stream ^ mix(index));
            return self.weights[0] * normal(mix(key ^ mix(POLES as u64)));
        }
        self.state
            .iter()
            .zip(&self.weights)
            .map(|(x, w)| x * w)
            .sum()
    }

    pub fn encode(&self, w: &mut crate::disk_io::Encoder) {
        w.float(self.exp);
        for x in self.state {
            w.float(x);
        }
    }

    pub fn decode(
        r: &mut crate::disk_io::Decoder<'_>,
        fmax: f64,
        band: Option<&FlickerBand>,
    ) -> crate::Result<std::sync::Arc<[Self]>> {
        let count = r.count(8 * (1 + POLES))?;
        if count == 0 {
            return Err(crate::disk_io::invalid());
        }
        (0..count)
            .map(|_| {
                let mut bank = Self::for_band(r.finite()?, fmax, band)?;
                for x in &mut bank.state {
                    *x = r.finite()?;
                }
                Ok(bank)
            })
            .collect()
    }
}

pub(crate) enum Flicker<'a> {
    RequireWhite,
    OmitModel,
    Collect(&'a mut Vec<(crate::Node, crate::Node, crate::PowerLaw)>),
}

pub(crate) struct ClockSources {
    pub band: (f64, f64),
    pub flicker: bool,
    pub laws: Vec<(crate::Node, crate::Node, crate::PowerLaw)>,
    pub pairs: Vec<(usize, zams_osdi::DrainGate)>,
    pub tables: Vec<(u32, u32, Vec<f64>)>,
}

fn unresolved(s: impl Into<String>) -> crate::api::AmsError {
    crate::api::AmsError::NoiseUnresolved(s.into())
}

impl Bank {
    // Relative NNLS by cyclic coordinate descent. Each column is the
    // exact sampled OU spectrum, normalized by the requested PSD.
    fn fit(
        low: f64,
        high: f64,
        psd: &mut [f64],
        rows: &mut Vec<[f64; POLES]>,
        poles: &Poles,
    ) -> crate::Result<Self> {
        if !(low > 0. && low <= high && high.is_finite()) || psd.is_empty() {
            return Err(unresolved("invalid transient noise band"));
        }
        let mut bank = Self {
            state: [0.; POLES],
            weights: [0.; POLES],
            exp: 1.,
        };
        if psd.iter().all(|&p| p == 0.) {
            return Ok(bank);
        }
        if psd.iter().any(|&p| !p.is_finite() || p <= 0.) || low > high / 4. {
            return Err(unresolved("no passive fit over transient noise band"));
        }
        // The column norms do not depend on the residual. Accumulate them
        // in frequency order once, then reuse the consumed PSD as scratch.
        let mut norms = [0.; POLES];
        let mut f = low;
        rows.clear();
        rows.extend(psd.iter().map(|&p| {
            let sin = detmath::sin(std::f64::consts::FRAC_PI_2 * f / high);
            f = (f * detmath::sqrt(10f64)).min(high / 4.);
            std::array::from_fn(|j| {
                let (a, s) = poles[j];
                let v = s * s / (detmath::powi(1. - a, 2) + 4. * a * sin * sin) / high / p;
                norms[j] += v * v;
                v
            })
        }));
        let residual = psd;
        residual.fill(1.);
        for _ in 0..256 {
            for (j, norm) in norms.iter().enumerate() {
                let mut dot = 0.;
                for (r, row) in residual.iter().zip(rows.iter()) {
                    dot += r * row[j];
                }
                let delta = (dot / norm).max(-bank.weights[j]);
                bank.weights[j] += delta;
                for (r, row) in residual.iter_mut().zip(rows.iter()) {
                    *r -= delta * row[j];
                }
            }
            if residual
                .iter()
                .all(|r| detmath::log10(1. - r).abs() <= 0.05)
            {
                for w in &mut bank.weights {
                    *w = detmath::sqrt(*w);
                }
                return Ok(bank);
            }
        }
        Err(unresolved("passive noise fit exceeds 0.5 dB"))
    }
}

/// Held current and standardized OU states at the accepted cell boundary.
#[derive(Clone, Debug)]
pub(crate) struct NoiseCell {
    pub index: u64,
    // A branch can change the continuation seed while the current cell
    // still belongs to its parent. Bias changes must reuse the parent's draw.
    pub seed: u64,
    pub draw_seed: u64,
    pub fmax: f64,
    pub band: Option<std::sync::Arc<FlickerBand>>,
    pub scale: f64,
    pub current: std::sync::Arc<[f64]>,
    pub max_c2: f64,
    pub banks: std::sync::Arc<[Bank]>,
    pub fitted: std::sync::Arc<[Bank]>,
}

impl NoiseCell {
    pub fn fmin(&self) -> Option<f64> {
        self.band.as_ref().map(|b| b.low)
    }

    pub(crate) fn width(fmax: f64) -> crate::Result<f64> {
        if fmax.is_finite() && fmax > 0. {
            let width = 0.5 / fmax;
            if width.is_finite() {
                return Ok(width);
            }
        }
        Err(crate::error(
            "noise_fmax must define a finite positive cell width",
        ))
    }

    // A circuit corner (e.g. delay + rise) and m*delta can round to
    // adjacent seconds even when they denote the same clock edge.
    pub(crate) fn edge_index(time: f64, delta: f64) -> Option<u64> {
        let m = (time / delta).round();
        ((time - m * delta).abs() <= 4. * f64::EPSILON * time).then_some(m as u64)
    }

    pub fn index_at(time: f64, delta: f64) -> u64 {
        if let Some(index) = Self::edge_index(time, delta) {
            return index;
        }
        // Division and the rounded product m*delta need not round in opposite
        // directions. Compare to the actual mesh endpoint on either side.
        let index = (time / delta) as u64;
        if time < index as f64 * delta {
            index - 1
        } else if time >= (index + 1) as f64 * delta {
            index + 1
        } else {
            index
        }
    }

    #[cfg(test)]
    fn freeze(
        circuit: &crate::Circuit,
        seed: u64,
        fmax: f64,
        scale: f64,
        time: f64,
        x: &[f64],
        held: Option<&Self>,
    ) -> crate::Result<Self> {
        let config = crate::Config {
            noise_scale: scale,
            ..Default::default()
        };
        Self::freeze_band(circuit, seed, fmax, &config, time, x, held)
    }

    pub fn freeze_band(
        circuit: &crate::Circuit,
        seed: u64,
        fmax: f64,
        config: &crate::Config,
        time: f64,
        x: &[f64],
        held: Option<&Self>,
    ) -> crate::Result<Self> {
        let scale = config.noise_scale;
        let stop = config.noise_stop;
        let width = Self::width(fmax)?;
        // Match the transient horizon before converting to a counter or
        // replaying the OU history from cell zero.
        if !time.is_finite() || time < 0. || time * fmax > 5_000_000. {
            return Err(crate::error("invalid transient noise cell time"));
        }
        let index = Self::index_at(time, width);
        let held = held.filter(|cell| {
            cell.seed == seed
                && cell.fmax == fmax
                && cell.fmin() == config.noise_fmin
                && cell.scale != 0.
        });
        let band = config.noise_fmin.map(|low| {
            held.and_then(|cell| cell.band.clone())
                .unwrap_or_else(|| std::sync::Arc::new(FlickerBand::new(low, fmax)))
        });
        let poles = band.as_deref().map_or_else(|| &*POLE, |b| &b.poles);
        // Keep the ordinary cell projection and integration history for a
        // quiet reference without evaluating device PSDs or drawing noise.
        if scale == 0. {
            return Ok(Self {
                index,
                seed,
                draw_seed: seed,
                fmax,
                band,
                scale,
                current: vec![0.; x.len()].into(),
                banks: Default::default(),
                fitted: Default::default(),
                max_c2: 0.,
            });
        }
        let draw_seed = held
            .filter(|cell| cell.index == index)
            .map_or(seed, |cell| cell.draw_seed);
        let draw = white_draws(draw_seed, index);
        let mut laws = Vec::new();
        let flicker = if config.noise_flicker {
            Flicker::Collect(&mut laws)
        } else {
            Flicker::OmitModel
        };
        let sources = circuit.transient_device_noise(x, flicker)?;
        let mut current = vec![0.; x.len()];
        // One-sided PSD S gives Var[i] = S/(2*delta) = S*fmax.
        let amplitude = detmath::sqrt(fmax);
        let low = config
            .noise_fmin
            .unwrap_or_else(|| stop.map_or(0., f64::recip).max(fmax * 1e-9).min(fmax));
        let mut clock = ClockSources {
            band: (low, fmax),
            flicker: config.noise_flicker,
            laws,
            pairs: vec![],
            tables: vec![],
        };
        let max_c2 = circuit.scatter_white_noise(
            time,
            x,
            &sources,
            // Correlated drain/gate thermal noise also needs the clock.
            Some(&mut clock),
            &mut current,
            |source, psd| (detmath::sqrt(psd) * amplitude) * draw(source) * scale,
        )?;
        if held.is_some_and(|cell| {
            cell.banks.len() != clock.laws.len()
                || cell.fitted.len() != clock.tables.len()
                || !(cell.index..=cell.index + 1).contains(&index)
        }) {
            return Err(crate::error(
                "discontinuous transient flicker source history",
            ));
        }
        let mut add = |n: u32, value: f64| {
            if n != u32::MAX {
                let row = circuit.residual_row(crate::Node(n as usize));
                if row != crate::GROUND {
                    current[row.0] += value;
                }
            }
        };
        for (i, pair) in clock.pairs {
            let name = config.noise_names.get(i).map_or("OSDI", String::as_str);
            if std::f64::consts::TAU * fmax * pair.tau > 0.1 {
                return Err(unresolved(format!(
                    "TNOIMOD=2 instance {name} [{i}] tau={} s: lower fmax (2π fmax tau > 0.1)",
                    pair.tau
                )));
            }
            if held.is_none() {
                eprintln!("warning: TNOIMOD=2 instance {name} [{i}] tau={} s, centered gate difference accurate up to {} Hz",pair.tau,fmax/10.);
            }
            let stream = mix(draw_seed ^ 0x434f_5252_454c_4154 ^ mix(i as u64));
            let w = |k| normal(mix(stream ^ mix(k))) * amplitude * scale;
            let d = pair.drain_amplitude * w(index);
            let g = pair.gate_amplitude
                * (pair.tau / width)
                * (w(index + 1) - w(index.wrapping_sub(1)))
                * 0.5;
            add(pair.drain, d);
            add(pair.gate, g);
            add(pair.source, -d - g);
        }
        if !clock.tables.is_empty() && stop.is_none() && band.is_none() {
            return Err(crate::error(
                "fitting a 1/f or tabulated noise source requires noise_stop",
            ));
        }
        let mut fitted = Vec::with_capacity(clock.tables.len());
        let mut rows = Vec::new();
        for (i, (p, n, mut psd)) in clock.tables.into_iter().enumerate() {
            let mut bank = Bank::fit(low, fmax, &mut psd, &mut rows, poles)?;
            if let Some(cell) = held {
                bank.state = cell.fitted[i].state;
            }
            let stream = mix(mix(draw_seed ^ 0x5441_424c_455f_4f55) ^ mix(i as u64));
            let value = bank.sample(stream, index, held.map(|c| c.index), poles) * scale;
            fitted.push(bank);
            if p != n {
                add(p, value);
                add(n, -value);
            }
        }
        let laws = clock.laws;
        let mut banks = Vec::with_capacity(laws.len());
        let mut resistor_streams = circuit.ticer_flicker_streams();
        for (i, (p, n, law)) in laws.into_iter().enumerate() {
            if !law.pwr.is_finite() || law.pwr < 0. {
                return Err(unresolved("invalid transient flicker power"));
            }
            let mut bank = match held.map(|cell| &cell.banks[i]) {
                Some(b) if b.exp == law.exp => b.clone(),
                Some(b) => Bank {
                    state: b.state,
                    ..Bank::for_band(law.exp, fmax, band.as_deref())?
                },
                None => Bank::for_band(law.exp, fmax, band.as_deref())?,
            };
            // Separate namespace from white draws. Keep zero-power and
            // shorted descriptors in the stream order across bias changes.
            let source = resistor_streams.next().unwrap_or(i as u64);
            let stream = mix(mix(draw_seed ^ 0x464c_4943_4b45_5231) ^ mix(source));
            let value = bank.sample(stream, index, held.map(|cell| cell.index), poles)
                * detmath::sqrt(law.pwr)
                * scale;
            banks.push(bank);
            let (p, n) = (circuit.residual_row(p), circuit.residual_row(n));
            if p != n {
                if p != crate::GROUND {
                    current[p.0] += value;
                }
                if n != crate::GROUND {
                    current[n.0] -= value;
                }
            }
        }
        if current.iter().any(|value| !value.is_finite()) {
            return Err(crate::error("nonfinite held transient noise current"));
        }
        Ok(Self {
            index,
            seed,
            draw_seed,
            fmax,
            band,
            scale,
            current: current.into(),
            banks: banks.into(),
            fitted: fitted.into(),
            max_c2,
        })
    }

    pub fn clock_end(&self) -> f64 {
        (self.index + 1) as f64 * (0.5 / self.fmax)
    }

    pub fn end_at(&self, cap: f64) -> f64 {
        let delta = 0.5 / self.fmax;
        // Land on the actual circuit corner. The next freeze still
        // advances the counter exactly once, on the original grid.
        if Self::edge_index(cap, delta) == Some(self.index + 1) {
            cap
        } else {
            self.clock_end()
        }
    }
}

// The pole varies with bias, so project both branches at each orbit
// sample and apply the signed frequency response inside the fold.
use crate::detmath;
use crate::Complex64 as Z;
#[derive(Clone, Copy)]
pub(crate) struct PairGain(Z, Z, f64);

impl PairGain {
    pub fn new(
        pair: zams_osdi::DrainGate,
        weight: impl Fn(u32) -> crate::complex::ComplexSum,
    ) -> Self {
        let common = weight(pair.source);
        Self(
            weight(pair.drain).difference(common) * pair.drain_amplitude,
            weight(pair.gate).difference(common) * pair.gate_amplitude,
            pair.tau,
        )
    }

    pub fn at(self, hz: f64) -> Z {
        use std::f64::consts::TAU;
        let omega = TAU * hz;
        let x = if omega.is_finite() {
            omega * self.2
        } else {
            (hz * self.2) * TAU
        };
        // The normalized gate amplitude tends to ±1 even when ωτ overflows.
        let gain = if x.is_infinite() {
            x.signum()
        } else if x == 0. || self.1 == Z::default() {
            // With zero gate transfer only the sign matters, including -0.
            x
        } else {
            x / detmath::hypot(x, 1.)
        };
        self.0 + self.1 * Z::new(0., gain)
    }
}

#[test]
fn noise_fit_reuses_scratch_without_carrying_a_previous_spectrum() {
    let mut rows = Vec::new();
    let mut fit = |low, psd: &mut [f64]| Bank::fit(low, 16., psd, &mut rows, &POLE);
    let (a, s) = POLE[0];
    let input = [1., 10f64.sqrt(), 4.].map(|f| {
        let sin = (std::f64::consts::FRAC_PI_2 * f / 16.).sin();
        s * s / ((1. - a).powi(2) + 4. * a * sin * sin) / 16.
    });
    let mut first = input;
    let weights = fit(1., &mut first).unwrap().weights;
    assert!((weights[0] - 1.).abs() < 1e-10);
    assert!(fit(4., &mut [0.25]).is_ok());
    let mut again = input;
    let repeated = fit(1., &mut again).unwrap().weights;
    assert_eq!(repeated.map(f64::to_bits), weights.map(f64::to_bits));
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(fit(bad, &mut [0.]).is_err());
        assert!(fit(1., &mut [1., bad]).is_err());
    }
}

#[cfg(test)]
#[path = "noise_tests.rs"]
mod tests;
