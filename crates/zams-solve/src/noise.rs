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
    (-2. * uniform(0).ln()).sqrt() * (std::f64::consts::TAU * uniform(0x49a7_7bd3_4910_c863)).cos()
}

// Exact integer charges until the injection boundary. The 48-bit time
// bound leaves headroom for the bounded Box-Muller draw and octave sum.
const UNITS: f64 = (1_u128 << 96) as f64;

pub(crate) fn sqrt_seconds(units: i128) -> f64 {
    units as f64 / UNITS
}

// Given the parent increment, its left half is N(parent/2, width/4).
// Descend to the exact binary endpoint. Right halves reuse the parent's remainder.
fn prefix(mut key: u64, mut width: f64, mut increment: i128, mut offset: f64) -> i128 {
    let mut sum = 0;
    while offset > 0. && offset < width {
        let z = (0.5 * UNITS * width.sqrt() * normal(key)).round() as i128;
        let left = (increment >> 1) + z;
        width *= 0.5;
        if offset <= width {
            increment = left;
            key = mix(key.wrapping_add(1));
        } else {
            sum += left;
            increment -= left;
            offset -= width;
            key = mix(key.wrapping_add(2));
        }
    }
    if offset == 0. {
        sum
    } else {
        sum + increment
    }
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
        let whole = (UNITS * width.sqrt() * normal(key)).round() as i128;
        let bridge = mix(key ^ 0x44cb_d12e_f462_b913);
        let at = |t| prefix(bridge, width, whole, t - base);
        sum += at(stop) - at(start);
        start = stop;
    }
    sum
}

// Two corners per decade, down to 1e-9 fmax (well below the lowest
// resolvable frequency even at the ten-million-cell horizon).
pub(crate) const POLES: usize = 19;
pub(crate) const LOG_STEP: f64 = std::f64::consts::LN_10 / 2.;
static POLE: std::sync::LazyLock<[(f64, f64); POLES]> = std::sync::LazyLock::new(|| {
    std::array::from_fn(|j| {
        let r = (-LOG_STEP * j as f64).exp();
        let dt = std::f64::consts::PI * r; // 2 pi fc / (2 fmax)
        ((-dt).exp(), (-(-2. * dt).exp_m1()).sqrt())
    })
});

#[derive(Clone, Debug)]
pub(crate) struct Bank {
    state: [f64; POLES],
    pub(crate) weights: [f64; POLES],
    exp: f64,
}

impl Bank {
    pub(crate) fn new(exp: f64, fmax: f64) -> crate::Result<Self> {
        NoiseCell::width(fmax)?;
        if !(0.0..2.0).contains(&exp) {
            return Err(crate::error("transient flicker requires 0 <= exponent < 2"));
        }
        // A unit OU at corner c has one-sided density 2c / (pi (c²+f²)).
        // Integrating with variance sin(pi e/2) c^(1-e) d ln c gives f^-e.
        // Sum the omitted slow tail geometrically into the slowest pole.
        let mut bank = Self {
            state: [0.; POLES],
            weights: [0.; POLES],
            exp,
        };
        if exp == 0. {
            bank.weights[0] = fmax.sqrt();
            return Ok(bank);
        }
        let gain = fmax.powf(0.5 * (1. - exp));
        let variance = LOG_STEP * (std::f64::consts::FRAC_PI_2 * exp.min(2. - exp)).sin();
        let ratio = (LOG_STEP * (exp - 1.)).exp();
        let mut remaining = 2_f64.powf(exp);
        for j in (0..POLES).rev() {
            let (a, sigma) = POLE[j];
            let mut v = variance * ratio.powi(j as i32);
            if j == POLES - 1 {
                v /= -((exp - 2.) * LOG_STEP).exp_m1();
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
            bank.weights[j] = gain * v.sqrt();
        }
        Ok(bank)
    }

    fn sample(&mut self, stream: u64, index: u64, previous: Option<u64>) -> f64 {
        // Stationary initial conditions. A normal freeze advances once,
        // a same-cell jump never does. Rebuild from counters only if the
        // public configuration was changed partway through a transient.
        for k in previous.map_or(0, |i| i + 1)..=index {
            let key = mix(stream ^ mix(k));
            for (j, x) in self.state.iter_mut().enumerate() {
                let z = normal(mix(key ^ mix(j as u64)));
                let (a, sigma) = POLE[j];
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
    ) -> crate::Result<std::sync::Arc<[Self]>> {
        let count = r.count(8 * (1 + POLES))?;
        if count == 0 {
            return Err(crate::disk_io::invalid());
        }
        (0..count)
            .map(|_| {
                let mut bank = Self::new(r.finite()?, fmax)?;
                for x in &mut bank.state {
                    *x = r.finite()?;
                }
                Ok(bank)
            })
            .collect()
    }
}

pub(crate) struct ClockSources {
    pub band: (f64, f64),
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
    fn fit(low: f64, high: f64, psd: &[f64]) -> crate::Result<Self> {
        let mut bank = Self::new(1., high)?;
        bank.weights.fill(0.);
        if psd.iter().all(|&p| p == 0.) {
            return Ok(bank);
        }
        if psd.contains(&0.) || low > high / 4. {
            return Err(unresolved("no passive fit over transient noise band"));
        }
        let mut residual = vec![1.; psd.len()];
        let mut f = low;
        let rows: Vec<[f64; POLES]> = psd
            .iter()
            .map(|&p| {
                let sin = (std::f64::consts::FRAC_PI_2 * f / high).sin();
                f = (f * 10f64.sqrt()).min(high / 4.);
                std::array::from_fn(|j| {
                    let (a, s) = POLE[j];
                    s * s / ((1. - a).powi(2) + 4. * a * sin * sin) / high / p
                })
            })
            .collect();
        for _ in 0..256 {
            for j in 0..POLES {
                let mut dot = 0.;
                let mut norm = 0.;
                for (r, row) in residual.iter().zip(&rows) {
                    dot += r * row[j];
                    norm += row[j] * row[j];
                }
                let delta = (dot / norm).max(-bank.weights[j]);
                bank.weights[j] += delta;
                for (r, row) in residual.iter_mut().zip(&rows) {
                    *r -= delta * row[j];
                }
            }
            if residual.iter().all(|r| (1. - r).log10().abs() <= 0.05) {
                for w in &mut bank.weights {
                    *w = w.sqrt();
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
    pub scale: f64,
    pub current: std::sync::Arc<[f64]>,
    pub max_c2: f64,
    pub banks: std::sync::Arc<[Bank]>,
    pub fitted: std::sync::Arc<[Bank]>,
}

impl NoiseCell {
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
        Self::freeze_band(circuit, seed, (fmax, None, &[]), scale, time, x, held)
    }

    pub fn freeze_band(
        circuit: &crate::Circuit,
        seed: u64,
        (fmax, stop, names): (f64, Option<f64>, &[String]),
        scale: f64,
        time: f64,
        x: &[f64],
        held: Option<&Self>,
    ) -> crate::Result<Self> {
        let width = Self::width(fmax)?;
        // Match the transient horizon before converting to a counter or
        // replaying the OU history from cell zero.
        if !time.is_finite() || time < 0. || time * fmax > 5_000_000. {
            return Err(crate::error("invalid transient noise cell time"));
        }
        let index = Self::index_at(time, width);
        // Keep the ordinary cell projection and integration history for a
        // quiet reference without evaluating device PSDs or drawing noise.
        if scale == 0. {
            return Ok(Self {
                index,
                seed,
                draw_seed: seed,
                fmax,
                scale,
                current: vec![0.; x.len()].into(),
                banks: Default::default(),
                fitted: Default::default(),
                max_c2: 0.,
            });
        }
        // A quiet clock did not evaluate any descriptors. Reconstruct the
        // bank from its counters when noise is enabled again.
        let held = held.filter(|cell| cell.seed == seed && cell.fmax == fmax && cell.scale != 0.);
        let draw_seed = held
            .filter(|cell| cell.index == index)
            .map_or(seed, |cell| cell.draw_seed);
        let key = mix(draw_seed ^ mix(index));
        let mut laws = Vec::new();
        let sources = circuit.transient_device_noise(x, Some(&mut laws))?;
        let mut current = vec![0.; x.len()];
        // One-sided PSD S gives Var[i] = S/(2*delta) = S*fmax.
        let amplitude = fmax.sqrt();
        let low = stop.map_or(0., f64::recip).max(fmax * 1e-9).min(fmax);
        let mut clock = ClockSources {
            band: (low, fmax),
            laws,
            pairs: vec![],
            tables: vec![],
        };
        let max_c2 = circuit.scatter_white_noise(
            time,
            x,
            &sources,
            Some(&mut clock),
            &mut current,
            |source, psd| (psd.sqrt() * amplitude) * normal(mix(key ^ mix(source))) * scale,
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
            let name = names.get(i).map_or("OSDI", String::as_str);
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
        if !clock.tables.is_empty() && stop.is_none() {
            return Err(crate::error(
                "fitting a 1/f or tabulated noise source requires noise_stop",
            ));
        }
        let mut fitted = Vec::new();
        for (i, (p, n, psd)) in clock.tables.into_iter().enumerate() {
            let mut bank = Bank::fit(low, fmax, &psd)?;
            if let Some(cell) = held {
                bank.state = cell.fitted[i].state;
            }
            let stream = mix(mix(draw_seed ^ 0x5441_424c_455f_4f55) ^ mix(i as u64));
            let value = bank.sample(stream, index, held.map(|c| c.index)) * scale;
            fitted.push(bank);
            if p != n {
                add(p, value);
                add(n, -value);
            }
        }
        let laws = clock.laws;
        let mut banks = Vec::with_capacity(laws.len());
        for (i, (p, n, law)) in laws.into_iter().enumerate() {
            if !law.pwr.is_finite() || law.pwr < 0. {
                return Err(unresolved("invalid transient flicker power"));
            }
            let mut bank = match held.map(|cell| &cell.banks[i]) {
                Some(b) if b.exp == law.exp => b.clone(),
                Some(b) => Bank {
                    state: b.state,
                    ..Bank::new(law.exp, fmax)?
                },
                None => Bank::new(law.exp, fmax)?,
            };
            // Separate namespace from white draws. Keep zero-power and
            // shorted descriptors in the stream order across bias changes.
            let stream = mix(mix(draw_seed ^ 0x464c_4943_4b45_5231) ^ mix(i as u64));
            let value =
                bank.sample(stream, index, held.map(|cell| cell.index)) * law.pwr.sqrt() * scale;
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
        } else {
            x / x.hypot(1.)
        };
        self.0 + self.1 * Z::new(0., gain)
    }
}

#[cfg(test)]
#[path = "noise_tests.rs"]
mod tests;
