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

// Given the parent increment, its left half is N(parent/2, width/4).
// Descend to the exact binary endpoint. Right halves reuse the parent's remainder.
fn prefix(mut key: u64, mut width: f64, mut increment: f64, mut offset: f64) -> f64 {
    let mut sum = 0.;
    while offset > 0. && offset < width {
        let left = 0.5 * (increment + width.sqrt() * normal(key));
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

pub(crate) fn wiener(seed: u64, source: u64, mut start: f64, end: f64) -> f64 {
    let stream = mix(seed ^ mix(source.wrapping_add(0x9e37_79b9_7f4a_7c15)));
    let mut sum = 0.;
    while start < end {
        let (base, width) = if start < FIRST_BLOCK {
            (0., FIRST_BLOCK)
        } else {
            let base = f64::from_bits(start.to_bits() & (0x7ff << 52));
            (base, base)
        };
        let stop = end.min(base + width);
        let key = mix(stream ^ mix(base.to_bits()));
        let whole = width.sqrt() * normal(key);
        let bridge = mix(key ^ 0x44cb_d12e_f462_b913);
        sum +=
            prefix(bridge, width, whole, stop - base) - prefix(bridge, width, whole, start - base);
        start = stop;
    }
    sum
}

// Two corners per decade, down to 1e-9 fmax (well below the lowest
// resolvable frequency even at the ten-million-cell horizon).
const POLES: usize = 19;
const LOG_STEP: f64 = std::f64::consts::LN_10 / 2.;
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
    weights: [f64; POLES],
    exp: f64,
}

impl Bank {
    fn new(exp: f64, fmax: f64) -> crate::Result<Self> {
        NoiseCell::width(fmax)?;
        if !(0.0..2.0).contains(&exp) {
            return Err(crate::error("transient flicker requires 0 <= exponent < 2"));
        }
        // A unit OU at corner c has one-sided density 2c / (pi (c²+f²)).
        // Integrating with variance sin(pi e/2) c^(1-e) d ln c gives f^-e.
        // Sum the omitted slow tail geometrically into the slowest pole.
        let mut weights = [0.; POLES];
        if exp == 0. {
            weights[0] = fmax.sqrt();
            return Ok(Self {
                state: [0.; POLES],
                weights,
                exp,
            });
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
            weights[j] = gain * v.sqrt();
        }
        Ok(Self {
            state: [0.; POLES],
            weights,
            exp,
        })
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

    pub fn freeze(
        circuit: &crate::Circuit,
        seed: u64,
        fmax: f64,
        scale: f64,
        time: f64,
        x: &[f64],
        held: Option<&Self>,
    ) -> crate::Result<Self> {
        let index = Self::index_at(time, Self::width(fmax)?);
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
                max_c2: 0.,
            });
        }
        let held = held.filter(|cell| cell.seed == seed && cell.fmax == fmax);
        let draw_seed = held
            .filter(|cell| cell.index == index)
            .map_or(seed, |cell| cell.draw_seed);
        let key = mix(draw_seed ^ mix(index));
        let mut laws = Vec::new();
        let sources = circuit.transient_device_noise(x, Some(&mut laws))?;
        let mut current = vec![0.; x.len()];
        // One-sided PSD S gives Var[i] = S/(2*delta) = S*fmax.
        let amplitude = fmax.sqrt();
        let max_c2 = circuit.scatter_white_noise(
            time,
            x,
            &sources,
            Some(&mut laws),
            &mut current,
            |source, psd| (psd.sqrt() * amplitude) * normal(mix(key ^ mix(source))) * scale,
        )?;
        if held.is_some_and(|cell| {
            cell.banks.len() != laws.len() || !(cell.index..=cell.index + 1).contains(&index)
        }) {
            return Err(crate::error(
                "discontinuous transient flicker source history",
            ));
        }
        let mut banks = Vec::with_capacity(laws.len());
        for (i, (p, n, law)) in laws.into_iter().enumerate() {
            if !law.pwr.is_finite() || law.pwr < 0. {
                return Err(crate::error("invalid transient flicker power"));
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
            max_c2,
        })
    }

    pub fn end_at(&self, cap: f64) -> f64 {
        let delta = 0.5 / self.fmax;
        // Land on the actual circuit corner. The next freeze still
        // advances the counter exactly once, on the original grid.
        if Self::edge_index(cap, delta) == Some(self.index + 1) {
            cap
        } else {
            (self.index + 1) as f64 * delta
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
        let x = std::f64::consts::TAU * hz * self.2;
        self.0 + self.1 * Z::new(0., x / x.hypot(1.))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node, PowerLaw, Result};
    struct Flicker(Node);
    impl DeviceEval for Flicker {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.0)
        }
        fn noise_capability(&self) -> crate::NoiseCapability {
            crate::NoiseCapability::Colored
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn evaluate(&self, _: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.clear(1);
            Default::default()
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(vec![])
        }
        fn flicker_noise_sources(&self, bias: &[f64]) -> Result<Vec<(Node, Node, PowerLaw)>> {
            Ok(vec![(
                self.0,
                crate::GROUND,
                PowerLaw {
                    pwr: bias[0].powi(2),
                    exp: 1.2,
                },
            )])
        }
    }

    #[test]
    fn flicker_density_checks_frequency_before_zero_power() -> Result<()> {
        let law = PowerLaw { pwr: 0., exp: 1. };
        for hz in [0., -0.5, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                law.density(hz),
                Err(crate::api::AmsError::ProtocolViolation(msg)) if msg.contains("singular")
            ));
        }
        assert_eq!(law.density(0.25)?, 0.);
        // f² underflows, but the scaled density is still representable.
        let tiny = PowerLaw {
            pwr: 1e-300,
            exp: 2.,
        };
        assert!((tiny.density(1e-200)? / 1e100 - 1.).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn flicker_clock_requires_a_representable_cell_width() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        let v = b.node("v");
        b.capacitor(v, crate::GROUND, 1.);
        b.device(Box::new(Flicker(v)));
        let c = b.build()?;
        let freeze = |hz| NoiseCell::freeze(&c, 173, hz, 1., 2., &[1.], None);
        for hz in [0., -0.25, f64::from_bits(1), f64::NAN, f64::INFINITY] {
            assert!(matches!(
                freeze(hz),
                Err(crate::api::AmsError::ProtocolViolation(msg)) if msg.contains("noise_fmax")
            ));
            assert!(Bank::new(1.2, hz).is_err());
        }
        let cell = freeze(0.25)?;
        assert_eq!(cell.index, 1);
        assert!(cell.current[0].is_finite());
        Ok(())
    }

    #[test]
    fn flicker_refreeze_keeps_history_through_zero_power_and_gain_changes() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        let v = b.node("v");
        b.capacitor(v, crate::GROUND, 1.);
        b.device(Box::new(Flicker(v)));
        let c = b.build()?;
        let freeze = |t, bias, gain, held: Option<&NoiseCell>| {
            NoiseCell::freeze(&c, 173, 0.5, gain, t, &[bias], held)
        };
        let mut cell = freeze(0., 0., 1., None)?;
        for i in 1..20 {
            cell = freeze(i as f64, 0., 1., Some(&cell))?;
            assert_eq!(cell.current[0], 0.);
        }
        let on = freeze(19.25, 1., 1., Some(&cell))?;
        let rebias = freeze(19.5, 2., 2., Some(&on))?;
        assert_ne!(on.current[0], 0.);
        assert_eq!(rebias.current[0], 4. * on.current[0]);
        assert_eq!(rebias.current, freeze(19.5, 2., 2., None)?.current);
        Ok(())
    }

    #[test]
    fn flicker_welch_four_decades() -> crate::Result<()> {
        use crate::{CircuitBuilder, Complex64, GROUND};
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        b.capacitor(v, GROUND, 1.);
        b.device(Box::new(Flicker(v)));
        let c = b.build()?;
        // One Hz bins, 50% overlap, periodic Hann (mean square 3/8).
        const N: usize = 1 << 17;
        const WINDOWS: usize = 96;
        let fs = N as f64;
        let window: Vec<_> = (0..N)
            .map(|i| 0.5 - 0.5 * (std::f64::consts::TAU * i as f64 / fs).cos())
            .collect();
        let mut data = vec![0.; N];
        let mut psd = vec![0.; 30000];
        let mut cell = None;
        let mut index = 0;
        for m in 0..WINDOWS {
            data.rotate_left(N / 2);
            for x in &mut data[if m == 0 { 0 } else { N / 2 }..] {
                let next = NoiseCell::freeze(
                    &c,
                    173,
                    fs / 2.,
                    1.,
                    index as f64 / fs,
                    &[1.],
                    cell.as_ref(),
                )?;
                *x = next.current[v.0];
                cell = Some(next);
                index += 1;
            }
            let mut bins: Vec<_> = data
                .iter()
                .zip(&window)
                .map(|(x, w)| Complex64::new(x * w, 0.))
                .collect();
            crate::circuit::fft(&mut bins, false);
            for (p, z) in psd.iter_mut().zip(bins) {
                *p += 2. * z.norm2() / (0.375 * WINDOWS as f64);
            }
        }
        // Average measured/analytic power in half-decade bands.
        for pair in [3, 10, 30, 95, 300, 949, 3000, 9487, 30000].windows(2) {
            let (lo, hi) = (pair[0], pair[1]);
            let ratio =
                (lo..hi).map(|k| psd[k] * (k as f64).powf(1.2)).sum::<f64>() / (hi - lo) as f64;
            let db = 10. * ratio.log10();
            eprintln!("{lo}..{hi} Hz {db:.4} dB");
            assert!(db.abs() <= 0.5);
        }
        Ok(())
    }

    #[test]
    fn unit_gain_keeps_canonical_resistor_and_diode_draws_bit_exact() -> crate::Result<()> {
        use crate::{CircuitBuilder, Config, GROUND};
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        b.diode(v, GROUND, 1e-6, 0.025);
        b.resistor(v, GROUND, 1024.);
        let circuit = b.build()?;
        let bias = [0.025];
        let thermal = crate::device::thermal_noise(300.15, 1024.);
        let shot = circuit.diode_white_noise(0, &bias).next().unwrap().2;
        assert!(shot > 0.);
        let fmax = 512.;
        for index in 0..8 {
            let key = mix(173 ^ mix(index));
            let draw =
                |stream, psd: f64| (psd.sqrt() * f64::sqrt(fmax)) * normal(mix(key ^ mix(stream)));
            let expected = draw(0, thermal) + draw(2, shot);
            let time = index as f64 * (0.5 / fmax);
            for scale in [Config::default().noise_scale, 2.] {
                let cell = NoiseCell::freeze(&circuit, 173, fmax, scale, time, &bias, None)?;
                assert_eq!(cell.current[v.0].to_bits(), (scale * expected).to_bits());
            }
        }
        Ok(())
    }

    #[test]
    fn retries_partition_the_original_draw() {
        for seed in 0..20 {
            let dw = |a, b| wiener(seed, 19, a, b);
            for (lo, hi) in [(0., FIRST_BLOCK), (3.25e-10, 24.1e-9), (0., 1.1e-15)] {
                for frac in [0.25, 0.5, 0.77] {
                    let cut = lo + frac * (hi - lo);
                    let (a, b, parent) = (dw(lo, cut), dw(cut, hi), dw(lo, hi));
                    assert!((a + b - parent).abs() <= 1e-13 * (hi - lo).sqrt());
                    assert_eq!(a.to_bits(), dw(lo, cut).to_bits());
                }
            }
        }
    }
}
