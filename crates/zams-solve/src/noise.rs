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
mod tests {
    use super::*;
    use crate::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node, PowerLaw, Result};

    #[test]
    fn ranked_resistor_and_junction_noise_matches_branch_current_spectrum() -> Result<()> {
        use crate::{linear::Backend, CircuitBuilder, DiodeModel, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let branch = b.named_voltage("v1", a, GROUND, Source::Dc(0.025), Z::default())?;
        b.resistor(a, GROUND, 1000.);
        b.diode_model(
            a,
            GROUND,
            DiodeModel {
                isat: 1e-6,
                vt: 0.025,
                kf: 2e-15,
                af: 1.,
                ..Default::default()
            },
        )?;
        let c = b.build()?;
        let grid = [100., 1., 1., 10.];
        let rows =
            c.ranked_noise_sweep(&grid, (branch, GROUND), "v1", usize::MAX, 2, &Backend::Auto)?;
        let thermal = 4. * 1.380649e-23 * 300.15 / 1000.;
        let current = 1e-6 * 1_f64.exp_m1();
        let gain = 1e-3 + 1e-6 * 1_f64.exp() / 0.025;
        for (row, hz) in rows.iter().zip(grid) {
            let diode = (2. * 1.602176634e-19 + 2e-15 / hz) * current;
            assert_eq!(row.point.frequency_hz, hz);
            assert_eq!(row.contributors.len(), 2);
            for (name, power) in &row.contributors {
                let expected = match name.as_ref() {
                    "resistor[0]" => thermal,
                    "diode[0]" => diode,
                    _ => panic!("unexpected noise source {name}"),
                };
                assert!((power / expected - 1.).abs() < 1e-12);
            }
            assert_eq!(
                row.point.output_psd,
                row.contributors.iter().map(|c| c.1).sum::<f64>()
            );
            assert!((row.point.input_psd * gain * gain / (thermal + diode) - 1.).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn integrated_resistor_noise_uses_temp_independently_of_tnom() -> Result<()> {
        use crate::{linear::Backend, GROUND};
        for temp in [0., 77.] {
            let c = crate::parse_netlist(&format!(
                ".temp {temp}\n.option tnom=42\nI1 0 a 0\nR1 a 0 1000"
            ))?;
            let rows = c.noise_sweep(
                &[10., 100., 1000.],
                (c.node("a").unwrap(), GROUND),
                "i1",
                &Backend::Auto,
            )?;
            let power: f64 = rows
                .windows(2)
                .map(|p| {
                    0.5 * (p[1].frequency_hz - p[0].frequency_hz)
                        * (p[0].output_psd + p[1].output_psd)
                })
                .sum();
            let expected = 4. * 1.380649e-23 * (temp + 273.15) * 1000. * 990.;
            assert!(
                (power / expected - 1.).abs() < 1e-12,
                "{temp}: {power:e} vs {expected:e}"
            );
        }
        Ok(())
    }

    #[test]
    fn balanced_bridge_rejects_input_referral_at_a_transfer_null() -> Result<()> {
        use crate::linear::Backend;
        // Equal voltage dividers reject the common input. Their independent
        // thermal currents still contribute to the differential output.
        let c = crate::parse_netlist(
            "Vin in 0 0\nR1 in a 1k\nR2 a 0 1k\nR3 in b 1k\nR4 b 0 1k\nIt a b 0",
        )?;
        let output = (c.node("a").unwrap(), c.node("b").unwrap());
        let row = c.noise_sweep(&[1.], output, "it", &Backend::Sparse)?[0];
        let expected = 4. * 1.380649e-23 * 300.15 * 1000.;
        assert!((row.output_psd / expected - 1.).abs() < 1e-13);
        let err = c
            .noise_sweep(&[1.], output, "vin", &Backend::Sparse)
            .unwrap_err();
        assert!(err.to_string().contains("zero or non-finite gain"), "{err}");
        Ok(())
    }

    #[test]
    fn audit_correlated_noise_extreme_frequencies() {
        let gate = Z::new(3., 0.);
        let drain = Z::new(2., 0.);
        for (hz, tau, expected) in [
            (1e300, 1e10, 3.),
            (1e308, 0., 0.),
            (
                1e308,
                1e-308,
                3. * std::f64::consts::TAU / std::f64::consts::TAU.hypot(1.),
            ),
        ] {
            let value = PairGain(drain, gate, tau).at(hz);
            assert_eq!(value.re, 2.);
            assert!((value.im - expected).abs() < 1e-14);
        }
    }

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
        for t in [-1., f64::NAN, f64::MAX] {
            assert!(NoiseCell::freeze(&c, 173, 1., 1., t, &[1.], None).is_err());
        }
        Ok(())
    }

    #[test]
    fn adjacent_clock_times_land_on_the_same_new_cell() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        let v = b.node("v");
        b.resistor(v, crate::GROUND, 1000.);
        let c = b.build()?;
        let fmax = 10e6;
        let delta = NoiseCell::width(fmax)?;
        let freeze =
            |t, held: Option<&NoiseCell>| NoiseCell::freeze(&c, 173, fmax, 1., t, &[0.], held);
        for i in [1, 3, 1024, 9_999_999] {
            let edge = i as f64 * delta;
            // Just outside the snap tolerance, the two sides must stay distinct.
            let before = f64::from_bits(edge.to_bits() - 16);
            let after = f64::from_bits(edge.to_bits() + 16);
            assert_eq!(NoiseCell::edge_index(before, delta), None);
            assert_eq!(NoiseCell::edge_index(after, delta), None);
            let parent = freeze(before, None)?;
            assert_eq!(parent.index, i - 1);
            assert_eq!(parent.end_at(after), edge);
            let expected = freeze(after, None)?;
            assert_eq!(expected.index, i);
            assert_ne!(parent.current, expected.current);
            for t in [edge.next_down(), edge, edge.next_up()] {
                assert_eq!(NoiseCell::edge_index(t, delta), Some(i));
                assert_eq!(parent.end_at(t).to_bits(), t.to_bits());
                let next = freeze(t, Some(&parent))?;
                assert_eq!(next.index, i);
                assert_eq!(next.current[0].to_bits(), expected.current[0].to_bits());
                assert_eq!(next.end_at(t), (i + 1) as f64 * delta);
            }
        }
        Ok(())
    }

    #[test]
    fn held_white_and_flicker_draws_survive_retries_and_branching() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        let white = b.node("white");
        let pink = b.node("pink");
        b.resistor(white, crate::GROUND, 1000.);
        b.capacitor(pink, crate::GROUND, 1.);
        b.device(Box::new(Flicker(pink)));
        let c = b.build()?;
        let freeze = |seed, t, held: Option<&NoiseCell>| {
            NoiseCell::freeze(&c, seed, 0.5, 1., t, &[0., 1.], held)
        };
        let same_draw = |a: &NoiseCell, b: &NoiseCell| {
            assert_eq!((a.index, a.draw_seed), (b.index, b.draw_seed));
            for node in [white, pink] {
                assert_ne!(a.current[node.0], 0.);
                assert_eq!(a.current[node.0].to_bits(), b.current[node.0].to_bits());
            }
            assert_eq!(
                a.banks[0].state.map(f64::to_bits),
                b.banks[0].state.map(f64::to_bits)
            );
        };
        let accepted = freeze(173, 7., None)?;
        let expected = freeze(173, 8., None)?;
        // Discard a speculative advance and retry from the accepted state.
        same_draw(&freeze(173, 8., Some(&accepted))?, &expected);
        for t in [7.75, 7.5, 7.125] {
            let retry = freeze(173, t, Some(&accepted))?;
            same_draw(&retry, &accepted);
            same_draw(&freeze(173, 8., Some(&retry))?, &expected);
        }
        // A branch inherits the parent's draw until the next clock edge.
        let branch = NoiseCell {
            seed: 19,
            ..accepted.clone()
        };
        let held = freeze(19, 7.5, Some(&branch))?;
        same_draw(&held, &accepted);
        let next = freeze(19, 8., Some(&held))?;
        assert_eq!(next.draw_seed, 19);
        assert_ne!(next.current[white.0], expected.current[white.0]);
        assert_ne!(next.current[pink.0], expected.current[pink.0]);
        Ok(())
    }

    #[test]
    fn zero_gain_keeps_the_clock_and_skips_source_evaluation() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        let v = b.node("v");
        b.resistor(v, crate::GROUND, 1000.);
        b.device(Box::new(Flicker(v)));
        let c = b.build()?;
        let freeze = |t, bias, gain, held: Option<&NoiseCell>| {
            NoiseCell::freeze(&c, 173, 0.5, gain, t, &[bias], held)
        };
        let active = freeze(2., 1., 1., None)?;
        assert_ne!(active.current[0], 0.);
        let quiet = freeze(3., 1., 0., Some(&active))?;
        let resumed = freeze(4., 1., 1., Some(&quiet))?;
        assert_eq!(resumed.current, freeze(4., 1., 1., None)?.current);
        // Squaring this finite bias would give an invalid flicker PSD.
        assert!(freeze(3., f64::MAX, 1., Some(&active)).is_err());
        for (t, bias) in [(2.5, 1.), (3., f64::MAX)] {
            let quiet = freeze(t, bias, 0., Some(&active))?;
            assert_eq!(quiet.index, t as u64);
            assert_eq!(quiet.end_at(10.), t.floor() + 1.);
            assert_eq!(quiet.current[0].to_bits(), 0);
            assert_eq!(quiet.max_c2, 0.);
            assert!(quiet.banks.is_empty());
        }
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
    fn bridge_is_exactly_additive() {
        for seed in 0..1024 {
            let u = |k| (mix(seed ^ k) >> 11) as f64 / (1_u64 << 53) as f64;
            let a = u(1) * 2f64.powi((seed % 80) as i32 - 60);
            let b = a + u(2) * FIRST_BLOCK;
            let dw = |x, y| wiener(seed, 19, x, y);
            let cut = a + u(3) * (b - a);
            assert_eq!(dw(a, b), dw(a, cut) + dw(cut, b));
            let mut last = a;
            let mut sum = 0;
            for k in 1..=10 {
                let t = if k == 10 {
                    b
                } else {
                    a + (b - a) * k as f64 / 10.
                };
                sum += dw(last, t);
                last = t;
            }
            assert_eq!(sum, dw(a, b));
        }
    }

    #[test]
    fn retries_partition_the_original_draw() {
        for seed in 0..20 {
            let dw = |a, b| sqrt_seconds(wiener(seed, 19, a, b));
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
