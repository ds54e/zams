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
                0.5 * (p[1].frequency_hz - p[0].frequency_hz) * (p[0].output_psd + p[1].output_psd)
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
    let c =
        crate::parse_netlist("Vin in 0 0\nR1 in a 1k\nR2 a 0 1k\nR3 in b 1k\nR4 b 0 1k\nIt a b 0")?;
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
fn flicker_density_handles_scaled_phasors_outside_binary64_range() -> Result<()> {
    use crate::device::NoiseDensity;
    // Neither squared magnitude nor frequency squared fits in a binary64.
    for hz in [f64::from_bits(1), f64::MIN_POSITIVE, f64::MAX] {
        let power = Z::new(hz, hz).power();
        assert!((power.density(hz, 2.)? - 2.).abs() <= 4. * f64::EPSILON);
    }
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
    let freeze = |t, held: Option<&NoiseCell>| NoiseCell::freeze(&c, 173, fmax, 1., t, &[0.], held);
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
        let ratio = (lo..hi).map(|k| psd[k] * (k as f64).powf(1.2)).sum::<f64>() / (hi - lo) as f64;
        let db = 10. * ratio.log10();
        eprintln!("{lo}..{hi} Hz {db:.4} dB");
        assert!(db.abs() <= 0.5);
    }
    Ok(())
}

#[test]
fn first_white_cell_distinguishes_seed_and_resistor_stream() {
    // Resistors use even stream IDs. Test the formerly constant diagonal
    // against a standard normal, and the symmetry across it separately.
    let mut sum = 0.;
    let mut power = 0.;
    for i in 0..4096 {
        let seed = 2 * i;
        let draw = white_draws(seed, 0);
        let z = draw(seed);
        sum += z;
        power += z * z;
        assert_ne!(draw(seed + 2), white_draws(seed + 2, 0)(seed));
    }
    assert!((sum / 4096.).abs() < 0.1);
    assert!((power / 4096. - 1.).abs() < 0.1);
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
        let key = mix(mix(173 + 0x9e37_79b9_7f4a_7c15).wrapping_add(index));
        let draw = |stream, psd: f64| {
            (psd.sqrt() * f64::sqrt(fmax)) * normal(mix(key.wrapping_add(stream)))
        };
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

fn sampled_psd(band: &FlickerBand, bank: &Bank, f: f64) -> f64 {
    let s = (std::f64::consts::FRAC_PI_2 * f / band.high).sin();
    bank.weights
        .iter()
        .zip(band.poles)
        .map(|(w, (a, sigma))| {
            (w * sigma).powi(2) / ((1. - a).powi(2) + 4. * a * s * s) / band.high
        })
        .sum()
}

#[test]
fn noise_fmin_power_law_spectrum_and_variance() -> Result<()> {
    let (low, high) = (1e3, 1e8);
    let band = FlickerBand::new(low, high);
    for exp in [0.6, 0.8, 1., 1.2, 1.7] {
        let bank = Bank::for_band(exp, high, Some(&band))?;
        let p = 1. - exp;
        let expected = if exp == 1. {
            (high / low).ln()
        } else {
            (high.powf(p) - low.powf(p)) / p
        };
        let variance = bank.weights.iter().map(|w| w * w).sum::<f64>();
        assert!((variance / expected - 1.).abs() < 1e-14, "exp={exp}");

        // Check the sampled spectrum between fit points. Stay farther
        // from the roll-offs for the unchanged pink quadrature.
        let (start, end, tolerance) = if exp == 1. {
            (1e5, 4e6, 0.007)
        } else {
            (10. * low, high / 4., 0.0025)
        };
        let grid = (0..=256).map(|i| start * (end / start).powf(i as f64 / 256.));
        for f in grid.chain([1e6, 2e6, 4e6]) {
            let error = sampled_psd(&band, &bank, f) * f.powf(exp) - 1.;
            assert!(error.abs() < tolerance, "exp={exp} f={f} error={error}");
        }

        // The continuous Lorentzians omit aliases from above Nyquist.
        // At 1 MHz these contribute up to 3% for the shallowest slope.
        let f = 1e6;
        let continuous = bank
            .weights
            .iter()
            .enumerate()
            .map(|(j, w)| {
                let c = high * (-band.step * j as f64).exp();
                w * w * 2. * c / (std::f64::consts::PI * (c * c + f * f))
            })
            .sum::<f64>();
        let error = continuous * f.powf(exp) - 1.;
        assert!(error.abs() < 0.03, "exp={exp} continuous error={error}");
    }
    Ok(())
}

#[test]
fn noise_fmin_preserves_white_power_law_samples() -> Result<()> {
    let high = 1e8;
    let band = FlickerBand::new(1e7, high);
    let mut white = Bank::new(0., high)?;
    let mut clocked = Bank::for_band(0., high, Some(&band))?;
    assert_eq!(clocked.weights, white.weights);
    for i in 0..64_u64 {
        let prev = i.checked_sub(1);
        assert_eq!(
            clocked.sample(173, i, prev, &band.poles).to_bits(),
            white.sample(173, i, prev, &POLE).to_bits()
        );
    }
    Ok(())
}

#[test]
fn noise_fmin_pink_power_and_spectrum() -> crate::Result<()> {
    let high = 1e8;
    let kf = 2.5e-19;
    let mut variances = Vec::new();
    for low in [1e3, 1e4] {
        let band = FlickerBand::new(low, high);
        let bank = Bank::for_band(1., high, Some(&band))?;
        let mut pink = [band.step.sqrt(); POLES];
        pink[0] = (0.5 * band.step).sqrt();
        pink[POLES - 1] = pink[0];
        assert_eq!(bank.weights, pink);
        let (a, _) = band.poles[POLES - 1];
        assert_eq!(a, (-std::f64::consts::PI * (low / high)).exp());
        // Exact sampled one-sided OU spectra. Test well inside the band,
        // away from corner roll-off and the Nyquist aliases.
        for f in [1e6, 2e6, 4e6] {
            let psd = kf * sampled_psd(&band, &bank, f);
            assert!((psd * f / kf - 1.).abs() < 0.01, "{low} {f} {psd:e}");
        }
        // Independent, unit-variance stationary states. Integrating their
        // spectra analytically avoids a seed or finite-window tolerance.
        let variance = |b: &Bank| kf * b.weights.iter().map(|w| w * w).sum::<f64>();
        let power = variance(&bank);
        let expected = kf * (high / low).ln();
        assert!((power.sqrt() / expected.sqrt() - 1.).abs() < 2e-15);
        variances.push(power);
        for exp in [0.6, 1.000000000001, 1.7] {
            let p = 1. - exp;
            let expected = kf * low.powf(p) * (p * (high / low).ln()).exp_m1() / p;
            let power = variance(&Bank::for_band(exp, high, Some(&band))?);
            assert!((power / expected - 1.).abs() < 1e-14);
        }
    }
    let ratio = (high / 1e3).ln() / (high / 1e4).ln();
    assert!((variances[0] / variances[1] - ratio).abs() < 4e-15);
    Ok(())
}

#[test]
fn noise_fmin_replays_white_and_colored_currents_independently_of_stop() -> Result<()> {
    let mut b = crate::CircuitBuilder::new();
    let white = b.node("white");
    let pink = b.node("pink");
    b.resistor(white, crate::GROUND, 1000.);
    b.capacitor(pink, crate::GROUND, 1.);
    b.device(Box::new(Flicker(pink)));
    let c = b.build()?;
    let draws = |low, stop| -> Result<_> {
        let config = crate::Config {
            noise_fmin: low,
            noise_stop: stop,
            noise_fmax: Some(1e6),
            white_noise_seed: Some(173),
            ..Default::default()
        };
        let mut cell = None;
        let mut draws = Vec::new();
        for i in 0..64 {
            let next = NoiseCell::freeze_band(
                &c,
                173,
                1e6,
                &config,
                i as f64 * 5e-7,
                &[0., 1.],
                cell.as_ref(),
            )?;
            draws.push([white, pink].map(|n| next.current[n.0].to_bits()));
            cell = Some(next);
        }
        Ok(draws)
    };
    let low = draws(Some(1e3), Some(1e-4))?;
    assert_eq!(low, draws(Some(1e3), Some(0.1))?);
    assert_eq!(low, draws(Some(1e3), None)?);
    for other in [draws(None, None)?, draws(Some(1e4), None)?] {
        assert!(low.iter().zip(&other).all(|(a, b)| a[0] == b[0]));
        assert_ne!(low, other);
    }
    Ok(())
}
