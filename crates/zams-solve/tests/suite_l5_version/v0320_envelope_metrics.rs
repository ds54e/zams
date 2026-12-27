use std::f64::consts::{PI, TAU};
use zams_solve::{envelope::metrics::*, Complex64 as Z};
use MetricError::*;

const ONE: Z = Z::new(1., 0.);
const ZERO: Z = Z::new(0., 0.);

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} vs {expected} ± {tolerance}"
    );
}

#[test]
fn ideal_qpsk_and_16qam_absorb_one_complex_gain() {
    for levels in [&[-1., 1.][..], &[-3., -1., 1., 3.]] {
        let x: Vec<_> = levels
            .iter()
            .flat_map(|&i| levels.iter().map(move |&q| Z::new(i, q)))
            .collect();
        for g in [ONE, Z::new(0., -1.), Z::new(1.25, -0.75)] {
            let y: Vec<_> = x.iter().map(|&z| g * z).collect();
            let e = evm_waveform_rms(&x, &y).unwrap();
            assert_eq!(e.gain, g);
            close(e.rms_percent, 0., 1e-13);
            close(e.peak_percent, 0., 1e-13);
        }
        let mirrored: Vec<_> = x.iter().map(|z| z.conj()).collect();
        assert_eq!(evm_waveform_rms(&x, &mirrored), Err(ZeroGain));
    }
}

#[test]
fn residual_peak_and_correlation_identity() {
    let x = [ONE; 4];
    let y = [Z::new(1., 0.25), Z::new(1., -0.25), ONE, ONE];
    let e = evm_waveform_rms(&x, &y).unwrap();
    // |<x,y>|² / (Ex Ey) = 16 / (4 * 4.125).
    let rho2: f64 = 16. / 16.5;
    close(e.rms_percent, 100. * ((1. - rho2) / rho2).sqrt(), 1e-13);
    close(e.peak_percent, 25., 1e-13);
}

#[test]
fn seeded_complex_awgn_tracks_snr() {
    // Box-Muller, two quadratures each of variance 1/(2 SNR).
    let mut seed = 0x320_u64;
    let mut uniform = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 12) as f64 + 0.5) / (1_u64 << 52) as f64
    };
    let snr: f64 = 1000.;
    let x: Vec<_> = (0..131072)
        .map(|i| Z::unit_degrees(90. * (i % 4) as f64))
        .collect();
    let y: Vec<_> = x
        .iter()
        .map(|&a| {
            let r = (-uniform().ln() / snr).sqrt();
            let (s, c) = (TAU * uniform()).sin_cos();
            a + Z::new(c * r, s * r)
        })
        .collect();
    let e = evm_waveform_rms(&x, &y).unwrap();
    close(e.rms_percent / 100., 1. / snr.sqrt(), 0.01 / snr.sqrt());
}

fn cubic(n: usize) -> Vec<Z> {
    (0..n)
        .map(|i| {
            let x = (TAU * 5. * i as f64 / n as f64).cos();
            Z::new(x * (2. - 4.5 * x * x), 0.)
        })
        .collect()
}

#[test]
fn cubic_im3_and_parseval() {
    let p = rectangular_spectrum(&cubic(256)).unwrap();
    let a = aclr(&p, 2., 24., 30.).unwrap();
    // cos³ t = (3 cos t + cos 3t)/4. Two fundamentals share the main band.
    let fundamental: f64 = (2. - 4.5 * 0.75) / 2.;
    let im3: f64 = -4.5 / 8.;
    let main = 2. * fundamental.powi(2);
    let adj = im3.powi(2);
    let db = 10. * (main / adj).log10();
    close(p.iter().sum(), main + 2. * adj, 1e-14);
    close(a.main_power, main, 1e-14);
    close(a.lower_power, adj, 1e-14);
    close(a.upper_power, adj, 1e-14);
    close(a.lower_db.unwrap(), db, 1e-12);
    close(a.upper_acpr_dbc().unwrap(), -db, 1e-12);
}

#[test]
fn complex_cubic_compression_and_phase() {
    // |2 + (-1+j/2)r²|² = 4 - 4r² + 1.25r⁴. Use the first 1 dB crossing.
    let p1 = ((4. - (16. - 20. * (1. - 10_f64.powf(-0.1))).sqrt()) / 2.5).sqrt();
    let x = [Z::new(0., 0.1), Z::new(-p1, 0.), Z::new(0.6, 0.8)];
    let y = x.map(|a| a * 2. + Z::new(-1., 0.5) * a * (a.re * a.re + a.im * a.im));
    let curve = am_am_pm(&x, &y).unwrap();
    close(curve[1].input, p1, 1e-15);
    close(20. * (curve[1].gain / 2.).log10(), -1., 1e-13);
    close(curve[2].output, 1.25_f64.sqrt(), 1e-14);
    close(curve[2].phase_deg, 0.5_f64.atan().to_degrees(), 1e-13);
    assert!(curve[0].gain > curve[1].gain && curve[1].gain > curve[2].gain);
}

#[test]
fn signed_sidebands_and_exactly_empty_neighbor() {
    for sign in [-1., 1.] {
        let iq: Vec<_> = (0..32)
            .map(|i| ONE + Z::unit_degrees(sign * 90. * i as f64) * 0.125)
            .collect();
        let p = rectangular_spectrum(&iq).unwrap();
        let a = aclr(&p, 1., 4., 8.).unwrap();
        let (active, empty) = if sign > 0. {
            (a.upper_acpr_dbc(), a.lower_db)
        } else {
            (a.lower_acpr_dbc(), a.upper_db)
        };
        let db = 20. * 8_f64.log10();
        close(active.unwrap(), -db, 1e-12);
        assert_eq!(empty, None);
        close(a.worst_db().unwrap(), db, 1e-12);
    }
}

#[test]
fn weak_adjacent_power_is_not_floored() {
    let a = aclr(&[0., 0., 1e-34, 0., 1., 0., 0., 0.], 1., 1., 2.).unwrap();
    close(a.lower_db.unwrap(), 340., 1e-12);
    assert_eq!(a.upper_db, None);
}

#[test]
fn half_open_channels_odd_even_and_nyquist() {
    let power = std::array::from_fn::<_, 16, _>(|i| (i + 1) as f64);
    let even = aclr(&power, 1., 4., 6.).unwrap();
    // Both neighbors end at Nyquist and share its single bin.
    assert_eq!(
        (even.lower_power, even.main_power, even.upper_power),
        (12., 36., 52.)
    );
    assert_eq!(even.worst_db(), even.upper_db);
    let odd = aclr(&power, 1., 3., 3.).unwrap();
    assert_eq!(
        (odd.lower_power, odd.main_power, odd.upper_power),
        (18., 27., 36.)
    );
}

#[test]
fn even_width_splits_shared_edges_and_mirrors_adjacent_power() {
    let mut power = [0.; 32];
    power[16] = 100.;
    for i in [12, 20] {
        power[i] = 8.;
    }
    let symmetric = aclr(&power, 1., 8., 8.).unwrap();
    assert_eq!(symmetric.main_power, 108.);
    assert_eq!(symmetric.lower_power, 4.);
    assert_eq!(symmetric.upper_power, 4.);
    // One asymmetric outer edge must switch sides under conjugation.
    power[28] = 2.;
    let original = aclr(&power, 1., 8., 8.).unwrap();
    power[1..].reverse();
    let mirrored = aclr(&power, 1., 8., 8.).unwrap();
    assert_eq!(original.upper_power, 5.);
    assert_eq!(original.lower_power, mirrored.upper_power);
    assert_eq!(original.upper_power, mirrored.lower_power);
    assert_eq!(original.worst_db(), mirrored.worst_db());
}

#[test]
fn boxcar_and_fractional_asymmetric_edges() {
    let mut p = [0.; 32];
    p[3..23].fill(5.);
    let obw = obw_99(&p, 2.).unwrap();
    close(obw.width_hz, 39.6, 1e-14);
    assert_eq!(obw.uncertainty_hz, 2.);
    close(
        obw_99(&[0., 2., 194., 4., 0.], 1.).unwrap().width_hz,
        2.25,
        1e-14,
    );
    close(obw_99(&[0., 1., 0.], 10.).unwrap().width_hz, 9.9, 1e-14);
}

#[test]
fn gaussian_and_sinc_squared_quantiles() {
    let n = 65536;
    for (limit, expected, gaussian) in [
        (10., 2. * 2.5758293035489004, true),
        // sinc² truncated to [-1,1]. Solve F(x)=0.99 F(1), with
        // F(x)=Si(2πx)/π - sin²(πx)/(π²x), the integral from zero.
        (1., 2. * 0.78189541772165, false),
    ] {
        let df = 2. * limit / n as f64;
        let p: Vec<_> = (0..n)
            .map(|i| {
                let x = (i as f64 + 0.5) * df - limit;
                if gaussian {
                    (-0.5 * x * x).exp()
                } else {
                    ((PI * x).sin() / (PI * x)).powi(2)
                }
            })
            .collect();
        close(obw_99(&p, df).unwrap().width_hz, expected, df * df);
    }
}

#[test]
fn invalid_records_and_zero_denominators() {
    for x in [&[][..], &[ONE]] {
        assert_eq!(rectangular_spectrum(x), Err(TooShort));
        assert_eq!(evm_waveform_rms(x, x), Err(TooShort));
        assert_eq!(am_am_pm(x, x), Err(TooShort));
    }
    assert_eq!(rectangular_spectrum(&[ONE; 3]), Err(InvalidFftLength));
    assert_eq!(evm_waveform_rms(&[ONE; 2], &[ONE; 3]), Err(LengthMismatch));
    assert_eq!(evm_waveform_rms(&[ZERO; 2], &[ONE; 2]), Err(ZeroReference));
    assert_eq!(evm_waveform_rms(&[ONE; 2], &[ZERO; 2]), Err(ZeroGain));
    assert_eq!(am_am_pm(&[ONE, ZERO], &[ONE; 2]), Err(ZeroReference));
    assert_eq!(am_am_pm(&[ONE; 2], &[ONE, ZERO]), Err(ZeroGain));
    assert_eq!(obw_99(&[0.; 8], 1.), Err(ZeroPower));
    assert_eq!(
        aclr(&[1., 1., 1., 0., 0., 0., 1., 1.], 1., 2., 2.),
        Err(ZeroMainPower)
    );
    assert_eq!(obw_99(&[1., -1.], 1.), Err(NegativePower));
    assert_eq!(obw_99(&[1.], 1.), Err(TooShort));
    assert_eq!(aclr(&[], 1., 1., 1.), Err(TooShort));
}

#[test]
fn nonfinite_coordinates_psd_and_frequencies() {
    for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for z in [Z::new(1., v), Z::new(v, 1.)] {
            let bad = [ONE, z];
            assert_eq!(rectangular_spectrum(&bad), Err(NonFinite));
            for (a, b) in [(&bad, &[ONE; 2]), (&[ONE; 2], &bad)] {
                assert_eq!(evm_waveform_rms(a, b), Err(NonFinite));
                assert_eq!(am_am_pm(a, b), Err(NonFinite));
            }
        }
        assert_eq!(obw_99(&[1., v], 1.), Err(NonFinite));
        assert_eq!(obw_99(&[1.; 2], v), Err(NonFinite));
        assert_eq!(aclr(&[v; 8], 1., 1., 1.), Err(NonFinite));
        for (df, bw, offset) in [(v, 1., 1.), (1., v, 1.), (1., 1., v)] {
            assert_eq!(aclr(&[1.; 8], df, bw, offset), Err(NonFinite));
        }
    }
}

#[test]
fn invalid_grids_and_overflow() {
    for (bw, offset) in [
        (0., 1.),
        (-1., 2.),
        (2., -2.),
        (2., 1.),
        (1.5, 2.),
        (1., 2.5),
        (2., 4.),
        (3., 3.),
        (2., f64::MAX),
    ] {
        assert_eq!(aclr(&[1.; 8], 1., bw, offset), Err(InvalidChannel));
    }
    assert_eq!(aclr(&[1.; 6], 1., 1., 1.), Err(InvalidFftLength));
    assert_eq!(aclr(&[1.; 8], 0., 1., 1.), Err(InvalidBinWidth));
    assert_eq!(obw_99(&[1.; 2], -1.), Err(InvalidBinWidth));
    assert_eq!(obw_99(&[f64::MAX; 2], 1.), Err(OutOfRange));
    assert_eq!(
        rectangular_spectrum(&[Z::new(f64::MAX, 0.); 2]),
        Err(OutOfRange)
    );
}

fn metric_bits() -> Vec<u64> {
    let y = cubic(128);
    let p = rectangular_spectrum(&y).unwrap();
    let a = aclr(&p, 1., 12., 15.).unwrap();
    let o = obw_99(&p, 1.).unwrap();
    let x = [ONE, Z::new(0.5, -1.), Z::new(0.25, 0.5)];
    let output = [y[0], y[1], y[2]];
    let e = evm_waveform_rms(&x, &output).unwrap();
    let mut values = vec![
        a.main_power,
        a.lower_power,
        a.upper_power,
        a.lower_db.unwrap(),
        a.upper_db.unwrap(),
        o.width_hz,
        o.uncertainty_hz,
        e.gain.re,
        e.gain.im,
        e.rms_percent,
        e.peak_percent,
    ];
    values.extend(p);
    for point in am_am_pm(&x, &output).unwrap() {
        values.extend([point.input, point.output, point.gain, point.phase_deg]);
    }
    values.into_iter().map(f64::to_bits).collect()
}

#[test]
fn bit_exact_across_one_through_twenty_threads() {
    let expected = metric_bits();
    for count in 1..=20 {
        let start = std::sync::Barrier::new(count);
        std::thread::scope(|scope| {
            for _ in 0..count {
                scope.spawn(|| {
                    start.wait();
                    assert_eq!(metric_bits(), expected);
                });
            }
        });
    }
}
