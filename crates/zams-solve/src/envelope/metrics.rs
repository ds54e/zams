//! Waveform metrics with fixed serial accumulation order.
use crate::Complex64 as Z;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MetricError {
    TooShort,
    LengthMismatch,
    NonFinite,
    ZeroReference,
    ZeroGain,
    InvalidFftLength,
    InvalidBinWidth,
    InvalidChannel,
    NegativePower,
    ZeroPower,
    ZeroMainPower,
    OutOfRange,
}

use MetricError::*;
type Measurement<T> = Result<T, MetricError>;

// Neumaier compensation is important for cross terms and weak spectral tails.
#[derive(Default)]
struct Sum {
    high: f64,
    low: f64,
}

impl Sum {
    fn add(&mut self, x: f64) {
        let s = self.high + x;
        self.low += if self.high.abs() >= x.abs() {
            (self.high - s) + x
        } else {
            (x - s) + self.high
        };
        self.high = s;
    }

    fn value(&self) -> f64 {
        self.high + self.low
    }
}

fn samples(x: &[Z]) -> Measurement<()> {
    if x.len() < 2 {
        return Err(TooShort);
    }
    if !x.iter().all(|z| z.is_finite()) {
        return Err(NonFinite);
    }
    Ok(())
}

fn aligned(x: &[Z], y: &[Z]) -> Measurement<()> {
    if x.len() != y.len() {
        return Err(LengthMismatch);
    }
    samples(x)?;
    samples(y)
}

fn finite(x: f64) -> Measurement<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(OutOfRange)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Evm {
    pub gain: Z,
    pub rms_percent: f64,
    pub peak_percent: f64,
}

/// Waveform EVM after fitting one complex gain. Both errors use the RMS
/// amplitude of the fitted reference. No symbol decisions or timing search.
pub fn evm_waveform_rms(x: &[Z], y: &[Z]) -> Measurement<Evm> {
    aligned(x, y)?;
    let mut energy = Sum::default();
    let mut re = Sum::default();
    let mut im = Sum::default();
    for (&a, &b) in x.iter().zip(y) {
        energy.add(a.norm2());
        let cross = b * a.conj();
        re.add(cross.re);
        im.add(cross.im);
    }
    let energy = finite(energy.value())?;
    if energy == 0. {
        return Err(ZeroReference);
    }
    let gain = Z::new(finite(re.value() / energy)?, finite(im.value() / energy)?);
    if gain == Z::default() {
        return Err(ZeroGain);
    }
    let mut fitted = Sum::default();
    let mut residual = Sum::default();
    let mut peak: f64 = 0.;
    for (&a, &b) in x.iter().zip(y) {
        let ideal = gain * a;
        fitted.add(ideal.norm2());
        let error = (b - ideal).norm2();
        residual.add(error);
        peak = peak.max(error);
    }
    let norm = finite(fitted.value())?.sqrt();
    Ok(Evm {
        gain,
        rms_percent: finite(100. * (residual.value().sqrt() / norm))?,
        peak_percent: finite(100. * (peak.sqrt() / norm) * (x.len() as f64).sqrt())?,
    })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmPoint {
    pub input: f64,
    pub output: f64,
    pub gain: f64,
    pub phase_deg: f64,
}

/// AM-AM and AM-PM in input order. Phase is arg(y/x) in [-180,180]
/// degrees. A zero amplitude on either side has no defined phase.
pub fn am_am_pm(x: &[Z], y: &[Z]) -> Measurement<Vec<AmPoint>> {
    aligned(x, y)?;
    x.iter()
        .zip(y)
        .map(|(&a, &b)| {
            let input = finite(a.abs())?;
            let output = finite(b.abs())?;
            if input == 0. {
                return Err(ZeroReference);
            }
            if output == 0. {
                return Err(ZeroGain);
            }
            let ratio = b / a;
            let gain = finite(output / input)?;
            if gain == 0. || !ratio.is_finite() {
                return Err(OutOfRange);
            }
            Ok(AmPoint {
                input,
                output,
                gain,
                phase_deg: ratio.im.atan2(ratio.re).to_degrees(),
            })
        })
        .collect()
}

/// Rectangular window on one complete, closed period. Returns two-sided
/// power per bin, from -fs/2 through fs/2-df, with df = fs/N.
pub fn rectangular_spectrum(iq: &[Z]) -> Measurement<Vec<f64>> {
    samples(iq)?;
    if !iq.len().is_power_of_two() {
        return Err(InvalidFftLength);
    }
    let mut bins = iq.to_vec();
    // Forward radix-2 transform. The HB transform is private to circuit.
    let n = bins.len();
    for i in 1..n {
        let j = i.reverse_bits() >> (usize::BITS - n.trailing_zeros());
        if i < j {
            bins.swap(i, j);
        }
    }
    for stage in 1..=n.trailing_zeros() {
        let width = 1 << stage;
        let half = width / 2;
        for j in 0..half {
            let root = Z::unit_degrees(-360. * j as f64 / width as f64);
            for block in bins.chunks_exact_mut(width) {
                let even = block[j];
                let odd = root * block[j + half];
                block[j] = even + odd;
                block[j + half] = even - odd;
            }
        }
    }
    bins.rotate_left(iq.len() / 2);
    bins.into_iter()
        .map(|z| finite((z * (1. / n as f64)).norm2()))
        .collect()
}

fn validate_power(power: &[f64], df: f64) -> Measurement<()> {
    if power.len() < 2 {
        return Err(TooShort);
    }
    if !df.is_finite() || power.iter().any(|p| !p.is_finite()) {
        return Err(NonFinite);
    }
    if df <= 0. {
        return Err(InvalidBinWidth);
    }
    if power.iter().any(|&p| p < 0.) {
        return Err(NegativePower);
    }
    Ok(())
}

fn integrate(power: &[f64]) -> Measurement<f64> {
    let mut sum = Sum::default();
    for &p in power {
        sum.add(p);
    }
    finite(sum.value())
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aclr {
    pub main_power: f64,
    pub lower_power: f64,
    pub upper_power: f64,
    /// 10 log10(main/adjacent). None denotes exactly zero adjacent power.
    pub lower_db: Option<f64>,
    pub upper_db: Option<f64>,
}

impl Aclr {
    pub fn lower_acpr_dbc(&self) -> Option<f64> {
        self.lower_db.map(|v| -v)
    }
    pub fn upper_acpr_dbc(&self) -> Option<f64> {
        self.upper_db.map(|v| -v)
    }
    pub fn worst_db(&self) -> Option<f64> {
        match (self.lower_db, self.upper_db) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        }
    }
}

/// Equal-width channels centered at 0 and ±offset_hz. Both dimensions must
/// be whole bins, with no overlap or Nyquist wrap. A bin centered exactly
/// on a channel edge contributes half its power to that channel.
pub fn aclr(power: &[f64], df_hz: f64, bandwidth_hz: f64, offset_hz: f64) -> Measurement<Aclr> {
    validate_power(power, df_hz)?;
    let n = power.len();
    if !n.is_power_of_two() {
        return Err(InvalidFftLength);
    }
    let bins = |hz: f64| {
        if !hz.is_finite() {
            return Err(NonFinite);
        }
        let count = hz / df_hz;
        if count < 1. || count > n as f64 || count.fract() != 0. {
            return Err(InvalidChannel);
        }
        Ok(count as usize)
    };
    let width = bins(bandwidth_hz)?;
    let offset = bins(offset_hz)?;
    if offset < width || offset + width.div_ceil(2) > n / 2 {
        return Err(InvalidChannel);
    }
    let start = n / 2 - width / 2;
    let channel = |i: usize| {
        let end = i + width;
        if width % 2 == 1 {
            return integrate(&power[i..end]);
        }
        // The two Nyquist endpoints represent the same FFT bin.
        let mut sum = Sum::default();
        sum.add(0.5 * power[i]);
        for &p in &power[i + 1..end] {
            sum.add(p);
        }
        sum.add(0.5 * power[end % n]);
        finite(sum.value())
    };
    let main_power = channel(start)?;
    if main_power == 0. {
        return Err(ZeroMainPower);
    }
    let lower_power = channel(start - offset)?;
    let upper_power = channel(start + offset)?;
    let ratio = |p: f64| (p > 0.).then(|| 10. * (main_power.log10() - p.log10()));
    Ok(Aclr {
        main_power,
        lower_power,
        upper_power,
        lower_db: ratio(lower_power),
        upper_db: ratio(upper_power),
    })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Obw {
    pub width_hz: f64,
    pub uncertainty_hz: f64,
}

/// Integrate a piecewise constant PSD over uniform bins in frequency
/// order. Remove 0.5% at each end, interpolating inside each boundary bin.
/// The common bin width cancels, so power per bin works as well as density.
pub fn obw_99(power: &[f64], df_hz: f64) -> Measurement<Obw> {
    validate_power(power, df_hz)?;
    let total = integrate(power)?;
    if total == 0. {
        return Err(ZeroPower);
    }
    let tail = total / 200.;
    if tail == 0. {
        return Err(OutOfRange);
    }
    // Scan inward independently to avoid subtracting a small tail from total.
    let trim = |reverse: bool| {
        let mut sum = Sum::default();
        for i in 0..power.len() {
            let p = power[if reverse { power.len() - 1 - i } else { i }];
            let before = sum.value();
            sum.add(p);
            if sum.value() >= tail {
                return Ok((i, ((tail - before) / p).clamp(0., 1.)));
            }
        }
        Err(OutOfRange)
    };
    let (left, lo) = trim(false)?;
    let (right, hi) = trim(true)?;
    let width_hz = finite(((power.len() - left - right) as f64 - (lo + hi)) * df_hz)?;
    if width_hz <= 0. {
        return Err(OutOfRange);
    }
    Ok(Obw {
        width_hz,
        uncertainty_hz: df_hz,
    })
}
