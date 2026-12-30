//! Intervals for `zams check si` computed from a fitted Touchstone channel.
//!
//! Every interval is the model value widened by the fit error of its scattering
//! entry over the measured band (see `touchstone::BoundedFit`). The fitted
//! extrapolation beyond the last measured frequency has no reference to
//! compare against, so it adds nothing to the width.
use super::si::{Interval, Mask};
use super::si_run::{invalid, mask, mask_with, Measurement};
use crate::{
    outcome,
    source_text::{read_input_text, MAX_DATA_BYTES},
    touchstone::{self, BoundedFit},
    Result,
};
use std::path::{Path, PathBuf};
use zams_cli::cosim_config::reader::Json;
use zams_solve::passive::step::StepKernel;

/// Cursors summed exactly per path. The pole envelopes bound any remainder.
const MAX_CURSORS: usize = 1 << 16;
/// Remainder of the cursor sum treated as settled, in volts.
const SETTLED: f64 = 1e-9;

#[derive(Clone, Copy, PartialEq)]
enum Metric {
    InsertionLoss,
    ReturnLoss,
    Crosstalk,
    PulsePeak,
    EyeHeight,
}

struct Request {
    metric: Metric,
    /// Explicit frequency, or None for Nyquist and time-domain metrics.
    hz: Option<f64>,
    name: String,
    mask: Mask,
}

/// Channel fields of an SI document.
#[derive(Default)]
pub(super) struct ChannelSpec {
    path: Option<PathBuf>,
    thru: Option<(usize, usize)>,
    aggressors: Vec<(usize, usize)>,
    /// Unit interval and Nyquist frequency.
    rate: Option<(f64, f64)>,
    rise: Option<f64>,
    masks: Option<Vec<Request>>,
}

fn positive(j: &mut Json<'_>) -> Result<f64> {
    let v = j.finite()?;
    if v <= 0. {
        return Err("expected a positive number".into());
    }
    Ok(v)
}

fn port(j: &mut Json<'_>) -> Result<usize> {
    j.number()?
        .parse()
        .ok()
        .filter(|&n| n >= 1)
        .ok_or_else(|| "expected a one-based port number".into())
}

fn entry(j: &mut Json<'_>) -> Result<(usize, usize)> {
    match j.array(port)?[..] {
        [output, input] => Ok((output, input)),
        _ => Err("expected [out, in] port numbers".into()),
    }
}

fn requests(j: &mut Json<'_>) -> Result<Vec<Request>> {
    use Metric::*;
    let mut out = Vec::new();
    j.object(|key, j| {
        let (metric, points) = match key {
            "il_nyquist_db" => (InsertionLoss, false),
            "rl_nyquist_db" => (ReturnLoss, false),
            "xtalk_nyquist_db" => (Crosstalk, false),
            "il_db" => (InsertionLoss, true),
            "rl_db" => (ReturnLoss, true),
            "xtalk_db" => (Crosstalk, true),
            "pulse_peak_v" => (PulsePeak, false),
            "eye_height_v" => (EyeHeight, false),
            _ => return Err(format!("unknown channel mask {key:?}").into()),
        };
        if !points {
            out.push(Request {
                metric,
                hz: None,
                name: key.to_owned(),
                mask: mask(j)?,
            });
            return Ok(());
        }
        let points = j.array(|j| {
            let mut hz = None;
            let mask = mask_with(j, |field, j| {
                if field != "hz" {
                    return Err(format!("unknown mask field {field:?}").into());
                }
                hz = Some(j.nonnegative()?);
                Ok(())
            })?;
            let hz = hz.ok_or("mask point requires hz")?;
            Ok(Request {
                metric,
                hz: Some(hz),
                name: format!("{key}@{hz:e}"),
                mask,
            })
        })?;
        if points.is_empty() {
            return Err(format!("{key} requires at least one mask point").into());
        }
        out.extend(points);
        Ok(())
    })?;
    if out.is_empty() {
        return Err("expected at least one channel mask".into());
    }
    Ok(out)
}

impl ChannelSpec {
    /// Read one document field. Returns false when the key is not a channel field.
    pub fn field(&mut self, key: &str, j: &mut Json<'_>) -> Result<bool> {
        match key {
            "channel" => self.path = Some(j.string()?.into()),
            "thru" => self.thru = Some(entry(j)?),
            "aggressors" => self.aggressors = j.array(entry)?,
            "bit_rate_hz" | "ui_s" => {
                let v = positive(j)?;
                let rate = if key == "ui_s" {
                    (v, 0.5 / v)
                } else {
                    (1. / v, 0.5 * v)
                };
                if !rate.0.is_normal() || !rate.1.is_normal() {
                    return Err("bit rate is outside the representable range".into());
                }
                if self.rate.replace(rate).is_some() {
                    return Err("use either bit_rate_hz or ui_s".into());
                }
            }
            "rise_s" => self.rise = Some(j.nonnegative()?),
            "masks" | "limits" => {
                if self.masks.replace(requests(j)?).is_some() {
                    return Err("use either masks or limits".into());
                }
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    /// True once the document or command line asks for a channel.
    pub fn requested(&self) -> bool {
        self.path.is_some()
            || self.thru.is_some()
            || !self.aggressors.is_empty()
            || self.rate.is_some()
            || self.rise.is_some()
            || self.masks.is_some()
    }

    /// Use a channel file named on the command line.
    pub fn select(&mut self, file: PathBuf) {
        self.path = Some(file);
    }

    /// Resolve a channel path from the document against its directory.
    pub fn resolve(&mut self, base: &Path) {
        if let Some(path) = &mut self.path {
            *path = base.join(&*path);
        }
    }
}

/// Loss in dB of a gain known to within `error`. A zero gain reports the loss
/// of the smallest normal number, about 6153 dB, because intervals are finite.
fn loss(gain: f64, error: f64) -> Result<(f64, f64)> {
    if gain < 0. || error < 0. || !(gain + error).is_finite() {
        return Err("invalid scattering magnitude or fit error".into());
    }
    let db = |g: f64| -20. * g.max(f64::MIN_POSITIVE).log10();
    Ok((db(gain + error), db(gain - error)))
}

/// Scattering response and conversion to volts for a 1 V incident wave.
struct VoltagePath {
    kernel: StepKernel,
    scale: f64,
    error_v: f64,
}

/// Bit response cursors of one path, taken at the victim's sampling phase.
struct Cursors {
    /// `Σ|h_k|`, including the main cursor of the victim.
    sum: f64,
    /// Bound on the cursors that were not summed.
    tail: f64,
    /// Bound on the error of `sum`, main cursor included.
    error: f64,
    count: usize,
}

/// Smallest cursor count whose remaining tail is at most `limit`.
fn settled(tail: impl Fn(usize) -> f64, limit: f64) -> usize {
    let (mut lo, mut hi) = (0, MAX_CURSORS);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if tail(mid) <= limit {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

/// Upper bound H_floor(band * ui), including the logarithmic remainder
/// beyond the explicitly summed terms.
fn harmonics(band: f64, ui: f64) -> f64 {
    let n = (band * ui).floor();
    let terms = n.min(1024.) as usize;
    let sum = (1..=terms).map(|j| 1. / j as f64).sum::<f64>();
    if n > 1024. {
        sum + (band.ln() + ui.ln() - 1024_f64.ln()).max(0.)
    } else {
        sum
    }
}

/// Sum the cursors and bound the effect of a fit error of at most `error_v` at
/// every frequency up to `band` hertz.
///
/// The spectrum of the sampled error is the error times the aliased bit
/// spectrum `Σ_m |sinc(f·ui + m)|`. That sum is at most 4/π for the two nearest
/// terms plus 2/(πj) for each further pair, which bounds the root sum square
/// of the cursor errors. Cauchy-Schwarz bounds their absolute sum over
/// every sampled cursor, including small model values.
fn cursors(path: &VoltagePath, sample: f64, ui: f64, rise: f64, band: f64) -> Result<Cursors> {
    let k = &path.kernel;
    // Anchor the grid at the actual peak. Reconstructing it from the
    // earliest cursor can round across a feedthrough discontinuity.
    let offset = ((k.delay() - sample) / ui).ceil();
    let at = |i: usize| (offset + i as f64).mul_add(ui, sample);
    if !offset.is_finite() || offset.abs() >= (1_u64 << 52) as f64 {
        return Err("cannot resolve cursor phase".into());
    }
    let tail = |i: usize| path.scale * k.bit_tail(at(i), ui, rise);
    let count = settled(tail, SETTLED);
    let mut sum = 0.;
    for i in 0..count {
        sum += k.bit(at(i), ui, rise)?.abs();
    }
    let alias = (2. + harmonics(band, ui)) * std::f64::consts::FRAC_2_PI;
    Ok(Cursors {
        sum: path.scale * sum,
        tail: tail(count),
        error: (count.max(1) as f64).sqrt() * path.error_v * alias,
        count,
    })
}

/// Bound on one sample of the bit response, `2·error·∫|sinc|` over the band.
/// The first lobe integrates to less than 0.59, lobe n to at most 2/(π²n).
fn sample_error(error: f64, ui: f64, band: f64) -> f64 {
    let side = harmonics(band, ui);
    2. * error * (0.59 + 2. / std::f64::consts::PI.powi(2) * side)
}

/// Fit the channel and evaluate every requested metric.
pub(super) fn measure(spec: &ChannelSpec) -> Result<Vec<Measurement>> {
    let path = spec
        .path
        .as_deref()
        .ok_or("channel masks require a channel")?;
    let masks = spec.masks.as_deref().ok_or("channel requires masks")?;
    let named = |e: &dyn std::fmt::Display| format!("{}: {e}", path.display());
    let ports =
        touchstone::extension_ports(path).ok_or_else(|| named(&"expected .s1p through .s64p"))?;
    let thru = spec.thru.unwrap_or((2, 1));
    for (i, &(output, input)) in std::iter::once(&thru).chain(&spec.aggressors).enumerate() {
        if output > ports || input > ports {
            return Err(format!("[{output},{input}] is outside the {ports}-port channel").into());
        }
        if i > 0 && ((output, input) == thru || spec.aggressors[..i - 1].contains(&(output, input)))
        {
            return Err(format!("aggressor [{output},{input}] repeats a path").into());
        }
    }
    let needs_rate = masks.iter().any(|m| m.hz.is_none());
    if needs_rate && spec.rate.is_none() {
        return Err("Nyquist, pulse and eye masks require bit_rate_hz or ui_s".into());
    }
    if spec.aggressors.is_empty() && masks.iter().any(|m| m.metric == Metric::Crosstalk) {
        return Err("crosstalk masks require aggressors".into());
    }

    let text = read_input_text(path, MAX_DATA_BYTES)?;
    let fit = touchstone::fit_standalone_bounded(path, &text, ports).map_err(|e| named(&e))?;
    let in_band = |hz: f64, slack: f64| -> Result<()> {
        let (first, last) = fit.band;
        if hz + slack < first || hz - slack > last {
            return Err(format!(
                "{hz:e} Hz is outside the measured band [{first:e}, {last:e}] Hz of {}",
                path.display()
            )
            .into());
        }
        Ok(())
    };
    if needs_rate {
        if let Some((_, nyquist)) = spec.rate {
            // Only a derived Nyquist frequency needs rounding slack for 1/(2·ui_s).
            in_band(nyquist, 2. * f64::EPSILON * nyquist)?;
        }
    }
    for hz in masks.iter().filter_map(|m| m.hz) {
        in_band(hz, 0.)?;
    }

    let mut summary = format!(
        r#"{{"path":{},"ports":{ports},"poles":{},"band_hz":[{:e},{:e}],"thru":[{},{}],"fit_error":{:e}"#,
        zams_cli::quote_json(&path.to_string_lossy()),
        fit.model.pole_count(),
        fit.band.0,
        fit.band.1,
        thru.0,
        thru.1,
        fit.error[(thru.0 - 1) * ports + thru.1 - 1],
    );
    let time = masks
        .iter()
        .any(|m| matches!(m.metric, Metric::PulsePeak | Metric::EyeHeight));
    let eye = match spec.rate {
        Some((ui, _)) if time => {
            // One real sample can certify loss at that point, but it does
            // not establish a bandwidth for a time-domain response.
            if fit.band.0 == fit.band.1 {
                return Err(named(&"pulse and eye masks require a nonzero frequency span").into());
            }
            let eye = Eye::new(spec, &fit, thru, ui)?;
            summary += &format!(
                r#","ui_s":{ui:e},"sample_s":{:e},"cursors":{}"#,
                eye.sample, eye.count
            );
            Some(eye)
        }
        _ => None,
    };
    outcome::field("channel", summary + "}");

    let mut out = Vec::new();
    let mut push = |name: String, unit, (lo, hi): (f64, f64), mask| -> Result<()> {
        out.push(Measurement {
            name,
            unit,
            interval: Interval::new(lo, hi).map_err(invalid)?,
            mask,
        });
        Ok(())
    };
    for m in masks {
        let hz = m.hz.or(spec.rate.map(|(_, nyquist)| nyquist)).unwrap_or(0.);
        let scattering = if matches!(m.metric, Metric::PulsePeak | Metric::EyeHeight) {
            Vec::new()
        } else {
            fit.model.scattering(hz)
        };
        let gain = |(output, input): (usize, usize)| {
            let k = (output - 1) * ports + input - 1;
            loss(scattering[k].abs(), fit.error[k])
        };
        let name = m.name.clone();
        match (m.metric, &eye) {
            (Metric::InsertionLoss, _) => push(name, "dB", gain(thru)?, m.mask)?,
            (Metric::ReturnLoss, _) => push(name, "dB", gain((thru.1, thru.1))?, m.mask)?,
            (Metric::Crosstalk, _) => {
                for &(output, input) in &spec.aggressors {
                    let (lo, hi) = gain((output, input))?;
                    push(
                        format!("{name}[{output},{input}]"),
                        "dB",
                        (-hi, -lo),
                        m.mask,
                    )?;
                }
            }
            (Metric::PulsePeak, Some(eye)) => push(name, "V", eye.peak, m.mask)?,
            (Metric::EyeHeight, Some(eye)) => push(name, "V", eye.height, m.mask)?,
            (_, None) => return Err("time-domain masks require a bit rate".into()),
        }
    }
    Ok(out)
}

struct Eye {
    /// Sampling phase of the main cursor after the launch edge.
    sample: f64,
    peak: (f64, f64),
    height: (f64, f64),
    /// Cursors summed over all paths.
    count: usize,
}

impl Eye {
    fn new(spec: &ChannelSpec, fit: &BoundedFit, thru: (usize, usize), ui: f64) -> Result<Self> {
        let rise = spec.rise.unwrap_or(0.);
        let band = fit.band.1;
        let path = |(output, input): (usize, usize)| -> Result<VoltagePath> {
            let (output, input) = (output - 1, input - 1);
            // A power wave of amplitude a has voltage a√R. Take the roots
            // before dividing to avoid overflow in the impedance ratio.
            let scale = fit.references[output].sqrt() / fit.references[input].sqrt();
            Ok(VoltagePath {
                kernel: fit.model.step_kernel(output, input)?,
                scale,
                error_v: scale * fit.error[output * fit.model.ports() + input],
            })
        };
        let signal = path(thru)?;
        let (sample, main) = signal.kernel.bit_peak(ui, rise)?;
        let main = signal.scale * main;
        let near = sample_error(signal.error_v, ui, band);
        let victim = cursors(&signal, sample, ui, rise, band)?;
        // h0 - Σ_{k≠0}|h_k|, with the main cursor counted once in the sum.
        let mut height = 2. * main - victim.sum;
        let (mut tail, mut width, mut count) = (victim.tail, victim.error, victim.count);
        for &aggressor in &spec.aggressors {
            let c = cursors(&path(aggressor)?, sample, ui, rise, band)?;
            height -= c.sum;
            tail += c.tail;
            width += c.error;
            count += c.count;
        }
        Ok(Self {
            sample,
            peak: (main - near, main + near),
            // The unsummed cursors can only close the eye.
            height: (height - tail - width, height + width),
            count,
        })
    }
}
