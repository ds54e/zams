//! Compare the probe's carrier phasor with the drive gain I+jQ on uniform samples.
use super::{hb::summary, required, scalar, Flags, Result, Table, Z};
use crate::{json_number, outcome, Exit};
use std::io::Write;
use zams_solve::envelope::metrics::{
    aclr, am_am_pm, evm_waveform_rms, obw_99, rectangular_spectrum, Aclr, AmPoint, Evm,
    MetricError, Obw,
};

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Report {
    Full,
    Summary,
    Am,
}

pub(super) struct Options {
    pub report: Report,
    skip: usize,
    channel: Option<(f64, f64)>,
    max_evm: Option<f64>,
    max_acpr: Option<f64>,
}

fn message(e: MetricError) -> &'static str {
    use MetricError::*;
    match e {
        TooShort => "at least two samples are required",
        LengthMismatch => "drive and probe lengths differ",
        NonFinite => "non-finite sample",
        ZeroReference => "the drive gain is zero",
        ZeroGain => "the probe has no carrier output correlated with the drive",
        InvalidFftLength => "the sample count after --skip must be a power of two (at least 8 for --channel)",
        InvalidBinWidth => "invalid frequency spacing",
        InvalidChannel => "--channel BW,OFFSET requires OFFSET >= BW > 0 and both adjacent channels inside the sampled band",
        NegativePower => "negative spectral power",
        ZeroPower => "the probe spectrum is empty",
        ZeroMainPower => "the main channel is empty",
        OutOfRange => "value outside the floating-point range",
    }
}

fn metric<T>(result: std::result::Result<T, MetricError>) -> Result<T> {
    result.map_err(|e| outcome::execution(format!("envelope metrics: {}", message(e))))
}

impl Options {
    /// Return no options when the envelope table was requested without metrics.
    /// Every failure here depends on flags alone, so it is a usage error.
    pub(super) fn read(flags: &Flags) -> Result<Option<Self>> {
        Self::parse(flags).map_err(|e| Exit::Usage.error(e))
    }

    fn parse(flags: &Flags) -> Result<Option<Self>> {
        let report = if flags.get("--report").is_some_and(|s| s == "am") {
            Report::Am
        } else if summary::requested(flags)
            .map_err(|_| "envelope --report requires full, summary or am")?
        {
            Report::Summary
        } else {
            Report::Full
        };
        if report == Report::Full
            && !["--skip", "--channel", "--max-evm", "--max-acpr"]
                .iter()
                .any(|k| flags.contains_key(*k))
        {
            return Ok(None);
        }
        let number = |key: &str| flags.get(key).map(|s| scalar(s)).transpose();
        let max_evm = number("--max-evm")?;
        if max_evm.is_some_and(|v| v < 0.) {
            return Err("--max-evm must be nonnegative".into());
        }
        let max_acpr = number("--max-acpr")?;
        if max_acpr.is_some() {
            required(flags, "--channel")?;
        }
        let channel = flags
            .get("--channel")
            .map(|s| -> Result<_> {
                let (width, offset) = s
                    .split_once(',')
                    .ok_or("--channel requires BW,OFFSET in Hz")?;
                let (width, offset) = (scalar(width.trim())?, scalar(offset.trim())?);
                if !(width > 0. && offset >= width) {
                    return Err("--channel BW,OFFSET requires OFFSET >= BW > 0".into());
                }
                Ok((width, offset))
            })
            .transpose()?;
        let skip = flags
            .get("--skip")
            .map(|s| crate::integer::<usize>(s))
            .transpose()?
            .unwrap_or(0);
        Ok(Some(Self {
            report,
            skip,
            channel,
            max_evm,
            max_acpr,
        }))
    }

    // Convert to whole bins here. A rounded reciprocal of the record length
    // would otherwise reject channel edges that lie exactly on the grid.
    fn channel_bins(&self, n: usize, dt: f64) -> Result<Option<[f64; 2]>> {
        let Some((width, offset)) = self.channel else {
            return Ok(None);
        };
        let bins = [width, offset].map(|hz| hz * (n as f64 * dt));
        let whole = bins.map(f64::round);
        if bins
            .iter()
            .zip(whole)
            .any(|(b, w)| (b - w).abs() > 1e-9 * w.abs().max(1.))
        {
            return Err(format!(
                "--channel frequencies must be multiples of the {} Hz bin width",
                (n as f64 * dt).recip()
            )
            .into());
        }
        Ok(Some(whole))
    }

    /// Reject an unusable record before solving the envelope.
    pub(super) fn check_record(&self, samples: usize, dt: f64) -> Result<()> {
        let n = samples.saturating_sub(self.skip);
        if n < 2 {
            return Err("envelope metrics require at least two samples after --skip".into());
        }
        if let Some([width, offset]) = self.channel_bins(n, dt)? {
            // A flat spectrum applies the library's own channel layout rules.
            aclr(&vec![1.; n], 1., width, offset).map_err(message)?;
        }
        Ok(())
    }

    pub(super) fn measure(&self, dt: f64, drive: &[Z], output: &[Z]) -> Result<Metrics> {
        let (x, y) = (&drive[self.skip..], &output[self.skip..]);
        let evm = metric(evm_waveform_rms(x, y))?;
        // Gain and phase are undefined while the drive is off.
        let (on, pairs): (Vec<_>, Vec<_>) = x
            .iter()
            .zip(y)
            .enumerate()
            .filter(|(_, (a, _))| **a != Z::default())
            .map(|(i, (&a, &b))| ((i + self.skip) as f64 * dt, (a, b)))
            .unzip();
        let (a, b): (Vec<_>, Vec<_>) = pairs.into_iter().unzip();
        // Only an explicit AM/PM report requires the curve. Otherwise an
        // undefined point leaves the AM/PM fields empty beside EVM and ACPR.
        let curve = match a.len() {
            0 | 1 => Err(None),
            _ => am_am_pm(&a, &b).map_err(Some),
        };
        let am = match curve {
            Ok(points) => on.into_iter().zip(points).collect(),
            Err(None) if self.report == Report::Am => {
                return Err("--report am requires at least two nonzero drive samples".into())
            }
            Err(Some(e))
                if self.report == Report::Am
                    || !matches!(e, MetricError::ZeroGain | MetricError::ZeroReference) =>
            {
                return metric(Err(e))
            }
            Err(_) => Vec::new(),
        };
        let n = x.len();
        let (mut obw, mut acpr) = (None, None);
        if n.is_power_of_two() {
            let power = metric(rectangular_spectrum(y))?;
            obw = Some(metric(obw_99(&power, (n as f64 * dt).recip()))?);
            if let Some([width, offset]) = self.channel_bins(n, dt)? {
                acpr = Some(metric(aclr(&power, 1., width, offset))?);
            }
        }
        Ok(Metrics {
            samples: n,
            evm,
            am,
            obw,
            acpr,
        })
    }
}

pub(super) struct Metrics {
    samples: usize,
    evm: Evm,
    am: Vec<(f64, AmPoint)>,
    obw: Option<Obw>,
    acpr: Option<Aclr>,
}

fn spread(values: impl Iterator<Item = f64>) -> f64 {
    let (lo, hi) = values.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
        (lo.min(v), hi.max(v))
    });
    hi - lo
}

impl Metrics {
    fn gain_phase(&self) -> f64 {
        self.evm.gain.im.atan2(self.evm.gain.re).to_degrees()
    }

    fn fields(&self) -> [(&'static str, Option<f64>); 11] {
        let phase = self.gain_phase();
        let curve = (!self.am.is_empty()).then_some(&self.am);
        [
            ("evm_rms_percent", Some(self.evm.rms_percent)),
            ("evm_peak_percent", Some(self.evm.peak_percent)),
            ("gain", Some(self.evm.gain.abs())),
            ("gain_phase_deg", Some(phase)),
            (
                "am_am_db",
                curve.map(|c| spread(c.iter().map(|(_, p)| 20. * p.gain.log10()))),
            ),
            (
                "am_pm_deg",
                // Center on the fitted gain so a curve near 180 degrees does not wrap.
                curve.map(|c| {
                    spread(
                        c.iter()
                            .map(|(_, p)| (p.phase_deg - phase + 180.).rem_euclid(360.) - 180.),
                    )
                }),
            ),
            (
                "acpr_lower_dbc",
                self.acpr.as_ref().and_then(Aclr::lower_acpr_dbc),
            ),
            (
                "acpr_upper_dbc",
                self.acpr.as_ref().and_then(Aclr::upper_acpr_dbc),
            ),
            (
                "acpr_worst_dbc",
                self.acpr.as_ref().and_then(Aclr::worst_db).map(|v| -v),
            ),
            ("obw_99_hz", self.obw.map(|o| o.width_hz)),
            ("obw_uncertainty_hz", self.obw.map(|o| o.uncertainty_hz)),
        ]
    }

    pub(super) fn write(
        &self,
        options: &Options,
        probe: &str,
        table: &mut Table,
        rows: &mut impl Write,
    ) -> Result<()> {
        let fields = self.fields();
        table.summaries.push((
            "envelope_metrics",
            format!(
                r#"{{"point":{},"samples":{}{}}}"#,
                table.run,
                self.samples,
                fields
                    .iter()
                    .map(|(k, v)| format!(r#","{k}":{}"#, json_number(*v)))
                    .collect::<String>()
            ),
        ));
        match options.report {
            Report::Full => (),
            Report::Summary => {
                table.columns(
                    ["probe", "samples"]
                        .into_iter()
                        .chain(fields.iter().map(|f| f.0))
                        .map(String::from)
                        .collect::<Vec<_>>(),
                )?;
                let (open, close) = table.delimiters(true);
                write!(rows, "{open}{}{probe},{}", table.prefix, self.samples)?;
                for (_, value) in fields {
                    match value {
                        Some(v) => write!(rows, ",{v}")?,
                        None => write!(rows, ",{}", table.missing())?,
                    }
                }
                writeln!(rows, "{close}")?;
            }
            Report::Am => {
                table.columns(
                    ["time_s", "probe", "input", "output", "gain", "phase_deg"].map(String::from),
                )?;
                for (i, (time, p)) in self.am.iter().enumerate() {
                    let (open, close) = table.delimiters(i == 0);
                    writeln!(
                        rows,
                        "{open}{}{time},{probe},{},{},{},{}{close}",
                        table.prefix, p.input, p.output, p.gain, p.phase_deg
                    )?;
                }
            }
        }
        let gate = |name: &str, unit, value: Option<f64>, max: Option<f64>| {
            let Some(max) = max else { return };
            // An exactly empty adjacent channel has no finite dBc value and passes.
            let failed = value.is_some_and(|v| v > max);
            let exit = if failed { Exit::Fail } else { Exit::Ok };
            let mut check = outcome::Check::new(name, "envelope", exit);
            check.value = value;
            check.max = Some(max);
            check.margin = value.map(|v| max - v);
            check.unit = Some(unit);
            check.point = Some(table.run);
            outcome::check(check);
        };
        gate("evm_rms_percent", "%", fields[0].1, options.max_evm);
        gate("acpr_worst_dbc", "dBc", fields[8].1, options.max_acpr);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn options(report: Report) -> Options {
        Options {
            report,
            skip: 0,
            channel: None,
            max_evm: Some(50.),
            max_acpr: None,
        }
    }

    // A probe sample at exactly zero output leaves AM/PM undefined.
    const DRIVE: [Z; 3] = [Z::new(1., 0.); 3];
    const PROBE: [Z; 3] = [Z::new(1., 0.), Z::new(0., 0.), Z::new(1., 0.)];

    #[test]
    fn undefined_am_pm_keeps_evm_available() {
        for report in [Report::Summary, Report::Full] {
            let m = options(report).measure(1e-6, &DRIVE, &PROBE).unwrap();
            assert!(m.am.is_empty());
            let fields = m.fields();
            let evm = fields[0].1.unwrap();
            assert!(evm.is_finite() && evm > 0., "{evm}");
            assert_eq!(fields[1].0, "evm_peak_percent");
            assert!(fields[1].1.is_some());
            for name in ["am_am_db", "am_pm_deg"] {
                let (_, value) = fields.iter().find(|f| f.0 == name).unwrap();
                assert_eq!(json_number(*value), "null", "{name}");
            }
        }
    }

    #[test]
    fn am_report_requires_a_defined_curve() {
        let am = options(Report::Am);
        let e = am.measure(1e-6, &DRIVE, &PROBE).err().unwrap();
        assert!(e.to_string().contains("no carrier output"), "{e}");
        let off = [Z::new(0., 0.), Z::new(1., 0.), Z::new(0., 0.)];
        let e = am.measure(1e-6, &off, &off).err().unwrap();
        assert!(e.to_string().contains("two nonzero"), "{e}");
    }
}
