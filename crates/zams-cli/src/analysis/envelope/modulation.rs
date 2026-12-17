//! Slow-time functions are sampled on the solver's mesh. IQ rows already
//! have an implicit uniform time coordinate and retain their complex phase.
use super::{scalar, AnalyticWaveform, Flags, Result, Source, Z};
use std::{
    fs::File,
    io::{BufRead, BufReader, Read},
};

pub(super) enum Drive {
    Real(Source),
    Iq(Vec<Z>),
}

fn pairs(input: &str, limit: usize, kind: &str) -> Result<Vec<(f64, f64)>> {
    const MAX_ROW_BYTES: usize = 64 * 1024;
    let path = input.strip_prefix('@');
    let mut pairs = Vec::new();
    let mut append = |row: &str| -> Result<()> {
        if row.len() > MAX_ROW_BYTES {
            return Err(format!("{kind} input row exceeds 64 KiB").into());
        }
        if pairs.len() >= limit {
            return Err(format!("{kind} input exceeds envelope size limit").into());
        }
        let row = if path.is_some() && pairs.is_empty() {
            row.strip_prefix('\u{feff}').unwrap_or(row)
        } else {
            row
        };
        let (a, b) = row
            .split_once(',')
            .ok_or_else(|| format!("expected two {kind} columns"))?;
        pairs.push((scalar(a.trim())?, scalar(b.trim())?));
        Ok(())
    };
    if let Some(path) = path {
        // Limit the read itself, including for a file with no newline.
        let mut reader = BufReader::new(File::open(path)?);
        let mut row = String::new();
        loop {
            row.clear();
            let bytes = reader
                .by_ref()
                .take(MAX_ROW_BYTES as u64 + 1)
                .read_line(&mut row)?;
            if bytes == 0 {
                break;
            }
            append(&row)?;
        }
    } else {
        for row in input.split(';') {
            append(row)?;
        }
    }
    if pairs.is_empty() {
        return Err(format!("empty {kind} waveform").into());
    }
    Ok(pairs)
}

impl Drive {
    pub(super) fn read(flags: &Flags, max_step: f64, limit: usize) -> Result<Self> {
        let fields = |s: &str| {
            s.split(',')
                .take(6) // One more than the longest supported argument list.
                .map(|s| scalar(s.trim()))
                .collect::<Result<Vec<_>>>()
        };
        match (
            flags.get("--am"),
            flags.get("--pulse"),
            flags.get("--pwl"),
            flags.get("--iq"),
        ) {
            (Some(am), None, None, None) => {
                let args = fields(am)?;
                if !(2..=3).contains(&args.len()) {
                    return Err("--am requires DEPTH,FM[,DEG]".into());
                }
                let (depth, fm) = (args[0], args[1]);
                if fm <= 0. || fm * max_step >= 0.5 {
                    return Err("AM frequency must be positive and below slow-time Nyquist at the largest step".into());
                }
                let phase = args.get(2).copied().unwrap_or(0.);
                let wave = AnalyticWaveform::parse(
                    "sin",
                    &[1., depth, fm, 0., 0., phase],
                    max_step,
                    max_step,
                )?;
                Ok(Self::Real(Source::Analytic(wave)))
            }
            (None, Some(pulse), None, None) => {
                let args = fields(pulse)?;
                let &[delay, rise, fall, width, period] = args.as_slice() else {
                    return Err("--pulse requires TD,TR,TF,PW,PER".into());
                };
                if delay < 0.
                    || rise <= 0.
                    || fall <= 0.
                    || width < 0.
                    || period < rise + width + fall
                {
                    return Err(
                        "invalid pulse timing: require TD,PW >= 0, TR,TF > 0 and PER >= TR+PW+TF"
                            .into(),
                    );
                }
                Ok(Self::Real(Source::Pulse(zams_solve::PulseWaveform {
                    lo: 0.,
                    hi: 1.,
                    delay,
                    rise,
                    fall,
                    width,
                    period,
                })))
            }
            (None, None, Some(pwl), None) => {
                let points = pairs(pwl, (256 << 20) / size_of::<(f64, f64)>(), "PWL")?;
                if points[0].0 < 0. || points.windows(2).any(|p| p[1].0 <= p[0].0) {
                    return Err("PWL times must be nonnegative and strictly increasing".into());
                }
                Ok(Self::Real(Source::Pwl(points)))
            }
            (None, None, None, Some(iq)) => Ok(Self::Iq(
                pairs(iq, limit, "IQ")?
                    .into_iter()
                    .map(|(i, q)| Z::new(i, q))
                    .collect(),
            )),
            _ => Err("choose exactly one of --am, --pulse, --pwl and --iq".into()),
        }
    }

    pub(super) fn samples(self, flags: &Flags, dt: f64, limit: usize) -> Result<Vec<Z>> {
        let points = flags
            .get("--points")
            .map(|s| crate::integer::<usize>(s))
            .transpose()?;
        let n = match &self {
            Self::Iq(iq) if points.is_some_and(|n| n != iq.len()) => {
                return Err("--points must match the number of IQ samples".into());
            }
            Self::Iq(iq) => iq.len(),
            Self::Real(_) => points.ok_or("uniform AM, pulse and PWL require --points")?,
        };
        if n == 0 || n > limit || !((n - 1) as f64 * dt).is_finite() {
            return Err("invalid envelope point count or trace exceeds 256 MiB".into());
        }
        match self {
            Self::Iq(iq) => Ok(iq),
            Self::Real(wave) => Ok((0..n)
                .map(|i| Z::new(wave.value(i as f64 * dt), 0.))
                .collect()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iq_file_with_spaces_bom_and_crlf() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("IQ samples.csv");
        std::fs::write(&path, "\u{feff}1,-2\r\n3,4\r\n")?;
        let input = format!("@{}", path.display());
        assert_eq!(pairs(&input, 2, "IQ")?, [(1., -2.), (3., 4.)]);
        assert!(pairs(&input, 1, "IQ").is_err());
        // Count the BOM against the same byte limit as the line ending.
        std::fs::write(&path, format!("\u{feff}1,2{}", " ".repeat(65536 - 5)))?;
        assert!(pairs(&input, 1, "IQ")
            .unwrap_err()
            .to_string()
            .contains("64 KiB"));
        Ok(())
    }
}
