use super::*;
use crate::{json_number, outcome, spectrum::Spectrum, Exit};
use zams_cli::crossing_contract::{arrival, crossing_coordinate, linear_hit, Direction};
use zams_solve::Complex64;

fn strobe_edge(prev: f64, next: f64, threshold: f64, direction: Direction) -> bool {
    match direction {
        Direction::Rise => arrival(prev, next, threshold) == Some(Direction::Rise),
        // The ADC clock is high at equality, so a falling strobe leaves a plateau.
        Direction::Fall => prev >= threshold && next < threshold,
    }
}

fn strobe_sample(t: &[f64], y: &[f64], clock: &[f64], i: usize, threshold: f64) -> Result<f64> {
    let nonfinite = || Exit::Inconclusive.error("nonfinite conversion data");
    if t[i] == t[i + 1] {
        // A cosim edge may have several updates at the same timestamp.
        // Only the last row is settled, even if the earlier codes are X.
        let last = i + t[i + 1..].partition_point(|&time| time == t[i]);
        return y[last].is_finite().then_some(y[last]).ok_or_else(nonfinite);
    }
    if !y[i].is_finite() || !y[i + 1].is_finite() {
        return Err(nonfinite());
    }
    Ok(crossing_coordinate(
        y[i],
        y[i + 1],
        clock[0],
        clock[1],
        threshold,
    ))
}

pub(super) fn run(
    command: &str,
    flags: &Flags,
    r: &mut Recording,
    rows: Range<u64>,
    inputs: [Input; 3],
) -> Result<()> {
    crate::analysis::threads(flags)?;
    let get = |key: &str| {
        flags
            .get(key)
            .map(String::as_str)
            .ok_or_else(|| format!("missing {key}"))
    };
    let count = |key: &str| {
        flags
            .get(key)
            .map(|s| crate::integer::<usize>(s))
            .transpose()
    };
    let n = count("--samples")?;
    if n == Some(0) {
        return Err("expected positive --samples".into());
    }
    if flags.contains_key("--input") && get("--method")? != "transition" {
        return Err("--input requires transition method".into());
    }
    let strobe = flags.contains_key("--strobe");
    if strobe && flags.contains_key("--input") {
        return Err("select either --strobe or --input".into());
    }
    if !strobe && (flags.contains_key("--threshold") || flags.contains_key("--edge")) {
        return Err("edge selection requires --strobe".into());
    }
    let rows = if let Some(limit) = n.filter(|_| !strobe) {
        rows.start..rows.end.min(rows.start.saturating_add(limit as u64))
    } else {
        rows
    };
    if command == "fft" && !strobe && rows.end - rows.start > 1 << 20 {
        return Err("ADC spectrum exceeds 1048576 samples".into());
    }
    let mut y = inputs[1].samples(r, rows.clone())?;
    let mut t = inputs[0].samples(r, rows.clone())?;
    let aux = if strobe || flags.contains_key("--input") {
        inputs[2].samples(r, rows)?
    } else {
        vec![]
    };
    if aux.iter().any(|v| !v.is_finite()) {
        return Err("nonfinite strobe or input ramp".into());
    }
    if strobe {
        let v = number("--threshold", get("--threshold")?)?;
        let direction = match get("--edge")? {
            "rising" => Direction::Rise,
            "falling" => Direction::Fall,
            _ => return Err("invalid --edge".into()),
        };
        let mut times = vec![];
        let mut values = vec![];
        for (i, p) in aux.windows(2).enumerate() {
            if strobe_edge(p[0], p[1], v, direction) {
                if n == Some(values.len()) {
                    break;
                }
                times.push(linear_hit(t[i], t[i + 1], p[0], p[1], v).0);
                values.push(strobe_sample(&t, &y, p, i, v)?);
            }
        }
        t = times;
        y = values;
    }
    if let Some(n) = n {
        if n > y.len() {
            return Err(Exit::Inconclusive.error("incomplete sample aperture"));
        }
        y.truncate(n);
        t.truncate(n);
    }
    if y.is_empty() || y.iter().any(|v| !v.is_finite()) {
        return Err(Exit::Inconclusive.error("empty or nonfinite conversion data"));
    }
    if command == "linearity" {
        let bits = count("--bits")?.ok_or("missing --bits")?;
        if !(1..=20).contains(&bits) {
            return Err("expected 1..20 bits".into());
        }
        return linearity(flags, &y, &aux, 1 << bits);
    }
    let rate = number("--sample-rate", get("--sample-rate")?)?;
    let dt = crate::four::fundamental_period(rate, "--sample-rate")?;
    if t.windows(2).any(|p| {
        ((p[1] - p[0]) - dt).abs()
            > (1e-8 * dt)
                .max(64. * f64::EPSILON * p[1].abs())
                .min(1e-4 * dt)
    }) {
        return Err("nonuniform samples or wrong --sample-rate".into());
    }
    let spectrum = Spectrum {
        samples: y.len(),
        bin: crate::integer(get("--bin")?)?,
        harmonics: count("--harmonics")?.unwrap_or(5),
        osr: count("--osr")?.unwrap_or(1),
        hann: match get("--window").unwrap_or("rectangular") {
            "hann" => true,
            "rectangular" => false,
            _ => return Err("invalid --window".into()),
        },
        codes: y.iter().map(|&v| Complex64::new(v, 0.)).collect(),
    };
    spectrum.validate()?;
    let hann = spectrum.hann;
    let [enob, sndr, sfdr, thd, snr] = spectrum.finish()?;
    for (flag, name, value) in [
        ("--min-enob", "enob", enob),
        ("--min-sndr", "sndr_db", sndr),
        ("--min-sfdr", "sfdr_dbc", sfdr),
        ("--max-thd", "thd_dbc", thd),
    ] {
        if let Ok(raw) = get(flag) {
            outcome::limit(
                name,
                "adc",
                value,
                number(flag, raw)?,
                flag.starts_with("--min"),
            );
        }
    }
    let mut out = io::BufWriter::new(outcome::stdout());
    write!(
        out,
        r#"{{{}"probe":{},"sample_rate_hz":{rate},"samples":{},"enob":{},"sndr_db":{},"snr_db":{},"sfdr_dbc":{},"thd_dbc":{}"#,
        crate::JSON_V1_PREFIX,
        quoted(get("--probe")?),
        y.len(),
        json_number(enob),
        json_number(sndr),
        json_number(snr),
        json_number(sfdr),
        json_number(thd)
    )?;
    if flags.contains_key("--bins") {
        let n = y.len();
        let dc = y.iter().sum::<f64>() / n as f64;
        let mut z: Vec<_> = y
            .iter()
            .enumerate()
            .map(|(i, &v)| {
                let w = if hann {
                    1. - (std::f64::consts::TAU * i as f64 / n as f64).cos()
                } else {
                    1.
                };
                Complex64::new((v - dc) * w, 0.)
            })
            .collect();
        crate::four::fft(&mut z);
        write!(out, ",\"bins\":[")?;
        for (i, b) in z[..=n / 2].iter().enumerate() {
            if i != 0 {
                write!(out, ",")?;
            }
            let amplitude = if i == 0 {
                dc
            } else {
                b.abs() / n as f64 * if i == n / 2 { 1. } else { 2. }
            };
            if !amplitude.is_finite() {
                return Err(Exit::Inconclusive.error("nonfinite FFT bin"));
            }
            write!(
                out,
                r#"{{"frequency_hz":{},"amplitude":{},"phase_deg":{}}}"#,
                rate * (i as f64 / n as f64),
                json_number(Some(amplitude)),
                if i == 0 {
                    0.
                } else {
                    b.im.atan2(b.re).to_degrees()
                }
            )?;
        }
        write!(out, "]")?;
    }
    writeln!(out, "}}")?;
    out.flush()?;
    Ok(())
}

fn linearity(flags: &Flags, y: &[f64], x: &[f64], codes: usize) -> Result<()> {
    let method = flags.get("--method").map_or("levels", String::as_str);
    let insufficient = || Exit::Inconclusive.error("insufficient samples for linearity");
    let mut missing = 0;
    let mut monotonic = true;
    let levels = match method {
        "levels" => {
            if y.len() != codes {
                return Err(insufficient());
            }
            y.to_vec()
        }
        "transition" if !flags.contains_key("--input") => {
            if y.len() != codes - 1 {
                return Err(insufficient());
            }
            y.to_vec()
        }
        "transition" | "histogram" => {
            let mut bins = vec![0usize; codes];
            for &v in y {
                if v.fract() != 0. || v < 0. || v >= codes as f64 {
                    return Err("expected unsigned integer codes".into());
                }
                bins[v as usize] += 1;
            }
            missing = bins.iter().filter(|&&b| b == 0).count();
            if method == "histogram" {
                let required =
                    std::f64::consts::FRAC_PI_2 * codes as f64 * (2.576f64 / 0.1).powi(2);
                if (y.len() as f64) < required {
                    return Err(Exit::Inconclusive.error(format!(
                        "undersampled histogram needs {} samples",
                        required.ceil()
                    )));
                }
                let mut cumulative = 0;
                bins[..codes - 1]
                    .iter()
                    .map(|b| {
                        cumulative += b;
                        -(std::f64::consts::PI * cumulative as f64 / y.len() as f64).cos()
                    })
                    .collect()
            } else {
                // Adaptive recordings can bracket a code change with two
                // identical voltages. Keep both samples for the midpoint.
                let x = &x[..y.len()];
                if x.windows(2).any(|p| p[1] < p[0]) || (x.len() > 1 && x.first() == x.last()) {
                    return Err("--input requires an increasing ramp".into());
                }
                monotonic = y.windows(2).all(|p| p[0] <= p[1]);
                if y[0] != 0. || y[y.len() - 1] != (codes - 1) as f64 {
                    return Err(insufficient());
                }
                // Bisect the sampled ramp for each trip point, bracketing
                // missing codes by the same two input voltages.
                (1..codes)
                    .map(|k| {
                        let i = y.partition_point(|&v| v < k as f64);
                        x[i - 1].midpoint(x[i])
                    })
                    .collect()
            }
        }
        _ => return Err("invalid linearity method".into()),
    };
    if levels.len() < 2 {
        return Err(insufficient());
    }
    let last = (levels.len() - 1) as f64;
    let (offset, lsb) = match flags.get("--fit").map_or("endpoint", String::as_str) {
        "endpoint" => (levels[0], (levels[levels.len() - 1] - levels[0]) / last),
        "best" | "best-fit" => {
            let mean = levels.iter().sum::<f64>() / levels.len() as f64;
            let slope = levels
                .iter()
                .enumerate()
                .map(|(k, v)| (k as f64 - last / 2.) * (v - mean))
                .sum::<f64>()
                * 12.
                / (last * (last + 1.) * (last + 2.));
            (mean - slope * last / 2., slope)
        }
        _ => return Err("invalid --fit".into()),
    };
    if !lsb.is_finite() || lsb <= 0. {
        return Err(Exit::Inconclusive.error("nonpositive or unresolved LSB"));
    }
    let mut dnl = 0f64;
    let mut inl = 0f64;
    for (k, &v) in levels.iter().enumerate() {
        inl = inl.max(((v - offset) / lsb - k as f64).abs());
        if k > 0 {
            let step = (v - levels[k - 1]) / lsb;
            monotonic &= step >= 0.;
            if step <= 0. && !flags.contains_key("--input") && method != "histogram" {
                missing += 1;
            }
            dnl = dnl.max((step - 1.).abs());
        }
    }
    if !dnl.is_finite() || !inl.is_finite() {
        return Err(Exit::Inconclusive.error("linearity range overflow"));
    }
    let midscale = if method == "levels" {
        let k = codes / 2;
        let carry = (levels[k] - levels[k - 1]) / lsb - 1.;
        format!(r#","midscale_dnl_lsb":{carry}"#)
    } else {
        String::new()
    };
    writeln!(
        outcome::stdout(),
        r#"{{{}"max_dnl_lsb":{dnl},"max_inl_lsb":{inl},"missing_codes":{missing},"monotonic":{monotonic}{midscale}}}"#,
        crate::JSON_V1_PREFIX
    )?;
    Ok(())
}

#[test]
fn coincident_strobe_requires_a_finite_settled_sample() {
    let sample = |t: &[f64], y: &[f64]| strobe_sample(t, y, &[0., 1.], 0, 0.5);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let err = sample(&[1., 1.], &[0., bad]).unwrap_err();
        assert_eq!(
            err.downcast_ref::<outcome::CliError>().unwrap().0,
            Exit::Inconclusive
        );
        assert_eq!(sample(&[1., 1., 1., 2.], &[bad, bad, 7., 8.]).unwrap(), 7.);
        assert!(sample(&[1., 1., 1.], &[0., 1., bad]).is_err());
    }
}

#[test]
fn falling_strobe_requires_a_sample_below_threshold() {
    let falls = |clock: &[f64], threshold| {
        clock
            .windows(2)
            .enumerate()
            .filter_map(|(i, p)| strobe_edge(p[0], p[1], threshold, Direction::Fall).then_some(i))
            .collect::<Vec<_>>()
    };
    assert_eq!(falls(&[1., 0.5, 0.5, 0.], 0.5), [2]);
    assert_eq!(falls(&[1., 0.5, 1., 0.], 0.5), [2]);
    assert!(falls(&[1., 0., 1., 0.], 0.).is_empty());
}
