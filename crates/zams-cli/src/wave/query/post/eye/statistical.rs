//! Learn transition waveforms separately for each ordered symbol history.
//! The last two symbols select the driver response. Older symbols give a
//! discrete ISI distribution convolved with the within-history residual.
use super::*;

const PHASES: usize = 128;
const BINS: usize = 2048;
type Pdf = Vec<f64>;

fn quantile(pdf: &[f64], p: f64) -> usize {
    let mut target = pdf.iter().sum::<f64>() * p;
    for (i, &v) in pdf.iter().enumerate() {
        target -= v;
        if target <= 0. {
            return i;
        }
    }
    BINS
}

fn distribution(
    values: &[f64],
    codes: &[usize],
    levels: usize,
    range: &mut [(f64, f64)],
) -> Vec<Pdf> {
    let mut out = vec![vec![0.; BINS + 1]; levels];
    let contexts = levels * levels;
    let mut groups = vec![vec![]; contexts * contexts];
    for (&v, &code) in values.iter().zip(codes) {
        groups[code].push(v);
    }
    for base in 0..contexts {
        let mut means = vec![];
        let mut residual = std::collections::BTreeMap::new();
        let mut total = 0;
        for group in groups[base..]
            .iter()
            .step_by(contexts)
            .filter(|v| !v.is_empty())
        {
            let mean = group.iter().sum::<f64>() / group.len() as f64;
            means.push((mean, group.len()));
            total += group.len();
            for v in group {
                *residual.entry((v - mean).round() as i32).or_insert(0_usize) += 1;
            }
        }
        let pdf = &mut out[base % levels];
        // Combine extreme residuals and history shifts even when their
        // joint occurrence was absent in this finite recording.
        for (mean, count) in means {
            let limits = &mut range[base % levels];
            limits.0 = limits
                .0
                .min(mean + f64::from(*residual.first_key_value().unwrap().0) - 0.5);
            limits.1 = limits
                .1
                .max(mean + f64::from(*residual.last_key_value().unwrap().0) + 0.5);
            for (&d, &mass) in &residual {
                let bin = (mean.round() as i32 + d).clamp(0, BINS as i32) as usize;
                pdf[bin] += (count as f64 / total as f64) * mass as f64;
            }
        }
    }
    out
}

fn kernel(rj: f64, dj: f64) -> Vec<(isize, f64)> {
    // Equal-weight Dirac pair broadened by independent Gaussian jitter.
    let mut weights = std::collections::BTreeMap::new();
    for sign in [-1., 1.] {
        for j in -120..=120 {
            let z = j as f64 / 20.;
            let x = (0.5 * sign * dj + rj * z) * PHASES as f64;
            let f = x - x.floor();
            for (k, w) in [(0, 1. - f), (1, f)] {
                *weights.entry(x.floor() as isize + k).or_insert(0.) += w * (-0.5 * z * z).exp();
            }
        }
    }
    let sum = weights.values().sum::<f64>();
    weights
        .into_iter()
        .filter(|v| v.1 > 0.)
        .map(|(i, w)| (i, w / sum))
        .collect()
}

fn width(open: &[bool]) -> usize {
    let mid = PHASES / 2;
    if !open[mid] {
        return 0;
    }
    let left = open[..mid].iter().rev().take_while(|&&v| v).count();
    let right = open[mid + 1..].iter().take_while(|&&v| v).count();
    (left + right + 1).min(PHASES)
}

pub(super) fn run(
    flags: &Flags,
    r: &mut Recording,
    signal: Input,
    window: &Window,
    runs: Range<u64>,
    clock: Clock,
    threshold: f64,
) -> Result<()> {
    if flags.keys().any(|k| k.starts_with("--cdr")) || runs.end - runs.start != 1 {
        return Err("statistical eye requires a fixed clock and one run".into());
    }
    let levels = match flags
        .get("--modulation")
        .map(String::as_str)
        .unwrap_or("nrz")
    {
        "nrz" => 2,
        "pam4" => 4,
        _ => return Err("expected nrz or pam4".into()),
    };
    let value = |k: &str, default| {
        flags
            .get(k)
            .map(|s| number(k, s))
            .transpose()
            .map(|x| x.unwrap_or(default))
    };
    let ui = clock.ui / clock.scale;
    let phase =
        (clock.phase % clock.ui + clock.offset).rem_euclid(clock.ui) % clock.ui / clock.scale;
    let ber = value("--target-ber", 1e-3)?;
    let rj = value("--rj", 0.)? / ui;
    let dj = value("--dj", 0.)? / ui;
    if !(0. < ber && ber < 0.5 && rj >= 0. && dj >= 0. && 6. * rj + dj / 2. <= 0.5) {
        return Err(
            "expected 0 < BER < 0.5 and nonnegative jitter with 6 RJ + DJ/2 <= UI/2".into(),
        );
    }
    let rows = window.rows(r, runs.start)?;
    let time = r.time_column()?;
    let mut segments = Segments::new(rows, [Input(Some(time), None), signal, Input::default()]);
    let mut samples = vec![];
    let mut index = None;
    while let Some(block) = segments.next_block(r, |_, _| Ok(true))? {
        for ((t0, x), (t1, y)) in block {
            if !x[0].is_finite() || !y[0].is_finite() || t1 < t0 {
                return Err("invalid statistical eye samples".into());
            }
            let a = clock.fold(t0 * clock.scale)?;
            let b = clock.fold(t1 * clock.scale)?;
            let start = a.edge as f64 + a.tie / clock.ui;
            let stop = b.edge as f64 + b.tie / clock.ui;
            let i = index.get_or_insert((start.ceil() as i64) * PHASES as i64);
            while (*i as f64) < stop * PHASES as f64 {
                if samples.len() >= 32_000_000 {
                    return Err(
                        "statistical eye window too large, select a shorter interval".into(),
                    );
                }
                let f = ((*i as f64 / PHASES as f64 - start) / (stop - start)).clamp(0., 1.);
                samples.push(x[0] * (1. - f) + y[0] * f);
                *i += 1;
            }
        }
    }
    let symbols = samples.len() / PHASES;
    if symbols < 68 {
        return Err("statistical eye needs at least 68 complete UIs".into());
    }
    let lo = samples.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = samples.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let dv = (hi - lo) / BINS as f64;
    if !dv.is_normal() {
        return Err("unresolved statistical voltage range".into());
    }
    for v in &mut samples {
        *v = (*v - lo) / dv;
    }
    let thresholds: Vec<_> = (1..levels)
        .map(|i| {
            (threshold - lo) / dv
                + (i as f64 - levels as f64 / 2.) * BINS as f64 / (levels - 1) as f64
        })
        .collect();
    let digits: Vec<_> = (0..symbols)
        .map(|i| thresholds.partition_point(|&t| samples[i * PHASES + PHASES / 2] > t))
        .collect();
    let codes: Vec<_> = (3..symbols - 1)
        .map(|i| digits[i - 3..=i].iter().fold(0, |a, d| a * levels + d))
        .collect();
    if (0..levels).any(|l| !codes.iter().any(|c| c % levels == l)) {
        return Err("missing symbol level at UI center".into());
    }
    let jitter = kernel(rj, dj);
    let mut pdfs = vec![];
    let mut extremes = vec![];
    for phase in 0..=2 * PHASES {
        let values: Vec<_> = (3..symbols - 1)
            .map(|i| samples[i * PHASES + phase - PHASES / 2])
            .collect();
        let mut range = vec![(f64::INFINITY, f64::NEG_INFINITY); levels];
        for (&v, &c) in values.iter().zip(&codes) {
            let pair = &mut range[c % levels];
            pair.0 = pair.0.min(v);
            pair.1 = pair.1.max(v);
        }
        pdfs.push(distribution(&values, &codes, levels, &mut range));
        extremes.push(range);
    }
    let mut reports = vec![];
    for (l, &threshold) in thresholds.iter().enumerate() {
        let mut open = vec![];
        let mut peak = vec![];
        let mut height = 0.;
        let mut bound = 0.;
        for phase in 0..=PHASES {
            let mut pair = [vec![0.; BINS + 1], vec![0.; BINS + 1]];
            let (mut lower, mut upper) = (f64::NEG_INFINITY, f64::INFINITY);
            for &(offset, weight) in &jitter {
                let i = (phase + PHASES / 2)
                    .checked_add_signed(offset)
                    .ok_or("jitter exceeds phase grid")?;
                lower = lower.max(extremes[i][l].1);
                upper = upper.min(extremes[i][l + 1].0);
                for (j, pdf) in pair.iter_mut().enumerate() {
                    for (v, p) in pdf.iter_mut().zip(&pdfs[i][l + j]) {
                        *v += p * weight;
                    }
                }
            }
            let a = quantile(&pair[0], 1. - ber) as f64;
            let b = quantile(&pair[1], ber) as f64;
            open.push(a < threshold && threshold < b);
            peak.push(lower < threshold && threshold < upper);
            if phase == PHASES / 2 {
                height = (b - a).max(0.) * dv;
                bound = (upper - lower).max(0.) * dv;
            }
        }
        let width_s = width(&open) as f64 * ui / PHASES as f64;
        let peak_s = width(&peak) as f64 * ui / PHASES as f64;
        reports.push(format!(r#"{{"threshold":{},"eye_width":{width_s},"eye_height":{height},"peak_distortion_height":{bound},"peak_distortion_width":{peak_s}}}"#,lo+threshold*dv));
    }
    writeln!(
        std::io::stdout(),
        r#"{{{}"mode":"statistical","levels":{levels},"ui":{ui},"phase":{phase},"symbols":{},"target_ber":{ber},"eyes":[{}]}}"#,
        crate::JSON_V1_PREFIX,
        codes.len(),
        reports.join(",")
    )?;
    Ok(())
}
