//! Learn transition waveforms separately for each ordered symbol history.
//! Both edges of the current UI select the driver response. Older symbols give a
//! discrete ISI distribution convolved with the within-history residual.
use super::*;

const PHASES: usize = 128;
const BINS: usize = 2048;
type Pdf = Vec<f64>;

// Integrate from the relevant tail. Forming 1 - BER would lose
// significant bits and subtracting bulk bins would swamp a rare tail.
fn quantile(pdf: &[f64], p: f64, upper: bool) -> usize {
    let mut target = pdf.iter().sum::<f64>() * p;
    for j in 0..=BINS {
        let i = if upper { BINS - j } else { j };
        target -= pdf[i];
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
    let contexts = levels.pow(3);
    let mut groups = vec![vec![]; contexts * levels * levels];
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

// One UI of padding covers at least twelve sigma on either side
// under the jitter constraint. The discarded mass is below 4e-33.
fn kernel(rj: f64, dj: f64, shift: f64) -> Vec<(isize, f64)> {
    use crate::spectre::statistics::normal::survival;
    let phases = PHASES as f64;
    let radius = PHASES as isize;
    let mut weights = Vec::new();
    for k in -radius..=radius {
        let mut weight = 0.;
        for sign in [-1., 1.] {
            let x = k as f64 + shift - 0.5 * sign * dj * phases;
            let mass = if rj == 0. {
                // Linear interpolation for an off-grid Dirac impulse.
                (1. - x.abs()).max(0.)
            } else {
                // Reflect each interval to the smaller Gaussian tail
                // before differencing, avoiding cancellation near one.
                let sigma = rj * phases;
                survival((x.abs() - 0.5) / sigma) - survival((x.abs() + 0.5) / sigma)
            };
            weight += 0.5 * mass;
        }
        if weight > 0. {
            weights.push((k, weight));
        }
    }
    weights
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

// Estimate the four settled rails independently of the voltage range used
// for the PDFs. Transition overshoot still belongs in the latter.
fn pam4_spacing(samples: &[f64]) -> Result<f64> {
    let centers = samples
        .as_chunks::<PHASES>()
        .0
        .iter()
        .map(|ui| ui[PHASES / 2]);
    let low = centers.clone().fold(f64::INFINITY, f64::min);
    let high = centers.clone().fold(f64::NEG_INFINITY, f64::max);
    let half_step = (high - low) / 6.;
    let cuts = [low + half_step, low.midpoint(high), high - half_step];
    let mut rails: [Vec<f64>; 4] = Default::default();
    for v in centers {
        rails[cuts.partition_point(|&t| v > t)].push(v);
    }
    let mut medians = [0.; 4];
    for (median, rail) in medians.iter_mut().zip(&mut rails) {
        if rail.is_empty() {
            return Err("missing symbol level at UI center".into());
        }
        rail.sort_unstable_by(f64::total_cmp);
        *median = rail[(rail.len() - 1) / 2].midpoint(rail[rail.len() / 2]);
    }
    let [a, b, c, d] = medians;
    // Keep the requested middle decision and space the outer two symmetrically.
    Ok((c.midpoint(d) - a.midpoint(b)) / 2.)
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
    if ber < 1e-15 {
        return Err("statistical eye target BER below supported precision (minimum 1e-15)".into());
    }
    if !(ber < 0.5 && rj >= 0. && dj >= 0. && 6. * rj + dj / 2. <= 0.5) {
        return Err(
            "expected 1e-15 <= BER < 0.5 and nonnegative jitter with 6 RJ + DJ/2 <= UI/2".into(),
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
    let middle = (threshold - lo) / dv;
    let thresholds = if levels == 4 {
        let spacing = pam4_spacing(&samples)?;
        vec![middle - spacing, middle, middle + spacing]
    } else {
        vec![middle]
    };
    let digits: Vec<_> = (0..symbols)
        .map(|i| thresholds.partition_point(|&t| samples[i * PHASES + PHASES / 2] > t))
        .collect();
    let transitions = digits.windows(2).filter(|pair| pair[0] != pair[1]).count();
    if flags.contains_key("--target-ber") && transitions < cdr::MIN_TRANSITIONS as usize {
        return Err(format!(
            "need at least 64 qualifying symbol transitions (found {transitions})"
        )
        .into());
    }
    let padding = if rj > 0. { PHASES } else { PHASES / 2 };
    let history = 3..symbols - 1 - usize::from(rj > 0.);
    let codes: Vec<_> = history
        .clone()
        .map(|i| {
            // Keep the current level in the low digit. Condition residuals
            // on both neighbors so a departing edge cannot be mixed into
            // a history that holds its level through the next boundary.
            let prior = digits[i - 3..i].iter().fold(0, |a, d| a * levels + d);
            (prior * levels + digits[i + 1]) * levels + digits[i]
        })
        .collect();
    if (0..levels).any(|l| !codes.iter().any(|c| c % levels == l)) {
        return Err("missing symbol level at UI center".into());
    }
    // Sample Gaussian intervals at their midpoints, so a transition
    // on a grid boundary gets no artificial half-bin of probability.
    // Evaluate the center separately for the vertical opening.
    let jitter = kernel(rj, dj, 0.);
    let center = kernel(rj, dj, if rj > 0. { 0.5 } else { 0. });
    let mut pdfs = vec![];
    let mut extremes = vec![];
    for phase in 0..=PHASES + 2 * padding {
        let values: Vec<_> = history
            .clone()
            .map(|i| {
                let k = i * PHASES + phase - padding;
                if rj > 0. {
                    samples[k].midpoint(samples[k + 1])
                } else {
                    samples[k]
                }
            })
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
        let opening = |phase: usize, offsets: &[(isize, f64)]| {
            let mut pair = [vec![0.; BINS + 1], vec![0.; BINS + 1]];
            let (mut lower, mut upper) = (f64::NEG_INFINITY, f64::INFINITY);
            for &(offset, weight) in offsets {
                let i = (phase + padding).strict_add_signed(offset);
                lower = lower.max(extremes[i][l].1);
                upper = upper.min(extremes[i][l + 1].0);
                for (j, pdf) in pair.iter_mut().enumerate() {
                    for (v, p) in pdf.iter_mut().zip(&pdfs[i][l + j]) {
                        *v += p * weight;
                    }
                }
            }
            let a = quantile(&pair[0], ber, true) as f64;
            let b = quantile(&pair[1], ber, false) as f64;
            (a, b, lower, upper)
        };
        let (a, b, lower, upper) = opening(PHASES / 2, &center);
        let height = (b - a).max(0.) * dv;
        let bound = (upper - lower).max(0.) * dv;
        let mut open = [false; PHASES];
        let mut peak = [false; PHASES];
        for phase in 0..PHASES {
            let (lo, hi, min, max) = opening(phase, &jitter);
            open[phase] = lo < threshold && threshold < hi;
            peak[phase] = min < threshold && threshold < max;
        }
        let span = |low: f64, high: f64, mask: &[bool]| {
            if low < threshold && threshold < high {
                width(mask) as f64 * ui / PHASES as f64
            } else {
                0.
            }
        };
        let width_s = span(a, b, &open);
        let peak_s = span(lower, upper, &peak);
        reports.push(format!(r#"{{"threshold":{},"eye_width":{width_s},"eye_height":{height},"peak_distortion_height":{bound},"peak_distortion_width":{peak_s}}}"#,lo+threshold*dv));
    }
    writeln!(
        crate::outcome::stdout(),
        r#"{{{}"mode":"statistical","levels":{levels},"ui":{ui},"phase":{phase},"symbols":{},"target_ber":{ber},"eyes":[{}]}}"#,
        crate::JSON_V1_PREFIX,
        codes.len(),
        reports.join(",")
    )?;
    Ok(())
}
