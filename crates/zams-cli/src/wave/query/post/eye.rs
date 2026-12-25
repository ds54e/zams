//! Measurements of a piecewise-linear NRZ waveform against a fixed or recovered clock.
use super::{
    bare_voltage, canonical_label, find_column, is_ground, terminal, Flags, Input, Probe,
    Recording, Segments, Window,
};
use crate::probe_core::{arrival, crossing_coordinate, interpolate};
use crate::{number, quoted, Result};
use std::io::Write as _;
use std::{ops::Range, path::Path};

mod bathtub;
mod cdr;
mod statistical;
use cdr::Timing;

struct Clock {
    ui: f64,
    phase: f64,
    scale: f64,
    offset: f64,
}

#[derive(Clone, Copy)]
struct Fold {
    edge: i64,
    tie: f64,
}

impl Clock {
    fn new(ui: f64, phase: f64) -> Self {
        // Keep endpoint differences and edge-relative coordinates finite even
        // for a ramp from -MAX to MAX. Ordinary recordings stay in seconds.
        let scale = if ui >= f64::MAX / (1u64 << 54) as f64 {
            0.25
        } else {
            1.
        };
        Self {
            ui: ui * scale,
            phase: phase * scale,
            scale,
            offset: 0.,
        }
    }

    // Use local coordinates throughout interpolation. In particular, do not
    // round a sub-sample crossing back onto a possibly very large timestamp.
    fn fold(&self, t: f64) -> Result<Fold> {
        let delta = t - self.phase;
        let k = (delta / self.ui).round();
        if k.abs() >= (1u64 << 52) as f64 || !k.is_finite() {
            return Err("UI index exceeds clock resolution (choose a nearer --phase)".into());
        }
        // Recover the low part of t - phase before reducing to the nearest UI.
        let v = t - delta;
        let low = (t - (delta + v)) + (v - self.phase);
        // Apply the learned phase locally so a large epoch cannot swallow it.
        let r = ((-k).mul_add(self.ui, delta) + low) - self.offset;
        let mut edge = k as i64;
        let mut tie = r;
        if r >= self.ui * 0.5 {
            edge += 1;
            tie = r - self.ui;
        } else if r < -self.ui * 0.5 {
            edge -= 1;
            tie = r + self.ui;
        }
        Ok(Fold { edge, tie })
    }

    fn fold_pair(
        &self,
        t0: f64,
        t1: f64,
        previous: &mut Option<(u64, Fold)>,
    ) -> Result<(Fold, Fold)> {
        // Compare scaled timestamps bitwise, including the sign of zero.
        // On a miss keep the original division and left-to-right error order.
        let a = match previous.take() {
            Some((bits, fold)) if bits == t0.to_bits() => fold,
            _ => self.fold(t0)?,
        };
        let b = if t0.to_bits() == t1.to_bits() {
            a
        } else {
            self.fold(t1)?
        };
        *previous = Some((t1.to_bits(), b));
        Ok((a, b))
    }
}

const EMPTY_RANGE: (f64, f64) = (f64::INFINITY, f64::NEG_INFINITY);

struct Opening {
    threshold: f64,
    low: f64,
    high: f64,
    occupied: (f64, f64),
}

impl Opening {
    fn new(threshold: f64) -> Self {
        Self {
            threshold,
            low: f64::NEG_INFINITY,
            high: f64::INFINITY,
            occupied: EMPTY_RANGE,
        }
    }

    fn include(&mut self, other: &Self) {
        self.low = self.low.max(other.low);
        self.high = self.high.min(other.high);
        self.occupied.0 = self.occupied.0.min(other.occupied.0);
        self.occupied.1 = self.occupied.1.max(other.occupied.1);
    }

    fn center(&mut self, value: f64) {
        if value <= self.threshold {
            self.low = self.low.max(value);
        }
        if value >= self.threshold {
            self.high = self.high.min(value);
        }
    }

    fn occupy(&mut self, tie: f64) {
        self.occupied.0 = self.occupied.0.min(tie);
        self.occupied.1 = self.occupied.1.max(tie);
    }

    fn center_rails(&mut self, ui: f64, a: Fold, b: Fold, duration: f64, x: f64, y: f64) {
        let half = ui * 0.5;
        let first = a.edge - i64::from(a.tie == -half);
        let last = b.edge - 1;
        if first > last {
            return;
        }
        if duration == 0. {
            self.center(x);
            self.center(y);
            return;
        }

        // A line is monotone. Even if it spans many UIs, only the nearest
        // rail on each side can affect the opening. Binary search centers
        // only when the two end centers actually straddle the threshold.
        let value = |i: i64| {
            let left = ((i - a.edge) as f64).mul_add(ui, half - a.tie);
            let right = ((b.edge - 1 - i) as f64).mul_add(ui, b.tie + half);
            if left <= 0. {
                x
            } else if right <= 0. {
                y
            } else if left <= right {
                interpolate(x, y, left / duration)
            } else {
                interpolate(y, x, right / duration)
            }
        };
        let (mut l, mut r) = (first, last);
        let (left, right) = (value(l), value(r));
        self.center(left);
        self.center(right);
        if left.min(right) < self.threshold && self.threshold < left.max(right) {
            while r - l > 1 {
                let m = l + (r - l) / 2;
                if (value(m) < self.threshold) == (left < right) {
                    l = m;
                } else {
                    r = m;
                }
            }
            self.center(value(l));
            self.center(value(r));
        }
    }
}

struct Eye {
    clock: Clock,
    opening: Opening,
    ties: (f64, f64),
    arrivals: u64,
    max_abs_tie: f64,
    scaled_squares: f64,
    scaled_mean: Option<f64>,
    phase_sum: Option<(f64, f64)>,
}

impl Eye {
    fn new(clock: Clock, threshold: f64) -> Self {
        Self {
            clock,
            opening: Opening::new(threshold),
            ties: EMPTY_RANGE,
            arrivals: 0,
            max_abs_tie: 0.,
            scaled_squares: 0.,
            scaled_mean: None,
            phase_sum: None,
        }
    }

    fn segment(
        &mut self,
        t0: f64,
        x: f64,
        t1: f64,
        y: f64,
        previous: &mut Option<(u64, Fold)>,
        mut timing: Option<&mut Timing>,
    ) -> Result<()> {
        if !t1.is_finite() || !y.is_finite() {
            *previous = None;
            if let Some(timing) = timing.as_deref_mut() {
                timing.reset();
            }
            return Ok(());
        }
        // A finite point after a gap can itself be on the decision phase.
        // Begin a fresh trace there with a zero-length, constant segment.
        let (t0, x) = if t0.is_finite() && x.is_finite() && t0 <= t1 {
            (t0, x)
        } else {
            *previous = None;
            if let Some(timing) = timing.as_deref_mut() {
                timing.reset();
            }
            (t1, y)
        };
        let ui = self.clock.ui;
        let half = ui * 0.5;
        let (a, b) = self.clock.fold_pair(t0, t1, previous)?;
        let threshold = self.opening.threshold;
        let crossing = if arrival(x, y, threshold).is_none() {
            None
        } else if y == threshold {
            Some(b)
        } else {
            // First locate the crossing's edge, then interpolate relative to it
            // so that the residual retains precision even on long ramps.
            let span = (b.edge - a.edge) as f64;
            let end = span.mul_add(ui, b.tie);
            let k = (crossing_coordinate(a.tie, end, x, y, threshold) / ui).round();
            let left = (-k).mul_add(ui, a.tie);
            let right = (span - k).mul_add(ui, b.tie);
            let r = crossing_coordinate(left, right, x, y, threshold);
            let offset = i64::from(r >= half) - i64::from(r < -half);
            Some(Fold {
                edge: a.edge + k as i64 + offset,
                tie: r - offset as f64 * ui,
            })
        };
        if let Some((sin, cos)) = &mut self.phase_sum {
            if let Some(c) = crossing {
                let (s, c) = (std::f64::consts::TAU * (c.tie / ui)).sin_cos();
                *sin += s;
                *cos += c;
            }
            return Ok(());
        }
        if let Some(timing) = timing {
            if timing.segment(self, a, b, x, y, crossing)? {
                return Ok(());
            }
        }
        self.opening.center_rails(ui, a, b, t1 - t0, x, y);
        if x == threshold {
            self.opening.occupy(a.tie);
        }
        if y == threshold {
            self.opening.occupy(b.tie);
        }
        if let Some(c) = crossing {
            if c.tie == -half {
                self.opening.center(threshold);
            }
            self.arrival(c.tie);
        }
        Ok(())
    }

    fn width(&self, ui_hat: f64) -> f64 {
        let half = 0.5 * (ui_hat * self.clock.scale);
        ((half - self.opening.occupied.1) + (half + self.opening.occupied.0)) / self.clock.scale
    }

    fn jitter_pp(&self) -> f64 {
        (self.ties.1 - self.ties.0) / self.clock.scale
    }

    fn arrival(&mut self, tie: f64) {
        self.opening.occupy(tie);
        self.ties.0 = self.ties.0.min(tie);
        self.ties.1 = self.ties.1.max(tie);
        self.arrivals += 1;
        if tie.abs() > self.max_abs_tie {
            let ratio = self.max_abs_tie / tie.abs();
            self.scaled_squares *= ratio * ratio;
            if let Some(mean) = &mut self.scaled_mean {
                *mean *= ratio;
            }
            self.max_abs_tie = tie.abs();
        }
        if self.max_abs_tie > 0. {
            let normalized = tie / self.max_abs_tie;
            if let Some(mean) = &mut self.scaled_mean {
                // Welford variance in scaled coordinates avoids both cancellation
                // and squaring very small or very large times directly.
                let delta = normalized - *mean;
                *mean += delta / self.arrivals as f64;
                self.scaled_squares = delta.mul_add(normalized - *mean, self.scaled_squares);
            } else {
                self.scaled_squares = normalized.mul_add(normalized, self.scaled_squares);
            }
        }
    }

    fn scan(
        &mut self,
        r: &mut Recording,
        rows: Range<u64>,
        signal: Input,
        prune: bool,
        mut timing: Option<&mut Timing>,
    ) -> Result<()> {
        if let Some(timing) = timing.as_deref_mut() {
            timing.reset();
        }
        // Clock recovery and transition density must see every discontinuity.
        let prune = prune && timing.is_none();
        if rows.is_empty() {
            return Ok(());
        }
        let time = r.time_column()?;
        // Validate the clock range even for payloads the index can skip.
        if let Some((lo, hi)) = r.min_max(time, rows.clone())? {
            self.clock.fold(lo * self.clock.scale)?;
            self.clock.fold(hi * self.clock.scale)?;
        }
        let mut segments = Segments::new(rows, [Input(Some(time), None), signal, Input::default()]);
        let mut previous = None;
        while let Some(block) = segments.next_block(r, |r, span| {
            if !prune {
                return Ok(true);
            }
            let keep = signal.bounds(r, span, true)?.is_some_and(|(lo, hi)| {
                // Interpolated values stay inside the endpoint hull. A hull
                // wholly beyond an established rail cannot improve any metric.
                !lo.is_finite()
                    || !hi.is_finite()
                    || !((hi < self.opening.threshold && hi <= self.opening.low)
                        || (lo > self.opening.threshold && lo >= self.opening.high))
            });
            if !keep {
                previous = None;
            }
            Ok(keep)
        })? {
            for ((t0, x), (t1, y)) in block {
                let scale = self.clock.scale;
                self.segment(
                    t0 * scale,
                    x[0],
                    t1 * scale,
                    y[0],
                    &mut previous,
                    timing.as_deref_mut(),
                )?;
            }
        }
        Ok(())
    }
}

fn mid_swing(
    r: &mut Recording,
    signal: Input,
    window: &Window,
    runs: Range<u64>,
    prune: bool,
) -> Result<f64> {
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut has_samples = false;
    for run in runs {
        let mut rows = window.rows(r, run)?;
        if rows.is_empty() {
            continue;
        }
        has_samples = true;
        if let (true, Input(Some(col), None)) = (prune, signal) {
            let Some((lo, hi)) = r.min_max(col, rows.clone())? else {
                continue;
            };
            if lo.is_finite() && hi.is_finite() {
                low = low.min(lo);
                high = high.max(hi);
                continue;
            }
        }
        while !rows.is_empty() {
            let end = r.block_end(rows.start).min(rows.end);
            for v in signal
                .samples(r, rows.start..end)?
                .into_iter()
                .filter(|v| v.is_finite())
            {
                low = low.min(v);
                high = high.max(v);
            }
            rows.start = end;
        }
    }
    if !has_samples {
        return Err("empty waveform window".into());
    }
    if low > high {
        return Err("closed eye: no finite probe samples".into());
    }
    if low == high {
        return Err("closed eye: flat trace has no finite threshold crossings".into());
    }
    Ok(low.midpoint(high))
}

fn split_probe(label: &str) -> Result<(&str, Option<&str>)> {
    let mut depth = 0_usize;
    let mut comma = None;
    for (i, c) in label.char_indices() {
        match c {
            '(' => depth += 1,
            ')' => depth = depth.checked_sub(1).ok_or("unmatched ')' in --probe")?,
            ',' if depth == 0 && comma.is_some() => return Err("--probe requires P or P,N".into()),
            ',' if depth == 0 => comma = Some(i),
            _ => {}
        }
    }
    if depth != 0 {
        return Err("unclosed '(' in --probe".into());
    }
    let (p, n) = comma.map_or((label, None), |i| (&label[..i], Some(&label[i + 1..])));
    if p.trim().is_empty() || n.is_some_and(|n| n.trim().is_empty()) {
        return Err("--probe requires P or P,N".into());
    }
    Ok((p.trim(), n.map(str::trim)))
}

pub(super) fn run(flags: &Flags, path: &Path, window: &Window, run: Option<u64>) -> Result<()> {
    let ui = number("--ui", flags.get("--ui").ok_or("missing --ui")?)?;
    if ui <= 0. || ui * 0.5 == 0. {
        return Err("--ui must have a positive, representable half-period".into());
    }
    let phase = flags
        .get("--phase")
        .map(|s| number("--phase", s))
        .transpose()?
        .unwrap_or(0.);
    let label = flags.get("--probe").ok_or("missing --probe")?;
    let (p, n) = split_probe(label)?;
    let mut p = Probe::new(canonical_label(p.into()));
    let mut n = n.map(|s| canonical_label(s.into()));
    let mut wanted = vec!["time_s".into(), p.label.clone()];
    if let Some(n) = &n {
        wanted.push(n.clone());
    } else if let Some(pair) = &p.terminals {
        wanted.extend_from_slice(pair);
    }
    // Keep both candidates through projection. A bare sweep or cosim column
    // takes precedence even when a voltage with the same name was recorded.
    let fallbacks = [bare_voltage(&p.label), n.as_deref().and_then(bare_voltage)];
    wanted.extend(fallbacks.iter().flatten().cloned());
    let mut r = super::open_probes(crate::source_text::open_input_file(path)?, &wanted)?;
    for (name, fallback) in std::iter::once(&mut p.label).chain(&mut n).zip(fallbacks) {
        if let Some(voltage) = fallback {
            // Keep the user's spelling for diagnostics if neither column exists.
            if !r.labels().contains(name) && find_column(&r, &voltage)?.is_some() {
                *name = voltage;
            }
        }
    }
    let signal = match &n {
        Some(n) => Input(terminal(&r, &p.label)?, terminal(&r, n)?),
        None => p.resolve(&r)?,
    };
    let runs = match run {
        Some(i) if i < r.run_count() => i..i + 1,
        Some(i) => return Err(format!("unknown waveform run {i}").into()),
        None => 0..r.run_count(),
    };
    let prune = !flags.contains_key("--no-prune");
    // A directly recorded v(p,n) resolves to one column, even if the
    // recording also contains both terminals.
    let differential = matches!(signal, Input(Some(a), Some(b))
        if !is_ground(&r.labels()[a]) && !is_ground(&r.labels()[b]));
    // Recover the statistical symbol clock independently of the decision
    // level. Off-center crossings of slow edges can be over half a UI apart.
    let statistical = flags.get("--mode").is_some_and(|m| m == "statistical");
    let decision = flags
        .get("--threshold")
        .map(|s| number("--threshold", s))
        .transpose()?;
    let clock_level = match decision {
        Some(v) if !statistical => v,
        _ if differential => 0.,
        _ => mid_swing(&mut r, signal, window, runs.clone(), prune)?,
    };
    let threshold = decision.unwrap_or(clock_level);
    let mut eye = Eye::new(Clock::new(ui, phase), clock_level);
    if !flags.contains_key("--cdr") {
        // Find the circular mean before assigning bit indices, measuring dwells
        // or counting repeated transitions. This pass needs no stored edges.
        eye.phase_sum = Some((0., 0.));
        eye.opening.center(clock_level);
        for run in runs.clone() {
            let rows = window.rows(&mut r, run)?;
            eye.scan(&mut r, rows, signal, prune, None)?;
        }
        let (sin, cos) = eye.phase_sum.take().unwrap();
        if statistical && sin.hypot(cos) <= 1e-10 {
            return Err("ambiguous statistical eye clock phase".into());
        }
        eye.clock.offset = (sin.atan2(cos) / std::f64::consts::TAU) * eye.clock.ui;
        eye.opening = Opening::new(threshold);
        eye.scaled_mean = Some(0.);
    }
    match flags.get("--mode").map(String::as_str) {
        Some("statistical") => {
            return statistical::run(flags, &mut r, signal, window, runs, eye.clock, threshold)
        }
        Some(_) => return Err("--mode requires statistical".into()),
        None if ["--modulation", "--rj", "--dj"]
            .iter()
            .any(|k| flags.contains_key(*k)) =>
        {
            return Err("statistical options require --mode statistical".into())
        }
        None => {}
    }
    let mut timing = Timing::new(flags, ui, threshold)?;
    let mut has_samples = false;
    for run in runs {
        let rows = window.rows(&mut r, run)?;
        has_samples |= !rows.is_empty();
        eye.scan(&mut r, rows, signal, prune, timing.as_mut())?;
    }
    if !has_samples {
        return Err("empty waveform window".into());
    }
    let (ui_hat, extra) = match timing {
        Some(timing) => timing.report(ui, &eye)?,
        None => (ui, String::new()),
    };
    if eye.arrivals == 0 {
        return Err("closed eye: no finite threshold crossings".into());
    }
    if !eye.opening.low.is_finite() || !eye.opening.high.is_finite() {
        return Err("closed eye: both rails must be observed at the UI center".into());
    }
    let width = eye.width(ui_hat);
    let height = eye.opening.high - eye.opening.low;
    if width <= 0. || height <= 0. {
        return Err("closed eye: waveform reaches the threshold at the UI center".into());
    }
    if !height.is_finite() {
        return Err("eye height exceeds the finite voltage range".into());
    }
    let pp = eye.jitter_pp();
    let rms = (eye.scaled_squares / eye.arrivals as f64).sqrt() * eye.max_abs_tie / eye.clock.scale;
    if !width.is_finite() || !pp.is_finite() || !rms.is_finite() {
        return Err("eye width or jitter exceeds the finite time range".into());
    }
    writeln!(crate::outcome::stdout(), "{{{}\"probe\":{},\"ui\":{ui},\"phase\":{phase},\"threshold\":{threshold},\"crossings\":{},\"eye_width\":{width},\"eye_height\":{height},\"jitter_pp\":{pp},\"jitter_rms\":{rms}{extra}}}", crate::JSON_V1_PREFIX, quoted(label), eye.arrivals)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::super::tests::four_way;
    use super::*;
    use std::fs::File;
    use zams_cli::xwf2::Writer;

    #[test]
    fn four_way_endpoint_fold_bits() {
        four_way(|case, baseline| {
            let ui = [1., 0.1, 97e-12, 1e-310, 1e305][case % 5];
            let clock = Clock::new(ui, (case / 5) as f64 * (ui * 0.125));
            let mut previous = None;
            let mut result = Vec::new();
            let mut left = -0.;
            for k in -32..=32 {
                let center = (f64::from(k) + 0.5).mul_add(clock.ui, clock.phase);
                for right in [center.next_down(), center, center, center.next_up()] {
                    let (a, b) = if baseline {
                        (clock.fold(left).unwrap(), clock.fold(right).unwrap())
                    } else {
                        clock.fold_pair(left, right, &mut previous).unwrap()
                    };
                    result.push([a, b].map(|f| (f.edge, f.tie.to_bits())));
                    left = right;
                }
                // Force a miss at the adjacent representable time.
                left = left.next_up();
            }
            result
        });
    }

    #[test]
    fn four_way_eye_scan_bits() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("eye.xwf2");
        let mut w = Writer::new(
            File::create(&path)?,
            &["time_s".into(), "P".into(), "N".into()],
        )?;
        let row = |i: usize| {
            let t = (i / 2) as f64 * 0.025;
            let level = if i == 8183 {
                f64::NAN
            } else {
                [-1., -0.75, 0., 1., 0.875][(i / 3) % 5]
            };
            [t, level, (i % 3) as f64 * 0.03125]
        };
        for i in 0..8250 {
            w.row(&row(i))?;
        }
        w.finish()?;
        four_way(|case, baseline| {
            let mut eye = Eye::new(Clock::new(0.1, case as f64 * 0.003), 0.);
            let start = 8120 + case;
            if baseline {
                // Replay the original rows without retaining folds between segments.
                for i in start..8250 {
                    let [t0, p, n] = row(start.max(i - 1));
                    let [t1, q, m] = row(i);
                    eye.segment(t0, p - n, t1, q - m, &mut None, None).unwrap();
                }
            } else {
                let mut r = Recording::open(File::open(&path).unwrap()).unwrap();
                eye.scan(
                    &mut r,
                    start as u64..8250,
                    Input(Some(1), Some(2)),
                    case.is_multiple_of(2),
                    None,
                )
                .unwrap();
            }
            let o = eye.opening;
            assert!(eye.arrivals > 0);
            (
                eye.arrivals,
                [
                    o.low,
                    o.high,
                    o.occupied.0,
                    o.occupied.1,
                    eye.ties.0,
                    eye.ties.1,
                    eye.max_abs_tie,
                    eye.scaled_squares,
                ]
                .map(f64::to_bits),
            )
        });
        Ok(())
    }

    #[test]
    fn trailing_nan_does_not_mask_an_unresolvable_clock_index() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("eye.xwf2");
        // Project an unchecked clock column to exercise recordings with gaps in time.
        let mut w = Writer::new(File::create(&path)?, &["clock".into(), "P".into()])?;
        for row in [[0., 0.], [1e30, f64::NAN], [f64::NAN, 0.]] {
            w.row(&row)?;
        }
        w.finish()?;
        let mut r =
            Recording::open_projected_by(File::open(path)?, &["time_s".into(), "P".into()], |s| {
                if s == "clock" {
                    "time_s".into()
                } else {
                    s
                }
            })?;
        for prune in [false, true] {
            let mut eye = Eye::new(Clock::new(1., 0.), 0.);
            let err = eye
                .scan(&mut r, 0..3, Input(Some(1), None), prune, None)
                .unwrap_err();
            assert!(err.to_string().contains("clock resolution"));
        }
        Ok(())
    }
}
