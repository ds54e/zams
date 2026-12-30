//! Piecewise-linear comparison on a common time domain. All cursors move
//! forward, including the two ends of the sliding tolerance window.
use super::{Crossings, Errors, Options, Range, Recording, Result, Window};
use std::collections::VecDeque;
use zams_cli::crossing_contract::{crossing_coordinate, crossings_on_axis, ArcKind, Direction};

struct Axis {
    rows: Range<u64>,
    times: Vec<f64>,
    start: f64,
    end: f64,
}

impl Axis {
    fn read(r: &mut Recording, run: u64, window: &Window) -> Result<Self> {
        let rows = r.run_rows(run)?;
        let times = r.samples(r.time_column()?, rows.clone())?;
        if times.len() < 2 {
            return Err(format!("need at least two waveform samples in run {run}").into());
        }
        if times.iter().any(|t| !t.is_finite()) || times.windows(2).any(|p| p[0] > p[1]) {
            return Err(
                format!("waveform times must be finite and nondecreasing in run {run}").into(),
            );
        }
        if times[0] == times[times.len() - 1] {
            return Err(format!("need a strictly increasing time interval in run {run}").into());
        }
        let bounds = window.sampled_window(r, run)?;
        let start = bounds.start.unwrap_or(f64::MIN).max(times[0]);
        let end = bounds.end.unwrap_or(f64::MAX).min(times[times.len() - 1]);
        Ok(Self {
            rows,
            times,
            start,
            end,
        })
    }

    fn union(&self, other: &Self, run: u64) -> Result<Vec<f64>> {
        let start = self.start.max(other.start);
        let end = self.end.min(other.end);
        if start >= end {
            return Err(format!("no positive-duration waveform overlap in run {run}").into());
        }
        let (a, b) = (&self.times, &other.times);
        let mut i = a.partition_point(|&t| t < start);
        let mut j = b.partition_point(|&t| t < start);
        let mut grid = Vec::new();
        if a[i] != start && b[j] != start {
            grid.push(start);
        }
        // Pair coincident rows in recording order. Keep the larger count
        // at each time, including jumps on either inclusive window cut.
        loop {
            let x = a.get(i).copied().unwrap_or(f64::INFINITY);
            let y = b.get(j).copied().unwrap_or(f64::INFINITY);
            let time = x.min(y);
            if time > end {
                break;
            }
            grid.push(time);
            i += usize::from(x == time);
            j += usize::from(y == time);
        }
        if grid.last() != Some(&end) {
            grid.push(end);
        }
        Ok(grid)
    }
}

#[derive(Default)]
struct Sweep<'a> {
    times: &'a [f64],
    values: &'a [f64],
    center: usize,
    left: usize,
    right: usize,
    spans: VecDeque<Extrema>,
}

// Each continuous part of the window attains all values between its
// extrema. A jump separates two such parts, leaving a possible gap.
#[derive(Default)]
struct Extrema {
    minima: VecDeque<usize>,
    maxima: VecDeque<usize>,
}

impl Extrema {
    fn push(&mut self, values: &[f64], i: usize) {
        while self.minima.back().is_some_and(|&j| values[j] >= values[i]) {
            self.minima.pop_back();
        }
        while self.maxima.back().is_some_and(|&j| values[j] <= values[i]) {
            self.maxima.pop_back();
        }
        self.minima.push_back(i);
        self.maxima.push_back(i);
    }

    fn expire(&mut self, left: usize) {
        for queue in [&mut self.minima, &mut self.maxima] {
            while queue.front().is_some_and(|&i| i < left) {
                queue.pop_front();
            }
        }
    }
}

impl<'a> Sweep<'a> {
    fn new(axis: &'a Axis, values: &'a [f64], coordinate: bool) -> Result<Option<Self>> {
        // A step declared in only some .alter cases is absent for the
        // entire run in the other cases. Only columns before time_s are axes.
        if coordinate && values.iter().all(|v| v.is_nan()) {
            return Ok(None);
        }
        if values.iter().any(|v| !v.is_finite()) {
            return Err("non-finite sample in aligned waveform".into());
        }
        Ok(Some(Self {
            times: &axis.times,
            values,
            ..Self::default()
        }))
    }

    // i is the selected knot at t or the first one after t. Swapping the
    // axes of a crossing preserves the interpolation used by FIND AT.
    fn at(&self, t: f64, i: usize) -> f64 {
        if self.times[i] == t {
            self.values[i]
        } else {
            crossing_coordinate(
                self.values[i - 1],
                self.values[i],
                self.times[i - 1],
                self.times[i],
                t,
            )
        }
    }

    fn sample(&mut self, t: f64) -> f64 {
        while self.times[self.center] < t {
            self.center += 1;
        }
        let value = self.at(t, self.center);
        // Hold the last value if the other trace has more rows at t.
        if self.times.get(self.center + 1) == Some(&t) {
            self.center += 1;
        }
        value
    }

    // Monotone queues retain only knots that can win a future window.
    fn closest(&mut self, start: f64, end: f64, target: f64) -> f64 {
        while self.times[self.left] < start {
            self.left += 1;
        }
        self.right = self.right.max(self.left);
        while self.right < self.times.len() && self.times[self.right] <= end {
            let i = self.right;
            if self.spans.is_empty()
                || (i > self.left
                    && self.times[i] == self.times[i - 1]
                    && self.values[i] != self.values[i - 1])
            {
                self.spans.push_back(Extrema::default());
            }
            self.spans.back_mut().unwrap().push(self.values, i);
            self.right += 1;
        }
        while let Some(first) = self.spans.front_mut() {
            first.expire(self.left);
            if !first.minima.is_empty() {
                break;
            }
            self.spans.pop_front();
        }
        let a = self.at(start, self.left);
        let b = if self.right > 0 && self.times[self.right - 1] == end {
            self.values[self.right - 1]
        } else {
            self.at(end, self.right)
        };
        if self.spans.is_empty() {
            return target.clamp(a.min(b), a.max(b));
        }
        let mut best = a;
        for (i, span) in self.spans.iter().enumerate() {
            let mut lo = self.values[span.minima[0]];
            let mut hi = self.values[span.maxima[0]];
            if i == 0 {
                lo = lo.min(a);
                hi = hi.max(a);
            }
            if i + 1 == self.spans.len() {
                lo = lo.min(b);
                hi = hi.max(b);
            }
            let value = target.clamp(lo, hi);
            if value == target {
                return target;
            }
            if i == 0 || (value - target).abs() < (best - target).abs() {
                best = value;
            }
        }
        best
    }
}

impl Crossings {
    fn aligned_run(
        &mut self,
        a: &Sweep,
        b: &Sweep,
        level: f64,
        start: f64,
        end: f64,
    ) -> Result<()> {
        // Use the original chords, never an interpolated union knot or the
        // tolerance envelope. A window cut can coincide with an arrival.
        let in_window =
            |c: &zams_cli::crossing_contract::Crossing| (start..=end).contains(&c.t_cross);
        let mut left = crossings_on_axis(a.times, a.values, level, None)?.filter(in_window);
        for edge in crossings_on_axis(b.times, b.values, level, None)?.filter(in_window) {
            let pair = left
                .next()
                .map(|c| (c.t_cross, c.direction == Direction::Rise));
            self.left += u64::from(pair.is_some());
            self.pair(pair, edge.t_cross, edge.direction == Direction::Rise);
        }
        let extra = left.count() as u64;
        self.left += extra;
        self.unmatched |= extra != 0;
        Ok(())
    }
}

pub(super) fn compare(
    left: &mut Recording,
    right: &mut Recording,
    runs: Range<u64>,
    window: &Window,
    pairs: &mut [(usize, usize, Errors)],
    options: &Options,
) -> Result<u64> {
    if pairs.is_empty() {
        return Err("no waveform signals to align".into());
    }
    let ttol = options.ttol.unwrap_or(0.);
    let mut samples = 0;
    for run in runs {
        let x = Axis::read(left, run, window)?;
        let y = Axis::read(right, run, window)?;
        let grid = x.union(&y, run)?;
        let (start, end) = (grid[0], grid[grid.len() - 1]);
        samples += grid.len() as u64;
        for (c, d, errors) in &mut *pairs {
            let values_a = left.samples(*c, x.rows.clone())?;
            let values_b = right.samples(*d, y.rows.clone())?;
            let a = Sweep::new(&x, &values_a, *c < left.time_column()?)?;
            let b = Sweep::new(&y, &values_b, *d < right.time_column()?)?;
            let (mut a, mut b) = match (a, b) {
                (Some(a), Some(b)) => (a, b),
                (None, None) => continue,
                _ => {
                    // A missing coordinate cannot match a finite one at any time.
                    for &t in &grid {
                        errors.observe([(values_a[0], values_b[0])], t, options.atol, options.rtol);
                    }
                    continue;
                }
            };
            let (mut low, mut high) = (f64::MAX, f64::MIN);
            for &t in &grid {
                let (u, v) = (a.sample(t), b.sample(t));
                low = low.min(u).min(v);
                high = high.max(u).max(v);
                if ttol == 0. || u == v {
                    errors.observe([(u, v)], t, options.atol, options.rtol);
                } else {
                    let lo = (t - ttol).max(start);
                    let hi = (t + ttol).min(end);
                    // Both directions matter. A narrow spike on either side
                    // must not disappear behind a nearby baseline sample.
                    let residuals = [(u, b.closest(lo, hi, u)), (v, a.closest(lo, hi, v))];
                    errors.observe(residuals, t, options.atol, options.rtol);
                }
            }
            // A quiet overlap has no meaningful midpoint. Even the chord
            // entering the window can otherwise register a spurious arrival.
            let level = match options.level {
                Some(level) => level,
                None if high - low <= ArcKind::Tran.roundoff(low.abs().max(high.abs())) => continue,
                None => low.midpoint(high),
            };
            errors.crossings.aligned_run(&a, &b, level, start, end)?;
        }
    }
    Ok(samples)
}
