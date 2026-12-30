//! Piecewise-linear comparison on a common time domain. All cursors move
//! forward, including the two ends of the sliding tolerance window.
use super::{Crossings, Errors, Options, Range, Recording, Result, Window};
use std::collections::VecDeque;
use zams_cli::crossing_contract::{
    crossing_coordinate, crossings, validate_axis, ArcKind, Direction,
};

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
        validate_axis(&times).map_err(|e| format!("{e} in run {run}"))?;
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
        let mut i = a.partition_point(|&t| t <= start);
        let mut j = b.partition_point(|&t| t <= start);
        let mut grid = vec![start];
        // Each trace brackets both bounds, even if the requested window
        // is wholly inside one segment. Keep distinct adjacent floats.
        loop {
            let time = a[i].min(b[j]);
            if time >= end {
                break;
            }
            grid.push(time);
            i += usize::from(a[i] == time);
            j += usize::from(b[j] == time);
        }
        grid.push(end);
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
    minima: VecDeque<usize>,
    maxima: VecDeque<usize>,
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

    // i is the first knot at or after t. Exchanging the axes of a linear
    // crossing preserves the same interpolation as a recorded FIND AT.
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
        self.at(t, self.center)
    }

    // A continuous linear spline attains every value between its extrema.
    // These are at the two interpolated cuts or an interior knot. Monotone
    // queues retain only candidates that can win a future window.
    fn closest(&mut self, start: f64, end: f64, target: f64) -> f64 {
        while self.times[self.left] < start {
            self.left += 1;
        }
        self.right = self.right.max(self.left);
        while self.times[self.right] < end {
            let v = self.values[self.right];
            while self.minima.back().is_some_and(|&i| self.values[i] >= v) {
                self.minima.pop_back();
            }
            while self.maxima.back().is_some_and(|&i| self.values[i] <= v) {
                self.maxima.pop_back();
            }
            self.minima.push_back(self.right);
            self.maxima.push_back(self.right);
            self.right += 1;
        }
        for queue in [&mut self.minima, &mut self.maxima] {
            while queue.front().is_some_and(|&i| i < self.left) {
                queue.pop_front();
            }
        }
        let a = self.at(start, self.left);
        let b = self.at(end, self.right);
        let mut lo = a.min(b);
        let mut hi = a.max(b);
        if let Some(&i) = self.minima.front() {
            lo = lo.min(self.values[i]);
        }
        if let Some(&i) = self.maxima.front() {
            hi = hi.max(self.values[i]);
        }
        target.clamp(lo, hi)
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
        let mut left = crossings(a.times, a.values, level, None)?.filter(in_window);
        for edge in crossings(b.times, b.values, level, None)?.filter(in_window) {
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
                if ttol == 0. {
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
