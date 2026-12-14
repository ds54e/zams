#[path = "checkpoint.rs"]
mod checkpoint;
use super::{PassiveModel, Through};
use crate::{error, Complex64 as C, Node, Result};
use std::collections::VecDeque;
use std::sync::{Arc, Mutex};

#[derive(Debug)]
struct Cell {
    end: f64,
    values: Vec<f64>,
    integral: Vec<f64>,
}

#[derive(Clone, Debug, Default)]
struct History {
    // Snapshots share the window until their next commit. Forking the deque
    // copies only references to immutable cells.
    cells: Arc<VecDeque<Arc<Cell>>>,
}
impl History {
    fn push(&mut self, start: f64, end: f64, values: Vec<f64>) {
        let cells = Arc::make_mut(&mut self.cells);
        let integral = values
            .iter()
            .enumerate()
            .map(|(i, &v)| cells.back().map_or(0., |p| p.integral[i]) + (end - start) * v)
            .collect();
        cells.push_back(Arc::new(Cell {
            end,
            values,
            integral,
        }));
    }

    fn prune(&mut self, cutoff: f64) {
        let cells = Arc::make_mut(&mut self.cells);
        while cells.front().is_some_and(|c| c.end < cutoff) {
            cells.pop_front();
        }
    }

    // Oldest cell whose right edge lies strictly after t, or the tail when
    // t is the accepted endpoint. Callers handle the constant prehistory.
    fn at(&self, t: f64) -> Option<usize> {
        let last = self.cells.len().checked_sub(1)?;
        Some(self.cells.partition_point(|c| c.end <= t).min(last))
    }
    // Interpolate a smooth launch on its actual, generally nonuniform mesh.
    // The two neighboring second divided differences give the cubic correction
    // to the chord. Avoid spanning jumps or rounding off a piecewise-linear
    // corner where only one of the neighboring slopes changes.
    fn launch(&self, k: usize, j: usize, u: f64) -> f64 {
        let cell = &self.cells[k];
        let left = cell.values[j + 2];
        let right = cell.values[j];
        let chord = left + u * (right - left);
        if k == 0 || k + 1 == self.cells.len() || left == right {
            return chord;
        }
        let prev = &self.cells[k - 1];
        let next = &self.cells[k + 1];
        if prev.values[j] != left
            || next.values[j + 2] != right
            || prev.values[j + 2] == left
            || next.values[j] == right
        {
            return chord;
        }
        let h = cell.end - prev.end;
        let before = prev.end - k.checked_sub(2).map_or(0., |i| self.cells[i].end);
        let after = next.end - cell.end;
        // A very short neighbor can magnify endpoint roundoff on a
        // nonuniform mesh. Keep the chord on poorly conditioned stencils.
        if before.min(after) < h / 8. {
            return chord;
        }
        let slope = (right - left) / h;
        let a = (slope - (left - prev.values[j + 2]) / before) / (before + h);
        let b = ((next.values[j] - right) / after - slope) / (h + after);
        if a.abs().max(b.abs()) > 8. * a.abs().min(b.abs()) {
            return chord;
        }
        let w = (before + u * h) / (before + h + after);
        chord - u * (1. - u) * h * h * ((1. - w) * a + w * b)
    }

    fn average_part(&self, lo: f64, hi: f64, port: usize, initial: f64, h: f64) -> f64 {
        if hi <= lo {
            return 0.;
        }
        let pre = (hi.min(0.) - lo.min(0.)) / h * initial;
        if hi <= 0. {
            return pre;
        }
        let lo = lo.max(0.);
        let Some(a) = self.at(lo) else {
            return pre;
        };
        let b = self.at(hi).unwrap();
        if a == b {
            return pre + (hi - lo) / h * self.cells[a].values[port];
        }
        let prev = &self.cells[b - 1];
        let sum = (self.cells[a].end - lo) * self.cells[a].values[port]
            + (prev.integral[port] - self.cells[a].integral[port])
            + (hi - prev.end) * self.cells[b].values[port];
        pre + sum / h
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Affine {
    pub bias: Vec<f64>,
    pub gain: Vec<f64>,
}
impl Affine {
    fn zero(n: usize) -> Self {
        Self {
            bias: vec![0.; n],
            gain: vec![0.; n * n],
        }
    }
    fn eval(&self, u: &[f64]) -> Vec<f64> {
        self.bias
            .iter()
            .zip(self.gain.chunks_exact(u.len()))
            .map(|(&b, row)| row.iter().zip(u).fold(b, |s, (a, x)| s + a * x))
            .collect()
    }
}
#[derive(Clone, Copy, Debug)]
enum WaveRule {
    Held,
    Linear,
    Trapezoidal { energy_step: f64 },
}

#[derive(Debug)]
struct Trial {
    end: f64,
    rule: WaveRule,
    output: Affine,
    subcells: Vec<(f64, Affine)>,
    states: Vec<C>,
    slopes: Vec<C>,
}

impl Through {
    // Internal waves are scaled by the junction transmission coefficient.
    // With external incident u and reflected y, the lossless junction gives
    // a = u - rho y, b = y - rho u for the native incident and reflected waves.
    fn incident(self, u: &[f64], y: &[f64]) -> Vec<f64> {
        u.iter()
            .zip(y)
            .map(|(u, y)| u - self.mismatch * y)
            .collect()
    }
}

impl PassiveModel {
    fn local_resonator(&self) -> bool {
        self.rlgc.is_none()
            && self.delays.iter().all(|&t| t == 0.)
            && self.modes.iter().any(|m| m.pole.im != 0.)
    }

    fn delay_window(&self) -> Option<(f64, f64)> {
        self.through.map(|line| (line.td, line.td)).or_else(|| {
            self.transport_taps()
                .map(|(td, taps)| (td, taps.last().unwrap().0))
        })
    }
}

/// An accepted scattering trajectory. Clones share immutable model, state
/// arrays and delay history. Each branch retains its own delay window.
#[derive(Clone, Debug)]
pub struct WaveState {
    model: Arc<PassiveModel>,
    time: f64,
    supplied_energy: f64,
    states: Arc<[C]>,
    input: History,
    core: History,
    initial_input: Arc<[f64]>,
    initial_output: Arc<[f64]>,
    last_output: Arc<[f64]>,
    last_input: Arc<[f64]>,
}
impl WaveState {
    pub fn new(model: Arc<PassiveModel>) -> Self {
        let zero = vec![0.; model.ports()];
        Self::steady(model, &zero)
    }
    fn steady(model: Arc<PassiveModel>, u: &[f64]) -> Self {
        let y: Arc<[f64]> = model
            .dc_scattering()
            .chunks_exact(u.len())
            .map(|row| row.iter().zip(u).map(|(r, v)| r.re * v).sum())
            .collect();
        let native = model.through.map(|line| line.incident(u, &y));
        let states = model
            .modes
            .iter()
            .flat_map(|m| {
                native
                    .as_deref()
                    .unwrap_or(u)
                    .iter()
                    .map(|&v| C::new(m.pole.re * v, 0.) / m.pole)
            })
            .collect();
        Self {
            model,
            time: 0.,
            supplied_energy: 0.,
            states,
            input: History::default(),
            core: History::default(),
            initial_input: u.into(),
            initial_output: y.clone(),
            last_output: y,
            last_input: u.into(),
        }
    }
    pub fn time(&self) -> f64 {
        self.time
    }
    /// Sum of accepted incident minus reflected wave energy in joules.
    pub fn supplied_energy(&self) -> f64 {
        self.supplied_energy
    }
    /// Hold incident power waves constant on (time,end], returning the mean
    /// reflected waves on that interval. Discrete supplied energy is
    /// h (||incident||² - ||reflected||²), in joules.
    pub fn advance(&mut self, end: f64, incident: &[f64]) -> Result<Vec<f64>> {
        if !end.is_finite()
            || end <= self.time
            || incident.len() != self.model.ports()
            || incident.iter().any(|v| !v.is_finite())
        {
            return Err(error("invalid wave step"));
        }
        self.model.require_transient()?;
        let trial = self.trial(end, false);
        self.commit(&trial, incident)?;
        Ok(self.last_output.to_vec())
    }

    fn transport_trial(
        &self,
        taps: &[super::segmented::WaveTap],
        end: f64,
        endpoints: bool,
    ) -> Trial {
        let h = end - self.time;
        let mut output = Affine::zero(2);
        for &(delay, r, t) in taps {
            let mut bias = [0.; 2];
            let mut gain = 0.;
            if delay == 0. {
                gain = 1.;
            } else if end < delay || (end == delay && end != self.time) {
                bias.copy_from_slice(&self.initial_input);
            } else if !endpoints {
                // WaveState::advance holds the launch constant on each cell
                // and returns the mean received wave over the current cell.
                gain = ((h - delay) / h).max(0.);
                for (j, b) in bias.iter_mut().enumerate() {
                    *b = self.input.average_part(
                        self.time - delay,
                        (end - delay).min(self.time),
                        j,
                        self.initial_input[j],
                        h,
                    );
                }
            } else if end > self.time + delay {
                gain = ((end - (self.time + delay)) / h).clamp(0., 1.);
                for (j, b) in bias.iter_mut().enumerate() {
                    *b = (1. - gain) * self.last_input[j];
                }
            } else {
                // Compare arrivals before subtracting times. Each interval
                // stores its end-left and start-right launch, including jumps.
                let cells = &self.input.cells;
                let right = end == self.time;
                let k = cells.partition_point(|c| {
                    let arrival = c.end + delay;
                    arrival < end || (right && arrival == end)
                });
                if let Some(cell) = cells.get(k) {
                    let start = if k == 0 { 0. } else { cells[k - 1].end };
                    let u = ((end - (start + delay)) / (cell.end - start)).clamp(0., 1.);
                    for (j, b) in bias.iter_mut().enumerate() {
                        *b = if cell.end + delay == end {
                            cell.values[j]
                        } else if self.model.rlgc.is_some() {
                            self.input.launch(k, j, u)
                        } else {
                            cell.values[j + 2] + u * (cell.values[j] - cell.values[j + 2])
                        };
                    }
                } else {
                    bias.copy_from_slice(&self.last_input);
                }
            }
            for j in 0..2 {
                output.bias[j] += r * bias[j] + t * bias[1 - j];
                output.gain[3 * j] += r * gain;
                output.gain[1 + j] += t * gain;
            }
        }
        Trial {
            end,
            rule: if endpoints {
                WaveRule::Linear
            } else {
                WaveRule::Held
            },
            output,
            subcells: vec![],
            states: vec![],
            slopes: vec![],
        }
    }

    fn dispersive_trial(&self, line: Through, end: f64) -> Trial {
        let h = end - self.time;
        let rho = line.mismatch;
        let mut states = Vec::with_capacity(self.states.len());
        let mut slopes = Vec::with_capacity(self.states.len());
        let mut output = Affine::zero(2);
        let mut launch = Affine::zero(2);
        let mut reflection = self.model.direct[0];
        let mut transmission = self.model.direct[1];
        // Both paths share the same midpoint states. Only the through
        // component enters history, so a local reflection never waits for td.
        for (m, pair) in self.model.modes.iter().zip(self.states.as_chunks::<2>().0) {
            let inv = C::new(1., 0.) / (C::new(1., 0.) - m.pole * (0.5 * h));
            let force = inv * (-m.pole.re * 0.5 * h);
            let mult = if m.pole.im == 0. { 1. } else { 2. };
            reflection += mult * (m.residue[0] * force).re;
            transmission += mult * (m.residue[1] * force).re;
            for (j, &state) in pair.iter().enumerate() {
                let base = state * inv;
                states.push(base * 2. - state);
                slopes.push(force * 2.);
                output.bias[j] += mult * (m.residue[0] * base).re;
                launch.bias[1 - j] += mult * (m.residue[1] * base).re;
            }
        }
        for i in 0..2 {
            launch.gain[1 + i] = transmission;
            let j = 1 - i;
            let initial = line.dc * (self.initial_input[j] - rho * self.initial_output[j]);
            output.bias[i] += if end <= line.td {
                initial
            } else {
                self.core.average_part(
                    self.time - line.td,
                    (end - line.td).min(self.time),
                    i,
                    initial,
                    h,
                )
            };
        }
        // A public WaveState step can exceed the whole flight time.
        let overlap = ((h - line.td) / h).max(0.);
        let cross = overlap * transmission;
        // Eliminate the reference junction: (I + rho S)y = (rho I + S)u + bias.
        let a = 1. + rho * reflection;
        let b = rho * cross;
        let det = a * a - b * b;
        let bias = [
            output.bias[0] + overlap * launch.bias[0],
            output.bias[1] + overlap * launch.bias[1],
        ];
        for i in 0..2 {
            output.bias[i] = (a * bias[i] - b * bias[1 - i]) / det;
            output.gain[3 * i] = (a * (rho + reflection) - b * cross) / det;
            output.gain[1 + i] = (a * cross - b * (rho + reflection)) / det;
        }
        Trial {
            end,
            rule: WaveRule::Held,
            output,
            subcells: vec![(end, launch)],
            states,
            slopes,
        }
    }

    // Correct the bilinear frequency shift at this pair's oscillation
    // frequency. Above pi/4, join tan(a) to the unwarped angle at pi/2
    // with a monotone cubic, matching both values and slopes. This never
    // evaluates tan near its singularity.
    fn resonant_step(pole: C, h: f64) -> f64 {
        use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
        let a = pole.im * (0.5 * h);
        if a == 0. || a >= FRAC_PI_2 {
            return h;
        }
        if a <= FRAC_PI_4 {
            return h * (a.tan() / a);
        }
        // At pi/4 the excess tan(a) - a is 1 - pi/4 with slope 1.
        // Its double zero at pi/2 restores the ordinary step smoothly.
        let u = (a - FRAC_PI_4) / FRAC_PI_4;
        let excess = (1. - FRAC_PI_4 + (2. - FRAC_PI_4) * u) * (1. - u).powi(2);
        h * (1. + excess / a)
    }

    // Apply the same positive modal step to the state and incident wave:
    // (1 - p k)x1 = (1 + p k)x0 - Re(p) k (u0 + u1), k = step/2.
    // For Re(p) < 0 the propagation factor stays inside the unit disk.
    fn resonant_trial(&self, end: f64) -> Trial {
        let h = end - self.time;
        // Bounded realness applies to the sum of residues evaluated at
        // one s = (2/step) (z-1)/(z+1). Warping individual terms can
        // destroy their cancellation. A lone pair can still align its notch.
        let energy_step = match self.model.modes.as_slice() {
            [m] => Self::resonant_step(m.pole, h),
            _ => h,
        };
        let n = self.model.ports();
        let mut output = Affine::zero(n);
        output.gain.copy_from_slice(&self.model.direct);
        let mut states = Vec::with_capacity(self.states.len());
        let mut slopes = Vec::with_capacity(self.states.len());
        for (m, x) in self.model.modes.iter().zip(self.states.chunks_exact(n)) {
            let z = m.pole * (0.5 * energy_step);
            let one = C::new(1., 0.);
            let inv = one / (one - z);
            let propagate = inv * 2. - one;
            let force = inv * -z.re;
            let mult = if m.pole.im == 0. { 1. } else { 2. };
            for (j, &state) in x.iter().enumerate() {
                let base = propagate * state + force * self.last_input[j];
                states.push(base);
                slopes.push(force);
                for i in 0..n {
                    let k = i * n + j;
                    output.bias[i] += mult * (m.residue[k] * base).re;
                    output.gain[k] += mult * (m.residue[k] * force).re;
                }
            }
        }
        Trial {
            end,
            rule: WaveRule::Trapezoidal { energy_step },
            output,
            subcells: vec![],
            states,
            slopes,
        }
    }

    fn trial(&self, end: f64, endpoints: bool) -> Trial {
        if endpoints && self.model.local_resonator() {
            return self.resonant_trial(end);
        }
        if let Some(line) = self.model.through {
            return self.dispersive_trial(line, end);
        }
        if let Some((_, taps)) = self.model.transport_taps() {
            return self.transport_trial(taps, end, endpoints);
        }
        let h = end - self.time;
        let model = &self.model;
        let n = model.ports();
        let mut output = Affine::zero(n);
        let mut cuts = vec![end];
        for (i, &tau) in model.delays.iter().enumerate() {
            let lo = self.time - tau;
            let hi = end - tau;
            // Avoid subtracting two nearly equal flight times when a very
            // short first step lies entirely in the constant prehistory.
            output.bias[i] = if end <= tau {
                self.initial_output[i]
            } else {
                self.core
                    .average_part(lo, hi.min(self.time), i, self.initial_output[i], h)
            };
            // Preserve true wave discontinuities across both delay operators.
            // Averages at a coarse mesh edge would smear the wave backwards
            // and allow two cascaded delays to respond before flight time.
            if tau > self.time && tau < end {
                cuts.push(tau);
            }
            if tau > 0. {
                if let Some(k) = self.input.at(hi) {
                    for cell in self.input.cells.range(..=k).rev() {
                        let edge = cell.end + tau;
                        if edge <= self.time {
                            break;
                        }
                        if edge < end {
                            cuts.push(edge);
                        }
                    }
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut states = self.states.to_vec();
        let mut slopes = vec![C::default(); states.len()];
        let mut subcells = vec![];
        let mut left = self.time;
        for right in cuts {
            let dt = right - left;
            let mut bias = vec![0.; n];
            let mut gain = vec![0.; n];
            for (j, &tau) in model.delays.iter().enumerate() {
                // Compare right edges in the unshifted clock, including the
                // exact representable landing at t+tau.
                if right <= tau {
                    bias[j] = self.initial_input[j];
                } else if left >= self.time + tau {
                    gain[j] = 1.;
                } else {
                    let t = (left - tau) + dt * 0.5;
                    bias[j] = self
                        .input
                        .at(t)
                        .map_or(self.initial_input[j], |k| self.input.cells[k].values[j]);
                }
            }
            let mut cell = Affine::zero(n);
            for (i, row) in model.direct.chunks_exact(n).enumerate() {
                for (j, &d) in row.iter().enumerate() {
                    cell.bias[i] += d * bias[j];
                    cell.gain[i * n + j] = d * gain[j];
                }
            }
            // x_mid = (x_left + h B u/2)/(1-h p/2);
            // x_right = 2 x_mid - x_left, y = C x_mid + D u.
            // The midpoint storage identity holds independently for each h.
            for (k, m) in model.modes.iter().enumerate() {
                let inv = C::new(1., 0.) / (C::new(1., 0.) - m.pole * (0.5 * dt));
                let force = inv * (-m.pole.re * 0.5 * dt);
                let mult = if m.pole.im == 0. { 1. } else { 2. };
                for j in 0..n {
                    let idx = k * n + j;
                    let base = states[idx] * inv + force * bias[j];
                    let slope = slopes[idx] * inv + force * gain[j];
                    states[idx] = base * 2. - states[idx];
                    slopes[idx] = slope * 2. - slopes[idx];
                    for i in 0..n {
                        let r = m.residue[i * n + j];
                        cell.bias[i] += mult * (r * base).re;
                        cell.gain[i * n + j] += mult * (r * slope).re;
                    }
                }
            }
            for (i, &tau) in model.delays.iter().enumerate() {
                let fraction = ((end - tau).min(right) - (self.time - tau).max(left)).max(0.) / h;
                output.bias[i] += fraction * cell.bias[i];
                for j in 0..n {
                    output.gain[i * n + j] += fraction * cell.gain[i * n + j];
                }
            }
            subcells.push((right, cell));
            left = right;
        }
        Trial {
            end,
            rule: WaveRule::Held,
            output,
            subcells,
            states,
            slopes,
        }
    }
    fn commit(&mut self, trial: &Trial, u: &[f64]) -> Result<()> {
        let y = trial.output.eval(u);
        let native = self.model.through.map(|line| line.incident(u, &y));
        let incident = native.as_deref().unwrap_or(u);
        let states: Vec<_> = trial
            .states
            .iter()
            .zip(&trial.slopes)
            .zip(incident.iter().cycle())
            .map(|((&b, &m), &v)| b + m * v)
            .collect();
        let cells: Vec<_> = trial
            .subcells
            .iter()
            .map(|(t, law)| (*t, law.eval(incident)))
            .collect();
        // The trapezoidal state increment is driven by the mean wave.
        // Delayed ramps integrate the square of the linear launch segment.
        let mean_square = |left: f64, right: f64, initial: f64| {
            let a = left - initial;
            let b = right - initial;
            match trial.rule {
                WaveRule::Held => b * b,
                WaveRule::Linear => (a * a + a * b + b * b) / 3.,
                WaveRule::Trapezoidal { .. } => (0.5 * (a + b)).powi(2),
            }
        };
        let power: f64 = (0..u.len())
            .map(|i| {
                mean_square(self.last_input[i], u[i], self.initial_input[i])
                    - mean_square(self.last_output[i], y[i], self.initial_output[i])
            })
            .sum();
        let dt = match trial.rule {
            WaveRule::Trapezoidal { energy_step } => energy_step,
            _ => trial.end - self.time,
        };
        let energy = self.supplied_energy + dt * power;
        if !energy.is_finite()
            || states.iter().any(|v| !v.is_finite())
            || y.iter()
                .chain(cells.iter().flat_map(|(_, v)| v))
                .any(|v| !v.is_finite())
        {
            return Err(error("nonfinite passive channel state"));
        }
        let mut left = self.time;
        for (t, v) in cells {
            self.core.push(left, t, v);
            left = t;
        }
        if let Some(line) = self.model.through {
            self.core.prune(trial.end - line.td);
        } else if let Some((_, taps)) = self.model.transport_taps() {
            let delay = taps.last().unwrap().0;
            let mut launches = u.to_vec();
            launches.extend_from_slice(&self.last_input);
            self.input.push(self.time, trial.end, launches);
            // Retain the start time of the preceding secant as well as
            // the interval bracketing the oldest tap.
            let cells = Arc::make_mut(&mut self.input.cells);
            while cells.len() > 3 && cells[2].end + delay < trial.end {
                cells.pop_front();
            }
        } else if !matches!(trial.rule, WaveRule::Trapezoidal { .. }) {
            self.input.push(self.time, trial.end, u.to_vec());
            let max_delay = self.model.delays.iter().copied().fold(0., f64::max);
            let cutoff = trial.end - max_delay;
            self.input.prune(cutoff);
            self.core.prune(cutoff);
        }
        self.last_input = u.into();
        self.last_output = y.into();
        self.states = states.into();
        self.time = trial.end;
        self.supplied_energy = energy;
        Ok(())
    }
}

/// The branch unknowns are incident waves. Power-wave states integrate joules
/// directly. Legacy common-impedance voltage waves divide by Z0 for joules.
#[derive(Clone, Debug)]
pub(crate) struct Channel {
    pub waves: Arc<[Node]>,
    state: WaveState,
    // Keep the construction grid for fresh runs and pre-refinement disk images.
    original_model: Arc<PassiveModel>,
    steady: bool,
    // Launch times, kept through their last arrival. A continuous corner
    // travels on the ballistic front; a jump also excites every echo tap.
    corners: Arc<VecDeque<f64>>,
    jumps: Arc<VecDeque<f64>>,
    energy_divisor: f64,
    // Memoize the affine law for repeated Newton iterations. Only this
    // accepted state's trial is cached, never simulator or native arena data.
    cache: Arc<Mutex<Option<Arc<Trial>>>>,
}
impl Channel {
    pub fn new(waves: Vec<Node>, energy_divisor: f64, model: Arc<PassiveModel>) -> Self {
        Self {
            waves: waves.into(),
            original_model: model.clone(),
            state: WaveState::new(model),
            steady: true,
            corners: Default::default(),
            jumps: Default::default(),
            energy_divisor,
            cache: Default::default(),
        }
    }
    fn at(&self, time: f64) -> Arc<Trial> {
        let mut cache = self.cache.lock().unwrap();
        if let Some(t) = cache.as_ref().filter(|t| t.end == time) {
            return t.clone();
        }
        let t = Arc::new(self.state.trial(time, true));
        *cache = Some(t.clone());
        t
    }
    pub fn stamp(&self, time: f64, dc: bool, mut f: impl FnMut(&Affine)) {
        let n = self.waves.len();
        if dc || self.steady {
            f(&Affine {
                bias: vec![0.; n],
                gain: self.dc_gain(),
            });
        } else if time > self.state.time || self.state.model.transport_taps().is_some() {
            f(&self.at(time).output);
        } else {
            let mut law = Affine::zero(n);
            law.bias.copy_from_slice(&self.state.last_output);
            for (i, &di) in self.state.model.delays.iter().enumerate() {
                for (j, &dj) in self.state.model.delays.iter().enumerate() {
                    if di + dj == 0. || (i == j && self.state.model.through.is_some()) {
                        let mut d = self.state.model.direct[i * n + j];
                        if let Some(line) = self.state.model.through {
                            d = (line.mismatch + d) / (1. + line.mismatch * d);
                        }
                        law.gain[i * n + j] = d;
                        law.bias[i] -= d * self.state.last_input[j];
                    }
                }
            }
            f(&law);
        }
    }
    pub fn supplied_energy(&self) -> f64 {
        self.state.supplied_energy() / self.energy_divisor
    }
    pub(crate) fn flight_time(&self) -> Option<f64> {
        self.state.model.delay_window().map(|(td, _)| td)
    }
    pub(crate) fn fit_band_hz(&self) -> Option<f64> {
        self.state.model.fit_band_hz()
    }
    pub(crate) fn prepare_band(&mut self, hz: f64, pulse_band: f64) -> Result<()> {
        if let Some(model) = self.original_model.refine_band(hz, pulse_band)? {
            self.state = WaveState::new(model);
        } else if let Some(band) = self.fit_band_hz().filter(|&band| hz > band) {
            return Err(error(format!("out-of-band RLGC transient: source bandwidth {hz:e} Hz exceeds rational fit bandwidth of {band:e} Hz (automatic LTRA band is 2/td)")));
        }
        Ok(())
    }
    pub(crate) fn accept_jump(&mut self, x: &[f64]) {
        if let Some(line) = self.state.model.through {
            if self
                .waves
                .iter()
                .zip(&self.state.last_input[..])
                .any(|(p, &v)| x[p.0] != v)
            {
                self.launch_corner(self.state.time, line.td);
            }
        } else if self.flight_time().is_some() || self.state.model.local_resonator() {
            let u: Vec<_> = self.waves.iter().map(|p| x[p.0]).collect();
            if !self.state.model.local_resonator()
                && u.as_slice() != self.state.last_input.as_ref()
                && self.jumps.back() != Some(&self.state.time)
            {
                Arc::make_mut(&mut self.jumps).push_back(self.state.time);
            }
            self.state.last_output = self.at(self.state.time).output.eval(&u).into();
            self.state.last_input = u.into();
            self.cache = Default::default();
        }
    }

    fn next_echo(&self, after: f64) -> Option<f64> {
        let (_, taps) = self.state.model.transport_taps()?;
        let taps = &taps[taps.partition_point(|tap| tap.0 == 0.)..];
        self.jumps
            .iter()
            .filter_map(|&launch| {
                taps.get(taps.partition_point(|tap| launch + tap.0 <= after))
                    .map(|tap| launch + tap.0)
            })
            .min_by(f64::total_cmp)
    }

    pub(crate) fn jump_arrives(&self, time: f64) -> bool {
        self.next_echo(time.next_down()) == Some(time)
    }

    pub(crate) fn next_break(&self, after: f64) -> Option<f64> {
        let td = self.flight_time()?;
        self.corners
            .get(self.corners.partition_point(|&t| t + td <= after))
            .map(|&t| t + td)
            .into_iter()
            .chain(self.next_echo(after))
            .min_by(f64::total_cmp)
    }

    fn launch_corner(&mut self, t: f64, td: f64) {
        if self
            .corners
            .back()
            .is_none_or(|last| (t + td).to_bits().saturating_sub((last + td).to_bits()) > 4)
        {
            Arc::make_mut(&mut self.corners).push_back(t);
        }
    }

    pub fn dc_gain(&self) -> Vec<f64> {
        self.state
            .model
            .dc_scattering()
            .iter()
            .map(|z| z.re)
            .collect()
    }
    pub fn scattering(&self, hz: f64) -> Result<Vec<C>> {
        self.state.model.frequency_scattering(hz)
    }
    pub fn require_transient(&self) -> Result<()> {
        self.state.model.require_transient()
    }
    /// Independent noise amplitudes on the incident-wave equation rows.
    /// Power waves use kT directly. Legacy voltage waves multiply the PSD by Z0.
    pub fn noise_modes(&self, scattering: &[C], temperature: f64) -> Result<Vec<Vec<C>>> {
        let amplitude =
            (crate::device::BOLTZMANN * temperature).sqrt() * self.energy_divisor.sqrt();
        super::noise::bosma_modes(scattering, self.waves.len(), amplitude)
    }
    pub fn reset(&mut self, dc: bool) {
        self.state = WaveState::new(self.original_model.clone());
        self.steady = dc;
        self.corners = Default::default();
        self.jumps = Default::default();
        self.cache = Default::default();
    }
    pub fn initialize(&mut self, dc: bool, x: &[f64]) {
        if dc {
            let u: Vec<_> = self.waves.iter().map(|p| x[p.0]).collect();
            self.state = WaveState::steady(self.state.model.clone(), &u);
        } else {
            self.accept_jump(x);
        }
        if let Some(td) = self.flight_time() {
            self.launch_corner(0., td);
        }
        self.steady = false;
    }
    pub fn accept(
        &mut self,
        step: &crate::DenseStep,
        source_corner: bool,
        previous_source: bool,
        tolerances: [f64; 3],
    ) -> Result<()> {
        let time = step.end;
        let t = self.at(time);
        let u: Vec<_> = self.waves.iter().map(|p| step.last[p.0]).collect();
        if let Some(line) = self.state.model.through {
            // Rational histories hold interval means. Secant changes on a
            // nonuniform mesh are not evidence of new launch discontinuities.
            if source_corner {
                self.launch_corner(time, line.td);
            }
            while self.corners.front().is_some_and(|&t| t + line.td < time) {
                Arc::make_mut(&mut self.corners).pop_front();
            }
        } else if let Some((td, taps)) = self.state.model.transport_taps() {
            let max_delay = taps.last().unwrap().0;
            // Detect changes in the accepted incident wave, including the
            // start of a ramp received from a previous channel. The flight
            // time step bound lets the following secant identify its corner.
            let previous_corner =
                previous_source || self.next_break(step.start.next_down()) == Some(step.start);
            let cells = &self.state.input.cells;
            let changed = cells.back().is_some_and(|c| {
                let start = cells.iter().rev().nth(1).map_or(0., |p| p.end);
                let h = time - self.state.time;
                let span = c.end - start;
                u.iter().enumerate().any(|(j, &v)| {
                    let old = (c.values[j] - c.values[j + 2]) / span;
                    let new = (v - self.state.last_input[j]) / h;
                    let scale = v
                        .abs()
                        .max(self.state.last_input[j].abs())
                        .max(c.values[j + 2].abs());
                    let tol = if previous_corner {
                        0.
                    } else {
                        tolerances[2] + tolerances[0] * (new.abs().max(old.abs()) * h.min(span))
                    };
                    let previous_curvature = cells.len().checked_sub(2).map_or(0., |k| {
                        let p = &cells[k];
                        let left = k.checked_sub(1).map_or(0., |i| cells[i].end);
                        let previous_span = p.end - left;
                        let previous = (p.values[j] - p.values[j + 2]) / previous_span;
                        (old - previous).abs() / (previous_span + span)
                    });
                    let curvature =
                        2. * step.curvature(self.waves[j]).max(previous_curvature) * (h + span);
                    ((new - old).abs() - curvature) * h.min(span) > tol + 64. * f64::EPSILON * scale
                })
            });
            if changed {
                self.launch_corner(self.state.time, td);
            }
            if source_corner {
                self.launch_corner(time, td);
            }
            while self.corners.front().is_some_and(|&t| t + td < time) {
                Arc::make_mut(&mut self.corners).pop_front();
            }
            while self.jumps.front().is_some_and(|&t| t + max_delay < time) {
                Arc::make_mut(&mut self.jumps).pop_front();
            }
        }
        self.state.commit(&t, &u)?;
        self.cache = Default::default();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_pair_prewarps_its_own_frequency_and_real_poles_keep_mesh_time() -> Result<()> {
        let poles = [C::new(-0.1, 6.), C::new(-0.2, 2.), C::new(-3., 0.)];
        // Each single-mode realization can prewarp independently.
        let h = 0.2;
        for p in poles {
            let model = PassiveModel::from_modes(
                vec![0.],
                vec![0.],
                vec![crate::passive::Mode {
                    pole: p,
                    residue: vec![C::new(0.1, 0.)],
                }],
            )?;
            let mut waves = WaveState::new(Arc::new(model));
            let trial = waves.resonant_trial(h);
            waves.commit(&trial, &[1.])?;
            let state = waves.states[0];
            let k = if p.im == 0. {
                h / 2.
            } else {
                (p.im * h / 2.).tan() / p.im
            };
            let expected = C::new(-p.re * k, 0.) / (C::new(1., 0.) - p * k);
            assert!((state - expected).abs() < 1e-15, "{p:?} {state:?}");
        }
        Ok(())
    }

    #[test]
    fn mixed_poles_share_a_passive_bilinear_map() -> Result<()> {
        use crate::passive::Mode;
        // An attenuated all-pass. Its real and conjugate terms are
        // individually large, so their relative phase matters.
        let model = Arc::new(PassiveModel::from_modes(
            vec![0.],
            vec![0.99],
            vec![
                Mode {
                    pole: C::new(-1., 0.),
                    residue: vec![C::new(-9.9, 0.)],
                },
                Mode {
                    pole: C::new(-1., 1.),
                    residue: vec![C::new(1.98, -5.94)],
                },
            ],
        )?);
        let mut waves = WaveState::new(model.clone());
        // Fourier transform the endpoint impulse response on the unit circle.
        let mut response = [C::default(); 65];
        for k in 0..128 {
            let trial = waves.trial((k + 1) as f64, true);
            waves.commit(&trial, &[f64::from(k == 0)])?;
            assert!(waves.supplied_energy() >= -1e-13);
            for (i, s) in response.iter_mut().enumerate() {
                let phase = -std::f64::consts::PI * (i * k) as f64 / 64.;
                *s += C::new(phase.cos(), phase.sin()) * waves.last_output[0];
            }
        }
        for s in response {
            assert!(
                s.abs() <= 1. && (s.abs() - model.direct[0]).abs() < 1e-12,
                "{s:?}"
            );
        }
        // The old per-pair warp produced gain above 1.4 here.
        let mut waves = WaveState::new(model);
        for k in 1..=100 {
            let trial = waves.trial(k as f64, true);
            waves.commit(&trial, &[(0.8 * k as f64).sin()])?;
            assert!(waves.supplied_energy() >= -1e-13);
        }
        Ok(())
    }

    #[test]
    fn prewarp_is_continuous_and_stable_across_resolution_limit() {
        let p = C::new(-0.1, 4.);
        let h = std::f64::consts::FRAC_PI_2 / p.im;
        let one = C::new(1., 0.);
        let propagate = |dt| {
            let z = p * (0.5 * WaveState::resonant_step(p, dt));
            (one + z) / (one - z)
        };
        for boundary in [h, 2. * h] {
            let left = propagate(boundary * (1. - 1e-10));
            let right = propagate(boundary * (1. + 1e-10));
            assert!((left - right).abs() < 1e-9);
        }
        let mut previous = 0.;
        for k in 1..=256 {
            let dt = h * k as f64 / 32.;
            let step = WaveState::resonant_step(p, dt);
            assert!(step > previous && propagate(dt).abs() < 1.);
            previous = step;
        }
    }

    #[test]
    fn resonant_endpoints_balance_storage_on_nonuniform_steps() -> Result<()> {
        // q'' + 2q' + 17q = u, y = d (u - 4q'). The all-pass part stores
        // 4 (q'² + 17q²), and the attenuator dissipates (1 - d²) u²
        // ahead of it. Exercise both prewarped and unresolved steps.
        let d = 0.99;
        let model = PassiveModel::from_modes(
            vec![0.],
            vec![d],
            vec![crate::passive::Mode {
                pole: C::new(-1., 4.),
                residue: vec![C::new(-2., -0.5) * d],
            }],
        )?;
        let mut waves = WaveState::new(Arc::new(model));
        let mut loss = 0.;
        for (h, u) in [(0.25, 1.), (0.01, -0.3), (1., 0.5), (0.125, 0.), (10., 0.)] {
            let trial = waves.trial(waves.time + h, true);
            let mean = 0.5 * (waves.last_input[0] + u);
            loss +=
                WaveState::resonant_step(waves.model.modes[0].pole, h) * (1. - d * d) * mean * mean;
            waves.commit(&trial, &[u])?;
            let x = waves.states[0];
            let q = x.im / 4.;
            let stored = 4. * d * d * ((x.re - q).powi(2) + 17. * q * q);
            assert!((waves.supplied_energy() - loss - stored).abs() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn only_a_static_matched_pair_uses_the_enforced_through_gain() -> Result<()> {
        let pair =
            |delays, direct: [f64; 4]| PassiveModel::from_modes(delays, direct.to_vec(), vec![]);
        let through = [0., -2., -2., 0.];
        let model = pair(vec![0., 2.], through)?;
        assert!(model.passivity_scale() < 1.);
        let gain = -2. * model.passivity_scale();
        assert_eq!(model.transport_taps(), Some((2., &[(2., 0., gain)][..])));
        let mut waves = WaveState::new(Arc::new(model));
        // The launch fills only one third of the first received interval.
        let mean = waves.advance(3., &[1., 0.])?;
        assert_eq!(mean, [0., gain / 3.]);
        for m in [
            pair(vec![0.; 2], through)?,
            pair(vec![f64::MAX; 2], through)?,
            pair(vec![1.; 2], [0., 0.5, 0.5, 1e-15])?,
            pair(vec![1.; 2], [0., 0.5, 0.4, 0.])?,
            PassiveModel::from_modes(
                vec![1.; 2],
                vec![0., 0.5, 0.5, 0.],
                vec![crate::passive::Mode {
                    pole: C::new(-1., 0.),
                    residue: vec![C::new(0.1, 0.); 4],
                }],
            )?,
        ] {
            assert!(m.transport_taps().is_none());
        }
        Ok(())
    }

    #[test]
    fn channel_corners_merge_on_the_arrival_clock() -> Result<()> {
        let model = PassiveModel::from_modes(vec![0.; 2], vec![0.; 4], vec![])?;
        let mut channel = Channel::new(vec![Node(0), Node(1)], 1., Arc::new(model));
        let td = 8.;
        // These launches are many ULPs apart, but their arrivals differ by
        // only one ULP. A later, resolvable corner must remain distinct.
        let delta = 9_f64.next_up() - 9.;
        for t in [1., 1. + delta, 1. + 8. * delta] {
            channel.launch_corner(t, td);
        }
        assert!(channel.corners.iter().copied().eq([1., 1. + 8. * delta]));
        Ok(())
    }

    #[test]
    fn delay_windows_prune_per_branch_and_preserve_waves_in_flight() -> Result<()> {
        // Port 1 receives half the input on port 0 after a total delay of 3.
        let model = PassiveModel::from_modes(vec![0.5, 2.5], vec![0., 0., 0.5, 0.], vec![])?;
        let mut state = WaveState::new(Arc::new(model));
        for k in 1..=8 {
            state.advance(k.into(), &[k.into(), 0.])?;
        }
        let mut snapshot = state.clone();
        for k in 9..=64 {
            let t = f64::from(k);
            let y = state.advance(t, &[t, 0.])?;
            assert_eq!(y[1], 0.5 * (t - 3.));
            for log in [&state.input, &state.core] {
                assert!(log.cells.front().unwrap().end >= t - 2.5);
                assert_eq!(log.cells.back().unwrap().end, t);
            }
        }
        // The snapshot still carries its original in-flight waves. Newly
        // launched input on this branch reaches port 1 three units later.
        for k in 9..=16 {
            let t = f64::from(k);
            let y = snapshot.advance(t, &[-t, 0.])?;
            let expected = if k <= 11 { t - 3. } else { -(t - 3.) };
            assert_eq!(y[1], 0.5 * expected);
        }
        Ok(())
    }
}
