#[path = "checkpoint.rs"]
mod checkpoint;
use super::{PassiveModel, Through};
use crate::detmath;
use crate::{error, Complex64 as C, Node, Result};
use std::collections::VecDeque;
use std::ops::Range;
use std::sync::{Arc, Mutex, MutexGuard};

use super::MAX_PORTS;

#[derive(Debug)]
struct Cell<'a> {
    end: f64,
    values: &'a [f64],
    integral: &'a [f64],
}

// Search only the end times. Each matching row stores the values followed
// by their running integrals, both in port order.
#[derive(Debug)]
struct FlatLog {
    width: usize,
    ends: Vec<f64>,
    rows: Vec<f64>,
}

impl FlatLog {
    fn with_capacity(width: usize, count: usize) -> Option<Self> {
        if !(1..=MAX_PORTS).contains(&width) {
            return None;
        }
        let words = count.checked_mul(2 * width)?;
        let mut ends = Vec::new();
        let mut rows = Vec::new();
        ends.try_reserve_exact(count).ok()?;
        rows.try_reserve_exact(words).ok()?;
        Some(Self { width, ends, rows })
    }

    fn offset(&self, index: usize) -> usize {
        // All indices come from ends. Every append and decode bounds the
        // corresponding full row before publishing its end time.
        index
            .checked_mul(2 * self.width)
            .expect("valid flat log index")
    }

    fn append(&mut self, start: f64, end: f64, values: &[f64]) -> Result<()> {
        let n = self.width;
        if !(1..=MAX_PORTS).contains(&n) || values.len() != n {
            return Err(error("invalid passive history width"));
        }
        let base = self.rows.len();
        self.rows.reserve(2 * n);
        self.rows.extend_from_slice(values);
        for (i, &v) in values.iter().enumerate() {
            let previous = if base == 0 {
                0.
            } else {
                self.rows[base - n + i]
            };
            self.rows.push(previous + (end - start) * v);
        }
        self.ends.push(end);
        Ok(())
    }
}

// Only the live range belongs to a snapshot. The leading branch can append
// to the shared tail. A branch replaying an older prefix detaches on write.
#[derive(Clone, Debug)]
struct History {
    log: Arc<Mutex<FlatLog>>,
    range: Range<usize>,
}

impl History {
    fn new(width: usize) -> Self {
        Self::from_log(FlatLog {
            width,
            ends: Vec::new(),
            rows: Vec::new(),
        })
    }

    fn from_log(log: FlatLog) -> Self {
        Self {
            range: 0..log.ends.len(),
            log: Arc::new(Mutex::new(log)),
        }
    }

    fn read(&self) -> Window<'_> {
        Window {
            log: self.log.lock().unwrap(),
            range: self.range.clone(),
        }
    }

    fn push(&mut self, start: f64, end: f64, values: &[f64]) -> Result<()> {
        // Amortize moving the live rows over at least as many expired rows.
        // Leave some slack for short windows shared across every step.
        let compact = self.range.start >= self.range.len().max(16)
            || (self.range.is_empty() && self.range.start != 0);
        let compact_in_place = compact && Arc::get_mut(&mut self.log).is_some();
        let mut log = self.log.lock().unwrap();
        let rows = || log.offset(self.range.start)..log.offset(self.range.end);
        if compact_in_place {
            let rows = rows();
            log.rows.copy_within(rows.clone(), 0);
            log.rows.truncate(rows.len());
            log.ends.copy_within(self.range.clone(), 0);
            log.ends.truncate(self.range.len());
            self.range = 0..log.ends.len();
        } else if self.range.end != log.ends.len() || compact {
            let rows = rows();
            let mut live = FlatLog::with_capacity(log.width, self.range.len() + 1)
                .ok_or_else(|| error("invalid passive history size"))?;
            live.ends.extend_from_slice(&log.ends[self.range.clone()]);
            live.rows.extend_from_slice(&log.rows[rows]);
            drop(log);
            live.append(start, end, values)?;
            *self = Self::from_log(live);
            return Ok(());
        }
        log.append(start, end, values)?;
        self.range.end += 1;
        Ok(())
    }

    fn prune(&mut self, cutoff: f64) {
        let log = self.log.lock().unwrap();
        while self.range.start < self.range.end && log.ends[self.range.start] < cutoff {
            self.range.start += 1;
        }
    }

    fn prune_launches(&mut self, delay: f64, end: f64) {
        // Retain the start of the preceding secant and the interval
        // bracketing the oldest tap, comparing on the arrival clock.
        let log = self.log.lock().unwrap();
        while self.range.len() > 3 && log.ends[self.range.start + 2] + delay < end {
            self.range.start += 1;
        }
    }
}

struct Window<'a> {
    log: MutexGuard<'a, FlatLog>,
    range: Range<usize>,
}

impl Window<'_> {
    // The left limit at the start of cell k is the previous endpoint.
    fn left_limit<'a>(&'a self, k: usize, initial: &'a [f64]) -> (f64, &'a [f64]) {
        if k == 0 {
            (0., initial)
        } else {
            let prev = self.cell(k - 1);
            (prev.end, prev.values)
        }
    }

    // Land on the incoming limit, then use the outgoing interval when
    // projecting the event at the same time. Compare on the arrival clock.
    fn arrival_cell(&self, end: f64, delay: f64, right: bool) -> usize {
        self.ends()
            .partition_point(|&t| t + delay < end || (right && t + delay == end))
    }

    // Interpolate from the start-right launch to the end-left launch.
    // The returned gain is the fraction belonging to the current trial.
    fn linear_flight<'a>(
        &'a self,
        now: f64,
        end: f64,
        delay: f64,
        k: usize,
        (start, left, right): (f64, &'a [f64], &'a [f64]),
    ) -> (f64, impl Iterator<Item = f64> + 'a) {
        let next = (k < self.ends().len()).then(|| self.cell(k));
        let gain = if end > now + delay {
            ((end - (now + delay)) / (end - now)).min(1.)
        } else {
            0.
        };
        let bias = right.iter().enumerate().map(move |(j, &v)| {
            if end < delay || (end == delay && end != now) {
                left[j]
            } else if let Some(cell) = &next {
                if cell.end + delay == end {
                    cell.values[j]
                } else {
                    let u = ((end - (start + delay)) / (cell.end - start)).clamp(0., 1.);
                    v + u * (cell.values[j] - v)
                }
            } else {
                (1. - gain) * v
            }
        });
        (gain, bias)
    }

    fn ends(&self) -> &[f64] {
        &self.log.ends[self.range.clone()]
    }

    fn cell(&self, k: usize) -> Cell<'_> {
        let end = self.ends()[k];
        let base = self.log.offset(self.range.start + k);
        let n = self.log.width;
        let (values, integral) = self.log.rows[base..base + 2 * n].split_at(n);
        Cell {
            end,
            values,
            integral,
        }
    }

    // Oldest cell whose right edge lies strictly after t, or the tail when
    // t is the accepted endpoint. Callers handle the constant prehistory.
    fn at(&self, t: f64) -> Option<usize> {
        let last = self.ends().len().checked_sub(1)?;
        Some(self.ends().partition_point(|&end| end <= t).min(last))
    }
    // Interpolate a smooth launch on its actual, generally nonuniform mesh.
    // The two neighboring second divided differences give the cubic correction
    // to the chord. Avoid spanning jumps or rounding off a piecewise-linear
    // corner where only one of the neighboring slopes changes.
    fn launch(&self, k: usize, j: usize, u: f64) -> f64 {
        let cell = self.cell(k);
        let left = cell.values[j + 2];
        let right = cell.values[j];
        let chord = left + u * (right - left);
        if k == 0 || k + 1 == self.ends().len() || left == right {
            return chord;
        }
        let prev = self.cell(k - 1);
        let next = self.cell(k + 1);
        if prev.values[j] != left
            || next.values[j + 2] != right
            || prev.values[j + 2] == left
            || next.values[j] == right
        {
            return chord;
        }
        let h = cell.end - prev.end;
        let before = prev.end - k.checked_sub(2).map_or(0., |i| self.ends()[i]);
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
        let first = self.cell(a);
        if a == b {
            return pre + (hi - lo) / h * first.values[port];
        }
        let prev = self.cell(b - 1);
        let (from, to) = (first.integral[port], prev.integral[port]);
        let inner = to - from;
        let left = (first.end - lo) * first.values[port];
        let right = (hi - prev.end) * self.cell(b).values[port];
        // The running integrals carry roundoff on their own scale. When the
        // difference is tiny on that scale, sum the cells it spans instead.
        // Successive steps sample adjacent intervals, so this stays linear.
        // The cells can cancel each other, or the partial ones at the edges.
        // Integrals that cancel to zero say nothing about their own scale.
        if inner.abs() <= detmath::sqrt(f64::EPSILON) * from.abs().max(to.abs()) {
            let cells = (a + 1..b)
                .map(|k| (self.ends()[k] - self.ends()[k - 1]) * self.cell(k).values[port]);
            let terms = std::iter::once(left).chain(cells).chain([right]);
            return pre + crate::circuit::compensated_sum(terms) / h;
        }
        pre + (left + inner + right) / h
    }

    // Stored part of the mean over a delayed step, up to the accepted time.
    // Both shifted edges are rounded, so their distance can differ from the
    // step. Weight stored and new cells by the interval actually sampled, or
    // a constant wave would change level.
    fn delayed_part(&self, (lo, hi): (f64, f64), now: f64, port: usize, initial: f64) -> f64 {
        if hi > lo {
            self.average_part(lo, hi.min(now), port, initial, hi - lo)
        } else {
            // The edges rounded together, at or before the current time.
            self.at(hi).map_or(initial, |k| self.cell(k).values[port])
        }
    }
}

// Share of a delayed step that samples the wave launched after now. It
// complements Window::delayed_part, which covers a collapsed interval alone.
fn new_part((lo, hi): (f64, f64), now: f64) -> f64 {
    if hi > lo {
        (hi - now).max(0.) / (hi - lo)
    } else {
        0.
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
        self.values(u).collect()
    }

    fn values<'a>(&'a self, u: &'a [f64]) -> impl Iterator<Item = f64> + 'a {
        self.bias
            .iter()
            .zip(self.gain.chunks_exact(u.len()))
            .map(move |(&b, row)| row.iter().zip(u).fold(b, |s, (a, x)| s + a * x))
    }
}
#[derive(Clone, Copy, Debug)]
enum WaveRule {
    Held,
    Projected,
    Filtered,
    Linear,
    Theta { energy_step: f64, theta: f64 },
}

#[derive(Clone, Debug)]
struct Trial {
    end: f64,
    rule: WaveRule,
    output: Affine,
    subcells: Vec<(f64, Affine)>,
    states: Vec<C>,
    slopes: Vec<C>,
}

// Private scratch for WaveState::advance without delay planes. Only the
// inverse, slopes and dense gain survive a change of accepted state at fixed h.
#[derive(Clone, Debug)]
struct HeldStep {
    h: f64,
    factors: Vec<(C, C)>,
    trial: Trial,
    next: Vec<C>,
}

impl HeldStep {
    fn new(model: &PassiveModel) -> Self {
        let n = model.ports();
        let count = n * model.modes.len();
        Self {
            h: 0.,
            factors: vec![(C::default(), C::default()); model.modes.len()],
            trial: Trial {
                end: 0.,
                rule: WaveRule::Held,
                output: Affine::zero(n),
                subcells: vec![],
                states: vec![C::default(); count],
                slopes: vec![C::default(); count],
            },
            next: Vec::with_capacity(count),
        }
    }

    fn prepare(&mut self, state: &WaveState, end: f64) {
        let model = &state.model;
        let n = model.ports();
        let h = end - state.time;
        let trial = &mut self.trial;
        trial.end = end;
        let law = &mut trial.output;
        // One subcell, unit overlap. Keep the two affine parts separate
        // through the residue sums, even though the incident wave is known.
        if self.h == 0. || (!model.modes.is_empty() && self.h.to_bits() != h.to_bits()) {
            self.h = h;
            law.gain.copy_from_slice(&model.direct);
            for (k, m) in model.modes.iter().enumerate() {
                let inv = C::new(1., 0.) / (C::new(1., 0.) - m.pole * (0.5 * h));
                let force = inv * (-m.pole.re * 0.5 * h);
                self.factors[k] = (inv, force * 0.);
                let slope = C::default() * inv + force;
                trial.slopes[k * n..][..n].fill(slope * 2.);
                let mult = if m.pole.im == 0. { 1. } else { 2. };
                for (g, &r) in law.gain.iter_mut().zip(&m.residue) {
                    *g += mult * (r * slope).re;
                }
            }
            // The held output accumulates onto a zero matrix (+0 + -0).
            for g in &mut law.gain {
                *g += 0.;
            }
        }
        law.bias.fill(0.);
        for (k, m) in model.modes.iter().enumerate() {
            let (inv, offset) = self.factors[k];
            let old = &state.states[k * n..][..n];
            let base = &mut trial.states[k * n..][..n];
            for (b, &x) in base.iter_mut().zip(old) {
                *b = x * inv + offset;
            }
            let mult = if m.pole.im == 0. { 1. } else { 2. };
            for (b, row) in law.bias.iter_mut().zip(m.residue.chunks_exact(n)) {
                for (&r, &x) in row.iter().zip(base.iter()) {
                    *b += mult * (r * x).re;
                }
            }
            for (b, &x) in base.iter_mut().zip(old) {
                *b = *b * 2. - x;
            }
        }
    }
}

impl Through {
    // Internal waves are scaled by the junction transmission coefficient.
    // With external incident u and reflected y, the lossless junction gives
    // a = u - rho y, b = y - rho u for the native incident and reflected waves.
    fn incident(self, u: &[f64], y: &[f64]) -> [f64; 2] {
        std::array::from_fn(|j| u[j] - self.mismatch * y[j])
    }
}

impl PassiveModel {
    fn delayed_nport(&self) -> bool {
        self.rlgc.is_none()
            && self.through.is_none()
            && self.transport_taps().is_none()
            && self.delays.iter().any(|&v| v > 0.)
    }

    fn static_flight(&self) -> Option<f64> {
        let td = self.delays[0];
        (self.modes.is_empty() && self.delayed_nport() && self.delays.iter().all(|&d| d == td))
            .then_some(2. * td)
    }

    // Interpolate each launch at its full path delay, including for a
    // pole-free core. Each input feeds all output rows (and one shared
    // state per pole), so every active path from it must agree. Retain
    // projected waves for unequal reflection paths.
    fn interpolated_flights(&self) -> Option<Arc<[f64]>> {
        if let Some(td) = self.static_flight() {
            return Some(vec![td; self.ports()].into());
        }
        if !self.delayed_nport() {
            return None;
        }
        let mut flights = vec![0.; self.ports()];
        for (i, j, td) in self.active_paths() {
            if i == j || td == 0. || !td.is_finite() || (flights[j] != 0. && flights[j] != td) {
                return None;
            }
            flights[j] = td;
        }
        flights.iter().any(|&td| td > 0.).then(|| flights.into())
    }

    fn active_paths(&self) -> impl Iterator<Item = (usize, usize, f64)> + '_ {
        let n = self.ports();
        (0..n * n)
            .filter(|&k| {
                self.direct[k] != 0. || self.modes.iter().any(|m| m.residue[k] != C::default())
            })
            .map(move |k| (k / n, k % n, self.delays[k / n] + self.delays[k % n]))
    }

    fn arrival_delays(&self) -> Vec<f64> {
        let mut delays = Vec::new();
        if self.delayed_nport() && self.static_flight().is_none() {
            delays.extend(
                self.active_paths()
                    .filter_map(|(_, _, td)| (td > 0. && td.is_finite()).then_some(td)),
            );
            delays.sort_by(f64::total_cmp);
            delays.dedup_by(|a, b| a.to_bits().abs_diff(b.to_bits()) <= 4);
        }
        delays
    }

    fn local_resonator(&self) -> bool {
        // Undelayed rational RLGC fits also need the port and modal state
        // at the same endpoint. Dispersive throughs have their own flight.
        self.through.is_none() && self.delays.iter().all(|&t| t == 0.) && !self.modes.is_empty()
    }

    fn input_width(&self) -> usize {
        // Two-port flights store the end-left input and start-right launch.
        if self.through.is_some() || self.transport_taps().is_some() {
            4
        } else {
            self.ports()
        }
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
    flights: Option<Arc<[f64]>>,
    input: History,
    core: History,
    initial_input: Arc<[f64]>,
    initial_output: Arc<[f64]>,
    last_output: Arc<[f64]>,
    last_input: Arc<[f64]>,
    held: Option<Arc<HeldStep>>,
    // Newton may stamp the same model many times before initialization.
    dc: std::sync::OnceLock<Arc<Affine>>,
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
        let incident = native.as_ref().map_or(u, |a| a);
        let states = model
            .modes
            .iter()
            .flat_map(|m| incident.iter().map(|&v| C::new(m.pole.re * v, 0.) / m.pole))
            .collect();
        let ports = model.ports();
        let input_width = model.input_width();
        Self {
            flights: model.interpolated_flights(),
            model,
            time: 0.,
            supplied_energy: 0.,
            states,
            input: History::new(input_width),
            core: History::new(ports),
            initial_input: u.into(),
            initial_output: y.clone(),
            last_output: y,
            last_input: u.into(),
            held: None,
            dc: Default::default(),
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
        if self.model.rlgc.is_none()
            && self.model.through.is_none()
            && self.model.delays.iter().all(|&d| d == 0.)
        {
            let mut work = self
                .held
                .take()
                .unwrap_or_else(|| Arc::new(HeldStep::new(&self.model)));
            let step = Arc::make_mut(&mut work);
            step.prepare(self, end);
            let result = self.commit_into(&step.trial, incident, &mut step.next);
            self.held = result.is_ok().then_some(work);
            return result;
        }
        let trial = self.trial(end, false);
        self.commit(&trial, incident)
    }

    fn transport_sample(&self, input: &Window<'_>, k: usize, end: f64, delay: f64) -> [f64; 2] {
        if k == input.ends().len() {
            return [self.last_input[0], self.last_input[1]];
        }
        let cell = input.cell(k);
        let start = if k == 0 { 0. } else { input.ends()[k - 1] };
        let u = ((end - (start + delay)) / (cell.end - start)).clamp(0., 1.);
        std::array::from_fn(|j| {
            if cell.end + delay <= end {
                cell.values[j]
            } else if self.model.rlgc.is_some() {
                input.launch(k, j, u)
            } else {
                cell.values[j + 2] + u * (cell.values[j] - cell.values[j + 2])
            }
        })
    }

    fn transport_trial(
        &self,
        taps: &[super::segmented::WaveTap],
        end: f64,
        endpoints: bool,
        echo_limit: f64,
    ) -> Trial {
        let h = end - self.time;
        let mut output = Affine::zero(2);
        let input = self.input.read();
        let front = self.model.segmented().map(|s| s.td);
        for &(delay, r, t) in taps {
            let mut bias = [0.; 2];
            let mut gain = 0.;
            // Secondary echoes on the section clock may straddle a single
            // landing by roundoff. Select the same side for the whole group,
            // keeping the ballistic front and the interpolation time exact.
            let limit = if Some(delay) == front {
                end
            } else {
                echo_limit
            };
            if delay == 0. {
                gain = 1.;
            } else if limit < delay || (limit == delay && end != self.time) {
                bias.copy_from_slice(&self.initial_input);
            } else if !endpoints {
                // WaveState::advance holds the launch constant on each cell
                // and returns the mean received wave over the current cell.
                let shifted = (self.time - delay, end - delay);
                gain = new_part(shifted, self.time);
                for (j, b) in bias.iter_mut().enumerate() {
                    *b = input.delayed_part(shifted, self.time, j, self.initial_input[j]);
                }
            } else if limit > self.time + delay {
                gain = ((end - (self.time + delay)) / h).clamp(0., 1.);
                for (j, b) in bias.iter_mut().enumerate() {
                    *b = (1. - gain) * self.last_input[j];
                }
            } else {
                // Compare arrivals before subtracting times. Each interval
                // stores its end-left and start-right launch, including jumps.
                let k = input.arrival_cell(limit, delay, end == self.time);
                bias = self.transport_sample(&input, k, end, delay);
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

    // The core stores transmitted waves in receiving-port order. At a
    // jump the modal state is continuous, so only D21 times the change in
    // native incident wave can change the launch. Each input row pairs the
    // native wave at the end of a cell with the launch at its start.
    fn dispersive_knot(
        &self,
        line: Through,
        core: &Window<'_>,
        k: usize,
    ) -> (f64, [f64; 2], [f64; 2]) {
        let initial = line.incident(&self.initial_input, &self.initial_output);
        let pre = [line.dc * initial[1], line.dc * initial[0]];
        let (start, left) = core.left_limit(k, &pre);
        let left = [left[0], left[1]];
        let input = self.input.read();
        let right = if let Some(&next) = core.ends().get(k) {
            // Older checkpoints have only the left limits in core.
            input
                .ends()
                .binary_search_by(|t| t.total_cmp(&next))
                .map_or(left, |i| {
                    let c = input.cell(i);
                    [c.values[2], c.values[3]]
                })
        } else {
            // The interval after the latest jump has not been committed
            // yet. This also covers a cold launch at time zero.
            let after = line.incident(&self.last_input, &self.last_output);
            let before = match input.ends().len().checked_sub(1) {
                Some(i) => &input.cell(i).values[..2],
                None if start == 0. => &initial,
                None => &after,
            };
            std::array::from_fn(|i| {
                let j = 1 - i;
                left[i] + self.model.direct[1] * (after[j] - before[j])
            })
        };
        (start, left, right)
    }

    fn dispersive_trial(&self, line: Through, end: f64, endpoints: bool) -> Trial {
        let h = end - self.time;
        let rho = line.mismatch;
        let mut states = Vec::with_capacity(self.states.len());
        let mut slopes = Vec::with_capacity(self.states.len());
        let mut output = Affine::zero(2);
        let mut launch = Affine::zero(2);
        let mut reflection = self.model.direct[0];
        let mut transmission = self.model.direct[1];
        let old = line.incident(&self.last_input, &self.last_output);
        // Both paths share the same bilinear states. Only the through
        // component enters history, so a local reflection never waits for td.
        for (m, pair) in self.model.modes.iter().zip(self.states.as_chunks::<2>().0) {
            let inv = C::new(1., 0.) / (C::new(1., 0.) - m.pole * (0.5 * h));
            let force = inv * (-m.pole.re * 0.5 * h);
            let mult = if m.pole.im == 0. { 1. } else { 2. };
            reflection += mult * (m.residue[0] * force).re;
            transmission += mult * (m.residue[1] * force).re;
            for (j, &state) in pair.iter().enumerate() {
                let mid = state * inv;
                let base = if endpoints {
                    mid * 2. - state + force * old[j]
                } else {
                    mid
                };
                states.push(if endpoints { base } else { mid * 2. - state });
                slopes.push(if endpoints { force } else { force * 2. });
                output.bias[j] += mult * (m.residue[0] * base).re;
                launch.bias[1 - j] += mult * (m.residue[1] * base).re;
            }
        }
        let core = self.core.read();
        launch.gain[1..3].fill(transmission);
        let overlap = if endpoints {
            let k = core.arrival_cell(end, line.td, end == self.time);
            let (start, left, right) = self.dispersive_knot(line, &core, k);
            let (gain, received) =
                core.linear_flight(self.time, end, line.td, k, (start, &left, &right));
            for (v, wave) in output.bias.iter_mut().zip(received) {
                *v += wave;
            }
            gain
        } else {
            // A public WaveState step holds its input and may span the flight.
            let shifted = (self.time - line.td, end - line.td);
            let pre = line.incident(&self.initial_input, &self.initial_output);
            for (i, wave) in output.bias.iter_mut().enumerate() {
                let initial = line.dc * pre[1 - i];
                *wave += if end <= line.td {
                    initial
                } else {
                    core.delayed_part(shifted, self.time, i, initial)
                };
            }
            new_part(shifted, self.time)
        };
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
            rule: if endpoints {
                WaveRule::Linear
            } else {
                WaveRule::Held
            },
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
            return h * (detmath::tan(a) / a);
        }
        // At pi/4 the excess tan(a) - a is 1 - pi/4 with slope 1.
        // Its double zero at pi/2 restores the ordinary step smoothly.
        let u = (a - FRAC_PI_4) / FRAC_PI_4;
        let excess = (1. - FRAC_PI_4 + (2. - FRAC_PI_4) * u) * detmath::powi(1. - u, 2);
        h * (1. + excess / a)
    }

    // Apply the same positive modal step to the state and incident wave:
    // (1 - p k)x1 = (1 + p k)x0 - Re(p) k (u0 + u1), k = step/2.
    // For Re(p) < 0 the propagation factor stays inside the unit disk.
    fn resonant_trial(&self, end: f64) -> Trial {
        self.driven_trial(end, &self.last_input, 0.5)
    }

    // Use one theta rule for all residues, including the incident wave.
    // For theta >= 1/2 the common map remains passive. A lone pair can
    // still prewarp its notch except on a backward Euler restart.
    fn driven_trial(&self, end: f64, previous: &[f64], theta: f64) -> Trial {
        let h = end - self.time;
        let energy_step = match self.model.modes.as_slice() {
            [m] if theta != 1. => Self::resonant_step(m.pole, h),
            _ => h,
        };
        let ratio = (1. - theta) / theta;
        let n = self.model.ports();
        let mut output = Affine::zero(n);
        output.gain.copy_from_slice(&self.model.direct);
        let mut states = Vec::with_capacity(self.states.len());
        let mut slopes = Vec::with_capacity(self.states.len());
        for (m, x) in self.model.modes.iter().zip(self.states.chunks_exact(n)) {
            let z = m.pole * (theta * energy_step);
            let one = C::new(1., 0.);
            let inv = one / (one - z);
            let propagate = inv * (1. + ratio) - one * ratio;
            let force = inv * -z.re;
            let mult = if m.pole.im == 0. { 1. } else { 2. };
            let start = states.len();
            for (j, &state) in x.iter().enumerate() {
                let base = propagate * state + force * (ratio * previous[j]);
                states.push(base);
                slopes.push(force);
            }
            // Read contiguous residue rows without reordering the sum over inputs.
            for (i, row) in m.residue.chunks_exact(n).enumerate() {
                let gain = &mut output.gain[i * n..][..n];
                let mut bias = output.bias[i];
                for ((&r, &base), g) in row.iter().zip(&states[start..]).zip(gain) {
                    bias += mult * (r * base).re;
                    *g += mult * (r * force).re;
                }
                output.bias[i] = bias;
            }
        }
        Trial {
            end,
            rule: WaveRule::Theta { energy_step, theta },
            output,
            subcells: vec![],
            states,
            slopes,
        }
    }

    // At knot k the preceding input cell ends on the left limit. A single
    // flight needs no output history, so its core log can hold just the
    // exceptional right limits, keyed by the following cell's end. This
    // also represents a jump at zero without widening a 64-port history.
    fn flight_knot<'a>(
        &'a self,
        input: &'a Window<'_>,
        jumps: &'a Window<'_>,
        k: usize,
    ) -> (f64, &'a [f64], &'a [f64]) {
        let (start, left) = input.left_limit(k, &self.initial_input);
        let right = if let Some(&next) = input.ends().get(k) {
            jumps
                .ends()
                .binary_search_by(|t| t.total_cmp(&next))
                .map_or(left, |i| jumps.cell(i).values)
        } else {
            self.last_input.as_ref()
        };
        (start, left, right)
    }

    fn flight_trial(&self, end: f64, flights: &[f64]) -> Trial {
        let n = self.model.ports();
        let input = self.input.read();
        let jumps = self.core.read();
        let sample = |t| {
            let mut gain = [0.; MAX_PORTS];
            let mut wave = [0.; MAX_PORTS];
            for (j, &delay) in flights.iter().enumerate() {
                if delay == 0. {
                    continue;
                }
                let k = input.arrival_cell(t, delay, t == self.time);
                let knot = self.flight_knot(&input, &jumps, k);
                let (g, mut received) = input.linear_flight(self.time, t, delay, k, knot);
                gain[j] = g;
                wave[j] = received.nth(j).unwrap();
            }
            (gain, wave)
        };
        let (gain, wave) = sample(end);
        if !self.model.modes.is_empty() {
            // Integrate on the receiver's mesh. Both endpoints sample the
            // linear launch, with the outgoing limit at the previous time.
            let (_, previous) = sample(self.time);
            let mut trial = self.driven_trial(end, &previous[..n], 0.5);
            trial.rule = WaveRule::Filtered;
            // Substitute the received wave (wave + gain * u) into both
            // the stamp and the state update, including steps spanning td.
            trial.output.bias = trial.output.eval(&wave[..n]);
            for (k, g) in trial.output.gain.iter_mut().enumerate() {
                *g *= gain[k % n];
            }
            for (j, (base, slope)) in trial.states.iter_mut().zip(&mut trial.slopes).enumerate() {
                *base += *slope * wave[j % n];
                *slope = *slope * gain[j % n];
            }
            return trial;
        }
        let mut output = Affine::zero(n);
        for (i, row) in self.model.direct.chunks_exact(n).enumerate() {
            let mut bias = 0.;
            for (j, (g, &d)) in output.gain[i * n..][..n].iter_mut().zip(row).enumerate() {
                bias += d * wave[j];
                *g = d * gain[j];
            }
            output.bias[i] = bias;
        }
        Trial {
            end,
            output,
            rule: WaveRule::Linear,
            subcells: vec![],
            states: vec![],
            slopes: vec![],
        }
    }

    // Use the same cell wave on both sides of the scattering relation:
    // U = (u_old + 2 u_new)/3, Y = (y_old + 2 y_new)/3. Inverting this
    // filter has pole -1/2 (a centered average would ring at Nyquist).
    // Only the external law needs converting back to endpoint variables.
    // The core sees U and the overlap average producing Y is an L2
    // contraction, even across arbitrarily many delayed input boundaries.
    fn delayed_trial(&self, end: f64) -> Trial {
        let mut t = self.trial(end, false);
        t.rule = WaveRule::Projected;
        for (i, row) in t.output.gain.chunks_exact(self.model.ports()).enumerate() {
            let old = row
                .iter()
                .zip(self.last_input.iter())
                .map(|(g, x)| g * x)
                .sum::<f64>();
            t.output.bias[i] = 1.5 * t.output.bias[i] + 0.5 * (old - self.last_output[i]);
        }
        t
    }
    // Bias and gain of the wave entering the core from port j on one subcell.
    fn core_input(&self, input: &Window<'_>, left: f64, right: f64, j: usize) -> (f64, f64) {
        let tau = self.model.delays[j];
        // Compare right edges in the unshifted clock, including the
        // exact representable landing at t+tau.
        if right <= tau {
            (self.initial_input[j], 0.)
        } else if left >= self.time + tau {
            (0., 1.)
        } else {
            let t = (left - tau) + (right - left) * 0.5;
            let bias = input
                .at(t)
                .map_or(self.initial_input[j], |k| input.cell(k).values[j]);
            (bias, 0.)
        }
    }

    // Change of the modal states from the accepted time to `until`, with the
    // incident waves held. Subcells after that time must not contribute.
    fn modal_change(&self, full: &Trial, until: f64) -> Vec<C> {
        let n = self.model.ports();
        let held = &self.last_input;
        if until >= full.end {
            return (0..self.states.len())
                .map(|s| full.states[s] + full.slopes[s] * held[s % n] - self.states[s])
                .collect();
        }
        let mut states = self.states.to_vec();
        let input = self.input.read();
        let mut left = self.time;
        for &(right, _) in &full.subcells {
            if left >= until {
                break;
            }
            // The input is constant on each subcell, so a clipped one keeps it.
            let dt = right.min(until) - left;
            let mut wave = [0.; MAX_PORTS];
            for j in 0..n {
                let (bias, gain) = self.core_input(&input, left, right, j);
                wave[j] = bias + gain * held[j];
            }
            for (m, row) in self.model.modes.iter().zip(states.chunks_exact_mut(n)) {
                let inv = C::new(1., 0.) / (C::new(1., 0.) - m.pole * (0.5 * dt));
                let force = inv * (-m.pole.re * 0.5 * dt);
                for (x, &u) in row.iter_mut().zip(&wave) {
                    *x = (*x * inv + force * u) * 2. - *x;
                }
            }
            left = right;
        }
        for (x, &old) in states.iter_mut().zip(self.states.iter()) {
            *x -= old;
        }
        states
    }

    // For each output, whether a delayed step meets several level changes along
    // one active path. Changes on different paths are counted separately:
    // each path is resolved once the step fits its own launch mesh.
    fn crossed_levels(&self, end: f64) -> Vec<bool> {
        let input = self.input.read();
        (0..self.model.ports())
            .map(|i| self.crosses_levels(&input, end, i))
            .collect()
    }
    fn crosses_levels(&self, input: &Window<'_>, end: f64, i: usize) -> bool {
        let model = &self.model;
        let n = model.ports();
        let (lo, hi) = (self.time - model.delays[i], end - model.delays[i]);
        // Edges rounded together sample a single level.
        if hi <= lo {
            return false;
        }
        // A level starting at the left edge is a change too: the accepted
        // endpoint precedes it. Shift both edges alike to absorb roundoff,
        // so a step on the launch mesh meets exactly one change. On a step of
        // a few ulps the full allowance would move the window off the step.
        let slack = arrival_roundoff(end).min(0.125 * (hi - lo));
        let (lo, hi) = (lo - slack, hi - slack);
        let several = |tau: f64, changed: &dyn Fn(usize) -> bool| {
            // Edge zero ends prehistory. Search the remaining edges in place.
            let ends = input.ends();
            let first = if tau < lo {
                1 + ends.partition_point(|&t| t + tau < lo)
            } else {
                0
            };
            (first..=ends.len())
                .take_while(|&k| k.checked_sub(1).map_or(0., |j| ends[j]) + tau < hi)
                .filter(|&k| changed(k))
                .nth(1)
                .is_some()
        };
        let mut modal = false;
        for (j, &tau) in model.delays.iter().enumerate() {
            let k = i * n + j;
            let pole = model.modes.iter().any(|m| m.residue[k] != C::default());
            modal |= pole;
            if !pole && model.direct[k] == 0. {
                continue;
            }
            let level = |k: usize| {
                if k < input.ends().len() {
                    input.cell(k).values[j]
                } else {
                    self.last_input[j]
                }
            };
            let changed = |k: usize| {
                let old = k.checked_sub(1).map_or(self.initial_input[j], level);
                old != level(k)
            };
            if several(tau, &changed) {
                return true;
            }
        }
        // Local modes also relax between launches, and their output is held
        // over each accepted step before it enters the output delay.
        modal && several(0., &|_| true)
    }

    fn trial(&self, end: f64, endpoints: bool) -> Trial {
        if endpoints && self.model.local_resonator() {
            return self.resonant_trial(end);
        }
        if let Some(line) = self.model.through {
            return self.dispersive_trial(line, end, endpoints);
        }
        if let Some((_, taps)) = self.model.transport_taps() {
            return self.transport_trial(taps, end, endpoints, end);
        }
        if endpoints && self.model.delayed_nport() {
            if let Some(flights) = &self.flights {
                return self.flight_trial(end, flights);
            }
            return self.delayed_trial(end);
        }
        let model = &self.model;
        let n = model.ports();
        let mut output = Affine::zero(n);
        let mut cuts = vec![end];
        let input = self.input.read();
        let core = self.core.read();
        for (i, &tau) in model.delays.iter().enumerate() {
            let lo = self.time - tau;
            let hi = end - tau;
            // Avoid subtracting two nearly equal flight times when a very
            // short first step lies entirely in the constant prehistory.
            output.bias[i] = if end <= tau {
                self.initial_output[i]
            } else {
                core.delayed_part((lo, hi), self.time, i, self.initial_output[i])
            };
            // Preserve true wave discontinuities across both delay operators.
            // Averages at a coarse mesh edge would smear the wave backwards
            // and allow two cascaded delays to respond before flight time.
            if tau > self.time && tau < end {
                cuts.push(tau);
            }
            if tau > 0. {
                if let Some(k) = input.at(hi) {
                    for &t in input.ends()[..=k].iter().rev() {
                        let edge = t + tau;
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
        drop(core);
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut states = self.states.to_vec();
        let mut slopes = vec![C::default(); states.len()];
        let mut subcells = Vec::with_capacity(cuts.len());
        let mut left = self.time;
        let mut bias = [0.; MAX_PORTS];
        let mut gain = [0.; MAX_PORTS];
        let mut mid = [(C::default(), C::default()); MAX_PORTS];
        for right in cuts {
            let dt = right - left;
            for j in 0..n {
                (bias[j], gain[j]) = self.core_input(&input, left, right, j);
            }
            let mut cell = Affine::zero(n);
            for (i, row) in model.direct.chunks_exact(n).enumerate() {
                let mut sum = 0.;
                for (j, &d) in row.iter().enumerate() {
                    sum += d * bias[j];
                    cell.gain[i * n + j] = d * gain[j];
                }
                cell.bias[i] = sum;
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
                    mid[j] = (base, slope);
                }
                for (i, row) in m.residue.chunks_exact(n).enumerate() {
                    let g = &mut cell.gain[i * n..][..n];
                    let mut sum = cell.bias[i];
                    for ((&r, &(base, slope)), v) in row.iter().zip(&mid).zip(g) {
                        sum += mult * (r * base).re;
                        *v += mult * (r * slope).re;
                    }
                    cell.bias[i] = sum;
                }
            }
            for (i, &tau) in model.delays.iter().enumerate() {
                // Same sampled interval as the stored part above. A collapsed
                // one already took its whole value from history.
                let (lo, hi) = (self.time - tau, end - tau);
                if hi <= lo {
                    continue;
                }
                let fraction = (hi.min(right) - lo.max(left)).max(0.) / (hi - lo);
                output.bias[i] += fraction * cell.bias[i];
                let row = i * n..(i + 1) * n;
                for (g, &v) in output.gain[row.clone()].iter_mut().zip(&cell.gain[row]) {
                    *g += fraction * v;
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
    fn commit(&mut self, trial: &Trial, u: &[f64]) -> Result<Vec<f64>> {
        self.commit_into(trial, u, &mut Vec::new())
    }

    fn commit_into(&mut self, trial: &Trial, u: &[f64], states: &mut Vec<C>) -> Result<Vec<f64>> {
        let n = self.model.ports();
        if !(1..=MAX_PORTS).contains(&n) || u.len() != n {
            return Err(error("invalid passive channel width"));
        }
        let y = trial.output.eval(u);
        let native = self.model.through.map(|line| line.incident(u, &y));
        let mut projected = [0.; MAX_PORTS];
        let incident = if matches!(trial.rule, WaveRule::Projected) {
            for i in 0..n {
                projected[i] = (self.last_input[i] + 2. * u[i]) / 3.;
            }
            &projected[..n]
        } else {
            native.as_ref().map_or(u, |a| a)
        };
        states.clear();
        states.reserve(trial.states.len());
        for (base, slope) in trial
            .states
            .chunks_exact(n)
            .zip(trial.slopes.chunks_exact(n))
        {
            states.extend(
                base.iter()
                    .zip(slope)
                    .zip(incident)
                    .map(|((&b, &m), &v)| b + m * v),
            );
        }
        // Validate every subcell before publishing any history. The usual
        // single row fits on the stack, even at the maximum port count.
        let words = n
            .checked_mul(trial.subcells.len())
            .ok_or_else(|| error("invalid passive subcell count"))?;
        let mut inline = [0.; MAX_PORTS];
        let mut spill;
        let cells = if words <= inline.len() {
            &mut inline[..words]
        } else {
            spill = vec![0.; words];
            &mut spill[..]
        };
        for ((_, law), row) in trial.subcells.iter().zip(cells.chunks_exact_mut(n)) {
            for (slot, v) in row.iter_mut().zip(law.values(incident)) {
                *slot = v;
            }
        }
        // The trapezoidal state increment is driven by the mean wave.
        // Delayed ramps integrate the square of the linear launch segment.
        let mean_square = |left: f64, right: f64, initial: f64| {
            let a = left - initial;
            let b = right - initial;
            match trial.rule {
                WaveRule::Held => b * b,
                WaveRule::Projected | WaveRule::Filtered => detmath::powi((a + 2. * b) / 3., 2),
                WaveRule::Linear => (a * a + a * b + b * b) / 3.,
                WaveRule::Theta { theta: 0.5, .. } => detmath::powi(0.5 * (a + b), 2),
                WaveRule::Theta { theta, .. } => detmath::powi((1. - theta) * a + theta * b, 2),
            }
        };
        let power: f64 = (0..u.len())
            .map(|i| {
                mean_square(self.last_input[i], u[i], self.initial_input[i])
                    - mean_square(self.last_output[i], y[i], self.initial_output[i])
            })
            .sum();
        let dt = match trial.rule {
            WaveRule::Theta { energy_step, .. } => energy_step,
            _ => trial.end - self.time,
        };
        let energy = self.supplied_energy + dt * power;
        if !energy.is_finite()
            || states.iter().any(|v| !v.is_finite())
            || y.iter().chain(cells.iter()).any(|v| !v.is_finite())
        {
            return Err(error("nonfinite passive channel state"));
        }
        if let (Some(line), WaveRule::Linear) = (self.model.through, trial.rule) {
            let core = self.core.read();
            let (_, _, right) = self.dispersive_knot(line, &core, core.ends().len());
            let row = [incident[0], incident[1], right[0], right[1]];
            if row.iter().any(|v| !v.is_finite()) {
                return Err(error("nonfinite dispersive launch"));
            }
            self.input.push(self.time, trial.end, &row)?;
            self.input.prune_launches(line.td, trial.end);
        }
        let mut left = self.time;
        for (&(t, _), row) in trial.subcells.iter().zip(cells.chunks_exact(n)) {
            self.core.push(left, t, row)?;
            left = t;
        }
        if let Some(line) = self.model.through {
            if matches!(trial.rule, WaveRule::Linear) {
                self.core.prune_launches(line.td, trial.end);
            } else {
                self.core.prune(trial.end - line.td);
            }
        } else if let Some((_, taps)) = self.model.transport_taps() {
            let delay = taps.last().unwrap().0;
            let launches = [u[0], u[1], self.last_input[0], self.last_input[1]];
            self.input.push(self.time, trial.end, &launches)?;
            self.input.prune_launches(delay, trial.end);
        } else if let (WaveRule::Linear | WaveRule::Filtered, Some(flights)) =
            (trial.rule, &self.flights)
        {
            let delay = flights.iter().copied().fold(0., f64::max);
            let jumped = {
                let input = self.input.read();
                let (_, left) = input.left_limit(input.ends().len(), &self.initial_input);
                left != self.last_input.as_ref()
            };
            if jumped {
                self.core.push(self.time, trial.end, &self.last_input)?;
            }
            self.input.push(self.time, trial.end, u)?;
            self.input.prune_launches(delay, trial.end);
            self.core.prune_launches(delay, trial.end);
        } else if !trial.subcells.is_empty() {
            self.input.push(self.time, trial.end, incident)?;
            let max_delay = self.model.delays.iter().copied().fold(0., f64::max);
            let cutoff = trial.end - max_delay;
            // LTE control follows each launch until it leaves the output delay.
            let launched = if matches!(trial.rule, WaveRule::Projected) {
                cutoff - max_delay - arrival_roundoff(trial.end)
            } else {
                cutoff
            };
            self.input.prune(launched);
            self.core.prune(cutoff);
        }
        // A snapshot may still own the old arrays. Reuse unique storage
        // only after validating the entire step and its history rows.
        fn publish<T: Copy>(dest: &mut Arc<[T]>, src: &[T]) {
            if let Some(unique) = Arc::get_mut(dest).filter(|v| v.len() == src.len()) {
                unique.copy_from_slice(src);
            } else {
                *dest = src.into();
            }
        }
        publish(&mut self.last_input, u);
        publish(&mut self.last_output, &y);
        if !states.is_empty() || !self.states.is_empty() {
            publish(&mut self.states, states);
        }
        self.time = trial.end;
        self.supplied_energy = energy;
        Ok(y)
    }
}

/// Resolution of a sum of launch time and flight time.
pub(crate) fn arrival_roundoff(t: f64) -> f64 {
    8. * f64::EPSILON * t.abs()
}

/// The branch unknowns are incident waves. Power-wave states integrate joules
/// directly. Legacy common-impedance voltage waves divide by Z0 for joules.
#[derive(Clone, Debug)]
pub(crate) struct Channel {
    pub waves: Arc<[Node]>,
    pub(crate) current_ports: Arc<[usize]>,
    pub(crate) dc_chord: bool,
    state: WaveState,
    // Keep the construction grid for fresh runs and pre-refinement disk images.
    original_model: Arc<PassiveModel>,
    steady: bool,
    // Launch times, kept through their last arrival. A continuous corner
    // travels on the ballistic front; a jump also excites every echo tap.
    arrivals: Arc<[f64]>,
    corners: Arc<VecDeque<f64>>,
    jumps: Arc<VecDeque<f64>>,
    // Resolution in incident-wave units and the largest secondary tap gain.
    // Recomputed for the active realization, including on disk restart.
    echo_tol: [f64; 2],
    echo_gain: f64,
    energy_divisor: f64,
    // Newton can alternate between two stage times on one accepted state.
    // Snapshots share the cache until their accepted states diverge.
    cache: Arc<Mutex<[Option<Arc<Trial>>; 2]>>,
}
impl Channel {
    pub fn new(waves: Vec<Node>, energy_divisor: f64, model: Arc<PassiveModel>) -> Self {
        Self {
            waves: waves.into(),
            current_ports: Default::default(),
            dc_chord: false,
            arrivals: model.arrival_delays().into(),
            original_model: model.clone(),
            state: WaveState::new(model),
            steady: true,
            corners: Default::default(),
            jumps: Default::default(),
            echo_tol: [0.; 2],
            echo_gain: 1.,
            energy_divisor,
            cache: Default::default(),
        }
    }
    fn clear_cache(&mut self) {
        if let Some(cache) = Arc::get_mut(&mut self.cache) {
            *cache.get_mut().unwrap() = Default::default();
        } else {
            self.cache = Default::default();
        }
    }

    fn at(&self, time: f64) -> Arc<Trial> {
        let mut cache = self.cache.lock().unwrap();
        let matches = |t: &Arc<Trial>| t.end.to_bits() == time.to_bits();
        if let Some(t) = cache[0].as_ref().filter(|t| matches(t)) {
            return t.clone();
        }
        if let Some(t) = cache[1].as_ref().filter(|t| matches(t)) {
            let t = t.clone();
            cache.swap(0, 1);
            return t;
        }
        let trial = if let Some(line) = self.state.model.segmented() {
            let limit = if let Some(last) = self.projected_echo_end(time) {
                // Later trial cells compare strictly, including a probe
                // just one ulp past the projection.
                if time == self.state.time {
                    last
                } else {
                    last.next_up()
                }
            } else if self.jump_arrives(time) {
                time - arrival_roundoff(time)
            } else {
                time
            };
            self.state.transport_trial(&line.taps, time, true, limit)
        } else {
            self.state.trial(time, true)
        };
        // A current drive fixes u-y. When the dynamic change in the
        // diagonal reflection exceeds 1-D, the termination can turn a
        // resolved pole into a stiff mode. Damp the alternating component
        // with at most a 1% shift of the midpoint weight. The shift tends
        // to zero with h, retaining second order on smooth segments.
        let model = &self.state.model;
        let trial = if time > self.state.time
            && !self.current_ports.is_empty()
            && model.local_resonator()
        {
            let excess = self
                .current_ports
                .iter()
                .map(|&i| {
                    let k = i * (model.ports() + 1);
                    let d = model.direct[k];
                    d - trial.output.gain[k] - (1. - d)
                })
                .fold(0., f64::max);
            let theta = 0.5 + 0.5 * excess.min(0.01);
            if theta > 0.5 {
                self.state.driven_trial(time, &self.state.last_input, theta)
            } else {
                trial
            }
        } else {
            trial
        };
        let t = Arc::new(trial);
        cache[1] = cache[0].replace(t.clone());
        t
    }
    // At a source corner a prescribed current slope can change abruptly.
    // Restart stiff modes with backward Euler so the incoming derivative
    // does not contribute to the first voltage on the new segment.
    fn endpoint_trial(&self, time: f64, corner: impl FnOnce(f64) -> bool) -> Arc<Trial> {
        let trial = self.at(time);
        if matches!(trial.rule, WaveRule::Theta {theta, ..} if theta > 0.5)
            && corner(self.state.time)
        {
            return Arc::new(self.state.driven_trial(time, &self.state.last_input, 1.));
        }
        trial
    }

    pub fn stamp(
        &self,
        time: f64,
        dc: bool,
        corner: impl FnOnce(f64) -> bool,
        mut f: impl FnMut(&Affine),
    ) {
        let n = self.waves.len();
        if dc || self.steady {
            f(self.state.dc.get_or_init(|| {
                Arc::new(Affine {
                    bias: vec![0.; n],
                    gain: self.dc_gain(),
                })
            }));
        } else if time > self.state.time
            || self.state.model.through.is_some()
            || self.state.model.transport_taps().is_some()
            || self.state.flights.is_some()
        {
            f(&self.endpoint_trial(time, corner).output);
        } else {
            let mut law = Affine::zero(n);
            law.bias.copy_from_slice(&self.state.last_output);
            for (i, &di) in self.state.model.delays.iter().enumerate() {
                for (j, &dj) in self.state.model.delays.iter().enumerate() {
                    if di + dj == 0. {
                        let d = self.state.model.direct[i * n + j];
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

    // Test the full flight on its own launch mesh. Secondary taps have
    // separate jump tolerances: a suppressed echo is a discontinuity that
    // subdividing the trial cannot resolve.
    pub(crate) fn check_arrivals(
        &self,
        mid: f64,
        end: f64,
        check: &mut impl FnMut(Node, f64, f64, f64),
    ) {
        let state = &self.state;
        let Some((td, taps)) = state.model.transport_taps() else {
            return;
        };
        if state.time < td || end - state.time <= arrival_roundoff(end) {
            return;
        }
        let input = state.input.read();
        let k = input.arrival_cell(state.time, td, true);
        // With a jump in flight the secondary echo landings already split
        // the mesh. Only refine steps skipping a whole launch cell there.
        // On a smooth flight even two adjacent cells can show curvature.
        let echoes = !self.jumps.is_empty() && state.model.segmented().is_some();
        if input
            .ends()
            .get(k + usize::from(echoes))
            .is_none_or(|&t| t + td >= end)
        {
            return;
        }
        let Some(&(_, r, t)) = taps
            .get(taps.partition_point(|tap| tap.0 < td))
            .filter(|tap| tap.0 == td)
        else {
            return;
        };
        let scale = state.model.rlgc.as_ref().map_or(1., |line| {
            detmath::sqrt(line.reference / self.energy_divisor)
        });
        let sample =
            |time| state.transport_sample(&input, input.arrival_cell(time, td, false), time, td);
        let a = state.transport_sample(&input, k, state.time, td);
        let b = sample(mid);
        let c = sample(end);
        for i in 0..2 {
            let wave = |v: [f64; 2]| scale * (r * v[i] + t * v[1 - i]);
            check(self.waves[i], wave(a), wave(b), wave(c));
        }
    }

    // A projected delay stores cell means. When both probes see the same
    // held wave, inverting the projection on the shorter interval gives
    // the full endpoint already at mid-step. For the ringing check, sample
    // the chord of the full trial instead. Only correct prescribed waves:
    // keep the actual stamp for feedthrough and resolved changes in forcing.
    pub(crate) fn correct_ringing_rhs(&self, mid: f64, end: f64, rhs: &mut [f64]) {
        if self.arrivals.is_empty() || self.steady || self.state.flights.is_some() {
            return;
        }
        let full = self.at(end);
        let half = self.at(mid);
        let core = self.state.core.read();
        let fraction = (mid - self.state.time) / (end - self.state.time);
        for (i, &delay) in self.state.model.delays.iter().enumerate() {
            let lo = self.state.time - delay;
            let hi = end - delay;
            if lo >= 0. && core.at(lo).is_some_and(|k| hi <= core.ends()[k]) {
                let left = self.state.last_output[i];
                let right = full.output.bias[i];
                rhs[self.waves[i].0] += half.output.bias[i] - (left + fraction * (right - left));
            }
        }
    }

    // Projected launches are held over each accepted step, so their levels
    // arrive as jumps. The projected midpoint then keeps a fixed distance from
    // the chord however short the step, and LTE control cannot converge. Below
    // the launch mesh the stored wave has no curvature to resolve: move its
    // midpoint onto the chord. Longer steps still see changes between launches.
    // This is only for error estimation. A stage that enters the accepted
    // endpoint must keep its prescribed wave. Return whether the RHS changed.
    pub(crate) fn correct_midpoint_rhs(&self, mid: f64, end: f64, rhs: &mut [f64]) -> bool {
        let state = &self.state;
        if self.arrivals.is_empty()
            || self.steady
            || mid <= state.time
            || mid >= end
            || state.flights.is_some()
        {
            return false;
        }
        let full = self.at(end);
        let half = self.at(mid);
        let n = self.waves.len();
        let h = end - state.time;
        let fraction = (mid - state.time) / h;
        // Hold the incident waves to isolate the prescribed part.
        let right = full.output.values(&state.last_input);
        let sample = half.output.values(&state.last_input);
        // Modes in this step still relax on a curve: h^2 y'' from the change
        // in their rate. It vanishes with h, so keep it in the LTE sample.
        let bend = |i: usize, change: &[C]| {
            let modes = state.model.modes.iter().zip(change.chunks_exact(n));
            modes
                .map(|(m, change)| {
                    let mult = if m.pole.im == 0. { 1. } else { 2. };
                    let row = &m.residue[i * n..(i + 1) * n];
                    let sum = row
                        .iter()
                        .zip(change)
                        .fold(C::default(), |y, (&r, &x)| y + r * x);
                    mult * h * (m.pole * sum).re
                })
                .sum::<f64>()
        };
        let crossed = state.crossed_levels(end);
        let mut corrected = false;
        let mut cached: Option<(f64, Vec<C>)> = None;
        for (i, (right, sample)) in right.zip(sample).enumerate() {
            let delay = state.model.delays[i];
            let hi = end - delay;
            if hi <= 0. || crossed[i] {
                continue;
            }
            let left = state.last_output[i];
            let mut target = left + fraction * (right - left);
            if hi > state.time && !state.model.modes.is_empty() {
                // The output delay hides the core after end - delay.
                let change = match cached.take() {
                    Some((t, change)) if t == hi => change,
                    _ => state.modal_change(&full, hi),
                };
                target -= 0.5 * fraction * (1. - fraction) * bend(i, &change);
                cached = Some((hi, change));
            }
            let shift = sample - target;
            rhs[self.waves[i].0] += shift;
            corrected |= shift != 0.;
        }
        corrected
    }

    pub(crate) fn needs_delay_resolution(&self) -> bool {
        // Resolve dispersive launches before they enter the flight history.
        // Use the construction model since restart selects the source-band
        // fit only after the step configuration has been checked.
        let model = &self.original_model;
        !self.arrivals.is_empty() || (model.through.is_some() && !model.modes.is_empty())
    }

    // A pole-free path interpolates incident waves directly. Its error
    // depends on launch curvature, independently of the modal clock.
    pub(crate) fn interpolation_delays(&self) -> &[f64] {
        let model = &self.state.model;
        if !model.modes.is_empty() {
            return &[];
        }
        if let Some(tap) = &model.delay_tap {
            return std::slice::from_ref(&tap.0);
        }
        match &self.state.flights {
            None => &[],
            // A static flight uses a common delay for all ports.
            Some(flights) if self.arrivals.is_empty() => &flights[..1],
            Some(_) => &self.arrivals,
        }
    }

    // The scattering states are outside the charge LTE stencil. For a
    // bilinear step the leading term of (1+p*h/2)/(1-p*h/2) - exp(p*h)
    // is (p*h)^3/12. Limit the common step at the fastest driven pole.
    pub(crate) fn modal_step_limit(&self, drive_hz: f64, jump: bool, reltol: f64) -> f64 {
        let model = &self.state.model;
        // A lone resonant pair already uses its own prewarped clock.
        if matches!(&model.modes[..], [m] if m.pole.im != 0.)
            && (model.local_resonator() || self.state.flights.is_some())
        {
            return f64::INFINITY;
        }
        let pole = model
            .modes
            .iter()
            .filter(|m| m.residue.iter().any(|&r| r != C::default()))
            .map(|m| m.pole.abs())
            .fold(0., f64::max);
        // Between reset and initialization, steady indicates a DC start.
        // A cold launch or ideal source jump can excite the entire fit.
        let hz = if jump || !self.steady {
            drive_hz.max(model.fit_band_hz().unwrap_or(0.))
        } else {
            drive_hz
        };
        let rate = pole.min(std::f64::consts::TAU * hz);
        if rate == 0. {
            return f64::INFINITY;
        }
        detmath::cbrt(12. * reltol) / rate
    }

    pub(crate) fn flight_time(&self) -> Option<f64> {
        self.state.model.delay_window().map(|(td, _)| td)
    }
    pub(crate) fn measured_through(&self) -> Option<f64> {
        self.measured_band().map(|(_, max)| max)
    }
    pub(super) fn measured_band(&self) -> Option<(f64, f64)> {
        self.state.model.sample_band
    }
    pub(crate) fn fit_band_hz(&self) -> Option<f64> {
        self.state.model.fit_band_hz()
    }
    pub(crate) fn prepare_band(&mut self, hz: f64, pulse_band: f64) -> Result<()> {
        if let Some(limit) = self
            .original_model
            .sample_band
            .map(|(_, max)| max)
            .filter(|&f| hz.max(pulse_band) > f)
        {
            return Err(error(format!("out-of-band nport transient: source bandwidth exceeds Touchstone fmax {limit:e} Hz")));
        }
        if let Some(model) = self.original_model.refine_band(hz, pulse_band)? {
            self.state = WaveState::new(model);
            self.clear_cache();
        } else if let Some(band) = self.fit_band_hz().filter(|&band| hz > band) {
            return Err(error(format!("out-of-band RLGC transient: source bandwidth {hz:e} Hz exceeds rational fit bandwidth of {band:e} Hz (automatic LTRA band is 2/td)")));
        }
        Ok(())
    }

    pub(crate) fn set_echo_tolerance(
        &mut self,
        [rel, _, volt]: [f64; 3],
        config: &crate::Config,
        delayed_lines: bool,
    ) {
        let model = &self.state.model;
        if let Some(line) = &model.rlgc {
            // The incident unknown is either a voltage or a power wave.
            let scale = detmath::sqrt(self.energy_divisor / line.reference);
            // Embedded stages check interpolation at the receiver. Trap
            // and Gear also check waves launched into ideal lines and
            // delay taps. After cancellation there a jump small relative
            // to this launch can still need an exact landing.
            let check_receiver = match config.method {
                crate::Method::BackwardEuler | crate::Method::TrBdf2 => true,
                crate::Method::SpiceTrap | crate::Method::Gear2 => delayed_lines,
                crate::Method::Trapezoidal => false,
            };
            self.echo_tol = if model.segmented().is_some() && config.adaptive && check_receiver {
                [0., volt.min(config.atol.max(1e-12)) * scale]
            } else {
                [rel, volt * scale]
            };
        }
        self.echo_gain = model.segmented().map_or(1., |s| {
            s.taps
                .iter()
                .filter(|&&(delay, _, _)| delay != 0. && delay != s.td)
                .map(|&(_, r, t)| r.abs() + t.abs())
                .fold(0., f64::max)
        });
    }

    fn resolved_jump(&self, left: &[f64], right: &[f64], gain: f64) -> bool {
        let [rel, abs] = self.echo_tol;
        left.iter()
            .zip(right)
            .any(|(&a, &b)| gain * (a - b).abs() > abs + rel * a.abs().max(b.abs()))
    }

    // A reflected ramp can launch another corner. Check only a known
    // arrival, once the secant on its right is available. Drop the echo
    // when interpolating across the corner is within the wave tolerance.
    fn reflected_corner(&self) -> bool {
        let core = self.state.core.read();
        let n = core.ends().len();
        if n < 3 {
            return false;
        }
        let (a, b, c) = (core.cell(n - 3), core.cell(n - 2), core.cell(n - 1));
        let u = (b.end - a.end) / (c.end - a.end);
        let chord: [f64; 2] =
            std::array::from_fn(|j| a.values[j] + u * (c.values[j] - a.values[j]));
        self.resolved_jump(b.values, &chord, 1.)
    }

    pub(crate) fn accept_jump(&mut self, x: &[f64]) {
        let model = &self.state.model;
        if let Some(td) = model
            .through
            .map(|line| line.td)
            .or_else(|| self.arrivals.first().copied())
        {
            let u: Vec<_> = self.waves.iter().map(|p| x[p.0]).collect();
            let changed = u.as_slice() != self.state.last_input.as_ref();
            if changed
                || ((model.through.is_some() || self.state.flights.is_some())
                    && self.jump_arrives(self.state.time))
            {
                let mut y = Vec::new();
                self.stamp(self.state.time, false, |_| false, |law| y = law.eval(&u));
                let reflected = model.through.is_some_and(|line| line.mismatch != 0.)
                    && y.as_slice() != self.state.last_output.as_ref();
                self.state.last_input = u.into();
                self.state.last_output = y.into();
                if changed || reflected {
                    self.launch_corner(self.state.time, td);
                }
                self.clear_cache();
            }
        } else if model.transport_taps().is_some()
            || model.static_flight().is_some()
            || model.local_resonator()
        {
            let u: Vec<_> = self.waves.iter().map(|p| x[p.0]).collect();
            // Keep both limits in the convolution even when a reflected
            // change is too small to request another event projection.
            if model.transport_taps().is_some()
                && u.as_slice() != self.state.last_input.as_ref()
                && self.jumps.back() != Some(&self.state.time)
                && (model.segmented().is_none()
                    || self.corners.back() == Some(&self.state.time)
                    || self.resolved_jump(&self.state.last_input, &u, 1.)
                    || !self.jump_arrives(self.state.time))
            {
                Arc::make_mut(&mut self.jumps).push_back(self.state.time);
            }
            // A delayed jump can change y even when the local u is unchanged.
            self.state.last_output = self.at(self.state.time).output.eval(&u).into();
            self.state.last_input = u.into();
            self.clear_cache();
        }
    }

    fn next_echo(&self, after: f64) -> Option<f64> {
        self.jumps.front()?;
        let (td, taps) = self.state.model.transport_taps()?;
        let taps = &taps[taps.partition_point(|tap| tap.0 == 0.)..];
        let input = self
            .state
            .model
            .segmented()
            .map(|_| self.state.input.read());
        self.jumps
            .iter()
            .filter_map(|&launch| {
                if let Some(input) = &input {
                    // The stored end-left and start-right samples also
                    // cover a launch across a checkpoint. Only the newest
                    // right limit can still be outside the log.
                    let k = input.ends().partition_point(|&t| t <= launch);
                    let (_, left) = input.left_limit(k, &self.state.initial_input);
                    let right = if k < input.ends().len() {
                        &input.cell(k).values[2..]
                    } else {
                        &self.state.last_input
                    };
                    if !self.resolved_jump(left, right, self.echo_gain) {
                        return (launch + td > after).then_some(launch + td);
                    }
                }
                taps.get(taps.partition_point(|tap| launch + tap.0 <= after))
                    .map(|tap| launch + tap.0)
            })
            .min_by(f64::total_cmp)
    }

    // A caller can stop just before a flight without consuming it. Extend
    // the outgoing limit only after landing on an actual discontinuity.
    fn projected_echo_end(&self, time: f64) -> Option<f64> {
        let now = self.state.time;
        let end = now + arrival_roundoff(now);
        (time >= now && time <= end && self.next_echo(now.next_down()) == Some(now)).then_some(end)
    }

    pub(crate) fn jump_arrives(&self, time: f64) -> bool {
        if let Some(line) = self.state.model.through {
            let core = self.state.core.read();
            let k = core.arrival_cell(time, line.td, true);
            let (start, left, right) = self.state.dispersive_knot(line, &core, k);
            return start + line.td == time && left != right;
        }
        if let Some(flights) = &self.state.flights {
            let input = self.state.input.read();
            let jumps = self.state.core.read();
            return flights.iter().enumerate().any(|(j, &delay)| {
                let k = input.arrival_cell(time, delay, true);
                let (start, left, right) = self.state.flight_knot(&input, &jumps, k);
                delay > 0. && start + delay == time && left[j] != right[j]
            });
        }
        self.next_echo(time.next_down()) == Some(time)
    }

    pub(crate) fn next_break(&self, after: f64) -> Option<f64> {
        if let Some(td) = self.state.model.static_flight() {
            let input = self.state.input.read();
            let ends = input.ends();
            return std::iter::once(td)
                .filter(|&t| t > after)
                .chain(
                    ends.get(ends.partition_point(|&t| t + td <= after))
                        .map(|&t| t + td),
                )
                .next();
        }
        if !self.arrivals.is_empty() {
            return self
                .arrivals
                .iter()
                .filter_map(|&delay| {
                    self.corners
                        .get(self.corners.partition_point(|&t| t + delay <= after))
                        .map(|&t| t + delay)
                })
                .min_by(f64::total_cmp);
        }
        let td = self.flight_time()?;
        let next = |queue: &VecDeque<f64>, t| {
            queue
                .get(queue.partition_point(|&v| v + td <= t))
                .map(|&v| v + td)
        };
        if self.state.model.segmented().is_none() || self.jumps.is_empty() {
            return next(&self.corners, after)
                .into_iter()
                .chain(self.next_echo(after))
                .min_by(f64::total_cmp);
        }

        let cutoff = self.projected_echo_end(after).unwrap_or(after);
        // At coincident times prefer the exact full flight over secondary
        // echoes, and a discontinuity over a smooth corner.
        let prefer = |a: Option<f64>, b: Option<f64>| match (a, b) {
            (Some(x), Some(y)) if x > y + arrival_roundoff(y) => Some(y),
            _ => a.or(b),
        };
        let echo = prefer(self.next_echo(cutoff), next(&self.corners, cutoff));
        prefer(next(&self.jumps, after), echo)
    }

    // Unequal delays place arrivals within roundoff of each other and of
    // other stops. The trial resolves each front inside its step, so these
    // corners can share one endpoint. Transport models need exact landings.
    pub(crate) fn merges_arrivals(&self) -> bool {
        !self.arrivals.is_empty()
    }

    pub(crate) fn arrival_near(&self, t: f64) -> bool {
        self.merges_arrivals() && {
            let slack = arrival_roundoff(t);
            self.next_break((t - slack).next_down())
                .is_some_and(|a| a <= t + slack)
        }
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

    // A zero-R two-port has odd scattering eigenvalue -1 at DC. With
    // equal voltages already enforced, exchanging the output rows makes
    // it +1 (equal currents) and preserves the even-mode shunt current.
    fn apply_dc_chord(&self, s: &mut [C]) {
        if self.dc_chord {
            s.rotate_left(2);
        }
    }
    pub fn dc_gain(&self) -> Vec<f64> {
        let mut s = self.state.model.dc_scattering();
        self.apply_dc_chord(&mut s);
        s.iter().map(|z| z.re).collect()
    }
    pub fn scattering(&self, hz: f64) -> Result<Vec<C>> {
        let mut s = self.state.model.frequency_scattering(hz)?;
        if hz == 0. {
            self.apply_dc_chord(&mut s);
        }
        Ok(s)
    }
    pub fn require_transient(&self) -> Result<()> {
        self.state.model.require_transient()
    }
    /// Independent noise amplitudes on the incident-wave equation rows.
    /// Power waves use kT directly. Legacy voltage waves multiply the PSD by Z0.
    pub fn noise_modes(&self, scattering: &[C], temperature: f64) -> Result<Vec<Vec<C>>> {
        let amplitude = detmath::sqrt(crate::device::BOLTZMANN * temperature)
            * detmath::sqrt(self.energy_divisor);
        super::noise::bosma_modes(scattering, self.waves.len(), amplitude)
    }
    pub fn reset(&mut self, dc: bool) {
        self.state = WaveState::new(self.original_model.clone());
        self.steady = dc;
        self.corners = Default::default();
        self.jumps = Default::default();
        self.clear_cache();
    }
    pub fn initialize(&mut self, dc: bool, x: &[f64]) {
        self.steady = false;
        if dc {
            let u: Vec<_> = self.waves.iter().map(|p| x[p.0]).collect();
            self.state = WaveState::steady(self.state.model.clone(), &u);
            self.clear_cache();
        } else {
            self.accept_jump(x);
        }
        if let Some(td) = self
            .flight_time()
            .or_else(|| self.arrivals.first().copied())
        {
            self.launch_corner(0., td);
        }
    }
    pub fn accept(
        &mut self,
        step: &crate::DenseStep,
        source_corner: bool,
        previous_source: bool,
        tolerances: [f64; 3],
    ) -> Result<()> {
        let time = step.end;
        let prior = self.state.time;
        if !time.is_finite() || time <= prior {
            return Err(error("invalid passive channel step"));
        }
        let mut incident = [0.; MAX_PORTS];
        let u = incident
            .get_mut(..self.waves.len())
            .ok_or_else(|| error("invalid passive channel width"))?;
        for (v, p) in u.iter_mut().zip(self.waves.iter()) {
            *v = step.last[p.0];
            if !v.is_finite() {
                return Err(error("nonfinite passive channel input"));
            }
        }
        let t = self.endpoint_trial(time, |_| previous_source);
        let transport = if let Some((td, taps)) = self.state.model.transport_taps() {
            let max_delay = taps.last().unwrap().0;
            // Detect changes in the accepted incident wave, including the
            // start of a ramp received from a previous channel. The flight
            // time step bound lets the following secant identify its corner.
            let previous_corner =
                previous_source || self.next_break(step.start.next_down()) == Some(step.start);
            let input = self.state.input.read();
            let ends = input.ends();
            let changed = ends.len().checked_sub(1).is_some_and(|last| {
                let c = input.cell(last);
                let start = last.checked_sub(1).map_or(0., |k| ends[k]);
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
                    let previous_curvature = last.checked_sub(1).map_or(0., |k| {
                        let p = input.cell(k);
                        let left = k.checked_sub(1).map_or(0., |i| ends[i]);
                        let previous_span = p.end - left;
                        let previous = (p.values[j] - p.values[j + 2]) / previous_span;
                        (old - previous).abs() / (previous_span + span)
                    });
                    let curvature =
                        2. * step.curvature(self.waves[j]).max(previous_curvature) * (h + span);
                    ((new - old).abs() - curvature) * h.min(span) > tol + 64. * f64::EPSILON * scale
                })
            });
            Some((td, max_delay, changed))
        } else {
            None
        };
        // Corner detection needs the old mesh. Publish queue edits only if
        // all waves, states and the supplied energy passed validation.
        self.state.commit(&t, u)?;
        if let Some(&tail) = self.arrivals.last() {
            // Launch source corners along every active Sij path. Keep
            // later reflections resolved by the external mesh bound,
            // avoiding combinatorial sums of unequal flight times.
            if source_corner {
                self.launch_corner(time, self.arrivals[0]);
            }
            // Keep a front that this endpoint may have absorbed.
            let expired = time - arrival_roundoff(time);
            while self.corners.front().is_some_and(|&t| t + tail < expired) {
                Arc::make_mut(&mut self.corners).pop_front();
            }
        } else if let Some(line) = self.state.model.through {
            if self.corners.front().is_some_and(|&t| t + line.td == prior)
                && self.reflected_corner()
            {
                self.launch_corner(prior, line.td);
            }
            if source_corner {
                self.launch_corner(time, line.td);
            }
            while self.corners.front().is_some_and(|&t| t + line.td < time) {
                Arc::make_mut(&mut self.corners).pop_front();
            }
        } else if let Some((td, max_delay, changed)) = transport {
            if changed {
                self.launch_corner(prior, td);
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
        self.clear_cache();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // A single trajectory is serial. Give each worker a complete trace,
    // with the same case ordering in all four runs.
    pub(super) fn four_way(trace: fn(usize, bool) -> Result<Vec<u64>>) -> Result<()> {
        let run = |workers, baseline| -> Result<_> {
            let mut traces = vec![Vec::new(); 20];
            crate::linear::parallel(&mut traces, workers, 1, |i, bits| {
                *bits = trace(i, baseline)?;
                Ok(())
            })?;
            Ok(traces)
        };
        let reference = run(1, true)?;
        for (name, actual) in [
            ("baseline 20T", run(20, true)?),
            ("candidate 1T", run(1, false)?),
            ("candidate 20T", run(20, false)?),
        ] {
            for (i, (a, b)) in reference.iter().zip(actual).enumerate() {
                assert!(!a.is_empty());
                assert_eq!(a.len(), b.len(), "{name} case {i}");
                for (j, (&expected, got)) in a.iter().zip(b).enumerate() {
                    assert_eq!(expected, got, "{name} case {i} word {j}");
                }
            }
        }
        Ok(())
    }

    // Independent matched-pair reference with the original launch deque and
    // one cached affine law. Each interval has distinct left and right limits.
    #[derive(Default)]
    struct ReferencePair {
        launches: VecDeque<(f64, [f64; 4])>,
        cached: Option<(f64, Affine)>,
        u: [f64; 2],
        y: [f64; 2],
        energy: f64,
    }

    impl ReferencePair {
        fn at(&mut self, end: f64, delay: f64) -> &Affine {
            if self.cached.as_ref().is_none_or(|(t, _)| *t != end) {
                let start = self.launches.back().map_or(0., |c| c.0);
                let mut law = Affine::zero(2);
                if end > start + delay {
                    let gain = ((end - (start + delay)) / (end - start)).clamp(0., 1.);
                    for j in 0..2 {
                        law.bias[1 - j] += 0.5 * ((1. - gain) * self.u[j]);
                        law.gain[1 + j] = 0.5 * gain;
                    }
                } else if end > delay {
                    let k = self.launches.partition_point(|c| c.0 + delay < end);
                    let (right, values) = self.launches[k];
                    let left = k.checked_sub(1).map_or(0., |i| self.launches[i].0);
                    let f = ((end - (left + delay)) / (right - left)).clamp(0., 1.);
                    for j in 0..2 {
                        let v = if right + delay == end {
                            values[j]
                        } else {
                            values[j + 2] + f * (values[j] - values[j + 2])
                        };
                        law.bias[1 - j] += 0.5 * v;
                    }
                }
                self.cached = Some((end, law));
            }
            &self.cached.as_ref().unwrap().1
        }

        fn accept(&mut self, start: f64, end: f64, delay: f64, u: [f64; 2]) {
            let y = self.at(end, delay).eval(&u);
            let mean = |a: f64, b: f64| (a * a + a * b + b * b) / 3.;
            let power: f64 = (0..2)
                .map(|i| mean(self.u[i], u[i]) - mean(self.y[i], y[i]))
                .sum();
            self.energy += (end - start) * power;
            self.launches
                .push_back((end, [u[0], u[1], self.u[0], self.u[1]]));
            while self.launches.len() > 3 && self.launches[2].0 + delay < end {
                self.launches.pop_front();
            }
            self.y.copy_from_slice(&y);
            self.u = u;
            self.cached = None;
        }
    }

    #[test]
    fn alternating_channel_trials_four_way_zero_ulp() -> Result<()> {
        four_way(|i, baseline| {
            let delay = (i + 5) as f64 / 16.;
            let model = PassiveModel::from_modes(vec![0., delay], vec![0., 0.5, 0.5, 0.], vec![])?;
            let mut channel = Channel::new(vec![Node(0), Node(1)], 1., Arc::new(model));
            channel.initialize(true, &[0., 0.]);
            let mut reference = ReferencePair::default();
            let mut bits = Vec::new();
            let mut start = 0.;
            for k in 1..=96 {
                let dt = ((i + k) % 4 + 1) as f64 / 32.;
                let mid = start + dt * 0.5;
                let end = start + dt;
                let u = [
                    if k % 5 == 0 { -0. } else { k as f64 / 11. },
                    -(k as f64) / 7.,
                ];
                for t in [start + delay + dt, mid, end, mid, mid, end] {
                    let mut record = |law: &Affine| {
                        bits.extend(law.bias.iter().chain(&law.gain).map(|v| v.to_bits()));
                    };
                    if baseline {
                        record(reference.at(t, delay));
                    } else {
                        channel.stamp(t, false, |_| false, record);
                    }
                }
                if baseline {
                    reference.accept(start, end, delay, u);
                    bits.extend(reference.u.map(f64::to_bits));
                    bits.extend(reference.y.map(f64::to_bits));
                    bits.push(reference.energy.to_bits());
                } else {
                    let step = crate::DenseStep {
                        start,
                        end,
                        middle: 0.5,
                        first: channel.state.last_input.clone(),
                        stage: u.to_vec(),
                        last: u.into(),
                        method: crate::Method::Trapezoidal,
                    };
                    channel.accept(&step, false, false, [0.; 3])?;
                    bits.extend(channel.state.last_input.iter().map(|v| v.to_bits()));
                    bits.extend(channel.state.last_output.iter().map(|v| v.to_bits()));
                    bits.push(channel.supplied_energy().to_bits());
                }
                start = end;
            }
            Ok(bits)
        })
    }

    #[test]
    fn multiport_subcells_four_way_zero_ulp() -> Result<()> {
        four_way(|i, baseline| {
            let n = 1 + i % 16;
            let delays = (1..=n).map(|j| j as f64 / n as f64).collect();
            let direct = (0..n * n).map(|j| ((j % 5) as f64 - 2.) / 64.).collect();
            let model = PassiveModel::from_modes(delays, direct, vec![])?;
            let mut state = WaveState::new(Arc::new(model));
            let u: Vec<_> = (0..n).map(|j| -(j as f64) / 7.).collect();
            // The longest delay keeps every subcell live through this step.
            // Larger cases exceed the inline scratch space.
            let trial = state.trial(1., false);
            assert_eq!(trial.subcells.len(), n);
            let mut bits = Vec::new();
            if baseline {
                let mut integral = vec![0.; n];
                let mut left = 0.;
                for (right, law) in trial.subcells {
                    let values: Vec<_> = law
                        .bias
                        .iter()
                        .zip(law.gain.chunks_exact(n))
                        .map(|(&b, row)| row.iter().zip(&u).fold(b, |s, (a, x)| s + a * x))
                        .collect();
                    for (sum, &v) in integral.iter_mut().zip(&values) {
                        *sum += (right - left) * v;
                    }
                    bits.push(right.to_bits());
                    bits.extend(values.iter().chain(&integral).map(|v| v.to_bits()));
                    left = right;
                }
            } else {
                state.commit(&trial, &u)?;
                let core = state.core.read();
                for k in 0..core.ends().len() {
                    let c = core.cell(k);
                    bits.push(c.end.to_bits());
                    bits.extend(c.values.iter().chain(c.integral).map(|v| v.to_bits()));
                }
            }
            Ok(bits)
        })
    }

    #[test]
    fn widest_ports_commit_inline_and_spilled_subcells() -> Result<()> {
        for n in [32, 33, MAX_PORTS] {
            // Equal delays give one inline row. Distinct delays give n rows,
            // which spill to the heap.
            for distinct in [false, true] {
                let delays = (1..=n)
                    .map(|j| if distinct { j as f64 / n as f64 } else { 1. })
                    .collect();
                // Permute the ports so that a misplaced column is visible.
                let mut direct = vec![0.; n * n];
                for i in 0..n {
                    direct[i * n + (i + 1) % n] = 0.5;
                }
                let model = PassiveModel::from_modes(delays, direct, vec![])?;
                let mut state = WaveState::new(Arc::new(model));
                let u: Vec<_> = (1..=n).map(|j| j as f64).collect();
                for end in [1., 2., 3.] {
                    let trial = state.trial(end, false);
                    assert_eq!(trial.subcells.len(), if distinct { n } else { 1 });
                    state.commit(&trial, &u)?;
                }
                // Both reference planes have been crossed by t = 2.
                for (i, y) in state.last_output.iter().enumerate() {
                    let want = 0.5 * u[(i + 1) % n];
                    assert!((y - want).abs() < 1e-12 * n as f64, "{n}, {i}: {y}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn ringing_probe_refines_a_held_cell_without_changing_the_trial() -> Result<()> {
        let model = PassiveModel::from_modes(
            vec![1.],
            vec![0.],
            vec![crate::passive::Mode {
                pole: C::new(-2., 0.),
                residue: vec![C::new(0.5, 0.)],
            }],
        )?;
        let mut channel = Channel::new(vec![Node(0)], 1., Arc::new(model));
        channel.initialize(true, &[0.]);
        for t in [1., 2.] {
            let trial = channel.at(t);
            channel.state.commit(&trial, &[1.])?;
            channel.clear_cache();
        }
        // Both half and full trials receive the first nonzero core cell.
        let full = channel.at(3.);
        let y = full.output.bias[0];
        assert!(y > 0.);
        let mut rhs = [0.];
        channel.correct_ringing_rhs(2.5, 3., &mut rhs);
        assert_eq!(channel.at(2.5).output.bias[0] - rhs[0], y / 2.);
        assert!(Arc::ptr_eq(&full, &channel.at(3.)));
        // A probe spanning distinct cells must retain their actual averages.
        let mut rhs = [0.];
        channel.correct_ringing_rhs(3., 4., &mut rhs);
        assert_eq!(rhs, [0.]);
        Ok(())
    }

    #[test]
    fn delayed_endpoints_follow_the_launch_clock() -> Result<()> {
        // A linear ramp is exact through both delay planes once each
        // interpolation bracket lies beyond the launch corner.
        let model = PassiveModel::from_modes(vec![0.31], vec![0.8], vec![])?;
        let mut state = WaveState::new(Arc::new(model));
        for k in 0..50 {
            let t = state.time + if k % 2 == 0 { 0.02 } else { 0.14 };
            let trial = state.trial(t, true);
            state.commit(&trial, &[t])?;
            if t > 1. {
                assert!((state.last_output[0] - 0.8 * (t - 0.62)).abs() < 2e-15);
            }
        }
        Ok(())
    }

    fn accept_waves(channel: &mut Channel, end: f64, u: &[f64]) -> Result<()> {
        let step = crate::DenseStep {
            start: channel.state.time,
            end,
            middle: 0.5,
            first: channel.state.last_input.clone(),
            stage: u.to_vec(),
            last: u.into(),
            method: crate::Method::Trapezoidal,
        };
        channel.accept(&step, false, false, [0.; 3])
    }

    #[test]
    fn rounded_echo_and_ballistic_step_share_both_limits() -> Result<()> {
        use crate::passive::{RlgcLine, RlgcModel};
        let line = RlgcLine::single(1., 1., 250e-9, 0., 100e-12);
        let RlgcModel::Fitted { model, .. } = line.transient_model(None)? else {
            panic!("expected segmented line")
        };
        let s = model.segmented().unwrap();
        let (delay, echo, _) = s.taps[1];
        let td = s.td;
        let (_, reflection, through) = *s.taps.iter().find(|t| t.0 == td).unwrap();
        for offset in [-4., 4.] {
            let mut c = Channel::new(vec![Node(0), Node(1)], 1., model.clone());
            c.initialize(false, &[1., 0.]);
            // The first echo of a second launch straddles the original front.
            let launch = td - delay + offset * (td.next_up() - td);
            accept_waves(&mut c, launch, &[1., 0.])?;
            c.accept_jump(&[2., 0.]);
            accept_waves(&mut c, td - delay / 2., &[2., 0.])?;
            assert_eq!(c.next_break(c.state.time), Some(td));
            accept_waves(&mut c, td, &[2., 0.])?;
            let left = c.state.last_output.clone();
            assert_eq!(left[1], 0.);
            c.accept_jump(&[2., 0.]);
            let right = &c.state.last_output;
            assert!((right[0] - left[0] - reflection - echo).abs() < 1e-14);
            assert_eq!(right[1], through);
            assert_eq!(&*c.at(td.next_up()).output.eval(&[2., 0.]), &**right);
            assert!(c.next_break(td).unwrap() > td + arrival_roundoff(td));
        }
        Ok(())
    }

    #[test]
    fn failed_accept_keeps_in_flight_corners_and_accepted_state() -> Result<()> {
        let mut c = delayed_channel(vec![0., 0.5], vec![0.1; 4], vec![])?;
        accept_waves(&mut c, 0.25, &[0.5, 1.])?;
        let mut clean = c.clone();
        let saved = |channel: &Channel| {
            let mut w = crate::disk_io::Encoder(Vec::new());
            channel.encode(&mut w);
            w.0
        };
        let before = saved(&c);
        for (end, v) in [
            (0.25, 1.),
            (0.125, 1.),
            (f64::NAN, 1.),
            (2., f64::INFINITY),
            (2., f64::NAN),
            (2., f64::MAX),
        ] {
            assert!(accept_waves(&mut c, end, &[1., v]).is_err());
            assert_eq!(saved(&c), before);
        }
        for end in [0.5, 1., 2.] {
            for channel in [&mut c, &mut clean] {
                accept_waves(channel, end, &[0.125, -1.])?;
            }
            assert_eq!(saved(&c), saved(&clean));
        }
        Ok(())
    }

    #[test]
    fn pole_free_ramp_uses_launch_and_arrival_corners_without_a_global_slew_cap() -> Result<()> {
        use crate::{CircuitBuilder, Config, Simulator, Source, GROUND};
        let delay = 300e-12;
        let rise = 10e-12;
        let model = PassiveModel::from_modes(vec![delay / 2.; 2], vec![0., 1., 1., 0.], vec![])?;
        let mut b = CircuitBuilder::new();
        let [src, tx, rx] = ["src", "tx", "rx"].map(|name| b.node(name));
        b.voltage(src, GROUND, Source::Pwl(vec![(0., 0.), (rise, 1.)]));
        b.resistor(src, tx, 50.);
        b.resistor(rx, GROUND, 50.);
        b.passive_channel(&[tx, rx], 50., model.into())?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                rtol: 1e-4,
                initial_step: rise,
                max_step: 50e-12,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        for (stop, expected) in [(delay, 0.), (delay + rise / 2., 0.25), (2. * delay, 0.5)] {
            while sim.time < stop {
                sim.step(stop)?;
                assert!(
                    sim.stats.accepted < 100,
                    "step cap persisted at {}",
                    sim.time
                );
            }
            assert!((sim.voltage(rx) - expected).abs() < 1e-10);
        }
        Ok(())
    }

    #[test]
    fn interpolation_limit_relaxes_between_exponential_launch_and_arrival() -> Result<()> {
        use crate::{AnalyticWaveform, CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let [tx, rx] = ["tx", "rx"].map(|name| b.node(name));
        let edge =
            AnalyticWaveform::parse("exp", &[0., 1., 1e-9, 1e-12, 4e-9, 1e-12], 1e-12, 5e-9)?;
        b.voltage(tx, GROUND, Source::Analytic(edge));
        b.resistor(rx, GROUND, 50.);
        let model = PassiveModel::from_modes(vec![0.5e-9; 2], vec![0., 1., 1., 0.], vec![])?;
        b.passive_channel(&[tx, rx], 50., model.into())?;
        let c = b.build()?;
        let launch = c.interpolation_step_limit(1e-9);
        assert!(launch > 0. && launch < 1e-12);
        assert!(c.interpolation_step_limit(0.).is_infinite());
        assert!(c.interpolation_step_limit(1.5e-9) > 1e-9);
        assert_eq!(c.interpolation_step_limit(2e-9), launch);
        assert!(c.interpolation_step_limit(2.5e-9) > 1e-9);
        Ok(())
    }

    #[test]
    fn cold_static_flight_lands_before_the_first_jump_is_applied() -> Result<()> {
        use crate::{CircuitBuilder, Config, Method, Simulator, Source, GROUND};
        let delay = 1e-9;
        let model = PassiveModel::from_modes(vec![delay / 2.; 2], vec![0.25, 0., 0.5, 0.], vec![])?;
        let mut b = CircuitBuilder::new();
        let [src, tx, rx] = ["src", "tx", "rx"].map(|name| b.node(name));
        b.voltage(src, GROUND, Source::Dc(2.));
        b.resistor(src, tx, 1.);
        b.resistor(rx, GROUND, 1.);
        let id = b.passive_channel(&[tx, rx], 1., model.into())?;
        let cfg = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 2. * delay,
            max_step: 2. * delay,
            ..Default::default()
        };
        // The entire first flight fits in one step. The jump must be
        // detected while its right limit still lives in last_input.
        let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
        let (step, _) = sim.step(2. * delay)?;
        assert_eq!(step.end, delay);
        assert_eq!(step.last[rx.0], 0.);
        assert!((sim.voltage(rx) - 0.5).abs() < 1e-12);
        assert!((sim.passive_channel_energy(id) / delay - 1.).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn pole_free_paths_keep_independent_ramps_and_jump_limits_after_restart() -> Result<()> {
        use crate::disk_io::{Decoder, Encoder};
        // Cross the port order and leave one port disconnected. The two
        // reference-plane sums are 1 and 1.5, with no common plane delay.
        let mut direct = vec![0.; 25];
        direct[10] = 0.5;
        direct[16] = -0.25;
        let delays = vec![0.25, 0.5, 0.75, 1., 0.];
        let mut c = delayed_channel(delays.clone(), direct.clone(), vec![])?;
        c.accept_jump(&[1., 2., 0., 0., 0.]);
        let input = |t| [1. + t, 2. - t, 0., 0., 0.];
        accept_waves(&mut c, 0.75, &input(0.75))?;
        let mut w = Encoder(Vec::new());
        c.encode(&mut w);
        c.reset(false);
        c.decode(&mut Decoder(&w.0), 0.75, true)?;
        for (t, row, limit) in [(1., 2, 0.5), (1.5, 3, -0.5)] {
            accept_waves(&mut c, t, &input(t))?;
            assert!(c.jump_arrives(t));
            assert_eq!(c.state.last_output[row], 0.);
            c.accept_jump(&input(t));
            assert_eq!(c.state.last_output[row], limit);
        }
        accept_waves(&mut c, 1.625, &input(1.625))?;
        assert_eq!(c.state.last_output[2], 0.5 * 1.625);
        assert_eq!(c.state.last_output[3], -0.25 * 1.875);

        // A second flight from the same input still needs cell projection.
        direct[15] = 0.125;
        let split = delayed_channel(delays, direct, vec![])?;
        assert!(split.state.flights.is_none());
        Ok(())
    }

    #[test]
    fn filtered_flight_preserves_a_jump_and_integrates_the_arriving_ramp() -> Result<()> {
        let mode = crate::passive::Mode {
            pole: C::new(-2., 0.),
            residue: [0., 0.5, 0.5, 0.].map(|v| C::new(v, 0.)).to_vec(),
        };
        let mut channel = delayed_channel(vec![0.25, 0.75], vec![0., 0.25, 0.25, 0.], vec![mode])?;
        channel.accept_jump(&[1., 0.]);
        accept_waves(&mut channel, 0.5, &[2., 0.])?;
        accept_waves(&mut channel, 1., &[2., 0.])?;
        assert_eq!(channel.state.last_output[1], 0.);
        assert!(channel.jump_arrives(1.));
        channel.accept_jump(&[2., 0.]);
        assert_eq!(channel.state.last_output[1], 0.25);
        // At t = 1.25 the direct path sees 1.5. The pole sees a ramp
        // from 1 to 1.5 with a trapezoidal forcing coefficient of 1/5.
        accept_waves(&mut channel, 1.25, &[2., 0.])?;
        assert!((channel.state.last_output[1] - 0.625).abs() <= f64::EPSILON);
        Ok(())
    }

    #[test]
    fn multiport_filtered_ramps_match_the_single_pole_response() -> Result<()> {
        // The extra port is isolated in the three-port case. In the
        // four-port case it launches a second ramp with a longer flight.
        for n in [3, 4] {
            let mut residue = vec![C::default(); n * n];
            residue[n] = C::new(0.5, 0.);
            residue[1] = residue[n];
            if n == 4 {
                residue[3 * n + 2] = residue[n];
            }
            let mode = crate::passive::Mode {
                pole: C::new(-2., 0.),
                residue,
            };
            let mut previous = f64::INFINITY;
            for intervals in [16, 32, 64] {
                let delays = [0.25, 0.75, 0.5, 1.][..n].to_vec();
                let mut channel = delayed_channel(delays, vec![0.; n * n], vec![mode.clone()])?;
                let mut peak = 0_f64;
                for k in 1..=2 * intervals {
                    let t = f64::from(k) / f64::from(intervals);
                    accept_waves(&mut channel, t, &[t, 0., -t, 0.][..n])?;
                    let exact = |u: f64| 0.5 * (u + 0.5 * (-2. * u).exp_m1());
                    let y = &channel.state.last_output;
                    peak = peak.max((y[1] - exact((t - 1.).max(0.))).abs());
                    if n == 4 {
                        peak = peak.max((y[3] + exact((t - 1.5).max(0.))).abs());
                    }
                }
                assert!(
                    peak < 1.3e-4 && peak < previous / 3.9,
                    "{n} ports: {peak:e}"
                );
                previous = peak;
            }
        }
        Ok(())
    }

    #[test]
    fn static_flight_preserves_both_step_limits_and_energy_after_restart() -> Result<()> {
        use crate::disk_io::{Decoder, Encoder};
        let encode = |c: &Channel| {
            let mut bytes = Encoder(Vec::new());
            c.encode(&mut bytes);
            bytes.0
        };
        for n in [2, MAX_PORTS] {
            // Reflection keeps the two-port off the matched transport path.
            let mut direct = vec![0.; n * n];
            direct[0] = 0.25;
            direct[(n - 1) * n] = 0.5;
            let mut channel = delayed_channel(vec![0.5; n], direct, vec![])?;
            let delay = channel.state.model.static_flight().unwrap();
            let mut u = vec![0.; n];
            let t0 = 0.25;
            let h = 0.125;
            accept_waves(&mut channel, t0, &u)?;
            u[0] = 1.;
            channel.accept_jump(&u);
            assert_eq!(channel.supplied_energy(), 0.);
            accept_waves(&mut channel, t0 + h, &u)?;
            assert_eq!(channel.supplied_energy(), h);

            let saved = encode(&channel);
            let mut resumed = channel.clone();
            resumed.reset(false);
            resumed.decode(&mut Decoder(&saved), t0 + h, true)?;
            let arrival = t0 + delay;
            let mut y = vec![0.; n];
            y[0] = 0.25;
            y[n - 1] = 0.5;
            for c in [&mut channel, &mut resumed] {
                assert_eq!(c.next_break(delay), Some(arrival));
                assert!(c.jump_arrives(arrival));
                accept_waves(c, delay, &u)?;
                accept_waves(c, arrival, &u)?;
                assert!(c.state.last_output.iter().all(|&x| x == 0.));
                assert_eq!(c.supplied_energy(), delay);
                c.stamp(arrival, false, |_| false, |law| assert_eq!(law.eval(&u), y));
                c.accept_jump(&u);
                assert_eq!(&*c.state.last_output, y);
                assert_eq!(c.at(arrival.next_up()).output.eval(&u), y);
                accept_waves(c, arrival + h, &u)?;
                assert_eq!(
                    c.supplied_energy(),
                    delay + h * (1. - 0.25 * 0.25 - 0.5 * 0.5)
                );
            }
            assert_eq!(encode(&channel), encode(&resumed));
        }
        Ok(())
    }

    #[test]
    fn dispersive_rlgc_step_drives_the_full_first_interval() -> Result<()> {
        let model = dispersive_model()?;
        let through = model.through.unwrap();
        assert_eq!(through.mismatch, 0.);
        assert!(!model.modes.is_empty());
        let mut c = Channel::new(vec![Node(0), Node(1)], 1., model.clone());
        c.initialize(true, &[0.; 2]);
        let t0 = through.td / 8.;
        let end = t0 + through.td / 16.;
        let h = end - t0;
        accept_waves(&mut c, t0, &[0.; 2])?;
        let stale = c.at(end);
        let u = [1., 0.];
        c.accept_jump(&u);
        let r0 = model.direct[0];
        assert_eq!(&*c.state.last_output, &[r0, 0.]);
        assert_eq!(c.supplied_energy(), 0.);
        assert_eq!(c.next_break(through.td), Some(t0 + through.td));
        assert!(!Arc::ptr_eq(&stale, &c.at(end)));
        accept_waves(&mut c, end, &u)?;
        // A unit step from rest drives both endpoints of the bilinear update.
        for (m, pair) in model.modes.iter().zip(c.state.states.as_chunks::<2>().0) {
            let expected = C::new(-m.pole.re * h, 0.) / (C::new(1., 0.) - m.pole * (0.5 * h));
            assert!((pair[0] - expected).abs() <= 8. * f64::EPSILON * expected.abs());
            assert_eq!(pair[1], C::default());
        }
        let r1 = c.state.last_output[0];
        assert_eq!(c.state.last_output[1], 0.);
        let expected = h * (1. - (r0 * r0 + r0 * r1 + r1 * r1) / 3.);
        assert!((c.supplied_energy() - expected).abs() <= 8. * f64::EPSILON * h);
        Ok(())
    }

    fn dispersive_model() -> Result<Arc<PassiveModel>> {
        use crate::passive::{RlgcLine, RlgcModel};
        let mut line = RlgcLine::single(1., 10., 250e-9, 0., 100e-12);
        line.rs = Some(vec![1e-5]);
        let RlgcModel::Fitted { model, .. } = line.transient_model(None)? else {
            panic!("expected a dispersive fit")
        };
        Ok(model)
    }

    #[test]
    fn dispersive_narrow_pulse_does_not_spread_over_the_next_launch_cell() -> Result<()> {
        let model = dispersive_model()?;
        let td = model.through.unwrap().td;
        let mut c = Channel::new(vec![Node(0), Node(1)], 1., model);
        c.initialize(true, &[0.; 2]);
        let rise = td / 8.;
        let fall = rise + td / 64.;
        accept_waves(&mut c, rise, &[0.; 2])?;
        c.accept_jump(&[1., 0.]);
        assert_eq!(c.supplied_energy(), 0.);
        accept_waves(&mut c, fall, &[1., 0.])?;
        c.accept_jump(&[0.; 2]);
        assert!(c.supplied_energy() > 0.);
        accept_waves(&mut c, fall + td / 4., &[0.; 2])?;
        assert!(c.supplied_energy() >= 0.);
        while c.state.time < 3. * td {
            let end = (c.state.time + td / 256.).min(3. * td);
            accept_waves(&mut c, end, &[0.; 2])?;
            let energy = c.supplied_energy();
            assert!(energy >= 0., "t/td = {}, energy {energy:e}", end / td);
        }
        Ok(())
    }

    #[test]
    fn cold_dispersive_jump_reflects_at_a_mismatched_reference() -> Result<()> {
        let line = Through {
            td: 1.,
            mismatch: 0.25,
            dc: 0.5,
        };
        let model = PassiveModel::realize(
            vec![0.5; 2],
            vec![0., 0.5, 0.5, 0.],
            vec![],
            Some(line),
            None,
        )?;
        let mut c = Channel::new(vec![Node(0), Node(1)], 1., model.into());
        let u = [1., 0.];
        c.initialize(false, &u);
        // The solver checks for arrivals before committing the flight.
        // The external incident wave stays fixed at both projections.
        let rho = line.mismatch;
        let sent = line.dc * (1. - rho * rho);
        assert!(c.jump_arrives(1.));
        accept_waves(&mut c, 1., &u)?;
        assert_eq!(&*c.state.last_output, &[rho, 0.]);
        c.accept_jump(&u);
        assert_eq!(&*c.state.last_output, &[rho, sent]);
        assert_eq!(c.next_break(1.), Some(2.));
        assert!(c.jump_arrives(2.));
        accept_waves(&mut c, 2., &u)?;
        assert_eq!(&*c.state.last_output, &[rho, sent]);
        c.accept_jump(&u);
        assert_eq!(&*c.state.last_output, &[rho - line.dc * rho * sent, sent]);
        Ok(())
    }

    #[test]
    fn narrow_pulse_energy_and_arrivals_survive_restart() -> Result<()> {
        use crate::{CircuitBuilder, Config, Simulator, Source, GROUND};
        let dispersive = dispersive_model()?;
        let td = dispersive.through.unwrap().td;
        let flight = PassiveModel::from_modes(vec![td / 2.; 2], vec![0.25, 0., 0.5, 0.], vec![])?;
        for model in [dispersive, Arc::new(flight)] {
            for (adaptive, h, width) in [
                (false, 0.08, 0.005),
                (false, 0.02, 0.005),
                (true, 0.08, 2e-5),
            ] {
                let rise = 0.08 * td;
                let fall = rise + width * td;
                let mut b = CircuitBuilder::new();
                let [src, tx, rx] = ["src", "tx", "rx"].map(|name| b.node(name));
                b.voltage(
                    src,
                    GROUND,
                    Source::Pwl(vec![
                        (0., 0.),
                        (rise, 0.),
                        (rise, 1.),
                        (fall, 1.),
                        (fall, 0.),
                    ]),
                );
                b.resistor(src, tx, 50.);
                b.resistor(rx, GROUND, 50.);
                let id = b.passive_channel(&[tx, rx], 50., model.clone())?;
                let circuit = b.build()?;
                let cfg = Config {
                    adaptive,
                    initial_step: h * td,
                    max_step: h * td,
                    ..Default::default()
                };
                let fresh = || Simulator::new(circuit.clone(), cfg.clone(), vec![], true);
                let mut sim = fresh()?;
                let mut resumed: Option<Simulator> = None;
                let mut arrivals = Vec::new();
                let stop = 3. * td;
                while sim.time < stop {
                    let (step, _) = sim.step(stop)?;
                    let energy = sim.passive_channel_energy(id);
                    assert!(
                        energy >= -1e-24,
                        "adaptive={adaptive}, h={h}, t/td={}, energy {energy:e}",
                        sim.time / td
                    );
                    if sim.time == rise + td || sim.time == fall + td {
                        arrivals.push(sim.voltage(rx) - step.last[rx.0]);
                    }
                    if let Some(other) = &mut resumed {
                        let (replay, _) = other.step(stop)?;
                        assert_eq!(step.end.to_bits(), replay.end.to_bits());
                        assert_eq!(sim.trajectory_hash, other.trajectory_hash);
                        assert_eq!(energy.to_bits(), other.passive_channel_energy(id).to_bits());
                        assert!(sim
                            .x
                            .iter()
                            .zip(other.x.iter())
                            .all(|(a, b)| a.to_bits() == b.to_bits()));
                    } else if sim.time == fall {
                        let mut bytes = vec![];
                        sim.save_analog(&mut bytes)?;
                        let mut other = fresh()?;
                        other.restart_analog(bytes.as_slice())?;
                        resumed = Some(other);
                    }
                }
                assert!(resumed.is_some());
                assert_eq!(arrivals.len(), 2);
                let amplitude = 0.5 * model.direct[2];
                assert!((arrivals[0] - amplitude).abs() < 1e-12, "{arrivals:?}");
                assert!((arrivals[1] + amplitude).abs() < 1e-12, "{arrivals:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn trial_cache_promotes_hits_and_detaches_on_state_change() -> Result<()> {
        let model = PassiveModel::from_modes(vec![0., 1.], vec![0., 0.5, 0.5, 0.], vec![])?;
        let mut channel = Channel::new(vec![Node(0), Node(1)], 1., Arc::new(model));
        let a = channel.at(1.);
        let b = channel.at(2.);
        assert!(Arc::ptr_eq(&a, &channel.at(1.)));
        let c = channel.at(3.);
        assert!(Arc::ptr_eq(&a, &channel.at(1.)));
        assert!(Arc::ptr_eq(&c, &channel.at(3.)));
        assert!(!Arc::ptr_eq(&b, &channel.at(2.)));
        let snapshot = channel.clone();
        channel.initialize(true, &[1., 2.]);
        assert!(Arc::ptr_eq(&c, &snapshot.at(3.)));
        assert!(!Arc::ptr_eq(&c, &channel.at(3.)));
        let plus = channel.at(0.);
        let minus = channel.at(-0.);
        assert_eq!(minus.end.to_bits(), (-0.0_f64).to_bits());
        assert!(Arc::ptr_eq(&plus, &channel.at(0.)));
        channel.accept_jump(&[3., 4.]);
        assert!(!Arc::ptr_eq(&plus, &channel.at(0.)));
        assert!(!Arc::ptr_eq(&minus, &channel.at(-0.)));
        Ok(())
    }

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
    fn delayed_mean_survives_steps_of_a_few_ulps() -> Result<()> {
        // Shifting by half an ulp ties, so a one-ulp step rounds to zero or two.
        let delay = 0.25 + 0.5 * f64::EPSILON;
        let model = PassiveModel::from_modes(vec![0.1, delay], vec![0., 0., 0.5, 0.], vec![])?;
        let mut state = WaveState::new(Arc::new(model));
        for k in 1..=24 {
            state.advance(f64::from(k) / 16., &[1., 0.])?;
        }
        // Rounding both ends of the delayed interval must not change its mean.
        for ulps in [1, 1, 2, 3, 5, 7, 100, 1000] {
            let end = f64::from_bits(state.time().to_bits() + ulps);
            let y = state.advance(end, &[1., 0.])?;
            assert!((y[1] - 0.5).abs() < 1e-12, "{ulps} ulps: {}", y[1]);
        }
        Ok(())
    }

    // A constant wave through one delay, accepted up to t = 1.5.
    fn constant_wave(delay: f64) -> Result<WaveState> {
        let model = PassiveModel::from_modes(vec![0., delay], vec![0., 0., 0.5, 0.], vec![])?;
        let mut state = WaveState::steady(Arc::new(model), &[1., 0.]);
        for k in 1..=24 {
            state.advance(f64::from(k) / 16., &[1., 0.])?;
        }
        Ok(state)
    }

    #[test]
    fn delayed_mean_is_exact_when_history_and_new_cells_overlap() -> Result<()> {
        // Both shifted edges tie away from t = 1.5: two stored ulps and two
        // new ones cover a step of only three.
        let mut state = constant_wave(1.5 * f64::EPSILON)?;
        let y = state.advance(1.5 + 3. * f64::EPSILON, &[1., 0.])?;
        assert_eq!(y[1], 0.5);
        // Sweep every split, including edges that round together.
        for half_ulps in 1..=24 {
            let delay = 0.5 * f64::from(half_ulps) * f64::EPSILON;
            let state = constant_wave(delay)?;
            for ulps in 1..=24 {
                let mut state = state.clone();
                // Two steps cover both tie directions.
                for _ in 0..2 {
                    let end = state.time() + f64::from(ulps) * f64::EPSILON;
                    let y = state.advance(end, &[1., 0.])?;
                    assert!(
                        (y[1] - 0.5).abs() <= 2. * f64::EPSILON,
                        "delay {half_ulps}/2 ulps, step {ulps} ulps: {}",
                        y[1]
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn delayed_mean_has_no_step_size_cutoff() -> Result<()> {
        // The shifted interval is 1536 ulps wide for a step of 1537.
        let state = constant_wave(0.25 + 0.5 * f64::EPSILON)?;
        for ulps in [1, 1023, 1024, 1025, 1537, 4097, 1 << 20 | 1] {
            let end = 1.5 + f64::from(ulps) * f64::EPSILON;
            let y = state.clone().advance(end, &[1., 0.])?;
            assert_eq!(y[1], 0.5, "{ulps} ulps");
        }
        Ok(())
    }

    // The same through gain realized as one transport tap, and as a
    // dispersive line with and without a pole and a reference mismatch.
    fn through_waves(td: f64) -> Result<[(&'static str, WaveState); 3]> {
        let direct = vec![0., 0.5, 0.5, 0.];
        let line = |mismatch, dc, modes| {
            let through = Through { td, mismatch, dc };
            PassiveModel::realize(
                vec![td * 0.5; 2],
                direct.clone(),
                modes,
                Some(through),
                None,
            )
        };
        let mode = crate::passive::Mode {
            pole: C::new(-1., 0.),
            residue: [0., 0.25, 0.25, 0.].map(|v| C::new(v, 0.)).to_vec(),
        };
        let transport = PassiveModel::from_modes(vec![td * 0.5; 2], direct.clone(), vec![])?;
        assert!(transport.transport_taps().is_some());
        let settle = |model| -> Result<WaveState> {
            let mut state = WaveState::steady(Arc::new(model), &[1., 0.]);
            for k in 1..=24 {
                state.advance(f64::from(k) / 16., &[1., 0.])?;
            }
            Ok(state)
        };
        Ok([
            ("transport", settle(transport)?),
            ("dispersive", settle(line(0., 0.5, vec![])?)?),
            ("mismatched", settle(line(0.25, 0.75, vec![mode])?)?),
        ])
    }

    fn through_mean_stays_constant(td: f64, steps: &[u32], kind: usize) -> Result<()> {
        let (name, state) = &through_waves(td)?[kind];
        for &ulps in steps {
            let mut state = state.clone();
            let expected = state.last_output.clone();
            // Two steps cover both tie directions.
            for _ in 0..2 {
                let end = state.time() + f64::from(ulps) * f64::EPSILON;
                let y = state.advance(end, &[1., 0.])?;
                for (y, want) in y.iter().zip(expected.iter()) {
                    assert!(
                        (y - want).abs() <= 8. * f64::EPSILON,
                        "{name}: delay {td:e}, step {ulps} ulps: {y} instead of {want}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn transport_mean_weights_the_sampled_interval() -> Result<()> {
        let steps: Vec<_> = (1..=24).collect();
        for quarter_ulps in 1..=48 {
            let td = 0.25 * f64::from(quarter_ulps) * f64::EPSILON;
            through_mean_stays_constant(td, &steps, 0)?;
        }
        Ok(())
    }

    #[test]
    fn dispersive_mean_weights_the_sampled_interval() -> Result<()> {
        let steps: Vec<_> = (1..=24).collect();
        for quarter_ulps in 1..=48 {
            let td = 0.25 * f64::from(quarter_ulps) * f64::EPSILON;
            through_mean_stays_constant(td, &steps, 1)?;
            through_mean_stays_constant(td, &steps, 2)?;
        }
        Ok(())
    }

    #[test]
    fn transport_mean_of_stored_launches_uses_the_shifted_width() -> Result<()> {
        let steps = [1, 3, 1023, 1024, 1025, 1537, 4097, 1 << 20 | 1];
        through_mean_stays_constant(0.25 + 0.5 * f64::EPSILON, &steps, 0)
    }

    #[test]
    fn dispersive_mean_of_stored_launches_uses_the_shifted_width() -> Result<()> {
        let steps = [1, 3, 1023, 1024, 1025, 1537, 4097, 1 << 20 | 1];
        for kind in [1, 2] {
            through_mean_stays_constant(0.25 + 0.5 * f64::EPSILON, &steps, kind)?;
        }
        Ok(())
    }

    #[test]
    fn narrow_multicell_means_do_not_cancel_running_integrals() -> Result<()> {
        // At t = 1.5 the running integral is near 1.125, where each stored
        // increment of 0.75 ulp rounds to a whole one.
        let u = f64::EPSILON;
        let td = 4. * u;
        let direct = |g| vec![0., g, g, 0.];
        let line = Through {
            td,
            mismatch: 0.,
            dc: 0.5,
        };
        let generic = PassiveModel::from_modes(vec![0., td], vec![0., 0., 0.5, 0.], vec![])?;
        let transport = PassiveModel::from_modes(vec![td * 0.5; 2], direct(1.), vec![])?;
        let dispersive =
            PassiveModel::realize(vec![td * 0.5; 2], direct(0.5), vec![], Some(line), None)?;
        assert!(generic.delayed_nport());
        assert!(transport.transport_taps().is_some());
        assert!(dispersive.through.is_some());
        // Transport stores the incident wave, the others the scattered one.
        let mut means = vec![];
        for (model, u0) in [(generic, 1.5), (transport, 0.75), (dispersive, 1.5)] {
            let mut state = WaveState::steady(Arc::new(model), &[u0, 0.]);
            for k in (0..=4).rev() {
                state.advance(1.5 - f64::from(k) * u, &[u0, 0.])?;
            }
            means.push(state.advance(1.5 + 5. * u, &[u0, 0.])?[1]);
        }
        assert_eq!(means, [0.75; 3], "generic, transport, dispersive");
        Ok(())
    }

    #[test]
    fn narrow_means_compensate_cancelling_cells() -> Result<()> {
        const TINY: f64 = 0.5 * f64::EPSILON;
        let mut log = History::new(1);
        let mut start = 0.;
        for value in [0., 1., TINY, -1., 0.] {
            log.push(start, start + 1., &[value])?;
            start += 1.;
        }
        let window = log.read();
        // Cancelling whole cells, then cancelling partial cells at the edges.
        for (lo, hi) in [(0.5, 4.5), (1.5, 3.5)] {
            let mean = window.average_part(lo, hi, 0, 0., hi - lo);
            assert_eq!(mean, TINY / (hi - lo));
        }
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
                assert!(log.read().ends()[0] >= t - 2.5);
                assert_eq!(*log.read().ends().last().unwrap(), t);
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

    // Accept a projected step to `end` that stores the given launch levels.
    fn launch(channel: &mut Channel, end: f64, levels: &[f64]) -> Result<()> {
        let trial = channel.state.trial(end, true);
        assert!(matches!(trial.rule, WaveRule::Projected));
        // The stored level is (old + 2 u) / 3.
        let u: Vec<_> = levels
            .iter()
            .zip(channel.state.last_input.iter())
            .map(|(v, old)| (3. * v - old) / 2.)
            .collect();
        channel.state.commit(&trial, &u)?;
        channel.clear_cache();
        Ok(())
    }

    fn delayed_channel(
        delays: Vec<f64>,
        direct: Vec<f64>,
        modes: Vec<crate::passive::Mode>,
    ) -> Result<Channel> {
        let n = delays.len();
        let model = PassiveModel::from_modes(delays, direct, modes)?;
        let mut channel = Channel::new((0..n).map(Node).collect(), 1., Arc::new(model));
        channel.initialize(true, &vec![0.; n]);
        Ok(channel)
    }

    // Distance of the prescribed midpoint wave from the chord, and the shift
    // applied to its row for LTE control.
    fn midpoint(channel: &Channel, h: f64, i: usize) -> (f64, f64) {
        let state = &channel.state;
        let (mid, end) = (state.time + 0.5 * h, state.time + h);
        let wave = |t| channel.at(t).output.eval(&state.last_input)[i];
        let excursion = wave(mid) - 0.5 * (state.last_output[i] + wave(end));
        let mut rhs = vec![0.; channel.waves.len()];
        let corrected = channel.correct_midpoint_rhs(mid, end, &mut rhs);
        assert_eq!(corrected, rhs.iter().any(|&v| v != 0.));
        (excursion, rhs[i])
    }

    #[test]
    fn one_way_pole_retains_midpoint_curvature_under_refinement() -> Result<()> {
        let mode = crate::passive::Mode {
            pole: C::new(-2., 0.),
            residue: [0., 0., 0.5, 0.].map(|v| C::new(v, 0.)).to_vec(),
        };
        let mut channel = delayed_channel(vec![0.25, 0.75], vec![0.; 4], vec![mode])?;
        accept_waves(&mut channel, 1., &[1., 0.])?;
        // The unit ramp just reached the pole. Trapezoidal integration
        // of y' = t - 2y gives y(h) = h² / (2 + 2h) from this point.
        let y = |h: f64| h * h / (2. + 2. * h);
        for h in [0.5, 0.25, 0.125] {
            let (excursion, shift) = midpoint(&channel, h, 1);
            assert!((excursion - (y(h / 2.) - y(h) / 2.)).abs() < 1e-15);
            assert_eq!(shift, 0.);
        }
        Ok(())
    }

    #[test]
    fn midpoint_keeps_a_short_bipolar_excursion_on_one_active_path() -> Result<()> {
        const CELL: f64 = 1. / 16.;
        // S21 carries the signal. Reflect the silent second input to
        // exercise projected cells even when the through is pole-free.
        for n in [2, 5] {
            let mut delays: Vec<_> = (0..n).map(|k| 0.3 * k as f64).collect();
            delays[1] = 1.;
            let mut direct = vec![0.; n * n];
            direct[n] = 0.5;
            direct[n + 1] = 0.25;
            let mut channel = delayed_channel(delays, direct, vec![])?;
            for k in 1..=23 {
                let level = match k {
                    9 => 1.,
                    10 => -1.,
                    _ => 0.,
                };
                let mut u = vec![0.; n];
                u[0] = level;
                launch(&mut channel, f64::from(k) * CELL, &u)?;
                // The first level arrives at 1.5, and the second at 1.5625.
                if k == 23 {
                    // One quiet cell, then both levels in the same step.
                    let (excursion, shift) = midpoint(&channel, 3. * CELL, 1);
                    assert!(excursion.abs() > 0.1, "{excursion}");
                    assert_eq!(shift, 0.);
                }
            }
            launch(&mut channel, 1.5, &vec![0.; n])?;
            // Exactly the two opposite levels: their mean is zero.
            assert_eq!(channel.at(1.5 + 2. * CELL).output.bias[1], 0.);
            let (excursion, shift) = midpoint(&channel, 2. * CELL, 1);
            assert!(excursion.abs() > 0.5, "{excursion}");
            assert_eq!(shift, 0.);
            // A step on the launch mesh sees one level and moves to the chord.
            for h in [CELL, 0.5 * CELL] {
                let (excursion, shift) = midpoint(&channel, h, 1);
                assert!(excursion.abs() > 0.1);
                assert!((excursion - shift).abs() < 1e-15);
            }
        }
        Ok(())
    }

    #[test]
    fn midpoint_keeps_opposing_launches_within_a_step_of_a_few_ulps() -> Result<()> {
        const U: f64 = f64::EPSILON;
        let mut channel = delayed_channel(vec![0., 1.], vec![0., 0., 0.5, 0.25], vec![])?;
        // Opposite levels start at 0.5 and 0.5 + 4 ulps and arrive at 1.5.
        for (end, level) in [
            (0.5, 0.),
            (0.5 + 4. * U, 1.),
            (0.5 + 8. * U, -1.),
            (1., 0.),
            (1.5, 0.),
        ] {
            launch(&mut channel, end, &[level, 0.])?;
        }
        let end = 1.5 + 8. * U;
        assert_eq!(channel.state.crossed_levels(end), [false, true]);
        let (excursion, shift) = midpoint(&channel, 8. * U, 1);
        // The projected rule scales the mean of 0.5 over the first half by 1.5.
        assert_eq!((excursion, shift), (0.75, 0.));
        // Either half stays on the launch mesh and meets a single level.
        assert_eq!(channel.state.crossed_levels(1.5 + 4. * U), [false; 2]);
        launch(&mut channel, 1.5 + 4. * U, &[0.; 2])?;
        assert_eq!(channel.state.crossed_levels(end), [false; 2]);
        Ok(())
    }

    #[test]
    fn midpoint_curvature_excludes_inputs_hidden_by_the_output_delay() -> Result<()> {
        const H: f64 = 0.25;
        let mode = crate::passive::Mode {
            pole: C::new(-8., 0.),
            residue: [0., 0., 0.5, 0.].map(|v| C::new(v, 0.)).to_vec(),
        };
        // S11 has a different flight time from S21, keeping the two delay
        // planes separate without changing the observed transmission.
        let mut channel = delayed_channel(vec![1., 0.5 * H], vec![0.25, 0., 0., 0.], vec![mode])?;
        // Launch a step that enters the core at 2 + 0.75 H.
        let edge = 1. + 0.75 * H;
        for k in 1..=32 {
            let t = f64::from(k) / 16.;
            let level = if t > edge { 1. } else { 0. };
            launch(&mut channel, t, &[level, 0.])?;
        }
        assert_eq!(channel.state.time, 2.);
        // The mode has moved by the end of the step, but its output has not.
        let end = channel.at(2. + H);
        assert!(end.states[0].re > 0.1);
        assert_eq!(end.output.bias[1], 0.);
        assert_eq!(midpoint(&channel, H, 1), (0., 0.));
        // The partial recursion ends on the accepted one.
        let state = &channel.state;
        let full = state.modal_change(&end, end.end);
        let near = state.modal_change(&end, end.end.next_down());
        assert!((full[0] - near[0]).abs() < 1e-12);
        assert!(state
            .modal_change(&end, 2. + 0.5 * H)
            .iter()
            .all(|z| *z == C::default()));
        Ok(())
    }

    #[test]
    fn midpoint_survives_collapsed_shifted_endpoints() -> Result<()> {
        // Shifting by half an ulp ties, so a one-ulp step can round to zero.
        let delay = 0.25 + 0.5 * f64::EPSILON;
        let mut channel = delayed_channel(vec![0.1, delay], vec![0., 0., 0.5, 0.25], vec![])?;
        for k in 1..=24 {
            launch(&mut channel, f64::from(k) / 16., &[f64::from(k % 3), 0.])?;
        }
        let mut collapsed = 0;
        for _ in 0..4 {
            let t = channel.state.time;
            for ulps in 1..=24 {
                let end = t + f64::from(ulps) * f64::EPSILON;
                if end - delay <= t - delay {
                    collapsed += 1;
                    assert_eq!(channel.state.crossed_levels(end), [false; 2]);
                }
                let mut rhs = [0.; 2];
                for k in 0..=ulps {
                    let mid = t + f64::from(k) * f64::EPSILON;
                    channel.correct_midpoint_rhs(mid, end, &mut rhs);
                }
                assert!(rhs.iter().all(|v| v.is_finite()));
            }
            launch(&mut channel, t + f64::EPSILON, &[1., 0.])?;
        }
        assert!(collapsed > 0);
        Ok(())
    }
}
