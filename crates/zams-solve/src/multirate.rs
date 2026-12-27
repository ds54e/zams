//! Compound backward Euler with Gauss–Seidel waveform relaxation.
//!
//! Supply a single [Block] in global node coordinates. Resistors may cross
//! the partition. All other devices, including their charge and branch rows,
//! belong to one side. The two local Newton workspaces never stamp the other
//! side's devices. A third, unsplit [Circuit] owns DC, certification and retry.
//!
//! Fast stages sample the linear slow waveform. The slow stage uses the new
//! fast endpoint. Acceptance checks both the compound stencil and the last
//! fine interval of the emitted waveform against the original MNA equations.
//! These are discrete residual tests, not a bound on global truncation error.

pub use crate::delta_eco::{Block, Device};
use crate::{
    error,
    linear::{all_finite, parallel, Backend},
    Circuit, CircuitBuilder, Config, DeviceEval, LimitedNrTelemetry, Method, Node, Result,
    Simulator, Source, GROUND,
};

#[derive(Clone, Copy, Debug)]
pub struct MultirateConfig {
    /// Macro step and end time in seconds. A short last window still has M steps.
    pub macro_step: f64,
    pub stop: f64,
    pub ratio: usize,
    pub max_wr_iters: usize,
    /// Maximum change in any interpolated interface voltage, in volts.
    pub wr_tol: f64,
    /// Absolute tolerance on each joined KCL (A) and KVL (V) equation.
    pub residual_tol: f64,
    /// Strict excitation and state increment threshold in SI units. Zero disables bypass.
    pub latency_tol: f64,
    pub workers: usize,
}

impl MultirateConfig {
    fn mesh(self) -> Result<Vec<f64>> {
        if ![self.macro_step, self.stop, self.wr_tol, self.residual_tol]
            .iter()
            .all(|v| v.is_finite() && *v > 0.)
            || !self.latency_tol.is_finite()
            || self.latency_tol < 0.
            || self.ratio < 2
            || self.max_wr_iters == 0
            || self.workers == 0
        {
            return Err(error("invalid multirate controls"));
        }
        let windows = (self.stop / self.macro_step).ceil().max(1.) as usize;
        let size = windows
            .checked_mul(self.ratio)
            .and_then(|n| n.checked_add(1))
            .ok_or_else(|| error("multirate mesh overflow"))?;
        let mut times = Vec::new();
        times
            .try_reserve_exact(size)
            .map_err(|_| error("multirate mesh too large"))?;
        times.push(0.);
        for k in 1..=windows {
            let start = *times.last().unwrap();
            let nominal = k as f64 * self.macro_step;
            let end = if k == windows || nominal >= self.stop.next_down() {
                self.stop
            } else {
                nominal
            };
            for i in 1..=self.ratio {
                let t = interpolate(start, end, i as f64 / self.ratio as f64);
                let dt = t - times.last().unwrap();
                if !(t.is_finite() && dt > 0. && dt.recip().is_finite()) {
                    return Err(error("unrepresentable multirate step"));
                }
                times.push(t);
            }
            if end == self.stop {
                break;
            }
        }
        Ok(times)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MultirateMode {
    WaveformRelaxation,
    LatencyBypass,
    MonolithicFallback,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WindowReport {
    pub mode: MultirateMode,
    pub wr_iters: usize,
    /// Worst accepted absolute joined residual, including every step on retry.
    pub residual_inf: f64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MultirateStats {
    /// Attempted transient Newton iterations. Failed sweeps count, coupled
    /// retries count on both sides, and slow_evals includes cache stamps.
    pub fast_evals: u64,
    pub slow_evals: u64,
    /// Sparse numeric factorizations plus refactors, excluding DC.
    pub slow_sparse_lus: u64,
    pub cache_stamps: u64,
    pub bypasses: usize,
    pub fallbacks: usize,
}

#[derive(Debug)]
pub struct MultirateTrace {
    /// Initial DC point followed by all micro endpoints.
    pub times: Vec<f64>,
    /// Sample-major, voltages in global node order then voltage-source
    /// branch currents in declaration order. Slow interiors are interpolated.
    pub states: Vec<Vec<f64>>,
    pub windows: Vec<WindowReport>,
    pub stats: MultirateStats,
}

fn interpolate(a: f64, b: f64, u: f64) -> f64 {
    if u == 1. {
        b
    } else {
        a + u * (b - a)
    }
}

struct Part {
    circuit: Circuit,
    // Local to global MNA rows, including branch currents.
    rows: Vec<usize>,
}

impl Part {
    fn gather(&self, x: &[f64]) -> Vec<f64> {
        self.rows.iter().map(|&i| x[i]).collect()
    }
}

struct Port {
    fast: usize,
    slow: usize,
    g: f64,
}

struct System<'a> {
    fast: Part,
    slow: Part,
    joined: Circuit,
    ports: Vec<Port>,
    slow_sources: Vec<&'a Source>,
}

fn stamp(
    b: &mut CircuitBuilder,
    device: &Device,
    [p, n, s, bulk]: [Node; 4],
) -> Result<Option<Node>> {
    match device {
        Device::Resistor(_, _, r) => b.resistor(p, n, *r),
        Device::Capacitor(_, _, c) => {
            if !c.is_finite() || *c <= 0. {
                return Err(error("invalid multirate capacitance"));
            }
            b.capacitor(p, n, *c);
        }
        Device::Current(_, _, src) => b.current(p, n, src.clone()),
        Device::Voltage(_, _, src) => return Ok(Some(b.voltage(p, n, src.clone()))),
        Device::Diode(_, _, isat, vt) => {
            if ![isat, vt].iter().all(|v| v.is_finite() && **v > 0.) {
                return Err(error("invalid multirate diode"));
            }
            b.diode(p, n, *isat, *vt);
        }
        Device::Mos1(m) => {
            let mut mos = m.as_ref().clone();
            mos.terminals = [p, n, s, bulk];
            mos.validate_parameters()?;
            b.mos1(mos);
        }
    }
    Ok(None)
}

fn build(mut b: CircuitBuilder, rows: usize, workers: usize) -> Result<Circuit> {
    b.set_newton_tolerances(1e-11, 1e-15, 1e-12)?;
    let c = b.build()?;
    // E.g. a stiff wire converted to an extra current unknown.
    if c.initial().len() != rows {
        return Err(error("multirate circuit has unowned MNA rows"));
    }
    c.set_osdi_workers(workers);
    Ok(c)
}

impl<'a> System<'a> {
    fn new(net: &'a Block, fast: &[Node], slow: &[Node], workers: usize) -> Result<Self> {
        if fast.is_empty() || slow.is_empty() || fast.len() + slow.len() != net.nodes {
            return Err(error("expected two complete nonempty multirate partitions"));
        }
        let mut local = vec![None; net.nodes];
        let mut blocks = [CircuitBuilder::new(), CircuitBuilder::new()];
        let mut rows = [Vec::new(), Vec::new()];
        for (side, nodes) in [fast, slow].into_iter().enumerate() {
            for &Node(i) in nodes {
                if i >= net.nodes || local[i].is_some() {
                    return Err(error("duplicate or unknown multirate node"));
                }
                local[i] = Some((side, blocks[side].node(&format!("v{i}"))));
                rows[side].push(i);
            }
        }
        let mut whole = CircuitBuilder::new();
        for i in 0..net.nodes {
            whole.node(&format!("v{i}"));
        }
        let mut ports = Vec::new();
        let mut slow_sources = Vec::new();
        for d in &net.devices {
            let pins = match d {
                Device::Resistor(p, n, _)
                | Device::Capacitor(p, n, _)
                | Device::Current(p, n, _)
                | Device::Voltage(p, n, _)
                | Device::Diode(p, n, ..) => [*p, *n, GROUND, GROUND],
                Device::Mos1(m) => m.terminals,
            };
            let mut mapped = [GROUND; 4];
            let mut owners = [false; 2];
            for (dst, pin) in mapped.iter_mut().zip(pins) {
                if pin != GROUND {
                    let &(side, node) = local
                        .get(pin.0)
                        .and_then(Option::as_ref)
                        .ok_or_else(|| error("unknown multirate device terminal"))?;
                    *dst = node;
                    owners[side] = true;
                }
            }
            let branch = stamp(&mut whole, d, pins)?;
            let side = match owners {
                [true, false] => 0,
                [false, true] => 1,
                [false, false] => return Err(error("multirate device has no live terminal")),
                [true, true] => {
                    let Device::Resistor(p, _, r) = d else {
                        return Err(error("only resistors may cross a multirate cut"));
                    };
                    // Each Norton half has +g on the diagonal and g*v_peer
                    // on its RHS. The joined circuit has one physical resistor.
                    let first = local[p.0].unwrap().0;
                    let (f, s) = (mapped[first], mapped[1 - first]);
                    blocks[0].resistor(f, GROUND, *r);
                    blocks[1].resistor(s, GROUND, *r);
                    ports.push(Port {
                        fast: f.0,
                        slow: s.0,
                        g: r.recip(),
                    });
                    continue;
                }
            };
            if let Device::Voltage(_, _, src) | Device::Current(_, _, src) = d {
                if side == 1 && !matches!(src, Source::Dc(_)) {
                    slow_sources.push(src);
                }
            }
            stamp(&mut blocks[side], d, mapped)?;
            if let Some(b) = branch {
                rows[side].push(b.0);
            }
        }
        let [f, s] = blocks;
        let [fr, sr] = rows;
        Ok(Self {
            joined: build(whole, fr.len() + sr.len(), workers)?,
            fast: Part {
                circuit: build(f, fr.len(), workers)?,
                rows: fr,
            },
            slow: Part {
                circuit: build(s, sr.len(), workers)?,
                rows: sr,
            },
            ports,
            slow_sources,
        })
    }
}

// Use the same Q_old / h history, floating-supernode projection, Newton
// iteration and checked factor cache as a fixed backward Euler stage.
fn euler(c: &Circuit, start: f64, end: f64, x: &[f64], injection: &[f64]) -> Result<Vec<f64>> {
    let h = end - start;
    let mut history = c.charges_at(start, x)?;
    for v in &mut history {
        *v /= h;
    }
    c.feedthrough_history(end, h.recip(), &mut history);
    for (v, i) in history.iter_mut().zip(injection) {
        *v += i;
    }
    c.project_floating_history(&mut history, injection);
    if !all_finite(&history) {
        return Err(error("nonfinite multirate history"));
    }
    let stage = c
        .factored_stage(end, x, h.recip(), &history, &Backend::Auto, &mut None)
        .map_err(|e| e.cause)?;
    let y = c.midpoint_state(stage);
    if !all_finite(&y) {
        return Err(error("nonfinite multirate solution"));
    }
    Ok(y)
}

// At a quiet endpoint, cache the state and the action of the *actual* slow
// Jacobians along its last accepted slope d. At elapsed time u a linear
// continuation at fixed local source levels gives
// F + Q' ≈ F_anchor + u G d + C d - ΔI_ports.
// No matrix or LU is needed on a hit. This predictor can only veto a
// bypass. The unlimited joined residual must independently accept it.
struct Latent {
    time: f64,
    anchor: Vec<f64>,
    slope: Vec<f64>,
    g_dot: Vec<f64>,
    c_dot: Vec<f64>,
    flow: Vec<f64>,
}

impl Latent {
    fn predict(&self, w: &Window<'_>) -> Option<Vec<f64>> {
        let tol = w.cfg.latency_tol;
        let elapsed = w.end() - self.time;
        for src in &w.sys.slow_sources {
            let at = src.value(self.time);
            let start = src.value(w.times[0]);
            if !w.times.iter().all(|&t| {
                let v = src.value(t);
                (v - at).abs() < tol && (v - start).abs() < tol
            }) {
                return None;
            }
        }
        let mut predicted = Vec::with_capacity(self.slope.len());
        for (&i, &d) in w.sys.slow.rows.iter().zip(&self.slope) {
            let delta = elapsed * d;
            let v = self.anchor[i] + delta;
            if !(delta.abs() < tol && (v - w.initial[i]).abs() < tol) {
                return None;
            }
            predicted.push(v);
        }
        Some(predicted)
    }

    fn quiet(&self, w: &Window<'_>, path: &[Vec<f64>]) -> bool {
        let elapsed = w.end() - self.time;
        let mut r = self.flow.clone();
        for (i, v) in r.iter_mut().enumerate() {
            *v += elapsed * self.g_dot[i] + self.c_dot[i];
        }
        for p in &w.sys.ports {
            let i = w.sys.fast.rows[p.fast];
            let at = self.anchor[i];
            if !path.iter().all(|x| {
                (x[p.fast] - at).abs() < w.cfg.latency_tol
                    && (x[p.fast] - w.initial[i]).abs() < w.cfg.latency_tol
            }) {
                return false;
            }
            r[p.slow] -= p.g * (path.last().unwrap()[p.fast] - at);
        }
        r.iter().all(|v| v.abs() <= w.cfg.residual_tol)
    }
}

struct Window<'a> {
    sys: &'a System<'a>,
    cfg: MultirateConfig,
    times: &'a [f64],
    initial: &'a [f64],
}

struct Trial {
    states: Vec<Vec<f64>>,
    report: WindowReport,
}

fn norm(
    flow: &[f64],
    q: &[f64],
    q0: &[f64],
    dt: f64,
    rows: impl Iterator<Item = usize>,
) -> Result<f64> {
    let mut peak = 0_f64;
    for i in rows {
        let r = flow[i] + (q[i] - q0[i]) / dt;
        if !r.is_finite() {
            return Err(error("nonfinite multirate residual"));
        }
        peak = peak.max(r.abs());
    }
    Ok(peak)
}

impl Window<'_> {
    fn end(&self) -> f64 {
        self.times[self.cfg.ratio]
    }

    fn span(&self) -> f64 {
        self.end() - self.times[0]
    }

    fn fraction(&self, i: usize) -> f64 {
        (self.times[i + 1] - self.times[0]) / self.span()
    }

    fn fast_path(&self, slow: &[f64]) -> Result<Vec<Vec<f64>>> {
        let sys = self.sys;
        let mut path = Vec::with_capacity(self.cfg.ratio);
        let start = sys.fast.gather(self.initial);
        let mut drive = vec![0.; start.len()];
        for (i, t) in self.times.windows(2).enumerate() {
            drive.fill(0.);
            for p in &sys.ports {
                let v0 = self.initial[sys.slow.rows[p.slow]];
                drive[p.fast] += p.g * interpolate(v0, slow[p.slow], self.fraction(i));
            }
            let prev = path.last().unwrap_or(&start);
            path.push(euler(&sys.fast.circuit, t[0], t[1], prev, &drive)?);
        }
        Ok(path)
    }

    // A drive can leave and return between macro endpoints. In that case
    // even a perfect endpoint fixed point can miss the entire pulse. Compare
    // the injected current (or source KVL) on the actual fine mesh.
    fn missed_pulse(&self, path: &[Vec<f64>]) -> bool {
        let tol = self.cfg.residual_tol;
        self.sys.ports.iter().any(|p| {
            let start = self.initial[self.sys.fast.rows[p.fast]];
            let change = |x: &[f64]| p.g * (x[p.fast] - start).abs();
            change(path.last().unwrap()) <= tol && path.iter().any(|x| change(x) > tol)
        }) || self.sys.slow_sources.iter().any(|src| {
            let start = src.value(self.times[0]);
            (src.value(self.end()) - start).abs() <= tol
                && self
                    .times
                    .iter()
                    .any(|&t| (src.value(t) - start).abs() > tol)
        })
    }

    fn slow_step(&self, fast: &[f64]) -> Result<Vec<f64>> {
        let slow = &self.sys.slow;
        let mut drive = vec![0.; slow.rows.len()];
        for p in &self.sys.ports {
            drive[p.slow] += p.g * fast[p.fast];
        }
        euler(
            &slow.circuit,
            self.times[0],
            self.end(),
            &slow.gather(self.initial),
            &drive,
        )
    }

    fn joined_path(&self, path: &mut [Vec<f64>], slow: &[f64]) -> Result<()> {
        // Independent, indexed writes. No change in arithmetic order with worker count.
        let grain = (1024 / self.initial.len()).max(1);
        parallel(path, self.cfg.workers, grain, |i, fast| {
            let mut x = vec![0.; self.initial.len()];
            for (&j, &v) in self.sys.fast.rows.iter().zip(fast.iter()) {
                x[j] = v;
            }
            for (&j, &v) in self.sys.slow.rows.iter().zip(slow) {
                x[j] = interpolate(self.initial[j], v, self.fraction(i));
            }
            if !all_finite(&x) {
                return Err(error("nonfinite multirate interpolation"));
            }
            *fast = x;
            Ok(())
        })?;
        Ok(())
    }

    // Reconstruct physical F and Q without using either local shunt, RHS,
    // Newton balance or cached tangent. Check KVL rows as well as KCL.
    fn certify(&self, states: &[Vec<f64>]) -> Result<(f64, Vec<f64>)> {
        let c = &self.sys.joined;
        let n = self.cfg.ratio;
        let last = &states[n - 1];
        let t = self.end();
        let flow = c.flow(t, last)?;
        let q = c.charges_at(t, last)?;
        let prev = self.times[n - 1];
        let q_prev = c.charges_at(prev, &states[n - 2])?;
        let fine = norm(&flow, &q, &q_prev, t - prev, 0..last.len())?;
        let q_start = c.charges_at(self.times[0], self.initial)?;
        let slow = norm(
            &flow,
            &q,
            &q_start,
            self.span(),
            self.sys.slow.rows.iter().copied(),
        )?;
        Ok((fine.max(slow), flow))
    }

    fn cache(
        &self,
        last: &[f64],
        flow: &[f64],
        stats: &mut MultirateStats,
    ) -> Result<Option<Latent>> {
        let slow = &self.sys.slow;
        let mut slope = Vec::with_capacity(slow.rows.len());
        for &i in &slow.rows {
            let dx = last[i] - self.initial[i];
            if dx.abs() >= self.cfg.latency_tol {
                return Ok(None);
            }
            slope.push(dx / self.span());
        }
        stats.cache_stamps += 1;
        let (g, c) = slow
            .circuit
            .transient_jacobians(self.end(), &slow.gather(last))?;
        Ok(Some(Latent {
            time: self.end(),
            anchor: last.to_vec(),
            g_dot: g.product(&slope),
            c_dot: c.product(&slope),
            slope,
            flow: slow.gather(flow),
        }))
    }

    fn relax(
        &self,
        cache: &mut Option<Latent>,
        stats: &mut MultirateStats,
        iters: &mut usize,
    ) -> Result<Option<Trial>> {
        let prediction = cache.as_ref().and_then(|c| c.predict(self));
        let mut bypass = prediction.is_some();
        let mut guess = prediction.unwrap_or_else(|| self.sys.slow.gather(self.initial));
        for iter in 1..=self.cfg.max_wr_iters {
            *iters = iter;
            let mut path = self.fast_path(&guess)?;
            if self.missed_pulse(&path) {
                return Ok(None);
            }
            if bypass && cache.as_ref().is_some_and(|c| c.quiet(self, &path)) {
                // Keep the fast endpoint for immediate wake-up on a failed check.
                let fast = path.last().unwrap().clone();
                self.joined_path(&mut path, &guess)?;
                let (residual_inf, _) = self.certify(&path)?;
                if residual_inf <= self.cfg.residual_tol {
                    stats.bypasses += 1;
                    return Ok(Some(Trial {
                        states: path,
                        report: WindowReport {
                            mode: MultirateMode::LatencyBypass,
                            wr_iters: iter,
                            residual_inf,
                        },
                    }));
                }
                guess = self.slow_step(&fast)?;
                bypass = false;
                continue;
            }
            bypass = false;
            let next = self.slow_step(path.last().unwrap())?;
            // Both linear waveforms share the left endpoint. Their maximum
            // discrepancy on the entire window occurs at the right endpoint.
            let fixed = self
                .sys
                .ports
                .iter()
                .all(|p| (next[p.slow] - guess[p.slow]).abs() <= self.cfg.wr_tol);
            guess = next;
            if fixed {
                self.joined_path(&mut path, &guess)?;
                let (residual_inf, flow) = self.certify(&path)?;
                if residual_inf <= self.cfg.residual_tol {
                    *cache = self.cache(path.last().unwrap(), &flow, stats)?;
                    return Ok(Some(Trial {
                        states: path,
                        report: WindowReport {
                            mode: MultirateMode::WaveformRelaxation,
                            wr_iters: iter,
                            residual_inf,
                        },
                    }));
                }
            }
        }
        Ok(None)
    }

    fn replay(&self, wr_iters: usize) -> Result<Trial> {
        let c = &self.sys.joined;
        let mut states: Vec<Vec<f64>> = Vec::with_capacity(self.cfg.ratio);
        let mut residual_inf = 0_f64;
        for t in self.times.windows(2) {
            let prev = states.last().map_or(self.initial, Vec::as_slice);
            let x = euler(c, t[0], t[1], prev, &[])?;
            let r = norm(
                &c.flow(t[1], &x)?,
                &c.charges_at(t[1], &x)?,
                &c.charges_at(t[0], prev)?,
                t[1] - t[0],
                0..x.len(),
            )?;
            if r > self.cfg.residual_tol {
                return Err(error(format!(
                    "uncertified monolithic retry at {} s, residual {r:e}",
                    t[1]
                )));
            }
            residual_inf = residual_inf.max(r);
            states.push(x);
        }
        Ok(Trial {
            states,
            report: WindowReport {
                mode: MultirateMode::MonolithicFallback,
                wr_iters,
                residual_inf,
            },
        })
    }
}

fn iterations(c: &Circuit) -> u64 {
    let mut work = LimitedNrTelemetry::default();
    c.collect_limited_nr(&mut work);
    work.total_nr_iterations
}

fn sparse_lus(c: &Circuit) -> u64 {
    let (fresh, refactors) = c.sparse_calls();
    fresh + refactors
}

/// Integrate from the joint DC solution. Every voltage node in `net` must
/// occur exactly once in `fast` or `slow`. Ground belongs to neither.
/// Sources must admit a fixed grid without instantaneous jump projections.
pub fn integrate(
    net: &Block,
    fast: &[Node],
    slow: &[Node],
    cfg: MultirateConfig,
) -> Result<MultirateTrace> {
    let times = cfg.mesh()?;
    let mut sys = System::new(net, fast, slow, cfg.workers)?;
    if sys.joined.initial_source_jump() {
        return Err(error("multirate grid starts at a source jump"));
    }
    let sim = Simulator::new(
        sys.joined,
        Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: times[1],
            max_step: times[1],
            min_step: times[1].min(1e-21),
            osdi_workers: cfg.workers,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    sys.joined = sim.circuit;
    if sys
        .joined
        .dc_residual(0., &sim.x)?
        .iter()
        .any(|r| r.abs() > cfg.residual_tol)
    {
        return Err(error("uncertified multirate DC solution"));
    }
    let initial_lus = sparse_lus(&sys.joined);
    let mut states = vec![sim.x.to_vec()];
    let mut windows = Vec::new();
    let mut stats = MultirateStats::default();
    let mut cache = None;
    for start in (0..times.len() - 1).step_by(cfg.ratio) {
        let w = Window {
            sys: &sys,
            cfg,
            times: &times[start..=start + cfg.ratio],
            initial: &states[start],
        };
        if sys
            .joined
            .before_source_jump(times[start], w.end())
            .is_some()
        {
            return Err(error("multirate grid crosses a source jump"));
        }
        let mut iters = 0;
        // A singular local problem need not imply a singular coupled one.
        // Speculation never mutates the committed trajectory or joint history.
        let trial = match w.relax(&mut cache, &mut stats, &mut iters) {
            Ok(Some(trial)) => trial,
            Ok(None) | Err(_) => {
                cache = None;
                stats.fallbacks += 1;
                w.replay(iters)?
            }
        };
        windows.push(trial.report);
        states.extend(trial.states);
    }
    let coupled = iterations(&sys.joined);
    stats.fast_evals = iterations(&sys.fast.circuit) + coupled;
    stats.slow_evals = iterations(&sys.slow.circuit) + coupled + stats.cache_stamps;
    stats.slow_sparse_lus = sparse_lus(&sys.slow.circuit) + (sparse_lus(&sys.joined) - initial_lus);
    Ok(MultirateTrace {
        times,
        states,
        windows,
        stats,
    })
}

#[cfg(test)]
#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Mos1, MosType, PulseWaveform};

    fn config() -> MultirateConfig {
        MultirateConfig {
            macro_step: 32e-12,
            stop: 160. * 32e-12,
            ratio: 16,
            max_wr_iters: 5,
            wr_tol: 1e-11,
            residual_tol: 1e-11,
            latency_tol: 5e-11,
            workers: 1,
        }
    }

    // Build an independent, ordinary Circuit, with no row maps or split
    // shunts. Run the existing Simulator on every fine interval, including
    // intervals where the compound solver kept the slow side asleep.
    fn reference(
        net: &Block,
        trace: &MultirateTrace,
        cfg: MultirateConfig,
    ) -> Result<(Vec<Vec<f64>>, u64, u64)> {
        let mut b = CircuitBuilder::new();
        for i in 0..net.nodes {
            assert_eq!(b.node(&format!("n{i}")), Node(i));
        }
        for d in &net.devices {
            match d {
                Device::Resistor(p, n, r) => b.resistor(*p, *n, *r),
                Device::Capacitor(p, n, c) => b.capacitor(*p, *n, *c),
                Device::Voltage(p, n, s) => {
                    b.voltage(*p, *n, s.clone());
                }
                Device::Current(p, n, s) => b.current(*p, *n, s.clone()),
                Device::Mos1(m) => {
                    b.mos1(m.as_ref().clone());
                }
                Device::Diode(p, n, isat, vt) => b.diode(*p, *n, *isat, *vt),
            }
        }
        b.set_newton_tolerances(1e-11, 1e-15, 1e-12)?;
        let h = cfg.macro_step / cfg.ratio as f64;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::BackwardEuler,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        let before = sparse_lus(&sim.circuit);
        let audit = sim.circuit.worker_clone()?;
        let mut fine = vec![sim.x.to_vec()];
        assert_eq!(trace.times.len(), trace.states.len());
        assert_eq!(trace.times[0], 0.);
        assert_eq!(*trace.times.last().unwrap(), cfg.stop);
        assert_eq!(trace.times.len(), trace.windows.len() * cfg.ratio + 1);
        for (i, &t) in trace.times.iter().enumerate().skip(1) {
            let start = (i - 1) / cfg.ratio;
            let u = (i - start * cfg.ratio) as f64 / cfg.ratio as f64;
            let left = start as f64 * cfg.macro_step;
            let right = ((start + 1) as f64 * cfg.macro_step).min(cfg.stop);
            assert!((t - (left + u * (right - left))).abs() <= 2. * f64::EPSILON * cfg.stop);
            sim.frozen_adjoint_step(t, Method::BackwardEuler)?;
            fine.push(sim.x.to_vec());
            assert_eq!(trace.states[i].len(), sim.x.len());
            if i % cfg.ratio == 0 {
                // Check the emitted fine stencil independently on every row,
                // using only the two actual trajectory samples at the boundary.
                let prev = trace.times[i - 1];
                let x = &trace.states[i];
                let f = audit.flow(t, x)?;
                let q = audit.charges_at(t, x)?;
                let q0 = audit.charges_at(prev, &trace.states[i - 1])?;
                for j in 0..x.len() {
                    let r = f[j] + (q[j] - q0[j]) / (t - prev);
                    assert!(r.abs() <= 1e-11, "step {i}, row {j}, residual {r:e}");
                }
            }
        }
        Ok((
            fine,
            iterations(&sim.circuit),
            sparse_lus(&sim.circuit) - before,
        ))
    }

    fn max_error(trace: &MultirateTrace, fine: &[Vec<f64>], rows: std::ops::Range<usize>) -> f64 {
        assert_eq!(trace.states.len(), fine.len());
        let mut peak = 0_f64;
        for (x, y) in trace.states.iter().zip(fine) {
            for j in rows.clone() {
                let err = (x[j] - y[j]).abs();
                assert!(err.is_finite());
                peak = peak.max(err);
            }
        }
        peak
    }

    fn digest(trace: &MultirateTrace) -> String {
        let mut bytes = Vec::new();
        for (&t, x) in trace.times.iter().zip(&trace.states) {
            bytes.extend_from_slice(&t.to_le_bytes());
            for v in x {
                bytes.extend_from_slice(&v.to_le_bytes());
            }
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }

    fn check_d1(
        net: &Block,
        fast: &[Node],
        slow: &[Node],
        cfg: MultirateConfig,
    ) -> Result<MultirateTrace> {
        let a = integrate(net, fast, slow, cfg)?;
        let b = integrate(net, fast, slow, MultirateConfig { workers: 4, ..cfg })?;
        assert_eq!(a.stats, b.stats);
        assert_eq!(a.windows, b.windows);
        assert_eq!(a.times.len(), b.times.len());
        assert_eq!(a.states.len(), b.states.len());
        for (left, right) in
            std::iter::once((&a.times, &b.times)).chain(a.states.iter().zip(&b.states))
        {
            assert!(left
                .iter()
                .map(|x| x.to_bits())
                .eq(right.iter().map(|x| x.to_bits())));
        }
        let sha = digest(&a);
        assert_eq!(sha, digest(&b));
        println!("1T == 4T, waveform sha256={sha}, {:?}", a.stats);
        Ok(a)
    }

    #[test]
    fn cmos_switching_and_slow_rc_bias() -> Result<()> {
        // Differential terminal charges and both channel directions are
        // evaluated by the built-in MOS1 model. The bias network loads the
        // output through a real 20 kΩ resistor in both directions.
        let [vdd, gate, out, bias, rail] = [0, 1, 2, 3, 4].map(Node);
        let mut devices = vec![
            Device::Voltage(vdd, GROUND, Source::Dc(1.2)),
            Device::Voltage(rail, GROUND, Source::Dc(0.65)),
            Device::Voltage(
                gate,
                GROUND,
                Source::Pulse(PulseWaveform {
                    lo: 0.,
                    hi: 1.2,
                    delay: 320e-12,
                    rise: 64e-12,
                    fall: 64e-12,
                    width: 640e-12,
                    period: 1.6e-9,
                }),
            ),
            Device::Capacitor(out, GROUND, 25e-15),
            Device::Resistor(bias, out, 20e3),
            Device::Resistor(rail, bias, 680.),
            Device::Capacitor(bias, GROUND, 2.2e-9),
        ];
        for (kind, source, kp) in [(MosType::Nmos, GROUND, 150e-6), (MosType::Pmos, vdd, 75e-6)] {
            let mut m = Mos1::new(kind, out, gate, source, source);
            m.l = 0.25e-6;
            m.w = 10e-6;
            m.kp = kp;
            devices.push(Device::Mos1(Box::new(m)));
        }
        let mut prev = bias;
        for i in 5..261 {
            devices.push(Device::Resistor(prev, Node(i), 100. + (i % 3) as f64 * 10.));
            devices.push(Device::Capacitor(Node(i), GROUND, 30e-12));
            prev = Node(i);
        }
        let net = Block {
            nodes: 261,
            devices,
        };
        let cfg = config();
        let slow: Vec<_> = (3..net.nodes).map(Node).collect();
        let trace = check_d1(&net, &[out, vdd, gate], &slow, cfg)?;
        let (fine, nr, lu) = reference(&net, &trace, cfg)?;
        let fast_err = max_error(&trace, &fine, 0..3);
        let slow_err = max_error(&trace, &fine, 3..net.nodes);
        let peak = trace
            .windows
            .iter()
            .map(|w| w.residual_inf)
            .fold(0., f64::max);
        println!("CMOS reference Newton={nr}, sparse LU={lu}, fast={fast_err:e} V, slow={slow_err:e} V, residual={peak:e}");
        assert_eq!(trace.windows.len(), 160);
        assert!(trace.windows.iter().any(|w| w.wr_iters > 1));
        assert_eq!(trace.stats.fallbacks, 0);
        assert!(trace.stats.bypasses > 0);
        assert!(trace.stats.slow_evals > 0 && 4 * trace.stats.slow_evals <= nr);
        assert!(lu > 0 && 4 * trace.stats.slow_sparse_lus <= lu);
        assert!(fine.iter().any(|x| x[out.0] > 1.1));
        assert!(fine.iter().any(|x| x[out.0] < 0.1));
        assert!(fine
            .iter()
            .any(|x| (x[bias.0] - fine[0][bias.0]).abs() > 1e-5));
        assert!(fast_err <= 1e-6 && slow_err <= 1e-6);
        assert!(peak <= 1e-11);
        Ok(())
    }

    #[test]
    fn tight_feedback_replays_every_microstep() -> Result<()> {
        let [input, a, b] = [0, 1, 2].map(Node);
        let cfg = MultirateConfig {
            ratio: 8,
            max_wr_iters: 1,
            stop: 17.5 * 32e-12,
            ..config()
        };
        let net = Block {
            nodes: 3,
            devices: vec![
                Device::Voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (cfg.stop, 1.)])),
                Device::Resistor(input, a, 10.),
                Device::Capacitor(a, GROUND, 1e-12),
                Device::Resistor(a, b, 0.25),
                Device::Capacitor(b, GROUND, 3e-12),
                Device::Resistor(b, GROUND, 200.),
            ],
        };
        let trace = check_d1(&net, &[input, a], &[b], cfg)?;
        assert_eq!(trace.stats.fallbacks, 18);
        assert!(trace
            .windows
            .iter()
            .all(|w| w.mode == MultirateMode::MonolithicFallback
                && w.wr_iters == 1
                && w.residual_inf <= cfg.residual_tol));
        let (fine, nr, _) = reference(&net, &trace, cfg)?;
        let error = max_error(&trace, &fine, 0..fine[0].len());
        println!("tight feedback replay max error={error:e}");
        assert!(fine.last().unwrap()[b.0] > 0.8);
        assert!(error <= 1e-11);
        // Every unsuccessful local step is still charged to its side.
        assert!(trace.stats.slow_evals > nr && trace.stats.fast_evals > nr);
        // A tolerance below the floating-point residual cannot be waived
        // just because the speculative calculation has already been rejected.
        let strict = MultirateConfig {
            residual_tol: f64::MIN_POSITIVE,
            ..cfg
        };
        assert!(integrate(&net, &[input, a], &[b], strict).is_err());
        Ok(())
    }

    #[test]
    fn bypass_checks_all_excitations_and_wakes_on_bad_residual() -> Result<()> {
        let [a, b] = [Node(0), Node(1)];
        let h = config().macro_step;
        let cfg = MultirateConfig {
            stop: 3. * h,
            latency_tol: 1e-4,
            ..config()
        };
        let mut net = Block {
            nodes: 2,
            devices: vec![
                Device::Voltage(a, GROUND, Source::Dc(0.)),
                Device::Resistor(a, b, 1e3),
                Device::Capacitor(b, GROUND, 1e-12),
                // Below the latency threshold but above the KCL threshold.
                Device::Current(
                    GROUND,
                    b,
                    Source::Pwl(vec![(0., 0.), (2. * h, 0.), (3. * h, 2e-10)]),
                ),
            ],
        };
        let run = |net: &Block, stop| integrate(net, &[a], &[b], MultirateConfig { stop, ..cfg });
        let warm = run(&net, h)?;
        let quiet = run(&net, 2. * h)?;
        assert_eq!(warm.stats.cache_stamps, 1);
        assert_eq!(warm.stats.slow_evals, quiet.stats.slow_evals);
        assert_eq!(quiet.windows[1].mode, MultirateMode::LatencyBypass);
        let awake = run(&net, cfg.stop)?;
        assert_eq!(awake.windows[2].mode, MultirateMode::WaveformRelaxation);
        let v = awake.states.last().unwrap()[b.0];
        assert!((v / 1e3 + 1e-12 * v / h - 2e-10).abs() <= cfg.residual_tol);

        // With the new drive steady, a nonzero cached slope is usable.
        let moving = run(&net, 4. * h)?;
        assert_eq!(moving.windows[3].mode, MultirateMode::LatencyBypass);
        assert!(moving.states.last().unwrap()[b.0] > 1.9 * v);
        assert_eq!(moving.stats.slow_evals, awake.stats.slow_evals);

        // Identical endpoints cannot hide a fast pulse at the threshold.
        net.devices.pop();
        net.devices[0] = Device::Voltage(
            a,
            GROUND,
            Source::Pwl(vec![
                (0., 0.),
                (2. * h, 0.),
                (2.5 * h, cfg.latency_tol),
                (3. * h, 0.),
            ]),
        );
        let pulse = run(&net, cfg.stop)?;
        assert_eq!(pulse.windows[1].mode, MultirateMode::LatencyBypass);
        assert_eq!(pulse.windows[2].mode, MultirateMode::MonolithicFallback);
        assert!(pulse.states.last().unwrap()[b.0] > 1e-6);
        Ok(())
    }

    #[test]
    fn invalid_partitions_and_controls_fail_closed() {
        let [a, b] = [0, 1].map(Node);
        let net = Block {
            nodes: 2,
            devices: vec![
                Device::Resistor(a, b, 100.),
                Device::Resistor(b, GROUND, 1e3),
            ],
        };
        let cfg = config();
        for (fast, slow) in [
            (&[][..], &[a, b][..]),
            (&[a, b], &[]),
            (&[a], &[a]),
            (&[a], &[Node(2)]),
            (&[GROUND], &[b]),
            (&[a], &[]),
        ] {
            assert!(integrate(&net, fast, slow, cfg).is_err());
        }
        let fails = |c| assert!(integrate(&net, &[a], &[b], c).is_err());
        for ratio in [0, 1, usize::MAX] {
            fails(MultirateConfig { ratio, ..cfg });
        }
        for v in [0., -1., f64::NAN, f64::INFINITY] {
            fails(MultirateConfig {
                macro_step: v,
                ..cfg
            });
            fails(MultirateConfig { stop: v, ..cfg });
            fails(MultirateConfig { wr_tol: v, ..cfg });
            fails(MultirateConfig {
                residual_tol: v,
                ..cfg
            });
        }
        fails(MultirateConfig {
            latency_tol: f64::NAN,
            ..cfg
        });
        fails(MultirateConfig { workers: 0, ..cfg });
        fails(MultirateConfig {
            max_wr_iters: 0,
            ..cfg
        });
        let mut bad = net;
        bad.devices.push(Device::Capacitor(a, b, 1e-12));
        assert!(integrate(&bad, &[a], &[b], cfg).is_err());
    }
}
