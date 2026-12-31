//! Peak absolute stress on a terminal pair or a branch-current unknown.
use crate::{error, voltage, DenseStep, Method, Node, Quadratic, Result, Simulator, GROUND};

/// Signed value at the largest observed magnitude. Ties use the earliest time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SoaPeak {
    pub time: f64,
    pub value: f64,
    /// False when forcing or a nonlinear response could hide peaks between samples.
    pub time_resolved: bool,
}

impl SoaPeak {
    fn observe(&mut self, time: f64, value: f64, signed: bool) -> Result<()> {
        if !value.is_finite() {
            return Err(error("non-finite SOA stress"));
        }
        let score = |v: f64| if signed { v } else { v.abs() };
        if score(value) > score(self.value)
            || (score(value) == score(self.value) && time < self.time)
        {
            self.time = time;
            self.value = value;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub struct SoaStress {
    pub pair: (Node, Node),
    pub times: Option<(Node, Node)>,
    pub signed: bool,
    pub limit: f64,
}

pub struct SoaReading {
    pub peak: SoaPeak,
    pub dwell_s: f64,
}

// Isolate real roots on [0,1] between successive derivative roots.
// A product of two quadratic dense outputs has up to four crossings.
fn evaluate(c: &[f64], u: f64) -> f64 {
    c.iter().rev().fold(0., |p, a| p * u + a)
}
fn roots(c: &[f64]) -> Vec<f64> {
    if c.len() <= 1 {
        return vec![];
    }
    if c.last() == Some(&0.) {
        return roots(&c[..c.len() - 1]);
    }
    if c.len() == 2 {
        let u = -c[0] / c[1];
        return if u > 0. && u < 1. { vec![u] } else { vec![] };
    }
    let mut result = vec![];
    let mut left = 0.;
    for right in roots(&derivative(c)).into_iter().chain([1.]) {
        let a = evaluate(c, left);
        let b = evaluate(c, right);
        if a == 0. && left > 0. {
            result.push(left);
        }
        if a != 0. && b != 0. && a.is_sign_negative() != b.is_sign_negative() {
            let (mut l, mut r) = (left, right);
            for _ in 0..55 {
                let m = 0.5 * (l + r);
                if evaluate(c, m).is_sign_negative() == a.is_sign_negative() {
                    l = m;
                } else {
                    r = m;
                }
            }
            result.push(0.5 * (l + r));
        }
        left = right;
    }
    result
}
fn derivative(c: &[f64]) -> Vec<f64> {
    c.iter()
        .enumerate()
        .skip(1)
        .map(|(i, a)| *a * i as f64)
        .collect()
}

impl SoaStress {
    fn value(self, x: &[f64]) -> f64 {
        let read = |(p, n)| voltage(x, p) - voltage(x, n);
        read(self.pair) * self.times.map_or(1., read)
    }
    fn dense(self, s: &DenseStep, middle: &[f64], peak: SoaPeak) -> Result<(Vec<f64>, f64)> {
        let poly = |(p, n)| {
            let read = |x: &[f64]| voltage(x, p) - voltage(x, n);
            let q = Quadratic::through(read(&s.first), read(middle), read(&s.last), s.middle);
            [q.c, q.b, q.a]
        };
        let a = poly(self.pair);
        let c = if let Some(pair) = self.times {
            let mut c = vec![0.; 5];
            for (j, b) in poly(pair).iter().enumerate() {
                for (i, v) in a.iter().enumerate() {
                    c[i + j] += v * b;
                }
            }
            c
        } else {
            a.to_vec()
        };
        if c.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite SOA dense polynomial"));
        }
        let score = |x: f64| if self.signed { x } else { x.abs() };
        let candidates = roots(&derivative(&c))
            .into_iter()
            .filter(|&u| score(evaluate(&c, u)) > score(peak.value))
            .map(|u| s.time_at(u))
            .filter(|&t| t > s.start && t < s.end)
            .collect();
        let mut cuts = vec![0., 1.];
        if self.limit.is_finite() {
            let mut shifted = c.clone();
            shifted[0] = c[0] - self.limit;
            cuts.extend(roots(&shifted));
            if !self.signed {
                shifted[0] = c[0] + self.limit;
                cuts.extend(roots(&shifted));
            }
        }
        cuts.sort_by(f64::total_cmp);
        let fraction: f64 = cuts
            .windows(2)
            .filter(|w| score(evaluate(&c, 0.5 * (w[0] + w[1]))) > self.limit)
            .map(|w| w[1] - w[0])
            .sum();
        Ok((candidates, fraction * (s.end - s.start)))
    }

    fn endpoints(self, right: &[f64], step: &DenseStep, peak: &mut SoaPeak) -> Result<()> {
        peak.observe(step.start, self.value(&step.first), self.signed)?;
        peak.observe(step.end, self.value(&step.last), self.signed)?;
        // A switch landing can have distinct left and right limits.
        peak.observe(step.end, self.value(right), self.signed)
    }
}

struct Monitor {
    stress: SoaStress,
    dwell_s: f64,
    peak: SoaPeak,
}

impl Monitor {
    fn observe_step(&mut self, step: &DenseStep, right: &[f64]) -> Result<()> {
        self.stress.endpoints(right, step, &mut self.peak)?;
        if matches!(step.method, Method::TrBdf2 | Method::Trapezoidal) {
            self.peak.observe(
                step.time_at(step.middle),
                self.stress.value(&step.stage),
                self.stress.signed,
            )?;
        }
        Ok(())
    }
}

impl Simulator {
    /// Visit solved states inside an accepted step in chronological order.
    /// Use the snapshot at step.start for private solves so a regulator's
    /// running peak, drop and settling time share one ordered sample stream.
    pub fn visit_peak_samples(
        &self,
        left: &crate::SimSnapshot,
        step: &DenseStep,
        pairs: &[(Node, Node)],
        mut sample: impl FnMut(f64, &[f64]),
    ) -> Result<()> {
        if left.time != step.start || self.time != step.end {
            return Err(error("peak sample snapshot does not bracket the step"));
        }
        let invalid = |v: Node| v != GROUND && v.0 >= self.x.len();
        if pairs.iter().any(|&(p, n)| invalid(p) || invalid(n))
            || [step.first.len(), step.stage.len(), step.last.len()] != [self.x.len(); 3]
        {
            return Err(error("invalid peak sample node or step width"));
        }
        let middle = step.time_at(step.middle);
        let mut times = vec![middle];
        times.extend(self.circuit.source_extrema(step.start, step.end));
        for &(p, n) in pairs {
            // Dense output can nominate an extremum but cannot certify its
            // value, especially on algebraic nodes under Gear or SPICE Trap.
            let q = step.sample_polynomial(|x| voltage(x, p) - voltage(x, n));
            let u = -q.b / (2. * q.a);
            if u > 0. && u < 1. {
                times.push(step.time_at(u));
            }
        }
        times.sort_by(f64::total_cmp);
        times.dedup();
        let mut scratch = None;
        for t in times {
            if t <= step.start || t >= step.end {
                continue;
            }
            if t == middle && matches!(step.method, Method::TrBdf2 | Method::Trapezoidal) {
                sample(t, &step.stage);
            } else {
                self.with_isolated_replay(left, &mut scratch, |sim| {
                    sim.advance(t)?;
                    sample(t, &sim.x);
                    Ok(())
                })?;
            }
        }
        Ok(())
    }

    /// Advance to stop while observing `|x[p] - x[n]|`. For a branch current use
    /// its MNA unknown and GROUND. Interpolation only nominates interior peaks.
    pub fn peak_soa(&mut self, p: Node, n: Node, stop: f64) -> Result<SoaPeak> {
        Ok(self.peak_soa_batch(&[(p, n)], stop)?[0])
    }

    /// Advance to `stop` and return the signed peak for each terminal pair in
    /// input order. All probes observe the same accepted steps and any solved
    /// midpoint. Each predicted interior peak is verified from the step's left
    /// endpoint on a private workspace. An empty batch just advances time.
    pub fn peak_soa_batch(&mut self, probes: &[(Node, Node)], stop: f64) -> Result<Vec<SoaPeak>> {
        if probes.is_empty() && stop.is_finite() && stop >= self.time {
            self.advance(stop)?;
            return Ok(Vec::new());
        }
        let monitors = probes
            .iter()
            .map(|&(p, n)| (p, n, false))
            .collect::<Vec<_>>();
        self.peak_soa_with(&monitors, stop, |_| Ok(()))
    }

    /// A true third field selects the signed maximum. The observer sees
    /// accepted steps on the advancing trajectory only, never private replays.
    pub fn peak_soa_with(
        &mut self,
        probes: &[(Node, Node, bool)],
        stop: f64,
        mut accepted: impl FnMut(&DenseStep) -> Result<()>,
    ) -> Result<Vec<SoaPeak>> {
        let specs: Vec<_> = probes
            .iter()
            .map(|&(p, n, signed)| SoaStress {
                pair: (p, n),
                times: None,
                signed,
                limit: f64::INFINITY,
            })
            .collect();
        Ok(self
            .soa_stresses(&specs, stop, &mut accepted)?
            .into_iter()
            .map(|m| m.peak)
            .collect())
    }

    /// Dwell uses only the primary accepted path. Private refinements
    /// and replays contribute verified peaks without double counting time.
    pub fn soa_stresses(
        &mut self,
        probes: &[SoaStress],
        stop: f64,
        mut accepted: impl FnMut(&DenseStep) -> Result<()>,
    ) -> Result<Vec<SoaReading>> {
        let invalid = |v: Node| v != GROUND && v.0 >= self.x.len();
        if !stop.is_finite()
            || stop < self.time
            || probes.iter().any(|s| {
                s.limit.is_nan()
                    || std::iter::once(s.pair)
                        .chain(s.times)
                        .any(|(p, n)| invalid(p) || invalid(n))
            })
        {
            return Err(error("invalid SOA interval or monitor node"));
        }
        // A memoryless nonlinearity can turn even a linear ramp into an
        // arbitrarily narrow peak. Refinement can prove an excess, but
        // missing one on both meshes cannot certify a safe upper bound.
        let driven = stop > self.time
            && self
                .circuit
                .has_driven_nonlinear_component(self.time, self.config.uic);
        let opaque = stop > self.time && self.circuit.has_opaque_time_law();
        // An opaque load cannot change a voltage imposed by ideal sources.
        // Each factor still needs its own proof and the mesh checks below.
        let prescribed = (opaque || driven).then(|| self.circuit.prescribed_stresses());
        let mut monitors = Vec::with_capacity(probes.len());
        for &stress in probes {
            let signed = stress.signed;
            let mut peak = SoaPeak {
                time: self.time,
                value: stress.value(&self.x),
                time_resolved: prescribed.as_ref().is_none_or(|fixed| {
                    std::iter::once(stress.pair)
                        .chain(stress.times)
                        .all(|(p, n)| fixed(p, n))
                }),
            };
            peak.observe(self.time, stress.value(&self.x), signed)?;
            monitors.push(Monitor {
                stress,
                peak,
                dwell_s: 0.,
            });
        }
        // A DC-only deck can also move away from its initial bias. Keep
        // the component analysis authoritative for independent driven islands.
        let check_motion = stop > self.time
            && self.circuit.traits().nonlinear()
            && !self.circuit.has_driven_nonlinearity(self.time);
        let mark = (opaque || driven || check_motion)
            .then(|| self.snapshot())
            .transpose()?;
        if let Some(mark) = &mark {
            if monitors.iter().any(|m| !m.peak.time_resolved) {
                let cap = (stop - self.time) / if driven { 4096. } else { 1024. };
                self.with_isolated_replay(mark, &mut None, |refined| {
                    refined.peaks_on_mesh(&mut monitors, stop, cap, &mut |_| Ok(()))
                })?;
            }
        }
        // Refinement contributes peaks, but dwell belongs to the primary mesh.
        for m in &mut monitors {
            m.dwell_s = 0.;
        }
        let active = self.peaks_on_mesh(&mut monitors, stop, f64::INFINITY, &mut accepted)?;
        if let Some(mark) = mark.filter(|_| driven || (check_motion && active)) {
            if !driven {
                let fixed = self.circuit.prescribed_stresses();
                for m in &mut monitors {
                    m.peak.time_resolved &= std::iter::once(m.stress.pair)
                        .chain(m.stress.times)
                        .all(|(p, n)| fixed(p, n));
                }
            }
            if monitors.iter().any(|m| !m.peak.time_resolved) {
                self.with_isolated_replay(&mark, &mut None, |sim| {
                    // Double the time resolution of the first replay while
                    // splitting voltage changes from an opaque OSDI drive.
                    if opaque && sim.circuit.traits().osdi {
                        let spacing = ((stop - sim.time) / 8192.).max(sim.config.min_step);
                        sim.config.max_step = sim.config.max_step.min(spacing);
                    }
                    sim.refine_steps(stop, |step, right| {
                        for m in &mut monitors {
                            m.observe_step(step, right)?;
                        }
                        Ok(())
                    })
                })?;
            }
        }
        Ok(monitors
            .into_iter()
            .map(|m| SoaReading {
                peak: m.peak,
                dwell_s: m.dwell_s,
            })
            .collect())
    }

    fn peaks_on_mesh(
        &mut self,
        monitors: &mut [Monitor],
        stop: f64,
        cap: f64,
        accepted: &mut dyn FnMut(&DenseStep) -> Result<()>,
    ) -> Result<bool> {
        let initial = self.x.clone();
        let mut active = false;
        let mut scratch = None;
        let periodic_limit = self.circuit.max_source_step();
        while self.time < stop {
            let limit = self.circuit.exp_step_limit(self.time).min(periodic_limit);
            let floor = self.config.min_step.max(self.time.next_up() - self.time);
            let left = self.snapshot()?;
            // A continuous voltage ramp can cause an instantaneous C dV/dt
            // jump. Project the outgoing slope at fixed charge, keeping the
            // accepted trajectory and the incoming branch current intact.
            if self.circuit.capacitive_source_corner(self.time) {
                self.with_isolated_replay(&left, &mut scratch, |sim| {
                    use crate::integrate::{CrossingReport, DriveChange};
                    sim.settle_drive_change(
                        &sim.jump_seed()?,
                        DriveChange::Slope,
                        CrossingReport::All,
                    )?;
                    for m in monitors.iter_mut() {
                        m.peak
                            .observe(sim.time, m.stress.value(&sim.x), m.stress.signed)?;
                    }
                    Ok(())
                })?;
            }
            let (step, _) = self.step(stop.min(self.time + cap))?;
            accepted(&step)?;
            if !active && self.circuit.traits().nonlinear() {
                let changed = |x: &[f64]| self.circuit.nonlinear_stress(&initial, x);
                active = changed(&self.x)
                    || changed(&step.last)
                    || matches!(step.method, Method::TrBdf2 | Method::Trapezoidal)
                        && changed(&step.stage);
            }
            for m in monitors.iter_mut() {
                m.peak.time_resolved &= limit >= floor;
                m.observe_step(&step, &self.x)?;
            }

            // A nonlinear clamp can turn a smooth drive into a narrow
            // current pulse invisible to the stress polynomial. Solve at
            // each drive extremum on a private path shared by all probes.
            for t in self.circuit.source_extrema(step.start, step.end) {
                self.with_isolated_replay(&left, &mut scratch, |sim| sim.observe_to(t, monitors))?;
            }

            // A chord (including the Euler restart of Trap/Gear) can hide a
            // turning point. Solve to its midpoint once for the whole batch.
            let midpoint = step.time_at(0.5);
            let half =
                if self.linear_midpoint(&step) && midpoint > step.start && midpoint < step.end {
                    Some(self.with_isolated_replay(&left, &mut scratch, |sim| {
                        sim.observe_to(midpoint, monitors)?;
                        Ok(sim.x.clone())
                    })?)
                } else {
                    None
                };
            let middle = half.as_deref().unwrap_or(&step.stage);
            for m in monitors.iter_mut() {
                let (candidates, dwell) = m.stress.dense(&step, middle, m.peak)?;
                m.dwell_s += dwell;
                for t in candidates {
                    self.with_isolated_replay(&left, &mut scratch, |sim| {
                        // Split the longer side to avoid a nearly zero DAE step
                        // when the vertex is within a few ulps of the midpoint.
                        let split = if t < midpoint {
                            t + 0.5 * (step.end - t)
                        } else if t > midpoint {
                            step.start + 0.5 * (t - step.start)
                        } else {
                            t
                        };
                        for boundary in [split.min(t), split.max(t), step.end] {
                            sim.observe_to(boundary, std::slice::from_mut(m))?;
                        }
                        Ok(())
                    })?;
                }
            }
        }
        Ok(active)
    }

    fn observe_to(&mut self, boundary: f64, monitors: &mut [Monitor]) -> Result<()> {
        while self.time < boundary {
            let (step, _) = self.step(boundary)?;
            for m in monitors.iter_mut() {
                m.stress.endpoints(&self.x, &step, &mut m.peak)?;
            }
        }
        Ok(())
    }
}
