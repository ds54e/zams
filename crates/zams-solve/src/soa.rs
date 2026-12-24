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
struct Stress(Node, Node, bool);

impl Stress {
    fn value(self, x: &[f64]) -> f64 {
        voltage(x, self.0) - voltage(x, self.1)
    }

    fn candidate(self, s: &DenseStep, middle: f64, peak: SoaPeak) -> Result<Option<f64>> {
        let poly = Quadratic::through(self.value(&s.first), middle, self.value(&s.last), s.middle);
        if ![poly.a, poly.b, poly.c].iter().all(|v| v.is_finite()) {
            return Err(error("non-finite SOA dense polynomial"));
        }
        let u = -0.5 * poly.b / poly.a;
        let t = s.time_at(u);
        Ok((u > 0.
            && u < 1.
            && t > s.start
            && t < s.end
            && (if self.2 {
                poly.at(u) > peak.value
            } else {
                poly.at(u).abs() > peak.value.abs()
            }))
        .then_some(t))
    }

    fn endpoints(self, right: &[f64], step: &DenseStep, peak: &mut SoaPeak) -> Result<()> {
        peak.observe(step.start, self.value(&step.first), self.2)?;
        peak.observe(step.end, self.value(&step.last), self.2)?;
        // A switch landing can have distinct left and right limits.
        peak.observe(step.end, self.value(right), self.2)
    }
}

struct Monitor {
    stress: Stress,
    peak: SoaPeak,
}

impl Monitor {
    fn observe_step(&mut self, step: &DenseStep, right: &[f64]) -> Result<()> {
        self.stress.endpoints(right, step, &mut self.peak)?;
        if matches!(step.method, Method::TrBdf2 | Method::Trapezoidal) {
            self.peak.observe(
                step.time_at(step.middle),
                self.stress.value(&step.stage),
                self.stress.2,
            )?;
        }
        Ok(())
    }
}

impl Simulator {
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
        let invalid = |v: Node| v != GROUND && v.0 >= self.x.len();
        if !stop.is_finite()
            || stop < self.time
            || probes.iter().any(|&(p, n, _)| invalid(p) || invalid(n))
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
        let prescribed = driven.then(|| self.circuit.prescribed_stresses());
        let mut monitors = Vec::with_capacity(probes.len());
        for &(p, n, signed) in probes {
            let stress = Stress(p, n, signed);
            let mut peak = SoaPeak {
                time: self.time,
                value: stress.value(&self.x),
                time_resolved: !opaque && prescribed.as_ref().is_none_or(|fixed| fixed(p, n)),
            };
            peak.observe(self.time, stress.value(&self.x), signed)?;
            monitors.push(Monitor { stress, peak });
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
        let active = self.peaks_on_mesh(&mut monitors, stop, f64::INFINITY, &mut accepted)?;
        if let Some(mark) = mark.filter(|_| driven || (check_motion && active)) {
            if !driven {
                let fixed = self.circuit.prescribed_stresses();
                for m in &mut monitors {
                    m.peak.time_resolved &= fixed(m.stress.0, m.stress.1);
                }
            }
            if monitors.iter().any(|m| !m.peak.time_resolved) {
                self.with_isolated_replay(&mark, &mut None, |sim| {
                    sim.refine_steps(stop, |step, right| {
                        for m in &mut monitors {
                            m.observe_step(step, right)?;
                        }
                        Ok(())
                    })
                })?;
            }
        }
        Ok(monitors.into_iter().map(|m| m.peak).collect())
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
                            .observe(sim.time, m.stress.value(&sim.x), m.stress.2)?;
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
                let Some(t) = m.stress.candidate(&step, m.stress.value(middle), m.peak)? else {
                    continue;
                };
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
