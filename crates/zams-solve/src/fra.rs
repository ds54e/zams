//! Closed-loop stepped sine. Both experiments replay the same strobe,
//! with one independent sinusoid and no simultaneous frequency bins.
use crate::{
    adjoint::CellError,
    error,
    floquet::{PeriodicOrbit, Shooting},
    AnalyticWaveform, Complex64 as Z, Method, Node, Simulator, Source, StabilityPoint, GROUND,
};
use std::f64::consts::TAU;

type Result<T> = std::result::Result<T, CellError>;
#[derive(Clone, Copy)]
pub struct FraOptions {
    pub references: [Node; 2],
    pub volts: f64,
    pub amps: f64,
    pub period: Option<f64>,
    pub max_newton: usize,
    pub workers: usize,
}
#[derive(Clone, Copy)]
pub struct FraPoint {
    pub frequency_hz: f64,
    pub voltage: Z,
    pub tian: Z,
    pub directed: Z,
    pub linearity_error: f64,
}

fn coherent(hz: f64, t: f64) -> Result<f64> {
    let ratio = hz * t;
    if ratio <= 0.45 + 1e-14 {
        for q in 2..=10000 {
            let cycles = q as f64 * ratio;
            if cycles.round() >= 1. && (cycles - cycles.round()).abs() < 1e-10 {
                return Ok(q as f64 * t);
            }
        }
    }
    Err(error("switched FRA requires coherent f=(p/q)fs <= 0.45fs with q <= 10000").into())
}

struct Experiment<'a> {
    sim: &'a Simulator,
    mark: &'a crate::SimSnapshot,
    ports: [Node; 5],
    settle: f64,
    hz: f64,
    window: f64,
    step: f64,
}

// On a long tone replay a crossing can round back to the accepted time.
// Re-projecting on the old side of the guard then restores the old contact
// on every retry. Only take a zero-time jump if the outgoing rate confirms
// both direction and a crossing within one representable time increment.
fn tone_step(sim: &mut Simulator, stop: f64) -> crate::Result<crate::DenseStep> {
    let failure = match sim.step(stop) {
        Ok((step, _)) => return Ok(step),
        Err(crate::api::AmsError::ProtocolViolation(msg))
            if sim.event_shooting && msg == "transient landing iteration limit" =>
        {
            msg
        }
        Err(e) => return Err(e),
    };
    let rates = sim.circuit.startup_rates(sim.time, &sim.x)?;
    let ulp = sim.time.next_up() - sim.time;
    let mut contacts = Vec::new();
    for (i, sw) in sim.circuit.switches.iter().enumerate() {
        let Some((p, n)) = sw.discrete_control() else {
            continue;
        };
        let slope = crate::voltage(&rates, p) - crate::voltage(&rates, n);
        let control = sim.voltage(p) - sim.voltage(n);
        let level = sw.threshold + if sw.on { -sw.hysteresis } else { sw.hysteresis };
        let resolution = slope.abs() * ulp;
        if slope.is_finite()
            && slope != 0.
            && (slope > 0.) != sw.on
            && (control - level).abs() <= resolution
        {
            contacts.push((i, sw.hysteresis, resolution));
        }
    }
    if contacts.is_empty() {
        return Err(error(failure));
    }
    // Hold complementary contacts together through the charge projection,
    // then restore their physical hysteresis for the next step.
    let seed = sim.jump_seed()?;
    for &(i, hysteresis, resolution) in &contacts {
        let sw = sim.circuit.runtime_switch_mut(i);
        sw.on = !sw.on;
        sw.hysteresis = (hysteresis + resolution).next_up();
    }
    let jump = sim.jump_from(&seed);
    for (i, hysteresis, _) in contacts {
        sim.circuit.runtime_switch_mut(i).hysteresis = hysteresis;
    }
    jump?;
    sim.step(stop).map(|(step, _)| step)
}

impl Experiment<'_> {
    fn tone(&self, row: Node, amplitude: f64) -> Result<[Z; 5]> {
        let mut sim = self.sim.replay(self.mark)?;
        let t0 = sim.time;
        let begin = t0 + self.settle;
        let stop = begin + self.window;
        sim.set_replay_step(self.step);
        let wave = AnalyticWaveform::parse(
            "sin",
            &[0., amplitude, self.hz, t0],
            sim.config.max_step,
            stop,
        )?;
        sim.circuit.add_test_tone(row, Source::Analytic(wave));
        while sim.time < begin {
            let step = tone_step(&mut sim, begin)?;
            sim.recycle_step(step);
        }
        let dc = self.ports.map(|p| crate::voltage(&sim.x, p));
        let mut sums = [Z::default(); 5];
        // Three-point Gauss integration of the dense output. Each step
        // ends at the left limit, including on an instantaneous jump.
        while sim.time < stop {
            let step = tone_step(&mut sim, stop)?;
            let h = step.end - step.start;
            for (u, w) in [
                (0.1127016653792583, 5.),
                (0.5, 8.),
                (0.8872983346207417, 5.),
            ] {
                let (s, c) = (TAU * self.hz * (step.time_at(u) - t0)).sin_cos();
                let weight = Z::new(s, c) * (h * w / (9. * self.window * amplitude));
                for (i, &p) in self.ports.iter().enumerate() {
                    if p != GROUND {
                        sums[i] += weight * (step.node_at(p, u) - dc[i]);
                    }
                }
            }
        }
        Ok(sums)
    }

    fn measure(&self, volts: f64, amps: f64) -> Result<[Z; 3]> {
        let [p, n, b, _, _] = self.ports;
        let [vp, vn, iv, rp, rn] = self.tone(b, volts)?;
        let at_p = vp.abs() >= vn.abs();
        let [ip, in_, ib, _, _] = self.tone(if at_p { p } else { n }, amps)?;
        let one = Z::new(1., 0.);
        let current = if at_p {
            [ib, ib - one, ip]
        } else {
            [ib + one, ib, in_]
        };
        let tv = (rp - vp) / (vn - rn);
        let tian = StabilityPoint::tian_ratio([vp, vn, iv], current);
        let directed = if self.sim.circuit.passive_loop() {
            Z::default()
        } else {
            (vp - current[0]) / (current[0] - vn)
        };
        if [tv, tian, directed].iter().any(|z| !z.is_finite()) {
            return Err(error("undefined FRA return ratio").into());
        }
        Ok([tv, tian, directed])
    }
}

impl Simulator {
    pub fn fra(
        &self,
        frequencies: &[f64],
        probe: &str,
        options: FraOptions,
    ) -> Result<Vec<FraPoint>> {
        let FraOptions {
            references: [rp, rn],
            volts,
            amps,
            period,
            max_newton,
            workers,
        } = options;
        let (b, p, n, source) = self.circuit.stability_probe(probe)?;
        if !matches!(source,Source::Dc(v) if *v==0.)
            || frequencies.is_empty()
            || frequencies
                .iter()
                .chain([&volts, &amps])
                .any(|&v| !v.is_finite() || v <= 0.)
            || [rp, rn].iter().any(|&i| i != GROUND && i.0 >= self.x.len())
            || !(1..=20).contains(&workers)
            || self.config.method != Method::TrBdf2
            || (period.is_none() && !self.circuit.autonomous_after(self.time))
        {
            return Err(error("FRA requires a DC zero-volt probe, positive tones, TR-BDF2 and --period for periodic forcing").into());
        }
        let t = period.unwrap_or_else(|| frequencies.iter().copied().fold(0., f64::max).recip());
        let shot = PeriodicOrbit::shoot_events(
            self,
            Shooting {
                period: t,
                max_newton,
                atol: 1e-9,
                rtol: 1e-7,
            },
            None,
        )?;
        let rho = shot.refined_multipliers[0]
            .abs()
            .max(shot.multipliers[0].abs());
        let periods = (1e-6_f64.ln() / rho.ln()).ceil().max(1.);
        let mut sim = self.replay(self.snapshot()?.as_ref())?;
        if period.is_some() {
            // Keep shooting's endpoint snapping on the strobe and all tone replays.
            sim.prepare_event_shooting(1., true);
        }
        let (start, x) = shot.refined.samples().next().unwrap();
        sim.advance(start)?;
        sim.x = x.into();
        let mark = sim.snapshot()?;
        let mut results: Vec<_> = frequencies.iter().map(|_| None).collect();
        crate::linear::parallel(&mut results, workers, 1, |i, result| {
            *result = Some((|| -> Result<_> {
                let hz = frequencies[i];
                let window = if period.is_some() {
                    coherent(hz, t)?
                } else {
                    hz.recip()
                };
                let settle = if period.is_some() {
                    periods * t
                } else {
                    (periods * t / window).ceil().max(2.) * window
                };
                let h = if period.is_some() {
                    sim.config.max_step
                } else {
                    window / 256.
                };
                if (settle + window) / h > 1e7 {
                    return Err(crate::api::AmsError::FloquetUnresolved(
                        "FRA settling exceeds 10 million steps".into(),
                    )
                    .into());
                }
                let experiment = Experiment {
                    sim: &sim,
                    mark: &mark,
                    ports: [p, n, b, rp, rn],
                    hz,
                    window,
                    settle,
                    step: h,
                };
                let full = experiment.measure(volts, amps)?;
                let half = experiment.measure(volts * 0.5, amps * 0.5)?;
                let linearity_error = full
                    .iter()
                    .zip(half)
                    .map(|(&a, b)| (a - b).abs() / b.abs().max(1e-8))
                    .fold(0., f64::max);
                let [voltage, tian, directed] = half;
                Ok(FraPoint {
                    frequency_hz: hz,
                    voltage,
                    tian,
                    directed,
                    linearity_error,
                })
            })());
            Ok(())
        })?;
        results.into_iter().map(Option::unwrap).collect()
    }
}
