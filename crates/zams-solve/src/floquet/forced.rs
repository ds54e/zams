//! Select the forced shooting mesh before taking the Newton replay snapshot.
use super::{shooting, NoiseReadout, NoiseSource, PacPoint, PstbReport, Shooting};
use crate::{Complex64, Node, Result, Simulator};
use std::collections::BTreeMap;

// A rounded-down step can leave a final C/dt stamp over 10,000 times
// larger than its neighbours. Spread the extra interval over the period
// as for an unrepresentable exact divisor. Keep ordinary clipped meshes.
pub(super) fn rounded_period_step(sim: &Simulator, period: f64) -> Option<f64> {
    let h = sim.config.max_step;
    // Keep an inherited adaptive proposal or a smaller initial step.
    if sim.config.initial_step < h || (sim.config.adaptive && sim.time > 0.) {
        return None;
    }
    let span = (sim.time + period) - sim.time;
    let n = (span / h).round();
    let tail = span - n * h;
    let step = span / (n + 1.);
    (n >= 1. && tail > 0. && tail < 1e-4 * h && step >= sim.config.min_step).then_some(step)
}

pub(super) fn set_period_step(sim: &mut Simulator, step: f64) {
    // Leave room under the original hard cap for endpoint rounding.
    let cap = sim.config.max_step;
    sim.set_replay_step(step);
    sim.config.max_step = cap;
}

pub(super) fn prepare_replay(sim: &mut Simulator, period: f64) -> Result<Vec<Node>> {
    if sim.circuit.has_winding_chords() {
        sim.circuit.prepare_shooting_flux(&sim.x)?;
        sim.circuit.set_osdi_workers(sim.config.osdi_workers);
    }
    if !sim.circuit.has_prescribed_rates() {
        return Ok(vec![]);
    }
    let dc = sim.at_initial_dc();
    let mut plates = sim.circuit.prepare_periodic_rates(sim.time, period);
    if dc {
        sim.jump()?;
    }
    if !plates.is_empty() {
        // Defer these algebraic projections to the closed orbit.
        // A jump here would leave a different Newton endpoint
        // (incoming dense stage) and closure state (outgoing projection).
        sim.circuit.defer_clock_currents(&mut plates, period);
    }
    Ok(plates)
}

// Dense stages end on the incoming side, while the accepted state after
// a jump is outgoing. Keep the incoming stages for Newton and quadrature,
// then recover the currents and their algebraic readouts at fixed charge.
#[derive(Default)]
pub(super) struct ClockCurrents(BTreeMap<usize, Vec<f64>>);

impl ClockCurrents {
    pub(super) fn project<'a>(
        sim: &Simulator,
        period: f64,
        plates: &[Node],
        samples: impl Iterator<Item = (f64, &'a [f64])>,
    ) -> Result<Self> {
        let mut currents = Self::default();
        if plates.is_empty() {
            return Ok(currents);
        }
        for (i, (t, x)) in samples.enumerate() {
            // Use the same represented ramp at both strobes. Subtracting
            // absolute knot times one period later can change its slope.
            let phase = if t == sim.time + period { sim.time } else { t };
            // At zero the incoming slope is unknown, even when the
            // previous cycle ends on a ramp into a flat segment.
            let reset = sim.circuit.after_pwl_jump(phase);
            if phase != sim.time && reset.is_none() && !sim.circuit.capacitive_source_corner(phase)
            {
                continue;
            }
            let circuit = reset.as_ref().unwrap_or(&sim.circuit);
            let mut state = x.to_vec();
            if plates.iter().any(|n| circuit.has_charge_storage(n.0)) {
                // Remove only stage roundoff on prescribed voltages.
                // A genuine voltage jump must still pass the charge check.
                let fixed = circuit.clock_voltages(phase);
                for n in plates {
                    if let Some(&v) = fixed.get(n) {
                        if (state[n.0] - v).abs() <= 64. * f64::EPSILON * v.abs().max(1.) {
                            state[n.0] = v;
                        }
                    }
                }
            }
            let right = circuit.solve_consistent_ic_at_jump(phase, &state, &sim.config.backend)?;
            for &Node(row) in plates {
                state[row] = right[row];
            }
            currents.0.insert(i, state);
        }
        Ok(currents)
    }

    pub(super) fn samples<'a>(
        &'a self,
        samples: impl Iterator<Item = (f64, &'a [f64])>,
    ) -> impl Iterator<Item = (f64, &'a [f64])> {
        samples
            .enumerate()
            .map(|(i, (t, x))| (t, self.0.get(&i).map_or(x, Vec::as_slice)))
    }
}

// A winding can have zero voltage and finite DC flux. Forming the
// companion voltage subtracts terms of order flux/h, so even a stationary
// transformer can inject roundoff into the propagated Newton correction.
// Test just the DC seed with that absolute floor, bounded by the requested
// tolerance. Keep the usual drift solve and every stage correction check.
fn stationary_winding_probe(sim: &Simulator, cfg: Shooting) -> Option<Shooting> {
    if !sim.at_initial_dc()
        || !sim.circuit.channels.is_empty()
        || cfg.rtol <= 0.
        || !cfg.rtol.is_finite()
        || !cfg.atol.is_finite()
    {
        return None;
    }
    let flux = sim
        .circuit
        .inductor_branches()
        .filter(|b| sim.circuit.device_storage(b.0) || sim.circuit.has_mutual_flux(b.0))
        .map(|b| sim.accepted_charge()[b.0].abs())
        .fold(0., f64::max);
    let floor = 64. * f64::EPSILON * flux / sim.config.max_step;
    (floor > 0. && floor.is_finite()).then_some(Shooting {
        max_newton: 0,
        atol: cfg.atol.min(floor),
        rtol: 0.,
        ..cfg
    })
}

// A purely algebraic LO can still swing. Require every storage state to
// stay at its DC value. At the strobe, algebraic winding voltages also
// inherit the probe's flux/h cancellation floor, capped by the user atol.
fn storage_at_rest(sim: &Simulator, orbit: &shooting::ForcedOrbit, probe: Shooting) -> bool {
    let mut peak = 0_f64;
    let mut motion = 0_f64;
    let mut strobe = 0_f64;
    let mut steps = 0;
    for (t, x) in orbit.samples().skip(1) {
        steps += 1;
        for (i, &v) in x.iter().enumerate() {
            peak = peak.max(v.abs());
            if t == sim.time + probe.period {
                strobe = strobe.max((v - sim.x[i]).abs());
            } else if sim.circuit.differential(i) {
                motion = motion.max((v - sim.x[i]).abs());
            }
        }
    }
    let floor = (8. * (steps as f64).sqrt()).max(64.) * f64::EPSILON * peak;
    motion <= floor && strobe <= floor.max(probe.atol)
}

/// A driven periodic solution and its factored small-signal analyses.
pub struct ForcedOrbit(
    shooting::ForcedOrbit,
    ClockCurrents,
    Option<Box<(Simulator, Shooting)>>,
);

// Keep the readouts inherent so qualified calls and existing extension
// traits select the same methods as on the underlying factored solution.
macro_rules! readouts {
    ($(#[doc = $doc:literal] fn $name:ident($($arg:ident: $ty:ty),*) -> $ret:ty;)*) => {
        $(
            #[doc = $doc]
            pub fn $name(&self, $($arg: $ty),*) -> $ret {
                self.0.$name($($arg),*)
            }
        )*
    };
}

pub(super) use readouts;

impl ForcedOrbit {
    /// Shoot from the current strobe without changing the caller's state.
    /// Use nine harmonics for scattering channels with history.
    pub fn shoot(sim: &Simulator, cfg: Shooting) -> Result<Self> {
        Self::on_grid(sim, cfg, shooting::ForcedOrbit::shoot)
    }

    /// Use K positive harmonics for scattering channels instead of the default nine.
    pub fn shoot_with_harmonics(sim: &Simulator, cfg: Shooting, k: usize) -> Result<Self> {
        Self::on_grid(sim, cfg, |s, cfg| {
            shooting::ForcedOrbit::shoot_with_harmonics(s, cfg, k)
        })
    }

    fn on_grid(
        sim: &Simulator,
        cfg: Shooting,
        solve: impl Fn(&Simulator, Shooting) -> Result<shooting::ForcedOrbit>,
    ) -> Result<Self> {
        let shoot = |sim: &Simulator| {
            if let Some(probe) = stationary_winding_probe(sim, cfg) {
                match solve(sim, probe) {
                    Ok(orbit) if storage_at_rest(sim, &orbit, probe) => return Ok(orbit),
                    Err(e) if crate::circuit::is_fatal_osdi_error(&e) => return Err(e),
                    _ => (),
                }
            }
            let direct = solve(sim, cfg);
            // At fine h, roundoff in the DC part of C*V/h can exceed the
            // native stage current tolerance. Retry with the same mesh,
            // Newton tolerances and strobe checks, shifting only Q's origin.
            if direct.is_ok()
                || !sim.circuit.traits().osdi
                || !sim.circuit.channels.is_empty()
                || direct
                    .as_ref()
                    .is_err_and(crate::circuit::is_fatal_osdi_error)
                || sim.x.len() != sim.circuit.initial().len()
                || sim.x.iter().any(|v| !v.is_finite())
            {
                return direct;
            }
            sim.with_isolated_replay(sim.snapshot()?.as_ref(), &mut None, |trial| {
                if !trial.circuit.center_shooting_caps(&trial.x) {
                    return direct;
                }
                trial.circuit.set_osdi_workers(sim.config.osdi_workers);
                match solve(trial, cfg) {
                    Err(e) if !crate::circuit::is_fatal_osdi_error(&e) => direct,
                    result => result,
                }
            })
        };
        let finish = |sim: &Simulator, orbit: shooting::ForcedOrbit, plates: &[Node]| {
            let currents = ClockCurrents::project(sim, cfg.period, plates, orbit.samples())?;
            let replay = if sim.x.len() <= super::event_pac::DENSE_PAC_LIMIT
                && sim.circuit.traits().nl_charge
                && !sim.circuit.traits().osdi
                && !sim.circuit.floating_charge_groups().is_empty()
                && orbit.hb_report().is_none()
            {
                Some(Box::new((sim.replay(sim.snapshot()?.as_ref())?, cfg)))
            } else {
                None
            };
            Ok(Self(orbit, currents, replay))
        };
        let step = rounded_period_step(sim, cfg.period);
        // With explicit ddt constraints the last LU amplifies roundoff
        // in integrated charge drift by 1/h. At a clock edge the seed
        // can already be periodic. Try it on nearby finer meshes before
        // continuation, keeping all closure and correction tests intact.
        let rates_only = sim.circuit.fixed_corner(sim.time)
            && sim.circuit.only_rate_storage()
            && sim.config.initial_step == sim.config.max_step;
        if sim.circuit.channels.is_empty()
            && (step.is_some()
                || sim.circuit.has_prescribed_rates()
                || sim.circuit.has_winding_chords()
                || rates_only)
        {
            let mark = sim.snapshot()?;
            return sim.with_isolated_replay(&mark, &mut None, |s| {
                let plates = prepare_replay(s, cfg.period)?;
                if let Some(step) = step {
                    set_period_step(s, step);
                }
                if rates_only {
                    let probe = Shooting {
                        max_newton: 0,
                        ..cfg
                    };
                    let original = s.config.initial_step;
                    let n = (cfg.period / original).ceil();
                    for extra in 0..=8 {
                        match solve(s, probe) {
                            Ok(orbit) => return finish(s, orbit, &plates),
                            Err(e) if crate::circuit::is_fatal_osdi_error(&e) => return Err(e),
                            _ => (),
                        }
                        let h = cfg.period / (n + f64::from(extra + 1));
                        if h < s.config.min_step || !h.is_finite() {
                            break;
                        }
                        set_period_step(s, h);
                    }
                    set_period_step(s, original);
                }
                finish(s, shoot(s)?, &plates)
            });
        }
        finish(sim, shoot(sim)?, &[])
    }

    /// Absolute time and MNA state from the initial strobe through the endpoint.
    pub fn samples(&self) -> impl Iterator<Item = (f64, &[f64])> {
        self.1.samples(self.0.samples())
    }

    /// Response to the MNA drive phasor referenced to the initial strobe.
    pub fn pac(
        &self,
        hz: f64,
        rhs: &[Complex64],
        probe: impl Into<(Node, Node)>,
        sideband: i32,
    ) -> Result<PacPoint> {
        let probe = probe.into();
        let result = self.0.pac(hz, rhs, probe, sideband);
        if matches!(&result, Err(crate::api::AmsError::ProtocolViolation(s))
            if s == "periodic GMRES failed to converge" && self.hb_report().is_none())
        {
            // After subtracting direct feedthrough, a stiff period can
            // leave only subnormal carried state. Lift the entire linear
            // sweep by a power of two so GMRES can measure its residual.
            // Keep the original error if the scaled solve also fails.
            let scale = 2_f64.powi(64);
            let scaled: Vec<_> = rhs.iter().map(|&v| v * scale).collect();
            if let Ok(p) = self.0.pac(hz, &scaled, probe, sideband) {
                return Ok(PacPoint {
                    strobe: p.strobe * scale.recip(),
                    sideband: p.sideband * scale.recip(),
                });
            }
            if let Some(p) = self.projected_pac(hz, rhs, probe, sideband) {
                return Ok(p);
            }
        }
        result
    }

    // Stiff floating plates can lose different low bits on each
    // matrix-free product. Project the period map once on coordinate
    // columns, using only an exact replay of the accepted orbit.
    fn projected_pac(
        &self,
        hz: f64,
        rhs: &[Complex64],
        probe: (Node, Node),
        sideband: i32,
    ) -> Option<PacPoint> {
        let (sim, cfg) = self.2.as_deref()?;
        let mut trial = sim.replay(sim.snapshot().ok()?.as_ref()).ok()?;
        trial.circuit.tighten_shooting_stages();
        trial.prepare_forced_shooting(sim.time + cfg.period);
        trial.x = self.0.samples().next()?.1.into();
        let warm = super::WarmStart {
            period: cfg.period,
            max_periods: 1,
            atol: cfg.atol,
            rtol: cfg.rtol,
        };
        let orbit = super::PeriodicOrbit::settle(&mut trial, warm).ok()?;
        if !orbit.samples().eq(self.0.samples()) {
            return None;
        }
        orbit.projected_pac(hz, rhs, probe, sideband).ok()
    }

    readouts! {
        /// Require decay before publishing the forced waveform or conversion.
        fn require_stable() -> Result<()>;
        /// Count linear corrections across all drive stages.
        fn newton_iterations() -> usize;
        /// Positive harmonics and relative RMS of unrepresented channel drive.
        fn hb_report() -> Option<(usize, f64)>;
        /// Scaled endpoint mismatch, undefined for channel orbits.
        fn closure_error() -> f64;
        /// Unit-source gains to one output for signed input bands relative to hz.
        fn pxf(hz: f64, probe: impl Into<(Node, Node)>, bands: &[i32]) -> Result<crate::XfTable>;
        /// One-sided output PSD per Hz from independent sources in fixed order.
        fn pnoise(hz: f64, probe: impl Into<(Node, Node)>, readout: NoiseReadout,
            sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>) -> Result<f64>;
        /// Include circuit white and flicker sources.
        fn pnoise_devices(hz: f64, probe: impl Into<(Node, Node)>, readout: NoiseReadout) -> Result<f64>;
        /// Driven device spectrum with explicit selection of model flicker.
        fn model_noise(hz: f64, probe: (Node, Node), readout: NoiseReadout, flicker: bool) -> Result<f64>;
        /// Evaluate the device spectrum in frequency order on the shared mesh.
        fn model_noise_sweep(frequencies: &[f64], probe: (Node, Node),
            readout: NoiseReadout, flicker: bool) -> Result<Vec<f64>>;
        /// Up to eight leading multipliers from the shooting mesh.
        fn leading_floquet() -> Result<Vec<Complex64>>;
        /// Measure loop gain at a named independent zero-volt series probe.
        fn pstb(frequencies: &[f64], probe: &str) -> Result<PstbReport>;
        /// Evaluate independent loop-gain frequency points in parallel.
        fn pstb_with_workers(frequencies: &[f64], probe: &str, workers: usize) -> Result<PstbReport>;
    }
}
