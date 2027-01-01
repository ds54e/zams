//! Discrete one-period stability on a transient-warmstarted orbit.
//! The caller supplies the period of the forcing (including the clock word).
//! The accepted BE or TR-BDF2 mesh is held fixed between event landings.
//! Multipliers are dimensionless. The growth rate in 1/s is `ln(|mu|)/period`.
//!
//! For a reciprocal coupling between the last and first nodes of the nominal
//! cell, tag (last, first) with offset +1 and (first, last) with offset -1.
//! Record the orbit once and reuse it for each permitted wave number.
//!
//! ```no_run
//! use zams_solve::{Simulator, Node, adjoint::CellError, floquet::*};
//! fn growth(sim: &mut Simulator, last: Node, first: Node, period: f64)
//!     -> Result<Vec<f64>, CellError>
//! {
//!     let orbit = PeriodicOrbit::settle(sim, WarmStart {
//!         period, max_periods: 400, atol: 1e-8, rtol: 1e-6,
//!     })?;
//!     let seam = [BlochEntry { row: last, column: first, offset: 1 },
//!                 BlochEntry { row: first, column: last, offset: -1 }];
//!     (0..4).map(|j| {
//!         let k = std::f64::consts::TAU * f64::from(j) / 4.;
//!         let map = orbit.monodromy(Boundary::Bloch { k, entries: &seam })?;
//!         Ok(map.top_multipliers(32)?[0].abs().ln() / period)
//!     }).collect()
//! }
//! ```
use crate::adjoint::{CellError, CellPath, CellTape};
use crate::{error, linear::Matrix, Complex64, Method, Node, Simulator};
use std::collections::BTreeMap;

pub use crate::adjoint::Monodromy;
type Result<T> = std::result::Result<T, CellError>;

/// A closed nominal unit-cell Jacobian entry whose column belongs to a
/// translated cell. Both flow and charge stamps at (row, column) must come
/// from this offset. Use a separate seam branch if local stamps overlap.
/// For a reciprocal link also tag the reverse entry with the opposite offset.
#[derive(Clone, Copy, Debug)]
pub struct BlochEntry {
    pub row: Node,
    pub column: Node,
    pub offset: i32,
}

#[derive(Clone, Copy, Debug, Default)]
pub enum Boundary<'a> {
    #[default]
    Periodic,
    /// k is radians per unit cell. A ring of L cells permits k=2*pi*j/L.
    /// Tangents are packed [Re(x), Im(x)], including at k=0.
    Bloch { k: f64, entries: &'a [BlochEntry] },
}

pub(crate) struct Phases(BTreeMap<(usize, usize), Complex64>);

impl Phases {
    pub(crate) fn new(k: f64, entries: &[BlochEntry], n: usize) -> Result<Self> {
        if !k.is_finite() {
            return Err(error("non-finite Bloch wave number").into());
        }
        let mut phases = BTreeMap::new();
        for &BlochEntry {
            row,
            column,
            offset,
        } in entries
        {
            let (s, c) = (k * f64::from(offset)).sin_cos();
            if row.0 >= n
                || column.0 >= n
                || !s.is_finite()
                || phases
                    .insert((row.0, column.0), Complex64::new(c, s))
                    .is_some()
            {
                return Err(error("invalid or duplicate Bloch seam entry").into());
            }
        }
        Ok(Self(phases))
    }

    fn phase(&self, row: usize, col: usize) -> Complex64 {
        self.0
            .get(&(row, col))
            .copied()
            .unwrap_or(Complex64::new(1., 0.))
    }

    // The KCL sum replacing one dependent charge equation must combine
    // terminals in the same physical floating group. Follow capacitor links
    // from the representative, accumulating translations across the seam.
    pub(crate) fn lift_jump_flow(&self, a: Matrix, c: &crate::Circuit) -> Result<Matrix> {
        if c.floating_charge_groups().is_empty() {
            return Ok(self.lift(a));
        }
        let mut edges = vec![vec![]; a.dim()];
        for &(p, q) in c.charge_connections() {
            if p != crate::GROUND && q != crate::GROUND && p != q {
                edges[p.0].push(q.0);
                edges[q.0].push(p.0);
            }
        }
        let mut weights = vec![None; a.dim()];
        for group in c.floating_charge_groups() {
            weights[group[0]] = Some(Complex64::new(1., 0.));
            let mut pending = vec![group[0]];
            while let Some(i) = pending.pop() {
                for &j in &edges[i] {
                    let w = weights[i].unwrap() * self.phase(i, j);
                    if let Some(old) = weights[j] {
                        if (old - w).abs() > 64. * f64::EPSILON * group.len() as f64 {
                            return Err(error(
                                "inconsistent Bloch phases in floating charge group",
                            )
                            .into());
                        }
                    } else {
                        weights[j] = Some(w);
                        pending.push(j);
                    }
                }
            }
        }
        Ok(self.lift_rows(a, |i, z| weights[i].map_or(z, |w| w * z)))
    }

    pub(crate) fn lift(&self, a: Matrix) -> Matrix {
        self.lift_rows(a, |_, z| z)
    }

    fn lift_rows(&self, a: Matrix, rotate: impl Fn(usize, Complex64) -> Complex64) -> Matrix {
        let n = a.dim();
        let mut block = Matrix::new(2 * n);
        for i in 0..n {
            for &(j, v) in a.row(i) {
                let z = rotate(i, self.phase(i, j) * v);
                block.add(i, j, z.re);
                block.add(i + n, j + n, z.re);
                block.add(i, j + n, -z.im);
                block.add(i + n, j, z.im);
            }
        }
        block
    }
}

/// Stroboscopic closure tolerances apply componentwise in native MNA units.
#[derive(Clone, Copy, Debug)]
pub struct WarmStart {
    pub period: f64,
    pub max_periods: usize,
    pub atol: f64,
    pub rtol: f64,
}

impl WarmStart {
    fn closure_error(self, start: &[f64], end: &[f64]) -> Result<f64> {
        if start.len() != end.len() {
            return Err(error("Floquet state dimension changed during recording").into());
        }
        let mut peak = 0_f64;
        for (i, (&a, &b)) in start.iter().zip(end).enumerate() {
            let scale = self.atol + self.rtol * a.abs().max(b.abs());
            let discrepancy = (a - b).abs() / scale;
            // An infinite scale can hide an open orbit, and max ignores NaN.
            if !scale.is_finite() || !discrepancy.is_finite() {
                return Err(error(format!(
                    "non-finite Floquet closure scale or residual at component {i}"
                ))
                .into());
            }
            peak = peak.max(discrepancy);
        }
        Ok(peak)
    }
}

/// A settled cell trajectory can be reused across the entire wave-number sweep.
pub struct PeriodicOrbit {
    pub(crate) tape: CellTape,
    clock_currents: forced::ClockCurrents,
    pub period: f64,
    /// Number of transient periods advanced, including the recorded period.
    pub periods: usize,
    /// Largest endpoint discrepancy divided by its componentwise tolerance.
    pub closure_error: f64,
}

impl PeriodicOrbit {
    /// Start at a phase where external sources repeat. For DC and phase-shifted
    /// PULSE sources alone, an incomplete initial cycle counts as one warm-up
    /// period. For driven circuits, advance past any other delayed startup
    /// before calling this method.
    ///
    /// A supplied autonomous orbit seed on a fixed TR-BDF2 mesh
    /// starts at the end of the same finite startup waveforms accepted by HB.
    pub fn settle(sim: &mut Simulator, config: WarmStart) -> Result<Self> {
        Self::settle_clocked(sim, config, &[], |_, _| vec![])
    }

    /// Each period, drive receives the index into the sorted clock offsets
    /// (seconds in (0,T]) and the left state. It returns the fixed-path switch
    /// word. The caller must repeat any external digital state every period.
    /// Choose a strobe with completed transition ramps and no pending events.
    pub fn settle_clocked(
        sim: &mut Simulator,
        config: WarmStart,
        clocks: &[f64],
        mut drive: impl FnMut(usize, &Simulator) -> Vec<(usize, bool)>,
    ) -> Result<Self> {
        sim.circuit.reject_bjt_ptf("Floquet analysis")?;
        let WarmStart {
            period,
            max_periods,
            atol,
            rtol,
        } = config;
        if !period.is_finite()
            || period <= 0.
            || max_periods == 0
            || !atol.is_finite()
            || atol <= 0.
            || !rtol.is_finite()
            || rtol < 0.
            || clocks
                .iter()
                .any(|&t| !t.is_finite() || t <= 0. || t > period)
            || clocks.windows(2).any(|w| w[0] >= w[1])
        {
            return Err(error("invalid Floquet period, clock offsets or closure tolerance").into());
        }
        if !matches!(sim.config.method, Method::BackwardEuler | Method::TrBdf2)
            || sim.circuit.has_delay_history()
            || sim.guards.iter().any(|g| g.tx != 0. || g.tx_x != 0.)
        {
            return Err(error(
                "Floquet requires a one-step BE or TR-BDF2 state without delayed history",
            )
            .into());
        }
        let origin = if clocks.is_empty() {
            seeded_start(sim)?.unwrap_or(sim.time)
        } else {
            sim.time
        };
        if !origin.is_finite()
            || !(origin + period).is_finite()
            || origin + period <= origin
            || sim.x.len() != sim.circuit.initial().len()
            || sim.x.iter().any(|x| !x.is_finite())
        {
            return Err(error("invalid Floquet initial state or strobe time").into());
        }
        let startup = clocks.is_empty()
            && origin == 0.
            && max_periods > 1
            && sim.circuit.needs_pulse_startup();
        let start = if startup { period } else { origin };
        sim.circuit.check_periodic_forcing(start, period, &sim.x)?;
        sim.time = origin;
        if startup {
            sim.advance(start)?;
        }
        let mut closure_error = f64::INFINITY;
        for periods in 1 + usize::from(startup)..=max_periods {
            let start = sim.time;
            let end = origin + periods as f64 * period;
            let mut ticks = Vec::with_capacity(clocks.len());
            for &offset in clocks {
                let tick = if offset == period {
                    end
                } else {
                    start + offset
                };
                // Only an explicit T clock may coincide with the strobe.
                if offset < period && tick >= end {
                    return Err(error("Floquet clock offset rounds to the strobe").into());
                }
                ticks.push(tick);
            }
            let x = sim.x.clone();
            let circuit = sim.circuit.clone();
            let guards = sim.guards.clone();
            let tape = CellTape::record(sim, end, &ticks, &mut drive)?;
            closure_error = config.closure_error(&x, &sim.x)?;
            let closed = repeats(&circuit, &guards, start, sim);
            if closed && closure_error <= 1. {
                return Ok(Self {
                    tape,
                    clock_currents: Default::default(),
                    period,
                    periods,
                    closure_error,
                });
            }
        }
        Err(error(format!("Floquet orbit did not close in {max_periods} periods (scaled state discrepancy {closure_error:e})")).into())
    }

    /// Accepted endpoints, including both sides of recorded jumps.
    /// A deferred clock corner has one sample with the outgoing currents.
    pub fn samples(&self) -> impl Iterator<Item = (f64, &[f64])> {
        self.clock_currents.samples(self.tape.samples())
    }

    /// Ordered clock decisions and switch/monitor crossings in the recorded period.
    pub fn path(&self) -> &CellPath {
        self.tape.path()
    }

    /// Factor the implicit tangent stages once for this boundary. Bloch sectors
    /// support smooth stages and prescribed clock events. State-triggered
    /// landings on a periodic boundary use the bordered guard equations.
    pub fn monodromy(&self, boundary: Boundary<'_>) -> Result<Monodromy> {
        self.tape.monodromy(boundary)
    }
}

/// Offset-dependent phase response about a smooth, verified periodic orbit.
pub struct PhaseResponse<'a> {
    pub(crate) circuit: &'a crate::Circuit,
    pub(crate) orbit: crate::HarmonicBalance,
    pub(crate) decay_hz: f64,
    pub(crate) timing: Vec<Complex64>,
    pub(crate) charge: Vec<Vec<Complex64>>,
    pub(crate) center: Vec<usize>,
}

mod arnoldi;
mod krylov_schur;
pub(crate) use arnoldi::{checked_multipliers, projected_values, Spectrum};
mod dynamic;
mod event_pac;
mod events;
mod forced;
mod hybrid;
pub use event_pac::{EventPacPoint, EventPstbReport};
pub use events::EventOrbit;
pub use forced::ForcedOrbit;
pub use hybrid::{HybridEvent, HybridInterval, HybridOrbit, ThresholdNoise};

// Smooth forced analyses share the same implicit stage factors in both directions.
#[path = "monodromy.rs"]
mod shooting;
#[cfg(test)]
pub(crate) use shooting::ForcedOrbit as DirectForcedOrbit;
pub(crate) use shooting::{gmres, GmresWorkspace};
pub use shooting::{
    AutonomousShooting, NoiseReadout, NoiseSource, NoiseSpectrum, PacPoint, PhaseDiffusion,
    PstbReport, Shooting,
};

#[cfg(test)]
pub(crate) fn assert_uncentered_newton_limit(sim: &Simulator, cfg: Shooting) {
    let err = DirectForcedOrbit::shoot(sim, cfg)
        .err()
        .expect("uncentered shooting unexpectedly converged")
        .to_string();
    let cause = err.lines().next().unwrap();
    assert!(
        cause.starts_with("continuation failed at shooting drive ")
            && cause.ends_with(": Newton iteration limit"),
        "{err}"
    );
}

// An externally supplied steady-state seed (as in an HB cross-check) belongs
// after startup. Use the same strobe for shooting and the Floquet replay.
fn seeded_start(sim: &Simulator) -> crate::Result<Option<f64>> {
    if sim.time == 0.
        && !sim.config.adaptive
        && sim.config.method == Method::TrBdf2
        && !sim.config.uic
        && sim.guards.is_empty()
        && !sim.circuit.autonomous_after(0.)
        && sim.x.len() == sim.circuit.initial().len()
        && sim.x.iter().all(|v| v.is_finite())
    {
        if let Ok((end, _)) = sim.circuit.autonomous_operating_point() {
            // An unmodified DC or initial-condition state still needs startup.
            if sim.jump_seed()?.q_minus.as_ref() != sim.accepted_charge() {
                return Ok(Some(end));
            }
        }
    }
    Ok(None)
}

/// A verified free-running orbit on the refined mesh.
pub struct AutonomousOrbit(shooting::AutonomousOrbit);

impl std::fmt::Debug for AutonomousOrbit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("AutonomousOrbit")
            .field("period", &self.period)
            .field("coarse_period", &self.coarse_period)
            .field("newton_iterations", &self.newton_iterations)
            .field("closure_error", &self.closure_error)
            .finish_non_exhaustive()
    }
}

impl AutonomousOrbit {
    /// Shoot from a rising section, preserving the caller's state and startup sources.
    pub fn shoot(sim: &Simulator, cfg: AutonomousShooting) -> crate::Result<Self> {
        Self::shoot_with_crossings(sim, cfg, 1)
    }

    /// Shoot a multiplier output whose startup state returns after the given
    /// number of rising crossings. Both meshes must reproduce that count.
    pub fn shoot_with_crossings(
        sim: &Simulator,
        cfg: AutonomousShooting,
        crossings: usize,
    ) -> crate::Result<Self> {
        Self::shoot_checked(sim, cfg, crossings, None)
    }

    /// Also compare white device timing diffusion on the N and 2N meshes
    /// when a relative tolerance is supplied. Ordinary orbit solves need no
    /// noise declarations and skip the coarse phase adjoint.
    pub fn shoot_checked(
        sim: &Simulator,
        cfg: AutonomousShooting,
        crossings: usize,
        diffusion_rtol: Option<f64>,
    ) -> crate::Result<Self> {
        if diffusion_rtol.is_some_and(|r| !(0. < r && r < 1.)) {
            return Err(crate::error("invalid phase diffusion mesh tolerance"));
        }
        let shoot = |sim: &Simulator| {
            shooting::AutonomousOrbit::shoot_with_crossings(sim, cfg, crossings, diffusion_rtol)
                .map(Self)
        };
        if let Some(start) = seeded_start(sim)? {
            return sim.with_isolated_replay(sim.snapshot()?.as_ref(), &mut None, |replay| {
                replay.time = start;
                shoot(replay)
            });
        }
        shoot(sim)
    }

    forced::readouts! {
        /// Absolute time and MNA state, including the verified endpoint.
        fn samples() -> impl Iterator<Item = (f64, &[f64])>;
        /// Require decay transverse to the orbit.
        fn require_stable() -> crate::Result<()>;
        /// Maximum timing normalization defect on the fine mesh.
        fn phase_normalization_error() -> crate::Result<f64>;
        /// Largest transverse multiplier magnitude on the fine mesh.
        fn transverse_radius() -> crate::Result<f64>;
        /// Timing variance accumulated per second.
        fn phase_diffusion() -> crate::Result<PhaseDiffusion>;
        /// Phase noise at a positive carrier offset.
        fn phase_noise_at(offset_hz: f64) -> crate::Result<crate::HbPhaseNoisePoint>;
    }
}

impl std::ops::Deref for AutonomousOrbit {
    type Target = shooting::AutonomousOrbit;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl std::ops::DerefMut for AutonomousOrbit {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

fn repeats(circuit: &crate::Circuit, guards: &[crate::SsE2l], start: f64, sim: &Simulator) -> bool {
    let end = sim.time;
    circuit
        .switches
        .iter()
        .zip(sim.circuit.switches.iter())
        .all(|(a, b)| a.on == b.on)
        && guards
            .iter()
            .zip(sim.guards.iter())
            .all(|(a, b)| a.memory() == b.memory())
        && circuit
            .transitions
            .iter()
            .zip(sim.circuit.transitions.iter())
            .all(|(a, b)| {
                a.next_break(start).is_none()
                    && b.next_break(end).is_none()
                    && a.value(start) == b.value(end)
            })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, GROUND};

    const WARM: WarmStart = WarmStart {
        period: 1.,
        max_periods: 1,
        atol: 1e-8,
        rtol: 1e-6,
    };

    const DRIVE: Shooting = Shooting {
        period: 1e-6,
        max_newton: 10,
        atol: 1e-9,
        rtol: 1e-7,
    };

    fn fixed_grid(h: f64, osdi_workers: usize) -> Config {
        Config {
            method: Method::TrBdf2,
            initial_step: h,
            max_step: h,
            adaptive: false,
            osdi_workers,
            ..Default::default()
        }
    }

    #[test]
    fn shooting_resolves_small_supply_drops_with_a_native_load() -> Result<()> {
        use crate::{AnalyticWaveform, Source};
        let h = DRIVE.period / 200.;
        let drive = AnalyticWaveform::parse("sin", &[1.7, 0.05, 1e6], h, DRIVE.period)?;
        for wire in [1e-6, 1e-4, 1e-3] {
            let mut b = CircuitBuilder::with_mock_resistor()?;
            let [rail, tap, out, input] = ["rail", "tap", "out", "in"].map(|s| b.node(s));
            b.voltage(rail, GROUND, Source::Dc(1.8));
            b.spice_resistor(rail, tap, wire);
            b.resistor(tap, out, 100e3);
            b.add_osdi_instance("resistor", &[], &[], &[], &[out, input], 25.)?;
            b.voltage(input, GROUND, Source::Analytic(drive.clone()));
            let sim = Simulator::new(b.build()?, fixed_grid(h, 1), vec![], true)?;
            let orbit = ForcedOrbit::shoot(&sim, DRIVE)?;
            assert!(orbit.closure_error() <= 1.);
            for (_, x) in orbit.samples() {
                // The native resistor is 1 kΩ. Check the divider at every phase.
                let current = (1.8 - x[input.0]) / (wire + 101e3);
                assert!((x[tap.0] - (1.8 - current * wire)).abs() < 1e-12);
                assert!((x[out.0] - (x[input.0] + current * 1e3)).abs() < 1e-12);
            }
        }
        Ok(())
    }

    #[test]
    fn ac_coupled_native_load_keeps_its_bias_on_fine_meshes() -> Result<()> {
        use crate::{AnalyticWaveform, Source};
        let run = |c, h, threads| -> Result<_> {
            let mut b = CircuitBuilder::with_mock_resistor()?;
            let [input, s, a, vb] = ["in", "s", "a", "vb"].map(|name| b.node(name));
            let sine = AnalyticWaveform::parse("sin", &[0., 0.01, 1e6], h, DRIVE.period)?;
            b.voltage(input, GROUND, Source::Analytic(sine));
            b.resistor(input, s, 50.);
            b.capacitor(s, a, c);
            b.voltage(vb, GROUND, Source::Dc(1.));
            b.resistor(vb, a, 1e3);
            b.diode(a, GROUND, 1e-14, 0.025);
            b.add_osdi_instance("resistor", &[], &[], &[], &[a, GROUND], 25.)?;
            let sim = Simulator::new(b.build()?, fixed_grid(h, threads), vec![], true)?;
            // Bypass the charge-centering retry on the same mesh.
            assert_uncentered_newton_limit(&sim, DRIVE);
            let orbit = ForcedOrbit::shoot(&sim, DRIVE)?;
            orbit.require_stable()?;
            assert!(orbit.closure_error() <= 1.);
            let mut lo = 1_f64;
            let mut hi = 0_f64;
            let mut bits = vec![orbit.closure_error().to_bits()];
            for (t, x) in orbit.samples() {
                lo = lo.min(x[a.0]);
                hi = hi.max(x[a.0]);
                bits.push(t.to_bits());
                bits.extend(x.iter().map(|v| v.to_bits()));
            }
            // Independent scalar RK4 reference (65536 steps per period),
            // C (1 + 50 I'(a)) a' = C Vin' - I(a), with both 1k paths
            // and the exponential junction included in I.
            let (low, high) = if c == 1e-8 {
                (0.488694738, 0.506719436)
            } else {
                (0.488690317, 0.506723744)
            };
            assert!(
                (lo - low).abs() < 5e-7 && (hi - high).abs() < 5e-7,
                "{lo} {hi}"
            );
            assert_eq!(sim.time, 0.);
            Ok(bits)
        };
        for (c, h) in [(1e-8, 1e-9), (1e-8, 2e-10), (1e-7, 2e-9), (1e-7, 2e-10)] {
            assert_eq!(run(c, h, 1)?, run(c, h, 4)?);
        }
        Ok(())
    }

    #[test]
    fn buck_commutates_into_an_unlimited_exponential_on_both_event_grids() -> Result<()> {
        use crate::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, PulseWaveform, Source, Switch};
        // Behavioral diode without the built-in junction limiter.
        struct Diode([Node; 2]);
        impl DeviceEval for Diode {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn is_time_invariant(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                let vt = 0.025864926;
                let exp = ((p.x[0] - p.x[1]) / vt).exp();
                let i = 1e-12 * (exp - 1.);
                let g = 1e-12 * exp / vt;
                s.f.copy_from_slice(&[i, -i]);
                s.jf.copy_from_slice(&[g, -g, -g, g]);
                EvalFlags::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let [a, ctl, sw, y, x] = ["a", "c", "b", "y", "x"].map(|name| b.node(name));
        let vin = b.voltage(a, GROUND, Source::Dc(5.));
        b.voltage(
            ctl,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 1.,
                delay: 1e-7,
                rise: 1e-9,
                fall: 1e-9,
                width: 4e-7,
                period: DRIVE.period,
            }),
        );
        b.switch(Switch {
            p: a,
            n: sw,
            control: Some((ctl, GROUND)),
            ron: 0.1,
            roff: 1e6,
            threshold: 0.5,
            hysteresis: 0.1,
            on: false,
        });
        b.device(Box::new(Diode([y, sw])));
        b.capacitor(y, sw, 1e-11);
        b.resistor(GROUND, y, 0.01);
        b.inductor(sw, x, 1e-5);
        b.capacitor(x, GROUND, 1e-6);
        b.resistor(x, GROUND, 5.);
        let circuit = b.build()?;
        let run = |threads| -> Result<_> {
            let sim = Simulator::new(circuit.clone(), fixed_grid(5e-9, threads), vec![], true)?;
            let orbit = PeriodicOrbit::shoot_events(&sim, DRIVE, None)?;
            let mut rhs = vec![Complex64::default(); sim.x.len()];
            rhs[vin.0].re = 1.;
            let pac = orbit.pac(1e4, &rhs, x, 0)?;
            assert!((pac.sideband - Complex64::new(0.402129, -0.054069)).abs() < 1e-5);
            assert!(pac.error_estimate < 1e-6);
            let mut bits = vec![
                pac.sideband.re.to_bits(),
                pac.sideband.im.to_bits(),
                pac.strobe.re.to_bits(),
                pac.strobe.im.to_bits(),
                pac.error_estimate.to_bits(),
            ];
            for grid in [&orbit.coarse, &orbit.refined] {
                assert!(grid.closure_error <= 1.);
                // Only a failed grid adds fixed breakpoints to the replay.
                assert!(grid.tape.dense_steps().any(|(c, step)| {
                    c.fixed_corner(step.end) && !sim.circuit.fixed_corner(step.end)
                }));
                let (_, end) = grid.samples().last().unwrap();
                assert!((end[x.0] - 1.5839).abs() < 5e-4);
                for (t, state) in grid.samples() {
                    bits.push(t.to_bits());
                    bits.extend(state.iter().map(|v| v.to_bits()));
                }
            }
            assert_eq!(sim.time, 0.);
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn rounded_step_preserves_the_forced_diode_orbit() -> Result<()> {
        // Explicit TNOM selects the deck reader's thermal voltage.
        let c = crate::parse_netlist(
            "V1 in 0 SIN(0 4 30meg)
             R1 in a 60
             L1 a out 10u
             D1 out 0 d
             .model d d(is=1e-14 cjo=10p vj=0.7 tnom=27)",
        )?;
        let out = c.node("out").unwrap().0;
        let cfg = Shooting {
            period: 1. / 30e6,
            max_newton: 10,
            atol: 1e-9,
            rtol: 1e-7,
        };
        let coarse = 33.3333e-12;
        let run = |h, max_step, osdi_workers| -> Result<_> {
            let config = Config {
                max_step,
                ..fixed_grid(h, osdi_workers)
            };
            let sim = Simulator::new(c.clone(), config, vec![], true)?;
            let orbit = ForcedOrbit::shoot(&sim, cfg)?;
            orbit.require_stable()?;
            assert!(orbit.closure_error() <= 1.);
            let mut bits = vec![orbit.closure_error().to_bits()];
            // Also check the uniform mesh's tangent against RK4 shooting
            // at 16,000 steps per period with both variational equations.
            if h != coarse {
                let radius = orbit.leading_floquet()?[0].abs();
                assert!((radius - 0.87977049).abs() < 1e-4, "{radius}");
                bits.push(radius.to_bits());
            }
            let mut last = 0.;
            for (t, x) in ForcedOrbit::samples(&orbit) {
                if t == 0. {
                    assert!((x[out] + 0.185245279).abs() < 1e-6, "{}", x[out]);
                } else if h == coarse && t == cfg.period {
                    // Allow one rounding error per addition before the clipped step.
                    assert!((last - 1000. * h).abs() <= 1000. * f64::EPSILON * cfg.period);
                } else {
                    assert!(t - last <= h && t - last > 0.99 * h);
                }
                last = t;
                bits.push(t.to_bits());
                bits.extend(x.iter().map(|v| v.to_bits()));
            }
            assert_eq!(last, cfg.period);
            Ok(bits)
        };
        let exact = cfg.period / 1000.;
        let reference = run(exact, exact, 1)?;
        assert_eq!(run(exact, exact, 4)?, reference);
        for h in [
            exact.next_down(),
            33.33333333333e-12,
            33.3333333333e-12,
            33.33333333e-12,
        ] {
            assert_eq!(run(h, h, 1)?, reference);
            assert_eq!(run(h, h, 4)?, reference);
        }
        // A fixed replay can inherit a proposal smaller than the hard cap.
        let h = 33.3333333333 * 1e-12;
        assert_eq!(run(h, 2. * h, 1)?, reference);
        assert_eq!(run(h, 2. * h, 4)?, reference);
        // An ordinary clipped last interval keeps the requested grid.
        assert_eq!(run(coarse, coarse, 1)?, run(coarse, coarse, 4)?);
        let event_pac = |threads| -> Result<_> {
            let sim = Simulator::new(
                c.clone(),
                fixed_grid(33.3333333333e-12, threads),
                vec![],
                true,
            )?;
            let orbit = PeriodicOrbit::shoot_events(&sim, cfg, None)?;
            let mut rhs = vec![Complex64::default(); sim.x.len()];
            rhs[c.branch("v1").unwrap().0].re = 1.;
            let pac = orbit.pac(1e6, &rhs, Node(out), 0)?;
            assert!((pac.sideband - Complex64::new(0.9698671, -0.0356324)).abs() < 1e-6);
            assert!(pac.error_estimate < 1e-7);
            Ok([
                pac.sideband.re,
                pac.sideband.im,
                pac.strobe.re,
                pac.strobe.im,
                pac.error_estimate,
            ]
            .map(f64::to_bits))
        };
        assert_eq!(event_pac(1)?, event_pac(4)?);
        Ok(())
    }

    fn converter(output: &str, step_ns: f64, workers: usize) -> Result<(Simulator, EventOrbit)> {
        let circuit = crate::parse_netlist(&format!(
            "Vg g 0 PULSE(0 1 0 5n 5n 495n 1u)
             Vgn gn 0 PULSE(1 0 0 5n 5n 495n 1u)
             Vin i 0 5
             L1 i xa 10u
             RL1 xa x 0.05
             S1 x 0 g 0 sw
             Cs x y 4.7u
             L2 y ya 10u
             {output}
             C1 o 0 10u
             .model sw sw(vt=0.5 vh=0 ron=20m roff=1meg)"
        ))?;
        let config = Config {
            method: Method::TrBdf2,
            initial_step: step_ns * 1e-9,
            max_step: step_ns * 1e-9,
            adaptive: false,
            osdi_workers: workers,
            ..Default::default()
        };
        let sim = Simulator::new(circuit, config, vec![], true)?;
        let cfg = Shooting {
            period: 1e-6,
            max_newton: 10,
            atol: 1e-9,
            rtol: 1e-7,
        };
        let orbit = PeriodicOrbit::shoot_events(&sim, cfg, None)?;
        Ok((sim, orbit))
    }

    #[test]
    fn stiff_sepic_and_cuk_close_on_both_event_meshes() -> Result<()> {
        // Four-state matrix exponentials with gate crossings at 2.5 and 502.5 ns.
        let sepic = "RL2 ya 0 0.05\nS2 y o gn 0 sw\nR1 o 0 5";
        let cuk = "RL2 ya o 0.05\nS2 y 0 gn 0 sw\nR1 o 0 40";
        let run = |workers| -> Result<_> {
            let mut bits = Vec::new();
            for (output, expected, steps) in [
                (sepic, 4.848146048, &[1., 2., 2.5, 4., 5., 8., 10., 20.][..]),
                (cuk, -4.977609918, &[2., 4.][..]),
            ] {
                for &h in steps {
                    let (sim, orbit) = converter(output, h, workers)?;
                    let out = sim.circuit.probe_node("o").unwrap();
                    for mesh in [&orbit.coarse, &orbit.refined] {
                        assert!(mesh.closure_error <= 1.);
                        let start = mesh.samples().next().unwrap().1[out.0];
                        assert!((start - expected).abs() < 2e-6, "{h} ns, {start}");
                        bits.push(mesh.closure_error.to_bits());
                        for (t, state) in mesh.samples() {
                            bits.push(t.to_bits());
                            bits.extend(state.iter().map(|x| x.to_bits()));
                        }
                    }
                    if h == 5. {
                        let (a, b) = orbit.power_breakdown()?;
                        bits.extend([a.delivered_j.to_bits(), b.delivered_j.to_bits()]);
                    }
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn sparse_buck_with_series_losses_has_the_expected_multiplier() -> Result<()> {
        let loads: String = (0..255)
            .map(|i| format!("RL{i} out w{i} 10\nCL{i} w{i} 0 1n\n"))
            .collect();
        // Both switch positions have the same incremental impedance. The
        // dominant zeros of the total output admittance have real parts
        // -9627.297, -59127.298 and -9358.401 /s with these series RC loads.
        for (filter, expected) in [
            ("L1 sw lx 10u\nRdcr lx out 10m\nC1 out 0 10u", 0.990418897),
            (
                "L1 sw lx 10u\nVp lx ly 0\nRdcr ly out 10m\nC1 out 0 10u",
                0.990418897,
            ),
            ("L1 sw lx 10u\nRdcr lx out 1\nC1 out 0 10u", 0.942586772),
            ("L1 sw out 10u\nResr out cx 5m\nC1 cx 0 10u", 0.990685253),
        ] {
            let circuit = crate::parse_netlist(&format!(
                "Vin in 0 12
                 Vctrl ctrl 0 0.5
                 Vramp ramp 0 pulse(1 0 5n 10n 970n 1p 1u)
                 Shi in sw ctrl ramp swm off
                 Slo sw 0 ramp ctrl swm on
                 .model swm sw(ron=0.02 roff=1meg vt=0 vh=0)
                 Rload out 0 6
                 {filter}
                 {loads}"
            ))?;
            let config = Config {
                method: Method::TrBdf2,
                initial_step: 5e-9,
                max_step: 5e-9,
                adaptive: false,
                ..Default::default()
            };
            let sim = Simulator::new(circuit, config, vec![], true)?;
            let cfg = Shooting {
                period: 1e-6,
                max_newton: 10,
                atol: 1e-9,
                rtol: 1e-7,
            };
            let orbit = PeriodicOrbit::shoot_events(&sim, cfg, None)?;
            for spectrum in [&orbit.multipliers, &orbit.refined_multipliers] {
                let radius = spectrum[0].abs();
                assert!((radius - expected).abs() < 1e-7, "{filter}: {radius}");
            }
        }
        Ok(())
    }

    #[test]
    fn stiff_sepic_event_pac_and_load_probe() -> Result<()> {
        let run = |workers| -> Result<_> {
            let output = "RL2 ya 0 0.05\nS2 y o gn 0 sw\nVprobe o p 0\nR1 p 0 5";
            let (sim, orbit) = converter(output, 5., workers)?;
            let mut rhs = vec![Complex64::default(); sim.x.len()];
            rhs[sim.circuit.branch("vin").unwrap().0].re = 1.;
            let out = sim.circuit.probe_node("o").unwrap();
            let pac = orbit.pac(13e3, &rhs, out, 0)?;
            // Same four-state reference in the frame rotating at 13 kHz.
            let expected = Complex64::new(-0.952152556, -1.510260337);
            assert!((pac.sideband - expected).abs() < 1e-6, "{:?}", pac.sideband);
            assert!(pac.error_estimate < 1e-6);
            // The series probe in the resistive load has no feedback path.
            let stb = orbit.pstb_with_workers(&[13e3, 26e3], "vprobe", workers)?;
            let mut bits = vec![pac.error_estimate.to_bits()];
            for z in [pac.sideband, pac.strobe] {
                bits.extend([z.re.to_bits(), z.im.to_bits()]);
            }
            for point in stb.points {
                let z = point.return_ratio;
                assert!(z.abs() < 1e-6, "{z:?}");
                bits.extend([z.re.to_bits(), z.im.to_bits()]);
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn closure_checks_each_component_before_taking_the_maximum() -> Result<()> {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(WARM.closure_error(&[0., 1.], &[-0., v]).is_err());
        }
        let loose = WarmStart { rtol: 2., ..WARM };
        assert!(loose.closure_error(&[f64::MAX], &[0.]).is_err());
        assert!(WARM.closure_error(&[f64::MAX], &[-f64::MAX]).is_err());
        assert_eq!(WARM.closure_error(&[-0.], &[0.])?.to_bits(), 0);
        Ok(())
    }

    #[test]
    fn only_an_explicit_endpoint_clock_can_land_on_the_strobe() -> Result<()> {
        for osdi_workers in [1, 20] {
            let mut b = CircuitBuilder::new();
            let v = b.node("v");
            b.resistor(v, GROUND, 1.);
            let config = Config {
                method: Method::BackwardEuler,
                initial_step: 1.,
                max_step: 1.,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
            sim.advance(1.)?;
            assert!(PeriodicOrbit::settle_clocked(
                &mut sim,
                WARM,
                &[1_f64.next_down()],
                |_, _| panic!("rounded clock fired")
            )
            .is_err());
            assert_eq!(sim.time, 1.);
            let mut ticks = Vec::new();
            let orbit = PeriodicOrbit::settle_clocked(&mut sim, WARM, &[1.], |i, s| {
                ticks.push((i, s.time));
                vec![]
            })?;
            assert_eq!(ticks, [(0, 2.)]);
            assert_eq!(orbit.closure_error.to_bits(), 0);
        }
        Ok(())
    }
}
