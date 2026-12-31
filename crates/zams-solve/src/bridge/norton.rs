use super::{AnalogSolverBridge, Publication};
use crate::{
    api::{AmsDriverHandle, AmsValue},
    error, Result, Simulator,
};
use crate::{circuit::NortonPort, Circuit, DenseStep, Node, NortonPortId, Quadratic};

mod triggers;
use triggers::Trace;

// Shared across all Norton ports observing one accepted interval.
pub(super) const MAX_DENSE_PUBLICATIONS: usize = 65_536;

/// Initial two-terminal drive on a Norton boundary port.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DcDrive {
    /// Source voltage (V) behind a positive series resistance (Ω).
    Thevenin { dc_v: f64, dc_r_ohm: f64 },
    /// Shunt conductance (S) and current injected into the node (A).
    Norton { dc_g: f64, dc_j: f64 },
}

impl AnalogSolverBridge {
    /// Register a port's initial drive on the built circuit before passing it to
    /// `Simulator::new` for the DC operating point. Bind the port to its slot
    /// after constructing the bridge. The drive stays active until replaced by
    /// a boundary update. Unregistered ports start released, with (g, j) = (0, 0).
    pub fn register_dc_drive(
        circuit: &mut Circuit,
        port: NortonPortId,
        drive: DcDrive,
    ) -> Result<()> {
        let (g, j) = match drive {
            DcDrive::Thevenin { dc_v, dc_r_ohm } => {
                if !dc_v.is_finite() || !dc_r_ohm.is_finite() || dc_r_ohm <= 0. {
                    return Err(error(
                        "Thevenin DC drive requires finite dc_v and finite dc_r_ohm > 0",
                    ));
                }
                (dc_r_ohm.recip(), dc_v / dc_r_ohm)
            }
            DcDrive::Norton { dc_g, dc_j } => (dc_g, dc_j),
        };
        let stamp = crate::circuit::canonical_norton_drive(g, j)?;
        if port.0 >= circuit.norton_drives.len() {
            return Err(error("unknown Norton port"));
        }
        std::sync::Arc::make_mut(&mut circuit.norton_drives)[port.0] =
            crate::NortonRamp::constant(stamp);
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NortonPublicationMode {
    /// Publish the initial bias and respond to every settle that edits this port.
    Bidirectional,
    /// Publish only when a deadband, level or slope crossing occurs.
    DriveOnly,
}

#[derive(Clone, Copy)]
pub(super) struct Binding {
    pub port: NortonPortId,
    pub part: u32,
    pub slot: u32,
    pub driver: AmsDriverHandle,
    pub mode: NortonPublicationMode,
}

impl Binding {
    // At a grounded linear storage row, KCL gives the instantaneous
    // voltage derivative even when the dense interpolant is only a chord.
    // Coupled plates rely on the dense fit alone, so a reversal smaller
    // than the restart tolerance can go undetected there.
    pub(super) fn rc_slope(self, sim: &Simulator) -> Option<(f64, f64)> {
        let port = &sim.circuit.norton_ports()[self.port.0];
        let rate = |node: Node| {
            if node == crate::GROUND {
                return Some((0., 0.));
            }
            let (cap, tau) = sim.circuit.startup_rc(node.0)?;
            let rate = sim.accepted_qdot()[node.0] / cap;
            // KCL can nearly cancel. Rounding the pad voltage still
            // perturbs the rate on the scale of |V| G / C = |V| / tau.
            Some((rate, rate.abs().max(sim.x[node.0].abs() / tau)))
        };
        let (pad, pad_scale) = rate(port.node)?;
        let (reference, ref_scale) = rate(port.ref_node)?;
        Some((pad - reference, pad_scale + ref_scale))
    }

    pub(super) fn needs_outgoing_step(self, sim: &Simulator) -> bool {
        let port = &sim.circuit.norton_ports()[self.port.0];
        // At equality the band records which side owns the endpoint. The
        // first strict value on the outgoing step may publish at this time.
        let state = &sim.norton[self.port.0];
        let band = state.band;
        let v = port.sense(&sim.x);
        let prev = state.v_pub;
        let width = port.delta_abs + port.delta_rel * prev.abs();
        port.slope.is_some()
            || (width.is_finite() && v != prev && (v == prev + width || v == prev - width))
            || (port.direction.accepts(true) && port.levels.get(band) == Some(&v))
            || (port.direction.accepts(false) && band > 0 && port.levels[band - 1] == v)
    }

    pub fn in_band(self, sim: &Simulator, v: f64) -> bool {
        let port = &sim.circuit.norton_ports()[self.port.0];
        let previous = sim.norton[self.port.0].v_pub;
        // Use the same rounded endpoints as the dense crossing search. Near
        // zero, subtracting the center can hide an already crossed boundary.
        let width = port.delta_abs + port.delta_rel * previous.abs();
        previous - width <= v && v <= previous + width
    }
    fn publication(self, sim: &Simulator, time: f64, v: f64, terminal: f64) -> Result<Publication> {
        let id = self.port.0;
        let drive = sim.circuit.norton_drives[id];
        let g_pub = sim.circuit.norton_ports()[id].g_pub;
        let v = AmsValue::canonical_f64(v);
        let current = AmsValue::canonical_f64(
            drive.terminal_current(time, AmsValue::canonical_f64(terminal)),
        );
        let j_pub = g_pub * v + current;
        if !j_pub.is_finite() {
            return Err(error("non-finite Norton publication"));
        }
        Ok(Publication {
            time,
            part: self.part,
            slot: self.slot,
            driver: self.driver,
            value: AmsValue::norton(g_pub, j_pub),
            norton_sample: Some((v, current)),
        })
    }

    pub fn publish(
        self,
        sim: &mut Simulator,
        time: f64,
        v: f64,
        terminal: f64,
    ) -> Result<Publication> {
        let event = self.publication(sim, time, v, terminal)?;
        let (v, current) = event.norton_sample.unwrap();
        let state = &mut sim.norton[self.port.0];
        state.v_pub = v;
        state.i_pub = current;
        Ok(event)
    }

    pub fn endpoint(
        self,
        sim: &mut Simulator,
        before: &[f64],
        force: bool,
        events: &mut Vec<Publication>,
        limit: usize,
    ) -> Result<()> {
        let port = &sim.circuit.norton_ports()[self.port.0];
        let terminal = port.terminal_voltage(&sim.x);
        let v = port.sense(&sim.x);
        let previous = port.sense(before);
        let explicit = port.has_triggers()
            && previous != v
            && port.jump(&mut sim.norton[self.port.0], previous, v);
        let deadband = force || !self.in_band(sim, v);
        if deadband || explicit {
            check_limit(events, limit)?;
            events.push(if deadband {
                self.publish(sim, sim.time, v, terminal)?
            } else {
                self.publication(sim, sim.time, v, terminal)?
            });
        }
        Ok(())
    }

    pub fn observe(
        self,
        sim: &mut Simulator,
        s: &DenseStep,
        before: &[f64],
        include: impl Fn(f64) -> Result<bool>,
        events: &mut Vec<Publication>,
        limit: usize,
    ) -> Result<()> {
        let port = &sim.circuit.norton_ports()[self.port.0];
        let trace = Trace::new(s, port.node, port.ref_node);
        let start = events.len();
        if port.has_triggers() {
            if !include(s.start)? {
                return Ok(());
            }
            let mut state = sim.norton[self.port.0];
            let first = trace.at(0.);
            let previous = port.sense(before);
            if first != previous && port.jump(&mut state, previous, first) {
                check_limit(events, limit)?;
                events.push(self.publication(
                    sim,
                    s.start,
                    first,
                    port.terminal_voltage(&s.first),
                )?);
            }
            port.triggers(
                &trace,
                &mut state,
                sim.circuit.is_corner(s.end),
                sim.config.rtol,
                &include,
                |u| {
                    check_limit(events, limit)?;
                    events.push(self.publication(
                        sim,
                        s.time_at(u),
                        trace.at(u),
                        port.dense_voltage(s, u),
                    )?);
                    Ok(())
                },
            )?;
            sim.norton[self.port.0] = state;
        }
        let explicit_end = events.len();
        self.observe_deadband(sim, &trace, include, events, limit)?;
        if explicit_end > start {
            events[start..].sort_by(|a, b| a.time.total_cmp(&b.time));
        }
        Ok(())
    }

    /// Consume every successive deadband on each monotone arc.
    fn observe_deadband(
        self,
        sim: &mut Simulator,
        trace: &Trace<'_>,
        include: impl Fn(f64) -> Result<bool>,
        events: &mut Vec<Publication>,
        limit: usize,
    ) -> Result<()> {
        let s = trace.step;
        let port = &sim.circuit.norton_ports()[self.port.0];
        let first = trace.at(0.);
        if !self.in_band(sim, first) && include(s.start)? {
            check_limit(events, limit)?;
            events.push(self.publish(sim, s.start, first, port.terminal_voltage(&s.first))?);
        }
        let poly = trace.poly;
        let mut left = 0.;
        for right in trace.arc_ends() {
            let end = trace.at(right);
            loop {
                let port = &sim.circuit.norton_ports()[self.port.0];
                let v = sim.norton[self.port.0].v_pub;
                let width = port.delta_abs + port.delta_rel * v.abs();
                let level = v + width.copysign(end - v);
                // At a corner or a tangent the following open arc decides.
                let outward = right == 1.
                    && end != v
                    && end == level
                    && (2. * poly.a + poly.b) * (end - v) > 0.
                    && !sim.circuit.is_corner(s.end);
                if self.in_band(sim, end) && !outward {
                    break;
                }
                if level == v {
                    return Err(error(
                        "Norton voltage tolerance cannot resolve a finite crossing interval",
                    ));
                }
                let root = trace.root(level, left, right)?;
                let time = s.time_at(root);
                if !include(time)? {
                    return Ok(());
                }
                let sampled = trace.at(root);
                if sampled == v {
                    return Err(error("Norton voltage crossing below numerical resolution"));
                }
                check_limit(events, limit)?;
                events.push(self.publish(sim, time, sampled, port.dense_voltage(s, root))?);
                left = root;
            }
            left = right;
        }
        Ok(())
    }
}

fn check_limit(events: &[Publication], limit: usize) -> Result<()> {
    if events.len() >= limit {
        return Err(error("dense Norton publication limit exceeded"));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::{api::*, *};

    #[test]
    fn issue_1534_settling_past_zero_starts_outside_the_deadband() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        b.resistor(pad, GROUND, 1.);
        let port = b.norton_port(pad, 1., 0.03, 0.)?;
        let mut sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        let binding = super::Binding {
            port,
            part: 0,
            slot: 0,
            driver: AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
            mode: NortonPublicationMode::DriveOnly,
        };
        for sign in [1., -1.] {
            sim.norton[port.0].v_pub = sign * 0.03;
            assert!(binding.in_band(&sim, 0.));
            let step = DenseStep {
                start: 0.,
                end: 1.,
                middle: 0.5,
                first: [-sign * 1e-19].into(),
                stage: vec![-sign * 3e-18],
                last: [-sign * 6e-18].into(),
                method: Method::Trapezoidal,
            };
            let mut events = vec![];
            binding.observe(&mut sim, &step, &step.first, |_| Ok(true), &mut events, 1)?;
            assert_eq!(events.len(), 1);
            assert_eq!(events[0].time, step.start);
            assert_eq!(events[0].norton_sample.unwrap().0, step.first[0]);
        }
        Ok(())
    }

    #[test]
    fn norton_root_preserves_the_exact_left_endpoint() -> Result<()> {
        let step = DenseStep {
            start: 1.,
            end: 2.,
            middle: 0.5,
            first: [1.].into(),
            stage: vec![1.25],
            last: [2.].into(),
            method: Method::Trapezoidal,
        };
        let trace = super::Trace::new(&step, Node(0), GROUND);
        assert_eq!(trace.root(1., 0., 1.)?.to_bits(), 0_f64.to_bits());
        Ok(())
    }

    #[test]
    fn floating_level_reports_sub_ulp_terminal_current() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("pad");
        let n = b.node("return");
        b.resistor(p, GROUND, 1.);
        b.resistor(n, GROUND, 1.);
        let port = b.norton_port_between(p, n, None, f64::MAX, 0.)?;
        b.set_norton_observer(port, n, vec![0.5], NortonDirection::Rise, None)?;
        let mut sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
        sim.set_norton_drive(port, 1., 0.)?;

        // At the crossing both absolute voltages round to base + 2 V.
        // Their paired differences at the knots are exactly 0, 1 and 2 V.
        let base = 2_f64.powi(52);
        let step = DenseStep {
            start: 0.,
            end: 1.,
            middle: 0.5,
            first: [base, base].into(),
            stage: vec![base + 5., base + 4.],
            last: [base + 10., base + 8.].into(),
            method: Method::Trapezoidal,
        };
        let mut stats = Conservation::default();
        sim.circuit.observe_conservation(&step, &mut stats);
        assert_eq!([stats.r_v, stats.r_i, stats.r_q, stats.r_e], [0.; 4]);

        let binding = super::Binding {
            port,
            part: 0,
            slot: 0,
            driver: AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
            mode: NortonPublicationMode::DriveOnly,
        };
        let mut events = vec![];
        binding.observe(&mut sim, &step, &step.first, |_| Ok(true), &mut events, 1)?;
        assert_eq!(events.len(), 1);
        assert_eq!(events[0].time, 0.25);
        assert_eq!(events[0].norton_sample, Some((0.5, 0.5)));
        Ok(())
    }

    #[test]
    fn level_only_stationary_landing_is_resolved_at_open_and_drain() -> Result<()> {
        stationary_landing(false)
    }

    #[test]
    fn deadband_only_stationary_landing_is_resolved_at_open_and_drain() -> Result<()> {
        stationary_landing(true)
    }

    fn stationary_landing(deadband: bool) -> Result<()> {
        use NortonDirection::{Fall, Rise};
        for (sign, crosses, direction) in [(1., true, Rise), (-1., true, Fall), (1., false, Rise)] {
            for drain in [false, true] {
                let mut c = CircuitBuilder::new();
                let pad = c.node("pad");
                c.resistor(pad, GROUND, 1.);
                c.smooth_current(GROUND, pad, move |t| {
                    let x = t - 1.;
                    let edge = if deadband { 1. } else { 0. };
                    if crosses {
                        (sign * (edge + x * x.abs()), sign * 2. * x.abs())
                    } else {
                        (edge - x * x, -2. * x)
                    }
                });
                let width = if deadband { 1. } else { f64::MAX };
                let port = c.norton_port(pad, 1., width, 0.)?;
                if !deadband {
                    c.set_norton_observer(port, GROUND, vec![0.], direction, None)?;
                }
                let cfg = Config {
                    method: Method::Trapezoidal,
                    initial_step: 1.,
                    max_step: 1.,
                    adaptive: false,
                    ..Config::default()
                };
                let mut b =
                    AnalogSolverBridge::new(Simulator::new(c.build()?, cfg, vec![], true)?, 1., 4)?;
                let driver = AmsDriverHandle {
                    net: AmsSignalId(0),
                    ordinal: 0,
                };
                b.bind_norton_port_with_mode(0, 0, port, driver, NortonPublicationMode::DriveOnly)?;
                let mut read = |tick| {
                    if drain {
                        b.drain_through(PhysTime::at(tick), &[0])
                    } else {
                        b.open(tick)
                    }
                };
                assert!(read(SvTick(0))?.is_empty());
                let batch = read(SvTick(1))?;
                assert_eq!(batch.len(), usize::from(crosses));
                if crosses {
                    assert_eq!(batch[0].at, PhysTime::at(SvTick(1)));
                }
                let next = read(SvTick(2))?;
                assert_eq!(next.len(), usize::from(deadband && crosses));
                if let Some(event) = next.first() {
                    assert_eq!(event.at, PhysTime::at(SvTick(2)));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn raw_negative_zero_is_normalized_in_stored_drives_and_replay() -> Result<()> {
        let mut c = CircuitBuilder::new();
        let n = c.node("port");
        c.resistor(n, GROUND, 1000.);
        let id = c.norton_port(n, None, 1., 0.)?;
        let mut sim = Simulator::new(c.build()?, Config::default(), vec![], true)?;
        sim.set_norton_drive(id, 1e-3, -0.)?;
        assert_eq!(sim.circuit.norton_drives[id.0].target.1.to_bits(), 0);
        let mut b = AnalogSolverBridge::new(sim, 1e-12, 4)?;
        let driver = AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        };
        b.bind_norton_port(0, 0, id, driver)?;
        b.open(SvTick(0))?;
        b.settle(
            PhysTime(0),
            1,
            &[BoundaryChange {
                slot: 0,
                value: AmsValue::Norton { g: -0., j: -1e-3 },
                strength: vec![],
                forced_bits: vec![],
            }],
        )?;
        let group = &b.groups[0];
        assert_eq!(group.sim.circuit.norton_drives[id.0].target.0.to_bits(), 0);
        let mut replay = group.sim.replay(&group.anchor.state)?;
        group.replay_drives(&mut replay, PhysTime(0))?;
        assert_eq!(replay.circuit.norton_drives[id.0].target.0.to_bits(), 0);
        Ok(())
    }
}
