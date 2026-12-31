//! Accepted terminal rows follow the same stencil as the integrated KCL rows.
//! The table is absent until a consumer binds a terminal. Trial stages never
//! mutate it, and snapshots share the last complete table.
use super::*;
use crate::Terminal;

#[derive(Clone, Debug)]
pub(crate) struct TerminalHistory {
    pub(super) start: f64,
    pub(super) middle: f64,
    pub(super) end: f64,
    pub(super) pins: Vec<PinState>,
}

#[derive(Clone, Debug)]
pub(super) struct PinState {
    pub(super) terminal: Terminal,
    pub(super) previous_q: f64,
    pub(super) q: f64,
    pub(super) rate: f64,
    // Preserve incoming and settled endpoints separately across a jump.
    pub(super) current: [f64; 3],
    pub(super) settled: f64,
}

impl TerminalHistory {
    pub(crate) fn retained_bytes(&self) -> Option<usize> {
        self.pins
            .capacity()
            .checked_mul(std::mem::size_of::<PinState>())?
            .checked_add(std::mem::size_of::<Self>() + std::mem::size_of::<[usize; 2]>())
    }
}

impl Circuit {
    // An ordinary step can reuse the accepted rate. A projection must
    // supply its own right limit, even when the state itself is continuous.
    pub(super) fn check_terminal_rates(&self, rates: Option<&[f64]>) -> Result<()> {
        if self.terminal_history.is_some() && rates.is_none() {
            return Err(error(
                "missing projected rates for tracked terminal currents",
            ));
        }
        Ok(())
    }

    pub(crate) fn project_terminal_history(
        &mut self,
        time: f64,
        x: &[f64],
        rates: Option<&[f64]>,
    ) -> Result<()> {
        self.check_terminal_rates(rates)?;
        if let Some(history) = &self.terminal_history {
            let keys = history.pins.iter().map(|p| p.terminal).collect::<Vec<_>>();
            self.terminal_history = Some(Arc::new(TerminalHistory::initial(
                self, x, &keys, time, rates,
            )?));
        }
        Ok(())
    }

    /// Current into a tracked terminal at an accepted endpoint or within
    /// the last accepted dense step. At a jump, select the outgoing limit.
    pub fn terminal_current(&self, terminal: Terminal, time: f64) -> Result<f64> {
        self.terminal_sample(terminal, time, false)
    }

    pub fn terminal_sample(&self, terminal: Terminal, time: f64, incoming: bool) -> Result<f64> {
        let missing = || error("terminal current history unavailable");
        let h = self.terminal_history.as_ref().ok_or_else(missing)?;
        let i = h
            .pins
            .binary_search_by_key(&terminal, |p| p.terminal)
            .map_err(|_| missing())?;
        let pin = &h.pins[i];
        let [first, stage, last] = pin.current;
        if time == h.end {
            return Ok(if incoming { last } else { pin.settled });
        }
        if !(h.start..h.end).contains(&time) {
            return Err(missing());
        }
        let u = (time - h.start) / (h.end - h.start);
        Ok(if u == 0. {
            first
        } else if u == h.middle {
            stage
        } else {
            Quadratic::through(first, stage, last, h.middle).at(u)
        })
    }
}

impl Simulator {
    /// Bind before stepping. A restart can select a subset of saved pins,
    /// but cannot fabricate missing multistep samples at a nonzero time.
    pub fn track_terminal_currents(&mut self, terminals: &[Terminal]) -> Result<()> {
        let mut keys = terminals.to_vec();
        keys.sort_unstable();
        keys.dedup();
        let history = if keys.is_empty() {
            None
        } else if self.time == 0. {
            Some(Arc::new(TerminalHistory::initial(
                &self.circuit,
                &self.x,
                &keys,
                self.time,
                None,
            )?))
        } else {
            let Some(saved) = &self.circuit.terminal_history else {
                return Err(error("checkpoint lacks terminal current history"));
            };
            let mut selected = (**saved).clone();
            selected
                .pins
                .retain(|p| keys.binary_search(&p.terminal).is_ok());
            if selected.pins.len() != keys.len() {
                return Err(error("checkpoint lacks requested terminal current history"));
            }
            Some(Arc::new(selected))
        };
        self.accepted.circuit.terminal_history.clone_from(&history);
        self.circuit.terminal_history = history;
        Ok(())
    }

    pub fn terminal_current(&self, terminal: Terminal) -> Result<f64> {
        self.circuit.terminal_current(terminal, self.time)
    }
}

impl TerminalHistory {
    pub(super) fn same_pins(&self, other: &Self) -> bool {
        self.pins
            .iter()
            .map(|p| p.terminal)
            .eq(other.pins.iter().map(|p| p.terminal))
    }

    fn initial(
        c: &Circuit,
        x: &[f64],
        keys: &[Terminal],
        time: f64,
        rates: Option<&[f64]>,
    ) -> Result<Self> {
        let mut pins = Vec::with_capacity(keys.len());
        for group in keys.chunk_by(|a, b| a.device == b.device) {
            let device = group[0].device;
            if c.pin_count(device).is_none() {
                return Err(error("unknown terminal device"));
            }
            let rows = c.pin_stamp(device, x, time, rates)?;
            for &terminal in group {
                let &[f, q, rate] = rows
                    .get(terminal.pin)
                    .ok_or_else(|| error("unknown device pin"))?;
                pins.push(PinState {
                    terminal,
                    previous_q: q,
                    q,
                    rate,
                    current: [f + rate; 3],
                    settled: f + rate,
                });
            }
        }
        Ok(Self {
            start: time,
            end: time,
            middle: 0.5,
            pins,
        })
    }

    pub(super) fn advance(
        &self,
        sim: &Simulator,
        step: &DenseStep,
        rates: Option<&[f64]>,
        post: Option<&Accepted>,
    ) -> Result<Self> {
        // The event circuit starts as a clone of the incoming circuit.
        // Only a completed projection may replace the integrated endpoint.
        let outgoing = if let Some(post) = post {
            let history = post
                .circuit
                .terminal_history
                .as_deref()
                .filter(|h| h.end == step.end && self.same_pins(h))
                .ok_or_else(|| error("missing or stale terminal history after event"))?;
            Some(history)
        } else {
            None
        };
        let h = step.end - step.start;
        let method = step.method;
        let previous_h = sim
            .controller
            .previous
            .as_ref()
            .map(|old| step.start - old.time);
        let stage_solved = matches!(method, Method::TrBdf2 | Method::Trapezoidal)
            || (method == Method::BackwardEuler && !sim.linear_midpoint(step));
        let c = &sim.circuit;
        let startup = c
            .meyer_seed
            .as_deref()
            .filter(|_| step.start == 0.)
            .map(|seed| c.meyer_start(seed));
        let law = startup.as_ref().unwrap_or(c);
        let mut pins = Vec::with_capacity(self.pins.len());
        for group in self
            .pins
            .chunk_by(|a, b| a.terminal.device == b.terminal.device)
        {
            let device = group[0].terminal.device;
            let end = law.pin_stamp(device, &step.last, step.end, None)?;
            let projected = rates
                .map(|dx| c.pin_stamp(device, &step.first, step.start, Some(dx)))
                .transpose()?;
            let stage = stage_solved
                .then(|| law.pin_stamp(device, &step.stage, step.time_at(step.middle), None))
                .transpose()?;
            for old in group {
                let terminal = old.terminal;
                let i = terminal.pin;
                let [f, q, _] = end[i];
                let (first, start_rate) =
                    projected.as_ref().map_or((old.settled, old.rate), |rows| {
                        let [f, _, rate] = rows[i];
                        (f + rate, rate)
                    });
                let rate = match method {
                    Method::BackwardEuler => (1. / h) * q - old.q / h,
                    Method::Trapezoidal | Method::SpiceTrap => {
                        let k = 2. / h;
                        k * q - (k * old.q + start_rate)
                    }
                    Method::TrBdf2 => {
                        let k = 2. / (GAMMA * h);
                        let w = 1. / (GAMMA * (2. - GAMMA));
                        let qm = stage.as_ref().unwrap()[i][1];
                        k * q - k * (old.q + w * (qm - old.q))
                    }
                    Method::Gear2 => {
                        let (k, back) = gear_coefficients(
                            h,
                            previous_h.ok_or_else(|| error("missing Gear interval"))?,
                        );
                        k * q - (k * old.q + back * (old.q - old.previous_q))
                    }
                };
                let last = f + rate;
                let mid = if let Some(stage) = &stage {
                    let [fm, qm, _] = stage[i];
                    let k = 2. / (h * step.middle);
                    if method == Method::BackwardEuler {
                        fm + ((2. / h) * qm - 2. * old.q / h)
                    } else {
                        fm + (k * qm - (k * old.q + start_rate))
                    }
                } else {
                    // Single-stage methods use the branch-current chord or
                    // the same variable-step quadratic as dense state output.
                    let chord = 0.5 * (first + last);
                    if let Some(dt) = previous_h.filter(|_| {
                        !sim.linear_midpoint(step)
                            && !(sim.config.adaptive && sim.controller.charge_history.len() == 1)
                    }) {
                        let delta = last - first;
                        let prior = first - old.current[0];
                        let correction = 0.25 * h * (h / (h + dt)) * (delta / h - prior / dt);
                        let limit = 0.25 * delta.abs();
                        chord
                            - if (method == Method::Gear2 && sim.config.method == Method::SpiceTrap)
                                || (!opposite_signs(delta, prior)
                                    && sim.config.adaptive
                                    && c.autonomous_after(step.start))
                            {
                                correction.clamp(-limit, limit)
                            } else {
                                correction
                            }
                    } else {
                        chord
                    }
                };
                let [settled, q, rate] = if let Some(history) = outgoing {
                    let right = &history.pins[pins.len()];
                    [right.settled, right.q, right.rate]
                } else {
                    [last, q, rate]
                };
                if ![last, mid, settled].iter().all(|v| v.is_finite()) {
                    return Err(error("non-finite transient terminal current"));
                }
                pins.push(PinState {
                    terminal,
                    previous_q: old.q,
                    q,
                    rate,
                    current: [first, mid, last],
                    settled,
                });
            }
        }
        Ok(Self {
            start: step.start,
            middle: step.middle,
            end: step.end,
            pins,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Source, TerminalDevice, GROUND};

    const METHODS: [Method; 5] = [
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::TrBdf2,
        Method::Gear2,
    ];
    const EDGE: &str = "* separate pin ammeters
Vd d 0 1.2
Vg g 0 PWL(0 0 40p 1.2)
Vs s 0 0
Vb b 0 0
M1 d g s b nm w=10u l=1u
.model nm nmos level=1 vto=0.4 kp=100u tox=10n cgso=1n cgdo=1n cbd=12f cbs=8f
Vc c 0 1.1
Vbase base 0 PWL(0 0 40p 0.62)
Ve e 0 0
Vsub sub 0 0
Q1 c base e sub np
.model np npn is=1e-16 bf=100 cje=20f cjc=12f cjs=1f tf=5p
Vjd jd 0 0.7
Vjg jg 0 PWL(0 -1.5 40p -0.2)
Vjs js 0 0
J1 jd jg js nj
.model nj njf beta=20u vto=-1 cgs=40f cgd=10f
Va a 0 PWL(0 0 40p 0.5)
Vk k 0 0
D1 a k dd
.model dd d is=1e-16 cjo=30f tt=8p
.end";

    fn edge(method: Method, workers: usize) -> Result<(Simulator, Vec<(Terminal, Node)>)> {
        let c = crate::parse_spice_str(EDGE, None)?
            .builtin_builder()?
            .build()?;
        let mut probes = vec![];
        for (device, names) in [
            (
                c.mos1_terminals("m1").unwrap(),
                &["vd", "vg", "vs", "vb"][..],
            ),
            (TerminalDevice::Bjt(0), &["vc", "vbase", "ve", "vsub"]),
            (TerminalDevice::Jfet(0), &["vjd", "vjg", "vjs"]),
            (TerminalDevice::Diode(0), &["va", "vk"]),
        ] {
            for (pin, name) in names.iter().enumerate() {
                probes.push((Terminal { device, pin }, c.branch(name).unwrap()));
            }
        }
        let config = Config {
            method,
            osdi_workers: workers,
            initial_step: 4e-12,
            max_step: 4e-12,
            adaptive: false,
            ..Default::default()
        };
        Ok((Simulator::new(c, config, vec![], true)?, probes))
    }

    fn check_pins(sim: &Simulator, probes: &[(Terminal, Node)]) -> Result<Vec<u64>> {
        let mut bits = vec![];
        for group in probes.chunk_by(|a, b| a.0.device == b.0.device) {
            let mut sum = 0.;
            for &(pin, row) in group {
                let current = sim.terminal_current(pin)?;
                let defect = current + sim.x[row.0];
                assert!(
                    defect.abs() <= 1e-12,
                    "{pin:?} {:?} t={} defect={defect:e} i={current:e}",
                    sim.config.method,
                    sim.time
                );
                sum += current;
                bits.push(current.to_bits());
            }
            assert!(sum.abs() <= 1e-12, "{:?} sum={sum:e}", group[0].0.device);
        }
        Ok(bits)
    }

    #[test]
    fn switch_event_preserves_both_ammeter_limits_and_outgoing_history() -> Result<()> {
        for method in METHODS {
            let c = crate::parse_netlist(
                "Vdrive in 0 PWL(0 0 40p -0.5)
Vgate g 0 PWL(0 0 30p 1)
S1 in out g 0 sm
.model sm sw(ron=1k roff=10k vt=0.5 vh=0)
Vmeter a out 0
D1 a 0 dd
.model dd d is=1e-16 cjo=30f",
            )?;
            let meter = c.branch("vmeter").unwrap();
            let pin = Terminal {
                device: TerminalDevice::Diode(0),
                pin: 0,
            };
            let config = Config {
                method,
                initial_step: 2e-12,
                max_step: 2e-12,
                adaptive: false,
                ..Default::default()
            };
            let mut plain = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
            let mut sim = Simulator::new(c, config, vec![], true)?;
            sim.track_terminal_currents(&[pin])?;
            let mut switched = false;
            let mut resumed = false;
            while sim.time < 28e-12 {
                let (step, _) = sim.step(28e-12)?;
                plain.step(28e-12)?;
                assert_eq!(sim.trajectory_hash, plain.trajectory_hash, "{method:?}");
                let current = sim.terminal_current(pin)?;
                let defect = current + sim.x[meter.0];
                assert!(
                    defect.abs() <= 1e-12,
                    "{method:?} t={} {defect:e}",
                    sim.time
                );
                if switched {
                    resumed |= step.method == method;
                } else if sim.circuit.switches[0].on {
                    let incoming = sim.circuit.terminal_sample(pin, step.end, true)?;
                    assert!((incoming + step.last[meter.0]).abs() <= 1e-12);
                    assert!((incoming - current).abs() > 1e-6);
                    switched = true;
                }
            }
            assert!(switched && resumed, "{method:?}");
        }
        Ok(())
    }

    #[test]
    fn incomplete_terminal_projections_are_rejected() -> Result<()> {
        let (mut sim, probes) = edge(Method::Trapezoidal, 1)?;
        sim.track_terminal_currents(&[probes[0].0])?;
        let before = sim.accepted.clone();
        let history = before.circuit.terminal_history.as_ref().unwrap();
        let (step, _) = sim.step(2e-12)?;
        assert!(history.advance(&sim, &step, None, Some(&before)).is_err());
        assert!(sim
            .circuit
            .project_terminal_history(sim.time, &sim.x, None)
            .is_err());
        Ok(())
    }

    #[test]
    fn prefix_key_and_restore_require_the_tracked_pins() -> Result<()> {
        use crate::incremental_cache::{PrefixCacheKey, PrefixInputs};

        let (mut sim, probes) = edge(Method::TrBdf2, 1)?;
        let time = 12e-12;
        let key = |sim: &Simulator| PrefixCacheKey::compute(sim, time, &PrefixInputs::default());
        let legacy = key(&sim)?;
        let drain = probes[0].0;
        let gate = probes[1].0;
        sim.track_terminal_currents(&[drain])?;
        let tracked = key(&sim)?;
        assert_ne!(tracked, legacy);
        sim.advance(time)?;
        assert_eq!(key(&sim)?, tracked);
        let mut bytes = vec![];
        sim.save_analog(&mut bytes)?;

        let (mut dest, _) = edge(Method::TrBdf2, 1)?;
        dest.track_terminal_currents(&[gate])?;
        assert_ne!(key(&dest)?, tracked);
        assert!(dest.restart_verified_prefix(&bytes).is_err());
        assert_eq!(dest.time, 0.);
        dest.terminal_current(gate)?;
        dest.track_terminal_currents(&[drain])?;
        dest.restart_verified_prefix(&bytes)?;
        assert_eq!(
            dest.terminal_current(drain)?.to_bits(),
            sim.terminal_current(drain)?.to_bits()
        );
        sim.track_terminal_currents(&[])?;
        bytes.clear();
        sim.save_analog(&mut bytes)?;
        assert!(dest.restart_verified_prefix(&bytes).is_err());
        dest.terminal_current(drain)?;
        Ok(())
    }

    #[test]
    fn switching_pins_match_ammeters_and_restart_on_variable_steps() -> Result<()> {
        for method in METHODS {
            let (mut live, probes) = edge(method, 1)?;
            let (mut plain, _) = edge(method, 1)?;
            let keys: Vec<_> = probes.iter().map(|p| p.0).collect();
            live.track_terminal_currents(&keys)?;
            for t in [2., 5., 8., 12., 15.] {
                live.step(t * 1e-12)?;
                plain.step(t * 1e-12)?;
                check_pins(&live, &probes)?;
                assert_eq!(live.trajectory_hash, plain.trajectory_hash);
            }
            assert!(live.terminal_current(keys[1])?.abs() > 1e-6);
            let mut original = vec![];
            plain.save_analog(&mut original)?;
            assert!(!original.windows(8).any(|s| s == b"PROBQDT1"));
            let mut image = vec![];
            live.save_analog(&mut image)?;
            let pos = image.windows(8).position(|s| s == b"PROBQDT1").unwrap();
            assert_eq!(original[..pos], image[..pos]);
            // v0.70 consumes this word as context length and checks the
            // remaining span before passing a slice to the context decoder.
            let mut legacy = crate::disk_io::Decoder(&image[pos..image.len() - 8]);
            assert!(!legacy.size().is_ok_and(|n| n <= legacy.0.len()));
            let (mut disk, _) = Simulator::from_analog_checkpoint(
                plain.circuit.worker_clone()?,
                plain.config.clone(),
                true,
                &image[..],
            )?;
            let mark = live.snapshot()?;
            let cp = live.checkpoint(&[])?;
            let mut portable = plain.worker_clone(&cp)?;
            let replay = |sim: &mut Simulator| -> Result<_> {
                let mut trace = check_pins(sim, &probes)?;
                for t in [19., 22., 24., 27., 31., 34., 38., 40.] {
                    sim.step(t * 1e-12)?;
                    trace.extend(check_pins(sim, &probes)?);
                }
                Ok(trace)
            };
            let reference = replay(&mut live)?;
            assert_eq!(reference, replay(&mut disk)?);
            assert_eq!(reference, replay(&mut portable)?);
            live.restore(&mark)?;
            assert_eq!(reference, replay(&mut live)?);
            for workers in [4, 8] {
                let (mut parallel, _) = edge(method, workers)?;
                parallel.track_terminal_currents(&keys)?;
                for t in [2., 5., 8., 12., 15.] {
                    parallel.step(t * 1e-12)?;
                }
                assert_eq!(reference, replay(&mut parallel)?);
            }
        }
        Ok(())
    }

    #[test]
    fn waveform_plan_tracks_only_selected_physical_pins() -> Result<()> {
        let (mut sim, _) = edge(Method::TrBdf2, 1)?;
        let c = sim.circuit.clone();
        let mut plan = c.waveform_probes();
        plan.mos1_current(0, 1)?;
        plan.branch_current("vg")?;
        plan.mos1_current(0, 1)?;
        let mut live = plan.into_transient(&mut sim)?;
        sim.advance(20e-12)?;
        assert_eq!(sim.circuit.terminal_history.as_ref().unwrap().pins.len(), 1);
        let mut values = [f64::NAN; 3];
        live.sample(&sim, &mut values)?;
        assert_eq!(values[0].to_bits(), values[2].to_bits());
        assert!(values[0].abs() > 1e-6 && (values[0] + values[1]).abs() <= 1e-12);
        Ok(())
    }

    #[test]
    fn malformed_terminal_history_is_rejected_atomically() -> Result<()> {
        let (mut sim, probes) = edge(Method::Gear2, 1)?;
        sim.track_terminal_currents(&[probes[0].0, probes[1].0])?;
        sim.advance(12e-12)?;
        let mut valid = Vec::new();
        sim.save_analog(&mut valid)?;
        let tag = valid.windows(8).position(|s| s == b"PROBQDT1").unwrap();
        // Recompute the outer checksum to exercise the extension decoder.
        for (offset, word) in [
            (0, *b"PROBQDT2"),
            (8, u64::MAX.to_le_bytes()),  // payload length
            (32, u64::MAX.to_le_bytes()), // record count
            (40, 6u64.to_le_bytes()),     // unknown device type
            (48, u64::MAX.to_le_bytes()), // invalid index
            (56, 4u64.to_le_bytes()),     // invalid pin
            (64, f64::NAN.to_le_bytes()),
            (56 + 80, 0u64.to_le_bytes()), // duplicate terminal
        ] {
            let mut bad = valid.clone();
            bad[tag + offset..tag + offset + 8].copy_from_slice(&word);
            let end = bad.len() - 8;
            let checksum = fnv1a(FNV_OFFSET, &bad[..end]);
            bad[end..].copy_from_slice(&checksum.to_le_bytes());
            assert!(sim.restart_analog(&bad[..]).is_err());
            let mut after = Vec::new();
            sim.save_analog(&mut after)?;
            assert_eq!(after, valid);
        }
        Ok(())
    }

    #[test]
    fn osdi_grounded_pin_history_excludes_rejected_cubic_charge() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("time_charge")?;
        let p = b.node("p");
        let meter = b.voltage(p, GROUND, Source::Dc(0.));
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                method: Method::SpiceTrap,
                initial_step: 1.,
                max_step: 1.,
                rtol: 1e-5,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let pins = [0, 1].map(|pin| Terminal {
            device: TerminalDevice::Osdi(0),
            pin,
        });
        sim.track_terminal_currents(&pins)?;
        sim.advance(2.)?;
        let mark = sim.snapshot()?;
        let run = |sim: &mut Simulator| -> Result<_> {
            let s = sim.step(3.)?.0;
            assert!(s.end < 3. && sim.stats.rejection_reasons.lte > 0);
            let current = sim.terminal_current(pins[0])?;
            assert!(current > 0. && (current + sim.x[meter.0]).abs() < 1e-12);
            assert_eq!(current, -sim.terminal_current(pins[1])?);
            Ok((s.end.to_bits(), current.to_bits()))
        };
        let expected = run(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(expected, run(&mut sim)?);
        Ok(())
    }
}
