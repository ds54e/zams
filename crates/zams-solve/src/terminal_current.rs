//! Local physical pin rows. Never reconstruct a pin by subtracting other
//! contributions from a scattered node, even when the pin is grounded.
use super::*;

/// A device in assembly order. Bind a named MOS1 with Circuit::mos1_terminals.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum TerminalDevice {
    Mos1(usize),
    Bjt(usize),
    Jfet(usize),
    Diode(usize),
    Bsim4(usize),
    Osdi(usize),
    Capacitor(usize),
}

/// A physical terminal, positive into the device. Pin order is D/G/S/B,
/// C/B/E/substrate, D/G/S, anode/cathode, OSDI descriptor order, or P/N.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub struct Terminal {
    pub device: TerminalDevice,
    pub pin: usize,
}

impl Circuit {
    /// Index the actual stamped capacitor, including any inherited scaling.
    pub fn capacitor_terminals(&self, name: &str) -> Option<TerminalDevice> {
        self.core
            .sens_devices
            .iter()
            .find_map(|(key, device)| match device {
                sens::Device::Capacitor(i) if key.eq_ignore_ascii_case(name) => {
                    Some(TerminalDevice::Capacitor(*i))
                }
                _ => None,
            })
    }

    pub fn mos1_terminals(&self, name: &str) -> Option<TerminalDevice> {
        self.core
            .sens_devices
            .non_passives()
            .iter()
            .position(|(key, d)| {
                matches!(d, sens::Device::Mos1(..)) && key.eq_ignore_ascii_case(name)
            })
            .map(TerminalDevice::Mos1)
    }

    /// Bias and transient probes both use the physical KCL sign, including
    /// displacement current for P-channel devices.
    pub fn terminal_probe_sign(&self, device: TerminalDevice) -> Option<f64> {
        self.pin_count(device).map(|_| 1.)
    }

    pub(crate) fn pin_count(&self, device: TerminalDevice) -> Option<usize> {
        use TerminalDevice::*;
        let core = &self.core;
        match device {
            Mos1(i) => matches!(
                core.sens_devices.non_passives().get(i)?.1,
                sens::Device::Mos1(..)
            )
            .then_some(4),
            Bjt(i) => core.bjts.get(i).map(|_| 4),
            Jfet(i) => core.jfets.get(i).map(|_| 3),
            Diode(i) => core.diode_instances.get(i).map(|_| 2),
            Bsim4(i) => (i < self.bsim4_terminal_count()).then_some(4),
            Osdi(i) => self.osdi_pin_count(i),
            Capacitor(i) => core.capacitors.get(i).map(|_| 2),
        }
    }

    /// DC currents into a built-in diode, BJT or JFET in physical pin order.
    /// Use the same local residual as the transient probe without dQ/dt.
    pub fn junction_bias_currents(&self, device: TerminalDevice, x: &[f64]) -> Result<Vec<f64>> {
        if !matches!(
            device,
            TerminalDevice::Diode(_) | TerminalDevice::Bjt(_) | TerminalDevice::Jfet(_)
        ) || self.pin_count(device).is_none()
            || x.len() != self.core.init.len()
        {
            return Err(error("invalid junction bias or device"));
        }
        Ok(self
            .pin_stamp(device, x, 0., None)?
            .into_iter()
            .map(|row| row[0])
            .collect())
    }

    pub(crate) fn pin_stamp(
        &self,
        device: TerminalDevice,
        x: &[f64],
        time: f64,
        rates: Option<&[f64]>,
    ) -> Result<Vec<[f64; 3]>> {
        use TerminalDevice::*;
        let core = &self.core;
        let mut local = Vec::new();
        let mut stamp = LocalStamp::default();
        let row = |d: &dyn DeviceEval, stamp: &LocalStamp, p: usize| {
            let n = d.nodes().len();
            let rate = rates.map_or(0., |dx| {
                stamp.jq[p * n..(p + 1) * n].iter().zip(d.nodes()).fold(
                    stamp.dq_dt.get(p).copied().unwrap_or(0.),
                    |sum, (cap, &node)| sum + cap * voltage(dx, node),
                )
            });
            [stamp.f[p], stamp.q[p], rate]
        };
        let mut sample = |d: &dyn DeviceEval| {
            evaluate(d, time, x, EvalMode::SAMPLE, &mut local, &mut stamp);
        };
        let series = |index| {
            let (p, n, r) = core.resistors[index];
            core.resistor_branches
                .get(&index)
                .map_or_else(|| (voltage(x, p) - voltage(x, n)) / r, |row| x[row.0])
        };
        let pins = match device {
            Capacitor(i) => {
                let (p, n, cap) = core.capacitors[i];
                let charge = |state: &[f64]| cap * (voltage(state, p) - voltage(state, n));
                let q = charge(x);
                let rate = rates.map_or(0., charge);
                vec![[0., q, rate], [0., -q, -rate]]
            }
            Mos1(i) => {
                let sens::Device::Mos1(m, gate, parts) = &core.sens_devices.non_passives()[i].1
                else {
                    return Err(error("missing MOS1 terminal stamp"));
                };
                let mut pins = vec![[0.; 3]; 4];
                // Meyer rate unknowns already contribute to F. Overlaps
                // remain in Q on the channel, including reverse operation.
                let mut add = |d: &dyn DeviceEval, order: &[usize]| {
                    evaluate(d, time, x, EvalMode::SAMPLE, &mut local, &mut stamp);
                    for (j, &p) in order.iter().enumerate() {
                        for (dst, v) in pins[p].iter_mut().zip(row(d, &stamp, j)) {
                            *dst += v;
                        }
                    }
                };
                if let Some(gate) = gate {
                    add(core.devices[gate.index].0.as_ref(), &[0, 1, 2, 3]);
                }
                for j in 0..parts.junctions {
                    let p = if j < parts.drain_junctions { 0 } else { 2 };
                    let order = if m.kind == crate::MosType::Pmos {
                        [p, 3]
                    } else {
                        [3, p]
                    };
                    add(
                        core.devices[parts.channel - parts.junctions + j].0.as_ref(),
                        &order,
                    );
                }
                add(m.as_ref(), &[0, 1, 2, 3]);
                for j in parts.series.clone() {
                    let p = if core.resistors[j].1 == m.terminals[0] {
                        0
                    } else {
                        2
                    };
                    pins[p] = [series(j), 0., 0.];
                }
                pins
            }
            Bjt(i) => {
                let b = &core.bjts[i];
                sample(b.as_ref());
                // Netlist GMIN is stamped outside the intrinsic model.
                for (p, n) in [(1, 2), (1, 0), (b.substrate_terminal(), 3)] {
                    let leak = b.netlist_leakage * (local[p] - local[n]);
                    stamp.f[p] += leak;
                    stamp.f[n] -= leak;
                }
                b.external_pins().map(|p| row(b.as_ref(), &stamp, p)).into()
            }
            Jfet(i) => {
                let j = &core.jfets[i];
                sample(j.as_ref());
                j.external_pins().map(|p| row(j.as_ref(), &stamp, p)).into()
            }
            Diode(i) => {
                let (mut f, mut q, mut rate) = (0., 0., 0.);
                let dv = |p, n| rates.map_or(0., |dx| voltage(dx, p) - voltage(dx, n));
                match &core.diode_instances[i] {
                    DiodeInstance::Standard(d) => {
                        let d = &core.diodes[*d];
                        if let Some(r) = d.series_resistor {
                            f = series(r);
                        } else if d.area > 0. {
                            let (v, current, _) = d.operating_point(x);
                            f = current + core.diode_gmin * v;
                            q = d.gmin_cap * v;
                            rate = d.gmin_cap * dv(d.p, d.n);
                            if let Some(j) = d.charge_device {
                                sample(core.devices[j].0.as_ref());
                                q += stamp.q[0];
                                rate += row(core.devices[j].0.as_ref(), &stamp, 0)[2];
                            }
                        }
                    }
                    DiodeInstance::Foundry {
                        junctions,
                        gmin_caps,
                        ..
                    } => {
                        for (j, cap) in junctions.clone().zip(gmin_caps) {
                            let d = core.devices[j].0.as_ref();
                            let v = voltage(x, d.nodes()[0]) - voltage(x, d.nodes()[1]);
                            evaluate(d, time, x, EvalMode::SAMPLE, &mut local, &mut stamp);
                            f += stamp.f[0] + core.diode_gmin * v;
                            q += stamp.q[0] + cap * v;
                            rate += row(d, &stamp, 0)[2] + cap * dv(d.nodes()[0], d.nodes()[1]);
                        }
                    }
                }
                vec![[f, q, rate], [-f, -q, -rate]]
            }
            Bsim4(i) => self.bsim4_pin_stamp(i, x, rates)?,
            Osdi(i) => {
                self.with_osdi_bias(i, x, |arena, v| arena.terminal_residuals(v, time, rates))?
            }
        };
        if pins.iter().flatten().any(|v| !v.is_finite()) {
            return Err(error("non-finite transient terminal stamp"));
        }
        Ok(pins)
    }
}
