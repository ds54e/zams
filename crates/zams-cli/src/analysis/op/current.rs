//! Non-branch Spectre saves. Bind the real stamped devices once per point.
//! Pin numbers here are zero-based, with positive current into the device.
use super::{raw, Circuit, DeviceIndex, DeviceSlot, LoadedDeck, Result};
use crate::devices::Extra;
use zams_solve::{AcPoint, Complex64, Node, Terminal, TerminalDevice, GROUND};

pub(super) enum Current {
    State(raw::BoundSignal),
    Source {
        name: String,
        ac: Complex64,
        sweep: Option<(usize, f64)>,
    },
    Controlled(String),
    Terminal(Terminal),
}

impl Current {
    fn source(key: &str, ac: Complex64) -> Self {
        Self::Source {
            name: key.to_owned(),
            ac,
            sweep: None,
        }
    }

    pub(super) fn bind_axes(&mut self, deck: &LoadedDeck, axes: [Option<&str>; 2]) {
        if let Self::Source { name, sweep, .. } = self {
            // The RHS override is per copy, fast axis first.
            *sweep = axes
                .iter()
                .position(|axis| axis.is_some_and(|s| s.eq_ignore_ascii_case(name)))
                .map(|index| (index, deck.current_multiplier(name).unwrap_or(1.)));
        }
    }

    fn bind(deck: &LoadedDeck, c: &Circuit, name: &str, pin: usize) -> Result<(f64, Self)> {
        let key = deck.element_name(name)?;
        let slot = DeviceIndex::get(deck, c, key);
        if let Some(DeviceSlot::Junction(device, _)) = slot {
            return Ok((1., Self::Terminal(Terminal { device, pin })));
        }
        let sign = match pin {
            0 => 1.,
            1 => -1.,
            _ => return Err(format!("unobservable pin {} of {name}", pin + 1).into()),
        };
        let current = if let Some(row) = c.branch(key) {
            Self::State(raw::BoundSignal(row, GROUND, raw::SampleLaw::Difference))
        } else if let Some(DeviceSlot::Element(i, None)) = slot {
            let e = &deck.elements()[i];
            match e.kind {
                'i' => Self::source(key, e.ac.unwrap_or_default()),
                'r' => Self::State(raw::bind_static(deck, c, &format!("@{name}[i]"))?),
                'c' => {
                    // Zero-farad cards may have been omitted during assembly.
                    if let Some(device) = c.capacitor_terminals(key) {
                        return Ok((1., Self::Terminal(Terminal { device, pin })));
                    }
                    if !e
                        .args
                        .first()
                        .is_some_and(|s| crate::expr::scalar(s).is_ok_and(|v| v == 0.))
                    {
                        return Err(format!("missing capacitor stamp for {name}").into());
                    }
                    Self::State(raw::BoundSignal(
                        GROUND,
                        GROUND,
                        raw::SampleLaw::Constant(0.),
                    ))
                }
                _ => return Err(format!("unobservable current of {name}").into()),
            }
        } else {
            deck.extra
                .iter()
                .find_map(|(e, _)| match e {
                    Extra::FileSource {
                        name,
                        ac,
                        voltage: false,
                        ..
                    } if name == key => Some(Self::source(key, *ac)),
                    Extra::Linear {
                        name,
                        voltage: false,
                        ..
                    } if name == key => Some(Self::Controlled(key.to_owned())),
                    _ => None,
                })
                .ok_or_else(|| format!("unobservable current of {name}"))?
        };
        Ok((sign, current))
    }

    pub(super) fn first(deck: &LoadedDeck, c: &Circuit, name: &str) -> Result<Vec<(f64, Self)>> {
        if let Some(pins) = deck.saves.port_currents.get(name) {
            return pins
                .iter()
                .map(|(child, pin)| {
                    Self::bind(deck, c, child, *pin).map_err(|e| {
                        format!("unsupported subcircuit terminal current {name}:1 at {child}: {e}")
                            .into()
                    })
                })
                .collect();
        }
        Ok(vec![Self::bind(deck, c, name, 0)?])
    }

    pub(super) fn sample(
        &self,
        c: &Circuit,
        x: &[f64],
        axes: &[f64],
        time: Option<f64>,
        incoming: bool,
    ) -> Result<f64> {
        Ok(match self {
            Self::State(signal) => signal.voltage(x),
            Self::Source { name, sweep, .. } => sweep
                .and_then(|(i, m)| axes.get(i).map(|value| value * m))
                .or_else(|| match time {
                    None => c.source_bias(name, 0., false),
                    Some(t) => {
                        // Select the solver's exact incoming knot, even after a ramp.
                        let left = incoming
                            .then(|| c.before_source_jump(t.next_down(), t))
                            .flatten();
                        left.as_ref().unwrap_or(c).source_bias(name, t, true)
                    }
                })
                .ok_or_else(|| format!("missing current source {name}"))?,
            Self::Controlled(name) => c
                .controlled_currents(x)
                .find_map(|(key, value)| (key == name).then_some(value))
                .ok_or_else(|| format!("missing controlled source {name}"))?,
            Self::Terminal(t) => match time {
                Some(t_s) => c.terminal_sample(*t, t_s, incoming)?,
                None if matches!(t.device, zams_solve::TerminalDevice::Capacitor(_)) => 0.,
                None => *c
                    .junction_bias_currents(t.device, x)?
                    .get(t.pin)
                    .ok_or("invalid junction pin")?,
            },
        })
    }
}

pub(crate) enum AcOutput {
    Signal(raw::BoundSignal),
    Sum {
        drive: Complex64,
        terms: Vec<(f64, raw::BoundSignal)>,
        caps: Vec<(Node, Node, f64)>,
    },
}

impl AcOutput {
    pub(crate) fn bind(
        deck: &LoadedDeck,
        c: &Circuit,
        label: &str,
        source: Option<&str>,
    ) -> Result<Self> {
        let Some((name, pin)) = deck.saves.terminal(label) else {
            return super::bind_ac_output(deck, c, label).map(Self::Signal);
        };
        let key = deck.element_name(name)?;
        if pin.is_some()
            || crate::probe_core::first_current(deck, c, key).is_some_and(|(kind, _)| kind != 'r')
        {
            let pin = pin.and_then(|p| p.strip_prefix('i')).unwrap_or("1");
            return Err(format!("unsupported device current {name}:{pin} in AC").into());
        }
        if c.branch(key).is_some() {
            return raw::bind_ac(deck, c, label).map(Self::Signal);
        }
        let mut drive = Complex64::default();
        let mut terms = Vec::new();
        let mut caps = Vec::new();
        for (sign, current) in Current::first(deck, c, name)? {
            match current {
                Current::State(signal) => terms.push((sign, signal)),
                Current::Source { name, ac, .. } => {
                    let phasor = source.map_or(ac, |selected| {
                        Complex64::new(f64::from(selected.eq_ignore_ascii_case(&name)), 0.)
                    });
                    drive += sign * phasor;
                }
                Current::Terminal(Terminal {
                    device: TerminalDevice::Capacitor(i),
                    pin,
                }) => {
                    let (p, n, cap) = c.fixed_capacitors()[i];
                    caps.push((p, n, if pin == 0 { cap } else { -cap }));
                }
                _ => {
                    let kind = if deck.saves.port_currents.contains_key(name) {
                        "subcircuit terminal"
                    } else {
                        "device"
                    };
                    return Err(format!("unsupported {kind} current {name}:1 in AC").into());
                }
            }
        }
        Ok(Self::Sum { drive, terms, caps })
    }

    pub(crate) fn pairs(&self) -> impl Iterator<Item = [Node; 2]> + '_ {
        let (single, terms, caps) = match self {
            Self::Signal(s) => (Some([s.0, s.1]), &[][..], &[][..]),
            Self::Sum { terms, caps, .. } => (None, terms.as_slice(), caps.as_slice()),
        };
        single
            .into_iter()
            .chain(terms.iter().map(|(_, s)| [s.0, s.1]))
            .chain(caps.iter().map(|&(p, n, _)| [p, n]))
    }

    pub(crate) fn sample(&self, point: &AcPoint) -> Complex64 {
        let read = |n| crate::probe_core::ac_value(point, n);
        match self {
            Self::Signal(signal) => signal.phasor(read),
            Self::Sum { drive, terms, caps } => {
                let mut total = *drive;
                for (sign, signal) in terms {
                    total += *sign * signal.phasor(read);
                }
                for &(p, n, cap) in caps {
                    let omega_c = std::f64::consts::TAU * point.frequency_hz * cap;
                    total += Complex64::new(0., omega_c) * (read(p) - read(n));
                }
                total
            }
        }
    }
}
