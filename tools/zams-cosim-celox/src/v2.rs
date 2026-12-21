//! Host-scheduled V2. The core handles all framing and capability checks.
//! Bindings map a single wire value to one or two elaborated Celox signals.
use super::Celox;
use celox::{BigUint, SimBackend};
use std::io;
use zams_cosim_runner_core::{
    BridgeV2, DigitalBackend, Direction, FrameV2, LogicVector, NortonNet, Port, PortValue,
    ProtocolCapabilities, Result,
};

const OFFER: ProtocolCapabilities = ProtocolCapabilities {
    four_state: true,
    real_ports: true,
    norton_net: true,
    checkpoint: false,
};

pub trait Backend: DigitalBackend {
    fn run_v2(&mut self, inputs: &[String], outputs: &[String]) -> Result<()>;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Binding {
    Logic(usize),
    Real(usize),
    Norton { g: usize, i: usize },
}

fn bindings(
    ports: &[Port],
    real: &[bool],
    direction: Direction,
    specs: &[String],
) -> Result<Vec<Binding>> {
    if specs.is_empty() {
        return Ok(ports
            .iter()
            .enumerate()
            .filter(|(_, port)| port.direction == direction)
            .map(|(pin, _)| {
                if real[pin] {
                    Binding::Real(pin)
                } else {
                    Binding::Logic(pin)
                }
            })
            .collect());
    }

    let mut used = vec![false; ports.len()];
    let mut lookup = |name: &str, width: u32| -> Result<usize> {
        let pin = ports
            .iter()
            .position(|p| p.name == name && p.direction == direction)
            .ok_or_else(|| format!("unknown {direction:?} port {name}"))?;
        if std::mem::replace(&mut used[pin], true) {
            return Err(format!("duplicate binding for {name}").into());
        }
        if ports[pin].width != width {
            return Err(format!(
                "width mismatch for {name}: expected {} bits",
                ports[pin].width
            )
            .into());
        }
        Ok(pin)
    };
    let mut result = Vec::new();
    for spec in specs {
        let (name, kind) = spec
            .split_once(':')
            .ok_or("expected PORT:WIDTH, PORT:real or G,I:norton_net")?;
        result.push(match kind {
            "real" => Binding::Real(lookup(name, 64)?),
            "norton_net" => {
                let (g, i) = name.split_once(',').ok_or("expected G,I:norton_net")?;
                Binding::Norton {
                    g: lookup(g, 64)?,
                    i: lookup(i, 64)?,
                }
            }
            _ => {
                let pin = lookup(name, kind.parse()?)?;
                if real[pin] {
                    return Err(format!("expected real binding for {name}").into());
                }
                Binding::Logic(pin)
            }
        });
    }
    if direction == Direction::Input {
        for (pin, port) in ports.iter().enumerate() {
            if port.direction == direction && !used[pin] {
                return Err(format!("missing a2d binding for {}", port.name).into());
            }
        }
    }
    Ok(result)
}

type Planes = (BigUint, BigUint);

fn unpack(words: &[u64]) -> BigUint {
    let digits = words
        .iter()
        .flat_map(|&word| [word as u32, (word >> 32) as u32]);
    BigUint::new(digits.collect())
}

fn pack(width: u32, (value, mask): Planes) -> Result<LogicVector> {
    let plane = |v: BigUint| {
        let mut words = v.to_u64_digits();
        // BigUint omits leading zero words. Leave any extra words intact
        // so LogicVector rejects an out-of-range value instead of truncating.
        let count = width.div_ceil(64) as usize;
        if words.len() < count {
            words.resize(count, 0);
        }
        words
    };
    LogicVector::new(width, plane(value), plane(mask))
}

impl<B: SimBackend> Celox<B> {
    fn sense(&self, inputs: &[Binding], values: &[PortValue], levels: &mut [Planes]) -> Result<()> {
        if values.len() != inputs.len() {
            return Err(
                format!("expected {} V2 inputs, got {}", inputs.len(), values.len()).into(),
            );
        }
        let real = |value: f64| (value.to_bits().into(), BigUint::default());
        for (binding, value) in inputs.iter().zip(values) {
            match (*binding, value) {
                (Binding::Logic(pin), PortValue::Logic(bits)) => {
                    let port = &self.ports[pin];
                    if bits.width() != port.width {
                        return Err(format!(
                            "width mismatch for {}: expected {} bits",
                            port.name, port.width
                        )
                        .into());
                    }
                    let (a, b) = bits.planes();
                    if b.iter().any(|&word| word != 0)
                        && (!self.signals[pin].is_4state
                            || self.triggers.iter().any(|t| t.pin == pin))
                    {
                        return Err(
                            format!("X/Z on two-state or trigger input {}", port.name).into()
                        );
                    }
                    levels[pin] = (unpack(a), unpack(b));
                }
                (Binding::Real(pin), PortValue::Real(x)) => levels[pin] = real(*x),
                (Binding::Norton { g, i }, PortValue::Norton(net)) => {
                    levels[g] = real(net.g_eq);
                    levels[i] = real(net.i_eq);
                }
                _ => return Err(format!("unexpected V2 value type for {binding:?}").into()),
            }
        }
        Ok(())
    }

    fn drive(&self, binding: &Binding) -> Result<PortValue> {
        let read = |pin: usize| self.sim.backend_ref().get_four_state(self.signals[pin]);
        let real = |pin: usize| -> Result<f64> {
            let (bits, mask) = read(pin);
            if mask.bits() != 0 {
                return Err(format!("X/Z on binary64 output {}", self.ports[pin].name).into());
            }
            Ok(f64::from_bits(u64::try_from(bits)?))
        };
        Ok(match *binding {
            Binding::Logic(pin) => PortValue::Logic(pack(self.ports[pin].width, read(pin))?),
            Binding::Real(pin) => PortValue::Real(real(pin)?),
            Binding::Norton { g, i } => PortValue::Norton(NortonNet {
                g_eq: real(g)?,
                i_eq: real(i)?,
            }),
        })
    }

    fn settle_v2(&mut self, levels: &[Planes], guard: bool) -> Result<()> {
        self.settle_with(guard, |sim, signal, pin| {
            let (a, b) = &levels[pin];
            sim.set_four_state(signal, a.clone(), b.clone());
        })
    }
}

impl<B: SimBackend> Backend for Celox<B> {
    fn run_v2(&mut self, inputs: &[String], outputs: &[String]) -> Result<()> {
        let inputs = bindings(&self.ports, &self.real, Direction::Input, inputs)?;
        let outputs = bindings(&self.ports, &self.real, Direction::Output, outputs)?;
        let mut bridge = BridgeV2::accept(io::stdin().lock(), io::stdout().lock(), OFFER)?;
        let caps = bridge.capabilities();
        for binding in inputs.iter().chain(&outputs) {
            match binding {
                Binding::Real(_) if !caps.real_ports => {
                    return Err("real_ports was not negotiated".into())
                }
                Binding::Norton { .. } if !caps.norton_net => {
                    return Err("norton_net was not negotiated".into())
                }
                _ => {}
            }
        }
        let mut previous = vec![Planes::default(); self.ports.len()];
        let mut current = previous.clone();
        self.settle_v2(&previous, false)?;
        let mut last = None;
        while let Some(frame) = bridge.receive()? {
            let FrameV2::Sense { tick, values } = frame else {
                return Err("expected V2 Sense".into());
            };
            if last.is_some_and(|t| tick <= t) {
                return Err(format!("non-advancing V2 tick {tick}").into());
            }
            self.sense(&inputs, &values, &mut current)?;
            let guard = !self.internal.is_empty()
                && self
                    .data_pins
                    .iter()
                    .any(|&pin| previous[pin] != current[pin]);
            self.settle_v2(&current, guard)?;
            self.commit_levels(last.is_none(), |pin| {
                (previous[pin].0.bit(0), current[pin].0.bit(0))
            })?;
            self.settle_v2(&current, false)?;
            let values = outputs
                .iter()
                .map(|binding| self.drive(binding))
                .collect::<Result<_>>()?;
            bridge.send(&FrameV2::Drive { tick, values })?;
            last = Some(tick);
            std::mem::swap(&mut previous, &mut current);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_cosim_runner_core::LogicBit;

    #[test]
    fn celox_planes_keep_polarity_word_order_and_high_zero_words() -> Result<()> {
        let a = [0x8000_0000_0000_0006, 1, 0];
        let b = [12, 3, 0];
        let bits = pack(130, (unpack(&a), unpack(&b)))?;
        assert!(pack(64, (unpack(&a), unpack(&b))).is_err());
        assert_eq!(bits.planes(), (&a[..], &b[..]));
        for (index, state) in [
            (0, LogicBit::Zero),
            (1, LogicBit::One),
            (2, LogicBit::X),
            (3, LogicBit::Z),
            (63, LogicBit::One),
            (64, LogicBit::X),
            (65, LogicBit::Z),
            (129, LogicBit::Zero),
        ] {
            assert_eq!(bits.bit(index), Some(state));
        }
        Ok(())
    }

    #[test]
    fn typed_bindings_validate_each_physical_pin_once() -> Result<()> {
        let ports = [
            Port::input("i", 64),
            Port::output("y", 64),
            Port::input("d", 4),
            Port::input("g", 64),
        ];
        let real = [true, false, false, true];
        let inputs = |specs: &[&str]| {
            bindings(
                &ports,
                &real,
                Direction::Input,
                &specs.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            )
        };
        assert_eq!(
            inputs(&[])?,
            [Binding::Real(0), Binding::Logic(2), Binding::Real(3)]
        );
        assert_eq!(
            inputs(&["d:4", "g,i:norton_net"])?,
            [Binding::Logic(2), Binding::Norton { g: 3, i: 0 }]
        );
        for specs in [
            &["g,i:norton_net"][..],
            &["g,i:norton_net", "d:4", "i:real"],
            &["g,i:norton_net", "d:3"],
            &["g,i:norton_net", "d:real"],
            &["g,y:norton_net", "d:4", "i:real"],
            &["g:64", "d:4", "i:real"],
        ] {
            assert!(inputs(specs).is_err(), "{specs:?}");
        }
        Ok(())
    }
}
