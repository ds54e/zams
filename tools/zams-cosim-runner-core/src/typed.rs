//! Host-scheduled V4 bindings and simultaneous input delivery.
use crate::{
    BridgeV4, DigitalBackend, Direction, Edges, FrameV4, Levels, LogicVector, NortonNet, Port,
    PortValue, Result,
};
use crate::{Observation, Resolution, Snapshot};
use std::io;

/// Typed pins use IEEE logic planes, including binary64 words on real pins.
/// Scalar trigger queries in `commit` retain both planes.
pub trait TypedBackend: DigitalBackend {
    fn resolve(&self, _path: &str) -> Resolution {
        Resolution {
            status: 1,
            kind: b'L',
            width: 0,
        }
    }
    fn observe(&mut self, _path: &str) -> Result<PortValue> {
        Err("unresolved observation".into())
    }
    fn snapshot_kind(&self) -> u8 {
        2
    }
    fn save_native(&mut self) -> Result<Vec<u8>> {
        Err("no native state".into())
    }
    fn restore_native(&mut self, _data: &[u8]) -> Result<()> {
        Err("no native state".into())
    }
    fn is_real(&self, _pin: usize) -> bool {
        false
    }
    /// Previous levels are supplied only on the pre-commit settle.
    fn settle_typed(
        &mut self,
        levels: &[LogicVector],
        previous: Option<&[LogicVector]>,
    ) -> Result<()>;
    fn output_typed(&self, pin: usize) -> Result<LogicVector>;
}

impl<B: TypedBackend + ?Sized> TypedBackend for Box<B> {
    fn resolve(&self, path: &str) -> Resolution {
        (**self).resolve(path)
    }
    fn observe(&mut self, path: &str) -> Result<PortValue> {
        (**self).observe(path)
    }
    fn snapshot_kind(&self) -> u8 {
        (**self).snapshot_kind()
    }
    fn save_native(&mut self) -> Result<Vec<u8>> {
        (**self).save_native()
    }
    fn restore_native(&mut self, data: &[u8]) -> Result<()> {
        (**self).restore_native(data)
    }
    fn is_real(&self, pin: usize) -> bool {
        (**self).is_real(pin)
    }
    fn settle_typed(
        &mut self,
        levels: &[LogicVector],
        previous: Option<&[LogicVector]>,
    ) -> Result<()> {
        (**self).settle_typed(levels, previous)
    }
    fn output_typed(&self, pin: usize) -> Result<LogicVector> {
        (**self).output_typed(pin)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Binding {
    Logic(usize),
    Real(usize),
    Norton { g: usize, i: usize },
    Ee([usize; 5], u64),
}

fn bindings(
    ports: &[Port],
    real: &[bool],
    direction: Direction,
    specs: Option<&[String]>,
) -> Result<Vec<Binding>> {
    let Some(specs) = specs else {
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
    };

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
            k if k.starts_with("ee=") && direction == Direction::Output => {
                let cap = u64::from_str_radix(&k[3..], 16)?;
                if k.len() != 19 || !f64::from_bits(cap).is_finite() || f64::from_bits(cap) < 0. {
                    return Err("COSIM-EE-CAP".into());
                }
                let pins = name
                    .split(',')
                    .map(|n| lookup(n, 64))
                    .collect::<Result<Vec<_>>>()?;
                Binding::Ee(
                    pins.try_into().map_err(|_| "expected five EEnet outputs")?,
                    cap,
                )
            }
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

fn binary64(value: f64) -> LogicVector {
    LogicVector::new(64, vec![value.to_bits()], vec![0]).unwrap()
}

fn sense(
    ports: &[Port],
    inputs: &[Binding],
    values: Vec<PortValue>,
    levels: &mut [LogicVector],
) -> Result<()> {
    if values.len() != inputs.len() {
        return Err(format!("expected {} V4 inputs, got {}", inputs.len(), values.len()).into());
    }
    for (binding, value) in inputs.iter().zip(values) {
        match (*binding, value) {
            (Binding::Logic(pin), PortValue::Logic(bits)) => {
                let port = &ports[pin];
                if bits.width() != port.width {
                    return Err(format!(
                        "width mismatch for {}: expected {} bits",
                        port.name, port.width
                    )
                    .into());
                }
                levels[pin] = bits;
            }
            (Binding::Real(pin), PortValue::Real(x)) => levels[pin] = binary64(x),
            (Binding::Norton { g, i }, PortValue::Norton(net)) => {
                if net.up != 0. || net.down != 0. || net.cap != 0. {
                    return Err("unexpected rail or COSIM-EE-CAP on plain Norton input".into());
                }
                levels[g] = binary64(net.g_eq);
                levels[i] = binary64(net.i_eq);
            }
            _ => return Err(format!("unexpected V4 value type for {binding:?}").into()),
        }
    }
    Ok(())
}

fn drive(backend: &impl TypedBackend, binding: &Binding) -> Result<PortValue> {
    let real = |pin: usize| -> Result<f64> {
        let bits = backend.output_typed(pin)?;
        let (a, b) = bits.planes();
        if b[0] != 0 {
            return Err(format!("X/Z on binary64 output {}", backend.ports()[pin].name).into());
        }
        Ok(f64::from_bits(a[0]))
    };
    Ok(match *binding {
        Binding::Logic(pin) => PortValue::Logic(backend.output_typed(pin)?),
        Binding::Real(pin) => PortValue::Real(real(pin)?),
        Binding::Ee([up, down, g, i, c], cap) => {
            let c = real(c)?;
            if c.to_bits() != cap {
                return Err("COSIM-EE-CAP: capacitance changed".into());
            }
            PortValue::Norton(NortonNet {
                up: real(up)?,
                down: real(down)?,
                g_eq: real(g)?,
                i_eq: real(i)?,
                cap: c,
            })
        }
        Binding::Norton { g, i } => PortValue::Norton(NortonNet {
            up: 0.,
            down: 0.,
            cap: 0.,
            g_eq: real(g)?,
            i_eq: real(i)?,
        }),
    })
}

fn initial_history(ports: &[Port], inputs: &[Binding]) -> Result<Vec<LogicVector>> {
    let mut history = ports
        .iter()
        .map(|port| {
            let zero = vec![0; port.width.div_ceil(64) as usize];
            LogicVector::new(port.width, zero.clone(), zero)
        })
        .collect::<Result<Vec<_>>>()?;
    for &binding in inputs {
        if let Binding::Logic(pin) = binding {
            let width = ports[pin].width;
            let mut mask = vec![u64::MAX; width.div_ceil(64) as usize];
            *mask.last_mut().unwrap() >>= (64 - width % 64) % 64;
            history[pin] = LogicVector::new(width, mask.clone(), mask)?;
        }
    }
    Ok(history)
}

pub(crate) fn run<B: TypedBackend>(
    backend: B,
    quantum: u64,
    inputs: Option<&[String]>,
    outputs: Option<&[String]>,
    split: bool,
    multi_island: bool,
    options: (&[String], bool, impl Fn() -> Result<B>),
) -> Result<()> {
    run_stream(
        backend,
        quantum,
        inputs,
        outputs,
        split,
        multi_island,
        options,
        (io::stdin().lock(), io::stdout().lock()),
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn run_stream<B: TypedBackend>(
    mut backend: B,
    quantum: u64,
    inputs: Option<&[String]>,
    outputs: Option<&[String]>,
    split: bool,
    multi_island: bool,
    (paths, snapshot, reload): (&[String], bool, impl Fn() -> Result<B>),
    (reader, writer): (impl io::BufRead, impl io::Write),
) -> Result<()> {
    let ports = backend.ports().to_vec();
    let real = (0..ports.len())
        .map(|pin| backend.is_real(pin))
        .collect::<Vec<_>>();
    let specs = |direction, specs: Option<&[String]>| match specs {
        Some(s) => s.to_vec(),
        None => ports
            .iter()
            .enumerate()
            .filter(|(_, p)| p.direction == direction)
            .map(|(i, p)| {
                format!(
                    "{}:{}",
                    p.name,
                    if real[i] {
                        "real".into()
                    } else {
                        p.width.to_string()
                    }
                )
            })
            .collect(),
    };
    let bound_inputs = bindings(&ports, &real, Direction::Input, inputs)?;
    let bound_outputs = bindings(&ports, &real, Direction::Output, outputs)?;
    let offer = crate::layout::offer_with_islands(
        quantum,
        split,
        &specs(Direction::Input, inputs),
        &specs(Direction::Output, outputs),
        multi_island,
    );
    let (inputs, outputs) = (bound_inputs, bound_outputs);
    let offer = crate::layout::extensions(offer, paths, snapshot);
    let engine_id =
        crate::portable_sha::sha256_bytes(format!("{}\0{offer}", backend.design_id()).as_bytes());
    let mut bridge = BridgeV4::accept(reader, writer, &offer)?;
    if !paths.is_empty() {
        let items: Vec<_> = paths.iter().map(|p| backend.resolve(p)).collect();
        let failed = items.iter().any(|r| r.status != 0);
        bridge.send(&FrameV4::Resolve(items))?;
        if failed {
            return Ok(());
        }
    }
    // A split Drive appends two copies of the logic bindings, in port
    // order. RNM outputs are sampled only after the commit.
    let captures: Vec<_> = outputs
        .iter()
        .filter(|b| split && matches!(b, Binding::Logic(_)))
        .collect();
    let mut previous = initial_history(&ports, &inputs)?;
    let mut current = previous.clone();
    let mut old: Vec<_> = previous.iter().map(|bits| bits.planes().0[0]).collect();
    let mut new = old.clone();
    backend.settle_typed(&previous, None)?;
    let mut last = None;
    let mut journal = Vec::new();
    let mut replay = std::collections::VecDeque::new();
    let mut restoring = None;
    let kind = backend.snapshot_kind();
    let mut prior = vec![None; paths.len()];
    loop {
        let frame = if let Some(frame) = replay.pop_front() {
            frame
        } else {
            if let Some(tick) = restoring.take() {
                if last != Some(tick) {
                    return Err("snapshot replay tick mismatch".into());
                }
                for (value, path) in prior.iter_mut().zip(paths) {
                    *value = Some(backend.observe(path)?);
                }
                bridge.send(&FrameV4::Restored { tick, status: 0 })?;
            }
            let Some(frame) = bridge.receive()? else {
                break;
            };
            match frame {
                FrameV4::Save(tick) if last == Some(tick) => {
                    let mut bytes = journal.clone();
                    if kind == 1 {
                        bytes.extend(backend.save_native()?);
                    }
                    bridge.send(&FrameV4::Saved(Snapshot {
                        tick,
                        kind,
                        engine_id,
                        part: 0,
                        parts: 1,
                        bytes,
                    }))?;
                    continue;
                }
                FrameV4::Restore(s)
                    if (last.is_none() || last == Some(s.tick))
                        && s.engine_id == engine_id
                        && s.kind == kind
                        && s.parts == 1 =>
                {
                    let mut data = s
                        .bytes
                        .strip_prefix(b"ZCR3\n")
                        .ok_or("invalid replay journal")?;
                    let mut fresh = reload()?;
                    if fresh.design_id() != backend.design_id() {
                        return Err("changed engine identity".into());
                    }
                    previous = initial_history(&ports, &inputs)?;
                    fresh.settle_typed(&previous, None)?;
                    last = None;
                    prior.fill(None);
                    journal.clear();
                    while !data.is_empty() {
                        let len = u32::from_be_bytes(
                            data.split_off(..4)
                                .ok_or("short replay length")?
                                .try_into()?,
                        ) as usize;
                        let frame =
                            FrameV4::decode(data.split_off(..len).ok_or("short replay record")?)?;
                        let FrameV4::Sense { tick, ref values } = frame else {
                            return Err("invalid replay delivery".into());
                        };
                        if kind == 1 {
                            if tick != s.tick {
                                return Err("snapshot seal mismatch".into());
                            }
                            sense(&ports, &inputs, values.clone(), &mut previous)?;
                            fresh.restore_native(data)?;
                            last = Some(tick);
                            journal.extend(&s.bytes[..s.bytes.len() - data.len()]);
                            break;
                        }
                        replay.push_back(frame);
                    }
                    backend = fresh;
                    old = previous.iter().map(|bits| bits.planes().0[0]).collect();
                    current.clone_from(&previous);
                    restoring = Some(s.tick);
                    continue;
                }
                other => other,
            }
        };
        if snapshot {
            if kind == 1 {
                journal.clear()
            }
            if journal.is_empty() {
                journal.extend(b"ZCR3\n")
            }
            let bytes = frame.encode()?;
            journal.extend((bytes.len() as u32).to_be_bytes());
            journal.extend(bytes);
        }
        let FrameV4::Sense { tick, values } = frame else {
            return Err("expected V4 Sense".into());
        };
        if last.is_some_and(|t| tick <= t) {
            return Err(format!("non-advancing V4 tick {tick}").into());
        }
        sense(&ports, &inputs, values, &mut current)?;
        let mut samples = Vec::with_capacity(2 * captures.len());
        for binding in &captures {
            samples.push(drive(&backend, binding)?);
        }
        backend.settle_typed(&current, Some(&previous))?;
        for binding in &captures {
            samples.push(drive(&backend, binding)?);
        }
        for (word, bits) in new.iter_mut().zip(&current) {
            *word = bits.planes().0[0];
        }
        let edges = Edges {
            before: Levels::Typed(&previous),
            after: Levels::Typed(&current),
            ..Edges::new(&ports, &old, &new, last.is_none())
        };
        backend.commit(&edges)?;
        if let Some(error) = edges.trigger_error.into_inner() {
            return Err(error.into());
        }
        backend.settle_typed(&current, None)?;
        let mut values: Vec<_> = outputs
            .iter()
            .map(|binding| drive(&backend, binding))
            .collect::<Result<_>>()?;
        values.append(&mut samples);
        if restoring.is_none() {
            if paths.is_empty() {
                bridge.send(&FrameV4::Drive { tick, values })?;
            } else {
                let fs = tick
                    .checked_mul(quantum)
                    .ok_or("observation time overflow")?;
                let mut records = Vec::new();
                let mut overflow = false;
                for (idx, path) in paths.iter().enumerate() {
                    let value = backend.observe(path)?;
                    if prior[idx].as_ref() != Some(&value) {
                        prior[idx] = Some(value.clone());
                        if records.len() == 65536 {
                            overflow = true;
                            continue;
                        }
                        records.push(Observation {
                            fs,
                            idx: idx as u32,
                            value,
                        });
                    }
                }
                bridge.send(&FrameV4::ObservedDrive {
                    tick,
                    values,
                    overflow,
                    records,
                })?;
            }
        }
        last = Some(tick);
        std::mem::swap(&mut previous, &mut current);
        std::mem::swap(&mut old, &mut new);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn initial_x_masks_are_width_limited_and_exclude_binary64() -> Result<()> {
        let ports = [
            Port::input("bits", 129),
            Port::input("clk", 1),
            Port::input("sample", 64),
            Port::input("g", 64),
            Port::input("i", 64),
            Port::output("out", 32),
        ];
        let inputs = [
            Binding::Logic(0),
            Binding::Logic(1),
            Binding::Real(2),
            Binding::Norton { g: 3, i: 4 },
        ];
        let history = initial_history(&ports, &inputs)?;
        let full = [u64::MAX, u64::MAX, 1];
        assert_eq!(history[0].planes(), (&full[..], &full[..]));
        assert_eq!(history[1].bit(0), Some(crate::LogicBit::X));
        for bits in &history[2..] {
            assert_eq!(bits.planes(), (&[0][..], &[0][..]));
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
        let inputs = |specs: Option<&[&str]>| {
            let owned = specs.map(|list| list.iter().map(|s| s.to_string()).collect::<Vec<_>>());
            bindings(&ports, &real, Direction::Input, owned.as_deref())
        };
        assert_eq!(
            inputs(None)?,
            [Binding::Real(0), Binding::Logic(2), Binding::Real(3)]
        );
        assert_eq!(bindings(&ports, &real, Direction::Output, Some(&[]))?, []);
        assert_eq!(
            inputs(Some(&["d:4", "g,i:norton_net"]))?,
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
            assert!(inputs(Some(specs)).is_err(), "{specs:?}");
        }
        Ok(())
    }
}
