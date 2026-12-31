//! One host-scheduled V4 session, including native or replay restores.
use super::{bindings, drive, initial_history, sense, Binding, TypedBackend};
use crate::{
    cli::Bridge, BridgeV4, Direction, Edges, FrameV4, Levels, Observation, Result, Snapshot,
};
use std::io;

pub(crate) fn run<B: TypedBackend>(
    mut backend: B,
    quantum: u64,
    bridge: Bridge,
    (paths, snapshot, reload): (&[String], bool, impl Fn() -> Result<B>),
    (reader, writer): (impl io::BufRead, impl io::Write),
) -> Result<()> {
    fn specs_for<'a>(
        disabled: bool,
        names: &'a [String],
        direction: &str,
    ) -> Result<Option<&'a [String]>> {
        if disabled && !names.is_empty() {
            return Err(format!("conflicting --no-{direction} and --{direction} options").into());
        }
        Ok((disabled || !names.is_empty()).then_some(names))
    }
    let inputs = specs_for(bridge.no_inputs, &bridge.inputs, "a2d")?;
    let outputs = specs_for(bridge.no_outputs, &bridge.outputs, "d2a")?;
    let split = bridge.split;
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
        bridge.multi_island,
    );
    let (inputs, outputs) = (bound_inputs, bound_outputs);
    let offer = crate::layout::extensions(offer, paths, snapshot);
    let engine_id =
        crate::portable_sha::sha256_bytes(format!("{}\0{offer}", backend.design_id()).as_bytes());
    let mut bridge = BridgeV4::accept_with_format(
        reader,
        writer,
        &offer,
        bridge.wire_format.unwrap_or_default(),
    )?;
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
        backend.set_time_fs(u128::from(tick) * u128::from(quantum))?;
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
