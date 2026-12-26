use std::io::{self, BufReader, PipeReader, PipeWriter};
use std::thread;
use std::time::{Duration, Instant};
use zams_cosim_runner_core::{
    digest, layout,
    wire_v4_batch::{BinaryFrameCodec, MAX_BINARY},
    BridgeV4, CheckpointV4, FrameV4, LogicVector, NortonNet, Observation, PortValue, Resolution,
    Result, Snapshot, WireFormat,
};

const TICKS: usize = 5_000;
const BATCH: usize = 64;
type Peer = BridgeV4<BufReader<PipeReader>, PipeWriter>;

fn sample(tick: u64) -> Vec<PortValue> {
    let voltage = match tick % 16 {
        0 => -0.0,
        1 => f64::from_bits(1),
        _ => (tick % 4096) as f64 * 1.2 / 4096.0,
    };
    vec![
        PortValue::Logic(LogicVector::new(16, vec![tick], vec![0x300]).unwrap()),
        PortValue::Real(voltage),
        PortValue::Norton(NortonNet {
            up: 1e-4,
            down: 2e-5,
            g_eq: 1.2e-4,
            i_eq: (voltage - 0.6) * 1.2e-4,
            cap: 2.5e-12,
        }),
    ]
}

fn reply(tick: u64, values: Vec<PortValue>, observe: bool) -> FrameV4 {
    if observe {
        FrameV4::ObservedDrive {
            tick,
            records: vec![Observation {
                fs: tick * 10,
                idx: 0,
                value: values[1].clone(),
            }],
            overflow: false,
            values,
        }
    } else {
        FrameV4::Drive { tick, values }
    }
}

fn resolution() -> FrameV4 {
    FrameV4::Resolve(vec![Resolution {
        status: 0,
        kind: b'R',
        width: 64,
    }])
}

// A one-tick delay makes a lost or skipped rollback visible in the next Drive.
// The model's entire native snapshot is its boundary checkpoint.
fn run_peer(mut peer: Peer, format: WireFormat, mut senses: &[FrameV4]) -> Result<()> {
    let observe = peer.capabilities().observe;
    if observe {
        peer.send(&resolution())?;
    }
    let mut state = CheckpointV4 {
        tick: 0,
        sense: sample(0),
        drive: vec![],
    };
    let mut codec = BinaryFrameCodec::default();
    while !senses.is_empty() {
        let request = peer.receive()?.ok_or("EOF before Sense")?;
        if matches!(request, FrameV4::Sense { .. }) {
            assert_eq!(senses.split_off_first(), Some(&request));
        }
        let reply = match request {
            FrameV4::Sense { tick, values } => {
                state = CheckpointV4 {
                    tick,
                    sense: values,
                    drive: state.sense,
                };
                reply(tick, state.drive.clone(), observe)
            }
            FrameV4::Save(tick) => {
                assert_eq!(tick, state.tick);
                let frame = FrameV4::Checkpoint(state.clone());
                let mut bytes = vec![];
                match format {
                    WireFormat::Hex => frame.write_line(&mut bytes)?,
                    WireFormat::BinaryBatch => codec.encode_into(&frame, &mut bytes)?,
                }
                FrameV4::Saved(Snapshot {
                    tick,
                    kind: 1,
                    engine_id: [1; 32],
                    part: 0,
                    parts: 1,
                    bytes,
                })
            }
            FrameV4::Restore(snapshot) => {
                let mut data = snapshot.bytes.as_slice();
                let restored = match format {
                    WireFormat::Hex => FrameV4::read_line(&mut data)?,
                    WireFormat::BinaryBatch => codec.decode_from(&mut data)?,
                };
                let Some(FrameV4::Checkpoint(saved)) = restored else {
                    panic!("expected checkpoint")
                };
                assert!(data.is_empty());
                assert_eq!(saved.tick, snapshot.tick);
                assert_eq!(saved.sense, sample(saved.tick));
                assert_eq!(saved.drive, sample(saved.tick - 1));
                state = saved;
                FrameV4::Restored {
                    tick: state.tick,
                    status: 0,
                }
            }
            other => panic!("unexpected request {other:?}"),
        };
        peer.send(&reply)?;
    }
    Ok(())
}

fn exchange(
    format: WireFormat,
    observe: bool,
    senses: &[FrameV4],
) -> Result<(Vec<FrameV4>, Duration)> {
    let inputs = ["d:16".into(), "v:real".into(), "n:norton_net".into()];
    let outputs = ["q:16".into(), "held:real".into(), "out:norton_net".into()];
    let paths = if observe { vec!["held".into()] } else { vec![] };
    let offer = layout::extensions(layout::offer(10, false, &inputs, &outputs), &paths, true);
    let (requests, tx) = io::pipe()?;
    let (rx, replies) = io::pipe()?;
    thread::scope(|scope| {
        scope.spawn(|| {
            let peer = Peer::accept_with_format(BufReader::new(requests), replies, &offer, format)
                .unwrap();
            run_peer(peer, format, senses).unwrap();
        });
        let mut host = Peer::connect_with_format(BufReader::new(rx), tx, &offer, format)?;
        if observe {
            assert_eq!(host.receive()?, Some(resolution()));
        }
        play(host, format, senses)
    })
}

fn play(
    mut host: Peer,
    format: WireFormat,
    senses: &[FrameV4],
) -> Result<(Vec<FrameV4>, Duration)> {
    let FrameV4::Sense { tick, .. } = senses[BATCH - 1] else {
        unreachable!()
    };
    let mut trace = Vec::with_capacity(senses.len());
    let mut snapshot = None;
    let start = Instant::now();
    for (batch, group) in senses.chunks(BATCH).enumerate() {
        if format == WireFormat::BinaryBatch {
            host.send_batch(group)?;
        }
        for sense in group {
            if format == WireFormat::Hex {
                host.send(sense)?;
            }
            trace.push(host.receive()?.ok_or("EOF before Drive")?);
        }
        if batch == 0 {
            host.send(&FrameV4::Save(tick))?;
            let Some(FrameV4::Saved(saved)) = host.receive()? else {
                panic!("expected snapshot")
            };
            assert_eq!(
                (saved.tick, saved.kind, saved.part, saved.parts),
                (tick, 1, 0, 1)
            );
            assert_eq!(saved.engine_id, [1; 32]);
            snapshot = Some(saved);
        } else if batch == 1 {
            // Discard the second batch and resume from the first boundary.
            host.send(&FrameV4::Restore(snapshot.take().unwrap()))?;
            assert_eq!(host.receive()?, Some(FrameV4::Restored { tick, status: 0 }));
        }
    }
    let elapsed = start.elapsed();
    assert_eq!(host.receive()?, None, "unexpected trailing Drive");
    Ok((trace, elapsed))
}

#[test]
fn live_pipe_mixed_signal_bit_parity_and_throughput() -> Result<()> {
    let senses: Vec<_> = (0..TICKS as u64)
        .map(|tick| FrameV4::Sense {
            tick,
            values: sample(tick),
        })
        .collect();
    let mut hex = Duration::ZERO;
    let mut binary = Duration::ZERO;
    for observe in [false, true] {
        let base = usize::from(observe) * (TICKS / 2);
        let steps = &senses[base..base + TICKS / 2];
        let (reference, time) = exchange(WireFormat::Hex, observe, steps)?;
        hex += time;
        let (actual, time) = exchange(WireFormat::BinaryBatch, observe, steps)?;
        binary += time;
        assert_eq!(reference.len(), steps.len());
        assert_eq!(actual.len(), steps.len());
        for (i, (a, b)) in reference.iter().zip(&actual).enumerate() {
            let tick = (base + i) as u64;
            let prior = if i == 0 {
                0
            } else if i == 2 * BATCH {
                (base + BATCH - 1) as u64
            } else {
                tick - 1
            };
            assert_eq!(a, &reply(tick, sample(prior), observe));
            assert_eq!(a.encode()?, b.encode()?, "tick {tick}, observe={observe}");
        }
    }
    let rate = |d: Duration| TICKS as f64 / d.as_secs_f64();
    eprintln!(
        "OS pipes, {TICKS} ticks, 0 bit differences, hex {hex:?} ({:.0} ticks/s), binary-batch {binary:?} ({:.0} ticks/s), {:.2}x speedup",
        rate(hex), rate(binary), rate(binary) / rate(hex)
    );
    Ok(())
}

fn reject_extension(frame: FrameV4) -> Result<()> {
    let offer = layout::extensions(layout::offer(10, false, &[], &[]), &["q".into()], true);
    let ack = format!("{}\n", digest(&offer));
    let mut out = Vec::new();
    let mut peer =
        BridgeV4::accept_with_format(ack.as_bytes(), &mut out, &offer, WireFormat::BinaryBatch)?;
    assert!(peer.send(&frame).is_err());
    assert!(peer.receive().unwrap_err().to_string().contains("poisoned"));
    assert!(peer.send(&FrameV4::Save(1)).is_err());
    drop(peer);
    assert_eq!(out, format!("{offer}\n{ack}").as_bytes());
    Ok(())
}

#[test]
fn oversize_extensions_poison_before_writing_any_header() -> Result<()> {
    // The logic planes alone fit, but the encoded observation does not.
    let words = MAX_BINARY / 16;
    let bits = LogicVector::new((words * 64) as u32, vec![0; words], vec![0; words])?;
    reject_extension(FrameV4::ObservedDrive {
        tick: 1,
        values: vec![PortValue::Logic(bits)],
        overflow: false,
        records: vec![],
    })?;
    // A snapshot has 86 bytes of metadata and digest before the CRC envelope.
    reject_extension(FrameV4::Saved(Snapshot {
        tick: 1,
        kind: 2,
        engine_id: [0; 32],
        part: 0,
        parts: 1,
        bytes: vec![0; MAX_BINARY - 86 + 1],
    }))
}

#[test]
fn failed_push_discards_both_directions_until_reset() -> Result<()> {
    let sense = |tick| FrameV4::Sense {
        tick,
        values: vec![],
    };
    let drive = |tick| FrameV4::Drive {
        tick,
        values: vec![],
    };
    for (first, bad) in [(sense(1), drive(2)), (drive(1), drive(1))] {
        let mut codec = BinaryFrameCodec::default();
        let mut out = Vec::new();
        codec.push(&first)?;
        assert!(codec.push(&bad).is_err());
        assert!(codec.is_poisoned());
        assert!(codec.flush_batch(&mut out).is_err());
        codec.rollback();
        assert!(codec.push(&drive(3)).is_err());
        assert!(codec.flush_batch(&mut out).is_err());
        assert!(codec.decode_from(&mut io::empty()).is_err());
        assert!(out.is_empty());
        codec.reset();
        codec.push(&first)?;
        codec.flush_batch(&mut out)?;
        assert_eq!(codec.decode_from(&mut out.as_slice())?, Some(first));
    }
    Ok(())
}

#[test]
fn failed_reply_cannot_resume_at_the_last_sense() -> Result<()> {
    let offer = layout::offer(10, false, &[], &[]);
    let ack = format!("{}\n", digest(&offer));
    let mut input = ack.as_bytes().to_vec();
    let senses = [1, 2, 3].map(|tick| FrameV4::Sense {
        tick,
        values: vec![],
    });
    BinaryFrameCodec::default().encode_batch_into(&senses, &mut input)?;
    let mut out = Vec::new();
    let mut peer =
        BridgeV4::accept_with_format(input.as_slice(), &mut out, &offer, WireFormat::BinaryBatch)?;
    let drive = |tick| FrameV4::Drive {
        tick,
        values: vec![],
    };
    assert_eq!(peer.receive()?.as_ref(), Some(&senses[0]));
    peer.send(&drive(1))?;
    assert_eq!(peer.receive()?.as_ref(), Some(&senses[1]));
    assert!(peer.send(&drive(1)).is_err());
    assert!(peer.receive().is_err());
    assert!(peer.send(&drive(3)).is_err());
    drop(peer);
    assert_eq!(out, format!("{offer}\n{ack}").as_bytes());
    Ok(())
}
