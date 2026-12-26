//! Exercise the real child process, including synchronous replies and a fresh
//! process restoring an earlier sealed tick after a speculative clock edge.
use std::io::BufReader;
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use zams_cosim_runner_core::{
    layout, wire_v4_batch::BinaryFrameCodec, BridgeV4, CheckpointV4, FrameV4, LogicVector,
    NortonNet, Observation, PortValue, Resolution, Result, WireFormat,
};

const FORMATS: [(&str, WireFormat); 2] = [
    ("hex", WireFormat::Hex),
    ("binary-batch", WireFormat::BinaryBatch),
];
const OBSERVE_QUANTUM: u64 = 10;
type Host = BridgeV4<BufReader<ChildStdout>, ChildStdin>;

pub fn logic(width: u32, a: u64, b: u64) -> PortValue {
    PortValue::Logic(LogicVector::new(width, vec![a], vec![b]).unwrap())
}

fn start(cmd: &mut Command, offer: &str, format: WireFormat) -> Result<(Child, Host)> {
    let mut child = cmd.stdin(Stdio::piped()).stdout(Stdio::piped()).spawn()?;
    let host = BridgeV4::connect_with_format(
        BufReader::new(child.stdout.take().unwrap()),
        child.stdin.take().unwrap(),
        offer,
        format,
    )?;
    Ok((child, host))
}

fn exchange(host: &mut Host, format: WireFormat, steps: &[CheckpointV4]) -> Result<Vec<FrameV4>> {
    let sense = |s: &CheckpointV4| FrameV4::Sense {
        tick: s.tick,
        values: s.sense.clone(),
    };
    if format == WireFormat::BinaryBatch {
        host.send_batch(&steps.iter().map(sense).collect::<Vec<_>>())?;
    }
    let mut journal = Vec::new();
    let mut codec = BinaryFrameCodec::default();
    for step in steps {
        if format == WireFormat::Hex {
            host.send(&sense(step))?;
        }
        let reply = host.receive()?.ok_or("EOF before Drive")?;
        let (tick, drive) = match reply {
            FrameV4::Drive { tick, values } => (tick, values),
            FrameV4::ObservedDrive {
                tick,
                values,
                overflow,
                records,
            } => {
                assert!(!overflow);
                assert_eq!(
                    records,
                    [Observation {
                        fs: tick * OBSERVE_QUANTUM,
                        idx: 0,
                        value: step.drive[0].clone(),
                    }]
                );
                (tick, values)
            }
            other => panic!("expected drive, got {other:?}"),
        };
        // Journal the actual delivered boundary on the host. Only Save and
        // Restore cross the live pipe for backend-internal state.
        let checkpoint = FrameV4::Checkpoint(CheckpointV4 {
            tick,
            sense: step.sense.clone(),
            drive,
        });
        match format {
            WireFormat::Hex => checkpoint.write_line(&mut journal)?,
            WireFormat::BinaryBatch => codec.encode_into(&checkpoint, &mut journal)?,
        }
    }
    let mut data = journal.as_slice();
    let mut trace = Vec::new();
    for step in steps {
        let checkpoint = match format {
            WireFormat::Hex => FrameV4::read_line(&mut data)?,
            WireFormat::BinaryBatch => codec.decode_from(&mut data)?,
        }
        .ok_or("incomplete boundary journal")?;
        assert_eq!(checkpoint, FrameV4::Checkpoint(step.clone()));
        trace.push(checkpoint);
    }
    assert!(data.is_empty());
    Ok(trace)
}

pub fn register(
    binary: &str,
    args: &str,
    inputs: &[&str],
    output: &str,
    step: impl Fn(u64, u64, u64, u64) -> CheckpointV4,
) -> Result<()> {
    let inputs = inputs.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    let offer = layout::extensions(
        layout::offer(1000, false, &inputs, &[output.into()]),
        &[],
        true,
    );
    let mut baseline = None;
    for (flag, format) in FORMATS {
        let mut cmd = Command::new(binary);
        cmd.args(args.split_ascii_whitespace()).args([
            "--engine",
            "interp",
            "--stdio",
            "--snapshot",
            "--wire-format",
            flag,
        ]);
        let (mut child, mut host) = start(&mut cmd, &offer, format)?;
        // Change D at a held clock. The final Sense alone cannot recover Q.
        let mut frames = exchange(&mut host, format, &[step(0, 1, 5, 5), step(7, 1, 9, 5)])?;
        host.send(&FrameV4::Save(7))?;
        let Some(FrameV4::Saved(state)) = host.receive()? else {
            panic!("expected sealed register state")
        };
        assert_eq!(state.tick, 7);
        frames.push(FrameV4::Saved(state.clone()));
        frames.extend(exchange(
            &mut host,
            format,
            &[step(40, 0, 9, 5), step(50, 1, 9, 9)],
        )?);
        drop(host);
        assert!(child.wait()?.success());

        // Roll back to 7, resume before the discarded ticks and hold the
        // clock high. A second edge here would incorrectly capture 12.
        let (mut child, mut host) = start(&mut cmd, &offer, format)?;
        host.send(&FrameV4::Restore(state))?;
        assert_eq!(
            host.receive()?,
            Some(FrameV4::Restored { tick: 7, status: 0 })
        );
        frames.extend(exchange(
            &mut host,
            format,
            &[step(8, 1, 12, 5), step(10, 0, 3, 5), step(11, 1, 3, 3)],
        )?);
        drop(host);
        assert!(child.wait()?.success());
        // Compare canonical bytes, including the checkpoint identity and journal.
        let trace = frames
            .iter()
            .map(FrameV4::encode)
            .collect::<Result<Vec<_>>>()?;
        assert_eq!(baseline.get_or_insert_with(|| trace.clone()), &trace);
    }
    Ok(())
}

pub fn boundary(binary: &str, source: &str, norton: &str, echo: &str, pair: &str) -> Result<()> {
    let inputs = [
        "data:8".into(),
        "sample:real".into(),
        format!("{norton}:norton_net"),
    ];
    let outputs = [
        "mirror:8".into(),
        format!("{echo}:real"),
        format!("{pair}:norton_net"),
    ];
    let offer = layout::offer_with_islands(OBSERVE_QUANTUM, false, &inputs, &outputs, true);
    let sample = |tick, mask, real, g_eq, i_eq| {
        let sense = vec![
            logic(8, 0x96, mask),
            PortValue::Real(real),
            PortValue::Norton(NortonNet {
                g_eq,
                i_eq,
                ..NortonNet::OPEN
            }),
        ];
        CheckpointV4 {
            tick,
            drive: sense.clone(),
            sense,
        }
    };
    let steps = [
        sample(0, 0x3c, -0.0, f64::from_bits(1), -0.0),
        sample(17, 0xff, f64::from_bits(1), -0.0, -1.75),
    ];
    for paths in [vec![], vec!["mirror".to_string()]] {
        let offer = layout::extensions(offer.clone(), &paths, false);
        for (flag, format) in FORMATS {
            let mut cmd = Command::new(binary);
            cmd.args(["--wire-format", flag, "--engine", "interp"])
                .args(["-s", "Boundary", source, "--multi-island", "--quantum-fs"])
                .arg(OBSERVE_QUANTUM.to_string());
            for input in &inputs {
                cmd.arg("--a2d").arg(input);
            }
            for output in &outputs {
                cmd.arg("--d2a").arg(output);
            }
            for path in &paths {
                cmd.arg("--observe").arg(path);
            }
            let (mut child, mut host) = start(&mut cmd, &offer, format)?;
            if !paths.is_empty() {
                let mirror = Resolution {
                    status: 0,
                    kind: b'L',
                    width: 8,
                };
                assert_eq!(host.receive()?, Some(FrameV4::Resolve(vec![mirror])));
            }
            exchange(&mut host, format, &steps)?;
            drop(host);
            assert!(child.wait()?.success());
        }
    }
    Ok(())
}
