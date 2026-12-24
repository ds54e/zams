//! Run the existing edge and timing fixtures through the public V4 stream.
use std::{fmt::Write, process::Output};
use zams_cosim_runner_core::{digest, FrameV4, LogicBit, LogicVector, PortValue};
pub fn handshake(args: &str) -> (String, String) {
    let output = super::invoke(args, "");
    let offer = String::from_utf8(output.stdout).unwrap();
    assert!(
        offer.starts_with("ZAMS_COSIM_RUNNER_V4 07 "),
        "{args}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let hash = format!("{}\n", digest(offer.trim_end()));
    (hash.clone(), offer + &hash)
}
pub fn execute(args: &str, stimulus: &str) -> Output {
    if !args.contains("--event") {
        return super::invoke(
            &if args.contains("--emit-ports") {
                args.into()
            } else {
                format!("--standalone {}", args.replace("--stdio", ""))
            },
            stimulus,
        );
    }
    let mut argv = vec![];
    let mut inputs = vec![];
    let mut outputs = vec![];
    let mut adc = None;
    let mut args = args.split_whitespace();
    while let Some(arg) = args.next() {
        match arg {
            "--event" => (),
            "--stop" => {
                args.next();
            }
            "--adc" => adc = Some([args.next().unwrap(), args.next().unwrap()]),
            "--a2d" | "--d2a" => {
                let spec = args.next().unwrap();
                let (name, width) = spec.split_once(':').unwrap();
                if arg == "--a2d" {
                    inputs.push(width.parse::<u32>().unwrap())
                } else {
                    outputs.push(name)
                }
                argv.extend([arg.to_owned(), spec.into()]);
            }
            _ => argv.push(arg.into()),
        }
    }
    let original = outputs.len();
    let adc = adc.map(|names| {
        names.map(|name| {
            outputs.iter().position(|n| *n == name).unwrap_or_else(|| {
                argv.extend([
                    "--d2a".into(),
                    format!("{name}:{}", if name == "done" { 1 } else { 3 }),
                ]);
                outputs.push(name);
                outputs.len() - 1
            })
        })
    });
    let args = argv.join(" ");
    let probe = super::invoke(&args, "");
    if probe.stdout.is_empty() {
        return probe;
    }
    let mut wire = format!(
        "{}\n",
        digest(std::str::from_utf8(&probe.stdout).unwrap().trim_end())
    )
    .into_bytes();
    let mut tick = 0;
    let mut times = vec![];
    let mut lines = stimulus.lines();
    while let Some(bits) = lines.next() {
        let mut end = bits.len();
        let values = inputs
            .iter()
            .map(|&width| {
                let start = end - width as usize;
                let a = u64::from_str_radix(&bits[start..end], 2).unwrap();
                end = start;
                PortValue::Logic(LogicVector::new(width, vec![a], vec![0]).unwrap())
            })
            .collect();
        times.push(tick);
        FrameV4::Sense { tick, values }
            .write_line(&mut wire)
            .unwrap();
        tick = lines.next().unwrap().parse().unwrap();
    }
    let mut out = super::invoke(&args, std::str::from_utf8(&wire).unwrap());
    let mut frames = out.stdout.as_slice();
    let mut log = String::new();
    for _ in 0..2 {
        frames = frames.splitn(2, |b| *b == 10).nth(1).unwrap_or_default();
    }
    for tick in times {
        writeln!(log, "ZAMS_COSIM {tick}").unwrap();
        let Some(FrameV4::Drive { tick: got, values }) = FrameV4::read_line(&mut frames).unwrap()
        else {
            break;
        };
        assert_eq!(got, tick);
        let words = values
            .into_iter()
            .map(|v| {
                let PortValue::Logic(bits) = v else { panic!() };
                (0..bits.width())
                    .rev()
                    .map(|i| match bits.bit(i).unwrap() {
                        LogicBit::One => '1',
                        LogicBit::Zero => '0',
                        LogicBit::X => 'x',
                        LogicBit::Z => 'z',
                    })
                    .collect::<String>()
            })
            .collect::<Vec<_>>();
        write!(log, "ZAMS_COSIM {tick}").unwrap();
        for group in words.chunks(outputs.len()) {
            log.push(' ');
            for value in group[..original].iter().rev() {
                log.push_str(value)
            }
        }
        if let Some([strobe, code]) = adc {
            write!(log, " {} {}", words[strobe], words[code]).unwrap();
        }
        log.push('\n');
    }
    assert!(frames.is_empty());
    out.stdout = log.into_bytes();
    out
}
