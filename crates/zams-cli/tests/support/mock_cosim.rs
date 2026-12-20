//! Standalone OPEN/DRIVE peer for the three-bit zero-delay SAR fixture.
//! Compile with rustc alone so workspace tests need no external controller.
use std::{
    env,
    io::{self, BufRead, Write},
    path::Path,
};

fn main() {
    let mut args = env::args().skip(1);
    let mut ports = false;
    let mut stop = None;
    let mut period = None;
    let mut language = None;
    let mut inputs = Vec::new();
    let mut outputs = Vec::new();
    let mut sources = Vec::new();
    let mut top = None;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--emit-ports" => ports = true,
            "--event" => (),
            "--top" | "-s" => top = args.next(),
            "--lang" => language = args.next(),
            "--stop" => stop = Some(args.next().unwrap().parse::<u64>().unwrap()),
            "--period" => period = Some(args.next().unwrap().parse::<u64>().unwrap()),
            "--a2d" => inputs.push(args.next().unwrap()),
            "--d2a" => outputs.push(args.next().unwrap()),
            _ => {
                assert!(Path::new(&arg).exists(), "unexpected argument {arg}");
                sources.push(arg);
            }
        }
    }
    assert_eq!(top.as_deref(), Some("sar"));
    assert!(!sources.is_empty());
    assert_eq!(language, env::var("MOCK_LANGUAGE").ok());
    if ports {
        println!("module sar(input wire clk, rst, cmp, output wire [2:0] trial); endmodule");
        return;
    }
    let stop = stop.unwrap();
    assert_eq!(outputs, ["trial:3"]);
    assert_eq!(inputs.len(), 3);
    let pin = |name: &str| inputs.iter().position(|p| p == name).unwrap();
    let clk = pin("clk:1");
    let cmp = pin("cmp:1");
    let rst = pin("rst:1");
    let corrupt = env::var_os("MOCK_BAD_DRIVE").is_some();
    let mut lines = io::stdin().lock().lines();
    let mut reply = || lines.next().unwrap().unwrap();
    let mut out = io::stdout().lock();
    let (mut tick, mut prev, mut step, mut trial) = (0, false, 0, 0u8);
    loop {
        writeln!(out, "ZAMS_COSIM {tick}").unwrap();
        out.flush().unwrap();
        let senses = reply();
        assert_eq!(senses.len(), 3);
        let bits = u8::from_str_radix(&senses, 2).unwrap();
        let high = bits & (1 << clk) != 0;
        if bits & (1 << rst) != 0 {
            step = 0;
            trial = 0;
        } else if high && !prev {
            let decision = (bits >> cmp) & 1;
            trial = match step {
                0 => 4,
                1 => decision << 2 | 2,
                2 => trial & 4 | decision << 1 | 1,
                _ => trial & 6 | decision,
            };
            step = (step + 1) % 4;
        }
        prev = high;
        let drive = trial ^ u8::from(corrupt);
        writeln!(out, "ZAMS_COSIM {tick} {drive:03b}").unwrap();
        out.flush().unwrap();
        let ack = reply().parse::<u64>().unwrap();
        let next = if let Some(period) = period {
            assert_eq!(ack, 0);
            (tick + period).min(stop)
        } else {
            ack
        };
        if tick == stop {
            assert_eq!(next, stop);
            break;
        }
        assert!(tick < next && next <= stop);
        tick = next;
    }
}
