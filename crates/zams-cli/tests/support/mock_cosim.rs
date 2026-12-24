//! Standalone OPEN/DRIVE peer for the three-bit zero-delay SAR fixture.
//! Compile with rustc alone so workspace tests need no external controller.
use std::{
    env,
    io::{self, BufRead, Write},
    path::Path,
};

#[path="../../src/portable_sha.rs"] mod sha;
#[path="../../src/cosim/layout.rs"] mod layout;
fn main() {
    if env::args().nth(1).as_deref()==Some("--protocol"){println!("{}",layout::VERSION);return;}
    let mut args = env::args().skip(1);
    let mut ports = false;
    let mut quantum=1000;
    let mut language = None;
    let mut inputs = Vec::new();
    let mut outputs = Vec::new();
    let mut sources = Vec::new();
    let mut top = None;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--emit-ports" => ports = true,
            "--stdio" => (),
            "--top" | "-s" => top = args.next(),
            "--lang" => language = args.next(),
            "--quantum-fs"=>quantum=args.next().unwrap().parse().unwrap(),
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

    assert_eq!(outputs, ["trial:3"]);
    assert_eq!(inputs.len(), 3);
    let pin = |name: &str| inputs.iter().position(|p| p == name).unwrap();
    let clk = pin("clk:1");
    let cmp = pin("cmp:1");
    let rst = pin("rst:1");
    let corrupt = env::var_os("MOCK_BAD_DRIVE").is_some();
    let mut lines = io::stdin().lock().lines();
    let offer=layout::offer(quantum,false,&inputs,&outputs);
    let digest=sha::hex(&sha::sha256_bytes(offer.as_bytes()));
    println!("{offer}");
    assert_eq!(lines.next().unwrap().unwrap(),digest);
    println!("{digest}");
    let mut out=io::stdout().lock();
    let (mut prev,mut step,mut trial)=(false,0,0u8);
    for line in lines {
        let line=line.unwrap();
        let sense=line.strip_prefix("ZAMS_COSIM_RUNNER_V4 53").unwrap();
        let tick=&sense[..16];
        assert_eq!(&sense[16..24],"00000003");
        let mut bits=0u8;
        for (k,word) in sense[24..].as_bytes().chunks(42).enumerate(){
            assert_eq!(&word[..10],b"4c00000001");
            bits|=(word[25]-b'0')<<k;
        }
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
        writeln!(out,"ZAMS_COSIM_RUNNER_V4 44{tick}000000014c00000003{drive:016x}0000000000000000").unwrap();
        out.flush().unwrap();
    }
}
