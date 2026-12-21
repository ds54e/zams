//! Both runner integration suites drive the same real, synchronous pipe.
use std::fmt::Write as _;
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};
use std::time::Instant;

pub fn benchmark(runner: &str, binary: &str, fixture: &str) {
    let n: u64 = std::env::var("ZAMS_COSIM_BENCH_N")
        .map_or(20_000, |s| s.parse().expect("expected a delivery count"));
    assert!(n > 0);
    let stop = n - 1;
    let mut reference = None;
    for engine in ["interp", "jit"] {
        let mut child = Command::new(binary)
            .args(["--protocol-version", "1"])
            .args(["--engine", engine, "-s", "Bench", "--event", "--stop"])
            .arg(stop.to_string())
            .args([
                "--a2d", "clk:1", "--a2d", "rst:1", "--d2a", "count:16", fixture,
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let mut input = child.stdin.take().unwrap();
        let mut output = BufReader::new(child.stdout.take().unwrap());
        let mut line = String::new();
        let mut expected = String::new();
        let mut hash = 0xcbf29ce484222325u64;
        let mut read = |expected: &str| {
            line.clear();
            output.read_line(&mut line).unwrap();
            assert_eq!(line, expected, "{runner} {engine}");
            for b in line.bytes() {
                hash = (hash ^ u64::from(b)).wrapping_mul(0x100000001b3);
            }
        };
        // Exclude process startup and compilation. Hash both OPEN and DRIVE.
        read("ZAMS_COSIM 0\n");
        let start = Instant::now();
        for tick in 0..n {
            if tick != 0 {
                expected.clear();
                writeln!(expected, "ZAMS_COSIM {tick}").unwrap();
                read(&expected);
            }
            let sense = if tick == 0 {
                b"10\n"
            } else if tick % 2 == 1 {
                b"01\n"
            } else {
                b"00\n"
            };
            input.write_all(sense).unwrap();
            expected.clear();
            let count = tick.div_ceil(2) as u16;
            writeln!(expected, "ZAMS_COSIM {tick} {count:016b}").unwrap();
            read(&expected);
            expected.clear();
            writeln!(expected, "{}", (tick + 1).min(stop)).unwrap();
            input.write_all(expected.as_bytes()).unwrap();
        }
        let seconds = start.elapsed().as_secs_f64();
        drop(input);
        assert!(output.fill_buf().unwrap().is_empty());
        assert!(child.wait().unwrap().success());
        assert_eq!(*reference.get_or_insert(hash), hash);
        let rate = n as f64 / seconds;
        println!("ZAMS_COSIM_BENCH runner={runner} engine={engine} deliveries={n} seconds={seconds:.6} per_s={rate:.2} fnv={hash:016x}");
    }
}
