//! Both runner integration suites drive the same real, synchronous pipe.
use std::io::BufReader;
use std::process::{Command, Stdio};
use std::time::Instant;
use zams_cosim_runner_core::{layout, BridgeV3, FrameV3, LogicVector, PortValue};

pub fn benchmark(runner: &str, binary: &str, fixture: &str) {
    let n: u64 = std::env::var("ZAMS_COSIM_BENCH_N")
        .map_or(20_000, |s| s.parse().expect("expected a delivery count"));
    assert!(n > 0);

    let mut reference = None;
    for engine in ["interp", "jit"] {
        let mut child = Command::new(binary)
            .args(["--engine", engine, "-s", "Bench", "--stdio"])
            .args([
                "--a2d", "clk:1", "--a2d", "rst:1", "--d2a", "count:16", fixture,
            ])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let input = child.stdin.take().unwrap();
        let output = BufReader::new(child.stdout.take().unwrap());
        let offer = layout::offer(
            1000,
            false,
            &["clk:1".into(), "rst:1".into()],
            &["count:16".into()],
        );
        let mut session = BridgeV3::connect(output, input, &offer).unwrap();
        let logic = |width, v| PortValue::Logic(LogicVector::new(width, vec![v], vec![0]).unwrap());
        let mut hash = 0xcbf29ce484222325u64;
        let start = Instant::now();
        for tick in 0..n {
            session
                .send(&FrameV3::Sense {
                    tick,
                    values: vec![logic(1, tick % 2), logic(1, u64::from(tick == 0))],
                })
                .unwrap();
            let drive = session.receive().unwrap().unwrap();
            assert_eq!(
                drive,
                FrameV3::Drive {
                    tick,
                    values: vec![logic(16, tick.div_ceil(2) & 0xffff)]
                }
            );
            for b in drive.encode().unwrap() {
                hash = (hash ^ u64::from(b)).wrapping_mul(0x100000001b3);
            }
        }
        let seconds = start.elapsed().as_secs_f64();
        drop(session);
        assert!(child.wait().unwrap().success());
        assert_eq!(*reference.get_or_insert(hash), hash);
        let rate = n as f64 / seconds;
        println!("ZAMS_COSIM_BENCH runner={runner} engine={engine} deliveries={n} seconds={seconds:.6} per_s={rate:.2} fnv={hash:016x}");
    }
}
