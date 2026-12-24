//! Wall-clock complexity ladders. Keep this a separate test binary: Cargo runs
//! binaries one at a time, so no unrelated test competes for the CPU.
use std::{fs, path::Path, process::Command};

#[path = "support/test_dir.rs"]
mod test_dir;

struct Scratch(std::path::PathBuf);
impl Scratch {
    fn new() -> Self {
        Self(test_dir::create("complexity"))
    }
}
impl Drop for Scratch {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

mod complexity {
    use super::*;
    use std::{
        fmt::Write,
        time::{Duration, Instant},
    };

    // Keep other CLI invocations out of the wall-clock measurements.
    static SERIAL: std::sync::Mutex<()> = std::sync::Mutex::new(());

    fn nested(n: usize, spectre: bool) -> String {
        let mut deck = String::new();
        if spectre {
            deck.push_str("simulator lang=spectre\n");
            for i in 0..n {
                writeln!(deck, "subckt c{i} (p)").unwrap();
            }
            deck.push_str(&"ends\n".repeat(n));
            deck.push_str("V1 (a 0) vsource dc=1\nR1 (a 0) resistor r=1k\nbase dc\n");
        } else {
            deck.push_str("fixture\n");
            for i in 0..n {
                writeln!(deck, ".subckt c{i} p").unwrap();
            }
            deck.push_str(&".ends\n".repeat(n));
            deck.push_str(".op\n.end\n");
        }
        deck
    }

    fn cycle(n: usize) -> String {
        let mut deck = String::from("fixture\n.param");
        for i in 0..n {
            write!(deck, " p{i}=p{}", (i + 1) % n).unwrap();
        }
        deck.push_str("\nR1 a 0 {p0}\n.op\n.end\n");
        deck
    }

    // Write diagnostics to disk so a long cycle trace cannot fill a pipe.
    // Kill a stalled child even if the original quadratic behavior returns.
    fn measure(path: &Path, expected: &str, timeout: Duration) -> Duration {
        let log = path.with_extension("log");
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.arg(path).stderr(fs::File::create(&log).unwrap());
        let start = Instant::now();
        let mut child = cmd.spawn().unwrap();
        let status = loop {
            if let Some(status) = child.try_wait().unwrap() {
                break status;
            }
            if start.elapsed() > timeout {
                child.kill().unwrap();
                child.wait().unwrap();
                panic!("timeout on {path:?}");
            }
            std::thread::sleep(Duration::from_millis(1));
        };
        let elapsed = start.elapsed();
        let stderr = fs::read_to_string(log).unwrap();
        assert_eq!(status.code(), Some(3), "{path:?}: {stderr}");
        assert!(stderr.contains(expected), "{path:?}: {stderr}");
        elapsed
    }

    #[test]
    fn spectre_accepts_64_levels() {
        let _guard = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let dir = Scratch::new();
        let path = dir.0.join("limit.scs");
        fs::write(&path, nested(64, true)).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .arg(path)
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
    }

    #[test]
    fn rejection_ladders() {
        let _guard = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
        let dir = Scratch::new();
        for (file, message, limit_ms) in [
            (
                "nested.scs",
                ":66: subcircuit definition nesting exceeds maximum depth 64",
                200,
            ),
            (
                "nested.sp",
                ":130: subcircuit definition depth exceeds limit of 128",
                1000,
            ),
            ("continuations.sp", "expression syntax near", 1000),
            (
                "cycle.sp",
                ".param dependency cycle",
                if cfg!(debug_assertions) { 3000 } else { 1000 },
            ),
        ] {
            let path = dir.0.join(file);
            let timeout = Duration::from_secs(2).max(Duration::from_millis(limit_ms));
            let mut previous = None;
            for n in [1_000, 10_000, 100_000, 200_000] {
                let deck = match file {
                    "cycle.sp" => cycle(n),
                    "continuations.sp" => {
                        format!("fixture\nR1 a 0 1\n{}.op\n.end\n", "+ 1\n".repeat(n))
                    }
                    _ => nested(n, file.ends_with(".scs")),
                };
                fs::write(&path, deck).unwrap();
                // Median excludes a single cold start or scheduler outlier.
                let mut times = [(); 3].map(|_| measure(&path, message, timeout));
                times.sort();
                let elapsed = times[1];
                eprintln!("{file} n={n}: {elapsed:?}");
                assert!(
                    elapsed < Duration::from_millis(limit_ms),
                    "{file} n={n}: {times:?}"
                );
                if let Some(last) = previous {
                    let factor = if n == 200_000 { 3 } else { 15 };
                    assert!(
                        elapsed <= last * factor,
                        "{file} n={n}: {last:?} to {elapsed:?}"
                    );
                }
                previous = Some(elapsed);
            }
        }
    }
}
