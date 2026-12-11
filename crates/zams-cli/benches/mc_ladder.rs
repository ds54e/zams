use std::error::Error;
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{self, Command};
use std::time::{Duration, Instant};

struct Ladder(PathBuf);

impl Ladder {
    fn new() -> std::io::Result<Self> {
        let path = std::env::temp_dir().join(format!("xezim-mc-ladder-{}.sp", process::id()));
        let mut file = File::create_new(&path)?;
        let deck = Self(path);
        writeln!(file, "MC resistor ladder\nVbias n0 0 1")?;
        for i in 0..64 {
            let next = i + 1;
            writeln!(file, "R{i} n{i} n{next} {}\nRsh{i} n{next} 0 10k", 100 + i)?;
        }
        writeln!(file, ".end")?;
        Ok(deck)
    }
}

impl Drop for Ladder {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn measure(path: &Path, workers: &str) -> Result<(Duration, Vec<u8>), Box<dyn Error>> {
    let start = Instant::now();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["mc", "--netlist"])
        .arg(path)
        .args([
            "--source",
            "Vbias",
            "--probe",
            "v(n64)",
            "--mean",
            "0.75",
            "--sigma",
            "0.5",
            "--runs",
            "10000",
            "--seed",
            &u64::MAX.to_string(),
            "--threads",
            workers,
        ])
        .output()?;
    let elapsed = start.elapsed();
    if !output.status.success() {
        return Err(String::from_utf8_lossy(&output.stderr).into_owned().into());
    }
    Ok((elapsed, output.stdout))
}

fn main() -> Result<(), Box<dyn Error>> {
    let deck = Ladder::new()?;
    let mut serial = [Duration::ZERO; 3];
    let mut parallel = [Duration::ZERO; 3];
    for (one, twenty) in serial.iter_mut().zip(&mut parallel) {
        let (elapsed, reference) = measure(&deck.0, "1")?;
        *one = elapsed;
        let (elapsed, rows) = measure(&deck.0, "20")?;
        *twenty = elapsed;
        assert_eq!(rows.iter().filter(|&&b| b == b'\n').count(), 10001);
        assert!(rows == reference, "MC output differs between 1T and 20T");
    }
    serial.sort_unstable();
    parallel.sort_unstable();
    let speedup = serial[1].as_secs_f64() / parallel[1].as_secs_f64();
    println!(
        "10,000 ladder trials: 1T {:.3?}, 20T {:.3?}, {speedup:.2}x",
        serial[1], parallel[1]
    );
    assert!(
        speedup >= 4.,
        "expected at least 4x speedup on a 20-thread host"
    );
    Ok(())
}
