//! Public benchmarks. Build both executables with scripts/zams-bench.sh.
#[path = "bench/corpus.rs"]
mod corpus;
#[cfg(test)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "bench/mismatch.rs"]
mod mismatch;
#[path = "bench/predictive.rs"]
mod predictive;
#[path = "bench/report.rs"]
mod report;
#[path = "../compile/sha256.rs"]
mod sha256;
#[path = "bench/vacask.rs"]
mod vacask;

use report::{Report, Row, State};
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    time::Instant,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

const HELP: &str = "zams-bench [--out DIR] [--format json|markdown] [--tier-b] [--verify]
  --warmup N    Discard N initial runs (default 0, release seal 1)
  --repeats M   Measure M runs (default 1, release seal 3)
  Run alongside the zams executable. Write status.md, status.json, timings.json
  and status.sha256 in DIR (default docs). --verify checks an existing seal.
  ZAMS_OSDI_DIR selects the trusted open-PDK bundle. NGSPICE and VACASK
  can select executable paths. --tier-b separately runs first-party
  zero-silicon predictive checks in DIR/tier-b (non-gating).";

struct Work {
    dir: PathBuf,
    zams: PathBuf,
}

impl Drop for Work {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

impl Work {
    fn new() -> Result<Self> {
        let zams = env::current_exe()?.with_file_name("zams");
        if !zams.is_file() {
            return Err("missing sibling zams executable, build with scripts/zams-bench.sh".into());
        }
        let dir = env::temp_dir()
            .canonicalize()?
            .join(format!("zams-bench-{}", std::process::id()));
        fs::create_dir(&dir)?;
        Ok(Self { dir, zams })
    }

    fn command(&self, exe: &Path) -> Command {
        let mut command = Command::new(exe);
        command
            .current_dir(&self.dir)
            .env("ZAMS_CACHE_DIR", self.dir.join("cache"))
            .env("TMPDIR", &self.dir)
            .env("LC_ALL", "C")
            .env("OMP_NUM_THREADS", "1");
        command
    }

    fn cli(&self, args: &[&str]) -> Command {
        let mut cmd = self.command(&self.zams);
        cmd.args(args);
        cmd
    }
}

fn run(cmd: &mut Command) -> Result<(Output, u128)> {
    let start = Instant::now();
    let output = cmd.output()?;
    let ns = start.elapsed().as_nanos();
    if ns == 0 {
        return Err("zero elapsed time".into());
    }
    Ok((output, ns))
}

fn stdout(out: Output) -> Result<String> {
    if !out.status.success() {
        return Err(format!("{} {}", out.status, String::from_utf8_lossy(&out.stderr)).into());
    }
    Ok(String::from_utf8(out.stdout)?)
}

fn finite(s: &str) -> Result<f64> {
    let n: f64 = s.parse()?;
    n.is_finite()
        .then_some(n)
        .ok_or_else(|| "non-finite measurement".into())
}

fn csv(data: &str, header: &str) -> Result<Vec<Vec<f64>>> {
    // Native model setup messages can precede the table.
    if data.contains("OSDI: Fatal:") {
        return Err("fatal OSDI diagnostic".into());
    }
    let mut lines = data.lines();
    if !lines.any(|s| s == header) {
        return Err(format!("missing CSV header {header}").into());
    }
    let width = header.split(',').count();
    lines
        .map(|line| {
            let row = line.split(',').map(finite).collect::<Result<Vec<_>>>()?;
            if row.len() != width {
                return Err("wrong CSV width".into());
            }
            Ok(row)
        })
        .collect()
}

fn main() -> Result<()> {
    let mut out = PathBuf::from("docs");
    let mut format = String::from("markdown");
    let mut warmup = 0usize;
    let mut repeats = 1usize;
    let mut tier_b = false;
    let mut verify = false;
    let mut args = env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--help" | "-h" => {
                println!("{HELP}");
                return Ok(());
            }
            "--out" => out = args.next().ok_or("expected directory")?.into(),
            "--format" => format = args.next().ok_or("expected format")?,
            "--warmup" => warmup = args.next().ok_or("expected warmup count")?.parse()?,
            "--repeats" => {
                repeats = args.next().ok_or("expected repeat count")?.parse()?;
                if repeats == 0 {
                    return Err("--repeats must be positive".into());
                }
            }
            "--tier-b" => tier_b = true,
            "--verify" => verify = true,
            _ => return Err(format!("unknown argument {arg}\n{HELP}").into()),
        }
    }
    if !matches!(format.as_str(), "json" | "markdown") {
        return Err("expected json or markdown".into());
    }
    if verify {
        report::verify(&out)?;
        println!("Verified status.sha256");
        return Ok(());
    }

    let work = Work::new()?;
    let report = Report::measure(warmup, repeats, |report| {
        corpus::benchmark(&work, report)?;
        mismatch::benchmark(&work, report);
        Ok(())
    })?;
    drop(work);
    let faults = report::self_check();
    let (json, md) = report.publish(&out, faults)?;
    print!("{}", if format == "json" { json } else { md });
    if tier_b {
        if let Err(e) = predictive::benchmark(&out.join("tier-b")) {
            eprintln!("Tier-B predictive check failed (non-gating): {e}");
        }
    }
    if !report.passed(faults) {
        return Err("benchmark gate failed".into());
    }
    Ok(())
}
