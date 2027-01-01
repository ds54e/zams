//! Public benchmarks. Build both executables with scripts/zams-bench.sh.
#[path = "bench/corpus.rs"]
mod corpus;
#[cfg(all(test, unix))]
#[path = "../../tests/support/executable.rs"]
mod executable;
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
#[path = "bench/small.rs"]
mod small;
#[path = "bench/vacask.rs"]
mod vacask;

use report::{Report, Row, State};
use std::io::Write as _;
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    time::Instant,
};
use zams_cli::phase_counters::PhaseCounters;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

const HELP: &str = "zams-bench [--out DIR] [--format json|csv|markdown] [--tier-b] [--verify]
  --small-decks  Run only the Python 3 small-deck gate in fresh DIR/small (1 warmup, >=5 repeats)
  --phase-counters   Include sim phase counters in transient case JSON
  --warmup N    Discard N initial timings (default 0, release seal 1)
  --repeats M   Measure M runs, M > 0 (default 1, release seal 3)
  --format      Print JSON, CSV case results or Markdown (default) to stdout
  Run Zams using the sibling zams executable. Write status.md, status.json, timings.json
  and status.sha256 in DIR (default docs). --verify checks an existing seal.
  ZAMS_OSDI_DIR selects the trusted open-PDK bundle. NGSPICE selects required
  ngspice-47 KLU and VACASK selects optional VACASK 0.3.4. Explicit paths
  must work. --tier-b separately runs first-party
  zero-silicon predictive checks in DIR/tier-b (non-gating).";

struct Work {
    dir: PathBuf,
    zams: PathBuf,
    phase_counters: bool,
}

impl Drop for Work {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

impl Work {
    fn new(phase_counters: bool) -> Result<Self> {
        let zams =
            zams_cli::env_compat::executable_path(env::current_exe()?.with_file_name("zams"));
        if !zams.is_file() {
            return Err("missing sibling zams executable, build with scripts/zams-bench.sh".into());
        }
        let dir = zams_api::clean_canonicalize(&env::temp_dir())?
            .join(format!("zams-bench-{}", std::process::id()));
        fs::create_dir(&dir)?;
        Ok(Self {
            dir,
            zams,
            phase_counters,
        })
    }

    fn command(&self, exe: &Path) -> Command {
        let mut command = zams_cli::env_compat::child_command(exe);
        zams_cli::env_compat::set_child_temp_dir(&mut command, &self.dir);
        command
            .current_dir(&self.dir)
            .env("ZAMS_CACHE_DIR", self.dir.join("cache"))
            .env("LC_ALL", "C")
            .env("OMP_NUM_THREADS", "1");
        command
    }

    fn cli(&self, args: &[&str]) -> Command {
        let mut cmd = self.command(&self.zams);
        cmd.args(args);
        if self.phase_counters && args.first() == Some(&"sim") {
            cmd.arg("--phase-counters");
        }
        cmd
    }

    fn sim_counters(&self, out: &Output) -> Result<Option<PhaseCounters>> {
        if self.phase_counters && out.status.success() {
            return Ok(Some(PhaseCounters::from_stderr(&String::from_utf8_lossy(
                &out.stderr,
            ))?));
        }
        Ok(None)
    }
}

fn run(cmd: &mut Command) -> Result<(Output, u128)> {
    let start = Instant::now();
    let output = cmd
        .output()
        .map_err(|e| format!("starting {}: {e}", Path::new(cmd.get_program()).display()))?;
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
    let mut lines = lines.peekable();
    if lines.peek().is_none() {
        return Err("empty CSV table".into());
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

fn main() -> std::process::ExitCode {
    match benchmark() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            let _ = writeln!(std::io::stderr(), "zams-bench: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}

fn benchmark() -> Result<()> {
    let mut out = PathBuf::from("docs");
    let mut format = String::from("markdown");
    let mut warmup = 0usize;
    let mut repeats = 1usize;
    let mut small_decks = false;
    let mut tier_b = false;
    let mut phase_counters = false;
    let mut verify = false;
    let mut args = zams_cli::env_compat::arguments()?.into_iter();
    let mut seen = std::collections::BTreeSet::new();
    while let Some(arg) = args.next() {
        if !seen.insert(arg.clone()) {
            return Err(format!("repeated option {arg}").into());
        }
        match arg.as_str() {
            "--help" | "-h" if args.len() == 0 && seen.len() == 1 => {
                writeln!(std::io::stdout(), "{HELP}")?;
                return Ok(());
            }
            "--out" => {
                out = args
                    .next()
                    .filter(|path| !path.starts_with('-'))
                    .ok_or("expected directory after --out")?
                    .into();
            }
            "--format" => format = args.next().ok_or("expected value after --format")?,
            "--warmup" | "--repeats" => {
                let value = args
                    .next()
                    .ok_or_else(|| format!("expected count after {arg}"))?;
                let count = zams_cli::numeric::integer(&value)
                    .map_err(|_| format!("invalid count for {arg}: {value:?}"))?;
                if arg == "--warmup" {
                    warmup = count;
                } else if count == 0 {
                    return Err("--repeats must be positive".into());
                } else {
                    repeats = count;
                }
            }
            "--small-decks" => small_decks = true,
            "--tier-b" => tier_b = true,
            "--phase-counters" => phase_counters = true,
            "--verify" => verify = true,
            _ => return Err(format!("unknown argument {arg}\n{HELP}").into()),
        }
    }
    if !matches!(format.as_str(), "json" | "csv" | "markdown") {
        return Err("expected json, csv or markdown after --format".into());
    }
    warmup
        .checked_add(repeats)
        .ok_or("--warmup + --repeats overflow")?;
    if small_decks {
        if tier_b
            || verify
            || phase_counters
            || seen.contains("--format")
            || (seen.contains("--warmup") && warmup != 1)
            || (seen.contains("--repeats") && repeats < 5)
        {
            return Err(
                "use --small-decks with --out, one warmup and at least five repeats".into(),
            );
        }
        return small::benchmark(&out, repeats.max(5));
    }
    if verify {
        report::verify(&out)?;
        writeln!(std::io::stdout(), "Verified status.sha256")?;
        return Ok(());
    }

    let work = Work::new(phase_counters)?;
    let report = Report::measure(warmup, repeats, |report| {
        corpus::benchmark(&work, report)?;
        mismatch::benchmark(&work, report);
        Ok(())
    })?;
    drop(work);
    let faults = report::self_check();
    let (json, md) = report.publish(&out, faults)?;
    let summary = match format.as_str() {
        "json" => json,
        "csv" => report.csv(),
        _ => md,
    };
    write!(std::io::stdout(), "{summary}")?;
    if tier_b {
        if let Err(e) = predictive::benchmark(&out.join("tier-b"), phase_counters) {
            let _ = writeln!(
                std::io::stderr(),
                "Tier-B predictive check failed (non-gating): {e}"
            );
        }
    }
    if !report.passed(faults) {
        return Err("benchmark gate failed".into());
    }
    Ok(())
}

#[test]
fn csv_requires_a_complete_finite_table_after_setup() {
    let header = "source_value,v(out)";
    let table = format!("setup\n{header}\n0,0\n1,0.5\n");
    assert_eq!(csv(&table, header).unwrap(), [[0., 0.], [1., 0.5]]);
    for bad in [
        table.replace("setup", "OSDI: Fatal: bad model"),
        table.replace(header, "source_value,v(in)"),
        table.replace("1,0.5", "1"),
        table.replace("1,0.5", "1,0.5,0"),
        table.replace("0.5", "NaN"),
        table.replace("0.5", "inf"),
        format!("{header}\n"),
    ] {
        assert!(csv(&bad, header).is_err(), "{bad}");
    }
}
