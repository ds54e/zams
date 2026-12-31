//! Each lane starts a fresh CLI process. This isolates both the HDL cwd and
//! the process-wide result writer, even on a peer crash or journal error.
use super::{fs, quoted, ExitCode, Flags, Json, Path, PathBuf, Result};
use crate::{
    cosim::stim,
    machine::{array, object},
    outcome, Exit,
};
use std::{
    collections::BTreeSet,
    io::Write,
    process::Command,
    sync::atomic::{AtomicUsize, Ordering},
};

const USAGE: &str = r#"Usage: zams study branches MANIFEST --out DIR [--threads N] [--json]
Paths are relative to MANIFEST. Use the same cosim options as the parent.
{"schema":"zams.branches/1","checkpoint":"parent.ckp","cosim":{"--netlist":"dut.sp","--sv":"dut.sv","--top":"dut","--connect":"map.json"},"branches":[{"name":"a","stim":"a.dtl"}]}
Each branch needs a new subdirectory. A header-only timeline replays unchanged."#;

struct Branch {
    name: String,
    stim: PathBuf,
}
struct Plan {
    image: PathBuf,
    options: Flags,
    branches: Vec<Branch>,
}
impl Plan {
    fn parse(text: &str, base: &Path) -> Result<Self> {
        let mut j = Json::new(text, "branches");
        let (mut schema, mut image, mut options, mut branches) = (None, None, Flags::new(), vec![]);
        let mut names = BTreeSet::new();
        j.object(|k, j| {
            match k {
                "schema" => schema = Some(j.string()?),
                "checkpoint" => image = Some(base.join(j.string()?)),
                "cosim" => j.object(|key, j| {
                    let value = j.string()?;
                    if value.starts_with("--") || value == "-h" || value == "-o" {
                        return Err(format!("invalid value for {key}").into());
                    }
                    let value = match key {
                        "--netlist" | "--connect" | "--config" | "--sv" | "--veryl" | "-f"
                        | "--digital-bin" | "--sv-bin" | "--xezim-bin" | "--veryl-runner"
                        | "--parasitics" | "--sv-include" | "--include-dir" | "-I" => {
                            super::path(base, &value)?
                        }
                        "--threads" | "--top" | "--mode" | "--tick" | "--sync"
                        | "--digital-backend" | "--sv-backend" | "--digital-engine"
                        | "--max-step" | "--errpreset" | "--wave-grid" | "--noise-seed"
                        | "--noise-fmax" | "--noise-fmin" | "--noise-flicker" | "--noise-scale"
                        | "--probe" | "--min-pulse-ps" | "--define" | "-D" | "--set" | "--temp"
                        | "--variation" | "--param-seed" | "--runner-a2d" | "--runner-d2a" => value,
                        _ => return Err(format!("unsupported branch option {key}").into()),
                    };
                    options.insert(key.into(), value);
                    Ok(())
                })?,
                "branches" => {
                    branches = j.array(|j| {
                        let (mut name, mut stim) = (None, None);
                        j.object(|k, j| {
                            match k {
                                "name" => name = Some(j.string()?),
                                "stim" => stim = Some(base.join(j.string()?)),
                                _ => return Err(format!("unknown branch field {k}").into()),
                            }
                            Ok(())
                        })?;
                        let name = name.ok_or("missing branch name")?;
                        if name.is_empty()
                            || name.starts_with('.')
                            || !name
                                .bytes()
                                .all(|c| c.is_ascii_alphanumeric() || b"._-".contains(&c))
                            || !names.insert(name.clone())
                        {
                            return Err(format!("invalid or duplicate branch name {name:?}").into());
                        }
                        Ok(Branch {
                            name,
                            stim: stim.ok_or("missing branch stim")?,
                        })
                    })?
                }
                _ => return Err(format!("unknown manifest field {k}").into()),
            }
            Ok(())
        })?;
        if schema.as_deref() != Some("zams.branches/1")
            || !j.rest().is_empty()
            || branches.is_empty()
            || options.is_empty()
        {
            return Err(USAGE.into());
        }
        Ok(Self {
            image: image.ok_or("missing checkpoint")?,
            options,
            branches,
        })
    }
}

struct Batch {
    executable: PathBuf,
    image: PathBuf,
    options: Flags,
    out: PathBuf,
    runtime_inputs: Vec<(PathBuf, PathBuf)>,
}

impl Batch {
    fn execute(&self, b: &Branch) -> Result<(Exit, String)> {
        let dir = self.out.join(&b.name);
        fs::create_dir(&dir).map_err(outcome::output)?;
        for (src, relative) in &self.runtime_inputs {
            let dest = dir.join(relative);
            fs::create_dir_all(dest.parent().unwrap()).map_err(outcome::output)?;
            fs::copy(src, dest).map_err(outcome::output)?;
        }
        let output = Command::new(&self.executable)
            .current_dir(&dir)
            .args(["cosim", "--json", "--restart"])
            .arg(&self.image)
            .arg("--branch-stim")
            .arg(&b.stim)
            .args(["--fst-out", "cosim.fst"])
            .args(self.options.iter().flat_map(|(k, v)| [k, v]))
            .args(crate::cards::startup_args())
            .output()
            .map_err(outcome::execution)?;
        fs::write(dir.join("stderr.log"), &output.stderr).map_err(outcome::output)?;
        let exit = Exit::from_code(output.status.code());
        if output.stdout.is_empty() {
            return Err(outcome::execution("branch ended without a report"));
        }
        fs::write(dir.join("result.json"), &output.stdout).map_err(outcome::output)?;
        let text = std::str::from_utf8(&output.stdout).map_err(outcome::execution)?;
        let detail = branch_detail(text).map_err(outcome::execution)?;
        Ok((exit, detail))
    }
}

fn branch_detail(text: &str) -> Result<String> {
    let child = object(text)?;
    let mut detail = String::new();
    for key in ["status", "summary", "diagnostics", "checks", "artifacts"] {
        if let Some(value) = child.get(key) {
            detail.push_str(&format!(",{key:?}:{value}"));
        }
    }
    // A restore produces one cosim run, or none on an early error. Forward
    // its original scalar tokens so the result writer builds the same metrics.
    if let Some(runs) = child.get("runs") {
        if let Some(run) = array(runs)?.first() {
            if let Some(results) = object(run)?.get("results") {
                detail.push_str(&format!(r#","results":{results}"#));
            }
        }
    }
    Ok(detail)
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(outcome::stdout(), "{USAGE}")?;
        return Ok(ExitCode::SUCCESS);
    }
    let (manifest, args) = args.split_first().ok_or(USAGE)?;
    let flags = crate::parse_flags(args.iter().cloned(), &["--out", "--threads"])?.ok_or(USAGE)?;
    let total = flags
        .get("--threads")
        .map_or("1", String::as_str)
        .parse::<std::num::NonZeroUsize>()?
        .get();
    let out = PathBuf::from(flags.get("--out").ok_or(USAGE)?);
    outcome::phase(Exit::Input);
    let manifest = zams_api::clean_canonicalize(Path::new(manifest))?;
    let base = manifest.parent().ok_or("invalid manifest path")?;
    let Plan {
        image,
        mut options,
        branches,
    } = Plan::parse(
        &crate::source_text::read_input_text(&manifest, crate::source_text::MAX_CONFIG_BYTES)?,
        base,
    )?;
    let snapshot = stim::Image::load(image.to_str().ok_or("invalid checkpoint path")?)?;
    // Older named-island images store workers per island. Their identity
    // also binds the original total, which the manifest can supply.
    let workers = options
        .entry("--threads".into())
        .or_insert(snapshot.workers()?.to_string())
        .parse::<std::num::NonZeroUsize>()?
        .get();
    options
        .entry("--sync".into())
        .or_insert_with(|| "auto".into());
    let lanes = (total / workers).max(1).min(branches.len());
    let mut runtime_inputs = vec![];
    let (runtime, mut inputs) = stim::study_files(&options)?;
    for file in runtime {
        let src = base.join(&file);
        if !src.is_file() {
            return Err(outcome::input(format!(
                "missing HDL input: {}",
                src.display()
            )));
        }
        if !file.is_absolute() {
            runtime_inputs.push((src.clone(), file));
        }
        inputs.insert(src);
    }
    let digest = || {
        inputs
            .iter()
            .map(|p| zams_cli::pdk_install::sha256_file(p))
            .collect::<Result<Vec<_>>>()
    };
    let original = digest()?;
    fs::create_dir_all(&out).map_err(outcome::output)?;
    let batch = Batch {
        executable: std::env::current_exe()?,
        image: snapshot.path(),
        options,
        out,
        runtime_inputs,
    };
    let next = AtomicUsize::new(0);
    let mut rows = std::thread::scope(|scope| {
        let worker = || {
            let mut rows = vec![];
            loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                let Some(b) = branches.get(i) else { break };
                let (exit, detail) = match batch.execute(b) {
                    Ok(result) => result,
                    Err(e) => (
                        outcome::classify(e.as_ref()),
                        format!(
                            ",\"status\":\"ERROR\",\"reason\":{}",
                            quoted(&e.to_string())
                        ),
                    ),
                };
                let dir = batch.out.join(&b.name);
                let row = format!(
                    r#"{{"analysis":"cosim","name":{},"exit_code":{},"directory":{}{detail}}}"#,
                    quoted(&b.name),
                    exit as u8,
                    quoted(&dir.to_string_lossy())
                );
                rows.push((i, exit, row));
            }
            rows
        };
        let jobs: Vec<_> = (0..lanes).map(|_| scope.spawn(worker)).collect();
        jobs.into_iter()
            .flat_map(|j| j.join().unwrap())
            .collect::<Vec<_>>()
    });
    rows.sort_by_key(|r| r.0);
    let mut exit = Exit::Ok;
    for (_, e, _) in &rows {
        exit = exit.merge(*e);
    }
    let rows = rows.into_iter().map(|r| r.2).collect::<Vec<_>>().join(",");
    writeln!(outcome::stdout(), r#"{{"runs":[{rows}]}}"#).map_err(outcome::output)?;
    if digest()? != original {
        return Err(outcome::input("peer inputs changed during study"));
    }
    Ok(ExitCode::from(exit as u8))
}
