use crate::{env_compat, osdi_dir, Result, Scratch};
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use zams_solve::{fnv1a, FNV_OFFSET};
use zams_vams::{compile_vams, ElaborateOptions};

const HELP: &str = "Usage: zams compile FILE.vams [--cache-dir DIR] [--top MODULE]
  --vams FILE   Alternative to the positional input
  --cache-dir DIR      Overrides ZAMS_CACHE_DIR (default: zams/osdi under XDG_CACHE_HOME or ~/.cache)
  --openvaf-bin FILE   Select the compiler (overrides ZAMS_OPENVAF_BIN)
  --osdi-dir DIR       Select the bundle (overrides ZAMS_OSDI_DIR)
Print the OSDI path. Its directory also contains model.va, ams.toml and model.osdi.sha256.";

fn compiler(flags: &BTreeMap<String, String>) -> Result<PathBuf> {
    let path = if let Some(bin) = flags.get("--openvaf-bin") {
        bin.into()
    } else if let Some(dir) = flags.get("--osdi-dir") {
        Path::new(dir).join("bin/openvaf-r")
    } else if let Some(bin) = env_compat::OPENVAF_BIN.absolute_path()? {
        bin
    } else {
        osdi_dir(None)?.join("bin/openvaf-r")
    };
    path.canonicalize()
        .map_err(|e| format!("compiler {}: {e}", path.display()).into())
}

fn cache_dir(flags: &BTreeMap<String, String>) -> Result<PathBuf> {
    if let Some(dir) = flags.get("--cache-dir") {
        return Ok(dir.into());
    }
    if let Some(path) = env_compat::CACHE_DIR.absolute_path()? {
        return Ok(path);
    }
    let base = match env_compat::absolute_env_path("XDG_CACHE_HOME")? {
        Some(path) => path,
        None => env_compat::absolute_env_path("HOME")?
            .ok_or("set --cache-dir or XDG_CACHE_HOME")?
            .join(".cache"),
    };
    Ok(base.join("zams/osdi"))
}

pub(super) struct Artifact {
    pub path: PathBuf,
    pub model: String,
}

pub(super) fn build(flags: &BTreeMap<String, String>) -> Result<Artifact> {
    let src = flags.get("--vams").ok_or("missing .vams input")?;
    let text = fs::read_to_string(src).map_err(|e| format!("{src}: {e}"))?;
    let opts = ElaborateOptions {
        top_module: flags.get("--top").cloned(),
        ..Default::default()
    };
    let out = compile_vams(&text, &opts).map_err(|ds| {
        ds.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join("\n")
    })?;
    for diagnostic in &out.diagnostics {
        eprintln!("{src}: {diagnostic}");
    }
    let va = out.analog_ir.emit_openvaf_va();
    let bin = compiler(flags)?;
    let metadata = bin.metadata()?;
    let compiler_id = format!(
        "{}:{}:{:?}:--target_cpu generic",
        bin.display(),
        metadata.len(),
        metadata.modified()?
    );
    let hash = [
        compiler_id.as_bytes(),
        va.as_bytes(),
        out.ams_toml.as_bytes(),
    ]
    .into_iter()
    .fold(FNV_OFFSET, fnv1a);
    let cache = cache_dir(flags)?;
    fs::create_dir_all(&cache)?;
    let dir = cache.canonicalize()?.join(format!("{hash:016x}"));
    if !dir.exists() {
        // Publish the model, metadata and digest at once. Concurrent corner runs may compile the same source.
        let stage = Scratch::in_dir(&cache)?;
        fs::write(stage.0.join("model.va"), &va)?;
        fs::write(stage.0.join("ams.toml"), &out.ams_toml)?;
        let run = Command::new(&bin)
            .current_dir(&stage.0)
            .args(["--target_cpu", "generic", "model.va", "-o", "model.osdi"])
            .output()
            .map_err(|e| format!("running {}: {e}", bin.display()))?;
        if !run.status.success() {
            return Err(format!(
                "openvaf-r failed ({}): {}",
                run.status,
                String::from_utf8_lossy(&run.stderr)
            )
            .into());
        }
        let digest = osdi_sha256(&stage.0.join("model.osdi"))?;
        fs::write(stage.0.join("model.osdi.sha256"), digest)?;
        if let Err(e) = fs::rename(&stage.0, &dir) {
            if !dir.is_dir() {
                return Err(e.into());
            }
        }
    }
    let path = dir.join("model.osdi");
    verify_osdi_digest(&path, true)?;
    if fs::read_to_string(dir.join("model.va"))? != va
        || fs::read_to_string(dir.join("ams.toml"))? != out.ams_toml
    {
        return Err(format!("inconsistent compile cache entry {}", dir.display()).into());
    }
    Ok(Artifact {
        path,
        model: out.analog_ir.module_name,
    })
}

// A compile-cache hit always needs its sidecar. Standalone deck libraries
// can also carry a digest when supplied directly to the simulator.
pub(super) fn verify_osdi_digest(path: &Path, required: bool) -> Result<()> {
    let sidecar = path.with_added_extension("sha256");
    let recorded = match fs::read_to_string(&sidecar) {
        Ok(text) => text,
        Err(e) if !required && e.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(e) => return Err(format!("cannot verify OSDI {}: {e}", sidecar.display()).into()),
    };
    if osdi_sha256(path)? != recorded.trim_end() {
        return Err(format!(
            "OSDI SHA-256 mismatch for {}; rebuild the artifact",
            path.display()
        )
        .into());
    }
    Ok(())
}

fn osdi_sha256(path: &Path) -> Result<String> {
    let meta = fs::metadata(path).map_err(|e| format!("OSDI {}: {e}", path.display()))?;
    if !meta.is_file() || meta.len() == 0 {
        return Err(format!("invalid OSDI artifact {}", path.display()).into());
    }
    // Hash stdin so filenames (including newlines) cannot affect the digest format.
    let run = Command::new("/usr/bin/sha256sum")
        .stdin(fs::File::open(path)?)
        .output()?;
    if !run.status.success() {
        return Err(format!(
            "sha256sum failed for {}: {}",
            path.display(),
            String::from_utf8_lossy(&run.stderr)
        )
        .into());
    }
    let output = std::str::from_utf8(&run.stdout)?;
    Ok(output
        .split_whitespace()
        .next()
        .ok_or("missing SHA-256 digest")?
        .to_owned())
}

pub(super) fn run(mut args: Vec<String>) -> Result<()> {
    if args.first().is_some_and(|s| !s.starts_with('-')) {
        args.insert(0, "--vams".into());
    }
    let Some(flags) = crate::parse_flags(
        args,
        &[
            "--vams",
            "--top",
            "--cache-dir",
            "--openvaf-bin",
            "--osdi-dir",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    println!("{}", build(&flags)?.path.display());
    Ok(())
}
