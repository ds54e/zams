use celox::{InterpBackend, Simulator};
use celox_sv_syntax::{lex, SourceMap};
use std::fs;
use std::path::{Path, PathBuf};
use veryl_metadata::Metadata;
use zams_cosim_runner_core::{Design, Language, Result};

// Match Zams project discovery without generating a build tree or lockfile.
fn project_files(root: &Path, metadata: &Metadata) -> Result<Vec<PathBuf>> {
    let sources = if metadata.build.source.as_os_str().is_empty() {
        &metadata.build.sources[..]
    } else {
        std::slice::from_ref(&metadata.build.source)
    };
    let mut dirs: Vec<_> = sources.iter().map(|dir| root.join(dir)).collect();
    let mut paths = Vec::new();
    while let Some(dir) = dirs.pop() {
        if dir.is_symlink() || (dir != root && dir.join("Veryl.toml").try_exists()?) {
            continue;
        }
        for entry in fs::read_dir(&dir).map_err(|e| format!("{}: {e}", dir.display()))? {
            let entry = entry?;
            let kind = entry.file_type()?;
            let path = entry.path();
            if kind.is_dir() && !entry.file_name().to_string_lossy().starts_with('.') {
                dirs.push(path);
            } else if kind.is_file() && path.extension().is_some_and(|ext| ext == "veryl") {
                paths.push(path);
            }
        }
    }
    paths.sort();
    paths.dedup();
    Ok(paths)
}

// Checkpoints omit filenames, so reject preprocessing (including `__FILE__)
// at the frontend's token boundaries before Celox can expand anything.
fn check_sv(path: &Path, text: &str) -> Result<()> {
    if !text.contains('`') {
        return Ok(());
    }
    let mut map = SourceMap::default();
    let file = map.add(path, text);
    let tokens = lex(&map, file)?;
    for (i, token) in tokens.iter().enumerate() {
        if !token.text.starts_with('`') {
            continue;
        }
        // A name improves the diagnostic but is never required for rejection.
        let name = if token.text == "`" {
            tokens.get(i + 1).and_then(|t| t.identifier()).unwrap_or("")
        } else {
            ""
        };
        let (_, line, column) = map.logical_location(token.origin.spelling);
        return Err(format!(
            "{}:{line}:{column}: unsupported SystemVerilog preprocessor directive {}{name}. Pass preprocessed SV.",
            path.display(), token.text
        )
        .into());
    }
    Ok(())
}

// Hash exactly the buffers compiled, including the manifest before the sources.
fn read(path: &Path, hash: &mut blake3::Hasher) -> Result<String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    hash.update(&(text.len() as u64).to_le_bytes());
    hash.update(text.as_bytes());
    Ok(text)
}

pub fn compile(design: &Design) -> Result<(Simulator<InterpBackend>, String)> {
    let mut hash = blake3::Hasher::new();
    hash.update(b"celox-0.16.1-interpreter-v1");
    let (paths, metadata) = match (design.lang, design.sources.as_slice()) {
        (Language::Veryl, [p]) if p.is_dir() || p.ends_with("Veryl.toml") => {
            let path = if p.is_dir() {
                p.join("Veryl.toml")
            } else {
                p.clone()
            };
            let metadata: Metadata = read(&path, &mut hash)?.parse()?;
            metadata.check()?;
            if !metadata.dependencies.is_empty() {
                return Err("external Veryl dependencies are unsupported".into());
            }
            let manifest = path.canonicalize()?;
            let root = manifest.parent().ok_or("missing project directory")?;
            (project_files(root, &metadata)?, Some(metadata))
        }
        _ => (design.sources.clone(), None),
    };
    if paths.is_empty() {
        return Err("expected at least one HDL source".into());
    }
    let mut texts = Vec::with_capacity(paths.len());
    for path in &paths {
        let text = read(path, &mut hash)?;
        if design.lang == Language::Sv {
            check_sv(path, &text)?;
        }
        texts.push(text);
    }
    let sources = texts
        .iter()
        .zip(&paths)
        .map(|(s, p)| (s.as_str(), p.as_path()))
        .collect();
    let mut builder = match design.lang {
        Language::Sv => Simulator::from_sv_sources(sources, &design.top),
        Language::Veryl => Simulator::from_sources(sources, &design.top),
    };
    if let Some(metadata) = metadata {
        builder = builder.with_metadata(metadata);
    }

    let sim = builder.four_state(true).build_interpreter()?;
    Ok((sim, hash.finalize().to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sv_directives_are_tokens_outside_comments_and_strings() {
        let path = Path::new("example.sv");
        let prefix = r#"
// `include "file.svh" `__FILE__
/* `ifdef DEBUG
   `define FLAG */
initial $display("escaped \" `ifndef FLAG `__LINE__");
wire \signal`name ;
"#;
        check_sv(path, prefix).unwrap();
        for name in ["include", "ifdef", "ifndef", "define"] {
            let text = format!("{prefix}/* before */ `{name} FLAG");
            let error = check_sv(path, &text).unwrap_err().to_string();
            assert!(error.contains(&format!("directive `{name}")), "{error}");
        }
    }

    #[test]
    fn sv_rejects_unknown_macros_operators_and_trailing_backticks() {
        for token in ["`USER_MACRO", "`timescale", "``", "`\"", "`;", "`"] {
            let text = format!("// comment\n  {token}");
            let error = check_sv(Path::new("example.sv"), &text).unwrap_err();
            assert!(error.to_string().starts_with("example.sv:2:3:"), "{error}");
        }
    }

    #[test]
    fn veryl_sources_select_only_listed_directories_and_deduplicate() {
        let root = Path::new("tests/hdl/pll");
        let files = |build: &str| {
            let text = format!("[project]\nname = \"pll\"\nversion = \"0.1.0\"\n[build]\n{build}");
            project_files(root, &text.parse().unwrap()).unwrap()
        };
        let rtl = root.join("rtl/divider.veryl");
        let tb = root.join("tb/scratch.veryl");
        assert!(files("sources = []").is_empty());
        assert_eq!(files(r#"sources = ["rtl"]"#), std::slice::from_ref(&rtl));
        assert_eq!(files(r#"sources = ["tb", "rtl", "rtl"]"#), [rtl, tb]);
    }
}
