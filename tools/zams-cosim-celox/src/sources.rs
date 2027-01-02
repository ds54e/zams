mod real_mux;

use super::Celox;
use celox::{ParserError, Simulator, SimulatorError, SimulatorErrorKind};
use celox_sv_syntax::{lex, Declarations, ExprKind, Options, Preprocessor, SourceMap};
use std::collections::HashSet;
use std::fmt::Write;
use std::fs;
use std::path::{Path, PathBuf};
use veryl_metadata::Metadata;
use zams_cosim_runner_core::{Design, Engine, Language, Result, TypedBackend};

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

// Preserve the original identity for ordinary sources, even when a comment,
// string or escaped identifier contains a backtick.
fn has_directive(path: &Path, text: &str) -> Result<bool> {
    if !text.contains('`') {
        return Ok(false);
    }
    let mut map = SourceMap::default();
    let file = map.add(path, text);
    Ok(lex(&map, file)?.iter().any(|t| t.text.starts_with('`')))
}

fn field(hash: &mut blake3::Hasher, bytes: &[u8]) {
    hash.update(&(bytes.len() as u64).to_le_bytes());
    hash.update(bytes);
}

// Use the native preprocessor behind celox_sv_analyzer::syntax::preprocess_sources.
// The analyzer is transitive only in the locked workspace. Keep the source map
// here so even a header's unexpanded definitions participate in the journal.
fn preprocess_sources(
    design: &Design,
    texts: &[(String, &Path)],
    hash: &mut blake3::Hasher,
) -> Result<String> {
    let mut unit = Preprocessor::new(Options {
        include_paths: design.include_dirs.clone(),
        ..Options::default()
    });
    hash.update(&(design.include_dirs.len() as u64).to_le_bytes());
    for dir in &design.include_dirs {
        field(hash, dir.as_os_str().as_encoded_bytes());
    }
    hash.update(&(design.defines.len() as u64).to_le_bytes());
    for definition in &design.defines {
        field(hash, definition.as_bytes());
        let (name, value) = definition.split_once('=').unwrap_or((definition, "1"));
        unit.preprocess(&format!("`define {name} {value}\n"), "<command-line>")?;
    }
    let mut expanded = String::new();
    let mut seen = HashSet::new();
    for (text, path) in texts {
        let result = unit.preprocess(text, path)?;
        for token in &result.observations {
            let id = token.origin.spelling.file;
            if seen.insert(id) {
                let file = unit.sources.file(id);
                field(hash, file.path.as_os_str().as_encoded_bytes());
                field(hash, file.text.as_bytes());
            }
        }
        for warning in &result.warnings {
            let (file, line, col) = unit.sources.logical_location(warning.span);
            eprintln!(
                "{}:{line}:{col}: warning: {:?}",
                file.display(),
                warning.kind
            );
        }
        // Match Celox's compilation-unit boundaries, including a newline
        // after any unterminated single-line comment.
        writeln!(
            expanded,
            "\n`line 1 {:?} 0\n{}",
            path.to_string_lossy(),
            result.text()
        )?;
    }
    field(hash, expanded.as_bytes());
    Ok(expanded)
}

fn read(path: &Path) -> Result<String> {
    let mut text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if text.starts_with('\u{feff}') {
        text.remove(0);
    }
    Ok(text)
}

fn read_sources<'a>(
    paths: impl IntoIterator<Item = &'a PathBuf>,
) -> Result<Vec<(String, &'a Path)>> {
    paths
        .into_iter()
        .map(|path| Ok((read(path)?, path.as_path())))
        .collect()
}

fn sv_sources<'a>(
    design: &Design,
    paths: &'a [PathBuf],
    hash: &mut blake3::Hasher,
) -> Result<Vec<(String, &'a Path)>> {
    // Match Celox's CLI: keep the first occurrence of each exact root path.
    // The preprocessor still expands includes at every use.
    let mut seen = HashSet::new();
    let texts = read_sources(paths.iter().filter(|path| seen.insert(path.as_os_str())))?;
    let mut active = !design.defines.is_empty() || !design.include_dirs.is_empty();
    for (text, path) in &texts {
        if active {
            break;
        }
        active = has_directive(path, text)?;
    }
    // W1 reserved this marker in the mixed format only. Keep the original
    // single-language byte stream intact unless preprocessing is active.
    if design.lang == Language::Mixed || active {
        hash.update(&u64::from(active).to_le_bytes());
        hash.update(&(texts.len() as u64).to_le_bytes());
    }
    for (text, _) in &texts {
        field(hash, text.as_bytes());
    }
    if !active {
        return Ok(texts);
    }
    let first = paths.first().ok_or("expected an SV source")?;
    let expanded = preprocess_sources(design, &texts, hash)?;
    Ok(vec![(expanded, first)])
}

fn sources<'a>(texts: &'a [(String, &Path)]) -> Vec<(&'a str, &'a Path)> {
    texts
        .iter()
        .map(|(text, path)| (text.as_str(), *path))
        .collect()
}

// Celox 0.19 extends a reduction before applying the inversion. A
// concatenation makes the entire unary expression self-determined so
// the inversion operates on one bit even in a wider context.
fn size_operands(text: &mut String, path: &Path, hash: &mut blake3::Hasher) -> Result<()> {
    if !["~|", "~&", "~^", "^~", "$itor"]
        .iter()
        .any(|op| text.contains(op))
    {
        return Ok(());
    }
    let tree = Declarations::parse(text, path)?;
    let mut edits = Vec::new();
    let mut runtime = None;
    for (_, expr) in tree.expression_nodes() {
        let (range, open, close) = match &expr.kind {
            ExprKind::Unary { operator, .. }
                if matches!(operator.as_str(), "~|" | "~&" | "~^" | "^~") =>
            {
                (expr.tokens, "{", "}")
            }
            // Celox's direct interpreter marks a narrow argument signed
            // before extending it. Materialize the signed 32-bit formal
            // first, using the argument's own sign for the extension.
            ExprKind::Call {
                expression,
                arguments,
            } if matches!(&tree.expression(*expression).kind, ExprKind::Name(n) if n.spelling == "$itor") =>
            {
                // Celox cannot fold integer casts in parameter initializers.
                if !runtime.get_or_insert_with(|| real_mux::runtime_tokens(&tree))
                    [expr.tokens.start]
                {
                    continue;
                }
                let [arg] = arguments.as_slice() else {
                    continue;
                };
                let Some(value) = arg.value else { continue };
                (tree.expression(value).tokens, "integer'(", ")")
            }
            _ => continue,
        };
        edits.push((tree.tokens[range.start].origin.spelling.start, open));
        edits.push((tree.tokens[range.end - 1].origin.spelling.end, close));
    }
    if !edits.is_empty() {
        // Enclose an inverted reduction used as the entire argument
        // inside the integer cast. Close the inner expression first.
        edits.sort_by_key(|&(offset, text)| (offset, matches!(text, "{" | ")")));
        let mut sized = String::new();
        let mut from = 0;
        for (offset, insertion) in edits {
            sized.push_str(&text[from..offset]);
            sized.push_str(insertion);
            from = offset;
        }
        sized.push_str(&text[from..]);
        field(hash, sized.as_bytes());
        *text = sized;
    }
    Ok(())
}

// These tags identify the elaborated design independently of the journal version.
const MIXED_TAG: &str = "celox-0.19.0-mixed-v1";
const INTERPRETER_TAG: &str = "celox-0.19.0-interpreter-v1";

pub fn compile(design: &Design) -> Result<Box<dyn TypedBackend>> {
    let mut hash = blake3::Hasher::new();
    let project = match (design.lang, design.sources.as_slice()) {
        (Language::Veryl | Language::Mixed, [p]) if p.is_dir() => Some(p.join("Veryl.toml")),
        (Language::Veryl | Language::Mixed, [p]) if p.ends_with("Veryl.toml") => Some(p.clone()),
        _ => None,
    };
    let mixed = design.lang == Language::Mixed;
    if mixed {
        hash.update(MIXED_TAG.as_bytes());
        hash.update(&[u8::from(project.is_some())]);
    } else {
        hash.update(INTERPRETER_TAG.as_bytes());
    }
    let (paths, metadata) = if let Some(path) = project {
        let manifest = read(&path)?;
        field(&mut hash, manifest.as_bytes());
        let metadata: Metadata = manifest.parse()?;
        metadata.check()?;
        if !metadata.dependencies.is_empty() {
            return Err("external Veryl dependencies are unsupported".into());
        }
        let manifest = zams_cosim_runner_core::clean_canonicalize(&path)?;
        let root = manifest.parent().ok_or("missing project directory")?;
        (project_files(root, &metadata)?, Some(metadata))
    } else {
        let metadata = if mixed {
            // Loose Veryl modules are visible to SV under their bare names.
            let mut md = Metadata::create_default("zams")?;
            md.build.omit_project_prefix = true;
            Some(md)
        } else {
            None
        };
        (design.sources.clone(), metadata)
    };
    if paths.is_empty() {
        return Err("expected at least one HDL source".into());
    }
    let (veryl_paths, sv_paths) = match design.lang {
        Language::Sv => (&[][..], paths.as_slice()),
        Language::Veryl => (paths.as_slice(), &[][..]),
        Language::Mixed => (paths.as_slice(), design.sv_sources.as_slice()),
    };
    let mut veryl_texts = read_sources(veryl_paths)?;
    if mixed {
        hash.update(&(veryl_texts.len() as u64).to_le_bytes());
    }
    for (text, _) in &veryl_texts {
        field(&mut hash, text.as_bytes());
    }
    let mut sv_texts = sv_sources(design, sv_paths, &mut hash)?;
    for (text, path) in &mut sv_texts {
        size_operands(text, path, &mut hash)?;
    }
    real_mux::guard(&mut sv_texts, &mut hash)?;
    // Keep existing journals valid for unchanged designs, but never replay
    // a journal made with the old, lossy pin connections.
    let mut frontend = super::veryl::Frontend::new(&sv_texts);
    for (text, path) in &mut veryl_texts {
        if let Some(lowered) = frontend.prepare(text, path)? {
            field(&mut hash, lowered.as_bytes());
            *text = lowered;
        }
    }
    let mut marked = HashSet::new();
    loop {
        let mut identity = hash.clone();
        if !marked.is_empty() {
            for (text, _) in &veryl_texts {
                field(&mut identity, text.as_bytes());
            }
        }
        let id = identity.finalize().to_string();
        let err = match build(design, &veryl_texts, &sv_texts, metadata.as_ref(), id) {
            Ok(backend) => return Ok(backend),
            Err(err) => err,
        };
        let Some(module) = err
            .downcast_ref::<SimulatorError>()
            .and_then(unresolved_width)
        else {
            return Err(err);
        };
        if !mixed
            || module == design.top
            || !marked.insert(module.to_owned())
            || !super::veryl::mark_template(&mut veryl_texts, module)
        {
            return Err(err);
        }
    }
}

fn unresolved_width(err: &SimulatorError) -> Option<&str> {
    match err.kind() {
        SimulatorErrorKind::SIRParser(ParserError::UnresolvedWidth { module, .. }) => Some(module),
        _ => None,
    }
}

fn build(
    design: &Design,
    veryl_texts: &[(String, &Path)],
    sv_texts: &[(String, &Path)],
    metadata: Option<&Metadata>,
    id: String,
) -> Result<Box<dyn TypedBackend>> {
    let declared = super::veryl::top_ports(veryl_texts, &design.top)?;
    // The builder is consumed by each build. Reuse the exact hashed sources
    // even if auto has to retry with the interpreter.
    let builder = || {
        let mut builder = match design.lang {
            Language::Sv => Simulator::from_sv_sources(sources(sv_texts), &design.top),
            Language::Veryl => Simulator::from_sources(sources(veryl_texts), &design.top),
            Language::Mixed => {
                Simulator::from_mixed_sources(sources(veryl_texts), sources(sv_texts), &design.top)
            }
        };
        if let Some(metadata) = metadata {
            builder = builder.with_metadata(metadata.clone());
        }
        for path in &design.observe {
            let mut names = path.split('.');
            let var = names.next_back().unwrap();
            builder = builder.live_signal(
                names.map(|n| (n.to_owned(), 0)).collect(),
                vec![var.to_owned()],
            );
        }
        builder.four_state(true)
    };
    if design.engine.use_jit(cfg!(any(
        all(
            target_os = "linux",
            any(target_arch = "x86_64", target_arch = "aarch64")
        ),
        all(target_os = "windows", target_arch = "x86_64")
    )))? {
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        match builder().build_native() {
            Ok(sim) => return Ok(Box::new(Celox::new(sim, id, declared.as_ref())?)),
            Err(err)
                if design.engine == Engine::Auto
                    && (design.lang != Language::Mixed || unresolved_width(&err).is_none()) =>
            {
                eprintln!(
                    "celox-cosim: note: native engine unavailable ({err}), using interpreter"
                );
            }
            Err(err) => return Err(err.into()),
        }
    }
    Ok(Box::new(Celox::new(
        builder().build_interpreter()?,
        id,
        declared.as_ref(),
    )?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checkpoint_tags_match_the_celox_pin() {
        let dep = include_str!("../Cargo.toml")
            .lines()
            .find(|line| line.starts_with("celox = "))
            .expect("missing Celox dependency");
        let (_, pin) = dep
            .split_once("version = \"=")
            .expect("expected an exact Celox pin");
        let (version, _) = pin.split_once('"').unwrap();
        assert_eq!(MIXED_TAG, format!("celox-{version}-mixed-v1"));
        assert_eq!(INTERPRETER_TAG, format!("celox-{version}-interpreter-v1"));
    }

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
        assert!(!has_directive(path, prefix).unwrap());
        for name in ["include", "ifdef", "ifndef", "define"] {
            let text = format!("{prefix}/* before */ `{name} FLAG");
            assert!(has_directive(path, &text).unwrap());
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
