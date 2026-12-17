//! Project metadata from Veryl.toml. This front end accepts the [project]
//! table with single-line strings and string arrays. Reject unsupported
//! sections explicitly so build or dependency settings cannot be lost silently.

mod runner;
pub use runner::{VerylModule, VerylPort, VerylRunnerContract};

use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
    sync::Arc,
};

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VerylProject {
    pub manifest_path: PathBuf,
    pub manifest: VerylManifest,
}

/// Inputs for one project. Source order is lexical, not a dependency order.
/// A metadata-only project can still supply an existing netlist adapter.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VerylCompilationPlan {
    pub project: VerylProject,
    pub sources: Vec<PathBuf>,
    modules: BTreeMap<String, Arc<VerylModule>>,
}

fn io_error(path: &Path) -> impl FnOnce(std::io::Error) -> String + '_ {
    move |e| format!("{}: {e}", path.display())
}

impl VerylProject {
    /// Collect regular .veryl files owned by this manifest. Do not follow
    /// symlinks or descend into hidden directories or other projects.
    pub fn compilation_plan(self) -> Result<VerylCompilationPlan, String> {
        let root = self
            .manifest_path
            .parent()
            .ok_or("missing Veryl project directory")?;
        let root = if root.as_os_str().is_empty() {
            Path::new(".")
        } else {
            root
        };
        let mut pending = vec![root.to_owned()];
        let mut sources = Vec::new();
        while let Some(dir) = pending.pop() {
            let mut entries = fs::read_dir(&dir)
                .map_err(io_error(&dir))?
                .collect::<Result<Vec<_>, _>>()
                .map_err(io_error(&dir))?;
            entries.sort_by_key(|entry| entry.file_name());
            if dir != root && entries.iter().any(|e| e.file_name() == "Veryl.toml") {
                continue;
            }
            for entry in entries {
                let path = entry.path();
                let kind = entry.file_type().map_err(io_error(&path))?;
                if kind.is_dir() && !entry.file_name().to_string_lossy().starts_with('.') {
                    pending.push(path);
                } else if kind.is_file() && path.extension().is_some_and(|ext| ext == "veryl") {
                    sources.push(path);
                }
            }
        }
        sources.sort();
        let mut modules = BTreeMap::new();
        for path in &sources {
            let src = fs::read_to_string(path).map_err(io_error(path))?;
            runner::index_modules(path, &src, &mut modules)?;
        }
        Ok(VerylCompilationPlan {
            modules,
            project: self,
            sources,
        })
    }

    /// Search from a source file or directory up to the filesystem root.
    /// An invalid local manifest must never be masked by a parent project.
    pub fn discover(start: impl AsRef<Path>) -> Result<Option<Self>, String> {
        let start = start.as_ref();
        let path = start
            .canonicalize()
            .map_err(|e| format!("{}: {e}", start.display()))?;
        let dir = if path.is_dir() {
            path.as_path()
        } else {
            path.parent().ok_or("missing source directory")?
        };
        for ancestor in dir.ancestors() {
            let manifest_path = ancestor.join("Veryl.toml");
            match manifest_path.symlink_metadata() {
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
                Err(e) => return Err(format!("{}: {e}", manifest_path.display())),
                Ok(_) => {
                    return Ok(Some(Self {
                        manifest: VerylManifest::read(&manifest_path)?,
                        manifest_path,
                    }))
                }
            }
        }
        Ok(None)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VerylManifest {
    pub name: String,
    pub version: String,
    pub authors: Vec<String>,
    pub description: Option<String>,
    pub license: Option<String>,
    pub repository: Option<String>,
    pub categories: Vec<String>,
}

impl VerylManifest {
    /// Read a manifest at the given file path, retaining its location in errors.
    pub fn read(path: impl AsRef<Path>) -> Result<Self, String> {
        let path = path.as_ref();
        let src = fs::read_to_string(path).map_err(io_error(path))?;
        Self::parse(&src).map_err(|e| format!("{}: {e}", path.display()))
    }

    pub fn parse(src: &str) -> Result<Self, String> {
        let mut project = false;
        let mut keys = BTreeSet::new();
        let mut name = None;
        let mut version = None;
        let mut authors = Vec::new();
        let mut categories = Vec::new();
        let mut description = None;
        let mut license = None;
        let mut repository = None;

        for (index, line) in src.trim_start_matches('\u{feff}').lines().enumerate() {
            let error = |msg: &str| format!("Veryl.toml line {}: {msg}", index + 1);
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if line.starts_with('[') {
                let header = line.split('#').next().unwrap().trim();
                if header != "[project]" {
                    return Err(error(&format!("unsupported table {header}")));
                }
                if project {
                    return Err(error("duplicate [project]"));
                }
                project = true;
                continue;
            }
            if !project {
                return Err(error("expected [project]"));
            }
            let (key, value) = line
                .split_once('=')
                .ok_or_else(|| error("expected key = value"))?;
            let key = key.trim();
            if !keys.insert(key) {
                return Err(error(&format!("duplicate project.{key}")));
            }
            let field_error = |msg: &str| error(&format!("project.{key}: {msg}"));
            let mut rest = value.trim_start();
            match key {
                "authors" => authors = strings(&mut rest).map_err(field_error)?,
                "categories" => categories = strings(&mut rest).map_err(field_error)?,
                "name" => {
                    let text = string(&mut rest).map_err(field_error)?;
                    if text.is_empty()
                        || !text.bytes().enumerate().all(|(i, b)| {
                            b == b'_' || b.is_ascii_alphabetic() || (i > 0 && b.is_ascii_digit())
                        })
                    {
                        return Err(field_error("expected a Veryl identifier"));
                    }
                    name = Some(text);
                }
                "version" => {
                    let text = string(&mut rest).map_err(field_error)?;
                    if !semver(&text) {
                        return Err(field_error("expected a semantic version"));
                    }
                    version = Some(text);
                }
                "description" => description = Some(string(&mut rest).map_err(field_error)?),
                "license" => license = Some(string(&mut rest).map_err(field_error)?),
                "repository" => repository = Some(string(&mut rest).map_err(field_error)?),
                _ => return Err(field_error("unsupported field")),
            }
            if !rest.is_empty() && !rest.starts_with('#') {
                return Err(field_error("unexpected trailing text"));
            }
        }
        if !project {
            return Err("Veryl.toml: missing [project]".into());
        }
        Ok(Self {
            name: name.ok_or("Veryl.toml: missing project.name")?,
            version: version.ok_or("Veryl.toml: missing project.version")?,
            authors,
            categories,
            description,
            license,
            repository,
        })
    }
}

fn string(rest: &mut &str) -> Result<String, &'static str> {
    let mut chars = rest.chars();
    let Some(quote @ ('"' | '\'')) = chars.next() else {
        return Err("expected quoted string");
    };
    let mut text = String::new();
    while let Some(c) = chars.next() {
        match c {
            c if c == quote => {
                *rest = chars.as_str().trim_start();
                return Ok(text);
            }
            '\\' if quote == '"' => text.push(match chars.next() {
                Some(c @ ('"' | '\\')) => c,
                Some('n') => '\n',
                Some('r') => '\r',
                Some('t') => '\t',
                _ => return Err("unsupported string escape"),
            }),
            c if c.is_ascii_control() && c != '\t' => return Err("invalid control character"),
            c => text.push(c),
        }
    }
    Err("unterminated string")
}

fn strings(rest: &mut &str) -> Result<Vec<String>, &'static str> {
    *rest = rest
        .strip_prefix('[')
        .ok_or("expected string array")?
        .trim_start();
    let mut result = Vec::new();
    while !rest.starts_with(']') {
        result.push(string(rest)?);
        let Some(next) = rest.strip_prefix(',') else {
            break;
        };
        *rest = next.trim_start();
    }
    *rest = rest
        .strip_prefix(']')
        .ok_or("expected ',' or ']'")?
        .trim_start();
    Ok(result)
}

fn semver(version: &str) -> bool {
    fn number(s: &str) -> bool {
        !s.is_empty() && (s == "0" || !s.starts_with('0')) && s.bytes().all(|b| b.is_ascii_digit())
    }
    fn identifiers(s: &str, prerelease: bool) -> bool {
        s.split('.').all(|id| {
            !id.is_empty()
                && id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'-')
                && (!prerelease || !id.bytes().all(|b| b.is_ascii_digit()) || number(id))
        })
    }
    let mut core = version;
    if let Some((left, build)) = core.split_once('+') {
        if !identifiers(build, false) {
            return false;
        }
        core = left;
    }
    if let Some((left, pre)) = core.split_once('-') {
        if !identifiers(pre, true) {
            return false;
        }
        core = left;
    }
    core.split('.').count() == 3 && core.split('.').all(number)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn discovers_nearest_project_from_file_or_directory() -> Result<(), Box<dyn std::error::Error>>
    {
        use std::fs;
        let root = std::env::temp_dir().join(format!("zams-veryl-project-{}", std::process::id()));
        fs::create_dir(&root)?;
        let root = root.canonicalize()?;
        let nested = root.join("nested");
        let src = nested.join("src");
        fs::create_dir_all(&src)?;
        let file = src.join("controller.veryl");
        fs::write(&file, "")?;
        let outer = root.join("Veryl.toml");
        fs::write(&outer, "[project]\nname='outer'\nversion='0.1.0'")?;
        let project = VerylProject::discover(&file)?.unwrap();
        assert_eq!(project.manifest_path, outer);
        assert_eq!(project.manifest.name, "outer");
        assert_eq!(VerylProject::discover(&src)?, Some(project));

        let inner = nested.join("Veryl.toml");
        fs::write(&inner, "[project]\nname='inner'\nversion='1.0.0'")?;
        let project = VerylProject::discover(&file)?.unwrap();
        assert_eq!(project.manifest_path, inner);
        assert_eq!(project.manifest.name, "inner");
        for (line, reason) in [
            ("[build]", "unsupported table"),
            ("name='2bad'", "project.name"),
            ("version='1'", "project.version"),
        ] {
            fs::write(&inner, format!("[project]\n{line}"))?;
            let err = VerylProject::discover(&src).unwrap_err();
            assert!(
                err.contains(&inner.display().to_string())
                    && err.contains("line 2")
                    && err.contains(reason),
                "{err}"
            );
        }
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn sorted_project_inputs() -> Result<(), Box<dyn std::error::Error>> {
        let root = std::env::temp_dir().join(format!("zams-veryl-inputs-{}", std::process::id()));
        fs::create_dir(&root)?;
        let root = root.canonicalize()?;
        fs::write(
            root.join("Veryl.toml"),
            "[project]\nname='ctrl'\nversion='0.6.1'",
        )?;
        let project = VerylProject::discover(&root)?.unwrap();
        assert!(project.clone().compilation_plan()?.sources.is_empty());
        for dir in ["rtl", "ip", ".cache"] {
            fs::create_dir(root.join(dir))?;
        }
        fs::write(root.join("ip/Veryl.toml"), "invalid nested manifest")?;
        for file in ["ip/child.veryl", ".cache/old.veryl", "bridge.sv"] {
            fs::write(root.join(file), [0xff])?;
        }
        #[cfg(unix)]
        std::os::unix::fs::symlink(&root, root.join("rtl/loop"))?;
        let files = ["a.veryl", "rtl/b.veryl", "rtl/z.veryl"].map(|file| root.join(file));
        for file in files.iter().rev() {
            fs::write(file, "// controller")?;
        }
        let plan = project.clone().compilation_plan()?;
        assert_eq!(plan.project, project);
        assert_eq!(plan.sources, files);
        assert_eq!(project.compilation_plan()?, plan);
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn invalid_source_reports_its_path() -> Result<(), Box<dyn std::error::Error>> {
        let root = std::env::temp_dir().join(format!("zams-veryl-error-{}", std::process::id()));
        fs::create_dir(&root)?;
        let root = root.canonicalize()?;
        fs::write(
            root.join("Veryl.toml"),
            "[project]\nname='ctrl'\nversion='0.6.1'",
        )?;
        let source = root.join("broken.veryl");
        fs::write(&source, [0xff])?;
        let project = VerylProject::discover(&root)?.unwrap();
        let error = project.compilation_plan().unwrap_err();
        assert!(
            error.starts_with(&format!("{}: ", source.display())),
            "{error}"
        );
        fs::remove_dir_all(root)?;
        Ok(())
    }

    #[test]
    fn project_metadata() {
        let manifest = VerylManifest::parse(
            r#"
            [project] # controller
            name = '_ctrl2'
            version = "1.0.0-rc.2+build.01"
            authors = ["A, B", 'C #1',] # comments outside strings
            description = "A \"quoted\" # value"
            categories = []
        "#,
        )
        .unwrap();
        assert_eq!(manifest.name, "_ctrl2");
        assert_eq!(manifest.version, "1.0.0-rc.2+build.01");
        assert_eq!(manifest.authors, ["A, B", "C #1"]);
        assert_eq!(
            manifest.description.as_deref(),
            Some("A \"quoted\" # value")
        );
    }

    #[test]
    fn required_fields_and_diagnostics() {
        for (src, message) in [
            ("", "missing [project]"),
            ("name='ctrl'", "line 1: expected [project]"),
            ("[project]", "missing project.name"),
            ("[project]\nname='ctrl'", "missing project.version"),
            ("[project]\n[project]", "line 2: duplicate"),
            (
                "[project]\nname='a'\nname='b'",
                "line 3: duplicate project.name",
            ),
            ("[project]\nnam='ctrl'", "unsupported field"),
            ("[project]\nname='ctrl' extra", "trailing text"),
            ("[project]\nname='ctrl", "unterminated"),
            ("[project]\nauthors=['a' 'b']", "expected ','"),
        ] {
            let err = VerylManifest::parse(src).unwrap_err();
            assert!(err.contains(message), "{src}: {err}");
        }
    }

    #[test]
    fn rejects_invalid_names_and_versions() {
        for name in ["", "0ctrl", "ctrl core", "ctrl-path", "a.b"] {
            let src = format!("[project]\nname='{name}'\nversion='0.1.0'");
            assert!(VerylManifest::parse(&src)
                .unwrap_err()
                .contains("project.name"));
        }
        for version in [
            "",
            "1.2",
            "1.2.3.4",
            "1.02.3",
            "1.x.0",
            "1.2.3-01",
            "1.2.3+",
            "1.2.3-x..y",
        ] {
            let src = format!("[project]\nname='ctrl'\nversion='{version}'");
            assert!(VerylManifest::parse(&src)
                .unwrap_err()
                .contains("project.version"));
        }
    }
}
