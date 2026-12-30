//! Startup files are data, never control scripts. In particular a sourcepath
//! entry must never extend the set of trusted native library directories.
use super::{file_arg, lowercase, pdk_path, split, Result, SourceLine, SpiceLine};
use std::io::Write as _;
use std::{
    env,
    path::{Path, PathBuf},
};
use zams_cli::{
    env_compat::{setting, ZamsPaths, OSDI_DIR},
    pdk_install::{Engine, ModelStore},
};

#[derive(Default)]
pub(super) struct Startup {
    pub paths: Vec<PathBuf>,
    pub cards: Vec<SpiceLine>,
    pub file: Option<PathBuf>,
}

struct Kit {
    root: PathBuf,
    name: PathBuf,
}

impl Kit {
    fn active() -> Result<Option<Self>> {
        let cwd = env::current_dir()?;
        let root = setting("PDK_ROOT").map(|r| cwd.join(r));
        let name = setting("PDK").unwrap_or_default();
        if name.is_absolute() {
            return Ok(Some(Self {
                root: name.parent().unwrap_or(&name).to_owned(),
                name: name.file_name().unwrap_or_default().into(),
            }));
        }
        if !super::below_root(&name) {
            return Ok(None);
        }
        if let Some(root) = root {
            return Ok(Some(Self { root, name }));
        }
        if !name.as_os_str().is_empty() {
            for root in ZamsPaths::from_env()?.pdk_roots() {
                if root.join(&name).is_dir() {
                    return Ok(Some(Self { root, name }));
                }
            }
        }
        Ok(None)
    }

    fn dir(&self) -> PathBuf {
        self.root.join(&self.name)
    }
}

fn operand(dir: &Path, text: &str, kit: Option<&Kit>) -> Result<PathBuf> {
    if text.is_empty() || text.contains([';', '`', '\0']) || text.contains("$(") {
        return Err("invalid .spiceinit path".into());
    }
    let path = if pdk_path::has_variable(text) {
        let kit = kit.ok_or("set PDK_ROOT and PDK for .spiceinit paths")?;
        if kit.name.as_os_str().is_empty() && pdk_path::uses_kit(text) {
            return Err("set PDK for .spiceinit paths".into());
        }
        // An absolute PDK is a complete directory on its own. Only its
        // final component belongs after a separately expanded PDK_ROOT.
        if !pdk_path::uses_root(text) && setting("PDK").is_some_and(|p| p.is_absolute()) {
            pdk_path::substitute(text, &kit.root, &kit.dir())
        } else {
            pdk_path::substitute(text, &kit.root, &kit.name)
        }
    } else {
        text.into()
    };
    Ok(dir.join(path))
}

fn trusted(path: &Path, kit: Option<&Kit>) -> Result<bool> {
    let inside = |dir: PathBuf| {
        zams_api::clean_canonicalize(&dir).is_ok_and(|root| {
            root.parent().is_some() && crate::canonical_relative(path, &root).is_some()
        })
    };
    if kit.is_some_and(|k| inside(k.dir())) || OSDI_DIR.absolute_path()?.is_some_and(inside) {
        return Ok(true);
    }
    // A package/cache fallback is trusted only for installed engine files.
    // In particular, never grant trust to an entire source checkout.
    let store = ModelStore::open(None)?;
    for engine in Engine::ALL {
        if path.ends_with(engine.filename()) {
            if let Some(file) = store.engine(engine)? {
                if zams_api::clean_canonicalize(&file.path)? == path && !file.path.is_symlink() {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

fn osdi_card(name: &str, path: &Path, kit: Option<&Kit>) -> Result<String> {
    if !path.is_file() || path.extension().is_none_or(|ext| ext != "osdi") || !trusted(path, kit)? {
        return Err(format!("untrusted osdi {name}: expected an .osdi file inside the active PDK or installed OSDI store").into());
    }
    let path = path.to_str().ok_or("non-UTF-8 osdi path")?;
    if path.contains(['\n', '\r']) {
        return Err("invalid osdi path".into());
    }
    Ok(format!("pre_osdi {path}"))
}

// Both ordinary cards and .control commands have already been resolved
// relative to their physical file. Pass only the checked path to the loader.
pub(super) fn confined_osdi(name: &str) -> Result<String> {
    let path = zams_api::clean_canonicalize(Path::new(name))
        .map_err(|e| format!("cannot resolve osdi {name}: {e}"))?;
    osdi_card(name, &path, Kit::active()?.as_ref())
}

impl Startup {
    pub fn read(deck: &Path) -> Result<Self> {
        let kit = Kit::active()?;
        let mut dirs = vec![env::current_dir()?, deck.parent().unwrap().to_owned()];
        if let Some(k) = &kit {
            dirs.extend([k.dir().join("libs.tech/ngspice"), k.dir()]);
        }
        let mut init = Self::default();
        let Some(file) = dirs
            .into_iter()
            .map(|d| d.join(".spiceinit"))
            .find(|p| p.is_file())
        else {
            return Ok(init);
        };
        let dir = file.parent().unwrap();
        let src = crate::source_text::read_bounded_regular_string(
            &file,
            crate::source_text::MAX_CONFIG_BYTES,
        )
        .map_err(|e| format!("{}: {e}", file.display()))?;
        for (i, raw) in src.lines().enumerate() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with(['*', '#']) {
                continue;
            }
            let origin = SourceLine {
                file: file.as_path().into(),
                line: i + 1,
            };
            init.apply(line, dir, kit.as_ref(), &origin)
                .map_err(|e| format!("{origin}: {e}"))?;
        }
        init.file = Some(file);
        Ok(init)
    }

    fn apply(
        &mut self,
        line: &str,
        dir: &Path,
        kit: Option<&Kit>,
        origin: &SourceLine,
    ) -> Result<()> {
        let (cmd, args) = split(line);
        let set = matches!(lowercase(cmd).as_ref(), "set" | "setcs");
        let body = if set { args } else { line };
        let (key, tail) = body.split_at(
            body.find(|c: char| c == '=' || c.is_whitespace())
                .unwrap_or(body.len()),
        );
        let value = tail.trim_start().strip_prefix('=').unwrap_or(tail).trim();
        let card = match lowercase(key).as_ref() {
            "sourcepath" => {
                let mut rest = if let Some(list) = value.strip_prefix('(') {
                    list.strip_suffix(')')
                        .ok_or("unclosed sourcepath list")?
                        .trim()
                } else {
                    value
                };
                let mut paths = Vec::new();
                while !rest.is_empty() {
                    let (name, tail) = file_arg(rest)?;
                    if name == "$sourcepath" || name == "${sourcepath}" {
                        for path in &self.paths {
                            if !paths.contains(path) {
                                paths.push(path.clone());
                            }
                        }
                    } else {
                        let path = operand(dir, name, kit)?;
                        if !paths.contains(&path) {
                            paths.push(path);
                        }
                    }
                    rest = tail;
                }
                self.paths = paths;
                return Ok(());
            }
            "osdi" if !set => {
                let (name, rest) = file_arg(value)?;
                if !rest.is_empty() {
                    return Err("expected one osdi path".into());
                }
                let requested = operand(dir, name, kit)?;
                let path = match zams_api::clean_canonicalize(&requested) {
                    Ok(path) => path,
                    Err(e)
                        if e.kind() == std::io::ErrorKind::NotFound
                            && kit.is_some_and(|k| {
                                requested.strip_prefix(k.dir()).is_ok_and(super::below_root)
                            }) =>
                    {
                        let _ = writeln!(
                            std::io::stderr(),
                            "warning: {origin}: missing PDK osdi {name}, skipping"
                        );
                        return Ok(());
                    }
                    Err(e) => return Err(format!("cannot resolve osdi {name}: {e}").into()),
                };
                osdi_card(name, &path, kit)?
            }
            "option" | ".option" if !set && !value.contains([';', '`', '$']) => {
                format!(".option {value}")
            }
            // Accepted compatibility hints. Zams selects dialect and worker
            // count via the command line, never by executing startup commands.
            "ngbehavior"
                if !value.is_empty() && value.bytes().all(|c| c.is_ascii_alphanumeric()) =>
            {
                return Ok(())
            }
            "num_threads" if value.parse::<usize>().is_ok_and(|n| n > 0) => return Ok(()),
            _ => {
                let _ = writeln!(
                    std::io::stderr(),
                    "warning: {origin}: ignoring unsupported .spiceinit command {key}"
                );
                return Ok(());
            }
        };
        self.cards.push(SpiceLine {
            text: card,
            source: Some(origin.clone()),
        });
        Ok(())
    }
}
