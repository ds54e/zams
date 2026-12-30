//! Startup files are data, never control scripts. In particular a sourcepath
//! entry must never extend the set of trusted native library directories.
use super::{file_arg, lowercase, pdk_path, split, Result, SourceLine, SpiceLine};
use std::io::Write as _;
use std::{
    env,
    path::{Path, PathBuf},
};
use zams_api::clean_canonicalize;
use zams_cli::{
    env_compat::{setting, ZamsPaths},
    pdk_install::{Engine, ModelStore},
};

#[derive(Default)]
pub(super) struct Startup {
    pub paths: super::SourcePath,
    pub cards: Vec<SpiceLine>,
    pub file: Option<PathBuf>,
}

struct Kit {
    root: PathBuf,
    name: PathBuf,
}

impl Kit {
    fn active() -> Result<Option<Self>> {
        let root = pdk_root();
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

    // Keep variable expansion separate from native trust. PDK_ROOT by
    // itself, PDK=. and aliases of the root must never authorize all kits.
    fn trusted_dir(&self) -> Option<PathBuf> {
        if self.name.as_os_str().is_empty() {
            return None;
        }
        let root = pdk_root()?;
        let dir = clean_canonicalize(&self.dir()).ok()?;
        (crate::canonical_relative(&dir, &root).is_some_and(|p| !p.as_os_str().is_empty())
            && dir.is_dir())
        .then_some(dir)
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

#[derive(Default)]
struct Options {
    file: Option<PathBuf>,
    libraries: Vec<PathBuf>,
}

static OPTIONS: std::sync::OnceLock<Options> = std::sync::OnceLock::new();

// Startup selection belongs to the invocation, including commands that load
// several decks or create worker threads. Never set process environment state.
pub(crate) fn configure_startup(args: &mut Vec<String>) -> Result<()> {
    let mut options = Options::default();
    if let Some(i) = args.iter().position(|a| a == "--spiceinit") {
        let file = args
            .get(i + 1)
            .filter(|s| !s.starts_with('-'))
            .ok_or("missing value for --spiceinit")?;
        options.file = Some(
            clean_canonicalize(Path::new(file)).map_err(|e| format!("--spiceinit {file}: {e}"))?,
        );
        args.drain(i..i + 2);
        if args.iter().any(|a| a == "--spiceinit") {
            return Err("repeated option --spiceinit".into());
        }
    }
    for pair in args.windows(2).filter(|p| p[0] == "--osdi") {
        options.libraries.extend(
            crate::osdi_paths(&pair[1]).filter_map(|s| clean_canonicalize(Path::new(s)).ok()),
        );
    }
    OPTIONS
        .set(options)
        .map_err(|_| "startup already configured".into())
}

// Child simulations may run in a different directory. Pass only the
// canonical explicit selection. Each child checks its own library inputs.
pub(crate) fn startup_args() -> impl Iterator<Item = &'static std::ffi::OsStr> {
    OPTIONS
        .get()
        .and_then(|o| o.file.as_deref())
        .map(|path| [std::ffi::OsStr::new("--spiceinit"), path.as_os_str()])
        .into_iter()
        .flatten()
}

fn pdk_root() -> Option<PathBuf> {
    clean_canonicalize(&setting("PDK_ROOT").filter(|p| p.is_absolute())?)
        .ok()
        .filter(|root| root.parent().is_some())
}

fn trusted(path: &Path, digest: &str, kit: Option<&Path>) -> Result<bool> {
    if OPTIONS.get().is_some_and(|o| {
        o.libraries.iter().any(|p| p == path)
            || o.file
                .as_deref()
                .and_then(Path::parent)
                .is_some_and(|root| {
                    root.parent().is_some() && crate::canonical_relative(path, root).is_some()
                })
    }) || kit.is_some_and(|dir| crate::canonical_relative(path, dir).is_some())
    {
        return Ok(true);
    }
    // A flat tool directory is not an install receipt. Authenticate the
    // individual engine and compare the bytes with the installed digest.
    for engine in Engine::ALL {
        if path.ends_with(engine.filename()) {
            let store = ModelStore::open(None)?;
            if let Some(file) = store.engine(engine)? {
                let installed = store.is_archive()
                    || file.path == store.cache()?.join(&file.digest).join(engine.filename());
                if installed
                    && !file.path.is_symlink()
                    && clean_canonicalize(&file.path)? == path
                    && file.digest == digest
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

impl super::SourcePath {
    fn osdi_card(&self, name: &str, path: &Path) -> Result<String> {
        let untrusted =
            || format!("untrusted osdi {name}: expected an .osdi file under a trusted root");
        if !path.is_file() || path.extension().is_none_or(|ext| ext != "osdi") {
            return Err(untrusted().into());
        }
        let file = crate::source_text::open_input_file(path)?;
        // Bind root verification to this open file, not a later pathname
        // lookup. Both the probe and the final private image must match.
        #[cfg(target_os = "linux")]
        {
            use std::os::fd::AsRawFd;
            let actual = std::fs::read_link(format!("/proc/self/fd/{}", file.as_raw_fd()))?;
            if actual != path {
                return Err(untrusted().into());
            }
        }
        let digest = crate::compile::digest(std::io::BufReader::new(file))?;
        if clean_canonicalize(path)? != path
            || !trusted(path, &digest, self.trusted_kit.as_deref())?
        {
            return Err(untrusted().into());
        }
        let text = path.to_str().ok_or("non-UTF-8 osdi path")?;
        if text.contains(['\n', '\r']) {
            return Err("invalid osdi path".into());
        }
        let mut approved = self.approved.lock().unwrap();
        if approved.get(path).is_some_and(|prior| prior != &digest) {
            return Err(format!("OSDI SHA-256 mismatch for {text}").into());
        }
        approved.insert(path.to_owned(), digest);
        Ok(format!("pre_osdi {text}"))
    }

    pub(super) fn confined_osdi(&self, name: &str) -> Result<String> {
        let path = clean_canonicalize(Path::new(name))
            .map_err(|e| format!("cannot resolve osdi {name}: {e}"))?;
        self.osdi_card(name, &path)
    }

    pub(crate) fn approved_digest(&self, path: &Path) -> Option<String> {
        self.approved.lock().unwrap().get(path).cloned()
    }
}

fn startup_file(deck: &Path, trusted_kit: Option<&Path>) -> Result<Option<PathBuf>> {
    let explicit = OPTIONS.get().and_then(|o| o.file.as_ref());
    let cwd = clean_canonicalize(&env::current_dir()?)?;
    let deck_dir = deck.parent().ok_or("missing deck directory")?;
    let mut ignored = std::collections::BTreeSet::new();
    for dir in [cwd.as_path(), deck_dir] {
        let local = dir.join(".spiceinit");
        if !local.is_file() {
            continue;
        }
        let path = clean_canonicalize(&local)?;
        if explicit != Some(&path) && ignored.insert(path) {
            let _ = writeln!(
                std::io::stderr(),
                "note: ignored {} (use --spiceinit PATH to opt in)",
                zams_osdi::diagnostic_path(&local)
            );
        }
    }
    if let Some(file) = explicit {
        return Ok(Some(file.clone()));
    }
    let allowed = |path: &Path| {
        !ignored.contains(path) && path.parent().is_some_and(|d| d != cwd && d != deck_dir)
    };
    if let Some(home) = setting("HOME").filter(|h| h.is_absolute()) {
        let file = home.join(".spiceinit");
        if file.is_file() {
            let path = clean_canonicalize(&file)?;
            if allowed(&path) {
                return Ok(Some(path));
            }
        }
    }
    if let Some(kit) = trusted_kit {
        for file in [
            kit.join("libs.tech/ngspice/.spiceinit"),
            kit.join(".spiceinit"),
        ] {
            if file.is_file() {
                let path = clean_canonicalize(&file)?;
                if allowed(&path) && crate::canonical_relative(&path, kit).is_some() {
                    return Ok(Some(path));
                }
            }
        }
    } else if setting("PDK").is_some_and(|pdk| {
        setting("PDK_ROOT").map_or(pdk.is_absolute(), |root| !root.is_absolute())
    }) {
        let _ = writeln!(
            std::io::stderr(),
            "note: ignored kit .spiceinit (set an absolute PDK_ROOT containing the active PDK)"
        );
    }
    Ok(None)
}

impl Startup {
    pub fn read(deck: &Path) -> Result<Self> {
        let kit = Kit::active()?;
        let mut init = Self::default();
        init.paths.trusted_kit = kit.as_ref().and_then(Kit::trusted_dir);
        let Some(file) = startup_file(deck, init.paths.trusted_kit.as_deref())? else {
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
                        for path in &self.paths.dirs {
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
                self.paths.dirs = paths;
                return Ok(());
            }
            "osdi" if !set => {
                let (name, rest) = file_arg(value)?;
                if !rest.is_empty() {
                    return Err("expected one osdi path".into());
                }
                let requested = operand(dir, name, kit)?;
                let path = match clean_canonicalize(&requested) {
                    Ok(path) => path,
                    Err(e)
                        if e.kind() == std::io::ErrorKind::NotFound
                            && kit.is_some_and(|k| {
                                crate::canonical_relative(&requested, &k.dir())
                                    .is_some_and(super::below_root)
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
                self.paths.osdi_card(name, &path)?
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
