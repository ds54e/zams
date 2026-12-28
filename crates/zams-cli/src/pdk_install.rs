//! Install prebuilt OSDI bundles. Supply the archive
//! SHA-256 from a trusted source. A bundle contains a root `manifest.json` with
//! schema `zams.osdi-bundle/1` or `zams.osdi-bundle/2`, a target, and an `entries` array. Each entry
//! gives a `name` or relative `path` and a 64-hex `sha256`. If both are
//! supplied, the name must be the final component of the path.
//!
//! Each verified archive gets its own directory under the install root. Readers
//! call [`current_bundle_dir`] once, so an update cannot mix two generations.
//! The CLI probes native engines in child processes after verifying all bytes.
//! The data-only archive APIs never load code and allow cross-target staging.
#![forbid(unsafe_code)]

use crate::{cosim_config::reader::Json, paths::ZamsPaths, publish};
use std::{
    collections::BTreeSet,
    fs::{self, File},
    io::{self, BufReader, Read, Write as _},
    path::{Path, PathBuf},
    process::{Command, ExitCode, Stdio},
    sync::{
        atomic::{AtomicU64, Ordering},
        mpsc,
    },
    thread,
    time::{Duration, Instant},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

// Preserve the operation's error kind for callers that inspect it.
trait AtPath<T> {
    fn at(self, path: &Path) -> io::Result<T>;
}

impl<T> AtPath<T> for io::Result<T> {
    fn at(self, path: &Path) -> io::Result<T> {
        self.map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))
    }
}

#[path = "portable_sha.rs"]
mod portable_sha;
use portable_sha::sha256_reader;
pub use portable_sha::{hex, sha256_bytes};

pub fn sha256_file(path: &Path) -> Result<String> {
    let file = File::open(path).at(path)?;
    Ok(hex(&sha256_reader(BufReader::new(file)).at(path)?))
}

fn check_digest(value: &str) -> Result<()> {
    if value.len() != 64 || !value.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("expected exactly 64 hexadecimal SHA-256 digits".into());
    }
    Ok(())
}

// Version 1 archives can also contain optional engines.
const REQUIRED: [&str; 3] = ["bsim4_ecl.osdi", "psp103.osdi", "bsim3v3.osdi"];
const VBIC: &str = "vbic_1p3.osdi";
fn engine_file(name: &str) -> bool {
    Engine::ALL
        .into_iter()
        .any(|engine| engine.filename() == name)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct OsdiBundleEntry {
    pub name: String,
    pub path: PathBuf,
    pub sha256: String,
    pub size_bytes: Option<u64>,
    pub license: Option<String>,
    pub upstream_source: Option<String>,
    pub osdi_minor: Option<u32>,
    pub noise_typed: Option<bool>,
    pub noise_laws: Option<Vec<String>>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct OsdiBundleManifest {
    pub schema: String,
    pub version: Option<String>,
    pub target: String,
    pub kit: Option<Kit>,
    pub engines: Vec<String>,
    pub entries: Vec<OsdiBundleEntry>,
}

// Enforce slash-only names before the host interprets them. Reject Windows
// separators, drive/stream prefixes, controls (including NUL), empty components
// and trailing dots/spaces (including "." and "..").
fn check_relative(path: &str) -> Result<()> {
    // Windows resolves device names even with an extension or a space before it.
    let invalid = |part: &str| {
        let stem = part
            .split('.')
            .next()
            .unwrap()
            .trim_end()
            .to_ascii_uppercase();
        part.is_empty()
            || part.ends_with(['.', ' '])
            || matches!(
                stem.as_str(),
                "CON" | "NUL" | "AUX" | "PRN" | "CONIN$" | "CONOUT$"
            )
            || stem
                .strip_prefix("COM")
                .or_else(|| stem.strip_prefix("LPT"))
                .is_some_and(|n| n.chars().count() == 1 && "123456789¹²³".contains(n))
    };
    if path.contains(['\\', ':', '<', '>', '"', '|', '?', '*'])
        || path.chars().any(char::is_control)
        || path.split('/').any(invalid)
    {
        return Err(format!("invalid relative bundle path {path:?}").into());
    }
    Ok(())
}

pub fn check_library_pin(file: &str, digest: &str) -> Result<()> {
    if file.contains('/') {
        return Err("expected PDK library basename".into());
    }
    check_relative(file)?;
    check_digest(digest)
}

fn metadata_string(json: &mut Json<'_>, key: &str) -> Result<String> {
    let value = json.string()?;
    if value.trim().is_empty() {
        return Err(format!("empty OSDI {key}").into());
    }
    Ok(value)
}

fn parse_entry(json: &mut Json<'_>) -> Result<OsdiBundleEntry> {
    let (mut osdi_minor, mut noise_typed, mut noise_laws) = (None, None, None);
    let (mut name, mut path, mut sha256) = (None, None, None);
    let (mut size_bytes, mut license, mut upstream_source) = (None, None, None);
    json.object(|key, json| {
        match key {
            "name" => name = Some(json.string()?),
            "path" => path = Some(json.string()?),
            "sha256" => sha256 = Some(json.string()?),
            "size_bytes" => size_bytes = Some(json.number()?.parse::<u64>()?),
            "osdi_minor" => osdi_minor = Some(json.number()?.parse()?),
            "noise_typed" => noise_typed = Some(json.boolean()?),
            "noise_laws" => noise_laws = Some(json.array(|j| metadata_string(j, "noise law"))?),
            "license" => license = Some(metadata_string(json, key)?),
            "upstream_source" => upstream_source = Some(metadata_string(json, key)?),
            _ => return Err(format!("unknown OSDI entry field {key:?}").into()),
        }
        Ok(())
    })?;
    let path = path
        .or_else(|| name.clone())
        .ok_or("missing OSDI name or path")?;
    check_relative(&path)?;
    let basename = path.rsplit('/').next().unwrap();
    if name.as_deref().is_some_and(|n| n != basename) {
        return Err(format!("unexpected OSDI entry or inconsistent name for {path:?}").into());
    }
    let sha256 = sha256.ok_or("missing OSDI sha256")?;
    check_digest(&sha256)?;
    Ok(OsdiBundleEntry {
        name: basename.to_owned(),
        path: path.into(),
        sha256: sha256.to_ascii_lowercase(),
        size_bytes,
        license,
        upstream_source,
        osdi_minor,
        noise_typed,
        noise_laws,
    })
}

impl OsdiBundleManifest {
    pub fn parse(src: &str) -> Result<Self> {
        let mut json = Json::new(src, "OSDI manifest");
        let (mut schema, mut target, mut entries) = (None, None, None);
        let (mut kit, mut index, mut engines) = (None, None, None);
        let mut version = None;
        json.object(|key, json| {
            match key {
                "schema" => schema = Some(json.string()?),
                "version" => version = Some(metadata_string(json, key)?),
                "target" => target = Some(json.string()?),
                "kit" => kit = Some(json.string()?),
                "index" => index = Some(json.string()?),
                "engines" => engines = Some(json.array(|j| j.string())?),
                "entries" => entries = Some(json.array(parse_entry)?),
                _ => return Err(format!("unknown OSDI manifest field {key:?}").into()),
            }
            Ok(())
        })?;
        if !json.rest().is_empty() {
            return Err("trailing data in OSDI manifest".into());
        }
        let schema = schema.ok_or("missing OSDI schema")?;
        let v2 = schema == "zams.osdi-bundle/2";
        if !v2 && schema != "zams.osdi-bundle/1" {
            return Err(format!("unsupported OSDI schema {schema:?}").into());
        }
        let target = target.ok_or("missing OSDI target")?;
        let cards = v2 && target == "any";
        if !cards
            && !matches!(
                target.as_str(),
                "linux-x86_64"
                    | "linux-aarch64"
                    | "windows-x86_64"
                    | "aarch64-apple-darwin"
                    | "macos-aarch64"
            )
        {
            return Err(format!("unsupported OSDI target {target:?}").into());
        }
        let entries = entries.ok_or("missing OSDI entries")?;
        let mut names = BTreeSet::new();
        let mut paths = BTreeSet::new();
        let mut actual = BTreeSet::new();
        for entry in &entries {
            let name = entry.name.as_str();
            let path = entry.path.to_str().unwrap();
            if !paths.insert(path.to_ascii_lowercase()) || (!cards && !names.insert(name)) {
                return Err("duplicate OSDI entry".into());
            }
            let engine = engine_file(name);
            if cards {
                if !path.is_ascii()
                    || !(matches!(name, "LICENSE" | "NOTICE")
                        || matches!(
                            entry
                                .path
                                .extension()
                                .and_then(|v| v.to_str())
                                .map(str::to_ascii_lowercase)
                                .as_deref(),
                            Some(
                                "spice"
                                    | "sp"
                                    | "inc"
                                    | "lib"
                                    | "model"
                                    | "mod"
                                    | "corner"
                                    | "ngspice"
                                    | "pm"
                            )
                        ))
                {
                    return Err(format!("unexpected card entry {path}").into());
                }
            } else if engine {
                actual.insert(name.trim_end_matches(".osdi"));
            } else if !matches!(name, "LICENSE" | "NOTICE") {
                return Err(format!("unexpected OSDI entry {path}").into());
            }
            if v2 && engine {
                if entry.osdi_minor.is_none()
                    || entry.noise_typed.is_none()
                    || entry.noise_laws.is_none()
                {
                    return Err(format!("missing engine capabilities for {name}").into());
                }
            } else if entry.osdi_minor.is_some()
                || entry.noise_typed.is_some()
                || entry.noise_laws.is_some()
            {
                return Err("engine metadata requires a v2 engine entry".into());
            }
        }
        let kit = if cards {
            let k = [Kit::Sky130, Kit::Gf180, Kit::Sg13]
                .into_iter()
                .find(|k| kit.as_deref() == Some(k.name()))
                .ok_or("missing or invalid card kit")?;
            let expected = k.index().unwrap();
            if index.as_deref().is_some_and(|s| s != expected)
                || !entries.iter().any(|e| e.path == Path::new(expected))
            {
                return Err(
                    format!("missing or unexpected index for {k}: expected {expected}").into(),
                );
            }
            actual.insert(k.engine().filename().trim_end_matches(".osdi"));
            Some(k)
        } else {
            if kit.is_some() || index.is_some() {
                return Err("kit metadata requires target any".into());
            }
            None
        };
        let engines = if v2 {
            let engines = engines.ok_or("missing declared engines")?;
            let declared = engines
                .iter()
                .map(|s| s.strip_suffix(".osdi").unwrap_or(s))
                .collect::<BTreeSet<_>>();
            // SG13G2 may also declare its optional HBT engine.
            let vbic = VBIC.trim_end_matches(".osdi");
            if kit == Some(Kit::Sg13) && declared.contains(vbic) {
                actual.insert(vbic);
            }
            if declared != actual || engines.len() != actual.len() || engines.is_empty() {
                return Err("declared engines do not match entries or kit dependencies".into());
            }
            engines
        } else {
            if engines.is_some() || !REQUIRED.iter().all(|model| names.contains(model)) {
                return Err(format!(
                    "expected exactly one entry for each of {}",
                    REQUIRED.join(", ")
                )
                .into());
            }
            actual.into_iter().map(str::to_owned).collect()
        };
        Ok(Self {
            schema,
            version,
            target,
            kit,
            engines,
            entries,
        })
    }
}

/// Compatibility for callers with a known-valid environment. Commands use
/// the fallible resolver before creating any files.
pub fn resolve_install_root(explicit: Option<&Path>) -> PathBuf {
    ZamsPaths::from_env()
        .and_then(|paths| paths.install_root(explicit))
        .expect("invalid Zams installation paths")
}

// Follow the selected root, but never a directory link within it.
fn require_root(path: &Path) -> Result<()> {
    if !fs::metadata(path).at(path)?.is_dir() {
        return Err(format!("expected a directory: {}", path.display()).into());
    }
    Ok(())
}

fn require_dir(path: &Path) -> Result<()> {
    if !fs::symlink_metadata(path).at(path)?.is_dir() {
        return Err(format!("expected a directory, no symlinks: {}", path.display()).into());
    }
    Ok(())
}

fn require_file(path: &Path) -> Result<()> {
    if !fs::symlink_metadata(path).at(path)?.is_file() {
        return Err(format!("expected a regular file, no symlinks: {}", path.display()).into());
    }
    Ok(())
}

/// An absent candidate permits fallback. A broken link or special file does not.
pub fn regular_file(path: &Path) -> Result<bool> {
    Ok(publish::check_pointer(path).at(path)?)
}

// A managed directory may be absent before installation.
fn check_dir(dir: &Path) -> Result<()> {
    match dir.symlink_metadata().at(dir) {
        Ok(m) if m.is_symlink() => Err(format!("symlink in {}", dir.display()).into()),
        Err(e) if e.kind() != io::ErrorKind::NotFound => Err(e.into()),
        _ => Ok(()),
    }
}

/// The user-selected root may be a link. Check every component we append to it.
pub fn check_dir_path(root: &Path, dir: &Path) -> Result<()> {
    let mut path = root.to_owned();
    for part in dir.strip_prefix(root)?.components() {
        let std::path::Component::Normal(name) = part else {
            return Err(format!("invalid directory under {}", root.display()).into());
        };
        path.push(name);
        check_dir(&path)?;
    }
    Ok(())
}

// Under an XDG home, Zams owns both components of the default root.
fn check_xdg_root(home: Option<&Path>, root: &Path) -> Result<()> {
    if let Some(home) = home.filter(|home| root == home.join("zams/osdi")) {
        check_dir_path(home, root)?;
    }
    Ok(())
}

// Path::try_exists follows links and reports a dangling link as absent.
fn exists_without_following(path: &Path) -> io::Result<bool> {
    match fs::symlink_metadata(path) {
        Ok(_) => Ok(true),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e).at(path),
    }
}

/// Resolve a single, complete installation. Old directories are kept so a
/// reader can continue to use its returned path across an update.
pub fn current_bundle_dir(dest_dir: &Path) -> Result<PathBuf> {
    require_root(dest_dir)?;
    Ok(dest_dir.join(read_pointer(dest_dir, "current")?))
}

fn read_pointer(root: &Path, name: &str) -> Result<String> {
    let pointer = root.join(name);
    require_file(&pointer)?;
    // Managed generations use exact pointer bytes. Older hand-written
    // current files may have trailing whitespace from a text editor.
    let legacy = name == "current" && !regular_file(&root.join(".install.lock"))?;
    let mut digest = String::new();
    File::open(&pointer)
        .at(&pointer)?
        .take(4097)
        .read_to_string(&mut digest)
        .at(&pointer)?;
    if legacy && digest.len() <= 4096 {
        digest.truncate(digest.trim_end().len());
    }
    check_digest(&digest).map_err(|e| format!("{}: {e}", pointer.display()))?;
    let path = root.join(&digest);
    require_dir(&path).map_err(|e| format!("invalid {name} generation: {e}"))?;
    Ok(digest)
}

struct Stage(PathBuf);

impl Stage {
    fn new(dest: &Path) -> Result<Self> {
        fs::create_dir_all(dest).at(dest)?;
        require_root(dest)?;
        private_dir(dest, "stage").map(Self)
    }
}

fn private_dir(dest: &Path, purpose: &str) -> Result<PathBuf> {
    static SEQ: AtomicU64 = AtomicU64::new(0);
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    loop {
        let seq = SEQ.fetch_add(1, Ordering::Relaxed);
        let path = dest.join(format!(".zams-{purpose}-{}-{seq}", std::process::id()));
        match builder.create(&path).at(&path) {
            Ok(()) => return Ok(path),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e.into()),
        }
    }
}

impl Drop for Stage {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run_tool(command: &mut Command) -> Result<Vec<u8>> {
    let tool = command.get_program().to_string_lossy().into_owned();
    let output = command.output().map_err(|e| {
        if tool == "gpgv" && e.kind() == io::ErrorKind::NotFound {
            "GPGV_MISSING: signed installation requires gpgv".to_string()
        } else {
            format!("cannot run {tool}: {e}")
        }
    })?;
    if !output.status.success() {
        return Err(format!(
            "{tool} failed ({}): {}",
            output.status,
            String::from_utf8_lossy(&output.stderr).trim()
        )
        .into());
    }
    Ok(output.stdout)
}

fn extract(stage: &Path) -> Result<PathBuf> {
    let mut signature = [0; 2];
    let archive = stage.join("archive");
    File::open(&archive)
        .at(&archive)?
        .read_exact(&mut signature)
        .at(&archive)?;
    let zip = signature == *b"PK";
    let tar = |flag: &str| {
        let mut command = Command::new("tar");
        command
            .current_dir(stage)
            .env_remove("TAR_OPTIONS")
            .env("LC_ALL", "C")
            .args([flag, "archive"]);
        command
    };

    // Use the plain listing for names (including spaces) and the leading
    // mode character of the verbose listing for types. Never extract links,
    // devices or repeated members, even if a later file would overwrite one.
    let names = String::from_utf8(run_tool(&mut tar(if zip { "-tf" } else { "-tzf" }))?)?;
    let verbose = String::from_utf8(run_tool(&mut tar(if zip { "-tvf" } else { "-tvzf" }))?)?;
    let mut modes = verbose.lines();
    let mut seen = BTreeSet::new();
    for name in names.lines() {
        let mode = modes.next().and_then(|s| s.as_bytes().first()).copied();
        let path = name.strip_prefix("./").unwrap_or(name);
        let path = match mode {
            Some(b'd') if matches!(name, "." | "./") => continue,
            Some(b'd') => path.strip_suffix('/').unwrap_or(path),
            Some(b'-') => path,
            _ => return Err(format!("symlink or unsupported archive member {name:?}").into()),
        };
        check_relative(path)?;
        if !seen.insert(path.to_ascii_lowercase()) {
            return Err(format!("duplicate archive member {name:?}").into());
        }
    }
    if modes.next().is_some() || !seen.contains("manifest.json") {
        return Err("invalid archive listing or missing manifest.json".into());
    }

    let root = stage.join("payload");
    fs::create_dir(&root).at(&root)?;
    run_tool(tar(if zip { "-xf" } else { "-xzf" }).args([
        "--no-same-owner",
        "--no-same-permissions",
        "-C",
        "payload",
    ]))?;
    Ok(root)
}

impl OsdiBundleEntry {
    // Signed releases have a closed payload and per-file license policy.
    // The v1 schema used by digest installs and doctor permits absent metadata.
    fn check_release_license(&self) -> Result<()> {
        let basename = self.name.as_str();
        let required = match basename {
            "bsim4_ecl.osdi" => "ECL-2.0",
            "bsim3v3.osdi" | "bsim3v32.osdi" => "LicenseRef-BSIM3v3",
            "psp103.osdi" => "LicenseRef-Si2-CMC",
            "LICENSE" | "NOTICE" => "LicenseRef-Bundle",
            _ => return Err(format!("OSDI_LICENSE: no approved license for {basename}").into()),
        };
        if self.license.as_deref() != Some(required) {
            return Err(format!("OSDI_LICENSE: {basename} requires {required}").into());
        }
        Ok(())
    }

    fn model_alias(&self) -> Option<PathBuf> {
        let alias = Path::new("osdi").join(&self.name);
        (self.path != alias && engine_file(&self.name)).then_some(alias)
    }

    fn verify(&self, path: &Path) -> Result<()> {
        if let Some(size) = self.size_bytes {
            if fs::metadata(path).at(path)?.len() != size {
                return Err(format!("size_bytes mismatch for {}", path.display()).into());
            }
        }
        if sha256_file(path)? != self.sha256 {
            return Err(format!("SHA-256 mismatch for {}", path.display()).into());
        }
        if matches!(self.name.as_str(), "LICENSE" | "NOTICE") {
            let text = fs::read_to_string(path).at(path)?;
            // Keep token boundaries in sync with build_osdi_archive.py.
            let separator = |c: char| {
                c.is_whitespace()
                    || c.is_control()
                    || matches!(c, '\u{200b}'..='\u{200f}' | '\u{2060}' | '\u{feff}')
            };
            if text.trim_matches(separator).is_empty()
                || text.contains('\0')
                || text.split(separator).any(|word| {
                    let Some(rest) = word.strip_prefix('.') else {
                        return false;
                    };
                    let key = rest
                        .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                        .next()
                        .unwrap();
                    key.eq_ignore_ascii_case("model") || key.eq_ignore_ascii_case("lib")
                })
            {
                return Err(
                    format!("OSDI_LICENSE: empty or prohibited card in {}", self.name).into(),
                );
            }
        }
        Ok(())
    }
}

fn read_manifest(file: &Path) -> Result<OsdiBundleManifest> {
    let json = crate::source_text::read_input_text(file, crate::source_text::MAX_CONFIG_BYTES)?;
    OsdiBundleManifest::parse(&json).map_err(|e| format!("{}: {e}", file.display()).into())
}

enum Layout {
    Archive,
    Installed,
    Repair,
}

// Walk the actual tree without following links. Match the complete set of
// files before opening any paths supplied by the manifest.
fn verify_bundle(root: &Path, layout: Layout) -> Result<OsdiBundleManifest> {
    require_dir(root)?;
    let file = root.join("manifest.json");
    require_file(&file)?;
    let manifest = read_manifest(&file)?;
    check_files(root, &manifest, layout)?;
    if let Some(kit) = manifest.kit {
        check_corners(root, kit)?;
    }
    Ok(manifest)
}

fn check_files(root: &Path, manifest: &OsdiBundleManifest, layout: Layout) -> Result<()> {
    let mut files = Vec::new();
    for entry in &manifest.entries {
        files.push((root.join(&entry.path), entry));
        if !matches!(layout, Layout::Archive) {
            if let Some(alias) = entry.model_alias() {
                files.push((root.join(alias), entry));
            }
        }
    }
    let mut expected: BTreeSet<_> = files.iter().map(|(path, _)| path.clone()).collect();
    expected.insert(root.join("manifest.json"));
    let mut pending = vec![root.to_owned()];
    let mut unexpected = Vec::new();
    while let Some(dir) = pending.pop() {
        for item in fs::read_dir(&dir).at(&dir)? {
            let item = item.at(&dir)?;
            let path = item.path();
            let kind = item.file_type().at(&path)?;
            if kind.is_dir() {
                pending.push(path);
            } else if !kind.is_file() || !expected.remove(&path) {
                unexpected.push(path.display().to_string());
            }
        }
    }
    if !unexpected.is_empty() {
        unexpected.sort();
        return Err(format!(
            "unexpected file or symlink in bundle: {}",
            unexpected.join(", ")
        )
        .into());
    }
    // Missing or damaged members can be replaced, unrelated files cannot.
    if matches!(layout, Layout::Repair) {
        return Ok(());
    }
    if expected.contains(&root.join("manifest.json")) {
        return Err("missing bundle manifest.json".into());
    }
    let mut errors = Vec::new();
    for (path, entry) in files {
        if expected.contains(&path) {
            errors.push(format!("missing bundle file {}", path.display()));
        } else if let Err(e) = entry.verify(&path) {
            errors.push(e.to_string());
        }
    }
    if !errors.is_empty() {
        errors.sort();
        return Err(errors.join(", ").into());
    }
    Ok(())
}

fn check_host(manifest: &OsdiBundleManifest) -> Result<()> {
    let host = format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH);
    // The macOS workflow uses the Rust triple. Also accept OS-ARCH
    // manifests produced using std::env::consts on the same host.
    if manifest.target != host
        && !(host == "macos-aarch64" && manifest.target == "aarch64-apple-darwin")
    {
        return Err(format!("wrong OSDI target {}, expected {host}", manifest.target).into());
    }
    Ok(())
}

// Read both pipes concurrently. A noisy constructor can fill a pipe before it
// exits, and a descendant can keep one open even after the probe has exited.
fn capture_probe(
    pipe: impl Read + Send + 'static,
) -> io::Result<mpsc::Receiver<io::Result<Vec<u8>>>> {
    let (tx, rx) = mpsc::channel();
    thread::Builder::new().spawn(move || {
        let mut bytes = Vec::new();
        let result = pipe.take(64 * 1024).read_to_end(&mut bytes).map(|_| bytes);
        let _ = tx.send(result);
    })?;
    Ok(rx)
}

fn run_probe(command: &mut Command) -> Result<Vec<u8>> {
    run_probe_with_diagnostics(command, true)
}

fn run_probe_with_diagnostics(command: &mut Command, structured: bool) -> Result<Vec<u8>> {
    const TIMEOUT: Duration = Duration::from_secs(5);
    #[cfg(unix)]
    std::os::unix::process::CommandExt::process_group(command, 0);
    let mut child = command
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()?;
    let deadline = Instant::now() + TIMEOUT;
    let remaining = || deadline.saturating_duration_since(Instant::now());
    let timeout = || format!("timed out after {} s", TIMEOUT.as_secs());
    let result = (|| -> Result<_> {
        let stdout = capture_probe(child.stdout.take().unwrap())?;
        let stderr = capture_probe(child.stderr.take().unwrap())?;
        // Drain both pipes before reaping the leader. A descendant holding
        // either pipe open must still be in the group we can safely signal.
        let stdout = stdout.recv_timeout(remaining()).map_err(|_| timeout())??;
        let stderr = stderr.recv_timeout(remaining()).map_err(|_| timeout())??;
        loop {
            if let Some(status) = child.try_wait()? {
                return Ok((status, stdout, stderr));
            }
            if remaining().is_zero() {
                return Err(timeout().into());
            }
            thread::sleep(Duration::from_millis(5));
        }
    })();
    match result {
        Ok((status, stdout, _)) if status.success() => Ok(stdout),
        Ok((status, _, stderr))
            if !structured && status.code() == Some(1) && !stderr.is_empty() =>
        {
            Err(String::from_utf8_lossy(&stderr).trim().into())
        }
        Ok((status, _, stderr)) => {
            Err(format!("{status}: {}", String::from_utf8_lossy(&stderr).trim()).into())
        }
        Err(error) => {
            // Best effort for descendants. Always stop and reap the child
            // ourselves, including when /bin/kill is unavailable.
            #[cfg(unix)]
            {
                let mut kill = Command::new("/bin/kill");
                kill.arg("-KILL");
                #[cfg(not(target_os = "macos"))]
                kill.arg("--");
                let _ = kill
                    .arg(format!("-{}", child.id()))
                    .stderr(Stdio::null())
                    .status();
            }
            let _ = child.kill();
            child
                .wait()
                .map_err(|e| format!("{error}, cannot reap probe: {e}"))?;
            Err(error)
        }
    }
}

/// Private CLI protocol. A successful exit alone can come from a constructor.
#[doc(hidden)]
pub fn probe_receipt(digest: &str) -> String {
    format!("OSDI probe complete {digest}")
}

/// Probe arbitrary descriptor names without assuming a bundle filename.
pub fn probe_library(path: &Path, digest: &str) -> Result<()> {
    probe_library_with_diagnostics(path, digest, true)
}

/// Select diagnostics in the child before a loader error becomes stderr text.
pub fn probe_library_with_diagnostics(path: &Path, digest: &str, structured: bool) -> Result<()> {
    check_digest(digest)?;
    let mut command = Command::new(std::env::current_exe()?);
    command.env("ZAMS_NGSPICE_COMPAT", "native");
    command.arg("__osdi-probe").arg(path).arg(digest);
    if !structured {
        command.arg("--text");
    }
    run_probe_with_diagnostics(&mut command, structured)
        .and_then(|stdout| {
            let receipt = probe_receipt(digest);
            if !stdout
                .split_inclusive(|&b| b == b'\n')
                .any(|line| line.strip_suffix(b"\n") == Some(receipt.as_bytes()))
            {
                return Err("missing OSDI probe completion line".into());
            }
            Ok(())
        })
        .map_err(|e| {
            let message = if structured {
                format!("osdi_probe_failed {}: {e}", path.display())
            } else {
                e.to_string()
            };
            io::Error::new(io::ErrorKind::InvalidData, message)
        })?;
    Ok(())
}

/// Keep native constructors, diagnostics and loader failures out of the parent.
/// The child uses the same digest-enforcing loader as simulation.
pub fn probe_engine(path: &Path, digest: &str) -> Result<(String, Option<String>)> {
    let output = run_probe(
        Command::new(std::env::current_exe()?)
            .env("ZAMS_NGSPICE_COMPAT", "native")
            .arg("__pdk-probe")
            .arg(path)
            .arg(digest),
    )
    .map_err(|e| format!("OSDI ABI probe failed for {}: {e}", path.display()))?;
    let output = String::from_utf8(output)?;
    let mut lines = output.lines();
    let version = lines
        .next()
        .and_then(|line| line.strip_prefix("ABI "))
        .ok_or("missing OSDI ABI probe result")?;
    Ok((version.to_owned(), lines.next().map(str::to_owned)))
}

fn probe_bundle(root: &Path, manifest: &OsdiBundleManifest) -> Result<()> {
    check_host(manifest)?;
    for entry in &manifest.entries {
        if engine_file(&entry.name) {
            let (abi, _) = probe_engine(&root.join(&entry.path), &entry.sha256)?;
            if entry.osdi_minor.is_some_and(|m| abi != format!("0.{m}")) {
                return Err(format!(
                    "declared osdi_minor disagrees with ABI {abi} for {}",
                    entry.name
                )
                .into());
            }
        }
    }
    Ok(())
}

// Serialize read/modify/write across CLI processes. Readers pin a generation
// via a single atomic read of current and never need to wait for this lock.
fn writer_lock(dest: &Path) -> Result<File> {
    let path = dest.join(".install.lock");
    publish::check_pointer(&path).at(&path)?;
    let lock = File::options()
        .create(true)
        .write(true)
        .truncate(false)
        .open(&path)
        .at(&path)?;
    lock.lock().at(&path)?;
    Ok(lock)
}

fn activate(dest: &Path, digest: &str) -> Result<()> {
    let current = dest.join("current");
    publish::check_pointer(&current).at(&current)?;
    // A repair must not replace a usable rollback point with a bad one.
    if let Ok(old) = read_pointer(dest, "current") {
        if old == digest {
            return Ok(());
        }
        if verify_bundle(&dest.join(&old), Layout::Installed).is_ok() {
            let previous = dest.join("previous");
            publish::write_atomic_synced(&previous, old.as_bytes()).at(&previous)?;
        }
    }
    publish::write_atomic_synced(&current, digest.as_bytes()).at(&current)?;
    Ok(())
}

pub fn rollback(explicit: Option<&Path>) -> Result<PathBuf> {
    let paths = ZamsPaths::from_env()?;
    let dest = paths.install_root(explicit)?;
    check_xdg_root(paths.data_home.as_deref(), &dest)?;
    if !exists_without_following(&dest)? {
        return Err(format!(
            "no previous OSDI bundle: install root {} does not exist",
            dest.display()
        )
        .into());
    }
    require_root(&dest)?;
    let pointer = dest.join("previous");
    if !publish::check_pointer(&pointer).at(&pointer)? {
        return Err("no previous OSDI bundle".into());
    }
    let _lock = writer_lock(&dest)?;
    let digest = read_pointer(&dest, "previous")
        .map_err(|e| format!("no valid previous OSDI bundle: {e}"))?;
    if read_pointer(&dest, "current").is_ok_and(|current| current == digest) {
        return Err("previous OSDI bundle is already current".into());
    }
    let previous = dest.join(&digest);
    let manifest = verify_bundle(&previous, Layout::Installed)?;
    probe_bundle(&previous, &manifest)?;
    activate(&dest, &digest)?;
    // A corrupt current cannot become a rollback point. Consume previous
    // only after the switch succeeds, leaving it usable on publication failure.
    if read_pointer(&dest, "previous").is_ok_and(|previous| previous == digest) {
        if let Err(e) = fs::remove_file(&pointer).at(&pointer) {
            let _ = writeln!(
                std::io::stderr(),
                "zams: warning: cannot clear duplicate previous pointer: {e}"
            );
        }
    }
    Ok(previous)
}

fn cache_archive(archive: &Path, cache: &Path, digest: &str) -> Result<()> {
    check_dir(cache)?;
    let tmp = Stage::new(cache)?;
    let snapshot = tmp.0.join("archive");
    publish::create_no_clobber(archive, &snapshot)?;
    publish::replace_regular(&snapshot, &cache.join(digest))?;
    Ok(())
}

// Keep the damaged tree outside the disposable stage. If publication fails,
// restore its original name so no existing pointer is left dangling.
fn repair_generation(dest: &Path, digest: &str, payload: &Path) -> Result<()> {
    let installed = dest.join(digest);
    require_dir(&installed)?;
    let quarantine = private_dir(dest, "quarantine")?;
    let damaged = quarantine.join(digest);
    if let Err(e) = fs::rename(&installed, &damaged) {
        let _ = fs::remove_dir(quarantine);
        return Err(format!(
            "cannot quarantine {} at {}: {e}",
            installed.display(),
            damaged.display()
        )
        .into());
    }
    if let Err(e) = fs::rename(payload, &installed) {
        fs::rename(&damaged, &installed).map_err(|restore| {
            format!(
                "cannot publish repaired bundle at {}: {e}, cannot restore {}: {restore}",
                installed.display(),
                damaged.display()
            )
        })?;
        let _ = fs::remove_dir(quarantine);
        return Err(format!(
            "cannot publish repaired bundle at {}: {e}",
            installed.display()
        )
        .into());
    }
    if let Err(e) = fs::remove_dir_all(&quarantine) {
        let _ = writeln!(
            std::io::stderr(),
            "zams: warning: cannot remove quarantine {}: {e}",
            quarantine.display()
        );
    }
    Ok(())
}

enum InstallMode<'a> {
    DataOnly,
    Native {
        kit: Option<Kit>,
        explicit_dest: bool,
        cache: Option<&'a Path>,
        signed: Option<&'a SignedRelease>,
    },
}

fn install(
    dest: &Path,
    expected: &str,
    mode: InstallMode,
    acquire: impl FnOnce(&Path) -> Result<()>,
) -> Result<PathBuf> {
    check_digest(expected)?;
    let stage = Stage::new(dest)?;
    let archive = stage.0.join("archive");
    acquire(&archive)?;
    let digest = sha256_file(&archive)?;
    if !digest.eq_ignore_ascii_case(expected) {
        return Err(format!("archive SHA-256 mismatch: expected {expected}, got {digest}").into());
    }

    let payload = extract(&stage.0)?;
    let manifest = verify_bundle(&payload, Layout::Archive)?;
    if let InstallMode::Native {
        cache,
        signed,
        kit,
        explicit_dest,
    } = mode
    {
        if kit.is_some() && kit != manifest.kit {
            return Err("archive does not match requested PDK kit".into());
        }
        if let Some(kit) = manifest.kit {
            if signed.is_some() {
                return Err("card archives require a trusted digest".into());
            }
            let mut store = ModelStore::open(explicit_dest.then_some(dest))?;
            if explicit_dest {
                if !store.is_archive() {
                    return Err("install the host engine archive at --dest first".into());
                }
                store.local_cache = Some(dest.join("pdk"));
            }
            let engine = store.require_engine(kit)?;
            // Cards are data only. Do not probe a library or switch the host generation.
            let stage = Stage::new(&store.install_cache(kit)?)?;
            let tree = stage.0.join("cards");
            crate::pdk_cards::copy_tree(&payload, kit.index().unwrap(), &tree, kit)?;
            if let Some(cache) = cache {
                cache_archive(&archive, cache, &digest)?;
            }
            return crate::pdk_cards::publish(&store, kit, &engine.digest, &tree);
        }
        if let Some(release) = signed {
            for entry in &manifest.entries {
                entry.check_release_license()?;
            }
            let version = manifest
                .version
                .as_deref()
                .ok_or("missing signed version")?;
            if release.name != format!("zams-osdi-bundle-{version}-{}.tar.gz", manifest.target)
                || manifest.entries.len() != manifest.engines.len() + 2
            {
                return Err(
                    "OSDI_RELEASE_MISMATCH: signed filename does not match manifest".into(),
                );
            }
        }
        probe_bundle(&payload, &manifest)?;
        if let Some(cache) = cache {
            if let Some(release) = signed {
                cache_archive(&archive, cache, &digest)?;
                for suffix in ["sums", "sig"] {
                    cache_archive(
                        &release.stage.0.join(suffix),
                        cache,
                        &format!("{}.{suffix}", release.name),
                    )?;
                }
            } else if let Err(e) = cache_archive(&archive, cache, &digest) {
                let _ = writeln!(
                    std::io::stderr(),
                    "zams: warning: cannot cache archive in {}: {e}",
                    cache.display()
                );
            }
        }
    }

    let installed = dest.join(&digest);
    let current = dest.join("current");
    // Reject links before leaving even an inactive generation behind.
    publish::check_pointer(&current).at(&current)?;
    regular_file(&dest.join("previous"))?;
    let _lock = writer_lock(dest)?;
    let existing = exists_without_following(&installed)?;
    if existing {
        // Never trust an existing directory solely because of its name.
        let verified = verify_bundle(&installed, Layout::Installed);
        if verified.as_ref().ok() == Some(&manifest) {
            if manifest.kit.is_none() {
                activate(dest, &digest)?;
            }
            return Ok(installed);
        }
        // Only the native CLI has validated the replacement on this host.
        if matches!(mode, InstallMode::DataOnly) {
            verified?;
            return Err("existing bundle differs from the verified archive".into());
        }
        require_dir(&installed)?;
        check_files(&installed, &manifest, Layout::Repair)?;
    }
    // Finish both layouts before moving an existing generation aside.
    for entry in &manifest.entries {
        if let Some(alias) = entry.model_alias() {
            let dir = payload.join("osdi");
            fs::create_dir_all(&dir).at(&dir)?;
            let alias = payload.join(alias);
            publish::create_no_clobber(&payload.join(&entry.path), &alias).at(&alias)?;
        }
    }
    if existing {
        repair_generation(dest, &digest, &payload)?;
    } else {
        fs::rename(payload, &installed).at(&installed)?;
    }
    if manifest.kit.is_none() {
        activate(dest, &digest)?;
    }
    Ok(installed)
}

fn copy_archive(source: &Path, archive: &Path) -> Result<()> {
    require_file(source)?;
    let mut input = File::open(source).at(source)?;
    let mut output = File::create_new(archive).at(archive)?;
    io::copy(&mut input, &mut output)
        .map_err(|e| format!("copy {} to {}: {e}", source.display(), archive.display()))?;
    Ok(())
}

/// Data-only installation from a local .tar.gz (or .zip with BSD tar).
pub fn install_bundle_from_archive(
    archive_path: &Path,
    expected_sha256: &str,
    dest_dir: &Path,
) -> Result<PathBuf> {
    install(
        dest_dir,
        expected_sha256,
        InstallMode::DataOnly,
        |archive| copy_archive(archive_path, archive),
    )
}

/// Download with the OS curl and follow the same data-only installation path.
pub fn fetch_and_install_bundle(
    url: &str,
    expected_sha256: &str,
    dest_dir: &Path,
) -> Result<PathBuf> {
    install(
        dest_dir,
        expected_sha256,
        InstallMode::DataOnly,
        |archive| download(url, archive),
    )
}

fn download(url: &str, archive: &Path) -> Result<()> {
    run_tool(
        Command::new("curl")
            .args([
                "--disable",
                "--fail",
                "--silent",
                "--show-error",
                "--location",
                "--globoff",
                "--proto",
                "=https,http,file",
                "--proto-redir",
                "=https,http",
                "--output",
            ])
            .arg(archive)
            .arg("--url")
            .arg(url),
    )?;
    Ok(())
}

mod signed;
use signed::SignedRelease;

/// Validate CLI options before reading archives or signed metadata.
pub fn prepare_install<'a>(args: &[&'a str]) -> Result<impl FnOnce() -> Result<PathBuf> + 'a> {
    prepare_kit_install(args, None)
}

pub fn prepare_kit_install<'a>(
    args: &[&'a str],
    kit: Option<Kit>,
) -> Result<impl FnOnce() -> Result<PathBuf> + 'a> {
    let (mut sums, mut sig) = (None, None);
    let (mut archive, mut url, mut digest, mut dest) = (None, None, None, None);
    let (mut cache, mut offline) = (None, false);
    let mut args = args.iter().copied();
    while let Some(flag) = args.next() {
        let slot = match flag {
            "--from-archive" => &mut archive,
            "--url" => &mut url,
            "--sha256" => &mut digest,
            "--sums" => &mut sums,
            "--sig" => &mut sig,
            "--dest" => &mut dest,
            "--cache-dir" => &mut cache,
            "--offline" if !offline => {
                offline = true;
                continue;
            }
            _ => return Err(format!("unknown install option {flag:?}").into()),
        };
        let value = args
            .next()
            .filter(|v| !v.is_empty() && !v.starts_with('-'))
            .ok_or_else(|| format!("missing value for {flag}"))?;
        if slot.replace(value).is_some() {
            return Err(format!("duplicate install option {flag}").into());
        }
    }
    let paths = ZamsPaths::from_env()?;
    let explicit_dest = dest.is_some();
    let dest = paths.install_root(dest.map(Path::new))?;
    let cache = paths.cache_dir(cache.map(Path::new));
    match (archive, url) {
        (Some(_), Some(_)) => return Err("choose either --from-archive or --url".into()),
        (None, None) if !offline => {
            return Err("specify one of --from-archive, --url or --offline".into())
        }
        _ => {}
    }
    let metadata = match (sums, sig, digest) {
        (None, None, Some(value)) => {
            check_digest(value)?;
            None
        }
        (Some(s), Some(t), None) => Some(Some((s, t))),
        (None, None, None) if offline => Some(None),
        _ => return Err("archive install requires --sha256 HEX or --sums FILE --sig FILE".into()),
    };
    if kit.is_some() && explicit_dest && !dest.join("current").is_file() {
        return Err("--dest must name an installed host engine archive".into());
    }
    Ok(move || {
        check_xdg_root(paths.data_home.as_deref(), &dest)?;
        if let Ok(root) = &cache {
            // A host install can proceed without a usable cache home.
            check_xdg_root(paths.cache_home.as_deref().filter(|p| p.is_dir()), root)?;
            if offline {
                // This also guards cached sums and signatures before verification.
                check_dir(&root.join("archives"))?;
            }
        }
        let cache = cache.map(|root| root.join("archives"));
        let signed = metadata
            .map(|files| {
                SignedRelease::verify(
                    &dest,
                    archive.or(url),
                    files,
                    if files.is_none() {
                        cache.as_deref().ok()
                    } else {
                        None
                    },
                )
            })
            .transpose()?;
        let digest = digest
            .or_else(|| signed.as_ref().map(|s| s.digest.as_str()))
            .unwrap();
        let save = InstallMode::Native {
            kit,
            explicit_dest,
            signed: signed.as_ref(),
            cache: cache.as_deref().ok(),
        };
        match (archive.map(Path::new), url) {
            (Some(path), None) if !offline || exists_without_following(path)? => {
                install(&dest, digest, save, |archive| copy_archive(path, archive))
            }
            _ if offline => {
                let cached = cache
                    .map_err(|e| format!("offline cache: {e}"))?
                    .join(digest.to_ascii_lowercase());
                require_file(&cached).map_err(|e| format!("offline cache: {e}"))?;
                install(
                    &dest,
                    digest,
                    InstallMode::Native {
                        kit,
                        explicit_dest,
                        cache: None,
                        signed: signed.as_ref(),
                    },
                    |archive| {
                        copy_archive(&cached, archive)
                            .map_err(|e| format!("offline cache {}: {e}", cached.display()).into())
                    },
                )
            }
            (None, Some(url)) => install(&dest, digest, save, |archive| download(url, archive)),
            _ => unreachable!("validated install source"),
        }
    })
}

/// Handle the arguments following `pdk install` for prebuilt bundles.
/// Return 2 for invalid arguments, 3 for rejected input and 6 for output errors.
/// Requires the `zams` executable's private probe entry point in the calling
/// binary. Library clients can stage data with [`install_bundle_from_archive`].
pub fn run_install(args: &[&str]) -> ExitCode {
    let mut status = 2;
    match prepare_install(args).and_then(|install| {
        status = 3;
        install()
    }) {
        Ok(path) => match writeln!(io::stdout(), "{}", path.display()) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                let _ = writeln!(io::stderr(), "zams: {e}");
                ExitCode::from(6)
            }
        },
        Err(error) => {
            let _ = writeln!(io::stderr(), "zams: pdk install: {error}");
            ExitCode::from(status)
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Engine {
    Bsim4,
    Psp103,
    Bsim3,
    Vbic,
    BsimCmg,
    Bsim3v32,
}

impl Engine {
    pub const ALL: [Self; 6] = [
        Self::Bsim4,
        Self::Psp103,
        Self::Bsim3,
        Self::Vbic,
        Self::BsimCmg,
        Self::Bsim3v32,
    ];

    pub fn descriptor(self) -> &'static str {
        match self {
            Self::Bsim4 => "bsim4_ecl",
            Self::Psp103 => "PSP103VA",
            Self::Bsim3 => "bsim3v3",
            Self::Bsim3v32 => "bsim3v32",
            Self::Vbic => "vbic13_4t",
            Self::BsimCmg => "bsimcmg_va",
        }
    }

    pub fn filename(self) -> &'static str {
        match self {
            Self::Bsim4 => REQUIRED[0],
            Self::Psp103 => REQUIRED[1],
            Self::Bsim3 => REQUIRED[2],
            Self::Bsim3v32 => "bsim3v32.osdi",
            Self::Vbic => VBIC,
            Self::BsimCmg => "bsimcmg.osdi",
        }
    }

    pub fn provides(self, descriptor: &str) -> bool {
        match self {
            Self::Bsim3 => {
                !Self::Bsim3v32.provides(descriptor) && zams_osdi::mos::is_bsim3(descriptor)
            }
            _ => self.descriptor().eq_ignore_ascii_case(descriptor),
        }
    }

    /// Numeric-only lookup. Use [`Self::for_card_with_strings`] for parsed
    /// cards, which store dotted releases such as 3.2.4 in the string fields.
    pub fn for_card(kind: &str, params: &[(String, f64)]) -> Option<Self> {
        Self::for_card_with_strings(kind, params, &[])
    }

    /// Numeric and string fields retain no relative order. The last string
    /// version takes precedence. Discovery defaults to 3.3 for malformed
    /// releases, but binding rejects them before looking up providers.
    pub fn for_card_with_strings(
        kind: &str,
        params: &[(String, f64)],
        strings: &[(String, String)],
    ) -> Option<Self> {
        Self::try_for_card_with_strings(kind, params, strings).unwrap_or(Some(Self::Bsim3))
    }

    /// Reject malformed BSIM3 versions retained as strings by the parser.
    /// Bare malformed releases are already rejected during parsing.
    pub fn try_for_card_with_strings(
        kind: &str,
        params: &[(String, f64)],
        strings: &[(String, String)],
    ) -> Result<Option<Self>> {
        fn last<'a, T>(fields: &'a [(String, T)], key: &str) -> Option<&'a T> {
            fields
                .iter()
                .rev()
                .find(|(k, _)| k.eq_ignore_ascii_case(key))
                .map(|(_, value)| value)
        }

        fn dotted_release(text: &str) -> bool {
            text.matches('.').count() == 2
                && text
                    .split('.')
                    .all(|part| !part.is_empty() && part.bytes().all(|b| b.is_ascii_digit()))
        }

        Ok(match kind {
            "nmos" | "pmos" => match last(params, "level").copied() {
                Some(8. | 49. | 53.) => {
                    // Real-valued BSIM versions encode 3.2.4 as 3.24.
                    let is_32 = |v: f64| (3.2..3.3).contains(&v);
                    let v32 = if let Some(text) = last(strings, "version") {
                        let v = text.trim();
                        match v.parse::<f64>() {
                            Ok(number) if number.is_finite() => is_32(number),
                            _ if dotted_release(v) => v.starts_with("3.2."),
                            _ => return Err(format!("invalid BSIM3 version {text:?}").into()),
                        }
                    } else {
                        last(params, "version").copied().is_some_and(is_32)
                    };
                    Some(if v32 { Self::Bsim3v32 } else { Self::Bsim3 })
                }
                Some(14. | 54.) => Some(Self::Bsim4),
                Some(72.) => Some(Self::BsimCmg),
                _ => None,
            },
            "bsim4" => Some(Self::Bsim4),
            _ => Self::ALL.into_iter().find(|engine| engine.provides(kind)),
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kit {
    Bsim4Ecl,
    Sky130,
    Gf180,
    Sg13,
    Vbic,
    Asap7,
}

impl Kit {
    // Provider priority for engines shared by multiple kits.
    pub const ALL: [Self; 6] = [
        Self::Bsim4Ecl,
        Self::Sky130,
        Self::Gf180,
        Self::Sg13,
        Self::Vbic,
        Self::Asap7,
    ];
    pub const SKY_INDEX: &str = "models/sky130.lib.spice";
    pub const GF_INDEX: &str = "sm141064.ngspice";

    pub fn name(self) -> &'static str {
        match self {
            Self::Bsim4Ecl => "bsim4-ecl",
            Self::Sky130 => "sky130",
            Self::Gf180 => "gf180mcu",
            Self::Sg13 => "sg13g2",
            Self::Vbic => "vbic",
            Self::Asap7 => "asap7",
        }
    }

    pub fn engine(self) -> Engine {
        match self {
            Self::Sg13 => Engine::Psp103,
            Self::Vbic => Engine::Vbic,
            Self::Asap7 => Engine::BsimCmg,
            Self::Bsim4Ecl | Self::Gf180 | Self::Sky130 => Engine::Bsim4,
        }
    }

    pub fn index(self) -> Option<&'static str> {
        match self {
            Self::Sg13 => Some("cornerMOSlv.lib"),
            Self::Asap7 => Some("asap7.lib"),
            Self::Gf180 => Some(Self::GF_INDEX),
            Self::Sky130 => Some(Self::SKY_INDEX),
            Self::Bsim4Ecl | Self::Vbic => None,
        }
    }
}

impl std::fmt::Display for Kit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// A one-argument .lib opens a corner. A two-argument .lib selects one
/// from another file. As in the deck reader, only opening labels identify it.
pub fn check_corners(cards: &Path, kit: Kit) -> Result<()> {
    fn argument(s: &str) -> Result<(&str, &str)> {
        let s = s.trim_start();
        if s.starts_with([';', '$']) || s.starts_with("//") {
            return Ok(("", ""));
        }
        if s.starts_with(['\'', '"']) {
            let (name, tail) = s[1..]
                .split_once(&s[..1])
                .ok_or("unterminated .lib argument")?;
            if name.trim().is_empty()
                || !(tail.is_empty()
                    || tail.starts_with(char::is_whitespace)
                    || tail.starts_with(';')
                    || tail.starts_with("//"))
            {
                return Err("invalid quoted .lib argument".into());
            }
            return Ok((name, tail));
        }
        Ok(s.split_at(
            s.find(|c: char| c.is_whitespace() || c == ';')
                .unwrap_or(s.len()),
        ))
    }

    let index = kit.index().ok_or("kit has no index")?;
    let text = fs::read_to_string(cards.join(index))?;
    let mut names = BTreeSet::new();
    let mut open = None;
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        let boundary = line.find(|c: char| c.is_whitespace() || c == ';' || c == '/');
        let (cmd, args) = line.split_at(boundary.unwrap_or(line.len()));
        let close = cmd.eq_ignore_ascii_case(".endl");
        if !close && !cmd.eq_ignore_ascii_case(".lib") {
            continue;
        }
        let (name, rest) = argument(args)?;
        let (section, tail) = argument(rest)?;
        if close {
            if open.take().is_none() || !section.is_empty() {
                return Err(format!("{index}:{}: invalid .endl", i + 1).into());
            }
            continue;
        }
        if name.is_empty() || !argument(tail)?.0.is_empty() {
            return Err(format!("{index}:{}: invalid .lib", i + 1).into());
        }
        if !section.is_empty() {
            continue;
        }
        let name = if args.trim_start().starts_with(['\'', '"']) {
            name
        } else {
            name.split("//").next().unwrap()
        };
        if !names.insert(name.to_ascii_lowercase()) {
            return Err(format!("{index}:{}: duplicate .lib section {name}", i + 1).into());
        }
        if open.replace(i + 1).is_some() {
            return Err(format!("{index}:{}: nested .lib section", i + 1).into());
        }
    }
    if let Some(line) = open {
        return Err(format!("{index}:{line}: unclosed .lib section").into());
    }
    if names.is_empty() {
        return Err(format!(
            "no supported {} corners in {index}",
            kit.name().to_ascii_uppercase()
        )
        .into());
    }
    Ok(())
}

pub struct EngineFile {
    pub path: PathBuf,
    pub digest: String,
}

pub struct Receipt {
    pub digest: String,
    pub cards: Option<String>,
}

impl Receipt {
    pub fn read(base: &Path, kit: Kit) -> Result<Option<Self>> {
        let file = base.join(kit.name());
        check_dir(base)?;
        if !regular_file(&file)? {
            return Ok(None);
        }
        let text = crate::source_text::read_input_text(&file, 4096)?;
        let (digest, cards) = text
            .trim()
            .split_once(' ')
            .filter(|(d, c)| check_digest(d).is_ok() && (*c == "-" || check_digest(c).is_ok()))
            .ok_or_else(|| format!("invalid PDK receipt {}", file.display()))?;
        Ok(Some(Self {
            digest: digest.into(),
            cards: (cards != "-").then(|| cards.to_owned()),
        }))
    }
}

/// A snapshot pins one archive generation across all descriptor lookups.
/// A legacy bundle may instead contain flat engines, tools and foundry inputs.
pub struct ModelStore {
    paths: ZamsPaths,
    bundle: PathBuf,
    archive: Option<OsdiBundleManifest>,
    local_cache: Option<PathBuf>,
}

impl ModelStore {
    pub fn open(explicit: Option<&Path>) -> Result<Self> {
        let mut paths = ZamsPaths::from_env()?;
        // A bundle requested on the command line overrides the compiler environment.
        if explicit.is_some() {
            paths.openvaf = None;
        }
        let selected = explicit.or(paths.osdi.as_deref());
        let (bundle, archive) = match paths.install_root(explicit) {
            Ok(root)
                if exists_without_following(&root.join("current"))?
                    || exists_without_following(&root.join(".install.lock"))? =>
            {
                check_xdg_root(paths.data_home.as_deref(), &root)?;
                let bundle = current_bundle_dir(&root)?;
                let file = bundle.join("manifest.json");
                require_file(&file)?;
                let manifest = read_manifest(&file)?;
                (bundle, Some(manifest))
            }
            _ => (
                match selected {
                    Some(path) => path.to_owned(),
                    None => ZamsPaths::packaged_bundle()?,
                },
                None,
            ),
        };
        // An explicitly targeted card install lives alongside the host
        // generations so doctor and simulation select it with the same root.
        let mut local_cache = archive
            .as_ref()
            .and_then(|_| bundle.parent())
            .map(|root| root.join("pdk"));
        if let Some(dir) = &local_cache {
            // A host archive remains usable even if HOME cannot be traversed.
            if paths
                .cache_home
                .as_ref()
                .is_some_and(|home| match home.metadata() {
                    Ok(m) => !m.is_dir(),
                    Err(e) => matches!(
                        e.kind(),
                        io::ErrorKind::NotADirectory | io::ErrorKind::PermissionDenied
                    ),
                })
            {
                paths.cache_home = None;
            }
            if exists_without_following(dir)? {
                require_dir(dir)?;
            } else if paths.cache_dir(None).is_ok() {
                local_cache = None;
            }
        }
        Ok(Self {
            paths,
            local_cache,
            bundle,
            archive,
        })
    }

    /// Recheck the whole pinned tree, including flat originals and osdi aliases.
    pub fn verify_archive(&self) -> Result<()> {
        if let Some(manifest) = &self.archive {
            check_host(manifest)?;
            if verify_bundle(&self.bundle, Layout::Installed)? != *manifest {
                return Err("installed manifest changed during verification".into());
            }
        }
        Ok(())
    }

    pub fn bundle(&self) -> &Path {
        &self.bundle
    }

    pub fn is_archive(&self) -> bool {
        self.archive.is_some()
    }

    pub fn cache(&self) -> Result<PathBuf> {
        if let Some(dir) = &self.local_cache {
            return Ok(dir.clone());
        }
        self.shared_cache()
    }

    fn shared_cache(&self) -> Result<PathBuf> {
        let root = self.paths.cache_dir(None)?;
        check_xdg_root(self.paths.cache_home.as_deref(), &root)?;
        Ok(root.join("pdk"))
    }

    pub fn install_cache(&self, kit: Kit) -> Result<PathBuf> {
        let base = self.cache()?;
        check_dir(&base)?;
        regular_file(&base.join(kit.name()))?;
        regular_file(&base.join(format!("{kit}.lock")))?;
        Ok(base)
    }

    pub fn compiler(&self) -> PathBuf {
        self.paths.compiler(&self.bundle, self.archive.is_some())
    }

    pub fn cards(&self, kit: Kit) -> Result<Option<PathBuf>> {
        // A destination-specific kit takes precedence without hiding other
        // kits previously staged in the shared cache.
        if let Some(base) = &self.local_cache {
            if let Some(key) = Receipt::read(base, kit)?.and_then(|entry| entry.cards) {
                return Ok(Some(base.join(key)));
            }
            if self.paths.cache_dir(None).is_err() {
                return Ok(None);
            }
        }
        let base = self.shared_cache()?;
        Ok(Receipt::read(&base, kit)?
            .and_then(|entry| entry.cards)
            .map(|key| base.join(key)))
    }

    pub fn publish_kit(&self, kit: Kit, digest: &str, cards: Option<String>) -> Result<()> {
        check_digest(digest)?;
        if let Some(key) = &cards {
            check_digest(key)?;
        }
        let base = self.cache()?;
        // Serialize the merge so concurrent engine-only updates cannot discard cards.
        let path = base.join(format!("{kit}.lock"));
        regular_file(&path)?;
        let lock = File::options()
            .create(true)
            .write(true)
            .truncate(false)
            .open(&path)
            .at(&path)?;
        lock.lock().at(&path)?;
        let cards = match (cards, kit.index()) {
            (None, Some(_)) => Receipt::read(&base, kit)?.and_then(|r| r.cards),
            (new, _) => new,
        };
        let cards = cards.as_deref().unwrap_or("-");
        Self::publish_record(&base.join(kit.name()), &format!("{digest} {cards}\n"))
    }

    pub fn has_archive_engine(&self, engine: Engine) -> bool {
        self.archive
            .as_ref()
            .is_some_and(|manifest| manifest.entries.iter().any(|e| e.name == engine.filename()))
    }

    pub fn archive_engine(&self, engine: Engine) -> Result<Option<EngineFile>> {
        let Some(manifest) = &self.archive else {
            return Ok(None);
        };
        let name = engine.filename();
        let Some(entry) = manifest.entries.iter().find(|entry| entry.name == name) else {
            // parse already required all mandatory engines.
            return Ok(None);
        };
        let dir = self.bundle.join("osdi");
        require_dir(&dir)?;
        let path = dir.join(name);
        require_file(&path)?;
        Ok(Some(EngineFile {
            path,
            digest: entry.sha256.clone(),
        }))
    }

    pub fn declared_missing(&self, engine: Engine) -> bool {
        self.archive
            .as_ref()
            .is_some_and(|m| m.schema == "zams.osdi-bundle/2")
            && !self.has_archive_engine(engine)
    }
    pub fn metadata(&self, engine: Engine) -> Option<&OsdiBundleEntry> {
        self.archive
            .as_ref()?
            .entries
            .iter()
            .find(|e| e.name == engine.filename())
    }
    pub fn require_engine(&self, kit: Kit) -> Result<EngineFile> {
        let file = self.engine(kit.engine())?.ok_or_else(|| {
            format!(
                "MODEL_UNAVAILABLE: {kit} requires {}",
                kit.engine().filename()
            )
        })?;
        if sha256_file(&file.path)? != file.digest {
            return Err(format!("PDK SHA-256 mismatch for {}", file.path.display()).into());
        }
        Ok(file)
    }

    pub fn engine(&self, engine: Engine) -> Result<Option<EngineFile>> {
        if self.declared_missing(engine) {
            return Ok(None);
        }
        // A card-only install may have copied the former generation into
        // the cache. Never let that copy pin readers after a current switch.
        if let Some(file) = self.archive_engine(engine)? {
            return Ok(Some(file));
        }
        let base = self.cache()?;
        // Keep the same engine precedence for the loader and doctor.
        for kit in Kit::ALL.into_iter().filter(|kit| kit.engine() == engine) {
            if let Some(record) = Receipt::read(&base, kit)? {
                let path = base.join(&record.digest).join(engine.filename());
                require_dir(&base.join(&record.digest))?;
                require_file(&path)?;
                check_sidecar(&path, &record.digest)?;
                return Ok(Some(EngineFile {
                    path,
                    digest: record.digest,
                }));
            }
        }
        // A directly selected flat directory is a trusted native input, like
        // --osdi. Never auto-load loose files from a source tree fallback.
        if self.paths.osdi.is_some() {
            let path = self.bundle.join(engine.filename());
            if regular_file(&path)? {
                let digest = sha256_file(&path)?;
                if exists_without_following(&path.with_added_extension("sha256"))? {
                    check_sidecar(&path, &digest)?;
                }
                return Ok(Some(EngineFile { path, digest }));
            }
        }
        Ok(None)
    }

    pub fn publish_record(path: &Path, value: &str) -> Result<()> {
        if !regular_file(path)?
            || crate::source_text::read_input_text(path, 4096)
                .as_deref()
                .ok()
                != Some(value)
        {
            publish::write_atomic_synced(path, value.as_bytes()).at(path)?;
        }
        Ok(())
    }
}

pub fn check_sidecar(path: &Path, digest: &str) -> Result<()> {
    let sidecar = path.with_added_extension("sha256");
    let recorded = require_file(&sidecar)
        .and_then(|_| Ok(crate::source_text::read_input_text(&sidecar, 66)?))
        .map_err(|e| format!("cannot verify SHA-256 for {}: {e}", path.display()))?;
    if !recorded.lines().eq([digest]) {
        return Err(format!("PDK SHA-256 mismatch for {}", path.display()).into());
    }
    Ok(())
}

#[test]
fn bsim3_string_versions_take_precedence_over_numeric_versions() {
    let params = |version| [("level".into(), 49.), ("version".into(), version)];
    for (text, numeric, expected) in [
        ("3.2.4", 3.3, 3.24),
        ("3.24", 3.3, 3.24),
        ("3.3.0", 3.24, 3.3),
        ("3.2.4a", 3.24, 3.3),
        ("3.2.", 3.24, 3.3),
        ("3.2.4.0", 3.24, 3.3),
    ] {
        let strings = [
            ("version".into(), "3.2.0".into()),
            ("VERSION".into(), text.into()),
        ];
        assert_eq!(
            Engine::for_card_with_strings("nmos", &params(numeric), &strings)
                .map(Engine::descriptor),
            Engine::for_card("nmos", &params(expected)).map(Engine::descriptor),
            "{text}"
        );
    }
}

#[test]
fn bsim3v32_is_optional_in_v1_and_independently_declared_in_v2() -> Result<()> {
    let hash = "a".repeat(64);
    let entry = |name: &str| format!(r#"{{"name":"{name}","sha256":"{hash}"}}"#);
    let v1 = |entries: &str| {
        OsdiBundleManifest::parse(&format!(
            r#"{{"schema":"zams.osdi-bundle/1","target":"linux-x86_64","entries":[{entries}]}}"#
        ))
    };
    let legacy = REQUIRED.map(entry).join(",");
    let extra = entry("bsim3v32.osdi");
    assert_eq!(v1(&legacy)?.engines.len(), 3);
    assert_eq!(v1(&format!("{legacy},{extra}"))?.engines.len(), 4);
    assert!(v1(&legacy.replace("bsim3v3.osdi", "bsim3v32.osdi")).is_err());

    let v2 = format!(
        r#"{{"schema":"zams.osdi-bundle/2","target":"linux-x86_64","engines":["bsim3v32"],
        "entries":[{{"name":"bsim3v32.osdi","sha256":"{hash}","license":"LicenseRef-BSIM3v3",
        "osdi_minor":3,"noise_typed":false,"noise_laws":[]}}]}}"#
    );
    let manifest = OsdiBundleManifest::parse(&v2)?;
    manifest.entries[0].check_release_license()?;
    assert!(OsdiBundleManifest::parse(&v2.replacen("bsim3v32", "bsim3v3", 1)).is_err());
    Ok(())
}

#[cfg(all(test, unix))]
#[test]
fn probe_timeout_stops_a_descendant_holding_the_pipes() {
    let dir = crate::test_dir::create("probe-group");
    // The leader exits successfully. Its child inherits both output pipes
    // and holds a lock so we can detect a survivor without looking up PIDs.
    let err = run_probe(Command::new("python3").current_dir(&dir).args([
        "-I",
        "-c",
        r#"
import fcntl, os, time
lock = open("held", "w")
fcntl.flock(lock, fcntl.LOCK_EX)
if os.fork() == 0:
    time.sleep(20)
"#,
    ]))
    .unwrap_err();
    assert!(err.to_string().contains("timed out"), "{err}");
    let file = File::open(dir.join("held")).unwrap();
    let deadline = Instant::now() + Duration::from_secs(2);
    while file.try_lock().is_err() {
        assert!(Instant::now() < deadline, "probe descendant still alive");
        thread::sleep(Duration::from_millis(10));
    }
    fs::remove_dir_all(dir).unwrap();
}
