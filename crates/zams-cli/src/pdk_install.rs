//! Install prebuilt OSDI bundles. Supply the archive
//! SHA-256 from a trusted source. A bundle contains a root `manifest.json` with
//! schema `zams.osdi-bundle/1`, a target, and an `entries` array. Each entry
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
    fmt::Write,
    fs::{self, File},
    io::{self, BufReader, Read},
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

// FIPS 180-4 §§4.2.2, 5.3.3 and 6.2.2. Use the portable scalar compression
// routine from compile/sha256.rs without its CPU-specific dispatch.
const INITIAL: [u32; 8] = [
    0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
];
const K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

fn compress_scalar(state: &mut [u32; 8], block: &[u8; 64]) {
    let mut w = [0u32; 64];
    for (i, bytes) in block.as_chunks::<4>().0.iter().enumerate() {
        w[i] = u32::from_be_bytes(*bytes);
    }
    for i in 16..64 {
        let x = w[i - 15];
        let y = w[i - 2];
        let s0 = x.rotate_right(7) ^ x.rotate_right(18) ^ (x >> 3);
        let s1 = y.rotate_right(17) ^ y.rotate_right(19) ^ (y >> 10);
        w[i] = w[i - 16]
            .wrapping_add(s0)
            .wrapping_add(w[i - 7])
            .wrapping_add(s1);
    }
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = *state;
    for (k, word) in K.into_iter().zip(w) {
        let sum1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let choose = (e & f) ^ (!e & g);
        let t1 = h
            .wrapping_add(sum1)
            .wrapping_add(choose)
            .wrapping_add(k)
            .wrapping_add(word);
        let sum0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let majority = (a & b) ^ (a & c) ^ (b & c);
        let t2 = sum0.wrapping_add(majority);
        [a, b, c, d, e, f, g, h] = [t1.wrapping_add(t2), a, b, c, d.wrapping_add(t1), e, f, g];
    }
    for (slot, value) in state.iter_mut().zip([a, b, c, d, e, f, g, h]) {
        *slot = slot.wrapping_add(value);
    }
}

// FIPS 180-4 §5.1.1. Only the last block (and possibly a padding block)
// needs to be retained. A short read does not necessarily indicate EOF.
fn sha256_reader(mut source: impl Read) -> io::Result<[u8; 32]> {
    let mut state = INITIAL;
    let mut length = 0u64;
    let mut block = [0; 64];
    let mut used = 0;
    loop {
        let n = match source.read(&mut block[used..]) {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            other => other?,
        };
        if n == 0 {
            break;
        }
        length = length.checked_add(n as u64 * 8).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "SHA-256 message too long")
        })?;
        used += n;
        if used == block.len() {
            compress_scalar(&mut state, &block);
            used = 0;
        }
    }
    block[used] = 0x80;
    block[used + 1..].fill(0);
    if used >= 56 {
        compress_scalar(&mut state, &block);
        block.fill(0);
    }
    block[56..].copy_from_slice(&length.to_be_bytes());
    compress_scalar(&mut state, &block);
    let mut digest = [0; 32];
    for (chunk, word) in digest.as_chunks_mut::<4>().0.iter_mut().zip(state) {
        *chunk = word.to_be_bytes();
    }
    Ok(digest)
}

pub fn sha256_bytes(bytes: &[u8]) -> [u8; 32] {
    sha256_reader(bytes).expect("in-memory SHA-256 input")
}

pub fn hex(bytes: &[u8]) -> String {
    let mut result = String::with_capacity(bytes.len() * 2);
    for byte in bytes {
        write!(result, "{byte:02x}").unwrap();
    }
    result
}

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

// VBIC is optional in version 1 archives. Keep accepting MOS-only releases.
const REQUIRED: [&str; 3] = ["bsim4_ecl.osdi", "psp103.osdi", "bsim3v3.osdi"];
const VBIC: &str = "vbic_1p3.osdi";
fn engine_file(name: &str) -> bool {
    REQUIRED.contains(&name) || name == VBIC
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct OsdiBundleEntry {
    pub name: String,
    pub path: PathBuf,
    pub sha256: String,
    pub size_bytes: Option<u64>,
    pub license: Option<String>,
    pub upstream_source: Option<String>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct OsdiBundleManifest {
    pub schema: String,
    pub version: Option<String>,
    pub target: String,
    pub entries: Vec<OsdiBundleEntry>,
}

// Enforce slash-only names before the host interprets them. Reject Windows
// separators, drive/stream prefixes, controls (including NUL), empty components
// and trailing dots/spaces (including "." and "..").
fn check_relative(path: &str) -> Result<()> {
    if path.contains(['\\', ':'])
        || path.chars().any(char::is_control)
        || path
            .split('/')
            .any(|c| c.is_empty() || c.ends_with(['.', ' ']))
    {
        return Err(format!("invalid relative bundle path {path:?}").into());
    }
    Ok(())
}

fn metadata_string(json: &mut Json<'_>, key: &str) -> Result<String> {
    let value = json.string()?;
    if value.trim().is_empty() {
        return Err(format!("empty OSDI {key}").into());
    }
    Ok(value)
}

fn parse_entry(json: &mut Json<'_>) -> Result<OsdiBundleEntry> {
    let (mut name, mut path, mut sha256) = (None, None, None);
    let (mut size_bytes, mut license, mut upstream_source) = (None, None, None);
    json.object(|key, json| {
        match key {
            "name" => name = Some(json.string()?),
            "path" => path = Some(json.string()?),
            "sha256" => sha256 = Some(json.string()?),
            "size_bytes" => size_bytes = Some(json.number()?.parse::<u64>()?),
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
    if !(engine_file(basename) || matches!(basename, "LICENSE" | "NOTICE"))
        || name.as_deref().is_some_and(|n| n != basename)
    {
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
    })
}

impl OsdiBundleManifest {
    pub fn parse(src: &str) -> Result<Self> {
        let mut json = Json::new(src, "OSDI manifest");
        let (mut schema, mut target, mut entries) = (None, None, None);
        let mut version = None;
        json.object(|key, json| {
            match key {
                "schema" => schema = Some(json.string()?),
                "version" => version = Some(metadata_string(json, key)?),
                "target" => target = Some(json.string()?),
                "entries" => entries = Some(json.array(parse_entry)?),
                _ => return Err(format!("unknown OSDI manifest field {key:?}").into()),
            }
            Ok(())
        })?;
        if !json.rest().is_empty() {
            return Err("trailing data in OSDI manifest".into());
        }
        let schema = schema.ok_or("missing OSDI schema")?;
        if schema != "zams.osdi-bundle/1" {
            return Err(format!("unsupported OSDI schema {schema:?}").into());
        }
        let target = target.ok_or("missing OSDI target")?;
        if !matches!(
            target.as_str(),
            "linux-x86_64"
                | "linux-aarch64"
                | "windows-x86_64"
                | "aarch64-apple-darwin"
                | "macos-aarch64"
        ) {
            return Err(format!("unsupported OSDI target {target:?}").into());
        }
        let entries = entries.ok_or("missing OSDI entries")?;
        let names: BTreeSet<_> = entries.iter().map(|e| e.name.as_str()).collect();
        if names.len() != entries.len() {
            return Err("duplicate OSDI entry".into());
        }
        if !REQUIRED.iter().all(|model| names.contains(model)) {
            return Err(format!(
                "expected exactly one entry for each of {}",
                REQUIRED.join(", ")
            )
            .into());
        }
        Ok(Self {
            schema,
            version,
            target,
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
    require_dir(dest_dir)?;
    Ok(dest_dir.join(read_pointer(dest_dir, "current")?))
}

fn read_pointer(root: &Path, name: &str) -> Result<String> {
    let pointer = root.join(name);
    require_file(&pointer)?;
    // Managed generations use exact pointer bytes. Older hand-written
    // current files may have trailing whitespace from a text editor.
    let legacy = name == "current" && !exists_without_following(&root.join(".install.lock"))?;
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
        require_dir(dest)?;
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
    let output = command
        .output()
        .map_err(|e| format!("cannot run {tool}: {e}"))?;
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
        if !seen.insert(path) {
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
        Ok(())
    }
}

fn read_manifest(file: &Path) -> Result<OsdiBundleManifest> {
    let json = fs::read_to_string(file).at(file)?;
    OsdiBundleManifest::parse(&json).map_err(|e| format!("{}: {e}", file.display()).into())
}

enum Layout {
    Archive,
    Installed,
}

// Walk the actual tree without following links. Match the complete set of
// files before opening any paths supplied by the manifest.
fn verify_bundle(root: &Path, layout: Layout) -> Result<OsdiBundleManifest> {
    require_dir(root)?;
    let file = root.join("manifest.json");
    require_file(&file)?;
    let manifest = read_manifest(&file)?;
    let mut files = Vec::new();
    for entry in &manifest.entries {
        files.push((root.join(&entry.path), entry));
        if matches!(layout, Layout::Installed) {
            if let Some(alias) = entry.model_alias() {
                files.push((root.join(alias), entry));
            }
        }
    }
    let mut expected: BTreeSet<_> = files.iter().map(|(path, _)| path.clone()).collect();
    expected.insert(root.join("manifest.json"));
    let mut pending = vec![root.to_owned()];
    while let Some(dir) = pending.pop() {
        for item in fs::read_dir(&dir).at(&dir)? {
            let item = item.at(&dir)?;
            let path = item.path();
            let kind = item.file_type().at(&path)?;
            if kind.is_dir() {
                pending.push(path);
            } else if !kind.is_file() || !expected.remove(&path) {
                return Err(
                    format!("unexpected file or symlink in bundle: {}", path.display()).into(),
                );
            }
        }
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
        return Err(errors.join(", ").into());
    }
    Ok(manifest)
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

/// Keep native constructors, diagnostics and loader failures out of the parent.
/// The child uses the same digest-enforcing loader as simulation.
pub fn probe_engine(path: &Path, digest: &str) -> Result<(String, Option<String>)> {
    let output = run_probe(
        Command::new(std::env::current_exe()?)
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
            probe_engine(&root.join(&entry.path), &entry.sha256)?;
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
    let dest = ZamsPaths::from_env()?.install_root(explicit)?;
    if !exists_without_following(&dest)? {
        return Err(format!(
            "no previous OSDI bundle: install root {} does not exist",
            dest.display()
        )
        .into());
    }
    require_dir(&dest)?;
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
            eprintln!("zams: warning: cannot clear duplicate previous pointer: {e}");
        }
    }
    Ok(previous)
}

fn cache_archive(archive: &Path, cache: &Path, digest: &str) -> Result<()> {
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
        eprintln!(
            "zams: warning: cannot remove quarantine {}: {e}",
            quarantine.display()
        );
    }
    Ok(())
}

enum InstallMode<'a> {
    DataOnly,
    Native { cache: Option<&'a Path> },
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
    if let InstallMode::Native { cache } = mode {
        probe_bundle(&payload, &manifest)?;
        if let Some(cache) = cache {
            if let Err(e) = cache_archive(&archive, cache, &digest) {
                eprintln!(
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
    let _lock = writer_lock(dest)?;
    let existing = exists_without_following(&installed)?;
    if existing {
        // Never trust an existing directory solely because of its name.
        let verified = verify_bundle(&installed, Layout::Installed);
        if verified.as_ref().ok() == Some(&manifest) {
            activate(dest, &digest)?;
            return Ok(installed);
        }
        // Only the native CLI has validated the replacement on this host.
        if matches!(mode, InstallMode::DataOnly) {
            verified?;
            return Err("existing bundle differs from the verified archive".into());
        }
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
    activate(dest, &digest)?;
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

fn install_from_args(args: &[&str]) -> Result<PathBuf> {
    let (mut archive, mut url, mut digest, mut dest) = (None, None, None, None);
    let (mut cache, mut offline) = (None, false);
    let mut args = args.iter().copied();
    while let Some(flag) = args.next() {
        let slot = match flag {
            "--from-archive" => &mut archive,
            "--url" => &mut url,
            "--sha256" => &mut digest,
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
            .filter(|v| !v.is_empty() && !v.starts_with("--"))
            .ok_or_else(|| format!("missing value for {flag}"))?;
        if slot.replace(value).is_some() {
            return Err(format!("duplicate install option {flag}").into());
        }
    }
    let digest = digest.ok_or("archive install requires --sha256 HEX")?;
    check_digest(digest)?;
    let paths = ZamsPaths::from_env()?;
    let dest = paths.install_root(dest.map(Path::new))?;
    let cache = paths
        .cache_dir(cache.map(Path::new))
        .map(|dir| dir.join("archives"));
    let save = InstallMode::Native {
        cache: cache.as_deref().ok(),
    };
    match (archive.map(Path::new), url) {
        (Some(_), Some(_)) => Err("choose either --from-archive or --url".into()),
        (Some(path), None) if !offline || exists_without_following(path)? => {
            install(&dest, digest, save, |archive| copy_archive(path, archive))
        }
        _ if offline => {
            let cached = cache
                .map_err(|e| format!("offline cache: {e}"))?
                .join(digest.to_ascii_lowercase());
            install(
                &dest,
                digest,
                InstallMode::Native { cache: None },
                |archive| {
                    copy_archive(&cached, archive)
                        .map_err(|e| format!("offline cache {}: {e}", cached.display()).into())
                },
            )
        }
        (None, Some(url)) => install(&dest, digest, save, |archive| download(url, archive)),
        _ => Err("specify one of --from-archive, --url or --offline".into()),
    }
}

/// Handle the arguments following `pdk install` for prebuilt bundles.
/// Print the verified directory on success and return status 2 on any failure.
/// Requires the `zams` executable's private probe entry point in the calling
/// binary. Library clients can stage data with [`install_bundle_from_archive`].
pub fn run_install(args: &[&str]) -> ExitCode {
    match install_from_args(args) {
        Ok(path) => {
            println!("{}", path.display());
            ExitCode::SUCCESS
        }
        Err(error) => {
            eprintln!("zams: pdk install: {error}");
            ExitCode::from(2)
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Engine {
    Bsim4,
    Psp103,
    Bsim3,
    Vbic,
}

impl Engine {
    pub const ALL: [Self; 4] = [Self::Bsim4, Self::Psp103, Self::Bsim3, Self::Vbic];

    pub fn descriptor(self) -> &'static str {
        match self {
            Self::Bsim4 => "bsim4_ecl",
            Self::Psp103 => "PSP103VA",
            Self::Bsim3 => "bsim3v3",
            Self::Vbic => "vbic13_4t",
        }
    }

    pub fn filename(self) -> &'static str {
        match self {
            Self::Bsim4 => REQUIRED[0],
            Self::Psp103 => REQUIRED[1],
            Self::Bsim3 => REQUIRED[2],
            Self::Vbic => VBIC,
        }
    }

    pub fn provides(self, descriptor: &str) -> bool {
        match self {
            Self::Bsim3 => zams_osdi::mos::is_bsim3(descriptor),
            _ => self.descriptor().eq_ignore_ascii_case(descriptor),
        }
    }

    pub fn for_card(kind: &str, params: &[(String, f64)]) -> Option<Self> {
        match kind {
            "nmos" | "pmos" => {
                let (_, level) = params
                    .iter()
                    .rev()
                    .find(|(k, _)| k.eq_ignore_ascii_case("level"))?;
                match *level {
                    8. | 49. | 53. => Some(Self::Bsim3),
                    14. | 54. => Some(Self::Bsim4),
                    _ => None,
                }
            }
            "bsim4" => Some(Self::Bsim4),
            _ => Self::ALL.into_iter().find(|engine| engine.provides(kind)),
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Kit {
    Bsim4Ecl,
    Sky130,
    Gf180,
    Sg13,
    Vbic,
}

impl Kit {
    // Provider priority for engines shared by multiple kits.
    pub const ALL: [Self; 5] = [
        Self::Bsim4Ecl,
        Self::Sky130,
        Self::Gf180,
        Self::Sg13,
        Self::Vbic,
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
        }
    }

    pub fn engine(self) -> Engine {
        match self {
            Self::Sg13 => Engine::Psp103,
            Self::Vbic => Engine::Vbic,
            Self::Bsim4Ecl | Self::Gf180 | Self::Sky130 => Engine::Bsim4,
        }
    }

    pub fn index(self) -> Option<&'static str> {
        match self {
            Self::Sg13 => Some("cornerMOSlv.lib"),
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
        let text = match fs::read_to_string(&file) {
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
            other => other.at(&file)?,
        };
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
        Ok(Self {
            paths,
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
        Ok(self.paths.cache_dir(None)?.join("pdk"))
    }

    pub fn compiler(&self) -> PathBuf {
        self.paths.compiler(&self.bundle, self.archive.is_some())
    }

    pub fn cards(&self, kit: Kit) -> Result<Option<PathBuf>> {
        let base = self.cache()?;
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

    pub fn engine(&self, engine: Engine) -> Result<Option<EngineFile>> {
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
            if path.is_file() {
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
        if fs::read_to_string(path).as_deref().ok() != Some(value) {
            publish::write_atomic_synced(path, value.as_bytes()).at(path)?;
        }
        Ok(())
    }
}

pub fn check_sidecar(path: &Path, digest: &str) -> Result<()> {
    let recorded = fs::read_to_string(path.with_added_extension("sha256"))
        .map_err(|e| format!("cannot verify SHA-256 for {}: {e}", path.display()))?;
    if !recorded.lines().eq([digest]) {
        return Err(format!("PDK SHA-256 mismatch for {}", path.display()).into());
    }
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
