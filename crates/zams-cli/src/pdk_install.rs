//! Install prebuilt OSDI bundles without loading native code. Supply the archive
//! SHA-256 from a trusted source. A bundle contains a root `manifest.json` with
//! schema `zams.osdi-bundle/1`, a target, and an `entries` array. Each entry
//! gives a `name` or relative `path` and a 64-hex `sha256`. If both are
//! supplied, the name must be the final component of the path.
//!
//! Each verified archive gets its own directory under the install root. Readers
//! call [`current_bundle_dir`] once, so an update cannot mix two generations.
//! The target describes the archive and need not match the staging machine.
#![forbid(unsafe_code)]

use crate::{cosim_config::reader::Json, paths::ZamsPaths, publish};
use std::{
    collections::BTreeSet,
    fmt::Write,
    fs::{self, File},
    io::{self, BufReader, Read},
    path::{Path, PathBuf},
    process::{Command, ExitCode},
    sync::atomic::{AtomicU64, Ordering},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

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
    Ok(hex(&sha256_reader(BufReader::new(File::open(path)?))?))
}

fn check_digest(value: &str) -> Result<()> {
    if value.len() != 64 || !value.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("expected exactly 64 hexadecimal SHA-256 digits".into());
    }
    Ok(())
}

const MODELS: [&str; 3] = ["bsim4_ecl.osdi", "psp103.osdi", "bsim3v3.osdi"];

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

// Check portable slash-delimited names even when unpacking Windows bundles
// on Unix. A trailing dot check also rejects both "." and ".." components.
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
    if !(MODELS.contains(&basename) || matches!(basename, "LICENSE" | "NOTICE"))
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
            "linux-x86_64" | "linux-aarch64" | "windows-x86_64"
        ) {
            return Err(format!("unsupported OSDI target {target:?}").into());
        }
        let entries = entries.ok_or("missing OSDI entries")?;
        let names: BTreeSet<_> = entries.iter().map(|e| e.name.as_str()).collect();
        if names.len() != entries.len() {
            return Err("duplicate OSDI entry".into());
        }
        if !MODELS.iter().all(|model| names.contains(model)) {
            return Err(format!(
                "expected exactly one entry for each of {}",
                MODELS.join(", ")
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
    if !fs::symlink_metadata(path)?.is_dir() {
        return Err(format!("expected a directory, no symlinks: {}", path.display()).into());
    }
    Ok(())
}

fn require_file(path: &Path) -> Result<()> {
    if !fs::symlink_metadata(path)?.is_file() {
        return Err(format!("expected a regular file, no symlinks: {}", path.display()).into());
    }
    Ok(())
}

// Path::try_exists follows links and reports a dangling link as absent.
fn exists_without_following(path: &Path) -> io::Result<bool> {
    match fs::symlink_metadata(path) {
        Ok(_) => Ok(true),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e),
    }
}

/// Resolve a single, complete installation. Old directories are kept so a
/// reader can continue to use its returned path across an update.
pub fn current_bundle_dir(dest_dir: &Path) -> Result<PathBuf> {
    require_dir(dest_dir)?;
    let current = dest_dir.join("current");
    require_file(&current)?;
    let digest = fs::read_to_string(current)?;
    check_digest(&digest)?;
    let path = dest_dir.join(digest);
    require_dir(&path)?;
    Ok(path)
}

struct Stage(PathBuf);

impl Stage {
    fn new(dest: &Path) -> Result<Self> {
        fs::create_dir_all(dest)?;
        require_dir(dest)?;
        static SEQ: AtomicU64 = AtomicU64::new(0);
        let mut builder = fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        loop {
            let seq = SEQ.fetch_add(1, Ordering::Relaxed);
            let path = dest.join(format!(".zams-stage-{}-{seq}", std::process::id()));
            match builder.create(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(e.into()),
            }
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
    File::open(stage.join("archive"))?.read_exact(&mut signature)?;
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
            Some(b'd') if path.is_empty() || path == "." => continue,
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
    fs::create_dir(&root)?;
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
        (self.path != alias && MODELS.contains(&self.name.as_str())).then_some(alias)
    }

    fn verify(&self, path: &Path) -> Result<()> {
        if let Some(size) = self.size_bytes {
            if fs::metadata(path)?.len() != size {
                return Err(format!("size_bytes mismatch for {}", path.display()).into());
            }
        }
        if sha256_file(path)? != self.sha256 {
            return Err(format!("SHA-256 mismatch for {}", path.display()).into());
        }
        Ok(())
    }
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
    let manifest = OsdiBundleManifest::parse(&fs::read_to_string(file)?)?;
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
        for item in fs::read_dir(dir)? {
            let item = item?;
            let path = item.path();
            let kind = item.file_type()?;
            if kind.is_dir() {
                pending.push(path);
            } else if !kind.is_file() || !expected.remove(&path) {
                return Err(
                    format!("unexpected file or symlink in bundle: {}", path.display()).into(),
                );
            }
        }
    }
    if let Some(missing) = expected.first() {
        return Err(format!("missing bundle file {}", missing.display()).into());
    }
    for (path, entry) in files {
        entry.verify(&path)?;
    }
    Ok(manifest)
}

fn install(
    dest: &Path,
    expected: &str,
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
    let installed = dest.join(&digest);
    let current = dest.join("current");
    // Reject links before leaving even an inactive generation behind.
    publish::check_pointer(&current)?;
    if exists_without_following(&installed)? {
        // Never trust an existing directory solely because of its name.
        if verify_bundle(&installed, Layout::Installed)? != manifest {
            return Err("existing bundle differs from the verified archive".into());
        }
    } else {
        // Only the installer may add these paths. Keep the builder's flat
        // files and manifest intact for consumers of either layout.
        for entry in &manifest.entries {
            if let Some(alias) = entry.model_alias() {
                fs::create_dir_all(payload.join("osdi"))?;
                publish::create_no_clobber(&payload.join(&entry.path), &payload.join(alias))?;
            }
        }
        fs::rename(payload, &installed)?;
    }
    let next = stage.0.join("current");
    let mut pointer = File::create_new(&next)?;
    io::Write::write_all(&mut pointer, digest.as_bytes())?;
    pointer.sync_all()?;
    drop(pointer);
    publish::repair_pointer(&next, &current)?;
    Ok(installed)
}

/// Install from a local .tar.gz (or .zip with BSD tar). Hash and extract a
/// private snapshot so replacing the input cannot change the verified bytes.
pub fn install_bundle_from_archive(
    archive_path: &Path,
    expected_sha256: &str,
    dest_dir: &Path,
) -> Result<PathBuf> {
    install(dest_dir, expected_sha256, |archive| {
        require_file(archive_path)?;
        io::copy(
            &mut File::open(archive_path)?,
            &mut File::create_new(archive)?,
        )?;
        Ok(())
    })
}

/// Download with the OS curl and follow the same verification and commit path.
pub fn fetch_and_install_bundle(
    url: &str,
    expected_sha256: &str,
    dest_dir: &Path,
) -> Result<PathBuf> {
    install(dest_dir, expected_sha256, |archive| {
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
    })
}

fn install_from_args(args: &[&str]) -> Result<PathBuf> {
    let (mut archive, mut url, mut digest, mut dest) = (None, None, None, None);
    let mut args = args.iter().copied();
    while let Some(flag) = args.next() {
        let slot = match flag {
            "--from-archive" => &mut archive,
            "--url" => &mut url,
            "--sha256" => &mut digest,
            "--dest" => &mut dest,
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
    let dest = ZamsPaths::from_env()?.install_root(dest.map(Path::new))?;
    match (archive, url) {
        (Some(path), None) => install_bundle_from_archive(Path::new(path), digest, &dest),
        (None, Some(url)) => fetch_and_install_bundle(url, digest, &dest),
        _ => Err("specify exactly one of --from-archive and --url".into()),
    }
}

/// Handle the arguments following `pdk install` for prebuilt bundles.
/// Print the verified directory on success and return status 2 on any failure.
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
}

impl Engine {
    pub const ALL: [Self; 3] = [Self::Bsim4, Self::Psp103, Self::Bsim3];

    pub fn descriptor(self) -> &'static str {
        match self {
            Self::Bsim4 => "bsim4_ecl",
            Self::Psp103 => "PSP103VA",
            Self::Bsim3 => "bsim3v3",
        }
    }

    pub fn filename(self) -> &'static str {
        match self {
            Self::Bsim4 => MODELS[0],
            Self::Psp103 => MODELS[1],
            Self::Bsim3 => MODELS[2],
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
}

impl Kit {
    // Provider priority for engines shared by multiple kits.
    pub const ALL: [Self; 4] = [Self::Bsim4Ecl, Self::Sky130, Self::Gf180, Self::Sg13];
    pub const SKY_INDEX: &str = "models/sky130.lib.spice";
    pub const GF_INDEX: &str = "sm141064.ngspice";

    pub fn name(self) -> &'static str {
        match self {
            Self::Bsim4Ecl => "bsim4-ecl",
            Self::Sky130 => "sky130",
            Self::Gf180 => "gf180mcu",
            Self::Sg13 => "sg13g2",
        }
    }

    pub fn engine(self) -> Engine {
        match self {
            Self::Sg13 => Engine::Psp103,
            Self::Bsim4Ecl | Self::Gf180 | Self::Sky130 => Engine::Bsim4,
        }
    }

    pub fn index(self) -> Option<&'static str> {
        match self {
            Self::Sg13 => Some("cornerMOSlv.lib"),
            Self::Gf180 => Some(Self::GF_INDEX),
            Self::Sky130 => Some(Self::SKY_INDEX),
            Self::Bsim4Ecl => None,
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
            other => other?,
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
            Ok(root) if exists_without_following(&root.join("current"))? => {
                let bundle = current_bundle_dir(&root)?;
                let file = bundle.join("manifest.json");
                require_file(&file)?;
                let manifest = OsdiBundleManifest::parse(&fs::read_to_string(file)?)?;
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

    pub fn bundle(&self) -> &Path {
        &self.bundle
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
        let lock = File::options()
            .create(true)
            .write(true)
            .truncate(false)
            .open(base.join(format!("{kit}.lock")))?;
        lock.lock()?;
        let cards = match (cards, kit.index()) {
            (None, Some(_)) => Receipt::read(&base, kit)?.and_then(|r| r.cards),
            (new, _) => new,
        };
        let cards = cards.as_deref().unwrap_or("-");
        Self::publish_record(&base.join(kit.name()), &format!("{digest} {cards}\n"))
    }

    pub fn archive_engine(&self, engine: Engine) -> Result<Option<EngineFile>> {
        let Some(manifest) = &self.archive else {
            return Ok(None);
        };
        let name = engine.filename();
        let entry = manifest
            .entries
            .iter()
            .find(|entry| entry.name == name)
            .ok_or_else(|| format!("missing archive engine {name}"))?;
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
            publish::write_atomic_synced(path, value.as_bytes())?;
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
