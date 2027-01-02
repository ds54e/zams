//! Single-writer campaign storage. Point indices are positions in the manifest.
//! Recompute fingerprints from the live inputs on each open, and call
//! [`Campaign::verify_inputs_unchanged`] immediately before publishing.
#![forbid(unsafe_code)]

pub mod center;
pub mod fingerprint;
pub mod ledger;

pub use fingerprint::{binary_identity, CampaignFingerprint, PointFingerprint, StartMode};
pub use ledger::{select_spot_check_chunk, LedgerReader, OrderedTrial, Trial, TrialStatus};

use crate::{cosim_config::reader::Json, publish};
use std::{
    collections::BTreeMap,
    fmt,
    fs::{self, File, OpenOptions, TryLockError},
    io::{self, Write},
    path::{Path, PathBuf},
};

pub const CHUNK_TRIALS: usize = 16;
const SCHEMA_VERSION: u32 = 1;
pub type Result<T> = std::result::Result<T, CampaignError>;

#[derive(Debug)]
pub enum CampaignError {
    Io(io::Error),
    AlreadyExists(PathBuf),
    Locked(PathBuf),
    Manifest(String),
    FingerprintChanged(String),
    InputChanged(PathBuf),
    Corrupt { offset: u64, reason: String },
    Nondeterminism { point_index: u32, chunk_id: u32 },
    InvalidChunk(&'static str),
    WriterStopped,
}

impl From<io::Error> for CampaignError {
    fn from(error: io::Error) -> Self {
        Self::Io(error)
    }
}

impl std::error::Error for CampaignError {}

impl fmt::Display for CampaignError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => e.fmt(f),
            Self::AlreadyExists(path) => {
                write!(f, "{} already exists, use --resume", path.display())
            }
            Self::Locked(path) => {
                write!(f, "campaign locked by another writer at {}", path.display())
            }
            Self::Manifest(e) => write!(f, "invalid campaign.json: {e}"),
            Self::FingerprintChanged(fields) => {
                write!(f, "cannot resume: changed campaign fields: {fields}")
            }
            Self::InputChanged(path) => write!(f, "campaign input changed: {}", path.display()),
            Self::Corrupt { offset, reason } => {
                write!(f, "corrupt trials.zlg at byte {offset}: {reason}")
            }
            Self::Nondeterminism {
                point_index,
                chunk_id,
            } => write!(f, "nondeterminism at point {point_index}, chunk {chunk_id}"),
            Self::InvalidChunk(reason) => write!(f, "invalid campaign chunk: {reason}"),
            Self::WriterStopped => f.write_str("campaign writer stopped after a previous error"),
        }
    }
}

const LOCK_FILE: &str = ".campaign.lock";

// Never unlink the lock file. All writers must lock the same inode, even
// across a crash. Explicit unlock() on drop prevents WouldBlock when a
// concurrent spawn briefly inherits the fd. On SIGKILL, the kernel still
// releases the lock when the last descriptor closes.
struct CampaignLock {
    _file: File,
}

impl Drop for CampaignLock {
    fn drop(&mut self) {
        let _ = self._file.unlock();
    }
}

impl CampaignLock {
    fn acquire(dir: &Path) -> Result<Self> {
        let path = dir.join(LOCK_FILE);
        publish::check_pointer(&path)?;
        let mut file = OpenOptions::new()
            .create(true)
            .truncate(false)
            .read(true)
            .write(true)
            .open(&path)?;
        match file.try_lock() {
            Ok(()) => (),
            Err(TryLockError::WouldBlock) => return Err(CampaignError::Locked(path)),
            Err(TryLockError::Error(e)) => return Err(e.into()),
        }
        // Only the owner may refresh the diagnostic metadata.
        #[cfg(unix)]
        if std::os::unix::fs::MetadataExt::nlink(&file.metadata()?) != 1 {
            return Err(io::Error::other("expected an unshared campaign lock file").into());
        }
        file.set_len(0)?;
        let host = std::env::var("HOSTNAME")
            .or_else(|_| std::env::var("COMPUTERNAME"))
            .or_else(|_| fs::read_to_string("/etc/hostname"))
            .unwrap_or_else(|_| "unknown".into());
        writeln!(file, "pid={} host={}", std::process::id(), host.trim())?;
        Ok(Self { _file: file })
    }
}

fn only_lock(dir: &Path) -> io::Result<bool> {
    let mut entries = fs::read_dir(dir)?;
    let Some(entry) = entries.next().transpose()? else {
        return Ok(false);
    };
    Ok(entry.file_name() == LOCK_FILE
        && entry.file_type()?.is_file()
        && entries.next().transpose()?.is_none())
}

pub(crate) fn manifest(fp: &CampaignFingerprint, points: &[PointFingerprint]) -> String {
    let points = points
        .iter()
        .map(|p| format!(r#""{}""#, p.hex()))
        .collect::<Vec<_>>();
    format!(
        r#"{{"schema_version":{SCHEMA_VERSION},"chunk_trials":{CHUNK_TRIALS},"campaign":{},"points":[{}]}}"#,
        fp.json(),
        points.join(",")
    )
}

type JsonResult<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn check_map(
    j: &mut Json<'_>,
    name: &str,
    current: &BTreeMap<String, String>,
    changed: &mut Vec<String>,
) -> JsonResult<()> {
    let mut stored = BTreeMap::new();
    j.object(|key, j| {
        stored.insert(key.to_owned(), j.string()?);
        Ok(())
    })?;
    for (key, value) in current {
        if stored.remove(key).as_ref() != Some(value) {
            changed.push(format!("{name}.{key}"));
        }
    }
    // Remaining keys were removed from the current configuration.
    changed.extend(stored.into_keys().map(|key| format!("{name}.{key}")));
    Ok(())
}

/// The shared JSON reader rejects duplicate keys. Require every v1 field,
/// including settings whose value might legitimately be empty.
fn check_manifest(src: &str, fp: &CampaignFingerprint, point_count: usize) -> Result<Vec<String>> {
    let mut j = Json::new(src, "campaign.json");
    let mut fields = 0;
    let mut changed = Vec::new();
    let mut points = Vec::new();
    j.object(|key, j| {
        match key {
            "schema_version" => {
                j.schema_version(&[SCHEMA_VERSION])?;
            }
            "chunk_trials" if j.number()?.parse::<usize>()? == CHUNK_TRIALS => (),
            "points" => {
                points = j.array(|j| {
                    let digest = j.string()?;
                    if digest.len() != 64 || !digest.bytes().all(|b| b.is_ascii_hexdigit()) {
                        return Err("invalid point SHA-256".into());
                    }
                    Ok(digest)
                })?
            }
            "campaign" => j.object(|name, j| {
                fields += 1;
                let matches = match name {
                    "settings" => return check_map(j, name, &fp.settings, &mut changed),
                    "solver_flags" => return check_map(j, name, &fp.solver_flags, &mut changed),
                    "binary_identity" => j.string()? == fp.binary_identity,
                    "analysis_kind" => j.string()? == fp.analysis_kind,
                    "base_seed" => j.number()?.parse::<u64>()? == fp.base_seed,
                    "variation_mode" => j.string()? == fp.variation_mode,
                    "metric_names" => j.array(|j| j.string())? == fp.metric_names,
                    "start_mode" => j.string()? == fp.start_mode.name(),
                    _ => return Err(format!("unknown campaign field {name}").into()),
                };
                if !matches {
                    changed.push(name.to_owned());
                }
                Ok(())
            })?,
            _ => return Err(format!("unsupported {key}").into()),
        }
        fields += 1;
        Ok(())
    })
    .map_err(|e| CampaignError::Manifest(e.to_string()))?;
    if fields != 4 + 8 || !j.rest().is_empty() {
        return Err(CampaignError::Manifest(
            "missing manifest fields or trailing data".into(),
        ));
    }
    if points.len() != point_count {
        changed.push(format!(
            "point count (stored {}, requested {point_count})",
            points.len()
        ));
    }
    if !changed.is_empty() {
        return Err(CampaignError::FingerprintChanged(changed.join(", ")));
    }
    Ok(points)
}

pub struct Campaign {
    directory: PathBuf,
    writer: ledger::Writer,
    points: Vec<[u8; 32]>,
    inputs: BTreeMap<PathBuf, String>,
    invalidated: Vec<u32>,
    // Fields drop in declaration order. Keep exclusion through the final sync.
    _lock: CampaignLock,
}

impl Campaign {
    /// Create a new campaign, retry a lock-only interrupted creation, or
    /// require an existing campaign on resume.
    pub fn open(
        dir: &Path,
        fp: &CampaignFingerprint,
        points: &[PointFingerprint],
        resume: bool,
    ) -> Result<Self> {
        // Check shared inputs just once per append, even across a large grid.
        let mut inputs = BTreeMap::new();
        for (path, hash) in points.iter().flat_map(PointFingerprint::input_hashes) {
            let previous = inputs.entry(path.clone()).or_insert_with(|| hash.clone());
            if previous != hash {
                return Err(CampaignError::InputChanged(path.clone()));
            }
        }
        if !resume {
            match fs::create_dir(dir) {
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {
                    if !dir.is_dir() || !only_lock(dir)? {
                        return Err(CampaignError::AlreadyExists(dir.to_owned()));
                    }
                }
                result => result?,
            }
        }
        let lock = CampaignLock::acquire(dir)?;
        // A competing creator may have completed before we acquired the lock.
        if !resume && !only_lock(dir)? {
            return Err(CampaignError::AlreadyExists(dir.to_owned()));
        }
        let path = dir.join("campaign.json");
        let ledger = dir.join("trials.zlg");
        let mut invalidated = Vec::new();
        if resume {
            let has_manifest = publish::check_pointer(&path)?;
            let has_ledger = publish::check_pointer(&ledger)?;
            if !has_manifest {
                let reason = if !has_ledger && only_lock(dir)? {
                    "missing after interrupted creation, retry without --resume"
                } else {
                    "missing, cannot resume this campaign"
                };
                return Err(CampaignError::Manifest(reason.into()));
            }
            let previous = check_manifest(
                &crate::source_text::read_input_text(&path, crate::source_text::MAX_DATA_BYTES)?,
                fp,
                points.len(),
            )?;
            for (i, (old, new)) in previous.iter().zip(points).enumerate() {
                if *old != new.hex() {
                    invalidated.push(i as u32);
                }
            }
        }
        // Check the size before creating the ledger, so a rejected creation
        // leaves only the lock and can be retried.
        let updated = if !resume || !invalidated.is_empty() {
            let text = manifest(fp, points);
            crate::source_text::check_data_size("campaign.json", text.len())?;
            Some(text)
        } else {
            None
        };
        let writer = ledger::Writer::open(&ledger, fp, points, resume)?;
        if let Some(text) = updated {
            publish::write_atomic_synced(&path, text.as_bytes())?;
        }
        Ok(Self {
            directory: dir.to_owned(),
            writer,
            points: points.iter().map(PointFingerprint::digest).collect(),
            inputs,
            invalidated,
            _lock: lock,
        })
    }

    pub fn invalidated_points(&self) -> &[u32] {
        &self.invalidated
    }

    pub fn recovered_bytes(&self) -> u64 {
        self.writer.recovered_bytes
    }

    pub fn reader(&self) -> &LedgerReader {
        &self.writer.reader
    }

    /// Only completed solver outcomes belong here. Propagate worker and I/O
    /// errors to the runner without submitting a partially computed chunk.
    /// Round the last chunk up to 16 trials and apply the requested run count
    /// at reduction time, so extending the campaign never rewrites a chunk.
    pub fn append(&mut self, point_index: u32, chunk_id: u32, trials: &[Trial]) -> Result<()> {
        let point = self
            .points
            .get(point_index as usize)
            .ok_or(CampaignError::InvalidChunk("unknown point index"))?;
        self.verify_inputs_unchanged()?;
        self.writer.append(*point, point_index, chunk_id, trials)
    }

    pub(crate) fn directory(&self) -> &Path {
        &self.directory
    }

    pub fn verify_inputs_unchanged(&self) -> Result<()> {
        for (path, expected) in &self.inputs {
            fingerprint::verify_input(path, expected)?;
        }
        Ok(())
    }

    pub fn flush(&mut self) -> Result<()> {
        self.writer.flush()
    }

    /// Keep the writer lock through both synced replacements. No report can
    /// be published on a failed flush or against changed inputs.
    pub fn publish_reports(&mut self, csv: &str, json: &str) -> Result<()> {
        self.flush()?;
        self.verify_inputs_unchanged()?;
        let csv_path = self.directory.join("report.csv");
        let json_path = self.directory.join("report.json");
        publish::check_pointer(&csv_path)?;
        publish::check_pointer(&json_path)?;
        publish::write_atomic_synced(&csv_path, csv.as_bytes())?;
        publish::write_atomic_synced(&json_path, json.as_bytes())?;
        Ok(())
    }

    /// Unlike dropping the guard, report durability errors to the caller.
    pub fn close(mut self) -> Result<()> {
        self.writer.flush()
    }
}
