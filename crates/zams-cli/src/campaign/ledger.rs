//! Version 1 uses little-endian integers. The header is magic, version and
//! campaign SHA-256. Each record starts with its total length (including the
//! length and digest), point digest, point index, chunk ID and trial count.
//! SHA-256 covers the entire record up to the digest, including framing.
//!
//! Trial status is 0 for success, 1 for solver failure, 2 for a violated
//! assertion and 3 for an unresolved assertion. Only 1 carries a failure
//! code (i32). All failures carry a length-prefixed UTF-8 diagnostic. A metric
//! count and raw u64 words follow. Length and metric count are u16.
use super::{CampaignError, CampaignFingerprint, PointFingerprint, Result, CHUNK_TRIALS};
use crate::pdk_install::sha256_bytes;
use std::{
    collections::BTreeMap,
    fs::{File, OpenOptions},
    io::{self, BufReader, Read, Write},
    path::Path,
    sync::mpsc::{self, RecvTimeoutError},
    thread,
    time::Duration,
};

const MAGIC_VERSION: &[u8] = b"ZLG\0\x01\0\0\0";
const FRAME: usize = 4 + 32 + 4 + 4 + 2;
const SHA: usize = 32;
const MIN_RECORD: usize = FRAME + CHUNK_TRIALS * 3 + SHA;
const MAX_RECORD: usize =
    FRAME + CHUNK_TRIALS * (1 + 4 + 2 + u16::MAX as usize + 2 + 8 * u16::MAX as usize) + SHA;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TrialStatus {
    Ok,
    AssertionFailed(String),
    AssertionUnknown(String),
    SolverFailed { code: i32, message: String },
}

/// Bitwise equality deliberately distinguishes signed zero and NaN payloads.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Trial {
    pub status: TrialStatus,
    pub metric_bits: Vec<u64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OrderedTrial<'a> {
    pub point_index: u32,
    pub trial_index: u64,
    pub trial: &'a Trial,
}

#[derive(Default)]
pub struct LedgerReader {
    chunks: BTreeMap<(u32, u32), Vec<Trial>>,
}

impl LedgerReader {
    /// Validate a snapshot without starting a writer or repairing a torn tail.
    pub fn read_only(
        dir: &Path,
        fp: &CampaignFingerprint,
        points: &[PointFingerprint],
    ) -> Result<Self> {
        let stored = super::check_manifest(
            &crate::source_text::read_input_text(
                &dir.join("campaign.json"),
                crate::source_text::MAX_DATA_BYTES,
            )?,
            fp,
            points.len(),
        )?;
        if stored.iter().zip(points).any(|(s, p)| *s != p.hex()) {
            return Err(CampaignError::FingerprintChanged("point digest".into()));
        }
        let mut header = MAGIC_VERSION.to_vec();
        header.extend(fp.digest());
        let file = File::open(dir.join("trials.zlg"))?;
        Ok(replay(
            &file,
            Replay::ReadOnly,
            &header,
            points,
            fp.metric_names.len(),
        )?
        .0)
    }

    /// Shards have a fixed matrix and budget. Neither stale generations nor
    /// duplicate frames (even byte-equal ones) belong to a completed shard.
    pub(crate) fn add_shard(
        &mut self,
        dir: &Path,
        fp: &CampaignFingerprint,
        points: &[PointFingerprint],
        expected: impl Iterator<Item = (u32, u32)>,
    ) -> Result<()> {
        let mut header = MAGIC_VERSION.to_vec();
        header.extend(fp.digest());
        let file = crate::source_text::open_input_file(&dir.join("trials.zlg"))?;
        let (part, _) = replay(&file, Replay::Shard, &header, points, fp.metric_names.len())?;
        if !part.chunks.keys().copied().eq(expected) {
            return Err(CampaignError::InvalidChunk(
                "missing or unexpected shard chunks",
            ));
        }
        for (key, trials) in part.chunks {
            if self.chunks.insert(key, trials).is_some() {
                return Err(CampaignError::InvalidChunk("overlapping shard chunks"));
            }
        }
        Ok(())
    }

    pub(crate) fn ordered_chunks(&self) -> impl Iterator<Item = (u32, u32, &[Trial])> {
        self.chunks
            .iter()
            .map(|(&(i, id), trials)| (i, id, trials.as_slice()))
    }

    pub fn chunk(&self, point_index: u32, chunk_id: u32) -> Option<&[Trial]> {
        self.chunks.get(&(point_index, chunk_id)).map(Vec::as_slice)
    }

    pub fn point_chunks(&self, point_index: u32) -> impl Iterator<Item = u32> + '_ {
        self.chunks
            .range((point_index, 0)..=(point_index, u32::MAX))
            .map(|(&(_, id), _)| id)
    }

    pub fn collect_ordered(&self) -> Vec<OrderedTrial<'_>> {
        let mut ordered = Vec::new();
        for (&(point_index, chunk_id), trials) in &self.chunks {
            for (offset, trial) in trials.iter().enumerate() {
                ordered.push(OrderedTrial {
                    point_index,
                    trial_index: u64::from(chunk_id) * CHUNK_TRIALS as u64 + offset as u64,
                    trial,
                });
            }
        }
        ordered
    }
}

/// Independent of completion order, including for sparse sets of chunks.
pub fn select_spot_check_chunk(point_chunks: impl IntoIterator<Item = u32>) -> Option<u32> {
    point_chunks.into_iter().min()
}

fn encode(
    point: [u8; 32],
    index: u32,
    id: u32,
    trials: &[Trial],
    metrics: usize,
) -> Result<Vec<u8>> {
    if trials.len() != CHUNK_TRIALS {
        return Err(CampaignError::InvalidChunk("expected exactly 16 trials"));
    }
    let mut bytes = vec![0; 4];
    bytes.extend(point);
    bytes.extend(index.to_le_bytes());
    bytes.extend(id.to_le_bytes());
    bytes.extend((trials.len() as u16).to_le_bytes());
    for trial in trials {
        let (tag, code, message) = match &trial.status {
            TrialStatus::Ok => (0, None, None),
            TrialStatus::SolverFailed { code, message } => (1, Some(*code), Some(message)),
            TrialStatus::AssertionFailed(message) => (2, None, Some(message)),
            TrialStatus::AssertionUnknown(message) => (3, None, Some(message)),
        };
        bytes.push(tag);
        if let Some(code) = code {
            bytes.extend(code.to_le_bytes());
        }
        if let Some(message) = message {
            let len = u16::try_from(message.len())
                .map_err(|_| CampaignError::InvalidChunk("trial message too long"))?;
            bytes.extend(len.to_le_bytes());
            bytes.extend(message.as_bytes());
        }
        let count = trial.metric_bits.len();
        if count != metrics && !(count == 0 && trial.status != TrialStatus::Ok) {
            return Err(CampaignError::InvalidChunk("wrong metric count"));
        }
        bytes.extend((count as u16).to_le_bytes());
        for bits in &trial.metric_bits {
            bytes.extend(bits.to_le_bytes());
        }
    }
    let len = (bytes.len() + SHA) as u32;
    bytes[..4].copy_from_slice(&len.to_le_bytes());
    bytes.extend(sha256_bytes(&bytes));
    Ok(bytes)
}

fn invalid(reason: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

fn take<const N: usize>(src: &mut &[u8]) -> io::Result<[u8; N]> {
    let mut buf = [0; N];
    src.read_exact(&mut buf)?;
    Ok(buf)
}

struct Chunk {
    point: [u8; 32],
    index: u32,
    id: u32,
    trials: Vec<Trial>,
}

fn read_message(src: &mut &[u8]) -> io::Result<String> {
    let len = u16::from_le_bytes(take(src)?) as usize;
    let message = src.split_off(..len).ok_or(io::ErrorKind::UnexpectedEof)?;
    std::str::from_utf8(message)
        .map(str::to_owned)
        .map_err(|_| invalid("invalid solver message"))
}

/// Parse independently of the length word. In particular a length bit flip
/// extending an earlier record past EOF must not look like a torn append.
fn decode(bytes: &[u8], declared: usize, metrics: usize) -> io::Result<Chunk> {
    let mut src = &bytes[4..];
    let point = take(&mut src)?;
    let index = u32::from_le_bytes(take(&mut src)?);
    let id = u32::from_le_bytes(take(&mut src)?);
    let count = u16::from_le_bytes(take(&mut src)?) as usize;
    if count != CHUNK_TRIALS {
        return Err(invalid("invalid trial count"));
    }
    let mut trials = Vec::with_capacity(count);
    for _ in 0..count {
        let status = match take(&mut src)? {
            [0] => TrialStatus::Ok,
            [1] => TrialStatus::SolverFailed {
                code: i32::from_le_bytes(take(&mut src)?),
                message: read_message(&mut src)?,
            },
            [2] => TrialStatus::AssertionFailed(read_message(&mut src)?),
            [3] => TrialStatus::AssertionUnknown(read_message(&mut src)?),
            _ => return Err(invalid("invalid trial status")),
        };
        let n = u16::from_le_bytes(take(&mut src)?) as usize;
        if n != metrics && !(n == 0 && status != TrialStatus::Ok) {
            return Err(invalid("invalid metric count"));
        }
        let mut metric_bits = Vec::with_capacity(n);
        for _ in 0..n {
            metric_bits.push(u64::from_le_bytes(take(&mut src)?));
        }
        trials.push(Trial {
            status,
            metric_bits,
        });
    }
    let end = bytes.len() - src.len();
    if end + SHA != declared {
        return Err(invalid("record length disagrees with payload"));
    }
    if !sha256_bytes(&bytes[..end]).starts_with(src) {
        return Err(invalid("SHA-256 mismatch"));
    }
    if src.len() < SHA {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(Chunk {
        point,
        index,
        id,
        trials,
    })
}

fn mismatch(point_index: u32, chunk_id: u32) -> CampaignError {
    CampaignError::Nondeterminism {
        point_index,
        chunk_id,
    }
}

// A damaged variable-length field can swallow an entire subsequent frame.
// Only scan on suspected truncation. Never use a later frame to skip damage.
fn contains_later_record(bytes: &[u8]) -> bool {
    bytes
        .windows(FRAME)
        .enumerate()
        .skip(1)
        .any(|(start, frame)| {
            if frame[FRAME - 2..] != (CHUNK_TRIALS as u16).to_le_bytes() {
                return false;
            }
            let len = u32::from_le_bytes(frame[..4].try_into().unwrap()) as usize;
            if !(MIN_RECORD..=bytes.len() - start).contains(&len) {
                return false;
            }
            let record = &bytes[start..start + len];
            sha256_bytes(&record[..len - SHA]) == record[len - SHA..]
        })
}

#[derive(PartialEq)]
enum Replay {
    Recover,
    ReadOnly,
    Shard,
}

/// Do not mutate the file until the entire preceding history has passed
/// framing, checksum and duplicate checks.
fn replay(
    file: &File,
    mode: Replay,
    header: &[u8],
    points: &[PointFingerprint],
    metrics: usize,
) -> Result<(LedgerReader, u64)> {
    let size = file.metadata()?.len();
    let mut input = BufReader::new(file);
    let mut bytes = vec![0; header.len()];
    if size >= header.len() as u64 {
        input.read_exact(&mut bytes)?;
    }
    if bytes != header {
        return Err(CampaignError::Corrupt {
            offset: 0,
            reason: "invalid header, version or campaign digest".into(),
        });
    }
    let mut reader = LedgerReader::default();
    let mut stale = BTreeMap::new();
    let mut offset = header.len() as u64;
    while size - offset >= 4 {
        let corrupt = |reason: &str| CampaignError::Corrupt {
            offset,
            reason: reason.into(),
        };
        input.read_exact(&mut bytes[..4])?;
        let len = u32::from_le_bytes(bytes[..4].try_into().unwrap()) as usize;
        if len == 0 {
            // A power loss can leave a zero-filled extent. Verify the entire
            // suffix before truncating, even when it spans many records.
            let mut remaining = size - offset - 4;
            bytes.resize(8192, 0);
            while remaining != 0 {
                let n = remaining.min(bytes.len() as u64) as usize;
                input.read_exact(&mut bytes[..n])?;
                if bytes[..n].iter().any(|&b| b != 0) {
                    return Err(corrupt("non-zero data after zero record length"));
                }
                remaining -= n as u64;
            }
            break;
        }
        if !(MIN_RECORD..=MAX_RECORD).contains(&len) {
            return Err(corrupt("invalid record length"));
        }
        let available = (size - offset).min(len as u64) as usize;
        bytes.resize(available, 0);
        input.read_exact(&mut bytes[4..])?;
        let chunk = match decode(&bytes, len, metrics) {
            Err(e) if available < len && e.kind() == io::ErrorKind::UnexpectedEof => {
                if contains_later_record(&bytes) {
                    return Err(corrupt("incomplete record before a later valid record"));
                }
                break;
            }
            Err(e) => return Err(corrupt(&e.to_string())),
            Ok(chunk) => chunk,
        };
        let key = (chunk.index, chunk.id);
        let point = points
            .get(chunk.index as usize)
            .ok_or_else(|| corrupt("unknown point index"))?;
        if mode == Replay::Shard
            && (point.digest() != chunk.point || reader.chunks.contains_key(&key))
        {
            return Err(corrupt("mismatched or duplicate shard record"));
        }
        if point.digest() == chunk.point {
            if reader
                .chunk(chunk.index, chunk.id)
                .is_some_and(|old| old != chunk.trials)
            {
                return Err(mismatch(chunk.index, chunk.id));
            }
            reader.chunks.insert(key, chunk.trials);
        } else {
            // Validate duplicates even in obsolete generations without
            // retaining their trial data.
            let checksum: [u8; SHA] = bytes[len - SHA..].try_into().unwrap();
            if stale
                .insert((key, chunk.point), checksum)
                .is_some_and(|old| old != checksum)
            {
                return Err(mismatch(chunk.index, chunk.id));
            }
        }
        offset += len as u64;
    }
    if offset != size {
        if mode != Replay::Recover {
            return Err(CampaignError::Corrupt {
                offset,
                reason: "incomplete tail in read-only campaign".into(),
            });
        }
        file.set_len(offset)?;
        file.sync_data()?;
    }
    Ok((reader, size - offset))
}

// File writes are unbuffered. A separate timer bounds the unsynced interval
// even when the runner is idle or a solver takes minutes between chunks.
struct SyncTimer {
    stop: mpsc::Sender<()>,
    task: thread::JoinHandle<io::Result<()>>,
}

impl SyncTimer {
    fn start(file: &File) -> io::Result<Self> {
        let mut file = file.try_clone()?;
        let (stop, rx) = mpsc::channel();
        let task = thread::Builder::new()
            .name("campaign-sync".into())
            .spawn(move || {
                while let Err(RecvTimeoutError::Timeout) =
                    rx.recv_timeout(Duration::from_millis(500))
                {
                    file.flush()?;
                    file.sync_data()?;
                }
                Ok(())
            })?;
        Ok(Self { stop, task })
    }

    fn finish(self) -> io::Result<()> {
        let _ = self.stop.send(());
        self.task
            .join()
            .map_err(|_| io::Error::other("campaign sync worker panicked"))?
    }
}

pub(super) struct Writer {
    file: File,
    metrics: usize,
    timer: Option<SyncTimer>,
    stopped: bool,
    pub reader: LedgerReader,
    pub recovered_bytes: u64,
}

impl Writer {
    pub fn open(
        path: &Path,
        fp: &CampaignFingerprint,
        points: &[PointFingerprint],
        resume: bool,
    ) -> Result<Self> {
        let metrics = fp.metric_names.len();
        if metrics > u16::MAX as usize {
            return Err(CampaignError::Manifest("too many metrics".into()));
        }
        let mut header = MAGIC_VERSION.to_vec();
        header.extend(fp.digest());
        let (reader, recovered_bytes) = if resume {
            // Windows requires write access to truncate a torn tail. The caller
            // holds the campaign lock across recovery and the append-only reopen.
            let recovery_file = OpenOptions::new().read(true).write(true).open(path)?;
            replay(&recovery_file, Replay::Recover, &header, points, metrics)?
        } else {
            (LedgerReader::default(), 0)
        };
        let mut file = OpenOptions::new()
            .read(true)
            .append(true)
            .create_new(!resume)
            .open(path)?;
        if !resume {
            file.write_all(&header)?;
            file.sync_all()?;
        }
        Ok(Self {
            file,
            metrics,
            reader,
            recovered_bytes,
            timer: None,
            stopped: false,
        })
    }

    fn check(&mut self) -> Result<()> {
        if self.stopped {
            return Err(CampaignError::WriterStopped);
        }
        if self.timer.as_ref().is_some_and(|t| t.task.is_finished()) {
            self.stopped = true;
            self.timer.take().unwrap().finish()?;
            return Err(CampaignError::WriterStopped);
        }
        Ok(())
    }

    pub fn append(&mut self, point: [u8; 32], index: u32, id: u32, trials: &[Trial]) -> Result<()> {
        self.check()?;
        if let Some(previous) = self.reader.chunk(index, id) {
            if previous != trials {
                self.stopped = true;
                return Err(mismatch(index, id));
            }
            return Ok(());
        }
        let bytes = encode(point, index, id, trials, self.metrics)?;
        if self.timer.is_none() {
            self.timer = Some(SyncTimer::start(&self.file)?);
        }
        // Never append beyond a possible partial write, even if a caller
        // attempts to continue after an I/O error.
        self.stopped = true;
        self.file.write_all(&bytes)?;
        self.reader.chunks.insert((index, id), trials.to_vec());
        self.stopped = false;
        Ok(())
    }

    pub fn flush(&mut self) -> Result<()> {
        // Join before syncing so an in-flight timer error cannot race a
        // successful foreground sync. The next append restarts the timer.
        if let Some(timer) = self.timer.take() {
            let stopped = self.stopped;
            self.stopped = true;
            timer.finish()?;
            self.file.flush()?;
            self.file.sync_data()?;
            self.stopped = stopped;
        }
        self.check()
    }
}

impl Drop for Writer {
    fn drop(&mut self) {
        let _ = self.flush();
    }
}

#[test]
fn flush_propagates_an_in_flight_timer_failure_and_stops_the_writer() {
    let dir = crate::test_dir::create("campaign-sync");
    let (stop, rx) = mpsc::channel();
    // The error cannot be visible to a pre-flush is_finished() check.
    let task = thread::spawn(move || {
        rx.recv().unwrap();
        Err(io::Error::other("timer sync failed"))
    });
    let mut writer = Writer {
        file: File::create_new(dir.join("trials.zlg")).unwrap(),
        metrics: 0,
        timer: Some(SyncTimer { stop, task }),
        stopped: false,
        reader: LedgerReader::default(),
        recovered_bytes: 0,
    };
    assert!(matches!(
        writer.flush(),
        Err(CampaignError::Io(e)) if e.to_string() == "timer sync failed"
    ));
    assert!(matches!(writer.flush(), Err(CampaignError::WriterStopped)));
    drop(writer);
    std::fs::remove_dir_all(dir).unwrap();
}
