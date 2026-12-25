//! One portable image: configuration identity, sealed CLI and bridge state,
//! complete recording prefixes, and the SV wire journal through the pending ACK.
use super::{digit, new_output, transcript::Wire, Circuit, EventLog, LoadedDeck, Mode, Tick};
use crate::{
    compile::{digest, file_digest},
    source_text::open_input_file,
    Result, Scratch,
};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{self, BufReader, Read, Seek, SeekFrom, Write},
    ops::Range,
    path::{Path, PathBuf},
};
use zams_api::{PhysTime, SvTick};
use zams_cli::xwf2;
use zams_solve::{
    fnv1a, incremental_cache::DigitalCheckpointEnvelope, BridgeCheckpoint, Logic, FNV_OFFSET,
};

pub(super) const MAX_IMAGE_BYTES: u64 = 1 << 30;
const VPI_SYNC: &[u8; 9] = b"sync=vpi\n";
const MAGIC: &[u8] = b"ZAMSCOSIMCKP4";

type RestoreResult<T> = std::result::Result<T, RestoreError>;

#[derive(Debug)]
pub(super) enum RestoreError {
    Open(io::Error),
    Io {
        path: PathBuf,
        source: Box<dyn std::error::Error>,
    },
    Diverged(String),
}

impl RestoreError {
    fn io(path: &Path, source: impl Into<Box<dyn std::error::Error>>) -> Self {
        Self::Io {
            path: path.to_owned(),
            source: source.into(),
        }
    }
}

impl std::fmt::Display for RestoreError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Open(e) => write!(f, "COSIM-RESTORE-IO: {e}"),
            Self::Io { path, source } => {
                write!(f, "COSIM-RESTORE-IO: {}: {source}", path.display())
            }
            Self::Diverged(reason) => write!(f, "COSIM-RESTORE-DIVERGED: {reason}"),
        }
    }
}

impl std::error::Error for RestoreError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Open(e) => Some(e),
            Self::Io { source, .. } => Some(source.as_ref()),
            Self::Diverged(_) => None,
        }
    }
}

// Both automatic sync detection and full restore use the same guarded open.
fn open_image(path: &Path) -> RestoreResult<(File, u64)> {
    let file = open_input_file(path).map_err(RestoreError::Open)?;
    let size = file
        .metadata()
        .map_err(|e| RestoreError::io(path, e))?
        .len();
    Ok((file, size))
}

pub(super) fn uses_vpi(path: &str) -> RestoreResult<bool> {
    let (mut file, _) = open_image(Path::new(path))?;
    let mut header = [0; MAGIC.len() + VPI_SYNC.len()];
    file.read_exact(&mut header)
        .map_err(|source| match source.kind() {
            io::ErrorKind::UnexpectedEof => RestoreError::Diverged("truncated checkpoint".into()),
            _ => RestoreError::io(Path::new(path), source),
        })?;
    Ok(header.starts_with(MAGIC) && header.ends_with(VPI_SYNC))
}

pub(super) struct Save {
    pub target: u64,
    pub path: PathBuf,
    pub wire: Wire,
}

pub(super) fn save_option(args: &mut Vec<String>) -> Result<Option<Save>> {
    let Some(i) = args.iter().position(|a| a == "--save-at") else {
        return Ok(None);
    };
    let operands = args
        .get(i + 1..i + 3)
        .filter(|v| v.iter().all(|s| !s.is_empty() && !s.starts_with('-')))
        .ok_or("--save-at requires a target in ps and a checkpoint file")?;
    let target = zams_cli::numeric::whole_ps(&operands[0])?;
    let path = new_output("--save-at", &operands[1])?;
    args.drain(i..i + 3);
    Ok(Some(Save {
        target,
        path,
        wire: Wire::default(),
    }))
}

pub(super) fn identity(
    deck: &LoadedDeck,
    map: &str,
    mode: Mode,
    adaptive: bool,
    config: &zams_solve::Config,
    tick_fs: u64,
    flags: &BTreeMap<String, String>,
) -> Result<String> {
    let mut files = deck
        .inputs
        .iter()
        .map(|path| {
            if deck.base.libraries.contains(path) {
                zams_osdi::OsdiLibrary::file_sha256(path)
            } else {
                file_digest(path)
            }
        })
        .collect::<io::Result<Vec<_>>>()?;
    files.sort(); // Identity follows the inputs when they move to another machine.
                  // Bind only simulation inputs. The wire journal checks the digital peer's
                  // behavior, so backend names, HDL paths and executable overrides stay out.
    let mut key = format!(
        "cosim-2\ntick_fs={tick_fs}\nmax_step={:016x}\nerrpreset={:?}\n{}\n{}\n{}\n{}\n{}\n{}\n",
        config.max_step.to_bits(),
        config.errpreset,
        config.osdi_workers,
        mode == Mode::Event,
        adaptive,
        flags.get("--param-seed").map_or("0", String::as_str),
        flags.get("--variation").map_or("all", String::as_str),
        digest(map.as_bytes())?
    );
    if deck.measures.iter().any(|m| m.analysis == "tran") {
        key.push_str("dense-measurements=1\n");
    }
    // Include effective power settings, including overrides from --set.
    for (name, value) in super::power::parameters(deck) {
        key.push_str(&format!("power:{name}={:016x}\n", value.to_bits()));
    }
    if let Some(fmax) = config.noise_fmax {
        key.push_str(&format!(
            "noise={:016x}/{}/{:016x}\n",
            fmax.to_bits(),
            config.white_noise_seed.unwrap_or_default(),
            config.noise_scale.to_bits()
        ));
    }
    for hash in files {
        key.push_str(&hash);
    }
    Ok(digest(key.as_bytes())?)
}

pub(super) fn read_bytes<const N: usize>(input: &mut impl Read) -> Result<[u8; N]> {
    let mut bytes = [0; N];
    input.read_exact(&mut bytes)?;
    Ok(bytes)
}
pub(super) fn word(input: &mut impl Read) -> Result<u64> {
    Ok(u64::from_le_bytes(read_bytes(input)?))
}

pub(super) fn logic(input: &mut impl Read) -> Result<Logic> {
    Ok(match read_bytes(input)? {
        [b'0'] => Logic::Low,
        [b'1'] => Logic::High,
        [b'x'] => Logic::X,
        [b'z'] => Logic::Z,
        _ => return Err("invalid checkpoint logic".into()),
    })
}

impl Circuit<'_> {
    fn host_state(&self, deliver_next: bool, hash: u64) -> Result<Vec<u8>> {
        // The original header (flags 0/1) encodes a 1000 fs tick. Keep
        // that image byte-exact. Bit 1 adds a little-endian tick_fs word.
        let extended = self.quantum != Tick::Ps;
        // Bit 2 carries multi-island accounting across the sealed cut.
        let named = self.named_islands;
        let mut out =
            vec![u8::from(deliver_next) | (u8::from(extended) << 1) | (u8::from(named) << 2)];
        if self.scalars.aperture_energy.is_some() {
            out[0] |= 8 | 16; // Aperture sum and its rounding correction.
        }
        if extended {
            out.extend(self.quantum.fs().to_le_bytes());
        }
        for value in [self.sealed.0, self.generation, hash] {
            out.extend(value.to_le_bytes());
        }
        if named {
            out.extend(self.cross_island_rollbacks.to_le_bytes());
        }
        for &bit in &self.drives {
            out.push(digit(bit.ok_or("uninitialized drive at checkpoint")?) as u8);
        }
        out.extend(self.inputs().map(|bit| digit(bit) as u8));
        for pin in &self.io {
            let watch = &pin.receiver;
            if extended {
                out.extend(watch.feedback_ticks.to_le_bytes());
            } else {
                out.push((watch.feedback_ticks / self.feedback_gap.end()).try_into()?);
            }
            out.push(watch.last_toggle.is_some() as u8);
            if let Some((tick, bit)) = watch.last_toggle {
                out.extend(tick.0.to_le_bytes());
                out.push(digit(bit) as u8);
            }
        }
        self.rnm.save_latches(&mut out)?;
        for group in self.scalars.groups.iter().filter(|g| !g.is_empty()) {
            let bytes = crate::measure::checkpoint::encode(group)?;
            out.extend((bytes.len() as u64).to_le_bytes());
            out.extend(bytes);
        }
        if let Some(meter) = &self.scalars.jitter {
            meter.save(&mut out);
        }
        for check in &self.scalars.timing {
            check.save(&mut out);
        }
        // Verification reruns the whole trajectory, including the prefix
        // preceding a restore. Retain the accepted maxima for that prefix.
        if !self.scalars.timing.is_empty() {
            for step in &self.scalars.max_steps {
                out.extend(step.to_le_bytes());
            }
        }
        if let Some(energy) = self.scalars.aperture_energy {
            out.extend(energy.sum.to_le_bytes());
            out.extend(energy.correction.to_le_bytes());
        }
        self.power.save(&mut out)?;
        Ok(out)
    }

    fn load_host(
        &mut self,
        mut input: impl Read,
        tick: u64,
        generation: u64,
        frame: &str,
    ) -> Result<(bool, u64)> {
        let flags = read_bytes::<1>(&mut input)?[0];
        let extended = flags & 2 != 0;
        let tick_fs = if extended { word(&mut input)? } else { 1000 };
        let named = flags & 4 != 0;
        let saved_energy = flags & 8 != 0;
        let compensated = flags & 16 != 0;
        if flags > 31
            || (compensated && !saved_energy)
            || (saved_energy && self.scalars.aperture_energy.is_none())
            || named != self.named_islands
            || tick_fs != self.quantum.fs()
        {
            return Err("checkpoint host tick_fs or flags mismatch".into());
        }
        let deliver = flags & 1 != 0;
        self.sealed = SvTick(word(&mut input)?);
        self.generation = word(&mut input)?;
        let hash = word(&mut input)?;
        if self.sealed.0 != tick || self.generation != generation {
            return Err("inconsistent checkpoint boundary or generation".into());
        }
        if named {
            self.cross_island_rollbacks = word(&mut input)?;
            if self.cross_island_rollbacks > self.bridge.solver().metrics().rollback_count {
                return Err("inconsistent cross-island rollback count".into());
            }
        }
        for bit in &mut self.drives {
            *bit = Some(logic(&mut input)?);
        }
        let frame = if self.capture {
            super::adc::split_frame(frame)?.0
        } else {
            frame
        };
        let mut fields = frame.split(' ');
        let bits = fields.next().ok_or("missing checkpoint DRIVE")?;
        let matches = if self.drives.is_empty() {
            bits == "0"
        } else {
            bits.chars()
                .eq(self.drives.iter().rev().map(|bit| digit(bit.unwrap())))
        };
        if !matches {
            return Err("checkpoint drive latch differs from final DRIVE".into());
        }
        for bit in self.senses.iter_mut().chain(&mut self.host.bits) {
            *bit = logic(&mut input)?;
        }
        for pin in &mut self.io {
            pin.change(&self.drives)?; // The sealed out/OE pair determines the cached intent.
            let elapsed = if extended {
                word(&mut input)?
            } else {
                u64::from(read_bytes::<1>(&mut input)?[0])
                    .checked_mul(*self.feedback_gap.end())
                    .ok_or("invalid checkpoint pad watch")?
            };
            pin.receiver.feedback_ticks = elapsed;
            pin.receiver.last_toggle = match read_bytes(&mut input)? {
                [0] if elapsed == 0 => None,
                [1] if elapsed / self.feedback_gap.end() < 32 => {
                    let last = word(&mut input)?;
                    let bit = logic(&mut input)?;
                    if elapsed > last || last > tick || !matches!(bit, Logic::High | Logic::Low) {
                        return Err("invalid checkpoint pad watch".into());
                    }
                    Some((SvTick(last), bit))
                }
                _ => return Err("invalid checkpoint pad watch".into()),
            };
        }
        if !self.io.is_empty() {
            // The pre- and post-delivery captures precede the real drive words.
            for _ in 0..2 {
                let capture = fields.next().ok_or("missing split-pad capture")?;
                if capture.len() != self.drives.len()
                    || !capture.bytes().all(|b| b"01xz".contains(&b))
                {
                    return Err("invalid checkpoint split-pad capture".into());
                }
            }
        }
        self.rnm.restore_latches(&mut input, fields)?;
        for group in self.scalars.groups.iter_mut().filter(|g| !g.is_empty()) {
            let size = word(&mut input)?;
            let mut bytes = Vec::new();
            (&mut input).take(size).read_to_end(&mut bytes)?;
            if bytes.len() as u64 != size {
                return Err("truncated checkpoint measurements".into());
            }
            crate::measure::checkpoint::restore(group, &bytes)?;
        }
        if let Some(meter) = &mut self.scalars.jitter {
            meter.restore(&mut input, self.sealed)?;
        }
        for check in &mut self.scalars.timing {
            check.restore(&mut input, self.sealed)?;
        }
        if !self.scalars.timing.is_empty() {
            for step in &mut self.scalars.max_steps {
                *step = f64::from_le_bytes(read_bytes(&mut input)?);
                if !step.is_finite() || *step < 0. {
                    return Err("invalid checkpoint timing step".into());
                }
            }
        }
        if saved_energy {
            let energy = super::adc::Energy {
                sum: f64::from_le_bytes(read_bytes(&mut input)?),
                correction: if compensated {
                    f64::from_le_bytes(read_bytes(&mut input)?)
                } else {
                    0.
                },
            };
            if !energy.sum.is_finite() || !energy.correction.is_finite() {
                return Err("invalid checkpoint ADC aperture energy".into());
            }
            self.scalars.aperture_energy = Some(energy);
        } else if self
            .scalars
            .adc
            .as_ref()
            .and_then(super::adc::Aperture::window)
            .is_some_and(|w| w[0] < PhysTime::at(self.sealed))
        {
            // Legacy ADC+rail images contain only the whole-transient integral.
            self.scalars.aperture_energy = None;
        }
        self.power
            .restore(&mut input, tick, tick_fs, &self.scalars.groups)?;
        if input.read(&mut [0])? != 0 {
            return Err("extra checkpoint latch bytes".into());
        }
        Ok((deliver, hash))
    }
}

pub(super) struct Recordings<'a> {
    pub wave: &'a mut xwf2::Writer<File>,
    pub log: &'a mut EventLog,
    pub wave_path: &'a Path,
    pub event_path: &'a Path,
}

fn blob(out: &mut File, bytes: &[u8]) -> Result<()> {
    out.write_all(&(bytes.len() as u64).to_le_bytes())?;
    out.write_all(bytes)?;
    Ok(())
}

// A live --event controller is restored by replaying its Wire through the
// pending ACK. Standalone runners supply opaque save_state bytes instead.
// This overlong zero cannot begin a legacy OPEN (see transcript::Wire).
const DIGITAL: &[u8] = b"\x80\0D3";
const WIRE_PROTOCOL: u32 = 3;
const OVERHEAD: usize = DIGITAL.len() + DigitalCheckpointEnvelope::HEADER_LEN;

fn save_state(out: &mut File, events: impl io::BufRead, wire: &Wire) -> Result<()> {
    let state = wire.bytes();
    let header = DigitalCheckpointEnvelope::replay_header(WIRE_PROTOCOL, events, state)?;
    out.write_all(&((OVERHEAD + state.len()) as u64).to_le_bytes())?;
    out.write_all(DIGITAL)?;
    out.write_all(&header)?;
    out.write_all(state)?;
    Ok(())
}

fn load_state(mut bytes: Vec<u8>, events: impl io::BufRead) -> Result<Wire> {
    if let Some(envelope) = bytes.strip_prefix(DIGITAL) {
        let (header, state) = envelope
            .split_at_checked(DigitalCheckpointEnvelope::HEADER_LEN)
            .ok_or("truncated digital checkpoint")?;
        if header != DigitalCheckpointEnvelope::replay_header(WIRE_PROTOCOL, events, state)? {
            return Err("inconsistent digital checkpoint or event journal".into());
        }
        bytes.drain(..OVERHEAD);
    } else {
        return Err("unsupported pre-V4 digital checkpoint".into());
    }
    Ok(Wire::from_checkpoint(bytes))
}

// Capture sealed solver state before reserve. The recording prefixes stay unchanged
// until the resulting ACK completes the wire journal and fixes the image size.
pub(super) struct Staged {
    observe_sha256: String,
    dir: Scratch,
    out: File,
}

impl Staged {
    pub fn capture(
        path: &Path,
        key: &str,
        vpi: bool,
        circuit: &Circuit,
        deliver: bool,
        event_hash: u64,
    ) -> Result<Self> {
        let dir = Scratch::in_dir(path.parent().ok_or("missing checkpoint directory")?)?;
        let mut out = File::create(dir.0.join("image"))?;
        out.write_all(MAGIC)?;
        if vpi {
            out.write_all(VPI_SYNC)?;
        }
        out.write_all(key.as_bytes())?;
        blob(&mut out, &circuit.host_state(deliver, event_hash)?)?;
        blob(&mut out, circuit.bridge.checkpoint()?.as_bytes())?;
        Ok(Self {
            dir,
            out,
            observe_sha256: circuit.observe_sha256.clone(),
        })
    }

    #[cfg(test)]
    fn publish(self, save: &Save, files: Recordings<'_>) -> Result<()> {
        self.publish_branch(save, files, &[])
    }

    pub fn publish_branch(
        mut self,
        save: &Save,
        files: Recordings<'_>,
        branch: &[u8],
    ) -> Result<()> {
        files.log.out.as_mut().ok_or("missing event log")?.flush()?;
        let mut events = File::open(files.event_path)?;
        let wave_len = files.wave.snapshot_len();
        let event_len = events.metadata()?.len();
        check_budget(
            self.out
                .stream_position()?
                .checked_add(8 + branch.len() as u64)
                .ok_or("branch section overflow")?,
            wave_len,
            event_len,
            (OVERHEAD + save.wire.bytes().len()) as u64,
        )?;
        self.out.write_all(&wave_len.to_le_bytes())?;
        files
            .wave
            .snapshot(File::open(files.wave_path)?, &mut self.out)?;
        self.out.write_all(&event_len.to_le_bytes())?;
        let start = self.out.stream_position()?;
        if io::copy(&mut (&mut events).take(event_len), &mut self.out)? != event_len
            || events.read(&mut [0])? != 0
        {
            return Err("event prefix size changed during copy".into());
        }
        let image = self.dir.0.join("image");
        let mut snapshot = File::open(&image)?;
        let sealed = part(&mut snapshot, start..start + event_len)?;
        save_state(&mut self.out, BufReader::new(sealed), &save.wire)?;
        blob(&mut self.out, branch)?;
        // Keep the solver state and journal independent of the recording layout.
        self.out.write_all(self.observe_sha256.as_bytes())?;
        let hash = file_digest(&image)?;
        self.out.write_all(hash.as_bytes())?;
        super::publish::create_no_clobber(&image, &save.path)?;
        Ok(())
    }
}

// Header budget includes the framed branch. Three other length-prefixed sections and both ASCII digests follow the solver image.
fn check_budget(header: u64, wave: u64, events: u64, wire: u64) -> Result<()> {
    [header, wave, events, wire]
        .into_iter()
        .try_fold(MAX_IMAGE_BYTES - 3 * 8 - 128, |remaining, bytes| {
            remaining.checked_sub(bytes)
        })
        .ok_or("cosim checkpoint exceeds 1 GiB")?;
    Ok(())
}

pub(super) struct Replay {
    pub cut: super::branch::Cut,
    observe_sha256: [u8; 64],
    image: File,
    key: [u8; 64],
    pub named_islands: bool,
    host: Range<u64>,
    bridge: Range<u64>,
    wave: Range<u64>,
    events: Range<u64>,
    pub wire: Wire,
    temp: Scratch,
}

fn section(image: &mut File, end: u64) -> Result<Range<u64>> {
    let size = word(image)?;
    let start = image.stream_position()?;
    let limit = start
        .checked_add(size)
        .filter(|&n| n <= end)
        .ok_or("invalid section length")?;
    image.seek(SeekFrom::Start(limit))?;
    Ok(start..limit)
}

fn part(image: &mut File, range: Range<u64>) -> Result<io::Take<&mut File>> {
    image.seek(SeekFrom::Start(range.start))?;
    Ok(image.take(range.end - range.start))
}

impl Replay {
    pub fn snapshot(&self) -> PathBuf {
        self.temp.0.join("image")
    }
    pub fn load(path: &Path, vpi: bool) -> RestoreResult<Self> {
        // Replay can take arbitrarily long. Keep the exact file whose digest
        // was verified, even if the caller edits the original in place.
        let (source, size) = open_image(path)?;
        if size > MAX_IMAGE_BYTES {
            return Err(RestoreError::Diverged(
                "cosim checkpoint exceeds 1 GiB".into(),
            ));
        }
        let temp = Scratch::new().map_err(|e| RestoreError::io(&std::env::temp_dir(), e))?;
        let copy = temp.0.join("image");
        let mut image = File::options()
            .create_new(true)
            .read(true)
            .write(true)
            .open(&copy)
            .map_err(|e| RestoreError::io(&copy, e))?;
        // Bound the copy even if the input grows after the metadata check.
        let mut source = source.take(size);
        let input_error = |e| RestoreError::io(path, e);
        if io::copy(&mut source, &mut image).map_err(input_error)? != size
            || source.into_inner().read(&mut [0]).map_err(input_error)? != 0
        {
            return Err(RestoreError::Diverged(
                "checkpoint size changed during copy".into(),
            ));
        }
        image.rewind().map_err(|e| RestoreError::io(&copy, e))?;
        Self::decode(image, size, temp, vpi).map_err(|e| RestoreError::Diverged(e.to_string()))
    }

    fn decode(mut image: File, size: u64, temp: Scratch, vpi: bool) -> Result<Self> {
        let end = size.checked_sub(64).ok_or("truncated checkpoint")?;
        let hash = digest(BufReader::new((&mut image).take(end)))?;
        if read_bytes::<64>(&mut image)? != hash.as_bytes() {
            return Err("checkpoint checksum mismatch".into());
        }
        image.rewind()?;
        if read_bytes::<{ MAGIC.len() }>(&mut image)? != MAGIC {
            return Err(
                "checkpoint format or configuration mismatch; regenerate a CKP4 image".into(),
            );
        }
        if vpi && read_bytes::<{ VPI_SYNC.len() }>(&mut image)? != *VPI_SYNC {
            return Err("checkpoint sync mismatch (expected sync=vpi)".into());
        }
        let key = read_bytes(&mut image)?;
        if key.starts_with(VPI_SYNC) {
            return Err("checkpoint sync mismatch (expected sync=sv)".into());
        }
        let host = section(&mut image, end)?;
        let bridge = section(&mut image, end)?;
        let wave = section(&mut image, end)?;
        let events = section(&mut image, end)?;
        let journal = section(&mut image, end)?;
        let branch = section(&mut image, end)?;
        if journal.is_empty()
            || end - branch.end != 64
            || branch.end - branch.start > 16 * 1024 * 1024
        {
            return Err("invalid checkpoint transcript".into());
        }
        let observe_sha256 = read_bytes(&mut image)?;
        let mut metadata = Vec::new();
        part(&mut image, branch)?.read_to_end(&mut metadata)?;
        let cut = super::branch::Cut::decode(&metadata)?;
        let mut bytes = vec![];
        part(&mut image, journal)?.read_to_end(&mut bytes)?;
        let wire = load_state(bytes, BufReader::new(part(&mut image, events.clone())?))?;
        // Old named-deck images used the unmodified seed and solver config.
        // Select their configuration before constructing the destination bridge.
        let named_islands = read_bytes::<1>(&mut part(&mut image, host.clone())?)?[0] & 4 != 0;
        Ok(Self {
            image,
            cut,
            observe_sha256,
            key,
            named_islands,
            host,
            bridge,
            wave,
            events,
            wire,
            temp,
        })
    }

    pub fn check_identity(&self, key: &str, observe: Option<&str>) -> RestoreResult<()> {
        if observe.is_some_and(|s| s.as_bytes() != self.observe_sha256) {
            return Err(RestoreError::Diverged(
                "checkpoint observe_sha256 mismatch".into(),
            ));
        }
        if self.key != key.as_bytes() {
            return Err(RestoreError::Diverged(
                "checkpoint format or configuration mismatch".into(),
            ));
        }
        Ok(())
    }

    pub fn install(
        &mut self,
        circuit: &mut Circuit,
        tick: u64,
        uniform: Option<(u64, SvTick)>,
        wave: &mut xwf2::Writer<File>,
        log: &mut EventLog,
    ) -> Result<bool> {
        // Only reached after verifying the last postponed DRIVE of the prefix.
        let bridge = BridgeCheckpoint::read_from(part(&mut self.image, self.bridge.clone())?)?;
        circuit.bridge.restore_checkpoint(&bridge)?;
        if circuit.bridge.solver().pinned_time() != PhysTime::at(SvTick(tick)) {
            return Err("checkpoint bridge time differs from transcript cut".into());
        }
        // ZAMSBRCKP1 stores generation after magic, routing hash and 64.64 time.
        let mut header = bridge
            .as_bytes()
            .strip_prefix(b"ZAMSBRCKP1")
            .and_then(|body| body.get(8 + 16..))
            .ok_or("invalid bridge checkpoint header")?;
        let (deliver, hash) = circuit.load_host(
            part(&mut self.image, self.host.clone())?,
            tick,
            word(&mut header)?,
            self.wire.last_drives(),
        )?;
        self.cut.validate(circuit, tick)?;
        let mut meters = self.cut.drift.as_slice();
        for m in &mut circuit.rnm.meters {
            m.restore(&mut meters)?;
        }
        if !meters.is_empty() {
            return Err("unexpected drift state".into());
        }
        let path = self.temp.0.join("prefix.xwf2");
        io::copy(
            &mut part(&mut self.image, self.wave.clone())?,
            &mut File::create(&path)?,
        )?;
        let mut reader = xwf2::Reader::open(File::open(path)?)?;
        if (circuit.recording && reader.labels() != circuit.schema())
            || reader.run_count() != 1
            || reader.labels().is_empty()
        {
            return Err("checkpoint wave schema mismatch".into());
        }
        let rows = reader.rows();
        if rows == 0
            || (uniform.is_none() && rows == 1 && tick != 0)
            || uniform.is_some_and(|(period, stop)| {
                let terminal_row = tick == stop.0 && !tick.is_multiple_of(period);
                rows - 1 != tick / period + u64::from(terminal_row)
            })
        {
            return Err("checkpoint wave prefix length differs from cut".into());
        }
        let mut previous = -1.;
        let mut start = 0;
        let mut row = vec![0.; reader.labels().len()];
        while start < reader.rows() {
            let end = reader.block_end(start);
            let columns = (0..row.len())
                .map(|i| reader.samples(i, start..end))
                .collect::<io::Result<Vec<_>>>()?;
            for i in 0..(end - start) as usize {
                for (value, col) in row.iter_mut().zip(&columns) {
                    *value = col[i];
                }
                let index = start + i as u64;
                let expected_tick = match uniform {
                    Some((period, _)) => Some(index.saturating_mul(period).min(tick)),
                    None if index == 0 => Some(0),
                    None if index + 1 == rows => Some(tick),
                    None => None,
                };
                if row[0] <= previous
                    || expected_tick.is_some_and(|t| row[0] != t as f64 * circuit.quantum.seconds())
                {
                    return Err("checkpoint wave time differs from recording grid".into());
                }
                previous = row[0];
                if circuit.recording {
                    wave.row(&row)?;
                }
            }
            start = end;
        }
        let mut events = part(&mut self.image, self.events.clone())?;
        let mut buf = [0; 8192];
        log.hash = FNV_OFFSET;
        loop {
            let n = events.read(&mut buf)?;
            if n == 0 {
                break;
            }
            log.out
                .as_mut()
                .ok_or("missing event log")?
                .write_all(&buf[..n])?;
            log.hash = fnv1a(log.hash, &buf[..n]);
        }
        if log.hash != hash {
            return Err("inconsistent checkpoint event prefix".into());
        }
        Ok(deliver)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn combined_prefixes_must_fit_with_journal_and_digest() {
        let wave = MAX_IMAGE_BYTES / 2;
        let events = MAX_IMAGE_BYTES - wave - 100 - 24 - 128 - 10;
        assert!(check_budget(100, wave, events, 10).is_ok());
        assert!(check_budget(100, wave, events, 11).is_err());
        assert!(check_budget(100, u64::MAX, events, 10).is_err());
    }

    #[test]
    fn oversized_save_fails_before_copying_either_recording() -> Result<()> {
        let dir = Scratch::new()?;
        let mut wave = xwf2::Writer::new(File::create(dir.0.join("live"))?, &["time_s".into()])?;
        wave.row(&[0.])?;
        let event_path = dir.0.join("events");
        let events = File::create(&event_path)?;
        // Both prefixes fit individually. The additional waveform exceeds the budget.
        events.set_len(MAX_IMAGE_BYTES - 3 * 8 - 128)?;
        let mut log = EventLog {
            pending: None,
            out: Some(io::BufWriter::new(events)),
            hash: FNV_OFFSET,
        };
        let save = Save {
            path: dir.0.join("checkpoint"),
            target: 0,
            wire: Wire::default(),
        };
        let stage = Scratch::in_dir(&dir.0)?;
        let out = File::create(stage.0.join("image"))?;
        let image = out.try_clone()?;
        let err = Staged {
            dir: stage,
            out,
            observe_sha256: "0".repeat(64),
        }
        .publish(
            &save,
            Recordings {
                wave: &mut wave,
                log: &mut log,
                wave_path: &dir.0.join("unavailable"),
                event_path: &event_path,
            },
        )
        .unwrap_err();
        assert!(err.to_string().contains("exceeds 1 GiB"), "{err}");
        assert_eq!(image.metadata()?.len(), 0);
        assert!(!save.path.exists());
        Ok(())
    }

    #[test]
    fn checkpoint_identity_binds_the_tick_period() -> Result<()> {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/cosim/sar.cir");
        let flags = BTreeMap::new();
        let deck = crate::deck::load_deck(&path, &flags)?;
        let config = deck.transient_config()?;
        let key = |tick_fs| identity(&deck, "{}", Mode::Event, false, &config, tick_fs, &flags);
        assert_ne!(key(1)?, key(1000)?);
        for (option, value) in [
            ("--digital-backend", "celox"),
            ("--digital-engine", "jit"),
            ("--digital-bin", "/other/runner"),
            ("--sv-backend", "xezim"),
            ("--sv-bin", "iverilog"),
            ("--veryl-runner", "custom"),
        ] {
            let overrides = BTreeMap::from([(option.into(), value.into())]);
            assert_eq!(
                key(1000)?,
                identity(&deck, "{}", Mode::Event, false, &config, 1000, &overrides)?
            );
        }
        Ok(())
    }

    #[test]
    fn checkpoint_logic_preserves_all_four_states_and_rejects_unknown_tags() -> Result<()> {
        for bit in [Logic::Low, Logic::High, Logic::X, Logic::Z] {
            let encoded = [digit(bit) as u8];
            assert_eq!(logic(&mut encoded.as_slice())?, bit);
            assert_eq!(Logic::from_value(&bit.value())?, bit);
        }
        for mut bytes in [&b""[..], b"2", b"?", b"\xff"] {
            assert!(logic(&mut bytes).is_err());
        }
        Ok(())
    }
}
