//! Preflight every destination before launching the peer. Keep staged files
//! private until the run, trace conversion and pulse checks all succeed.
use super::{checkpoint, Flags, HdlProject, Language, LoadedDeck, Tick};
use crate::{env_compat, wave::vcd, Result, Scratch};
use std::{
    collections::BTreeSet,
    fs::{self, File, Metadata},
    io::{BufWriter, ErrorKind, Read, Write},
    path::{Path, PathBuf},
};
use zams_cli::zwf;

#[derive(Clone, Copy)]
pub(super) enum Format {
    Wave,
    Events,
    Observe,
    Vcd,
    Fst,
}

impl Format {
    fn flag(self) -> &'static str {
        match self {
            Self::Wave => "--wave-out",
            Self::Events => "--event-log",
            Self::Observe => "--observe-out",
            Self::Vcd => "--vcd-out",
            Self::Fst => "--fst-out",
        }
    }

    fn matches(self, path: &Path) -> Result<bool> {
        let mut bytes = Vec::new();
        crate::source_text::open_input_file(path)?
            .take(96)
            .read_to_end(&mut bytes)?;
        Ok(match self {
            Self::Wave => bytes.starts_with(zwf::MAGIC),
            Self::Events => event_header(&bytes),
            Self::Observe => bytes.starts_with(b"#zams.observe/1\n"),
            Self::Vcd => matches!(
                bytes.split(u8::is_ascii_whitespace).next(),
                Some(b"$timescale" | b"$date" | b"$version" | b"$comment" | b"$scope" | b"$var")
            ),
            // FST_BL_HDR followed by its big-endian section length (including
            // the length word, excluding the tag).
            Self::Fst => {
                bytes.first() == Some(&0) && bytes.get(1..9) == Some(&329u64.to_be_bytes())
            }
        })
    }
}

fn event_header(bytes: &[u8]) -> bool {
    let bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes);
    let Ok(mut line) = std::str::from_utf8(bytes) else {
        return false;
    };
    if line.starts_with('#') {
        let Some((header, rest)) = line.split_once('\n') else {
            return false;
        };
        if !matches!(
            header.trim_end_matches('\r'),
            "#tick_fs=1" | "#tick_fs=10" | "#tick_fs=100" | "#tick_fs=1000"
        ) {
            return false;
        }
        line = rest;
    }
    let Some((time, rest)) = line.split_once('\t') else {
        return false;
    };
    let Some((direction, _)) = rest.split_once('\t') else {
        return false;
    };
    let tick = match time.split_once('.') {
        Some((tick, frac)) if frac.len() == 16 && frac.bytes().all(|c| c.is_ascii_hexdigit()) => {
            tick
        }
        Some(_) => return false,
        None => time,
    };
    matches!(direction, "host" | "a2d" | "d2a" | "a2d_real" | "d2a_real")
        && tick.bytes().all(|c| c.is_ascii_digit())
        && tick.parse::<u64>().is_ok()
}

// Resolve parent aliases without ever following the final component.
fn destination(name: &str) -> Result<PathBuf> {
    let path = Path::new(name);
    // Path::file_name strips trailing separators and '/.'. Never turn a
    // directory spelling into permission to overwrite a regular file.
    if matches!(
        name.rsplit(std::path::is_separator).next(),
        Some("" | "." | "..")
    ) {
        return Err("missing output filename".into());
    }
    let filename = path.file_name().ok_or("missing output filename")?;
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    Ok(zams_api::clean_canonicalize(parent)?.join(filename))
}

// Windows path equality is case-insensitive on ordinary volumes, including
// for new destinations that do not yet have a canonical filename.
#[cfg(windows)]
fn path_key(path: &Path) -> String {
    let name = path.to_string_lossy();
    zams_api::verbatim_drive(&name)
        .unwrap_or(&name)
        .to_lowercase()
}

#[cfg(not(windows))]
fn path_key(path: &Path) -> &Path {
    path
}

fn conflict(key: &str, path: &Path) -> String {
    format!("existing or conflicting {key} path {}", path.display())
}

fn metadata(path: &Path) -> Result<Option<Metadata>> {
    match path.symlink_metadata() {
        Ok(meta) => Ok(Some(meta)),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e.into()),
    }
}

// Checkpoint images are always create-only.
pub(super) fn new_output(key: &str, name: &str) -> Result<PathBuf> {
    let path = destination(name)?;
    if metadata(&path)?.is_some() {
        return Err(conflict(key, &path).into());
    }
    Ok(path)
}

fn protected(path: &Path, meta: &Metadata) -> bool {
    // drvfs may report every file as executable. Only replace a regular
    // file with the requested recording signature after checking all inputs.
    !meta.is_file()
        || path.ends_with("Veryl.toml")
        || matches!(
            path.extension()
                .and_then(|s| s.to_str())
                .unwrap_or_default()
                .to_ascii_lowercase()
                .as_str(),
            "hex"
                | "mem"
                | "rom"
                | "svh"
                | "vh"
                | "inc"
                | "f"
                | "veryl"
                | "ckpt"
                | "checkpoint"
                | "exe"
                | "bat"
                | "cmd"
        )
}

#[cfg(unix)]
fn same_file(a: &Metadata, b: &Metadata) -> bool {
    use std::os::unix::fs::MetadataExt;
    a.dev() == b.dev() && a.ino() == b.ino()
}

fn unchanged(before: &Metadata, now: &Metadata) -> Result<bool> {
    #[cfg(unix)]
    if !same_file(before, now) {
        return Ok(false);
    }
    Ok(before.len() == now.len() && before.modified()? == now.modified()?)
}

pub(super) struct Output {
    format: Format,
    path: PathBuf,
    prior: Option<Metadata>,
    stage: Scratch,
}

impl Output {
    pub(super) fn new(format: Format, name: &str, no_clobber: bool) -> Result<Self> {
        let path = destination(name)?;
        let prior = metadata(&path)?;
        if let Some(meta) = &prior {
            if no_clobber {
                return Err(format!("--no-clobber: {}", conflict(format.flag(), &path)).into());
            }
            if protected(&path, meta) || !format.matches(&path)? {
                return Err(conflict(format.flag(), &path).into());
            }
        }
        let stage = Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        Ok(Self {
            format,
            path,
            prior,
            stage,
        })
    }

    pub(super) fn file(&self) -> PathBuf {
        self.stage.0.join("recording")
    }

    fn conflicts_with_input(&self, input: &Path) -> bool {
        #[cfg(unix)]
        if let Some(prior) = &self.prior {
            use std::os::unix::fs::MetadataExt;
            if prior.nlink() > 1 && input.metadata().is_ok_and(|meta| same_file(prior, &meta)) {
                return true;
            }
        }
        path_key(input) == path_key(&self.path)
    }

    fn recheck(&self) -> Result<()> {
        let valid = match (&self.prior, metadata(&self.path)?) {
            (None, None) => true,
            (Some(before), Some(now)) => {
                !protected(&self.path, &now)
                    && unchanged(before, &now)?
                    && self.format.matches(&self.path)?
            }
            _ => false,
        };
        if !valid {
            return Err(conflict(self.format.flag(), &self.path).into());
        }
        Ok(())
    }

    fn publish(&self) -> Result<()> {
        if self.prior.is_some() {
            self.recheck()?;
            fs::rename(self.file(), &self.path)?;
        } else {
            // Never replace a file first created while the simulation ran.
            super::publish::create_no_clobber(&self.file(), &self.path)?;
        }
        Ok(())
    }

    pub(super) fn publish_after_wave(&self, wave: &Path) -> Result<()> {
        self.publish().map_err(|e| {
            format!(
                "wave published to {}, publishing {}: {e}",
                wave.display(),
                self.path.display()
            )
            .into()
        })
    }
}

pub(super) struct Recordings {
    wave: Output,
    events: Output,
    observe: Option<Output>,
    vcd: Option<Output>,
    fst: Option<Output>,
    min_pulse: Option<String>,
}

impl Recordings {
    pub(super) fn new(
        flags: &Flags,
        save: Option<&checkpoint::Save>,
        quantum: Tick,
        include_dirs: &[PathBuf],
    ) -> Result<Self> {
        let min_pulse = flags.get("--min-pulse-ps").cloned();
        if let Some(width) = &min_pulse {
            vcd::pulse_limit(width, quantum)?;
        }
        if flags.get("--fst-out").is_some_and(|p| p == "-") {
            return Err("--fst-out requires a file destination".into());
        }
        let create = |format: Format, name: &str| {
            Output::new(format, name, flags.contains_key("--no-clobber"))
                .map_err(crate::outcome::output)
        };
        let optional = |format: Format| {
            flags
                .get(format.flag())
                .map(|p| create(format, p))
                .transpose()
        };
        let files = Self {
            wave: create(
                Format::Wave,
                flags.get("--wave-out").map_or("cosim.zwf", String::as_str),
            )?,
            events: create(
                Format::Events,
                flags
                    .get("--event-log")
                    .map_or("cosim.events", String::as_str),
            )?,
            observe: optional(Format::Observe)?,
            vcd: optional(Format::Vcd)?,
            fst: optional(Format::Fst)?,
            min_pulse,
        };
        let mut paths = BTreeSet::new();
        if let Some(save) = save {
            paths.insert(path_key(&save.path));
        }
        for file in files.outputs() {
            if !paths.insert(path_key(&file.path)) {
                return Err(conflict(file.format.flag(), &file.path).into());
            }
        }
        if files.outputs().any(|f| f.prior.is_some()) {
            let mut inputs = digital_inputs(flags, include_dirs, None)?;
            if let Some(path) = flags.get("--branch-stim") {
                inputs.insert(zams_api::clean_canonicalize(Path::new(path))?);
            }
            files.check_inputs(&inputs)?;
        }
        Ok(files)
    }

    fn check_inputs(&self, inputs: &BTreeSet<PathBuf>) -> Result<()> {
        for file in self.outputs() {
            if inputs.iter().any(|path| file.conflicts_with_input(path)) {
                return Err(conflict(file.format.flag(), &file.path).into());
            }
        }
        Ok(())
    }

    pub(super) fn check_decks(&self, decks: &[(String, LoadedDeck)]) -> Result<()> {
        for (_, deck) in decks {
            self.check_inputs(&deck.inputs)?;
        }
        Ok(())
    }

    fn outputs(&self) -> impl Iterator<Item = &Output> {
        [&self.wave, &self.events]
            .into_iter()
            .chain(&self.observe)
            .chain(&self.vcd)
            .chain(&self.fst)
    }

    pub(super) fn wave(&self) -> PathBuf {
        self.wave.file()
    }

    pub(super) fn observe(&self) -> Option<PathBuf> {
        self.observe.as_ref().map(Output::file)
    }
    pub(super) fn events(&self) -> PathBuf {
        self.events.file()
    }

    fn stage_traces(&self, complete: bool) -> Result<()> {
        if self.vcd.is_none() && self.fst.is_none() && self.min_pulse.is_none() {
            return Ok(());
        }
        let writer = |output: &Output| File::create(output.file()).map(BufWriter::new);
        let mut vcd = self.vcd.as_ref().map(writer).transpose()?;
        let fst = self.fst.as_ref().map(writer).transpose()?;
        let mut recording = zwf::Reader::open(File::open(&self.wave.path)?)?;
        let cols: Vec<_> = (0..recording.labels().len()).collect();
        vcd::export(
            vcd::Outputs {
                vcd: vcd.as_mut().map(|w| w as &mut dyn Write),
                fst,
                complete,
            },
            &mut recording,
            &cols,
            &self.events.path,
            self.min_pulse.as_deref(),
            (None, None),
        )
    }

    pub(super) fn publish(self) -> Result<()> {
        self.publish_prefix(true)
    }
    pub(super) fn publish_prefix(self, complete: bool) -> Result<()> {
        self.publish_files(complete).map_err(crate::outcome::output)
    }
    fn publish_files(self, complete: bool) -> Result<()> {
        for file in self.outputs() {
            file.recheck()?;
        }
        self.wave.publish()?;
        crate::outcome::artifact(&self.wave.path, &self.wave.path, complete)?;
        self.events.publish_after_wave(&self.wave.path)?;
        crate::outcome::artifact(&self.events.path, &self.events.path, complete)?;
        self.stage_traces(complete)?;
        for file in self.outputs().skip(2) {
            file.publish_after_wave(&self.wave.path)?;
            crate::outcome::artifact(&file.path, &file.path, complete)?;
        }
        Ok(())
    }
}

// Opaque peers can read additional files at runtime. Protect explicit paths,
// nested filelist sources and literal include and memory-file references even
// when a file happens to start with recording magic.
pub(super) fn digital_inputs(
    flags: &Flags,
    include_dirs: &[PathBuf],
    manifest: Option<&Path>,
) -> Result<BTreeSet<PathBuf>> {
    source_inputs(flags, include_dirs, manifest, true)
}

pub(super) fn source_inputs(
    flags: &Flags,
    include_dirs: &[PathBuf],
    manifest: Option<&Path>,
    protect_outputs: bool,
) -> Result<BTreeSet<PathBuf>> {
    let mut inputs = BTreeSet::new();
    if let Some(manifest) = manifest {
        inputs.extend(zams_vams::VerylProject::source_files(manifest)?);
        inputs.insert(zams_api::clean_canonicalize(manifest)?);
    }
    if protect_outputs {
        for key in [
            "--netlist",
            "-f",
            "--connect",
            "--config",
            "--restart",
            "--veryl",
            "--digital-bin",
            "--parasitics",
            "--dspf",
        ] {
            if let Some(path) = flags
                .get(key)
                .and_then(|p| zams_api::clean_canonicalize(Path::new(p)).ok())
            {
                inputs.insert(path);
            }
        }
        {
            if let Some(path) = env_compat::DIGITAL_BIN
                .get()
                .and_then(|p| zams_api::clean_canonicalize(Path::new(&p)).ok())
            {
                inputs.insert(path);
            }
        }
    }
    let project = HdlProject::read(flags, include_dirs)?;
    inputs.extend(project.filelists.iter().cloned());
    for unit in project.units.iter().filter(|u| u.language != Language::Sv) {
        inputs.insert(zams_api::clean_canonicalize(&unit.path)?);
    }
    let mut sources = project.paths(Language::Sv);
    let mut dirs = project.includes;
    if protect_outputs {
        dirs.push(PathBuf::from("."));
    }
    dirs.extend(
        sources
            .iter()
            .filter_map(|p| p.parent().map(Path::to_owned)),
    );

    let mut seen = BTreeSet::new();
    while let Some(path) = sources.pop() {
        let path = zams_api::clean_canonicalize(&path)?;
        if !seen.insert(path.clone()) {
            continue;
        }
        inputs.insert(path.clone());
        let bytes = super::read_sv_bytes(&path)?;
        let src = String::from_utf8_lossy(&bytes);
        for (prefix, name) in src.split('"').zip(src.split('"').skip(1)) {
            let prefix = prefix.trim_end();
            let include = prefix.ends_with("`include");
            if !include
                && !prefix.strip_suffix('(').is_some_and(|s| {
                    let s = s.trim_end();
                    s.ends_with("$readmemh")
                        || s.ends_with("$readmemb")
                        || (protect_outputs && s.ends_with("$fopen"))
                })
            {
                continue;
            }
            for dir in path
                .parent()
                .into_iter()
                .chain(dirs.iter().map(PathBuf::as_path))
            {
                if let Ok(file) = zams_api::clean_canonicalize(&dir.join(name)) {
                    if include && file.is_file() {
                        sources.push(file.clone());
                    }
                    inputs.insert(file);
                }
            }
        }
    }
    Ok(inputs)
}
