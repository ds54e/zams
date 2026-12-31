//! A single decoding boundary for snapshots and bounded input readers.
use std::{
    fs::{self, File},
    io::{self, BufRead, BufReader, Read},
    path::{Path, PathBuf},
};

/// Largest hand-written plan, map, spec or config accepted.
pub const MAX_CONFIG_BYTES: u64 = 64 * 1024 * 1024;
/// Largest generated table, lock or dump read into memory at once.
pub const MAX_DATA_BYTES: u64 = 256 * 1024 * 1024;
/// Post-layout decks and their includes can exceed the generated data limit.
pub const MAX_SOURCE_BYTES: u64 = 1024 * 1024 * 1024;

// Opening a device can have side effects. Check the path first, then the
// handle in case the path changed. A FIFO swapped in between the checks
// must reach the second check without waiting for a writer.
fn open_checked(path: &Path, check_size: impl Fn(u64) -> io::Result<()>) -> io::Result<File> {
    let check = |meta: fs::Metadata| {
        if !meta.is_file() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected a regular file",
            ));
        }
        check_size(meta.len())
    };
    // O_NONBLOCK can request a write lease break and return WouldBlock
    // before the holder releases it. Allow about a second for handoff.
    // Recheck the path and keep O_NONBLOCK on every attempt in case a
    // named pipe replaced the original file during the wait.
    let mut delay_ms = 1;
    let file = loop {
        check(fs::metadata(path)?)?;
        match open_nonblocking(path) {
            Err(e) if e.kind() == io::ErrorKind::WouldBlock && delay_ms <= 512 => {
                std::thread::sleep(std::time::Duration::from_millis(delay_ms));
                delay_ms *= 2;
            }
            result => break result?,
        }
    };
    check(file.metadata()?)?;
    Ok(file)
}

/// Open a regular file, following symlinks, with no limit on its size.
pub(crate) fn open_regular_file(path: &Path) -> io::Result<File> {
    open_checked(path, |_| Ok(()))
}

/// Open a regular input for streaming, including the path in any error.
pub fn open_input_file(path: &Path) -> io::Result<File> {
    open_regular_file(path)
        .map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))
}

/// Read a large UTF-8 input without a size limit. The caller adds the path.
pub fn read_regular_string(path: &Path) -> io::Result<String> {
    let text = io::read_to_string(open_regular_file(path)?)?;
    check_text(text.as_bytes())?;
    Ok(text)
}

// Keep the regular-file checks and the caller's existing size limit.
// Configuration, generated artifacts and cache receipts stay strict UTF-8.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum SourceKind {
    Deck,
    Dspf,
    Vector,
    VerilogA,
}

impl SourceKind {
    pub(crate) fn read_input(self, path: &Path) -> io::Result<String> {
        self.read(path).map_err(|e| input_error(path, e))
    }

    pub(crate) fn read(self, path: &Path) -> io::Result<String> {
        let bytes = match self {
            Self::Vector => read_bounded_regular_file(path, MAX_DATA_BYTES)?,
            Self::VerilogA => read_bounded_regular_file(path, MAX_CONFIG_BYTES)?,
            Self::Deck | Self::Dspf => {
                let mut bytes = Vec::new();
                open_regular_file(path)?.read_to_end(&mut bytes)?;
                bytes
            }
        };
        check_snapshot(&bytes, self == Self::Deck, self)?;
        Ok(SourceText::decode(bytes))
    }
}

// A binary prefix or trailer can otherwise disappear in a title or comment.
fn check_text(bytes: &[u8]) -> io::Result<()> {
    if let Some(&byte) = bytes.iter().find(|b| matches!(b, 0..=8 | 14..=31 | 127)) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "unexpected character {:?} (binary control character in text input)",
                char::from(byte)
            ),
        ));
    }
    Ok(())
}

/// Read a regular file of at most `max_bytes`, following symlinks.
///
/// Fails with [`io::ErrorKind::InvalidInput`] for anything but a regular file
/// and [`io::ErrorKind::FileTooLarge`] above the limit. Errors omit the path.
pub fn read_bounded_regular_file(path: &Path, max_bytes: u64) -> io::Result<Vec<u8>> {
    let check_size = |len| {
        if len > max_bytes {
            return Err(io::Error::new(
                io::ErrorKind::FileTooLarge,
                format!("file exceeds {max_bytes} bytes"),
            ));
        }
        Ok(())
    };
    let file = open_checked(path, check_size)?;
    // One extra byte detects growth, and files such as /proc report no length.
    let mut bytes = Vec::new();
    file.take(max_bytes.saturating_add(1))
        .read_to_end(&mut bytes)?;
    check_size(bytes.len() as u64)?;
    Ok(bytes)
}

/// Open for reading without waiting for the writer of a named pipe.
///
/// The flag has no effect on reads from regular files.
fn open_nonblocking(path: &Path) -> io::Result<File> {
    let mut options = File::options();
    options.read(true);
    #[cfg(unix)]
    {
        use std::env::consts::{ARCH, OS};
        use std::os::unix::fs::OpenOptionsExt;
        // O_NONBLOCK differs across Unix ABIs and std does not export it.
        let nonblock = match (OS, ARCH) {
            ("linux", "mips" | "mips64" | "mips32r6" | "mips64r6") => 0x80,
            ("linux", "sparc" | "sparc64") => 0x4000,
            ("linux" | "android", _) => 0x800,
            ("solaris" | "illumos", _) => 0x80,
            ("freebsd" | "openbsd" | "netbsd" | "dragonfly", _) => 4,
            _ if cfg!(target_vendor = "apple") => 4,
            // A guessed value could set another flag. Open normally instead.
            _ => 0,
        };
        options.custom_flags(nonblock);
    }
    options.open(path)
}

/// [`read_bounded_regular_file`] for UTF-8 text, for callers that add the path.
pub fn read_bounded_regular_string(path: &Path, max_bytes: u64) -> io::Result<String> {
    let bytes = read_bounded_regular_file(path, max_bytes)?;
    // Locate rejected control bytes without splitting valid inputs into lines.
    check_text(&bytes).or_else(|_| check_records(&bytes, false, SourceKind::Deck))?;
    String::from_utf8(bytes).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "stream did not contain valid UTF-8",
        )
    })
}

/// [`read_bounded_regular_string`] with the path in the error, kind unchanged.
pub fn read_input_text(path: &Path, max_bytes: u64) -> io::Result<String> {
    read_bounded_regular_string(path, max_bytes).map_err(|e| input_error(path, e))
}

fn input_error(path: &Path, e: io::Error) -> io::Error {
    let path = path.display();
    let message = match e
        .get_ref()
        .and_then(|cause| cause.downcast_ref::<InvalidSourceLine>())
    {
        Some(bad) => format!("{path}:{}: {}", bad.line, bad.error),
        None => format!("{path}: {e}"),
    };
    io::Error::new(e.kind(), message)
}

/// Reject a generated file of `len` bytes that [`MAX_DATA_BYTES`] readers
/// would refuse. Call this before writing, so no output becomes unreadable.
pub fn check_data_size(name: &str, len: usize) -> io::Result<()> {
    if len as u64 > MAX_DATA_BYTES {
        return Err(io::Error::new(
            io::ErrorKind::FileTooLarge,
            format!("{name}: serialized size {len} exceeds {MAX_DATA_BYTES} bytes"),
        ));
    }
    Ok(())
}

/// Resolve an input that another process may replace at any time.
///
/// Windows canonicalization opens the file, then asks for the path of that
/// handle (`GetFinalPathNameByHandle`). A POSIX-style rename over the file, or
/// an unlink, succeeds despite the open handle. NTFS then parks the old file
/// under `\\?\C:\$Extend\$Deleted\<file id>` until its last handle closes, and
/// reports that name if the replacement lands between the two calls. It is not
/// the input's path, and usually no longer exists by the time we open it.
///
/// Resolve the original name again to find the replacement. A campaign then
/// maps it to its recorded input, and the hash check before each append
/// reports the edit. Never cache the result here: a retargeted symlink must
/// still show up as a changed dependency. A real deletion remains an error.
pub fn canonicalize_input(path: &Path) -> io::Result<PathBuf> {
    if cfg!(windows) {
        resolve_live(path, crate::clean_canonicalize)
    } else {
        crate::clean_canonicalize(path)
    }
}

/// Keep the directory of a linked entry file for relative references.
/// Use the canonical target for snapshots and include cycle detection.
pub fn input_paths(path: &Path) -> io::Result<(PathBuf, PathBuf)> {
    let target = canonicalize_input(path)?;
    let origin = if let Some(name) = path.file_name().filter(|_| path.is_symlink()) {
        canonicalize_input(&path.with_file_name("."))?.join(name)
    } else {
        target.clone()
    };
    Ok((origin, target))
}

fn resolve_live(
    path: &Path,
    mut resolve: impl FnMut(&Path) -> io::Result<PathBuf>,
) -> io::Result<PathBuf> {
    // Each retry needs another replacement in the same narrow window.
    for _ in 0..16 {
        let target = resolve(path)?;
        if !ntfs_deleted(&target) {
            return Ok(target);
        }
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
    Err(io::Error::new(
        io::ErrorKind::NotFound,
        "file was repeatedly replaced while resolving its path",
    ))
}

// The volume can be mounted on a drive, a directory or only by GUID.
fn ntfs_deleted(path: &Path) -> bool {
    let path = path.to_string_lossy();
    let mut names = path.split('\\').skip_while(|s| *s != "$Extend");
    names.next().is_some() && names.next() == Some("$Deleted")
}

pub struct SourceText<R = BufReader<File>> {
    reader: R,
    first: bool,
    block: Option<usize>,
}

/// Snapshot validation can fail before the parser has any source locations.
#[derive(Debug)]
pub struct InvalidSourceLine {
    pub line: usize,
    pub error: io::Error,
}

impl std::fmt::Display for InvalidSourceLine {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "line {}: {}", self.line, self.error)
    }
}

impl std::error::Error for InvalidSourceLine {}

fn check_snapshot(bytes: &[u8], first: bool, kind: SourceKind) -> io::Result<()> {
    if check_text(bytes).is_ok() && std::str::from_utf8(bytes).is_ok() {
        return Ok(());
    }
    check_records(bytes, first, kind)
}

fn check_records(bytes: &[u8], first: bool, kind: SourceKind) -> io::Result<()> {
    // Locate legacy bytes and errors in the original snapshot. Match the
    // stream reader's CR, LF and CRLF boundaries without copying records.
    let mut line = 0;
    let mut after_cr = false;
    let mut block = None;
    for record in bytes.split_inclusive(|b| matches!(b, b'\r' | b'\n')) {
        let crlf = after_cr && record == b"\n";
        after_cr = record.ends_with(b"\r");
        if crlf {
            continue;
        }
        line += 1;
        check_record(record, first && line == 1, kind, &mut block)
            .map_err(|error| io::Error::new(error.kind(), InvalidSourceLine { line, error }))?;
    }
    Ok(())
}

// Legacy decks, PWL, Touchstone and PEX files can contain printable Latin-1
// in titles and comments, even after a UTF-8 signature. Don't reinterpret
// malformed device cards or binary signatures as Latin-1 identifiers.
fn check_record(
    bytes: &[u8],
    first: bool,
    kind: SourceKind,
    block: &mut Option<usize>,
) -> io::Result<()> {
    let line = bytes
        .strip_prefix(b"\xef\xbb\xbf")
        .unwrap_or(bytes)
        .trim_ascii_start();
    if let Err(error) = check_text(bytes) {
        // A rejected record never reaches the card parser. Keep a short
        // directive name without copying arbitrary binary data into errors.
        let word = line
            .split(u8::is_ascii_whitespace)
            .next()
            .unwrap_or_default();
        if let [b'.', name @ ..] = word {
            if name.len() <= 32 && name.iter().all(u8::is_ascii_alphabetic) {
                let directive = String::from_utf8_lossy(word);
                return Err(io::Error::new(
                    error.kind(),
                    format!("{directive}: {error}"),
                ));
            }
        }
        return Err(error);
    }
    let c_comments = kind == SourceKind::VerilogA
        || (kind == SourceKind::Deck
            && (block.is_some()
                || (!line.starts_with(b"*")
                    && line.contains(&b'/')
                    && line.windows(2).any(|p| p == b"/*"))));
    let error = match std::str::from_utf8(line) {
        Ok(text) => {
            if c_comments {
                let _ = zams_solve::SpiceTemplate::spectre_line(text, block, 1);
            }
            return Ok(());
        }
        Err(e) => e,
    };
    let prefix = &line[..error.valid_up_to()];
    let comment = match kind {
        SourceKind::Vector => prefix.starts_with(b"*") || prefix.contains(&b';'),
        SourceKind::Dspf => prefix.starts_with(b"*") && !prefix.starts_with(b"*|"),
        SourceKind::Deck if !c_comments => {
            prefix.starts_with(b"*")
                || prefix
                    .split(u8::is_ascii_whitespace)
                    .any(|word| matches!(word, [b'!' | b'#' | b';' | b'$', ..] | [b'/', b'/', ..]))
        }
        SourceKind::VerilogA | SourceKind::Deck => {
            // NUL cannot occur in a checked record. Mark every undecodable run
            // and require the quote-aware comment lexer to remove all of them,
            // including on a line that resumes code after a block comment.
            let mut marked = String::new();
            for chunk in line.utf8_chunks() {
                marked.push_str(chunk.valid());
                if !chunk.invalid().is_empty() {
                    marked.push('\0');
                }
            }
            !zams_solve::SpiceTemplate::spectre_line(&marked, block, 1).contains('\0')
        }
    };
    let title = first && prefix.first().is_some_and(u8::is_ascii_alphabetic);
    // A single incomplete UTF-8 sequence can span several Latin-1 bytes.
    if !(title || comment)
        || line
            .utf8_chunks()
            .any(|chunk| chunk.invalid().iter().any(|&b| b < 0xa0))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "stream did not contain valid UTF-8",
        ));
    }
    Ok(())
}

impl SourceText {
    pub fn load(path: &Path) -> io::Result<Self> {
        let mut reader = BufReader::new(open_input_file(path)?);
        if matches!(reader.fill_buf()?, [0xff, 0xfe, ..] | [0xfe, 0xff, ..]) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{}: UTF-16 input is unsupported, convert to UTF-8",
                    path.display()
                ),
            ));
        }
        Ok(Self {
            reader,
            first: true,
            block: None,
        })
    }

    /// An include starts with a card, so the legacy title exception does
    /// not apply to its first line. Return the original bytes for hashing.
    pub fn include_bytes(path: &Path) -> io::Result<Vec<u8>> {
        let mut source = Self::load(path)?;
        source.first = false;
        source.bytes().map_err(|e| input_error(path, e))
    }

    // Hash the original bytes, including the signature and line endings.
    // Only whole-file snapshots need a size cap. PEX can still stream.
    pub fn bytes(self) -> io::Result<Vec<u8>> {
        self.bytes_limited(MAX_SOURCE_BYTES)
    }
    pub fn bytes_limited(mut self, limit: u64) -> io::Result<Vec<u8>> {
        let too_large = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("input exceeds {limit} bytes"),
            )
        };
        if self.reader.get_ref().metadata()?.len() > limit {
            return Err(too_large());
        }
        // Also bound streams and files that grow after the metadata check.
        let mut bytes = Vec::new();
        self.reader.by_ref().take(limit).read_to_end(&mut bytes)?;
        if !self.reader.fill_buf()?.is_empty() {
            return Err(too_large());
        }
        check_snapshot(&bytes, self.first, SourceKind::Deck)?;
        Ok(bytes)
    }

    pub fn text(self) -> io::Result<String> {
        self.bytes().map(Self::decode)
    }
    /// Decode a snapshot after validating and hashing the original bytes.
    pub fn decode(mut bytes: Vec<u8>) -> String {
        // str::lines already handles CRLF. Replace only standalone CR,
        // preserving byte offsets without slicing a UTF-8 string.
        if bytes.contains(&b'\r') {
            for i in 0..bytes.len() {
                if bytes[i] == b'\r' && bytes.get(i + 1) != Some(&b'\n') {
                    bytes[i] = b'\n';
                }
            }
        }
        Self::decode_record(bytes, true).0
    }

    fn decode_record(mut bytes: Vec<u8>, first: bool) -> (String, usize) {
        if first && bytes.starts_with(b"\xef\xbb\xbf") {
            bytes.drain(..3);
        }
        let mut utf8 = bytes.len();
        let text = String::from_utf8(bytes).unwrap_or_else(|e| {
            utf8 = e.utf8_error().valid_up_to();
            // A legacy symbol in a comment must not corrupt UTF-8 names
            // elsewhere in the snapshot or change their source locations.
            let mut text = String::with_capacity(e.as_bytes().len());
            for chunk in e.as_bytes().utf8_chunks() {
                text.push_str(chunk.valid());
                text.extend(chunk.invalid().iter().copied().map(char::from));
            }
            text
        });
        (text, utf8)
    }

    pub fn from_bytes(bytes: &[u8]) -> SourceText<&[u8]> {
        SourceText {
            reader: bytes,
            first: true,
            block: None,
        }
    }
}

impl<R: BufRead> SourceText<R> {
    /// Read one physical line. The limit and returned length include the
    /// original terminator and any leading signature, even across buffers.
    pub fn read_line(&mut self, line: &mut String, limit: u64) -> io::Result<usize> {
        self.read_line_with_utf8_prefix(line, limit)
            .map(|(len, _)| len)
    }

    /// Also return the length of the valid UTF-8 prefix after BOM removal.
    /// A dialect can then apply its own comment syntax to legacy bytes.
    pub fn read_line_with_utf8_prefix(
        &mut self,
        line: &mut String,
        limit: u64,
    ) -> io::Result<(usize, usize)> {
        // Reuse the caller's allocation, including for multi-million-line PEX.
        let mut bytes = std::mem::take(line).into_bytes();
        bytes.clear();
        let limit = limit.min(MAX_DATA_BYTES) as usize;
        let too_long = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("input line exceeds {limit} bytes"),
            )
        };
        loop {
            let buf = self.reader.fill_buf()?;
            if buf.is_empty() {
                break;
            }
            let remaining = limit - bytes.len();
            let chunk = &buf[..buf.len().min(remaining + 1)];
            let end = chunk.iter().position(|b| matches!(b, b'\r' | b'\n'));
            let n = end.map_or(chunk.len(), |i| i + 1);
            if n > remaining {
                return Err(too_long());
            }
            bytes.extend_from_slice(&chunk[..n]);
            self.reader.consume(n);
            if end.is_some() {
                break;
            }
        }
        if bytes.last() == Some(&b'\r') {
            if self.reader.fill_buf()?.first() == Some(&b'\n') {
                if bytes.len() == limit {
                    return Err(too_long());
                }
                self.reader.consume(1);
            } else {
                bytes.pop();
            }
            bytes.push(b'\n');
        }
        let len = bytes.len();
        check_record(&bytes, self.first, SourceKind::Deck, &mut self.block)?;
        let (text, utf8) = SourceText::decode_record(bytes, self.first);
        *line = text;
        self.first = false;
        Ok((len, utf8))
    }
}

#[cfg(all(test, target_os = "linux"))]
#[path = "../tests/support/write_lease.rs"]
mod write_lease;

#[cfg(test)]
mod tests {
    use super::*;

    const DELETED: &str = r"\\?\C:\$Extend\$Deleted\00100000000C25F67174FC46";

    #[test]
    fn input_replaced_during_resolution_resolves_to_the_live_path() {
        let live = r"\\?\C:\work\load.s1p";
        let mut answers = [DELETED, DELETED, live].into_iter();
        let path = resolve_live(Path::new("load.s1p"), |p| {
            assert_eq!(p, Path::new("load.s1p"));
            Ok(answers.next().unwrap().into())
        });
        assert_eq!(path.unwrap(), Path::new(live));
        assert!(answers.next().is_none());
    }

    #[test]
    fn deleted_input_stays_an_error() {
        // The name is gone on the second lookup.
        let mut calls = 0;
        let gone = resolve_live(Path::new("load.s1p"), |_| {
            calls += 1;
            if calls == 1 {
                Ok(DELETED.into())
            } else {
                Err(io::ErrorKind::NotFound.into())
            }
        });
        assert_eq!(gone.unwrap_err().kind(), io::ErrorKind::NotFound);
        assert_eq!(calls, 2);
        // Never return the parking path, even if every attempt loses the race.
        let error = resolve_live(Path::new("load.s1p"), |_| Ok(DELETED.into()));
        assert_eq!(error.unwrap_err().kind(), io::ErrorKind::NotFound);
    }

    #[test]
    fn only_the_ntfs_deleted_directory_is_transient() {
        assert!(ntfs_deleted(Path::new(DELETED)));
        assert!(ntfs_deleted(Path::new(r"\\?\C:\mnt\$Extend\$Deleted\01")));
        for path in [
            r"\\?\C:\work\load.s1p",
            r"\\?\C:\$Extend\load.s1p",
            r"\\?\C:\$Deleted\load.s1p",
            "/work/load.s1p",
        ] {
            assert!(!ntfs_deleted(Path::new(path)), "{path}");
        }
    }

    fn scratch(name: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("zams-source-text-{name}-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        dir
    }

    #[test]
    fn spectre_legacy_block_comments_stop_at_code_in_snapshots_and_streams() -> io::Result<()> {
        let data = b"simulator lang=spectre\r\n/* 25 \xb0C */\n/* note\r\n\xb5m */ r (a 0) resistor r=1k\n";
        check_snapshot(data, true, SourceKind::Deck)?;
        let mut source = SourceText::from_bytes(data);
        let mut line = String::new();
        for _ in 0..4 {
            source.read_line(&mut line, 256)?;
        }
        assert_eq!(line, "µm */ r (a 0) resistor r=1k\n");
        for bad in [
            b"/* \xb0 */ r (a\xb0 0) resistor r=1k".as_slice(),
            b"include \"/* \xb0 */\"",
            b"/* \x90 */",
            b"/* \0 */",
        ] {
            assert!(check_snapshot(bad, false, SourceKind::Deck).is_err());
        }
        Ok(())
    }

    #[test]
    fn latin1_comments_do_not_relax_vec_dspf_or_verilog_data() {
        for (kind, good, bad) in [
            (
                SourceKind::Vector,
                &b"0 1;25 \xb0C"[..],
                &b"vname a\xb0"[..],
            ),
            (SourceKind::Dspf, b"* 25 \xb0C", b"*|NET a\xb0 0"),
            (SourceKind::VerilogA, b"// 25 \xb0C", b"module a\xb0;"),
        ] {
            check_snapshot(good, false, kind).unwrap();
            assert!(check_snapshot(bad, false, kind).is_err());
        }
    }

    #[test]
    fn source_text_streams_regular_files_above_the_data_limit() {
        let dir = scratch("stream");
        let path = dir.join("large.spef");
        fs::write(&path, "*SPEF\n").unwrap();
        File::options()
            .write(true)
            .open(&path)
            .unwrap()
            .set_len(MAX_DATA_BYTES + 1)
            .unwrap();
        let mut reader = SourceText::load(&path).unwrap();
        let mut line = String::new();
        reader.read_line(&mut line, 80).unwrap();
        assert_eq!(line, "*SPEF\n");
        drop(reader);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn bounded_read_enforces_the_exact_limit_and_file_type() {
        let dir = scratch("limit");
        let path = dir.join("plan.json");
        fs::write(&path, "abcd").unwrap();
        assert_eq!(read_bounded_regular_file(&path, 4).unwrap(), b"abcd");
        assert_eq!(read_bounded_regular_file(&path, u64::MAX).unwrap(), b"abcd");
        let error = read_bounded_regular_file(&path, 3).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::FileTooLarge);
        assert_eq!(error.to_string(), "file exceeds 3 bytes");
        let error = read_bounded_regular_file(&dir, 4).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        let missing = dir.join("missing.json");
        let error = read_input_text(&missing, 4).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::NotFound);
        assert!(error.to_string().contains("missing.json: "), "{error}");
        fs::write(&path, b"\xff").unwrap();
        let error = read_bounded_regular_string(&path, 4).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn generated_size_guard_matches_the_reader_limit() {
        let limit = MAX_DATA_BYTES as usize;
        assert_eq!(limit, 256 * 1024 * 1024);
        for len in [0, limit] {
            check_data_size("study.lock.json", len).unwrap();
        }
        for len in [limit + 1, usize::MAX] {
            let error = check_data_size("study.lock.json", len).unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::FileTooLarge);
            let text = error.to_string();
            assert!(text.starts_with("study.lock.json: "), "{text}");
            assert!(text.contains("exceeds 268435456 bytes"), "{text}");
        }
    }

    // These files report a zero length, so only the bounded read can stop them.
    #[cfg(target_os = "linux")]
    #[test]
    fn bounded_read_does_not_trust_the_reported_length() {
        let path = Path::new("/proc/self/status");
        assert_eq!(fs::metadata(path).unwrap().len(), 0);
        let error = read_bounded_regular_file(path, 8).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::FileTooLarge);
    }

    #[cfg(unix)]
    #[test]
    fn bounded_read_follows_links_to_files_but_not_to_devices() {
        use std::os::unix::fs::symlink;
        let dir = scratch("links");
        fs::write(dir.join("plan.json"), "{}").unwrap();
        symlink("plan.json", dir.join("file")).unwrap();
        symlink("/dev/zero", dir.join("device")).unwrap();
        assert_eq!(read_input_text(&dir.join("file"), 2).unwrap(), "{}");
        let error = read_input_text(&dir.join("device"), 2).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        fs::remove_dir_all(dir).unwrap();
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn regular_file_open_retries_until_the_writer_releases_its_lease() {
        let dir = scratch("lease");
        let path = dir.join("plan.json");
        fs::write(&path, "{}").unwrap();
        let result = write_lease::with_lease(&path, None, || read_input_text(&path, 2));
        assert_eq!(result.unwrap(), "{}");
        fs::remove_dir_all(dir).unwrap();
    }

    // Calls the open directly, as if the pipe replaced a file after the first
    // type check. A blocking open would hang, so wait for it on a thread.
    #[cfg(any(target_os = "linux", target_vendor = "apple"))]
    #[test]
    fn pipe_swapped_in_before_open_does_not_block() {
        let dir = scratch("fifo");
        let pipe = dir.join("plan.json");
        let status = std::process::Command::new("mkfifo").arg(&pipe).status();
        assert!(status.unwrap().success());
        let (send, receive) = std::sync::mpsc::channel();
        let path = pipe.clone();
        std::thread::spawn(move || send.send(open_nonblocking(&path)));
        let file = receive
            .recv_timeout(std::time::Duration::from_secs(10))
            .expect("open blocked on a pipe without a writer")
            .unwrap();
        assert!(!file.metadata().unwrap().is_file());
        let error = read_bounded_regular_file(&pipe, 4).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        fs::remove_dir_all(dir).unwrap();
    }
}
