//! A single decoding boundary for snapshots and bounded streaming readers.
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::{Path, PathBuf},
};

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
pub(crate) fn canonicalize_input(path: &Path) -> io::Result<PathBuf> {
    if cfg!(windows) {
        resolve_live(path, Path::canonicalize)
    } else {
        path.canonicalize()
    }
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

pub(crate) struct SourceText<R = BufReader<File>> {
    reader: R,
    first: bool,
}

impl SourceText {
    pub fn load(path: &Path) -> io::Result<Self> {
        let mut reader = BufReader::new(
            File::open(path)
                .map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?,
        );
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
        })
    }

    // Hash the original bytes, including any signature.
    pub fn bytes(mut self) -> io::Result<Vec<u8>> {
        let mut bytes = Vec::new();
        self.reader.read_to_end(&mut bytes)?;
        Ok(bytes)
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
        Ok(bytes)
    }

    pub fn text(self) -> io::Result<String> {
        self.bytes().map(Self::decode)
    }
    pub fn decode(bytes: Vec<u8>) -> String {
        Self::decode_record(bytes, true)
    }

    fn decode_record(mut bytes: Vec<u8>, first: bool) -> String {
        if first && bytes.starts_with(b"\xef\xbb\xbf") {
            bytes.drain(..3);
        }
        String::from_utf8(bytes)
            .unwrap_or_else(|e| e.into_bytes().into_iter().map(char::from).collect())
    }

    pub fn from_bytes(bytes: &[u8]) -> SourceText<&[u8]> {
        SourceText {
            reader: bytes,
            first: true,
        }
    }
}

impl<R: BufRead> SourceText<R> {
    pub fn read_line(&mut self, line: &mut String, limit: u64) -> io::Result<usize> {
        // Reuse the caller's allocation, including for multi-million-line PEX.
        let mut bytes = std::mem::take(line).into_bytes();
        bytes.clear();
        let len = self
            .reader
            .by_ref()
            .take(limit)
            .read_until(b'\n', &mut bytes)?;
        *line = SourceText::decode_record(bytes, self.first);
        self.first = false;
        Ok(len)
    }
}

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
}
