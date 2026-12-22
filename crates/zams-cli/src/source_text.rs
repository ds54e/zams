//! A single decoding boundary for snapshots and bounded streaming readers.
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::Path,
};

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
