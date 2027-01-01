//! Lossless little-endian waveform blocks with a seekable min/max segment tree.
//! See the binary layout in `docs/netlists.md`.
#![forbid(unsafe_code)]
mod codec;
mod crossings;
pub(crate) mod lz4;
mod prune;
#[cfg(test)]
mod regression;
pub use prune::TreeSpan;

use std::fs::File;
use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
type Result<T> = io::Result<T>;
pub const MAGIC: &[u8; 8] = b"ZAMSWF2\0";
const LEGACY_END: &[u8; 8] = b"XWF2END!";
const BLOCK_END: &[u8; 8] = b"XWF2FNV!";
const END: &[u8; 8] = b"XWF2MET!";
const FOOTER: u64 = 32;
const MAX_ROWS: usize = 8192;
const MAX_COLUMNS: usize = 1 << 20;
const SCHEMA_LIMIT: usize = 16 << 20;
const ENTRY: usize = 28;
const CHECKSUM: usize = 8;
const WRITE_BUFFER: usize = 256 * 1024;
const TILE_COLUMNS: usize = 16;
const LEAF_BATCH: usize = 256;
const SINGLE_GROUP_LIMIT: u64 = 2 * 1024 * 1024;
const SAMPLE_RESERVE: usize = 128 * 1024;

fn checksum(data: &[u8]) -> [u8; CHECKSUM] {
    zams_solve::fnv1a(zams_solve::FNV_OFFSET, data).to_le_bytes()
}

fn invalid() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid XWF2 data or range")
}

fn group_words(count: usize, group_size: usize) -> Result<usize> {
    count.checked_mul(group_size).ok_or_else(invalid)
}

// A sparse or corrupt file can claim a huge range. Grow beyond this
// reservation only as authenticated blocks are decoded.
fn sample_buffer(len: u64) -> Result<Vec<f64>> {
    let len = usize::try_from(len).map_err(|_| invalid())?;
    if len > isize::MAX as usize / size_of::<f64>() {
        return Err(invalid());
    }
    let mut values = Vec::new();
    values
        .try_reserve_exact(len.min(SAMPLE_RESERVE))
        .map_err(|_| invalid())?;
    Ok(values)
}

fn bytes<const N: usize>(r: &mut impl Read) -> Result<[u8; N]> {
    let mut b = [0; N];
    r.read_exact(&mut b)?;
    Ok(b)
}

#[derive(Clone, Copy)]
struct Bounds(f64, f64);
impl Bounds {
    const EMPTY: Self = Self(f64::INFINITY, f64::NEG_INFINITY);
    fn merge(self, rhs: Self) -> Self {
        Self(
            if self.0.total_cmp(&rhs.0).is_gt() {
                rhs.0
            } else {
                self.0
            },
            if self.1.total_cmp(&rhs.1).is_lt() {
                rhs.1
            } else {
                self.1
            },
        )
    }
    fn scan(values: impl Iterator<Item = f64>) -> Self {
        values
            .filter(|v| !v.is_nan())
            .fold(Self::EMPTY, |b, v| b.merge(Self(v, v)))
    }
}
#[derive(Clone, Copy)]
struct Leaf {
    offset: u64,
    size: u32,
    bounds: Bounds,
}

// Only the current group lives in row order. Stream one tile at a time to
// the codec, keeping just 16 destination cache lines active in the inner loop.
fn transpose_tile<'a>(
    slab: &[f64],
    count: usize,
    start: usize,
    tile: &'a mut Vec<u64>,
) -> impl Iterator<Item = &'a [u64]> {
    let rows = slab.len() / count;
    let width = (count - start).min(TILE_COLUMNS);
    // An odd number of cache lines avoids aliasing the 16 stores in one
    // L1 set when the group has a power-of-two row count.
    let stride = rows.next_multiple_of(8) | 8;
    tile.resize(width * stride, 0);
    for (i, row) in slab.chunks_exact(count).enumerate() {
        for (column, value) in tile.chunks_exact_mut(stride).zip(&row[start..]) {
            column[i] = value.to_bits();
        }
    }
    tile.chunks_exact(stride).map(move |col| &col[..rows])
}

// Group capacities never exceed 8192. The high bits of the checksummed
// capacity word preserve RAW noise units without changing column names.
const CURRENT_INPUT: u32 = 1 << 31;
const SQUARED: u32 = 1 << 30;
const INTEGRATED: u32 = 1 << 29;
const NOISE_FLAGS: u32 = CURRENT_INPUT | SQUARED | INTEGRATED;

#[derive(Clone, Copy, Default)]
pub(crate) struct NoiseUnits {
    pub current_input: bool,
    pub squared: bool,
    pub integrated: bool,
}

pub struct Writer<W: Write> {
    out: BufWriter<W>,
    write_failed: bool,
    row_slab: Vec<f64>,
    tile: Vec<u64>,
    block: Vec<u8>,
    scratch: Box<codec::Scratch>,
    leaves: Vec<Vec<Leaf>>,
    all_finite: Vec<bool>,
    group_words: usize,
    rows: u64,
    offset: u64,
    runs: Vec<u64>,
    schema_hash: u64,
    time_column: Option<usize>,
    last_time: f64,
}

impl<W: Write> Writer<W> {
    pub fn new(out: W, labels: &[String]) -> Result<Self> {
        Self::with_noise_units(out, labels, NoiseUnits::default())
    }

    pub(crate) fn with_noise_units(out: W, labels: &[String], units: NoiseUnits) -> Result<Self> {
        let count = labels.len();
        if !(1..=MAX_COLUMNS).contains(&count) {
            return Err(invalid());
        }
        labels
            .iter()
            .try_fold(SCHEMA_LIMIT, |left, label| left.checked_sub(label.len()))
            .ok_or_else(invalid)?;
        let group_size = (MAX_COLUMNS / count).min(MAX_ROWS);
        let group_words = group_words(count, group_size)?;
        let mut header = MAGIC.to_vec();
        header.extend(u32::try_from(count).map_err(|_| invalid())?.to_le_bytes());
        let mut capacity = u32::try_from(group_size).map_err(|_| invalid())?;
        if units.current_input {
            capacity |= CURRENT_INPUT;
        }
        if units.squared {
            capacity |= SQUARED;
        }
        if units.integrated {
            capacity |= INTEGRATED;
        }
        header.extend(capacity.to_le_bytes());
        for label in labels {
            header.extend(
                u32::try_from(label.len())
                    .map_err(|_| invalid())?
                    .to_le_bytes(),
            );
            header.extend(label.as_bytes());
        }
        let mut out = BufWriter::with_capacity(WRITE_BUFFER, out);
        out.write_all(&header)?;
        Ok(Self {
            out,
            write_failed: false,
            block: Vec::new(),
            scratch: Box::default(),
            group_words,
            rows: 0,
            schema_hash: u64::from_le_bytes(checksum(&header)),
            offset: header.len() as u64,
            row_slab: Vec::with_capacity(group_words),
            tile: Vec::new(),
            leaves: vec![Vec::new(); count],
            all_finite: vec![true; count],
            runs: vec![0],
            time_column: labels.iter().rposition(|l| l == "time_s"),
            last_time: f64::NEG_INFINITY,
        })
    }

    /// Start a new sweep point. Time queries address one run at a time.
    pub fn start_run(&mut self) {
        if self.runs.last() != Some(&self.rows) {
            self.runs.push(self.rows);
        }
        self.last_time = f64::NEG_INFINITY;
    }

    pub fn row(&mut self, values: &[f64]) -> Result<()> {
        if self.write_failed {
            return Err(io::Error::other("previous XWF2 block write failed"));
        }
        if values.len() != self.leaves.len() || self.rows == u64::MAX {
            return Err(invalid());
        }
        if let Some(i) = self.time_column {
            let t = values[i];
            if !t.is_finite() || t < self.last_time {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "time_s must be finite and ordered within each run",
                ));
            }
            self.last_time = t;
        }
        self.row_slab.extend_from_slice(values);
        self.rows += 1;
        if self.row_slab.len() == self.group_words {
            self.flush_group()?;
        }
        Ok(())
    }

    fn flush_group(&mut self) -> Result<()> {
        if self.write_failed {
            return Err(io::Error::other("previous XWF2 block write failed"));
        }
        if self.row_slab.is_empty() {
            return Ok(());
        }
        let count = self.leaves.len();
        for start in (0..count).step_by(TILE_COLUMNS) {
            for (j, words) in
                transpose_tile(&self.row_slab, count, start, &mut self.tile).enumerate()
            {
                let leaves = &mut self.leaves[start + j];
                let finite = &mut self.all_finite[start + j];
                let block = &mut self.block;
                codec::encode_into(words, block, &mut self.scratch);
                block.extend(checksum(block));
                let size = u32::try_from(block.len()).map_err(|_| invalid())?;
                let end = self
                    .offset
                    .checked_add(u64::from(size))
                    .ok_or_else(invalid)?;
                let bounds = if block[0] == codec::CONSTANT {
                    let value = f64::from_bits(words[0]);
                    *finite &= value.is_finite();
                    Bounds::scan(std::iter::once(value))
                } else {
                    Bounds::scan(
                        words
                            .iter()
                            .copied()
                            .map(f64::from_bits)
                            .inspect(|v| *finite &= v.is_finite()),
                    )
                };
                leaves.push(Leaf {
                    offset: self.offset,
                    size,
                    bounds,
                });
                if let Err(e) = self.out.write_all(block) {
                    self.write_failed = true;
                    return Err(e);
                }
                self.offset = end;
            }
        }
        self.row_slab.clear();
        Ok(())
    }

    /// Exact finished prefix size, including the encoded partial group and index.
    pub fn snapshot_len(&self) -> u64 {
        let count = self.leaves.len();
        let groups = self.leaves[0].len() + usize::from(!self.row_slab.is_empty());
        let entries = (2 * groups).saturating_sub(1) as u64 * count as u64;
        let mut scratch = codec::Scratch::default();
        let mut block = Vec::new();
        let mut partial = 0;
        if !self.row_slab.is_empty() {
            let mut tile = Vec::new();
            for start in (0..count).step_by(TILE_COLUMNS) {
                for words in transpose_tile(&self.row_slab, count, start, &mut tile) {
                    codec::encode_into(words, &mut block, &mut scratch);
                    partial += (block.len() + CHECKSUM) as u64;
                }
            }
        }
        self.offset
            + partial
            + entries * (ENTRY + CHECKSUM) as u64
            + 8 * self.runs.len() as u64
            + FOOTER
            + END.len() as u64
    }

    /// Finish a separate recording of the rows written so far. The source
    /// reads the live file from its start. Its partial group stays open so
    /// subsequent rows keep exactly the same block boundaries.
    pub fn snapshot(&mut self, mut source: impl Read, mut dest: impl Write) -> Result<()> {
        self.out.flush()?;
        if io::copy(&mut (&mut source).take(self.offset), &mut dest)? != self.offset
            || source.read(&mut [0])? != 0
        {
            return Err(invalid());
        }
        Writer {
            out: BufWriter::with_capacity(WRITE_BUFFER, dest),
            write_failed: self.write_failed,
            block: Vec::new(),
            scratch: Box::default(),
            row_slab: self.row_slab.clone(),
            tile: Vec::new(),
            leaves: self.leaves.clone(),
            all_finite: self.all_finite.clone(),
            group_words: self.group_words,
            rows: self.rows,
            offset: self.offset,
            runs: self.runs.clone(),
            schema_hash: self.schema_hash,
            time_column: self.time_column,
            last_time: self.last_time,
        }
        .finish()
    }

    pub fn finish(mut self) -> Result<()> {
        if self.rows != 0 && self.runs.last() == Some(&self.rows) {
            return Err(invalid());
        }
        self.flush_group()?;
        let index = self.offset;
        for (leaves, finite) in self.leaves.into_iter().zip(self.all_finite) {
            let n = leaves.len();
            if n == 0 {
                break;
            }
            let mut tree = vec![Bounds::EMPTY; 2 * n];
            for (b, leaf) in tree[n..].iter_mut().zip(&leaves) {
                *b = leaf.bounds;
            }
            for i in (1..n).rev() {
                tree[i] = tree[2 * i].merge(tree[2 * i + 1]);
            }
            for (i, b) in tree.into_iter().enumerate().skip(1) {
                let (offset, size) = i
                    .checked_sub(n)
                    .map_or((0, u32::from(i == 1 && finite)), |j| {
                        (leaves[j].offset, leaves[j].size)
                    });
                let mut entry = [0; ENTRY];
                entry[..8].copy_from_slice(&offset.to_le_bytes());
                entry[8..12].copy_from_slice(&size.to_le_bytes());
                entry[12..20].copy_from_slice(&b.0.to_le_bytes());
                entry[20..].copy_from_slice(&b.1.to_le_bytes());
                self.out.write_all(&entry)?;
                self.out.write_all(&checksum(&entry))?;
            }
        }
        let mut hash = self.schema_hash;
        for r in &self.runs {
            let word = r.to_le_bytes();
            hash = zams_solve::fnv1a(hash, &word);
            self.out.write_all(&word)?;
        }
        let fields = [index, self.rows, self.runs.len() as u64].map(u64::to_le_bytes);
        for word in &fields {
            hash = zams_solve::fnv1a(hash, word);
        }
        self.out.write_all(&hash.to_le_bytes())?;
        for word in fields {
            self.out.write_all(&word)?;
        }
        self.out.write_all(END)?;
        self.out.flush()
    }
}

impl Writer<File> {
    /// Revise signal samples in a staged recording before publication.
    /// Requires a readable, writable destination and a fresh scratch file
    /// if the interval reaches back beyond the open row group.
    pub fn revise_samples(
        &mut self,
        rows: Range<u64>,
        columns: Range<usize>,
        mut edit: impl FnMut(u64, &mut [f64]),
        scratch: impl FnOnce() -> Result<File>,
    ) -> Result<()> {
        let count = self.leaves.len();
        if rows.end > self.rows
            || columns.end > count
            || self.time_column.is_some_and(|i| columns.contains(&i))
        {
            return Err(invalid());
        }
        if rows.is_empty() || columns.is_empty() {
            return Ok(());
        }
        let mut revise = |base: u64, slab: &mut [f64]| {
            let end = base + (slab.len() / count) as u64;
            for index in base.max(rows.start)..end.min(rows.end) {
                let offset = (index - base) as usize * count;
                let row = &mut slab[offset..offset + count];
                edit(index, &mut row[columns.clone()]);
            }
        };
        let buffered = self.rows - (self.row_slab.len() / count) as u64;
        if rows.start < buffered {
            self.revise_groups(rows.start, scratch()?, &mut revise)?;
        }
        revise(buffered, &mut self.row_slab);
        Ok(())
    }

    // Spool only the encoded suffix. Rebuild one group at a time so block
    // sizes, offsets and bounds match a single forward write.
    fn revise_groups(
        &mut self,
        start: u64,
        mut saved: File,
        mut revise: impl FnMut(u64, &mut [f64]),
    ) -> Result<()> {
        let count = self.leaves.len();
        let size = self.group_words / count;
        let first = (start / size as u64) as usize;
        let offset = self.leaves[0][first].offset;
        self.out.seek(SeekFrom::Start(offset))?;
        let bytes = self.offset - offset;
        if io::copy(&mut self.out.get_mut().take(bytes), &mut saved)? != bytes {
            return Err(invalid());
        }
        saved.rewind()?;
        self.out.seek(SeekFrom::Start(offset))?;
        self.out.get_mut().set_len(offset)?;
        self.offset = offset;
        let old: Vec<_> = self.leaves.iter_mut().map(|l| l.split_off(first)).collect();
        let partial = std::mem::take(&mut self.row_slab);
        let (mut values, mut planes) = (Vec::new(), Vec::new());
        for group in 0..old[0].len() {
            self.row_slab.resize(self.group_words, 0.);
            for (column, leaves) in old.iter().enumerate() {
                self.block.resize(leaves[group].size as usize, 0);
                saved.read_exact(&mut self.block)?;
                let (data, hash) = self
                    .block
                    .split_last_chunk::<CHECKSUM>()
                    .ok_or_else(invalid)?;
                if *hash != checksum(data) {
                    return Err(invalid());
                }
                values.clear();
                codec::decode_range_into(data, size, 0..size, &mut values, &mut planes)?;
                for (row, value) in self.row_slab.chunks_exact_mut(count).zip(&values) {
                    row[column] = *value;
                }
            }
            revise((first + group) as u64 * size as u64, &mut self.row_slab);
            self.flush_group()?;
        }
        self.row_slab = partial;
        Ok(())
    }
}

// Small single-group recordings interleave queries across columns. Reuse
// their contiguous payload and index only after the first sample request.
struct Storage<R> {
    input: R,
    data: u64,
    single_group: Box<[u8]>,
}

impl<R: Read + Seek> Storage<R> {
    fn read_at(&mut self, offset: u64, dst: &mut [u8]) -> Result<()> {
        if self.single_group.is_empty() {
            self.input.seek(SeekFrom::Start(offset))?;
            self.input.read_exact(dst)
        } else {
            let start = usize::try_from(offset.checked_sub(self.data).ok_or_else(invalid)?)
                .map_err(|_| invalid())?;
            self.single_group
                .get(start..)
                .ok_or_else(invalid)?
                .read_exact(dst)
        }
    }
}

/// Opening reads the schema, run directory and footer. Trees and blocks stay on disk.
pub struct Reader<R> {
    storage: Storage<R>,
    block: Vec<u8>,
    planes: Vec<u8>,
    labels: Vec<String>,
    noise_units: NoiseUnits,
    time_column: Option<usize>,
    physical_columns: Option<Vec<usize>>,
    group_size: u64,
    rows: u64,
    groups: u64,
    index: u64,
    runs_offset: u64,
    first_row: u64,
    checksum_size: usize,
    runs: u64,
}
impl<R: Read + Seek> Reader<R> {
    pub fn open(input: R) -> Result<Self> {
        Self::open_columns(input, None, std::convert::identity)
    }

    /// Read the schema but retain only requested columns. Logical indices in
    /// the returned reader address its compact labels() slice.
    pub fn open_projected(input: R, wanted: &[String]) -> Result<Self> {
        Self::open_projected_by(input, wanted, std::convert::identity)
    }

    /// Project after mapping stored labels to the caller's canonical spelling.
    pub fn open_projected_by(
        input: R,
        wanted: &[String],
        canonical: impl Fn(String) -> String,
    ) -> Result<Self> {
        Self::open_filtered_by(input, |label| wanted.iter().any(|s| s == label), canonical)
    }

    /// Retain matching canonical labels without merging distinct spellings.
    pub fn open_filtered_by(
        input: R,
        keep: impl Fn(&str) -> bool,
        canonical: impl Fn(String) -> String,
    ) -> Result<Self> {
        Self::open_columns(input, Some(&keep), canonical)
    }

    fn open_columns(
        mut input: R,
        wanted: Option<&dyn Fn(&str) -> bool>,
        canonical: impl Fn(String) -> String,
    ) -> Result<Self> {
        input.seek(SeekFrom::Start(0))?;
        if &bytes::<8>(&mut input)? != MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "unsupported waveform header, expected ZAMSWF2 (.zwf). Regenerate the recording with Zams",
            ));
        }
        let columns =
            usize::try_from(u32::from_le_bytes(bytes(&mut input)?)).map_err(|_| invalid())?;
        let capacity = u32::from_le_bytes(bytes(&mut input)?);
        let group_size = usize::try_from(capacity & !NOISE_FLAGS).map_err(|_| invalid())?;
        if !(1..=MAX_COLUMNS).contains(&columns) || !(1..=MAX_ROWS).contains(&group_size) {
            return Err(invalid());
        }
        // Legacy files may choose the two dimensions independently.
        group_words(columns, group_size)?;
        let group_size = group_size as u64;
        // Check the entire fixed-size layout before allocating from any label
        // length. Reserve at least a mode byte and checksum for every block.
        let header = input.stream_position()?;
        let footer = input.seek(SeekFrom::End(-(FOOTER as i64)))?;
        let index = u64::from_le_bytes(bytes(&mut input)?);
        let rows = u64::from_le_bytes(bytes(&mut input)?);
        let runs = u64::from_le_bytes(bytes(&mut input)?);
        let marker = bytes::<8>(&mut input)?;
        let metadata = &marker == END;
        if !metadata && capacity & NOISE_FLAGS != 0 {
            return Err(invalid());
        }
        let checksum_size = match &marker {
            marker if marker == END || marker == BLOCK_END => CHECKSUM,
            marker if marker == LEGACY_END => 0,
            _ => return Err(invalid()),
        };
        let groups = rows.div_ceil(group_size);
        let entries = groups.checked_mul(2).ok_or_else(invalid)?.saturating_sub(1);
        let runs_offset = entries
            .checked_mul(columns as u64)
            .and_then(|n| n.checked_mul((ENTRY + checksum_size) as u64))
            .and_then(|n| n.checked_add(index))
            .ok_or_else(invalid)?;
        let run_bytes = runs.checked_mul(8).ok_or_else(invalid)?;
        let trailer = footer
            .checked_sub(if metadata { 8 } else { 0 })
            .ok_or_else(invalid)?;
        if !(1..=rows.max(1)).contains(&runs) || runs_offset.checked_add(run_bytes) != Some(trailer)
        {
            return Err(invalid());
        }
        let min_blocks = groups
            .checked_mul(columns as u64)
            .and_then(|n| n.checked_mul((1 + checksum_size) as u64))
            .ok_or_else(invalid)?;
        let label_bytes = index
            .checked_sub(header)
            .and_then(|n| n.checked_sub(4 * columns as u64))
            .and_then(|n| n.checked_sub(min_blocks))
            .ok_or_else(invalid)?;
        input.seek(SeekFrom::Start(header))?;
        let mut labels = Vec::new();
        let mut remaining = label_bytes.min(SCHEMA_LIMIT as u64);
        let mut physical_columns = wanted.map(|_| Vec::new());
        for col in 0..columns {
            let n =
                usize::try_from(u32::from_le_bytes(bytes(&mut input)?)).map_err(|_| invalid())?;
            remaining = remaining.checked_sub(n as u64).ok_or_else(invalid)?;
            let mut label = vec![0; n];
            input.read_exact(&mut label)?;
            let label = canonical(String::from_utf8(label).map_err(|_| invalid())?);
            if let (Some(keep), Some(map)) = (wanted, physical_columns.as_mut()) {
                if !keep(&label) {
                    continue;
                }
                if let Some(i) = labels.iter().position(|s| *s == label) {
                    // Match the full reader: first probe, last independent axis.
                    if label == "time_s" {
                        map[i] = col;
                    }
                    continue;
                }
                map.push(col);
            }
            labels.push(label);
        }
        let data = input.stream_position()?;
        if rows == 0 && (!metadata || index != data) {
            return Err(invalid());
        }
        // Check bounds and ordering across the entire directory in the
        // same bounded pass as the checksum.
        let mut hash = zams_solve::FNV_OFFSET;
        let mut buf = [0; 8192];
        let mut first_row = 0;
        let mut previous = None;
        for (offset, len) in [(0, data), (runs_offset, run_bytes)] {
            if !metadata && offset == 0 {
                continue;
            }
            input.seek(SeekFrom::Start(offset))?;
            let mut remaining = len;
            while remaining > 0 {
                let n = remaining.min(buf.len() as u64) as usize;
                input.read_exact(&mut buf[..n])?;
                if offset == runs_offset {
                    for &word in buf[..n].as_chunks::<8>().0 {
                        let row = u64::from_le_bytes(word);
                        if row >= rows.max(1) || previous.is_some_and(|p| row <= p) {
                            return Err(invalid());
                        }
                        if previous.is_none() {
                            // A checksummed single run permits schema inspection
                            // before run_rows or a direct read checks its origin.
                            if row != 0 && (!metadata || runs > 1) {
                                return Err(invalid());
                            }
                            first_row = row;
                        }
                        previous = Some(row);
                    }
                }
                if metadata {
                    hash = zams_solve::fnv1a(hash, &buf[..n]);
                }
                remaining -= n as u64;
            }
        }
        if metadata {
            for word in [index, rows, runs] {
                hash = zams_solve::fnv1a(hash, &word.to_le_bytes());
            }
            if bytes::<8>(&mut input)? != hash.to_le_bytes() {
                return Err(invalid());
            }
        }
        Ok(Self {
            storage: Storage {
                input,
                data,
                single_group: Box::default(),
            },
            block: Vec::new(),
            planes: Vec::new(),
            time_column: labels.iter().rposition(|s| s == "time_s"),
            labels,
            noise_units: NoiseUnits {
                current_input: capacity & CURRENT_INPUT != 0,
                squared: capacity & SQUARED != 0,
                integrated: capacity & INTEGRATED != 0,
            },
            physical_columns,
            group_size,
            rows,
            groups,
            index,
            runs_offset,
            first_row,
            checksum_size,
            runs,
        })
    }
    pub(crate) fn noise_units(&self) -> NoiseUnits {
        self.noise_units
    }
    pub fn labels(&self) -> &[String] {
        &self.labels
    }
    /// Sweep axes precede the independent variable and may share its label.
    pub fn time_column(&self) -> Result<usize> {
        self.time_column
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing time_s column"))
    }
    pub fn rows(&self) -> u64 {
        self.rows
    }
    pub fn run_count(&self) -> u64 {
        self.runs
    }

    fn check_column(&self, column: usize) -> Result<()> {
        if self.first_row != 0 || column >= self.labels.len() {
            return Err(invalid());
        }
        Ok(())
    }

    /// A checksummed internal root may certify that every sample is finite.
    /// Older writers left its byte count at zero. A single leaf has no such field.
    pub fn certifies_finite_samples(&mut self, column: usize) -> Result<bool> {
        self.check_column(column)?;
        Ok(self.checksum_size != 0 && self.groups > 1 && self.entry(column, 1)?.size == 1)
    }

    fn read_entries(&mut self, column: usize, node: u64, dst: &mut [u8]) -> Result<()> {
        let column = self.physical_columns.as_ref().map_or(column, |m| m[column]);
        // open_columns checked the full tree extent. Keep the seek inside
        // that extent even for a malformed node or projected column.
        let entries = self
            .groups
            .checked_mul(2)
            .and_then(|n| n.checked_sub(1))
            .ok_or_else(invalid)?;
        let stride = ENTRY + self.checksum_size;
        let count = (dst.len() / stride) as u64;
        if node == 0
            || node > entries
            || count > entries - node + 1
            || !dst.len().is_multiple_of(stride)
        {
            return Err(invalid());
        }
        let pos = (column as u64)
            .checked_mul(entries)
            .and_then(|n| n.checked_add(node - 1))
            .and_then(|n| n.checked_mul(stride as u64))
            .and_then(|n| self.index.checked_add(n))
            .filter(|&pos| pos < self.runs_offset)
            .ok_or_else(invalid)?;
        self.storage.read_at(pos, dst)
    }

    fn entry(&mut self, column: usize, node: u64) -> Result<Leaf> {
        let mut buf = [0; ENTRY + CHECKSUM];
        let entry = &mut buf[..ENTRY + self.checksum_size];
        self.read_entries(column, node, entry)?;
        self.parse_entry(column, node, entry)
    }

    fn parse_entry(&self, column: usize, node: u64, entry: &[u8]) -> Result<Leaf> {
        let (b, hash) = entry.split_at(ENTRY);
        if !hash.is_empty() && hash != checksum(b) {
            return Err(invalid());
        }
        let leaf = Leaf {
            offset: u64::from_le_bytes(b[..8].try_into().unwrap()),
            size: u32::from_le_bytes(b[8..12].try_into().unwrap()),
            bounds: Bounds(
                f64::from_le_bytes(b[12..20].try_into().unwrap()),
                f64::from_le_bytes(b[20..].try_into().unwrap()),
            ),
        };
        // Index-only queries must also reject impossible extrema and pointers.
        // (+inf, -inf) is the writer's sentinel for an all-NaN signal.
        let Bounds(lo, hi) = leaf.bounds;
        if lo.is_nan()
            || hi.is_nan()
            || (lo > hi && (lo, hi) != (f64::INFINITY, f64::NEG_INFINITY))
            || (Some(column) == self.time_column && (!lo.is_finite() || !hi.is_finite()))
        {
            return Err(invalid());
        }
        if node < self.groups {
            if leaf.offset != 0 || leaf.size > u32::from(node == 1 && self.checksum_size != 0) {
                return Err(invalid());
            }
        } else {
            let rows = self.leaf_rows(node - self.groups)?;
            let len = usize::try_from(leaf.size).map_err(|_| invalid())?;
            if leaf.offset < self.storage.data
                || u64::from(leaf.size) > self.index.saturating_sub(leaf.offset)
                || len > 1 + rows * 8 + self.checksum_size
                || len <= self.checksum_size
            {
                return Err(invalid());
            }
        }
        Ok(leaf)
    }

    fn read_encoded(&mut self, column: usize, group: u64) -> Result<usize> {
        let node = self.groups.checked_add(group).ok_or_else(invalid)?;
        let leaf = self.entry(column, node)?;
        self.read_leaf(group, leaf)
    }

    fn leaf_rows(&self, group: u64) -> Result<usize> {
        let base = group.checked_mul(self.group_size).ok_or_else(invalid)?;
        let remaining = self.rows.checked_sub(base).ok_or_else(invalid)?;
        usize::try_from(remaining.min(self.group_size)).map_err(|_| invalid())
    }

    /// Load and authenticate a whole block, returning its logical row count.
    fn read_leaf(&mut self, group: u64, leaf: Leaf) -> Result<usize> {
        let len = usize::try_from(leaf.size).map_err(|_| invalid())?;
        self.block.resize(len, 0);
        self.storage.read_at(leaf.offset, &mut self.block)?;
        let payload = len - self.checksum_size;
        let (data, hash) = self.block.split_at(payload);
        if !hash.is_empty() && hash != checksum(data) {
            return Err(invalid());
        }
        self.block.truncate(payload);
        self.leaf_rows(group)
    }

    /// Exclusive end of the storage block containing this row.
    pub fn block_end(&self, row: u64) -> u64 {
        row.saturating_add(self.group_size - row % self.group_size)
            .min(self.rows)
    }

    /// An exact fast path for comparing aligned samples, even across files.
    /// Verify both payloads before comparing their encoded bytes.
    pub fn matching_blocks(
        &mut self,
        col: usize,
        row: u64,
        other: &mut Self,
        other_col: usize,
        other_row: u64,
    ) -> Result<bool> {
        self.check_column(col)?;
        other.check_column(other_col)?;
        if row >= self.rows || other_row >= other.rows {
            return Err(invalid());
        }
        if self.checksum_size == 0
            || other.checksum_size == 0
            || self.group_size != other.group_size
            || row % self.group_size != other_row % other.group_size
            || self.block_end(row) - row != other.block_end(other_row) - other_row
        {
            return Ok(false);
        }
        let rows = self.read_encoded(col, row / self.group_size)?;
        other.read_encoded(other_col, other_row / other.group_size)?;
        if self.block != other.block {
            return Ok(false);
        }
        // Identical corrupt blocks cannot certify a match. Validate the codec
        // once, materializing samples only for the independent time axis.
        let time = Some(col) == self.time_column;
        let other_time = Some(other_col) == other.time_column;
        let end = if time || other_time { rows } else { 0 };
        let mut values = Vec::new();
        codec::decode_range_into(&self.block, rows, 0..end, &mut values, &mut self.planes)?;
        if time {
            self.check_times(row - row % self.group_size, &values)?;
        }
        if other_time {
            other.check_times(other_row - other_row % other.group_size, &values)?;
        }
        Ok(true)
    }

    // A block can straddle repeated timestamps and multiple sweeps. Consult
    // the on-disk directory only at a backwards step, never for a normal row.
    fn check_times(&mut self, start: u64, times: &[f64]) -> Result<()> {
        let mut previous = f64::NEG_INFINITY;
        for (i, &t) in times.iter().enumerate() {
            if !t.is_finite() || (t < previous && !self.starts_run(start + i as u64)?) {
                return Err(invalid());
            }
            previous = t;
        }
        Ok(())
    }

    fn starts_run(&mut self, row: u64) -> Result<bool> {
        let (mut lo, mut hi) = (1, self.runs);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            match self.run_rows(mid)?.start.cmp(&row) {
                std::cmp::Ordering::Less => lo = mid + 1,
                std::cmp::Ordering::Greater => hi = mid,
                std::cmp::Ordering::Equal => return Ok(true),
            }
        }
        Ok(false)
    }

    fn validate(&self, column: usize, range: &Range<u64>) -> Result<()> {
        self.check_column(column)?;
        if range.start > range.end || range.end > self.rows {
            Err(invalid())
        } else {
            Ok(())
        }
    }

    /// Decode exactly the requested sample interval of one column.
    pub fn samples(&mut self, column: usize, range: Range<u64>) -> Result<Vec<f64>> {
        self.validate(column, &range)?;
        if range.is_empty() {
            return Ok(Vec::new());
        }
        let mut values = sample_buffer(range.end - range.start)?;
        if self.groups == 1 && self.storage.single_group.is_empty() {
            let bytes = self.runs_offset - self.storage.data;
            if bytes <= SINGLE_GROUP_LIMIT {
                let mut group =
                    vec![0; usize::try_from(bytes).map_err(|_| invalid())?].into_boxed_slice();
                self.storage.read_at(self.storage.data, &mut group)?;
                self.storage.single_group = group;
            }
        }
        let mut group = range.start / self.group_size;
        let end = range.end.div_ceil(self.group_size);
        if end - group == 1 {
            let leaf = self.entry(column, self.groups + group)?;
            self.decode_leaf(column, group, leaf, &range, &mut values)?;
            return Ok(values);
        }

        // Consecutive leaves of a column are contiguous even though their
        // payloads may be separated by all the other columns of each group.
        let stride = ENTRY + self.checksum_size;
        let mut batch = [0; LEAF_BATCH * (ENTRY + CHECKSUM)];
        let mut next_offset = self.storage.data;
        while group < end {
            let count = usize::try_from((end - group).min(LEAF_BATCH as u64)).unwrap();
            let entries = &mut batch[..count * stride];
            self.read_entries(column, self.groups + group, entries)?;
            for entry in entries.chunks_exact(stride) {
                let leaf = self.parse_entry(column, self.groups + group, entry)?;
                if leaf.offset < next_offset {
                    return Err(invalid());
                }
                next_offset = leaf.offset + u64::from(leaf.size);
                self.decode_leaf(column, group, leaf, &range, &mut values)?;
                group += 1;
            }
        }
        Ok(values)
    }

    fn decode_leaf(
        &mut self,
        column: usize,
        group: u64,
        leaf: Leaf,
        range: &Range<u64>,
        values: &mut Vec<f64>,
    ) -> Result<()> {
        let rows = self.read_leaf(group, leaf)?;
        let base = group * self.group_size;
        let first = usize::try_from(range.start.saturating_sub(base)).map_err(|_| invalid())?;
        let last =
            usize::try_from((range.end - base).min(self.group_size)).map_err(|_| invalid())?;
        let begin = values.len().saturating_sub(1);
        values.try_reserve(last - first).map_err(|_| invalid())?;
        codec::decode_range_into(&self.block, rows, first..last, values, &mut self.planes)?;
        if Some(column) == self.time_column {
            // Include the previous block's final sample at group boundaries.
            self.check_times(range.start + begin as u64, &values[begin..])?;
        }
        Ok(())
    }

    /// O(log groups) index reads and at most two bounded block decodes.
    /// Ignores NaNs. An empty or entirely NaN interval returns None.
    pub fn min_max(&mut self, column: usize, range: Range<u64>) -> Result<Option<(f64, f64)>> {
        self.validate(column, &range)?;
        let mut bounds = Bounds::EMPTY;
        let size = self.group_size;
        let mut i = range.start;
        if !i.is_multiple_of(size) {
            let count = (size - i % size).min(range.end - i);
            bounds = Bounds::scan(self.samples(column, i..i + count)?.into_iter());
            i += count;
        }
        let end = if range.end == self.rows {
            self.groups
        } else {
            range.end / size
        };
        let (mut l, mut r) = (self.groups + i.div_ceil(size), self.groups + end);
        while l < r {
            if l % 2 == 1 {
                bounds = bounds.merge(self.entry(column, l)?.bounds);
                l += 1;
            }
            if r % 2 == 1 {
                r -= 1;
                bounds = bounds.merge(self.entry(column, r)?.bounds);
            }
            l /= 2;
            r /= 2;
        }
        if i < range.end && range.end != self.rows && !range.end.is_multiple_of(size) {
            bounds = bounds.merge(Bounds::scan(
                self.samples(column, end * size..range.end)?.into_iter(),
            ));
        }
        Ok((bounds.0 <= bounds.1).then_some((bounds.0, bounds.1)))
    }

    /// Half-open absolute row range of a zero-based sweep run.
    pub fn run_rows(&mut self, run: u64) -> Result<Range<u64>> {
        if run >= self.runs || self.first_row != 0 {
            return Err(invalid());
        }
        let input = &mut self.storage.input;
        input.seek(SeekFrom::Start(self.runs_offset + 8 * run))?;
        let first = u64::from_le_bytes(bytes(input)?);
        let last = if run + 1 == self.runs {
            self.rows
        } else {
            u64::from_le_bytes(bytes(input)?)
        };
        if (self.rows != 0 && first >= last) || (run == 0 && first != 0) || last > self.rows {
            return Err(invalid());
        }
        Ok(first..last)
    }

    /// Row interval for the inclusive time window in a zero-based sweep run.
    pub fn time_window(&mut self, run: u64, start: f64, end: f64) -> Result<Range<u64>> {
        if !start.is_finite() || !end.is_finite() || start > end {
            return Err(invalid());
        }
        let col = self.time_column()?;
        let Range {
            start: first,
            end: last,
        } = self.run_rows(run)?;
        let mut bound = |time, inclusive| -> Result<u64> {
            let before = |v: f64| v < time || (inclusive && v == time);
            if first == last {
                return Ok(first);
            }
            let size = self.group_size;
            let (mut lo, mut hi) = (first / size, (last - 1) / size);
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                // A leaf spanning the previous sweep can include larger times.
                let max = if mid == first / size && !first.is_multiple_of(size) {
                    let end = self.block_end(first);
                    self.samples(col, end - 1..end)?[0]
                } else {
                    self.entry(col, self.groups + mid)?.bounds.1
                };
                if before(max) {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            let base = lo * size;
            let left = first.max(base);
            let right = last.min(self.block_end(base));
            let block = self.samples(col, left..right)?;
            Ok(left + block.partition_point(|&v| before(v)) as u64)
        };
        Ok(bound(start, false)?..bound(end, true)?)
    }
}
