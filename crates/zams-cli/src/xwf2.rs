//! Lossless little-endian waveform blocks with a seekable min/max segment tree.
//! See the binary layout in `examples/spice-front.md`.
mod codec;
mod crossings;
pub(crate) mod lz4;
mod prune;
pub use prune::TreeSpan;

use std::io::{self, BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
type Result<T> = io::Result<T>;
const MAGIC: &[u8; 8] = b"XEZIMWF2";
const LEGACY_END: &[u8; 8] = b"XWF2END!";
const BLOCK_END: &[u8; 8] = b"XWF2FNV!";
const END: &[u8; 8] = b"XWF2MET!";
const FOOTER: u64 = 32;
const MAX_ROWS: usize = 8192;
const MAX_COLUMNS: usize = 1 << 20;
const SCHEMA_LIMIT: usize = 16 << 20;
const ENTRY: usize = 28;
const CHECKSUM: usize = 8;

fn checksum(data: &[u8]) -> [u8; CHECKSUM] {
    zams_solve::fnv1a(zams_solve::FNV_OFFSET, data).to_le_bytes()
}

fn invalid() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid XWF2 data or range")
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

pub struct Writer<W: Write> {
    out: BufWriter<W>,
    write_failed: bool,
    columns: Vec<Vec<u64>>,
    leaves: Vec<Vec<Leaf>>,
    all_finite: Vec<bool>,
    group_size: usize,
    rows: u64,
    offset: u64,
    runs: Vec<u64>,
    schema_hash: u64,
    time_column: Option<usize>,
    last_time: f64,
}

impl<W: Write> Writer<W> {
    pub fn new(out: W, labels: &[String]) -> Result<Self> {
        let count = labels.len();
        if count == 0
            || count > MAX_COLUMNS
            || labels.iter().map(String::len).sum::<usize>() > SCHEMA_LIMIT
        {
            return Err(invalid());
        }
        let group_size = (MAX_COLUMNS / count).min(MAX_ROWS);
        let mut header = MAGIC.to_vec();
        header.extend((count as u32).to_le_bytes());
        header.extend((group_size as u32).to_le_bytes());
        for label in labels {
            header.extend((label.len() as u32).to_le_bytes());
            header.extend(label.as_bytes());
        }
        let mut out = BufWriter::new(out);
        out.write_all(&header)?;
        Ok(Self {
            out,
            write_failed: false,
            group_size,
            rows: 0,
            schema_hash: u64::from_le_bytes(checksum(&header)),
            offset: header.len() as u64,
            columns: (0..count).map(|_| Vec::with_capacity(group_size)).collect(),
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
        if values.len() != self.columns.len() {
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
        for (column, v) in self.columns.iter_mut().zip(values) {
            column.push(v.to_bits());
        }
        self.rows += 1;
        if self.columns[0].len() == self.group_size {
            self.flush_group()?;
        }
        Ok(())
    }

    fn flush_group(&mut self) -> Result<()> {
        if self.write_failed {
            return Err(io::Error::other("previous XWF2 block write failed"));
        }
        for ((words, leaves), finite) in self
            .columns
            .iter_mut()
            .zip(&mut self.leaves)
            .zip(&mut self.all_finite)
        {
            if words.is_empty() {
                break;
            }
            let mut block = codec::encode(words);
            block.extend(checksum(&block));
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
                size: block.len() as u32,
                bounds,
            });
            if let Err(e) = self.out.write_all(&block) {
                self.write_failed = true;
                return Err(e);
            }
            self.offset += block.len() as u64;
            words.clear();
        }
        Ok(())
    }

    /// Exact finished prefix size, including the encoded partial group and index.
    pub fn snapshot_len(&self) -> u64 {
        let groups = self.leaves[0].len() + usize::from(!self.columns[0].is_empty());
        let entries = (2 * groups).saturating_sub(1) as u64 * self.columns.len() as u64;
        let partial: u64 = self
            .columns
            .iter()
            .filter(|words| !words.is_empty())
            .map(|words| (codec::encode(words).len() + CHECKSUM) as u64)
            .sum();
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
            out: BufWriter::new(dest),
            write_failed: self.write_failed,
            columns: self.columns.clone(),
            leaves: self.leaves.clone(),
            all_finite: self.all_finite.clone(),
            group_size: self.group_size,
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

/// Opening reads the schema and footer. Index nodes and data blocks stay on disk.
pub struct Reader<R> {
    input: R,
    labels: Vec<String>,
    physical_columns: Option<Vec<usize>>,
    group_size: u64,
    rows: u64,
    groups: u64,
    index: u64,
    data: u64,
    runs_offset: u64,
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
        Self::open_columns(input, Some(wanted), canonical)
    }

    fn open_columns(
        mut input: R,
        wanted: Option<&[String]>,
        canonical: impl Fn(String) -> String,
    ) -> Result<Self> {
        input.seek(SeekFrom::Start(0))?;
        if &bytes::<8>(&mut input)? != MAGIC {
            return Err(invalid());
        }
        let columns = u32::from_le_bytes(bytes(&mut input)?) as usize;
        let group_size = u32::from_le_bytes(bytes(&mut input)?) as u64;
        if !(1..=MAX_COLUMNS).contains(&columns) || !(1..=MAX_ROWS as u64).contains(&group_size) {
            return Err(invalid());
        }
        let mut labels = Vec::new();
        let mut remaining = SCHEMA_LIMIT;
        let mut physical_columns = wanted.map(|_| Vec::new());
        for col in 0..columns {
            let n = u32::from_le_bytes(bytes(&mut input)?) as usize;
            remaining = remaining.checked_sub(n).ok_or_else(invalid)?;
            let mut label = vec![0; n];
            input.read_exact(&mut label)?;
            let label = canonical(String::from_utf8(label).map_err(|_| invalid())?);
            if let (Some(wanted), Some(map)) = (wanted, physical_columns.as_mut()) {
                if !wanted.contains(&label) {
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
        let footer = input.seek(SeekFrom::End(-(FOOTER as i64)))?;
        let index = u64::from_le_bytes(bytes(&mut input)?);
        let rows = u64::from_le_bytes(bytes(&mut input)?);
        let runs = u64::from_le_bytes(bytes(&mut input)?);
        let marker = bytes::<8>(&mut input)?;
        let metadata = &marker == END;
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
        if index < data
            || (rows == 0 && (!metadata || index != data))
            || runs > rows.max(1)
            || runs == 0
            || runs.checked_mul(8).and_then(|n| n.checked_add(runs_offset))
                != footer.checked_sub(if metadata { 8 } else { 0 })
        {
            return Err(invalid());
        }
        if metadata {
            let mut hash = zams_solve::FNV_OFFSET;
            let mut buf = [0; 8192];
            for (offset, len) in [(0, data), (runs_offset, runs * 8)] {
                input.seek(SeekFrom::Start(offset))?;
                let mut remaining = len;
                while remaining > 0 {
                    let n = remaining.min(buf.len() as u64) as usize;
                    input.read_exact(&mut buf[..n])?;
                    hash = zams_solve::fnv1a(hash, &buf[..n]);
                    remaining -= n as u64;
                }
            }
            for word in [index, rows, runs] {
                hash = zams_solve::fnv1a(hash, &word.to_le_bytes());
            }
            if bytes::<8>(&mut input)? != hash.to_le_bytes() {
                return Err(invalid());
            }
        }
        Ok(Self {
            input,
            labels,
            physical_columns,
            group_size,
            rows,
            groups,
            index,
            data,
            runs_offset,
            checksum_size,
            runs,
        })
    }
    pub fn labels(&self) -> &[String] {
        &self.labels
    }
    /// Sweep axes precede the independent variable and may share its label.
    pub fn time_column(&self) -> Result<usize> {
        self.labels
            .iter()
            .rposition(|s| s == "time_s")
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing time_s column"))
    }
    pub fn rows(&self) -> u64 {
        self.rows
    }
    pub fn run_count(&self) -> u64 {
        self.runs
    }

    /// A checksummed internal root may certify that every sample is finite.
    /// Older writers left its byte count at zero. A single leaf has no such field.
    pub fn certifies_finite_samples(&mut self, column: usize) -> Result<bool> {
        if column >= self.labels.len() {
            return Err(invalid());
        }
        Ok(self.checksum_size != 0 && self.groups > 1 && self.entry(column, 1)?.size == 1)
    }

    fn entry(&mut self, column: usize, node: u64) -> Result<Leaf> {
        let column = self.physical_columns.as_ref().map_or(column, |m| m[column]);
        let pos = self.index
            + (ENTRY + self.checksum_size) as u64
                * (column as u64 * (2 * self.groups - 1) + node - 1);
        self.input.seek(SeekFrom::Start(pos))?;
        let b: [u8; ENTRY] = bytes(&mut self.input)?;
        if self.checksum_size != 0 && bytes::<CHECKSUM>(&mut self.input)? != checksum(&b) {
            return Err(invalid());
        }
        Ok(Leaf {
            offset: u64::from_le_bytes(b[..8].try_into().unwrap()),
            size: u32::from_le_bytes(b[8..12].try_into().unwrap()),
            bounds: Bounds(
                f64::from_le_bytes(b[12..20].try_into().unwrap()),
                f64::from_le_bytes(b[20..].try_into().unwrap()),
            ),
        })
    }
    fn encoded(&mut self, column: usize, group: u64) -> Result<Vec<u8>> {
        let leaf = self.entry(column, self.groups + group)?;
        let rows = (self.rows - group * self.group_size).min(self.group_size) as usize;
        if leaf.offset < self.data
            || u64::from(leaf.size) > self.index.saturating_sub(leaf.offset)
            || leaf.size as usize > 1 + rows * 8 + self.checksum_size
            || leaf.size as usize <= self.checksum_size
        {
            return Err(invalid());
        }
        self.input.seek(SeekFrom::Start(leaf.offset))?;
        let mut block = vec![0; leaf.size as usize];
        self.input.read_exact(&mut block)?;
        let (data, hash) = block.split_at(block.len() - self.checksum_size);
        if !hash.is_empty() && hash != checksum(data) {
            return Err(invalid());
        }
        block.truncate(block.len() - self.checksum_size);
        Ok(block)
    }

    fn block(&mut self, column: usize, group: u64) -> Result<Vec<f64>> {
        let rows = (self.rows - group * self.group_size).min(self.group_size);
        codec::decode(&self.encoded(column, group)?, rows as usize)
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
        if row >= self.rows
            || other_row >= other.rows
            || col >= self.labels.len()
            || other_col >= other.labels.len()
        {
            return Err(invalid());
        }
        Ok(self.checksum_size != 0
            && other.checksum_size != 0
            && self.group_size == other.group_size
            && row % self.group_size == other_row % other.group_size
            && self.block_end(row) - row == other.block_end(other_row) - other_row
            && self.encoded(col, row / self.group_size)?
                == other.encoded(other_col, other_row / other.group_size)?)
    }

    fn validate(&self, column: usize, range: &Range<u64>) -> Result<()> {
        if column >= self.labels.len() || range.start > range.end || range.end > self.rows {
            Err(invalid())
        } else {
            Ok(())
        }
    }

    /// Decode exactly the requested sample interval of one column.
    pub fn samples(&mut self, column: usize, range: Range<u64>) -> Result<Vec<f64>> {
        self.validate(column, &range)?;
        let mut values = Vec::new();
        let mut i = range.start;
        while i < range.end {
            let block = self.block(column, i / self.group_size)?;
            let offset = (i % self.group_size) as usize;
            let count = (range.end - i).min((block.len() - offset) as u64);
            values.extend_from_slice(&block[offset..offset + count as usize]);
            i += count;
        }
        Ok(values)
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
        if run >= self.runs {
            return Err(invalid());
        }
        self.input
            .seek(SeekFrom::Start(self.runs_offset + 8 * run))?;
        let first = u64::from_le_bytes(bytes(&mut self.input)?);
        let last = if run + 1 == self.runs {
            self.rows
        } else {
            u64::from_le_bytes(bytes(&mut self.input)?)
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
                    *self.block(col, mid)?.last().unwrap()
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
            let left = first.saturating_sub(base) as usize;
            let right = (last - base).min(size) as usize;
            let block = self.block(col, lo)?;
            Ok(base + left as u64 + block[left..right].partition_point(|&v| before(v)) as u64)
        };
        Ok(bound(start, false)?..bound(end, true)?)
    }
}
