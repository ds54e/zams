//! Scalar baseline checked against 888aaadf1dce. Keep the two small fixture
//! serializers independent of the production codec, block selection and framing.
use super::{lz4, Reader, Writer};
use crate::fst;
use std::io::{self, Cursor, Read, Seek, SeekFrom, Write};
use zams_solve::{fnv1a, FNV_OFFSET};

fn scalar_lz4(input: &[u8]) -> Vec<u8> {
    fn extra(out: &mut Vec<u8>, n: usize) {
        if let Some(n) = n.checked_sub(15) {
            out.extend(std::iter::repeat_n(255, n / 255));
            out.push(u8::try_from(n % 255).unwrap());
        }
    }
    let mut last = [None; 4096];
    let mut out = Vec::new();
    let (mut start, mut i) = (0, 0);
    while i + 12 <= input.len() {
        let key = u32::from_le_bytes(input[i..i + 4].try_into().unwrap());
        let slot = usize::try_from(key.wrapping_mul(2654435761) >> 20).unwrap();
        let prior = last[slot].replace(i);
        if let Some(p) = prior.filter(|&p| i - p <= 65535 && input[p..p + 4] == input[i..i + 4]) {
            let mut end = i + 4;
            while end < input.len() - 5 && input[end] == input[end - (i - p)] {
                end += 1;
            }
            let len = end - i - 4;
            out.push(u8::try_from(16 * (i - start).min(15) + len.min(15)).unwrap());
            extra(&mut out, i - start);
            out.extend(&input[start..i]);
            out.extend(u16::try_from(i - p).unwrap().to_le_bytes());
            extra(&mut out, len);
            start = end;
            i = end;
        } else {
            i += 1;
        }
    }
    out.push(u8::try_from(16 * (input.len() - start).min(15)).unwrap());
    extra(&mut out, input.len() - start);
    out.extend(&input[start..]);
    out
}

const LABELS: [&str; 4] = ["v", "constant", "decimal", "noise"];
type Row = [f64; 4];

fn rows(n: usize) -> Vec<Row> {
    let special = [
        (-0.0f64).to_bits(),
        0,
        1,
        0x7ff0000000000123,
        0xfff8000000004567,
        f64::INFINITY.to_bits(),
        f64::NEG_INFINITY.to_bits(),
        0x8000000000000001,
    ];
    let mut state = 37u64;
    (0..n)
        .map(|i| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            [
                f64::from_bits(special[i % special.len()]),
                f64::from_bits(0xfff800000000abcd),
                f64::from(u32::try_from(i + 1).unwrap()) / 100.,
                if i % 8192 == 0 {
                    -0.
                } else {
                    f64::from_bits(state)
                },
            ]
        })
        .collect()
}

fn scalar_block(values: &[f64], decimal: bool) -> Vec<u8> {
    let bits: Vec<_> = values.iter().map(|x| x.to_bits()).collect();
    if bits.iter().all(|&v| v == bits[0]) {
        return [&[1][..], &bits[0].to_le_bytes()].concat();
    }
    fn pack(deltas: &[u64]) -> Vec<u8> {
        let mut planes = Vec::new();
        for p in 0..8 {
            planes.extend(deltas.iter().map(|w| w.to_le_bytes()[p]));
        }
        scalar_lz4(&planes)
    }
    let mut xor = bits.clone();
    for i in 1..bits.len() {
        xor[i] ^= bits[i - 1];
    }
    let mut best = vec![2];
    best.extend(pack(&xor));
    // Only the hundredths column admits decimal coding. Other nonconstant
    // blocks start with negative zero or a time between decimal grid points.
    if decimal {
        let mut deltas = vec![1; values.len()];
        deltas[0] = (values[0] * 100.).round() as u64;
        let mut scaled = vec![3, 2];
        scaled.extend(pack(&deltas));
        if scaled.len() < best.len() {
            best = scaled;
        }
    }
    if best.len() > 1 + bits.len() * 8 {
        best = vec![0];
        best.extend(bits.into_iter().flat_map(u64::to_le_bytes));
    }
    best
}

// At most two groups. The second group adds a root per column.
fn baseline_xwf2<const N: usize>(rows: &[[f64; N]], labels: [&str; N], runs: &[u64]) -> Vec<u8> {
    assert!(N <= 128 && rows.len() <= 16384);
    fn entry<const N: usize>(
        out: &mut Vec<u8>,
        offset: u64,
        size: u32,
        values: &[[f64; N]],
        col: usize,
    ) {
        let begin = out.len();
        out.extend(offset.to_le_bytes());
        out.extend(size.to_le_bytes());
        let nums = values.iter().map(|r| r[col]).filter(|v| !v.is_nan());
        out.extend(
            nums.clone()
                .min_by(f64::total_cmp)
                .unwrap_or(f64::INFINITY)
                .to_le_bytes(),
        );
        out.extend(
            nums.max_by(f64::total_cmp)
                .unwrap_or(f64::NEG_INFINITY)
                .to_le_bytes(),
        );
        out.extend(fnv1a(FNV_OFFSET, &out[begin..]).to_le_bytes());
    }
    let mut out = b"ZAMSWF2\0".to_vec();
    out.extend(u32::try_from(N).unwrap().to_le_bytes());
    out.extend(8192u32.to_le_bytes());
    for name in labels {
        out.extend(u32::try_from(name.len()).unwrap().to_le_bytes());
        out.extend(name.as_bytes());
    }
    let schema = fnv1a(FNV_OFFSET, &out);
    let mut trees = [const { Vec::new() }; N];
    for (col, tree) in trees.iter_mut().enumerate() {
        if rows.len() > 8192 {
            let finite = rows.iter().all(|r| r[col].is_finite());
            entry(tree, 0, u32::from(finite), rows, col);
        }
    }
    for group in rows.chunks(8192) {
        for (col, tree) in trees.iter_mut().enumerate() {
            let values: Vec<_> = group.iter().map(|r| r[col]).collect();
            let block = scalar_block(&values, col == 2);
            entry(
                tree,
                out.len() as u64,
                u32::try_from(block.len() + 8).unwrap(),
                group,
                col,
            );
            out.extend(&block);
            out.extend(fnv1a(FNV_OFFSET, &block).to_le_bytes());
        }
    }
    let fields = [out.len() as u64, rows.len() as u64, runs.len() as u64]
        .map(u64::to_le_bytes)
        .concat();
    out.extend(trees.into_iter().flatten());
    let directory: Vec<_> = runs.iter().flat_map(|r| r.to_le_bytes()).collect();
    out.extend(&directory);
    out.extend(fnv1a(fnv1a(schema, &directory), &fields).to_le_bytes());
    out.extend(fields);
    out.extend(b"XWF2MET!");
    out
}

// One real signal, changing at every tick. This exercises both the hierarchy
// and value-chain calls to the shared compressor.
fn baseline_fst(rows: &[Row]) -> Vec<u8> {
    fn block(out: &mut Vec<u8>, kind: u8, body: &[u8]) {
        out.push(kind);
        out.extend((8 + body.len() as u64).to_be_bytes());
        out.extend(body);
    }
    let n = rows.len() as u64;
    let mut out = Vec::new();
    let mut header = vec![0; 8];
    header.extend((n - 1).to_be_bytes());
    header.extend(std::f64::consts::E.to_le_bytes());
    header.extend(
        [8u64 << 20, 1, 1, 1, 1]
            .into_iter()
            .flat_map(u64::to_be_bytes),
    );
    header.extend(b"\xf1zams");
    header.resize(321, 0);
    block(&mut out, 0, &header);
    let hierarchy = b"\xfe\0zams\0\0\x03\0v\0\x08\0\xff";
    let mut packed = (hierarchy.len() as u64).to_be_bytes().to_vec();
    packed.extend(scalar_lz4(hierarchy));
    block(&mut out, 6, &packed);
    let mut geometry = 1u64.to_be_bytes().repeat(2);
    geometry.push(0);
    block(&mut out, 3, &geometry);
    let mut body = [0, n - 1, 9 * n].map(u64::to_be_bytes).concat();
    body.extend([8, 8, 1]);
    body.extend(rows[0][0].to_le_bytes());
    body.extend([1, b'4']);
    let mut chain = Vec::new();
    for (i, r) in rows.iter().enumerate() {
        chain.push(if i == 0 { 1 } else { 3 });
        chain.extend(r[0].to_le_bytes());
    }
    let compressed = scalar_lz4(&chain);
    if compressed.len() < chain.len() {
        let mut size = chain.len();
        while size >= 128 {
            body.push(128 | u8::try_from(size % 128).unwrap());
            size /= 128;
        }
        body.push(u8::try_from(size).unwrap());
        body.extend(compressed);
    } else {
        body.push(0);
        body.extend(chain);
    }
    body.push(3);
    body.extend(1u64.to_be_bytes());
    body.push(0);
    body.extend(std::iter::repeat_n(1, rows.len() - 1));
    body.extend(n.to_be_bytes().repeat(3));
    block(&mut out, 8, &body);
    out
}

fn check_fst_bits(file: &[u8], rows: &[Row]) {
    let mut at = 330;
    for tag in [6, 3] {
        assert_eq!(file[at], tag);
        let size = u64::from_be_bytes(file[at + 1..at + 9].try_into().unwrap());
        at += 1 + usize::try_from(size).unwrap();
    }
    assert_eq!(file[at], 8);
    at += 9 + 24 + 3;
    assert_eq!(
        f64::from_le_bytes(file[at..at + 8].try_into().unwrap()).to_bits(),
        rows[0][0].to_bits()
    );
    at += 8 + 2;
    let mut size = 0usize;
    for shift in (0..usize::BITS).step_by(7) {
        let byte = file[at];
        at += 1;
        size |= usize::from(byte & 127) << shift;
        if byte < 128 {
            break;
        }
    }
    let payload = &file[at..file.len() - 24 - rows.len() - 8 - 1];
    let chain = if size == 0 {
        payload.to_vec()
    } else {
        lz4::decompress(payload, size).unwrap()
    };
    let (events, remainder) = chain.as_chunks::<9>();
    assert!(remainder.is_empty());
    assert_eq!(events.len(), rows.len());
    for (event, r) in events.iter().zip(rows) {
        assert_eq!(
            f64::from_le_bytes(event[1..].try_into().unwrap()).to_bits(),
            r[0].to_bits()
        );
    }
}

fn candidate(rows: &[Row]) -> (Vec<u8>, Vec<u8>) {
    let mut file = Vec::new();
    let mut writer = Writer::new(&mut file, &LABELS.map(String::from)).unwrap();
    for row in rows {
        writer.row(row).unwrap();
    }
    let len = writer.snapshot_len();
    writer.finish().unwrap();
    assert_eq!(len, file.len() as u64);
    let mut export = Cursor::new(Vec::new());
    let mut fst = fst::Writer::new(&mut export, &[("v", fst::Kind::Real)]).unwrap();
    for (i, row) in rows.iter().enumerate() {
        fst.row(i as u64, &row[..1]).unwrap();
    }
    fst.finish().unwrap();
    (file, export.into_inner())
}

#[test]
fn four_way_xwf2_and_fst_bytes_and_bits() {
    const LENGTHS: &[usize] = &[
        1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 128,
        129, 254, 255, 256, 269, 270, 271, 7281, 7282, 8191, 8192, 8193, 16383, 16384,
    ];
    four_way(LENGTHS, |n, baseline| {
        let input = rows(n);
        let (file, export) = if baseline {
            (baseline_xwf2(&input, LABELS, &[0]), baseline_fst(&input))
        } else {
            candidate(&input)
        };
        let mut reader = Reader::open(Cursor::new(&file)).unwrap();
        assert_eq!(reader.rows(), n as u64);
        for col in 0..LABELS.len() {
            for range in [0..n, n / 3..n - 1, n.saturating_sub(3)..n] {
                let values = reader
                    .samples(col, range.start as u64..range.end as u64)
                    .unwrap();
                assert_eq!(values.len(), range.len());
                for (v, r) in values.iter().zip(&input[range]) {
                    assert_eq!(v.to_bits(), r[col].to_bits());
                }
            }
        }
        check_fst_bits(&export, &input);
        (file, export)
    });
}

fn four_way(lengths: &[usize], job: fn(usize, bool) -> (Vec<u8>, Vec<u8>)) {
    assert!(lengths.len() >= 20);
    // The writers are serial. Distribute identical independent jobs over real
    // workers and compare by input length, regardless of completion order.
    let mut reference = std::collections::BTreeMap::new();
    for (baseline, threads) in [(true, 1), (true, 20), (false, 1), (false, 20)] {
        let barrier = std::sync::Barrier::new(threads);
        std::thread::scope(|scope| {
            let workers: Vec<_> = (0..threads)
                .map(|id| {
                    let barrier = &barrier;
                    scope.spawn(move || {
                        barrier.wait();
                        let mut results = Vec::new();
                        for &n in lengths.iter().skip(id).step_by(threads) {
                            let (file, export) = job(n, baseline);
                            results.push((n, file, export));
                        }
                        results
                    })
                })
                .collect();
            for worker in workers {
                for (n, file, export) in worker.join().unwrap() {
                    if baseline && threads == 1 {
                        reference.insert(n, (file, export));
                    } else {
                        let (x, f) = &reference[&n];
                        assert!(x == &file, "XWF2 mismatch for {n} rows at {threads}T");
                        assert!(
                            f == &export,
                            "second output mismatch for {n} rows at {threads}T"
                        );
                    }
                }
            }
        });
    }
}

#[test]
fn four_way_tiled_xwf2_snapshot_bytes_and_sample_bits() {
    // Two full tiles and one trailing column. The first time_s is a sweep
    // coordinate, the last is the independent axis with repeated timestamps.
    const WIDTH: usize = 33;
    const LENGTHS: &[usize] = &[
        8, 9, 14, 15, 16, 17, 23, 24, 25, 31, 32, 33, 63, 64, 65, 127, 128, 129, 8191, 8192, 8193,
        8209,
    ];
    four_way(LENGTHS, |n, baseline| {
        let mut labels = ["probe"; WIDTH];
        labels[0] = "time_s";
        labels[WIDTH - 1] = "time_s";
        let split = n / 2;
        let runs = [0, split as u64];
        let input: Vec<[f64; WIDTH]> = rows(n)
            .into_iter()
            .enumerate()
            .map(|(i, row)| {
                std::array::from_fn(|col| match col {
                    0..=3 => row[col],
                    32 => {
                        let tick = if i < split { i } else { i - split };
                        f64::from_bits(1f64.to_bits() + 1 + (tick / 2) as u64)
                    }
                    _ if i % 8192 == 0 => -0.,
                    _ => f64::from_bits(row[3].to_bits() ^ col as u64),
                })
            })
            .collect();
        let (file, snapshot) = if baseline {
            (
                baseline_xwf2(&input, labels, &runs),
                baseline_xwf2(&input[..n - 1], labels, &runs),
            )
        } else {
            let mut file = Vec::new();
            let mut snapshot = Vec::new();
            let mut w = Writer::new(&mut file, &labels.map(String::from)).unwrap();
            for (i, row) in input.iter().enumerate() {
                if i == split {
                    w.start_run();
                }
                if i == 1 {
                    for t in [0., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                        let mut bad = *row;
                        bad[WIDTH - 1] = t;
                        assert_eq!(
                            w.row(&bad).unwrap_err().kind(),
                            std::io::ErrorKind::InvalidInput
                        );
                    }
                }
                if i == n - 1 {
                    let len = w.snapshot_len();
                    w.out.flush().unwrap();
                    let source = w.out.get_ref().to_vec();
                    w.snapshot(Cursor::new(source), &mut snapshot).unwrap();
                    assert_eq!(snapshot.len() as u64, len);
                }
                w.row(row).unwrap();
            }
            w.finish().unwrap();
            (file, snapshot)
        };
        for (bytes, expected) in [(&file, &input[..]), (&snapshot, &input[..n - 1])] {
            let mut reader = Reader::open(Cursor::new(bytes)).unwrap();
            assert_eq!(reader.rows(), expected.len() as u64);
            for col in 0..WIDTH {
                let decoded = reader.samples(col, 0..reader.rows()).unwrap();
                assert_eq!(decoded.len(), expected.len());
                for (v, row) in decoded.iter().zip(expected) {
                    assert_eq!(v.to_bits(), row[col].to_bits());
                }
            }
            let mut projected =
                Reader::open_projected(Cursor::new(bytes), &["time_s".into()]).unwrap();
            let t = input[0][WIDTH - 1];
            assert_eq!(projected.time_window(0, t, t).unwrap(), 0..2);
            assert_eq!(
                projected.time_window(1, t, t).unwrap(),
                runs[1]..runs[1] + 2
            );
        }
        (file, snapshot)
    });
}

#[test]
fn slab_overflow_and_range_reservation_limits() {
    assert!(super::group_words(usize::MAX, 2).is_err());
    assert!(super::sample_buffer(u64::MAX).is_err());
    let initial = super::sample_buffer(1 << 27).unwrap();
    assert!(initial.capacity() <= 128 * 1024);
}

struct CountReads(Cursor<Vec<u8>>, usize);

impl Read for CountReads {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        self.1 += 1;
        self.0.read(dst)
    }
}

impl Seek for CountReads {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.0.seek(pos)
    }
}

#[test]
fn nonzero_single_run_origin_blocks_data_access() {
    let rows = [[0.], [1.], [2.]];
    let file = |start| baseline_xwf2(&rows, ["time_s"], &[start]);
    let mut bad = Reader::open(CountReads(Cursor::new(file(1)), 0)).unwrap();
    let mut good = Reader::open(CountReads(Cursor::new(file(0)), 0)).unwrap();
    let reads = bad.storage.input.1;
    assert_eq!(bad.labels(), ["time_s"]);
    assert!(bad.run_rows(0).is_err());
    assert!(bad.samples(0, 1..3).is_err());
    assert!(bad.min_max(0, 0..3).is_err());
    assert!(bad.certifies_finite_samples(0).is_err());
    assert!(good.matching_blocks(0, 0, &mut bad, 0, 0).is_err());
    assert_eq!(bad.storage.input.1, reads);
    assert!(Reader::open(Cursor::new(file(3))).is_err());
}

#[test]
fn single_group_reuse_is_lazy_and_capped_at_two_mib() {
    // Thirty-two incompressible columns fill 2 MiB before framing.
    let noise = rows(8192);
    for width in [31, 32] {
        let mut file = Vec::new();
        let mut w = Writer::new(&mut file, &vec!["x".into(); width]).unwrap();
        for row in &noise {
            w.row(&[row[3]; 32][..width]).unwrap();
        }
        w.finish().unwrap();
        let mut r = Reader::open(CountReads(Cursor::new(file), 0)).unwrap();
        assert!(r.storage.single_group.is_empty());
        assert_eq!((r.runs_offset - r.storage.data) <= 2 << 20, width == 31);
        let first = r.storage.input.1;
        for col in 0..2 {
            let v = r.samples(col, 1..2).unwrap();
            assert_eq!(v[0].to_bits(), noise[1][3].to_bits());
        }
        if width == 31 {
            assert_eq!(r.storage.input.1 - first, 1);
            assert!(r.storage.single_group.len() <= 2 << 20);
        } else {
            assert!(r.storage.single_group.is_empty());
        }
    }
}

#[test]
fn batched_leaf_reads_authenticate_each_entry_and_payload() {
    let groups = super::LEAF_BATCH + 2;
    let mut file = Vec::new();
    let mut w = Writer::new(&mut file, &["x".into()]).unwrap();
    for g in 0..groups {
        for _ in 0..8192 {
            w.row(&[g as f64]).unwrap();
        }
    }
    w.finish().unwrap();
    let mut r = Reader::open(CountReads(Cursor::new(file), 0)).unwrap();
    let first = r.storage.input.1;
    let values = r.samples(0, 8191..r.rows() - 1).unwrap();
    assert_eq!(r.storage.input.1 - first, groups + 2);
    assert!(r.storage.single_group.is_empty());
    assert_eq!(values.len(), groups * 8192 - 8192);
    for (i, v) in values.iter().enumerate() {
        assert_eq!(v.to_bits(), (i.div_ceil(8192) as f64).to_bits());
    }
    let index = usize::try_from(r.index).unwrap();
    let last = index + (2 * groups - 2) * 36;
    let file = r.storage.input.0.get_mut();
    let offset =
        usize::try_from(u64::from_le_bytes(file[last..last + 8].try_into().unwrap())).unwrap();
    let start = r.rows() - 2 * 8192;
    for bad in [last + 12, offset + 1] {
        r.storage.input.0.get_mut()[bad] ^= 1;
        assert!(r.samples(0, start..r.rows()).is_err());
        assert!(r.samples(0, start..start + 1).is_ok());
        r.storage.input.0.get_mut()[bad] ^= 1;
    }
}

#[test]
fn scalar_lz4_match_boundaries_and_reuse() {
    let mut scratch = lz4::Scratch::default();
    let mut packed = Vec::new();
    let mut decoded = Vec::new();
    let mut check = |input: &[u8]| {
        packed.clear();
        scratch.compress_into(input, &mut packed);
        assert_eq!(packed, scalar_lz4(input));
        lz4::decompress_into(&packed, input.len(), &mut decoded).unwrap();
        assert_eq!(decoded, input);
    };
    // Mismatches in each byte of the word scan, partial final repeats,
    // long extended lengths, and the last legal match start.
    for period in [1, 2, 3, 4, 7, 8, 9, 15, 16, 17, 255] {
        for len in (0..=40).chain([254, 255, 256, 269, 270, 271, 65535, 65536, 65537]) {
            let mut input: Vec<_> = (0..len)
                .map(|i| u8::try_from(i % period).unwrap())
                .collect();
            check(&input);
            input.extend(b"\xff1234567890123456");
            check(&input);
        }
    }
    for distance in [65534, 65535, 65536, 65537] {
        let mut input = b"ABCD".to_vec();
        input.resize(distance, 0);
        input.extend(b"ABCD12345678");
        check(&input);
    }
}
