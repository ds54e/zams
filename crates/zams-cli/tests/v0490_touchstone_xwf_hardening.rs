//! Black-box Touchstone checks and byte-level tests of the public XWF2 API.
#[path = "support/cold_cli.rs"]
mod cold_cli;

use cold_cli::Bench;
use std::{
    fs,
    io::{self, Cursor, Read, Seek, SeekFrom},
};
use zams_cli::xwf2::{Reader, Writer};
use zams_solve::{fnv1a, FNV_OFFSET};

const V2: &str = "[Version] 2.1
# Hz S RI
[Number of Ports] 2
[Two-Port Data Order] 12_21
[Number of Frequencies] 1
[Number of Noise Frequencies] 2
[Network Data]
10 0 0 .125 0 .5 0 0 0
[Noise Data]
1 2 .3 90 5
2 2 .3 90 5
[End]";

fn reject_network(b: &Bench, file: &str, data: &str, reason: &str) {
    fs::write(b.0.join(file), data).unwrap();
    fs::write(b.0.join("saved.csv"), "keep").unwrap();
    let result = b.run(
        &["sp", "step", file, "--stop", "1n", "--out", "saved.csv"],
        false,
    );
    assert_eq!(result.status.code(), Some(3), "{data}: {result:?}");
    assert!(result.stdout.is_empty());
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(err.contains(reason), "{data}: {err}");
    assert_eq!(b.text("saved.csv"), "keep");
    assert_eq!(b.text(file), data);
}

#[test]
fn malformed_options_values_and_frequency_grids_do_not_publish() {
    let b = Bench::new();
    for (data, reason) in [
        ("! no data", "empty Touchstone"),
        ("1 .5 0", "option line"),
        ("# Hz H RI\n1 0 0", "unsupported Touchstone option"),
        ("# Hz MHz S RI\n1 0 0", "repeated frequency unit"),
        ("# Hz S MA DB\n1 0 0", "repeated encoding"),
        ("# Hz S RI R\n1 0 0", "missing reference"),
        ("# Hz S RI R 0\n1 0 0", "reference resistance"),
        ("# Hz S RI R -50\n1 0 0", "reference resistance"),
        ("# Hz S RI R NaN\n1 0 0", "non-finite"),
        ("# Hz S RI R Inf\n1 0 0", "non-finite"),
        ("# Hz S RI\n1 0", "incomplete"),
        ("# Hz S RI\n1 0 0 0", "too many"),
        ("# Hz S RI\n-1 0 0", "nonnegative"),
        ("# Hz S RI\n1 .25 0\n1 .25 0", "strictly increasing"),
        ("# Hz S RI\n2 .25 0\n1 .25 0", "strictly increasing"),
        ("# GHz S RI\n1e308 0 0", "finite"),
        ("# Hz S RI\nNaN 0 0", "non-finite"),
        ("# Hz S RI\n1 0 -inf", "non-finite"),
        ("# Hz S MA\n1 -.25 0", "negative Touchstone magnitude"),
        ("# Hz S MA\n1 .25 NaN", "non-finite"),
        ("# Hz Z DB\n1 10000 90", "non-finite Touchstone magnitude"),
    ] {
        reject_network(&b, "bad.s1p", data, reason);
    }
}

#[test]
fn matrix_continuations_noise_and_v2_counts_are_distinct() {
    let b = Bench::new();
    let four = "# Hz S RI\n1 0 0 0 0 0 0 0 0 ! row one\n\
                .25 0 0 0 0 0 0 0\n0 0 0 0 0 0 0 0\n0 0 0 0 0 0 0 0";
    reject_network(&b, "bad.s4p", &four[..four.len() - 2], "incomplete");
    reject_network(&b, "bad.s2p", "# Hz S RI\n1 0 0 .5 0\n.5 0 0", "incomplete");
    let legacy = "# Hz S RI\n10 0 0 .5 0 .5 0 0 0\n1 3 .2 90 50";
    reject_network(
        &b,
        "bad.s2p",
        &format!("{legacy}\n2 1 .3 90"),
        "noise record",
    );
    for (from, to, reason) in [
        ("Ports] 2", "Ports] 4", "must match"),
        ("Frequencies] 1", "Frequencies] 1000000000", "16,000,000"),
        (
            "[Network Data]",
            "[Reference] 50 0\n[Network Data]",
            "reference resistance",
        ),
        (".5 0 0 0", ".5 0 0", "invalid number"),
        ("2 2 .3 90 5", "2 2 .3 90", "noise record"),
        ("2 2 .3 90 5", "", "frequency count"),
        ("2 2 .3 90 5", "1 2 .3 90 5", "noise frequencies"),
        ("[End]", "", "missing [End]"),
        ("[End]", "[End]\n3 2 .3 90 5", "after [End]"),
    ] {
        reject_network(&b, "bad.s2p", &V2.replace(from, to), reason);
    }
    for (file, data, gain) in [
        ("load.s1p", "\u{feff}#\r1 .25 -540", -0.25),
        ("load.s1p", "# Hz S DB\n0 -8000 -180", 0.),
        ("pad.s2p", legacy, 0.5),
        ("pad.s2p", V2, 0.5),
        ("pad.s4p", four, 0.25),
    ] {
        fs::write(b.0.join(file), data).unwrap();
        assert_gain(&b, file, gain);
    }
    fs::write(b.0.join("pad.s2p"), V2.replace("2.1", "2.0")).unwrap();
    assert_gain(&b, "pad.s2p", 0.5);
}

fn assert_gain(b: &Bench, file: &str, expected: f64) {
    let csv = b.ok(&["sp", "step", file, "--stop", "1n", "--points", "3"]);
    assert_eq!(csv.lines().count(), 4);
    for line in csv.lines().skip(1) {
        let gain: f64 = line.split_once(',').unwrap().1.parse().unwrap();
        assert!((gain - expected).abs() < 1e-14, "{csv}");
    }
}

#[test]
fn touchstone_outputs_cannot_replace_inputs() {
    let b = Bench::new();
    b.deck("P1 a 0\nY1 a 0 nport file=\"load.s1p\"\n.sp lin 2 1k 2k 0");
    let data = "# Hz S RI R 50\n1 .25 0\n";
    fs::write(b.0.join("load.s1p"), data).unwrap();
    let err = b.error(&["sp", "--netlist", "case.sp", "--touchstone", "./load.s1p"]);
    assert!(err.contains("also a deck input"), "{err}");
    #[cfg(unix)]
    {
        fs::hard_link(b.0.join("load.s1p"), b.0.join("alias.csv")).unwrap();
        let err = b.error(&[
            "sp",
            "step",
            "load.s1p",
            "--stop",
            "1n",
            "--out",
            "alias.csv",
        ]);
        assert!(err.contains("would overwrite"), "{err}");
        assert_eq!(b.text("alias.csv"), data);
    }
    assert_eq!(b.text("load.s1p"), data);
}

#[test]
fn one_and_four_threads_publish_identical_networks_and_waveforms() {
    let b = Bench::new();
    b.deck("P1 a 0\nP2 b 0\nRa a 0 150\nRb b 0 150\nRs a b 37.5\n.sp lin 9 1k 9k 0");
    for mode in ["RI", "MA", "DB"] {
        let export = |threads, file| {
            let csv = b.ok(&[
                "sp",
                "--netlist",
                "case.sp",
                "--threads",
                threads,
                "--touchstone",
                file,
                "--touchstone-format",
                mode,
            ]);
            let data = b.text(file);
            assert!(data.starts_with(&format!("# HZ S {mode} R 50\n")));
            assert_eq!(data.lines().count(), 10);
            assert_gain(&b, file, 0.5);
            (csv, data)
        };
        assert_eq!(export("1", "one.s2p"), export("4", "four.s2p"));
    }
    b.deck(
        ".step param load list 1k 2k 3k 4k\nV1 a 0 PWL(0 0 1u 2)\n\
        R1 a b 1k\nR2 b 0 {load}\n.tran 10n 1u\n.print tran v(b)",
    );
    let record = |threads, file| {
        b.ok(&[
            "sim",
            "--netlist",
            "case.sp",
            "--threads",
            threads,
            "--wave-out",
            file,
        ]);
        let bytes = fs::read(b.0.join(file)).unwrap();
        let mut r = Reader::open(Cursor::new(&bytes)).unwrap();
        assert_eq!(r.run_count(), 4);
        assert_eq!(r.time_window(3, 0., 0.).unwrap().count(), 1);
        bytes
    };
    assert_eq!(record("1", "one.xwf2"), record("4", "four.xwf2"));
}

// Two labels of six bytes and one byte. Recompute checksums in structural
// tests so that the reader actually reaches the length, run and codec checks.
const DATA: usize = 16 + 4 + 6 + 4 + 1;
const ENTRY: usize = 28 + 8;

fn wave(axis: &str, times: &[f64], runs: &[usize]) -> Vec<u8> {
    let mut image = Vec::new();
    let mut w = Writer::new(&mut image, &[axis.into(), "x".into()]).unwrap();
    for (i, &t) in times.iter().enumerate() {
        if runs.contains(&i) {
            w.start_run();
        }
        w.row(&[t, 3.]).unwrap();
    }
    w.finish().unwrap();
    image
}

fn word(image: &[u8], at: usize) -> usize {
    usize::try_from(u64::from_le_bytes(image[at..at + 8].try_into().unwrap())).unwrap()
}

fn rehash_metadata(image: &mut [u8]) {
    let footer = image.len() - 32;
    let hash_at = footer - 8;
    let runs = hash_at - 8 * word(image, footer + 16);
    let hash = fnv1a(FNV_OFFSET, &image[..DATA]);
    let hash = fnv1a(hash, &image[runs..hash_at]);
    let hash = fnv1a(hash, &image[footer..footer + 24]);
    image[hash_at..footer].copy_from_slice(&hash.to_le_bytes());
}

fn rehash(image: &mut [u8], at: usize, len: usize) {
    let end = at + len - 8;
    let hash = fnv1a(FNV_OFFSET, &image[at..end]);
    image[end..end + 8].copy_from_slice(&hash.to_le_bytes());
}

// A tiny file must fail before asking the input to fill a giant label buffer.
struct Tiny(Cursor<Vec<u8>>);
impl Read for Tiny {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        assert!(
            buf.len() <= self.0.get_ref().len(),
            "read {} bytes",
            buf.len()
        );
        self.0.read(buf)
    }
}
impl Seek for Tiny {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.0.seek(pos)
    }
}

#[test]
fn xwf2_truncation_magic_version_and_excessive_counts() {
    let file = wave("time_s", &[0., 1., 2.], &[]);
    let footer = file.len() - 32;
    for cut in 0..file.len() {
        assert!(
            Reader::open(Cursor::new(&file[..cut])).is_err(),
            "cut {cut}"
        );
    }
    for pos in [0, 6, 7, 20, footer - 8, footer + 24, footer + 31] {
        let mut bad = file.clone();
        bad[pos] ^= 1;
        assert!(Reader::open(Cursor::new(bad)).is_err(), "byte {pos}");
    }
    let mut invalid_utf8 = file.clone();
    invalid_utf8[20] = 0xff;
    rehash_metadata(&mut invalid_utf8);
    assert!(Reader::open(Cursor::new(invalid_utf8)).is_err());
    for (pos, value) in [
        (8, 0),
        (8, 1 << 20),
        (8, u32::MAX),
        (12, 0),
        (12, 8193),
        (12, u32::MAX),
        (16, 16 << 20),
        (16, u32::MAX),
    ] {
        let mut bad = file.clone();
        bad[pos..pos + 4].copy_from_slice(&value.to_le_bytes());
        rehash_metadata(&mut bad);
        assert!(
            Reader::open(Tiny(Cursor::new(bad))).is_err(),
            "{pos} {value}"
        );
    }
    for pos in [footer, footer + 8, footer + 16] {
        for value in [0, 1 << 61, u64::MAX] {
            let mut bad = file.clone();
            bad[pos..pos + 8].copy_from_slice(&value.to_le_bytes());
            assert!(Reader::open(Cursor::new(bad)).is_err(), "{pos} {value}");
        }
    }
    let mut empty = Reader::open(Cursor::new(wave("time_s", &[], &[]))).unwrap();
    assert_eq!(empty.run_rows(0).unwrap(), 0..0);
    assert!(empty.samples(0, 0..u64::MAX).is_err());
    assert!(empty.samples(usize::MAX, 0..0).is_err());
}

#[test]
fn directory_order_is_checked_across_buffers_and_in_older_recordings() {
    let starts: Vec<_> = (1..1026).collect();
    let file = wave("time_s", &[0.; 1026], &starts);
    let footer = file.len() - 32;
    let runs = footer - 8 - 1026 * 8;
    let mut r = Reader::open(Cursor::new(&file)).unwrap();
    assert_eq!(r.run_rows(1024).unwrap(), 1024..1025);
    for (i, value) in [(0, 1u64), (1024, 1023), (1024, 2), (1025, 1026)] {
        let mut bad = file.clone();
        let pos = runs + i * 8;
        bad[pos..pos + 8].copy_from_slice(&value.to_le_bytes());
        rehash_metadata(&mut bad);
        assert!(Reader::open(Cursor::new(&bad)).is_err());
        bad.drain(footer - 8..footer);
        bad[footer + 16..].copy_from_slice(b"XWF2FNV!");
        assert!(Reader::open(Cursor::new(bad)).is_err());
    }
}

#[test]
fn invalid_index_extrema_sizes_offsets_and_reused_blocks() {
    let file = wave("time_s", &[0.; 3], &[]);
    let tree = word(&file, file.len() - 32);
    for (field, bytes) in [
        (0, 0u64.to_le_bytes().to_vec()),
        (0, u64::MAX.to_le_bytes().to_vec()),
        (8, 8u32.to_le_bytes().to_vec()),
        (8, u32::MAX.to_le_bytes().to_vec()),
        (12, f64::NAN.to_le_bytes().to_vec()),
        (12, 1f64.to_le_bytes().to_vec()),
        (20, f64::INFINITY.to_le_bytes().to_vec()),
    ] {
        let mut bad = file.clone();
        let at = tree + field;
        bad[at..at + bytes.len()].copy_from_slice(&bytes);
        rehash(&mut bad, tree, ENTRY);
        let mut r = Reader::open(Cursor::new(bad)).unwrap();
        assert!(r.min_max(0, 0..3).is_err(), "{field}");
        assert!(r.samples(0, 0..1).is_err(), "{field}");
    }
    let mut bad = wave("time_s", &[0.; 8193], &[]);
    let first = word(&bad, bad.len() - 32) + ENTRY;
    bad.copy_within(first..first + ENTRY, first + ENTRY);
    let mut r = Reader::open(Cursor::new(bad)).unwrap();
    assert!(r.samples(0, 8191..8193).is_err());
}

#[test]
fn corrupt_and_short_blocks_cannot_pass_even_when_compared_with_themselves() {
    let file = wave("time_s", &[0.; 3], &[]);
    let tree = word(&file, file.len() - 32);
    // A constant block is one tag, one binary64 and one checksum.
    for (mode, size) in [(1, 16u32), (0, 17), (2, 17), (3, 17), (255, 17)] {
        let mut bad = file.clone();
        bad[DATA] = mode;
        rehash(&mut bad, DATA, size as usize);
        bad[tree + 8..tree + 12].copy_from_slice(&size.to_le_bytes());
        rehash(&mut bad, tree, ENTRY);
        let mut a = Reader::open(Cursor::new(&bad)).unwrap();
        let mut b = Reader::open(Cursor::new(&bad)).unwrap();
        assert!(a.samples(0, 0..1).is_err(), "mode {mode}");
        assert!(
            a.matching_blocks(0, 0, &mut b, 0, 0).is_err(),
            "mode {mode}"
        );
    }
    for pos in [DATA + 1, DATA + 9, tree + 28] {
        let mut bad = file.clone();
        bad[pos] ^= 1;
        let mut r = Reader::open(Cursor::new(bad)).unwrap();
        assert!(r.samples(0, 0..3).is_err());
    }
}

#[test]
fn invalid_times_cannot_silently_shorten_a_query_or_match() {
    let b = Bench::new();
    let mut writer = Writer::new(Vec::new(), &["time_s".into()]).unwrap();
    writer.row(&[0.]).unwrap();
    for t in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1.] {
        assert!(writer.row(&[t]).is_err());
        // Encode an unrestricted signal, then make it the time axis without
        // disturbing either the data block or the index checksums.
        let mut bad = wave("axis_s", &[0., t, 2.], &[]);
        bad[20..26].copy_from_slice(b"time_s");
        rehash_metadata(&mut bad);
        let mut r = Reader::open(Cursor::new(&bad)).unwrap();
        let mut p = Reader::open_projected(Cursor::new(&bad), &["time_s".into()]).unwrap();
        assert!(r.samples(0, 0..3).is_err(), "{t}");
        assert!(p.time_window(0, 0., 3.).is_err(), "{t}");
        assert!(r.matching_blocks(0, 0, &mut p, 0, 0).is_err(), "{t}");
        fs::write(b.0.join("bad.zwf"), &bad).unwrap();
        let out = b.run(
            &[
                "wave", "query", "bad.zwf", "--probe", "x", "--start", "0", "--end", "3",
            ],
            false,
        );
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("invalid XWF2"),
            "{out:?}"
        );
        assert!(out.stdout.is_empty(), "{out:?}");
    }
    writer.row(&[0.]).unwrap();
    writer.finish().unwrap();
}

#[test]
fn clock_reset_at_a_block_boundary_requires_a_new_run() {
    let mut times = vec![1.; 8193];
    times[8192] = 0.;
    for runs in [&[][..], &[8192][..]] {
        let mut file = wave("axis_s", &times, runs);
        file[20..26].copy_from_slice(b"time_s");
        rehash_metadata(&mut file);
        let mut r = Reader::open(Cursor::new(file)).unwrap();
        let values = r.samples(0, 8191..8193);
        if runs.is_empty() {
            assert!(values.is_err());
        } else {
            assert_eq!(values.unwrap(), [1., 0.]);
            assert_eq!(r.time_window(1, 0., 0.).unwrap(), 8192..8193);
        }
    }
}

#[test]
fn exact_ieee_samples_and_reencoded_bytes_across_groups_and_sweeps() {
    const ROWS: usize = 8201;
    let special = [
        0.,
        -0.,
        f64::from_bits(1),
        f64::MAX,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::from_bits(0x7ff0_0000_0000_0123),
        f64::from_bits(0xfff8_0000_0000_abcd),
    ];
    let labels = ["time_s", "time_s", "v(out)", "constant"].map(String::from);
    let rows: Vec<_> = (0..ROWS)
        .map(|i| {
            let tick = if i < 8190 { i } else { i - 8190 };
            [
                special[i % special.len()],
                (tick / 2) as f64 / 100.,
                special[(i + 1) % special.len()],
                -0.,
            ]
        })
        .collect();
    let encode = |rows: &[[f64; 4]]| {
        let mut file = Vec::new();
        let mut w = Writer::new(&mut file, &labels).unwrap();
        for (i, row) in rows.iter().enumerate() {
            if i == 8190 {
                w.start_run();
            }
            w.row(row).unwrap();
        }
        let len = w.snapshot_len();
        w.finish().unwrap();
        assert_eq!(file.len() as u64, len);
        file
    };
    let file = encode(&rows);
    let mut r = Reader::open(Cursor::new(&file)).unwrap();
    assert_eq!(r.labels(), labels);
    assert_eq!(r.time_column().unwrap(), 1);
    assert_eq!(r.rows(), ROWS as u64);
    assert_eq!(r.time_window(1, 0., 0.01).unwrap(), 8190..8194);
    let mut decoded = vec![[0.; 4]; ROWS];
    for col in 0..4 {
        let values = r.samples(col, 0..r.rows()).unwrap();
        assert_eq!(values.len(), ROWS);
        for (i, &v) in values.iter().enumerate() {
            assert_eq!(v.to_bits(), rows[i][col].to_bits(), "row {i}, column {col}");
            decoded[i][col] = v;
        }
    }
    assert_eq!(encode(&decoded), file);
}
