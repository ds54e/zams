use std::fs::{self, File};
use std::io::Cursor;
use std::time::Instant;
use zams_cli::xwf2::{Reader, Writer};

#[test]
fn ranges_runs_and_ieee_payloads() {
    let mut file = Vec::new();
    let mut w = Writer::new(
        &mut file,
        &["time_s".into(), "value".into(), "scaled".into()],
    )
    .unwrap();
    let mut words = Vec::new();
    let mut state = 37u64;
    for i in 0..27_123 {
        if i == 13333 {
            w.start_run();
        }
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let bits = match i % 11 {
            0 => (-0f64).to_bits(),
            1 => 0,
            2 => 1,
            3 => f64::INFINITY.to_bits(),
            4 => 0x7ff0000000000abc,
            5 => 0xfff8000000000123,
            _ => state,
        };
        words.push(bits);
        let t = if i >= 13333 { i - 13333 } else { i };
        w.row(&[t as f64, f64::from_bits(bits), (i - 10000) as f64 / 100.])
            .unwrap();
    }
    w.finish().unwrap();
    let mut r = Reader::open(Cursor::new(&file)).unwrap();
    assert_eq!(r.time_window(1, 17., 22.).unwrap(), 13350..13356);
    assert_eq!(
        r.samples(1, 0..r.rows())
            .unwrap()
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>(),
        words
    );
    let scaled = r.samples(2, 0..r.rows()).unwrap();
    for (i, v) in scaled.into_iter().enumerate() {
        assert_eq!(v.to_bits(), ((i as f64 - 10000.) / 100.).to_bits());
    }
    let points = [0, 1, 5, 8191, 8192, 8193, 16384, 17000, 24576, 27122, 27123];
    for &a in &points {
        for &b in points.iter().filter(|&&b| b >= a) {
            let vals = words[a..b]
                .iter()
                .map(|&w| f64::from_bits(w))
                .filter(|v| !v.is_nan());
            let expected = vals
                .clone()
                .min_by(f64::total_cmp)
                .zip(vals.max_by(f64::total_cmp));
            assert_eq!(
                r.min_max(1, a as u64..b as u64)
                    .unwrap()
                    .map(|(x, y)| (x.to_bits(), y.to_bits())),
                expected.map(|(x, y)| (x.to_bits(), y.to_bits()))
            );
        }
    }
    assert!(Reader::open(Cursor::new(&file[..file.len() - 1])).is_err());
}

#[test]
fn full_scale_xwf2() {
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let path = std::env::temp_dir().join(format!("xwf2-scale-{}-{stamp}.xwf2", std::process::id()));
    let mut labels: Vec<_> = (0..1025).map(|i| i.to_string()).collect();
    labels[0] = "time_s".into();
    let mut w = Writer::new(File::create_new(&path).unwrap(), &labels).unwrap();
    let mut row: Vec<_> = (0..1025).map(f64::from).collect();
    for i in 0..1_000_000 {
        row[0] = f64::from(i);
        row[1] = f64::from(i % 1000) / 100.;
        w.row(&row).unwrap();
    }
    w.finish().unwrap();
    let size = path.metadata().unwrap().len();
    assert!(size <= 1_000_000_000);
    let start = Instant::now();
    let mut r = Reader::open(File::open(&path).unwrap()).unwrap();
    let range = r.time_window(0, 12345., 987654.).unwrap();
    assert_eq!(r.min_max(1, range.clone()).unwrap(), Some((0., 9.99)));
    assert_eq!(r.min_max(822, range.clone()).unwrap(), Some((822., 822.)));
    assert_eq!(r.min_max(0, range).unwrap(), Some((12345., 987654.)));
    let zoom = start.elapsed();
    eprintln!("8,200,000,000 raw bytes -> {size} file bytes; open + zoom {zoom:?}");
    assert!(zoom.as_secs_f64() < 0.05);
    for col in 0..1025 {
        let values = r.samples(col, 0..r.rows()).unwrap();
        assert_eq!(values.len(), 1_000_000);
        assert!(values.iter().enumerate().all(|(i, v)| {
            let expected = match col {
                0 => i as f64,
                1 => (i % 1000) as f64 / 100.,
                _ => col as f64,
            };
            v.to_bits() == expected.to_bits()
        }));
    }
    fs::remove_file(path).unwrap();
}

#[test]
fn rejects_length_preserving_corruption_in_constant_and_internal_bounds() {
    let mut file = Vec::new();
    let mut writer = Writer::new(&mut file, &["x".into()]).unwrap();
    for _ in 0..16384 {
        writer.row(&[3.]).unwrap();
    }
    writer.finish().unwrap();
    let footer = file.len() - 32;
    let tree = u64::from_le_bytes(file[footer..footer + 8].try_into().unwrap()) as usize;
    let header = 16 + 4 + 1;
    file[header + 1] ^= 1;
    let mut r = Reader::open(Cursor::new(&file)).unwrap();
    assert!(r.samples(0, 0..1).is_err());
    file[header + 1] ^= 1;
    file[tree + 12] ^= 1;
    let mut r = Reader::open(Cursor::new(&file)).unwrap();
    assert!(r.min_max(0, 0..16384).is_err());
}

#[test]
fn reads_original_checksum_free_layout() {
    let mut file = b"ZAMSWF2\0".to_vec();
    for field in [1u32, 8192, 1] {
        file.extend(field.to_le_bytes());
    }
    file.push(b'x');
    let offset = file.len() as u64;
    file.push(1); // Constant block
    file.extend(3_f64.to_le_bytes());
    let tree = file.len() as u64;
    file.extend(offset.to_le_bytes());
    file.extend(9_u32.to_le_bytes());
    file.extend(3_f64.to_le_bytes());
    file.extend(3_f64.to_le_bytes());
    for word in [0, tree, 2, 1] {
        file.extend(word.to_le_bytes());
    }
    file.extend(b"XWF2END!");
    let mut r = Reader::open(Cursor::new(file)).unwrap();
    assert_eq!(r.samples(0, 0..2).unwrap(), [3., 3.]);
    assert_eq!(r.min_max(0, 0..2).unwrap(), Some((3., 3.)));
}

#[test]
fn rejects_corrupt_schema_run_boundary_and_footer() {
    let mut file = Vec::new();
    let mut w = Writer::new(&mut file, &["time_s".into()]).unwrap();
    for run in 0..2 {
        w.start_run();
        w.row(&[0.]).unwrap();
        w.row(&[run as f64]).unwrap();
    }
    w.finish().unwrap();
    let footer = file.len() - 32;
    for offset in [20, footer - 16, footer + 8] {
        file[offset] ^= 1;
        assert!(Reader::open(Cursor::new(&file)).is_err());
        file[offset] ^= 1;
    }
    // Prior block-checksummed files used the same tree and a shorter trailer.
    file.drain(footer - 8..footer);
    let marker = file.len() - 8;
    file[marker..].copy_from_slice(b"XWF2FNV!");
    let mut r = Reader::open(Cursor::new(file)).unwrap();
    assert_eq!(r.samples(0, 0..4).unwrap(), [0., 0., 0., 1.]);
}

#[test]
fn crossing_search_prunes_an_entire_subtree_without_reading_its_leaves() {
    let mut file = Vec::new();
    let mut w = Writer::new(&mut file, &["time_s".into(), "x".into()]).unwrap();
    let rows = 8 * 8192;
    for i in 0..rows {
        w.row(&[i as f64, 1. + (i % 2) as f64]).unwrap();
    }
    w.finish().unwrap();

    // Leave both root bounds intact, but make every child of the probe
    // root unreadable. A search outside its extrema needs only the root.
    let footer = file.len() - 32;
    let tree = u64::from_le_bytes(file[footer..footer + 8].try_into().unwrap()) as usize;
    let entry_bytes = 36;
    let entries = 2 * 8 - 1;
    let probe_tree = tree + entries * entry_bytes;
    file[probe_tree + entry_bytes..probe_tree + entries * entry_bytes].fill(0);
    let mut r = Reader::open(Cursor::new(file)).unwrap();
    r.crossings(1, 0..rows, 0., |_, _, _| panic!("unexpected crossing"))
        .unwrap();
    assert!(r.crossings(1, 0..rows, 1.5, |_, _, _| Ok(())).is_err());
}
