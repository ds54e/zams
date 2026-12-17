use super::*;
use std::{env, path::Path};
use zams_cli::fst::{Kind, Writer as Fst};

#[cfg(unix)]
const GTK: &str = "/usr/share/verilator/include/gtkwave";

// Both fixtures declare a wire, a real and optionally a dense ramp.
#[cfg(unix)]
const READER: &str = r#"
#include "fstapi.h"
#include <string.h>
#include <stdlib.h>
static unsigned count[4], ramp;
static void change(void *p, uint64_t t, fstHandle h, const unsigned char *v) {
    if (h < 1 || h > 3) abort();
    if (ramp && h == 3) {
        double d;
        memcpy(&d, v, 8);
        if (t != count[h]++ || d != t) abort();
        return;
    }
    printf("%u %llu ", h, (unsigned long long)t);
    if (h == 1) printf("%c\n", *v);
    else { double d; memcpy(&d, v, 8); printf("%.17g\n", d); }
}
int main(int argc, char **argv) {
    void *r = fstReaderOpen(argv[1]);
    if (!r || fstReaderGetTimescale(r) != -15 ||
        strcmp(fstReaderGetVersionString(r), "zams") || *fstReaderGetDateString(r)) return 1;
    ramp = fstReaderGetMaxHandle(r) == 3 && fstReaderGetEndTime(r) == 839999;
    fstReaderSetFacProcessMaskAll(r);
    fstReaderIterBlocksSetNativeDoublesOnCallback(r, 1);
    if (!fstReaderIterBlocks(r, change, NULL, NULL)) return 2;
    if (ramp) {
        char buf[64];
        char *held = fstReaderGetValueFromHandleAtTime(r, fstReaderGetEndTime(r), 1, buf);
        if (!held || strcmp(held, "z") || count[3] != 840000) return 3;
    }
    fstReaderClose(r);
    return 0;
}
"#;

fn available(present: bool, name: &str) -> bool {
    if !present {
        assert!(
            env::var("ZAMS_REQUIRE_FST_ORACLE").as_deref() != Ok("1"),
            "missing {name}"
        );
        eprintln!("skipping unavailable FST oracle {name}");
    }
    present
}

#[cfg(not(unix))]
fn gtk() -> Option<PathBuf> {
    None
}

#[cfg(unix)]
fn gtk() -> Option<PathBuf> {
    // Reuse the reader across mutations, then drop its directory with the test thread.
    thread_local! {
        static BUILD: Option<Fixture> = build_gtk();
    }
    BUILD.with(|build| build.as_ref().map(|dir| dir.0.join("reader")))
}

#[cfg(unix)]
fn build_gtk() -> Option<Fixture> {
    if !available(
        Path::new(GTK).join("fstapi.c").is_file(),
        "GTKWave fstapi.c",
    ) {
        return None;
    }
    let dir = Fixture::new();
    let src = dir.0.join("reader.c");
    fs::write(&src, READER).unwrap();
    // Only the libz.so.1 ABI used by fstapi.c on runtime-only hosts.
    fs::write(
        dir.0.join("zlib.h"),
        r#"
#ifndef ZAMS_ZLIB_H
#define ZAMS_ZLIB_H
#define Z_OK 0
#define Z_DATA_ERROR (-3)
typedef struct gzFile_s *gzFile;
gzFile gzopen(const char *, const char *);
gzFile gzdopen(int, const char *);
int gzread(gzFile, void *, unsigned);
int gzwrite(gzFile, const void *, unsigned);
int gzclose(gzFile);
unsigned long compressBound(unsigned long);
int compress2(unsigned char *, unsigned long *,
              const unsigned char *, unsigned long, int);
int uncompress(unsigned char *, unsigned long *,
               const unsigned char *, unsigned long);
#endif
"#,
    )
    .unwrap();
    let mut cc = Command::new("cc");
    if let Some(include) = env::var_os("ZAMS_ZLIB_INCLUDE").filter(|p| !p.is_empty()) {
        cc.arg("-idirafter").arg(include);
    }
    let status = cc
        .current_dir(GTK)
        .arg("-idirafter")
        .arg(&dir.0)
        .args(["-I.", "-DFST_CONFIG_INCLUDE=\"fst_config.h\""])
        .arg(src)
        .args(["fstapi.c", "fastlz.c", "lz4.c", "-l:libz.so.1", "-o"])
        .arg(dir.0.join("reader"))
        .status()
        .unwrap();
    assert!(status.success());
    Some(dir)
}

fn inspect() -> Option<PathBuf> {
    let path = env::var_os("PATH").unwrap_or_default();
    let exe = ["ZAMS_FST_INSPECT", "FST_INSPECT"]
        .into_iter()
        .filter_map(env::var_os)
        .map(PathBuf::from)
        .chain(env::split_paths(&path).map(|dir| dir.join("fst-inspect")))
        .map(zams_cli::env_compat::executable_path)
        .find(|p| {
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                p.metadata()
                    .is_ok_and(|m| m.is_file() && m.permissions().mode() & 0o111 != 0)
            }
            #[cfg(not(unix))]
            p.is_file()
        });
    available(exe.is_some(), "fst-inspect");
    exe
}

fn read(exe: &Path, path: &Path) -> String {
    let o = Command::new(exe)
        .arg(path)
        .arg("--values")
        .output()
        .unwrap();
    assert!(
        o.status.success(),
        "{exe:?}: {:?} {}",
        o.status,
        String::from_utf8_lossy(&o.stderr)
    );
    String::from_utf8(o.stdout).unwrap()
}

fn check(path: &Path, wire: &str, real: &str, large: bool) {
    if let Some(exe) = gtk() {
        let dump = read(&exe, path);
        for (prefix, expected) in [("1 ", wire), ("2 ", real)] {
            let events = dump
                .lines()
                .filter_map(|l| l.strip_prefix(prefix))
                .map(|s| s.replace(' ', ":"))
                .collect::<Vec<_>>()
                .join(" ");
            assert_eq!(events, expected);
        }
    }
    if let Some(exe) = inspect() {
        let dump = read(&exe, path);
        let vars = dump.split("VAR\t").collect::<Vec<_>>();
        if large {
            assert!(vars[3].contains("events=840000\tfirst=@0:0\tlast=@839999:839999"));
        } else {
            assert!(vars[0].contains("start=5 end=35 timescale_exp=-15 var_count=2"));
        }
        for (var, name, expected) in [
            (vars[1], "zams.d(q)\tWire", wire),
            (vars[2], "zams.v(a)\tReal", real),
        ] {
            assert!(var.starts_with(name), "{var}");
            let events = var
                .lines()
                .filter_map(|l| l.strip_prefix("  @"))
                .map(|s| s.replace('\t', ":"))
                .collect::<Vec<_>>()
                .join(" ");
            assert_eq!(events, expected);
        }
    }
}

fn word(b: &[u8], i: usize) -> u64 {
    u64::from_be_bytes(b[i..i + 8].try_into().unwrap())
}

fn section_len(b: &[u8], i: usize) -> usize {
    usize::try_from(word(b, i)).unwrap()
}

fn vc(b: &[u8]) -> usize {
    assert_eq!(b[0], 0);
    assert_eq!(word(b, 1), 329);
    assert_eq!(b[330], 6);
    let geom = 331 + section_len(b, 331);
    assert_eq!(b[geom], 3);
    assert_eq!(&b[geom + 25..geom + 27], &[1, 0]);
    let pos = geom + 1 + section_len(b, geom + 1);
    assert_eq!(b[pos], 8);
    pos
}

#[test]
fn fst_dual_oracle_and_three_mutations() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["d(q)", "time_s", "v(a)"]);
    w.row(&[1., 0., 0.]).unwrap();
    w.start_run();
    for (i, bit) in [0., 2., 3., 1.].into_iter().enumerate() {
        w.row(&[
            bit,
            (5 + 10 * i) as f64 * 1e-15,
            if i == 3 { -3.5 } else { 1.25 },
        ])
        .unwrap();
    }
    w.finish().unwrap();
    let args = [
        "export", "a", "--format", "fst", "--out", "a.fst", "--run", "1",
    ];
    assert!(!f.run(&args[..6]).status.success());
    assert!(f.success(&args).is_empty());
    let path = f.0.join("a.fst");
    let b = fs::read(&path).unwrap();
    f.success(&args);
    assert_eq!(b, fs::read(&path).unwrap());
    let pos = vc(&b);
    let pack = pos + 33 + 3 + 9 + 1;
    assert_eq!(&b[pack..pack + 6], &[b'4', 0, 0, 17, 19, 6]);
    let times = b.len() - 24 - 4;
    assert_eq!(&b[times..times + 4], &[5, 10, 10, 10]);
    let wire = "5:0 15:x 25:z 35:1";
    let real = "5:1.25 25:1.25 35:-3.5";
    check(&path, wire, real, false);

    // Mutate actual FST bytes. Each mutant must still parse in both readers
    // and produce exactly the predicted divergence from the source.
    let mut flip = b.clone();
    flip[pack + 2] ^= 2;
    fs::write(&path, flip).unwrap();
    check(&path, "5:1 15:x 25:z 35:1", real, false);
    let mut shift = b.clone();
    shift[times + 1..times + 3].copy_from_slice(&[11, 9]);
    fs::write(&path, shift).unwrap();
    check(&path, "5:0 16:x 25:z 35:1", real, false);

    // Replace only the last chain by its raw endpoints, omitting the anchor.
    let index = times - 8 - section_len(&b, times - 8);
    let mut dropped = b[..pack + 6].to_vec();
    dropped.extend([0, 1]);
    dropped.extend(1.25f64.to_le_bytes());
    dropped.push(7);
    dropped.extend((-3.5f64).to_le_bytes());
    dropped.extend(&b[index..]);
    let len = (dropped.len() - pos - 1) as u64;
    dropped[pos + 1..pos + 9].copy_from_slice(&len.to_be_bytes());
    dropped[pos + 25..pos + 33].copy_from_slice(&22u64.to_be_bytes());
    fs::write(&path, dropped).unwrap();
    check(&path, wire, "5:1.25 35:-3.5", false);
}

#[test]
fn fst_section_boundary_preserves_held_state_and_anchor() {
    let f = Fixture::new();
    let path = f.0.join("large.fst");
    let mut w = Fst::new(
        File::create(&path).unwrap(),
        &[
            ("d(q)", Kind::Wire),
            ("v(a)", Kind::Real),
            ("r(b)", Kind::Real),
        ],
    )
    .unwrap();
    for i in 0..840000 {
        w.row(i, &[3., if i < 838860 { 4. } else { 5. }, i as f64])
            .unwrap();
    }
    w.finish().unwrap();
    let b = fs::read(&path).unwrap();
    let a = vc(&b);
    assert_eq!(word(&b, 65), 2);
    let second = a + 1 + section_len(&b, a + 1);
    assert_eq!(word(&b, a + 17), 838859);
    assert_eq!(word(&b, second + 9), word(&b, a + 17));
    assert_eq!(&b[second + 33..second + 37], &[17, 17, 3, b'z']);
    assert_eq!(&b[second + 37..second + 45], &4f64.to_le_bytes());
    check(&path, "0:z", "0:4 838859:4 838860:5", true);
}

#[test]
fn xwf2_to_fst_preserves_binary_control_bytes_and_wide_ticks() {
    let f = Fixture::new();
    let input = "µ samples.xwf2";
    let output = "µ trace.fst";
    // CR, LF and DOS EOF are ordinary bytes in the binary sample.
    let payload = [0x0d, 0x0a, 0x1a, 0, 0, 0, 0xf0, 0x3f];
    let tick = 0x1_1a0d_0a00_u64;
    let mut w = f.writer(input, &["v(µ)", "time_s", "d(q)"]);
    w.row(&[f64::from_le_bytes(payload), tick as f64 * 1e-15, 3.])
        .unwrap();
    w.finish().unwrap();
    let bytes = fs::read(f.0.join(input)).unwrap();
    assert_eq!(&bytes[16..20], &5u32.to_le_bytes());
    let mut reader = zams_cli::xwf2::Reader::open(Cursor::new(bytes)).unwrap();
    assert_eq!(reader.labels()[0], "v(µ)");
    assert_eq!(reader.samples(0, 0..1).unwrap()[0].to_le_bytes(), payload);

    f.success(&[
        "export",
        input,
        "--format",
        "fst",
        "--probe",
        "d(q),v(µ)",
        "--out",
        output,
    ]);
    let fst = fs::read(f.0.join(output)).unwrap();
    assert_eq!((word(&fst, 9), word(&fst, 17)), (tick, tick));
    assert_eq!(&fst[25..33], &std::f64::consts::E.to_le_bytes());
    let frame = vc(&fst) + 36;
    assert_eq!(fst[frame], b'z');
    assert_eq!(&fst[frame + 1..frame + 9], &payload);
}

#[test]
fn fst_preserves_adjacent_femtoseconds_near_the_precision_limit() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "v(a)"]);
    let first = 2_251_799_813_684_833_u64;
    w.row(&[first as f64 * 1e-15, 0.]).unwrap();
    w.row(&[(first + 1) as f64 * 1e-15, 1.]).unwrap();
    w.finish().unwrap();
    f.success(&["export", "a", "--format", "fst", "--out", "a.fst"]);
    let bytes = fs::read(f.0.join("a.fst")).unwrap();
    assert_eq!(word(&bytes, 9), first);
    assert_eq!(word(&bytes, 17), first + 1);
}

#[test]
fn fst_requires_time_and_file_destination() {
    let f = Fixture::new();
    for axis in ["frequency_hz", "harmonic", "time_s"] {
        let mut w = f.writer("a", &[axis, "v(a)"]);
        w.row(&[0., 1.]).unwrap();
        w.finish().unwrap();
        for dest in ["-", "out.fst", "a"] {
            let o = f.run(&["export", "a", "--format", "fst", "--out", dest]);
            assert_eq!(o.status.success(), axis == "time_s" && dest == "out.fst");
            assert!(o.stdout.is_empty());
        }
        assert!(!f.run(&["export", "a", "--format", "fst"]).status.success());
    }
}

#[test]
fn fst_events_match_vcd_bits_and_only_anchor_before_a_voltage_slope() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "d(q)", "v(a)", "r(b)"]);
    let high = f64::from_bits(1f64.to_bits() + 1);
    for (i, bit) in [2., 2., 2., 3., 1., 1.].into_iter().enumerate() {
        w.row(&[
            i as f64 * 1e-14,
            bit,
            if i < 3 { high } else { -0. },
            if i < 3 { -0. } else { high },
        ])
        .unwrap();
    }
    w.finish().unwrap();
    let log = "#tick_fs=10\n0.0000000000000000\ta2d\tq\tx\n\
        0.0000000000000000\td2a_real\tb\t8000000000000000\n\
        2.4000000000000000\ta2d\tq\t0\n\
        2.4000000000000000\ta2d\tq\t1\n\
        2.4000000000000001\ta2d\tq\t0\n\
        2.5000000000000000\ta2d\tq\tz\n\
        3.0000000000000000\td2a_real\tb\t3ff0000000000001\n\
        3.c000000000000000\ta2d\tq\t1\n";
    fs::write(f.0.join("edges"), log).unwrap();
    let mut cmd = [
        "export", "a", "--events", "edges", "--format", "vcd", "--start", "5e-15", "--end",
        "4.5e-14",
    ];
    let vcd = String::from_utf8(f.success(&cmd)).unwrap();
    let mut expected = [vec![], vec![], vec![]];
    let mut time = 0;
    for line in vcd.lines().filter(|l| !l.starts_with('$')) {
        if let Some(t) = line.strip_prefix('#') {
            time = t.parse::<u64>().unwrap();
        } else if let Some(bit) = line.strip_suffix("s1") {
            expected[0].push((time, bit.as_bytes()[0] as u64));
        } else {
            let (r, h) = line[1..].split_once(" s").unwrap();
            expected[h.parse::<usize>().unwrap() - 1]
                .push((time, r.parse::<f64>().unwrap().to_bits()));
        }
    }
    assert_eq!(expected[1], [(5, high.to_bits()), (30, (-0f64).to_bits())]);
    // The only extra real point is the final held sample before the change.
    expected[1].insert(1, (20, high.to_bits()));
    assert_eq!(
        expected[0]
            .iter()
            .map(|&(_, b)| b as u8)
            .collect::<Vec<_>>(),
        b"x010z1"
    );
    cmd[5] = "fst";
    let export = |extra: &[&str]| f.run(&[&cmd[..], &["--out", "a.fst"], extra].concat());
    let out = export(&[]);
    assert!(out.status.success(), "{out:?}");
    let path = f.0.join("a.fst");
    let bytes = fs::read(&path).unwrap();
    assert_eq!((word(&bytes, 9), word(&bytes, 17)), (5, 45));
    fs::write(&path, b"previous export").unwrap();
    fs::write(
        f.0.join("edges"),
        format!("\u{feff}{}", log.replace('\n', "\r\n")),
    )
    .unwrap();
    let replaced = export(&[]);
    assert!(replaced.status.success(), "{replaced:?}");
    assert_eq!(bytes, fs::read(&path).unwrap());
    for (exe, gtk) in [(gtk(), true), (inspect(), false)] {
        let Some(exe) = exe else { continue };
        let dump = read(&exe, &path);
        let mut got = [vec![], vec![], vec![]];
        let mut h = 0;
        for line in dump.lines() {
            if line.starts_with("VAR") {
                h += 1;
                continue;
            }
            let pair = if gtk {
                let (handle, pair) = line.split_once(' ').unwrap();
                h = handle.parse().unwrap();
                pair
            } else if let Some(pair) = line.strip_prefix("  @") {
                pair
            } else {
                continue;
            };
            let (t, v) = pair.split_once([' ', '\t']).unwrap();
            let bits = if h == 1 {
                v.as_bytes()[0] as u64
            } else {
                v.parse::<f64>().unwrap().to_bits()
            };
            got[h - 1].push((t.parse::<u64>().unwrap(), bits));
        }
        assert_eq!(got, expected, "{dump}");
    }
    assert!(!export(&["--min-pulse-ps", "0.001"]).status.success());
    fs::write(f.0.join("edges"), log.replace("\tq\tz", "\tq\tx")).unwrap();
    assert!(!export(&["--probe", "v(a)"]).status.success());
    assert_eq!(bytes, fs::read(path).unwrap());
}

#[cfg(target_os = "linux")]
#[test]
fn fst_ten_million_rows_under_256_mib() {
    let f = Fixture::new();
    let mut w = f.writer("a", &["time_s", "d(q)", "v(a)"]);
    for i in 0..10_000_000 {
        w.row(&[i as f64 * 1e-12, 0., i as f64]).unwrap();
    }
    w.finish().unwrap();
    fs::write(f.0.join("edges"), "0.0000000000000000\td2a\tq\t0\n").unwrap();
    let mut child = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&f.0)
        .args([
            "wave", "export", "a", "--format", "fst", "--events", "edges", "--out", "a.fst",
        ])
        .spawn()
        .unwrap();
    let status = format!("/proc/{}/status", child.id());
    let mut peak = 0;
    while child.try_wait().unwrap().is_none() {
        if let Ok(s) = fs::read_to_string(&status) {
            if let Some(kib) = s.lines().find_map(|l| l.strip_prefix("VmHWM:")) {
                peak = peak.max(
                    kib.split_whitespace()
                        .next()
                        .unwrap()
                        .parse::<u64>()
                        .unwrap(),
                );
            }
        }
        std::thread::sleep(std::time::Duration::from_millis(5));
    }
    assert!(child.wait().unwrap().success());
    eprintln!("10M-row FST peak RSS {peak} KiB");
    assert!((1..=256 * 1024).contains(&peak));
    let mut header = [0; 73];
    File::open(f.0.join("a.fst"))
        .unwrap()
        .read_exact(&mut header)
        .unwrap();
    assert_eq!(word(&header, 17), 9_999_999_000);
    assert!(word(&header, 65) > 1);
}

#[test]
fn voltage_only_fst_clips_and_anchors_held_samples_without_events() {
    let f = Fixture::new();
    let mut w = f.writer("trace", &["time_s", "v(a)"]);
    for (fs, value) in [(0., 1.25), (20., 1.25), (30., -0.5), (50., 0.)] {
        w.row(&[fs * 1e-15, value]).unwrap();
    }
    w.finish().unwrap();
    let mut expected = Fst::new(
        File::create(f.0.join("expected")).unwrap(),
        &[("v(a)", Kind::Real)],
    )
    .unwrap();
    for (fs, value) in [(5, 1.25), (20, 1.25), (30, -0.5)] {
        expected.change_at(fs, 0, value).unwrap();
    }
    expected.time(45).unwrap();
    expected.finish().unwrap();
    let events = f.0.join("edges");
    let export = |dest| {
        f.run(&[
            "export", "trace", "--format", "fst", "--events", "edges", "--start", "5e-15", "--end",
            "4.5e-14", "--out", dest,
        ])
    };
    for (dest, log) in [("empty.fst", ""), ("header.fst", "#tick_fs=10\n")] {
        fs::write(&events, log).unwrap();
        let out = export(dest);
        assert!(out.status.success(), "{out:?}");
        let bytes = fs::read(f.0.join(dest)).unwrap();
        assert_eq!((word(&bytes, 9), word(&bytes, 17)), (5, 45));
        assert_eq!(bytes, fs::read(f.0.join("expected")).unwrap());
    }
    fs::write(
        events,
        "0.0000000000000000\td2a_real\ta\t3ff0000000000000\n",
    )
    .unwrap();
    let bad = export("bad.fst");
    assert!(
        !bad.status.success()
            && String::from_utf8_lossy(&bad.stderr).contains("unknown boundary pin")
    );
    assert!(!f.0.join("bad.fst").exists());
}

#[test]
fn compressed_xwf2_window_exports_compressed_fst_across_blocks() {
    let f = Fixture::new();
    let mut w = f.writer("dense", &["d(q)", "time_s", "v(a)"]);
    let mut wire = Vec::new();
    let mut real = Vec::new();
    let mut expected = Cursor::new(Vec::new());
    let mut fst = Fst::new(&mut expected, &[("d(q)", Kind::Wire), ("v(a)", Kind::Real)]).unwrap();
    // Place tick 20 on the first row of the second group.
    for i in 0..8172 {
        w.row(&[0., f64::from(i) * 1e-15, 0.]).unwrap();
    }
    w.start_run();
    for tick in 0..8192 {
        let bit = tick % 2;
        let voltage = if bit == 0 { 1.25 } else { -3.5 };
        w.row(&[bit as f64, tick as f64 * 1e-15, voltage]).unwrap();
        if (5..=35).contains(&tick) {
            wire.push(format!("{tick}:{bit}"));
            real.push(format!("{tick}:{voltage}"));
            fst.row(tick, &[bit as f64, voltage]).unwrap();
        }
    }
    w.finish().unwrap();
    fst.finish().unwrap();
    // Even one uncompressed full column would take 65536 bytes.
    assert!(fs::metadata(f.0.join("dense")).unwrap().len() < 65536);
    f.success(&[
        "export",
        "dense",
        "--run",
        "1",
        "--start",
        "4.5e-15",
        "--end",
        "35.5e-15",
        "--format",
        "fst",
        "--out",
        "dense.fst",
    ]);
    let path = f.0.join("dense.fst");
    let bytes = fs::read(&path).unwrap();
    assert_eq!(bytes, expected.into_inner());
    let pack = vc(&bytes) + 33 + 3 + 9 + 1;
    // LZ4 marker and uncompressed wire length (zero denotes a raw chain).
    assert_eq!(&bytes[pack..pack + 2], &[b'4', 31]);
    assert!(bytes.len() - pack < 31 * 9, "real chain was not compressed");
    check(&path, &wire.join(" "), &real.join(" "), false);
}
