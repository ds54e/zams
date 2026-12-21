#[cfg(unix)]
use std::path::Path;
use std::{env, fs, io::Cursor, process::Command};
use zams_cli::fst::{
    Decl::{Scope, Upscope, Var},
    Kind::{Real, Vector, Wire},
    Writer,
};

#[path = "support/test_dir.rs"]
mod test_dir;

fn word(bytes: &[u8], at: usize) -> u64 {
    u64::from_be_bytes(bytes[at..at + 8].try_into().unwrap())
}

fn next_block(bytes: &[u8], at: usize) -> usize {
    at + 1 + usize::try_from(word(bytes, at + 1)).unwrap()
}

#[test]
fn fst_rejects_invalid_declarations_and_changes_before_advancing() {
    let mut out = Cursor::new(Vec::new());
    for declarations in [
        &[Upscope][..],
        &[Var("orphan", Wire)],
        &[Scope("top"), Var("open", Wire)],
        &[Scope("bad\0scope"), Var("a", Wire), Upscope],
        &[Scope("top"), Var("zero", Vector(0)), Upscope],
        &[Scope("top"), Var("reserved", Vector(u32::MAX)), Upscope],
    ] {
        assert!(Writer::new_scoped(&mut out, declarations.iter().copied()).is_err());
        assert_eq!(out.position(), 0);
    }
    let mut w = Writer::new(&mut out, &[("v", Real), ("trial", Vector(3))]).unwrap();
    assert!(w.row(100, &[0., 1.]).is_err());
    assert!(w.change_at(100, 1, 5.).is_err());
    assert!(w.change_vector_at(100, 0, b"101").is_err());
    assert!(w.change_vector_at(100, 2, b"101").is_err());
    for bad in [&b"01"[..], b"1011", b"0?1"] {
        assert!(w.change_vector_at(100, 1, bad).is_err());
    }
    w.change_vector_at(7, 1, b"10x").unwrap();
    assert!(w.change_vector_at(6, 1, b"000").is_err());
    w.change_vector_at(7, 1, b"z01").unwrap();
    w.change_vector_at(11, 1, b"000").unwrap();
    w.finish().unwrap();

    let b = out.into_inner();
    assert_eq!((word(&b, 9), word(&b, 17), word(&b, 41)), (7, 11, 1));
    let section = next_block(&b, next_block(&b, 330));
    // First value at t=7 in the frame, both t=7 events in the literal chain.
    let at = section + 33 + 3 + 8;
    assert_eq!(&b[at..at + 6], b"10x\x024\0");
    assert_eq!(&b[at + 6..at + 18], b"\x0110x\x01z01\x03000");
}

const SAMPLES: u64 = 130_000;
const T0: u64 = 7;

fn fst_trace(wide: &[String; 2], held: &str) -> Vec<u8> {
    let mut out = Cursor::new(Vec::new());
    let mut w = Writer::new_scoped(
        &mut out,
        [
            Scope("cosim"),
            Scope("analog"),
            Var("voltage", Real),
            Upscope,
            Scope("digital"),
            Var("ready", Vector(1)),
            Var("trial[2:0]", Vector(3)),
            Var("byte[7:0]", Vector(8)),
            Var("held[63:0]", Vector(64)),
            Var("wide[128:0]", Vector(129)),
            Upscope,
            Upscope,
        ],
    )
    .unwrap();
    w.change_at(T0, 0, 1.25).unwrap();
    w.change_vector_at(T0, 1, b"x").unwrap();
    w.change_vector_at(T0, 2, b"001").unwrap();
    w.change_vector_at(T0, 3, b"z101x010").unwrap();
    w.change_vector_at(T0, 4, "01".repeat(32).as_bytes())
        .unwrap();
    for i in 0..SAMPLES {
        let t = T0 + i;
        w.change_vector_at(t, 5, wide[(i % 2) as usize].as_bytes())
            .unwrap();
        if i == 100 {
            w.change_vector_at(t, 1, b"z").unwrap();
            w.change_vector_at(t, 2, b"1xz").unwrap();
            w.change_vector_at(t, 2, b"z01").unwrap();
            w.change_vector_at(t, 4, held.as_bytes()).unwrap();
        }
        if i == 70_000 {
            w.change_at(t, 1, 1.).unwrap();
            w.change_vector_at(t, 3, b"00000001").unwrap();
        }
    }
    w.change_vector_at(T0 + SAMPLES, 2, b"x10").unwrap();
    w.finish().unwrap();
    out.into_inner()
}

#[test]
fn fst_scoped_vectors_preserve_all_frames_and_decoded_events() {
    let wide = [
        format!("{}1", "01".repeat(64)),
        format!("z{}", "01xz".repeat(32)),
    ];
    let held = "x001101z".repeat(8);
    let b = fst_trace(&wide, &held);
    assert_eq!((word(&b, 41), word(&b, 49), word(&b, 57)), (3, 6, 6));
    let geom = next_block(&b, 330);
    assert_eq!(b[geom], 3);
    assert_eq!((word(&b, geom + 9), word(&b, geom + 17)), (7, 6));
    let mut section = next_block(&b, geom);
    assert_eq!(&b[geom + 25..section], &[0, 1, 3, 8, 64, 0x81, 1]);

    let initial = "01".repeat(32);
    let mut start = T0;
    let sections = word(&b, 65);
    assert!(sections >= 3);
    for _ in 0..sections {
        assert_eq!(b[section], 8);
        assert_eq!(word(&b, section + 9), start);
        let sample = start - T0;
        let mut frame = 1.25f64.to_le_bytes().to_vec();
        let (ready, trial, byte) = match sample {
            0..100 => ("x", "001", "z101x010"),
            100..70_000 => ("z", "z01", "z101x010"),
            _ => ("1", "z01", "00000001"),
        };
        frame.extend([ready, trial, byte].concat().as_bytes());
        frame.extend(if sample < 100 { &initial } else { &held }.as_bytes());
        frame.extend(wide[(sample % 2) as usize].as_bytes());
        let at = section + 33;
        // 213 bytes uncompressed, 213 bytes stored, six handles.
        assert_eq!(&b[at..at + 5], &[0xd5, 1, 0xd5, 1, 6]);
        assert_eq!(&b[at + 5..at + 5 + 213], frame);
        start = word(&b, section + 17);
        section = next_block(&b, section);
    }
    assert_eq!((section, start), (b.len(), T0 + SAMPLES));

    let dir = std::path::absolute(test_dir::create("fst vectors")).unwrap();
    let path = dir.join("trace.fst");
    fs::write(&path, &b).unwrap();
    let mut readers = Vec::new();
    #[cfg(unix)]
    if let Some(gtk) = gtk_reader(&dir) {
        let mut cmd = Command::new(gtk);
        cmd.arg(&path).arg(&held).arg(&wide[1]);
        readers.push(cmd);
    }
    if let Some(exe) = env::split_paths(&env::var_os("PATH").unwrap_or_default())
        .map(|dir| zams_cli::env_compat::executable_path(dir.join("fst2vcd")))
        .find(|exe| exe.is_file())
    {
        let mut cmd = Command::new(exe);
        cmd.arg(&path);
        readers.push(cmd);
    }
    if readers.is_empty() {
        assert_ne!(
            env::var("ZAMS_REQUIRE_FST_ORACLE").as_deref(),
            Ok("1"),
            "missing GTKWave reader"
        );
        eprintln!("skipping unavailable GTKWave reader");
    }
    for mut reader in readers {
        let output = reader.output().unwrap();
        assert!(
            output.status.success(),
            "{reader:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        check_vcd(std::str::from_utf8(&output.stdout).unwrap(), &wide, &held);
    }
    fs::remove_dir_all(dir).unwrap();
}

fn check_vcd(vcd: &str, wide: &[String; 2], held: &str) {
    let (header, data) = vcd.split_once("$enddefinitions $end").unwrap();
    let declarations = header
        .lines()
        .filter(|l| {
            l.starts_with("$scope ") || l.starts_with("$upscope ") || l.starts_with("$var ")
        })
        .collect::<Vec<_>>();
    assert_eq!(
        declarations,
        [
            "$scope module cosim $end",
            "$scope module analog $end",
            "$var real 64 ! voltage $end",
            "$upscope $end",
            "$scope module digital $end",
            "$var wire 1 \" ready $end",
            "$var wire 3 # trial[2:0] $end",
            "$var wire 8 $ byte[7:0] $end",
            "$var wire 64 % held[63:0] $end",
            "$var wire 129 & wide[128:0] $end",
            "$upscope $end",
            "$upscope $end",
        ]
    );
    let mut events = [vec![], vec![], vec![], vec![], vec![]];
    let mut tick = 0;
    let mut count = 0;
    for line in data
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('$'))
    {
        if let Some(t) = line.strip_prefix('#') {
            tick = t.parse().unwrap();
            continue;
        }
        let (value, id) = if line.starts_with(['b', 'r']) {
            line[1..].split_once(' ').unwrap()
        } else {
            line.split_at(1)
        };
        if id == "&" {
            assert_eq!(tick, T0 + count);
            assert_eq!(value, wide[(count % 2) as usize]);
            count += 1;
        } else {
            events[usize::from(id.as_bytes()[0] - b'!')].push((tick, value));
        }
    }
    assert_eq!(count, SAMPLES);
    assert_eq!(events[0], [(7, "1.25")]);
    assert_eq!(events[1], [(7, "x"), (107, "z"), (70_007, "1")]);
    assert_eq!(
        events[2],
        [(7, "001"), (107, "1xz"), (107, "z01"), (130_007, "x10")]
    );
    assert_eq!(events[3], [(7, "z101x010"), (70_007, "00000001")]);
    assert_eq!(events[4], [(7, "01".repeat(32).as_str()), (107, held)]);
}

// Use the same Verilator GTKWave sources and runtime-only libz fallback as
// tests/wave/fst.rs. Ask fstapi for VCD so both readers share all assertions.
#[cfg(unix)]
fn gtk_reader(dir: &Path) -> Option<std::path::PathBuf> {
    let gtk = Path::new("/usr/share/verilator/include/gtkwave");
    if !gtk.join("fstapi.c").is_file() {
        return None;
    }
    let src = dir.join("reader.c");
    fs::write(
        &src,
        r#"
#include "fstapi.h"
#include <string.h>
int main(int argc, char **argv) {
    void *r = fstReaderOpen(argv[1]);
    if (!r || fstReaderGetTimescale(r) != -15 || fstReaderGetScopeCount(r) != 3) return 1;
    // Use geometry alone before ProcessHier rebuilds the width table.
    // Handle 5 must come from the final frame, handle 6 from its change chain.
    char buf[130];
    for (int h = 5; h <= 6; h++) {
        char *value = fstReaderGetValueFromHandleAtTime(r, fstReaderGetEndTime(r), h, buf);
        if (!value || strcmp(value, argv[h - 3])) return h;
    }
    if (!fstReaderProcessHier(r, stdout)) return 2;
    fflush(stdout);
    fstReaderSetFacProcessMaskAll(r);
    if (!fstReaderIterBlocks(r, NULL, NULL, stdout)) return 3;
    fstReaderClose(r);
    return 0;
}
"#,
    )
    .unwrap();
    fs::write(
        dir.join("zlib.h"),
        r#"
#pragma once
#define Z_OK 0
#define Z_DATA_ERROR (-3)
typedef struct gzFile_s *gzFile;
gzFile gzopen(const char *, const char *);
gzFile gzdopen(int, const char *);
int gzread(gzFile, void *, unsigned);
int gzwrite(gzFile, const void *, unsigned);
int gzclose(gzFile);
unsigned long compressBound(unsigned long);
int compress2(unsigned char *, unsigned long *, const unsigned char *, unsigned long, int);
int uncompress(unsigned char *, unsigned long *, const unsigned char *, unsigned long);
"#,
    )
    .unwrap();
    let exe = dir.join("reader");
    let mut cc = Command::new("cc");
    if let Some(include) = env::var_os("ZAMS_ZLIB_INCLUDE").filter(|p| !p.is_empty()) {
        cc.arg("-idirafter").arg(include);
    }
    let status = cc
        .current_dir(gtk)
        .arg("-idirafter")
        .arg(dir)
        .args(["-I.", "-DFST_CONFIG_INCLUDE=\"fst_config.h\""])
        .arg(src)
        .args(["fstapi.c", "fastlz.c", "lz4.c", "-l:libz.so.1", "-o"])
        .arg(&exe)
        .status()
        .unwrap();
    assert!(status.success());
    Some(exe)
}
