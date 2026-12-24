//! Release gate uses Wellen from the CI Python environment, outside Cargo.
#[path = "support/test_dir.rs"]
mod test_dir;
use std::{fs, path::Path, process::Command};
use zams_cli::fst::{Kind::Vector, Writer};

fn trace(dir: &Path) {
    let mut w = Writer::new(
        fs::File::create(dir.join("trace.fst")).unwrap(),
        &[("q", Vector(1)), ("bus", Vector(4))],
    )
    .unwrap();
    for (tick, q, bus) in [
        (0, "x", "10xz"),
        (7, "z", "0110"),
        (19, "1", "z01x"),
        (28, "0", "1010"),
    ] {
        w.change_vector_at(tick, 0, q.as_bytes()).unwrap();
        w.change_vector_at(tick, 1, bus.as_bytes()).unwrap();
    }
    w.finish().unwrap();
}

fn gtk(dir: &Path) -> Option<String> {
    if !cfg!(unix) {
        return None;
    }
    let Some(gtk) = [
        "/usr/share/verilator/include/gtkwave",
        "/usr/local/share/verilator/include/gtkwave",
    ]
    .into_iter()
    .map(Path::new)
    .find(|p| p.join("fstapi.c").is_file()) else {
        if std::env::var("CI").is_ok() || std::env::var("ZAMS_REQUIRE_FSTAPI").as_deref() == Ok("1")
        {
            panic!("install Verilator with fstapi");
        }
        return None;
    };
    let reader = dir.join("reader");
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/v0270_fst_surfer/reader.c");
    assert!(Command::new("cc")
        .current_dir(gtk)
        .args([
            "-I.",
            r#"-DFST_CONFIG_INCLUDE="fst_config.h""#,
            "fstapi.c",
            "fastlz.c",
            "lz4.c"
        ])
        .arg(src)
        .args(["-lz", "-o"])
        .arg(&reader)
        .status()
        .unwrap()
        .success());
    let out = Command::new(reader)
        .current_dir(dir)
        .arg("trace.fst")
        .output()
        .unwrap();
    assert!(out.status.success());
    Some(String::from_utf8(out.stdout).unwrap())
}

fn transitions(s: &str) -> Vec<&str> {
    let mut rows = s.lines().collect::<Vec<_>>();
    rows.sort_unstable();
    rows
}

#[test]
fn fstapi_decodes_every_transition() {
    let dir = test_dir::create("four-state");
    trace(&dir);
    if let Some(output) = gtk(&dir) {
        assert_eq!(
            transitions(&output),
            transitions("0 1 x\n0 2 10xz\n7 1 z\n7 2 0110\n19 1 1\n19 2 z01x\n28 1 0\n28 2 1010")
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
#[ignore = "release gate requires pywellen and fstapi"]
fn surfer_wellen_matches_fstapi() {
    let dir = test_dir::create("surfer");
    trace(&dir);
    let out = Command::new("python3")
        .current_dir(&dir)
        .args([
            "-c",
            r#"
from pywellen import Waveform
wave = Waveform("trace.fst")
for handle, name, width in [(1, "q", 1), (2, "bus", 4)]:
    path = "zams." + name
    changes = wave.get_signal_from_path(path).all_changes() if hasattr(wave, "get_signal_from_path") else wave[path].tv
    for t, value in changes:
        bits = format(value, f"0{width}b") if isinstance(value, int) else value.lower()
        print(t, handle, bits)
"#,
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let decoded = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        transitions(&decoded),
        transitions(&gtk(&dir).expect("install Verilator with fstapi"))
    );
    fs::remove_dir_all(dir).unwrap();
}
