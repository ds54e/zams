use crate::cold_cli::Bench;
use std::fs;

fn ripple(script: &str) -> Bench {
    let b = Bench::new();
    b.deck(&format!(
        "V1 a 0 sin(0 1 1k)
V2 out a sin(0 0.2 20k)
R1 out 0 1k
.control
{script}
.endc"
    ));
    b
}

fn check_ripple(out: &str) {
    let thd: f64 = out
        .split_once("thd_percent(v(out)) = ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    // The only non-fundamental tone is h20 at 0.2 V peak.
    assert!((thd - 20.).abs() < 0.001, "{out}");
    assert!(
        out.contains("h29(v(out))") && !out.contains("h30(v(out))"),
        "{out}"
    );
}

#[test]
fn nfreqs_counts_dc_and_bare_write_uses_rawfile() {
    let b = ripple(
        "set nfreqs=30
set rawfile=ripple.raw
tran 1u 3m
fourier 1k v(out)
write",
    );
    let out = b.ok(&["case.sp", "--threads", "1"]);
    check_ripple(&out);
    assert!(!b.0.join("rawspice.raw").exists());
    let raw = fs::read(b.0.join("ripple.raw")).unwrap();
    assert!(raw.starts_with(b"Title:"));
    assert_eq!(out, b.ok(&["case.sp", "--threads", "4"]));
    assert!(raw == fs::read(b.0.join("ripple.raw")).unwrap());
}

#[test]
fn late_count_and_unset_apply_to_the_same_transient() {
    let b = ripple(
        "tran 1u 3m
set nfreqs = 30
fourier 1k v(out)
unset nfreqs
fourier 1k v(out)",
    );
    let out = b.ok(&["case.sp"]);
    check_ripple(&out);
    assert_eq!(out.matches("h9(v(out))").count(), 2);
    assert_eq!(out.matches("h10(v(out))").count(), 1);
}

#[test]
fn expanded_count_with_late_fundamental() {
    let b = ripple(
        "set count=30
set nfreqs=$count
tran 1u 3m
set freq=1k
fourier $freq v(out)",
    );
    check_ripple(&b.ok(&["case.sp"]));
}

#[test]
fn rawfile_preserves_quoted_paths_explicit_writes_and_unset() {
    let b = ripple(
        "op
set rawfile=\"my output.raw\"
write
set rawfile=ignored.raw
write explicit.raw
unset rawfile
write",
    );
    b.ok(&["case.sp"]);
    for name in ["my output.raw", "explicit.raw", "rawspice.raw"] {
        assert!(fs::read(b.0.join(name)).unwrap().starts_with(b"Title:"));
    }
    assert!(!b.0.join("ignored.raw").exists());
}

#[test]
fn invalid_counts_and_parent_traversal_are_rejected() {
    for n in ["0", "1", "30.5", "1026", "bad"] {
        let b = ripple(&format!("set nfreqs={n}\nop"));
        assert!(b.error(&["case.sp"]).contains("nfreqs"));
        b.run(&["compat", "case.sp"], false);
    }
    let b = ripple("op\nset rawfile=../escape.raw\nwrite");
    assert!(b.error(&["case.sp"]).contains("invalid output filename"));
}

#[test]
fn expanded_unset_restores_default_fourier_count() {
    let b = ripple(
        "set key=nfreqs
set nfreqs=30
tran 1u 3m
unset $key
fourier 1k v(out)",
    );
    let out = b.ok(&["case.sp"]);
    assert!(
        out.contains("h9(v(out))") && !out.contains("h10(v(out))"),
        "{out}"
    );
}

#[test]
fn empty_explicit_write_preserves_existing_raw_files() {
    for (setup, file) in [("", "rawspice.raw"), ("set rawfile=keep.raw", "keep.raw")] {
        let b = ripple(&format!("op\n{setup}\nset f=\"\"\nwrite $f"));
        fs::write(b.0.join(file), "original").unwrap();
        assert!(b.error(&["case.sp"]).contains("invalid output filename"));
        assert_eq!(b.text(file), "original");
    }
}
