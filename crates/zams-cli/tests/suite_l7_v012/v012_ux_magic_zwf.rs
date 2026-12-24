use std::{fs, process::Command};
use zams_solve::{fnv1a, FNV_OFFSET};

#[path = "../support/test_dir.rs"]
mod test_dir;

#[test]
fn native_wave_and_checkpoint_require_the_zams_headers() {
    let dir = test_dir::create("zams magic");
    fs::write(
        dir.join("bench.sp"),
        "DC rail\nV1 x 0 1\nR1 x 0 1k\n.tran 1n 10n\n.end\n",
    )
    .unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(args)
            .output()
            .unwrap()
    };
    let reject = |args: &[&str], reason: &str| {
        let out = run(args);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{out:?}"
        );
    };

    let sim = ["sim", "--netlist", "bench.sp", "--probe", "v(x)"];
    let save = [
        "--wave-out",
        "rail.zwf",
        "--save-at",
        "5n",
        "--save-state",
        "rail.ckpt",
    ];
    let saved = run(&[&sim[..], &save].concat());
    assert!(saved.status.success(), "{saved:?}");

    let path = dir.join("rail.zwf");
    let mut wave = fs::read(&path).unwrap();
    assert_eq!(&wave[..8], b"ZAMSWF2\0");
    let slice = ["wave", "query", "rail.zwf", "--probe", "v(x)"];
    let trace = run(&slice);
    assert!(
        trace.status.success() && !trace.stdout.is_empty(),
        "{trace:?}"
    );
    for magic in [b"XEZIMWF1", b"XEZIMWF2"] {
        wave[..8].copy_from_slice(magic);
        fs::write(&path, &wave).unwrap();
        reject(&slice, "expected ZAMSWF2");
    }

    let path = dir.join("rail.ckpt");
    let mut image = fs::read(&path).unwrap();
    let (body, tail) = image.split_last_chunk_mut::<8>().unwrap();
    assert_eq!(&body[..8], b"ZAMSCKP\0");
    assert_eq!(*tail, fnv1a(FNV_OFFSET, body).to_le_bytes());
    let restart = [&sim[..], &["--restart", "rail.ckpt"]].concat();
    let resumed = run(&restart);
    assert!(
        resumed.status.success() && !resumed.stdout.is_empty(),
        "{resumed:?}"
    );

    // The legacy header alone must prevent restart, even with a valid checksum.
    body[..8].copy_from_slice(b"XAMSCKP2");
    *tail = fnv1a(FNV_OFFSET, body).to_le_bytes();
    fs::write(path, image).unwrap();
    reject(&restart, "expected ZAMSCKP");
    fs::remove_dir_all(dir).unwrap();
}
