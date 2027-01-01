//! Simulation output must leave special files and symlink targets intact.
#![forbid(unsafe_code)]
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

const DECK: &str = "divider\nV1 a 0 1\nR1 a 0 1k\n.tran 1n 2n\n.end\n";

fn simulate(dir: &Path, args: &[&str]) -> Output {
    fs::write(dir.join("input.sp"), DECK).unwrap();
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .env_remove("ZAMS_NGSPICE_COMPAT")
        .args(["sim", "input.sp", "--probe", "v(a)"])
        .args(args)
        .output()
        .unwrap()
}

#[cfg(unix)]
#[test]
fn json_and_wave_reject_fifos_and_symlinks() {
    reject_special_outputs(&["-o", "--wave-out"]);
}

#[cfg(unix)]
#[test]
fn save_state_rejects_fifos_and_symlinks() {
    reject_special_outputs(&["--save-state"]);
}

#[cfg(unix)]
fn reject_special_outputs(flags: &[&str]) {
    use std::os::unix::fs::{symlink, FileTypeExt};

    let dir = test_dir::create("publish-guards");
    let fifo = dir.join("pipe");
    assert!(Command::new("mkfifo")
        .arg(&fifo)
        .status()
        .unwrap()
        .success());
    fs::write(dir.join("target"), b"keep").unwrap();
    symlink("target", dir.join("link")).unwrap();
    symlink("missing", dir.join("dangling")).unwrap();

    let err = zams_cli::publish::regular_output_path(Path::new("/dev/null")).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
    for &flag in flags {
        for name in ["pipe", "link", "dangling"] {
            let err = zams_cli::publish::regular_output_path(&dir.join(name)).unwrap_err();
            assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
            let run = simulate(&dir, &[flag, name]);
            let err = String::from_utf8_lossy(&run.stderr);
            assert!(!run.status.success(), "{flag} {name}");
            assert!(err.contains("regular file") && err.contains(name), "{err}");
        }
        assert!(fifo.symlink_metadata().unwrap().file_type().is_fifo());
        assert_eq!(
            fs::read_link(dir.join("link")).unwrap(),
            Path::new("target")
        );
        assert_eq!(
            fs::read_link(dir.join("dangling")).unwrap(),
            Path::new("missing")
        );
        assert!(!dir.join("missing").exists());
        assert_eq!(fs::read(dir.join("target")).unwrap(), b"keep");
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 5);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[cfg(any(windows, target_os = "macos"))]
#[test]
fn case_variants_cannot_overwrite_input_or_another_output() {
    let dir = test_dir::create("publish-case");
    fs::write(dir.join("input.raw"), DECK).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .env_remove("ZAMS_NGSPICE_COMPAT")
        .args(["sim", "input.raw", "--probe", "v(a)", "-o", "INPUT.RAW"])
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success() && err.contains("overwrite input"),
        "{err}"
    );
    assert_eq!(fs::read_to_string(dir.join("input.raw")).unwrap(), DECK);
    assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
    fs::remove_file(dir.join("input.raw")).unwrap();

    for args in [
        ["-o", "out.csv", "--wave-out", "OUT.CSV"],
        ["-o", "out.json", "--save-state", "OUT.JSON"],
    ] {
        let run = simulate(&dir, &args);
        let err = String::from_utf8_lossy(&run.stderr);
        assert!(
            !run.status.success() && err.contains("overwrite input"),
            "{args:?} {err}"
        );
        assert_eq!(fs::read_to_string(dir.join("input.sp")).unwrap(), DECK);
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 1);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn json_and_wave_replace_regular_files_and_keep_json_stdout() {
    let dir = test_dir::create("publish-regular");
    let args = ["-o", "run.json", "--wave-out", "run.zwf"];
    for _ in 0..2 {
        let run = simulate(&dir, &args);
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        assert!(fs::read_to_string(dir.join("run.json"))
            .unwrap()
            .contains("\"tstop\""));
        assert!(dir.join("run.zwf").metadata().unwrap().len() > 0);
    }
    let run = simulate(&dir, &["--json"]);
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(String::from_utf8_lossy(&run.stdout).starts_with('{'));
    assert!(!dir.join("-").exists());
    fs::remove_dir_all(dir).unwrap();
}

#[cfg(unix)]
#[test]
fn rejects_a_link_created_between_preflight_and_publication() {
    use zams_cli::publish::{regular_output_path, replace_regular};

    let dir = test_dir::create("publish-late-link");
    let dest = regular_output_path(&dir.join("output")).unwrap();
    let staged = dir.join("staged");
    fs::write(&staged, b"report").unwrap();
    std::os::unix::fs::symlink("target", &dest).unwrap();
    let err = replace_regular(&staged, &dest).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
    assert_eq!(fs::read_link(dest).unwrap(), Path::new("target"));
    assert_eq!(fs::read(staged).unwrap(), b"report");
    fs::remove_dir_all(dir).unwrap();
}
