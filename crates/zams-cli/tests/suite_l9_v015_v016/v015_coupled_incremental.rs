//! A closed-loop SAR makes later SV drives depend on the restored analog prefix.
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};

const SV: &str = include_str!("../cosim/sar.sv");
const DECK: &str = include_str!("../cosim/sar.cir");
const MAP: &str = include_str!("../cosim/map.json");
const INC: &[&str] = &[
    "--incremental",
    "--incremental-dir",
    "cache",
    "--verify-cold",
];

struct Bench(PathBuf);
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Bench {
    fn new() -> Self {
        let b = Self(test_dir::create("coupled incremental"));
        b.write("sar.sv", SV);
        b.write("sar.sp", DECK);
        b.write("map.json", MAP);
        b
    }

    fn write(&self, file: &str, content: &str) {
        fs::write(self.0.join(file), content).unwrap();
    }

    fn command(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .args([
                "cosim",
                "sar.sp",
                "sar.sv",
                "--top",
                "sar",
                "--connect",
                "map.json",
                "--probe",
                "v(cmp)",
            ])
            .env_remove("ZAMS_DIGITAL_BIN")
            .env_remove("ZAMS_SV_BIN")
            .env_remove("XEZIM_SV_BIN");
        cmd
    }

    fn run(&self, args: &[&str]) -> Run {
        run(self
            .command()
            .args(["--digital-backend", "icarus"])
            .args(args))
    }

    fn outputs(&self) -> [Vec<u8>; 2] {
        ["cosim.zwf", "cosim.events"].map(|p| fs::read(self.0.join(p)).unwrap())
    }

    fn check_edit(&self) {
        let miss = self.run(INC);
        miss.check(false);
        let output = self.outputs();
        let hit = self.run(INC);
        hit.check(true);
        assert_eq!(self.outputs(), output);
        let cold = self.run(&[]);
        cold.same_results(&hit);
        assert_eq!(self.outputs(), output);
    }
}

struct Run {
    stdout: String,
    stderr: String,
}

fn run(cmd: &mut Command) -> Run {
    let out = cmd.output().unwrap();
    assert!(out.status.success(), "{cmd:?} {out:?}");
    Run {
        stdout: String::from_utf8(out.stdout).unwrap(),
        stderr: String::from_utf8(out.stderr).unwrap(),
    }
}

impl Run {
    fn metric(&self, name: &str) -> &str {
        self.stdout
            .lines()
            .find_map(|s| s.strip_prefix(name))
            .unwrap_or_else(|| panic!("missing {name}: {}", self.stdout))
    }

    fn check(&self, hit: bool) {
        assert!(
            self.stderr.contains(&format!(
                "cache_hit={hit} checkpoints_saved={} verify_cold_0_ulp=true",
                u8::from(!hit)
            )),
            "{}",
            self.stderr
        );
        let replayed: u64 = self.metric("exchanges_replay=").parse().unwrap();
        assert_eq!(replayed > 0, hit);
        assert!(replayed < self.metric("ipc_exchanges=").parse().unwrap());
        assert_eq!(self.stdout.matches("committed_trajectory_hash=").count(), 1);
    }

    fn same_results(&self, other: &Run) {
        for key in ["event_log_hash=", "committed_trajectory_hash=", "v(cmp) = "] {
            assert_eq!(self.metric(key), other.metric(key), "{key}");
        }
    }
}

#[test]
fn verified_prefix_matches_cold_and_invalidates_on_each_input_edit() {
    let b = Bench::new();
    b.check_edit();
    let original = b.outputs();
    b.write("sar.sv", &SV.replace("3'b100", "3'b110"));
    b.check_edit();
    assert_ne!(b.outputs(), original);
    b.write("sar.sp", &DECK.replace("0.68", "0.38"));
    b.check_edit();
    b.write("map.json", &MAP.replace("0.52", "0.55"));
    b.check_edit();
}

#[test]
fn bad_image_is_rebuilt_and_scalar_only_replay_keeps_recordings_private() {
    let b = Bench::new();
    let args = [
        "--mode",
        "sampled",
        "--incremental",
        "--verify-cold",
        "--no-wave",
        "--prefix-time",
        "19p",
    ];
    let first = b.run(&args);
    first.check(false);
    let dir = b.0.join(".zams/cosim");
    let path = fs::read_dir(dir).unwrap().next().unwrap().unwrap().path();
    let image = fs::read(&path).unwrap();
    assert!(image.starts_with(b"ZAMSCOSIMCKP5"));
    for tag in [b"ZAMSBRCKP1".as_slice(), b"ZAMSCKP\0", b"ZAMSWF2\0"] {
        assert!(image.windows(tag.len()).any(|s| s == tag));
    }
    fs::write(&path, &image[..image.len() / 2]).unwrap();
    b.run(&args).check(false);
    assert_eq!(fs::read(path).unwrap(), image);
    let hit = b.run(&args);
    hit.check(true);
    first.same_results(&hit);
    assert!(!b.0.join("cosim.zwf").exists());
    assert!(!b.0.join("cosim.events").exists());
}

#[cfg(unix)]
#[test]
fn changed_live_peer_rejects_matching_files_and_restarts_cold() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    b.write("peer", "#!/bin/sh\nset -eu\niverilog -g2012 -o \"$0.vvp\" \"$@\"\nexec vvp -n \"$0.vvp\" ${EXTRA-}\n");
    fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
    b.write(
        "sar.sv",
        &SV.replace("3'b100", r#"$test$plusargs("EDIT") ? 3'b110 : 3'b100"#),
    );
    let peer = |extra: &str| {
        run(b
            .command()
            .args(["--digital-backend", "sv-cmd", "--digital-bin", "./peer"])
            .args(INC)
            .env("EXTRA", extra))
    };
    let initial = peer("");
    initial.check(false);
    let changed = peer("+EDIT");
    changed.check(false);
    assert!(
        changed.stderr.contains("prefix diverged"),
        "{}",
        changed.stderr
    );
    assert_ne!(
        initial.metric("event_log_hash="),
        changed.metric("event_log_hash=")
    );
    peer("+EDIT").check(true);
}

#[test]
fn incompatible_incremental_options_are_diagnosed() {
    let b = Bench::new();
    for args in [
        &["--verify-cold"][..],
        &["--incremental-dir", "cache"],
        &["--incremental", "--restart", "saved"],
        &["--incremental", "--save-at", "1ps", "--save-state", "saved"],
        &["--incremental", "--sweep"],
    ] {
        let out = b.command().args(args).output().unwrap();
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("--incremental"),
            "{out:?}"
        );
    }
}

#[cfg(unix)]
#[test]
fn failed_cold_check_publishes_neither_mismatched_files_nor_checkpoint() {
    use std::os::unix::fs::PermissionsExt;
    let b = Bench::new();
    b.run(&[]);
    let original = b.outputs();
    // The first execution of this peer changes the drive. The independent
    // cold execution sees the original drive and must catch the difference.
    b.write(
        "peer",
        r#"#!/bin/sh
set -eu
iverilog -g2012 -o "$0.vvp" "$@"
if [ -f "$0.ran" ]; then exec vvp -n "$0.vvp"; fi
touch "$0.ran"
exec vvp -n "$0.vvp" +EDIT
"#,
    );
    fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
    b.write(
        "sar.sv",
        &SV.replace("3'b100", r#"$test$plusargs("EDIT") ? 3'b110 : 3'b100"#),
    );
    let peer = |args: &[&str]| {
        b.command()
            .args(["--digital-backend", "sv-cmd", "--digital-bin", "./peer"])
            .args(args)
            .output()
            .unwrap()
    };
    let mismatch = || {
        let out = peer(INC);
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr).contains("verify_cold_0_ulp=false"),
            "{out:?}"
        );
        assert!(out.stdout.is_empty(), "{out:?}");
        assert!(fs::read_dir(b.0.join("cache")).unwrap().next().is_none());
    };
    mismatch();
    assert_eq!(b.outputs(), original);

    // Seed the same edited prefix without verification, then let replay
    // agree with that prefix while the independent cold peer disagrees.
    fs::remove_file(b.0.join("peer.ran")).unwrap();
    let seed = peer(&INC[..3]);
    assert!(seed.status.success(), "{seed:?}");
    assert!(fs::read_dir(b.0.join("cache")).unwrap().any(|entry| entry
        .unwrap()
        .path()
        .extension()
        .is_some_and(|ext| ext == "ckpt")));
    fs::remove_file(b.0.join("peer.ran")).unwrap();
    let prior = b.outputs();
    mismatch();
    assert_eq!(b.outputs(), prior);
}

#[test]
fn include_edit_invalidates_even_if_the_wire_would_still_match() {
    let b = Bench::new();
    b.write("sar.sv", &format!("`include \"settings.svh\"\n{SV}"));
    b.write("settings.svh", "// initial settings\n");
    let args = &INC[..3];
    let first = b.run(args);
    assert!(first.stderr.contains("cache_hit=false"));
    assert!(first.stderr.contains("verify_cold_0_ulp=null"));
    let hit = b.run(INC);
    hit.check(true);
    first.same_results(&hit);
    b.write("settings.svh", "// edited settings\n");
    b.run(INC).check(false);
}
