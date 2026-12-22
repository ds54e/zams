//! Boundary behavior observable through the CLI and real HDL peers.
#![cfg(unix)]
#![forbid(unsafe_code)]

#[path = "support/executable.rs"]
mod executable;
#[path = "support/test_dir.rs"]
mod test_dir;
#[path = "support/xezim.rs"]
mod xezim;

use std::{
    env, fs,
    os::unix::fs::{symlink, PermissionsExt},
    path::{Path, PathBuf},
    process::{Command, Output},
    time::{Duration, Instant},
};
use zams_cli::xwf2::Reader;

const DUT: &str = "module Top(input logic clk, output logic q);
    always_ff @(negedge clk) q <= 1'b1;
endmodule";
const VERYL: &str = "module Top (clk: input clock_negedge, q: output logic,) {
    always_ff (clk) { q = 1'b1; }
}";
struct Bench(PathBuf);

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Bench {
    fn new() -> Self {
        let b = Self(test_dir::create("cosim hardening"));
        b.write(
            "deck.sp",
            "initial edge\nVdd vdd 0 1\nVclk clk 0 0\nRload pad 0 1k\n.tran 1p 3p\n.end\n",
        );
        b.write("map.json", r#"{"sample_ps":1,"a2d":[{"port":"clk","node":"clk"}],"d2a":[{"port":"q","node":"pad"}]}"#);
        b.write("top.sv", DUT);
        b
    }

    fn write(&self, file: &str, data: impl AsRef<[u8]>) {
        fs::write(self.0.join(file), data).unwrap();
    }

    fn run(&self, backend: &str, flags: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .env_remove("ZAMS_DIGITAL_BIN")
            .env_remove("ZAMS_VERYL_RUNNER")
            .args([
                "cosim",
                "deck.sp",
                "--top",
                "Top",
                "--connect",
                "map.json",
                "--mode",
                "sampled",
                "--digital-backend",
                backend,
            ])
            .args(if backend == "veryl" {
                ["--veryl", "top.veryl"]
            } else {
                ["--sv", "top.sv"]
            })
            .args(flags)
            .output()
            .unwrap()
    }

    fn sv(&self, extra: &[&str]) -> Output {
        self.run("icarus", &[&["--sync", "sv"][..], extra].concat())
    }

    fn drives(&self) -> Vec<f64> {
        let mut wave = Reader::open(fs::File::open(self.0.join("cosim.xwf2")).unwrap()).unwrap();
        let q = wave.labels().iter().position(|p| p == "d(q)").unwrap();
        wave.samples(q, 0..wave.rows()).unwrap()
    }
}

fn success(out: Output) -> Vec<u8> {
    assert!(out.status.success(), "{out:?}");
    out.stdout
}

fn failure(out: Output) -> String {
    assert!(!out.status.success(), "{out:?}");
    String::from_utf8(out.stderr).unwrap()
}

#[test]
fn display_percent_c_preserves_non_utf8_bytes_in_sv_pipe() {
    let b = Bench::new();
    b.write(
        "top.sv",
        DUT.replace(
            "endmodule",
            r#"
    initial begin
        $display("temp=25%cC", 8'hB0);
        $display("%c", 8'hff);
    end
endmodule"#,
        ),
    );
    let stdout = success(b.sv(&[]));
    let expected = b"temp=25\xb0C\n\xff\n";
    assert!(
        stdout.windows(expected.len()).any(|w| w == expected),
        "{stdout:?}"
    );
}

#[test]
fn eof_before_termination_kills_hung_wrappers_and_reaps_each_protocol() {
    let b = Bench::new();
    for (protocol, start, reason) in [
        (None, "", "EOF"),
        (Some("v1"), "echo 'ZAMS_COSIM 0'; read -r sense", "EOF"),
        (Some("v2"), "", "EOF awaiting capabilities"),
        (Some("v2"), "echo 'ZAMS_COSIM_RUNNER_V2 4307'; read -r caps; read -r sense", "EOF awaiting Drive"),
        (None, "for tick in 0 1 2 3; do echo \"ZAMS_COSIM $tick\"; read -r sense; echo \"ZAMS_COSIM $tick 1\"; read -r ack; done", "timed out waiting"),
    ] {
        executable::write(&b.0.join("peer"), &format!(r#"#!/bin/sh
case "$1" in
  --protocol-v2) echo ZAMS_COSIM_RUNNER_V2; exit 0 ;;
  --protocol) echo ZAMS_COSIM_RUNNER_V1; exit 0 ;;
esac
{start}
exec 1>&-
sleep 30
"#)).unwrap();
        let mut args = vec!["--digital-bin", "./peer", "--sync", "sv"];
        if let Some(version) = protocol {
            args.extend(["--digital-protocol", version]);
        }
        let now = Instant::now();
        let err = failure(b.run("cmd", &args));
        assert!(now.elapsed() < Duration::from_secs(5), "{protocol:?} {err}");
        assert!(err.contains(reason), "{protocol:?} {err}");
        assert!(!b.0.join("cosim.xwf2").exists());
    }
}

#[test]
fn invalid_protocol_bytes_are_never_dut_output() {
    let b = Bench::new();
    executable::write(
        &b.0.join("peer"),
        "#!/bin/sh\nprintf 'ZAMS_COSIM 0 \\377\\n'\n",
    )
    .unwrap();
    let err = failure(b.run("cmd", &["--digital-bin", "./peer"]));
    assert!(err.contains("ASCII"), "{err}");
}

#[test]
fn restore_distinguishes_inaccessible_paths_corruption_and_replay_divergence() {
    let b = Bench::new();
    b.write("broken", b"truncated");
    for sync in ["sv", "auto"] {
        for path in [b.0.join("nonexistent"), env::temp_dir()] {
            let path = path.to_str().unwrap();
            let err = failure(b.run("icarus", &["--sync", sync, "--restore", path]));
            assert!(
                err.contains("COSIM-RESTORE-IO")
                    && err.contains(path)
                    && !err.contains("COSIM-RESTORE-DIVERGED"),
                "{err}"
            );
        }
        let err = failure(b.run("icarus", &["--sync", sync, "--restore", "broken"]));
        assert!(err.contains("COSIM-RESTORE-DIVERGED"), "{err}");
    }
    success(b.sv(&["--save-at", "1", "image"]));
    b.write("top.sv", DUT.replace("1'b1", "1'b0"));
    let err = failure(b.sv(&["--restore", "image"]));
    assert!(err.contains("COSIM-RESTORE-DIVERGED"), "{err}");
}

#[test]
fn executable_recordings_can_be_replaced_but_inputs_and_unrelated_files_are_protected() {
    let b = Bench::new();
    let traces = ["--vcd", "dump.vcd", "--fst", "dump.fst"];
    success(b.sv(&traces));
    for file in ["cosim.xwf2", "cosim.events", "dump.vcd", "dump.fst"] {
        fs::set_permissions(b.0.join(file), fs::Permissions::from_mode(0o755)).unwrap();
    }
    b.write("top.sv", DUT.replace("1'b1", "1'b0"));
    success(b.sv(&traces));
    assert_eq!(b.drives(), [0.; 4]);

    b.write("unrelated", b"other contents");
    symlink("cosim.xwf2", b.0.join("alias")).unwrap();
    for name in ["unrelated", "alias", "top.sv", "map.json", "deck.sp"] {
        let original = fs::read(b.0.join(name)).unwrap();
        let err = failure(b.sv(&["--wave-out", name]));
        assert!(err.contains("conflicting"), "{name}: {err}");
        assert_eq!(fs::read(b.0.join(name)).unwrap(), original);
    }
    // Even a file carrying valid recording magic is protected as an input.
    fs::copy(b.0.join("cosim.xwf2"), b.0.join("top.sv")).unwrap();
    assert!(failure(b.sv(&["--wave-out", "top.sv"])).contains("conflicting"));
}

fn runner(backend: &str) -> Option<PathBuf> {
    let name = format!("{backend}-cosim");
    let key = format!("ZAMS_{}_RUNNER", backend.to_uppercase());
    let local = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(format!("../../tools/zams-cosim-{backend}/target"));
    env::var_os(key)
        .map(PathBuf::from)
        .or_else(|| {
            [local.join("debug"), local.join("release")]
                .into_iter()
                .chain(env::split_paths(&env::var_os("PATH").unwrap_or_default()))
                .map(|dir| dir.join(&name))
                .find(|bin| bin.is_file())
        })
        .map(|bin| bin.canonicalize().unwrap())
}

#[test]
fn initial_low_matches_vpi_and_bom_sources_on_both_runner_protocols() {
    let b = Bench::new();
    success(b.run("icarus", &["--sync", "vpi"]));
    let reference = b.drives();
    assert_eq!(reference, [1.; 4]);
    if let Some(bin) = xezim::binary() {
        success(b.run(
            "xezim",
            &["--sync", "vpi", "--digital-bin", bin.to_str().unwrap()],
        ));
        assert_eq!(b.drives(), reference);
    }
    b.write("top.sv", format!("\u{feff}{DUT}"));
    b.write("top.veryl", format!("\u{feff}{VERYL}"));
    for backend in ["celox", "veryl"] {
        let Some(bin) = runner(backend) else {
            eprintln!("Skipping unavailable {backend}-cosim");
            continue;
        };
        for protocol in ["v1", "v2"] {
            success(b.run(
                backend,
                &[
                    "--digital-bin",
                    bin.to_str().unwrap(),
                    "--digital-protocol",
                    protocol,
                    "--digital-engine",
                    "interp",
                ],
            ));
            assert_eq!(b.drives(), reference, "{backend} {protocol}");
        }
    }
}
