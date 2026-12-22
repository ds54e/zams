//! Offline checks for the optional Xschem integration.
#![forbid(unsafe_code)]

#[path = "support/test_dir.rs"]
mod test_dir;

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const ZAMS: &str = env!("CARGO_BIN_EXE_zams");

fn repo(path: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(path)
}

struct Workspace(PathBuf);

impl Workspace {
    fn new() -> Self {
        Self(test_dir::create("zams xschem"))
    }
}

impl Drop for Workspace {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[cfg(unix)]
fn launcher() -> Command {
    let mut cmd = Command::new(repo("integrations/xschem/zams-ngspice"));
    cmd.env("ZAMS_BIN", ZAMS).env_remove("ZAMS_NGSPICE_COMPAT");
    cmd
}

#[cfg(unix)]
#[test]
fn launcher_rejects_log_options_before_exec() {
    let dir = Workspace::new();
    for args in [
        &["-o", "foo.log"][..],
        &["-b", "input.spice", "--out", "foo.log"],
        &["-ofoo.log"],
        &["--out=foo.log"],
    ] {
        let result = launcher().current_dir(&dir.0).args(args).output().unwrap();
        assert_eq!(result.status.code(), Some(2), "{result:?}");
        let err = String::from_utf8(result.stderr).unwrap();
        assert!(err.contains("log") && err.contains("waveform"), "{err}");
        assert!(result.stdout.is_empty());
        assert!(!dir.0.join("foo.log").exists());
    }
}

#[cfg(unix)]
#[test]
fn launcher_preserves_help_and_version() {
    for flag in ["--help", "--version"] {
        let direct = Command::new(ZAMS)
            .env("ZAMS_NGSPICE_COMPAT", "1")
            .arg(flag)
            .output()
            .unwrap();
        assert!(direct.status.success(), "{direct:?}");
        let wrapped = launcher().arg(flag).output().unwrap();
        assert!(wrapped.status.success(), "{wrapped:?}");
        assert!(wrapped.stderr.is_empty(), "{wrapped:?}");
        assert!(!wrapped.stdout.is_empty());
        assert_eq!(wrapped.stdout, direct.stdout);
    }
}

#[cfg(unix)]
#[test]
fn launcher_sets_compat_and_preserves_arguments() {
    // The CLI's help text alone cannot tell us which environment it inherited.
    let output = launcher()
        .env("ZAMS_BIN", "sh")
        .env("ZAMS_NGSPICE_COMPAT", "0")
        .args([
            "-c",
            r#"printf '%s\n' "$ZAMS_NGSPICE_COMPAT" "$@""#,
            "probe",
            "two words",
            "",
            "*.spice",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    assert_eq!(output.stdout, b"1\ntwo words\n\n*.spice\n");
}

#[test]
fn tcl_registers_a_separate_simulator() {
    let hook = repo("integrations/xschem/xschem.tcl");
    let script = fs::read_to_string(&hook).unwrap();
    assert!(script.contains("[list zams-ngspice -b $N]"));
    assert!(!script.contains("set sim(spice,default)"));

    // Exercise deferred substitution and repeat sourcing when Tcl is installed.
    let dir = Workspace::new();
    let check = dir.0.join("check.tcl");
    fs::write(
        &check,
        r#"
        proc set_sim_defaults {} {}
        set sim(spice,n) 1
        set sim(spice,default) 0
        set sim(spice,0,cmd) {ngspice -b "$N"}
        source [lindex $argv 0]
        source [lindex $argv 0]
        if {$sim(spice,n) != 2 || $sim(spice,default) != 0 ||
            $sim(spice,0,cmd) ne {ngspice -b "$N"}} { error "changed simulator settings" }
        set N {my circuit.spice}
        if {[subst -nobackslashes $sim(spice,1,cmd)] ne [list zams-ngspice -b $N]} {
            error "incorrect batch arguments"
        }
    "#,
    )
    .unwrap();
    match Command::new("tclsh").arg(check).arg(hook).output() {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        result => {
            let output = result.unwrap();
            assert!(output.status.success(), "{output:?}");
        }
    }
}

fn run_transient(mut command: Command) {
    let dir = Workspace::new();
    let deck = dir.0.join("RC circuit.spice");
    fs::copy(repo("examples/xschem/transient.spice"), &deck).unwrap();
    let output = command.current_dir(&dir.0).arg(deck).output().unwrap();
    assert!(output.status.success(), "{output:?}");
    let raw = fs::read(dir.0.join("transient.raw")).unwrap();
    let marker = b"Binary:\n";
    let offset = raw.windows(marker.len()).position(|w| w == marker).unwrap();
    let header = std::str::from_utf8(&raw[..offset]).unwrap();
    for field in ["Plotname: Transient Analysis", "v(in)", "v(out)"] {
        assert!(header.contains(field), "missing {field}");
    }
    // Each 20 ns sample contains time, input and output. At one time
    // constant the capacitor should have charged to about 63% of 1 V.
    let (values, tail) = raw[offset + marker.len()..].as_chunks::<8>();
    let (samples, extra) = values.as_chunks::<3>();
    assert!(tail.is_empty() && extra.is_empty());
    assert_eq!(samples.len(), 501);
    let [_, _, out] = samples[50];
    let at_tau = f64::from_le_bytes(out);
    assert!((0.62..0.64).contains(&at_tau), "{at_tau}");
}

#[test]
fn transient_writes_raw_from_control_block() {
    let mut cmd = Command::new(ZAMS);
    cmd.args(["sim", "--netlist"]);
    run_transient(cmd);
}

#[cfg(unix)]
#[test]
fn launcher_enables_batch_mode_for_xschem() {
    let mut cmd = launcher();
    cmd.arg("-b");
    run_transient(cmd);
}

#[test]
fn inverter_requests_bsim3v3_without_a_pdk() {
    // Without a library, the missing descriptor identifies the selected model.
    let dir = Workspace::new();
    let output = Command::new(ZAMS)
        .current_dir(&dir.0)
        .args(["sim", "--netlist"])
        .arg(repo("examples/xschem/openrule1um_bsim3v3_inv.spice"))
        .output()
        .unwrap();
    assert!(!output.status.success());
    let err = String::from_utf8(output.stderr).unwrap();
    assert!(err.contains("unknown OSDI model bsim3v3"), "{err}");
    assert!(!dir.0.join("openrule1um_bsim3v3_inv.raw").exists());
}

#[test]
fn mos3_fails_before_writing_a_waveform() {
    let dir = Workspace::new();
    let deck = "Unsupported MOS3
V1 d 0 1
M1 d d 0 0 nch l=1u w=4u
.model nch NMOS LEVEL=3
.tran 1n 10n
.end
";
    fs::write(dir.0.join("mos3.spice"), deck).unwrap();
    let output = Command::new(ZAMS)
        .current_dir(&dir.0)
        .args(["sim", "--netlist", "mos3.spice", "--raw-out", "bad.raw"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    let err = String::from_utf8(output.stderr).unwrap();
    // Unsupported levels must fail model lookup, never fall back to MOS1.
    assert!(err.contains("unknown OSDI model nmos"), "{err}");
    assert!(output.stdout.is_empty());
    assert!(!dir.0.join("bad.raw").exists());
}
