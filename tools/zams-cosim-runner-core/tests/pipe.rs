use std::io::Write;
use std::process::{Command, Output, Stdio};

fn child(args: &[&str], commands: &str) -> Output {
    let mut process = Command::new(env!("CARGO_BIN_EXE_zams-cosim-runner-core"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    process
        .stdin
        .take()
        .unwrap()
        .write_all(commands.as_bytes())
        .unwrap();
    process.wait_with_output().unwrap()
}

#[test]
fn standalone_checkpoint_continues_across_processes() {
    let args = ["-s", "Dff", "--stdio"];
    let first = child(&args, "step rst_n=1 clk=1 d=42\nsave_state\nquit\n");
    assert!(first.status.success(), "{first:?}");
    let transcript = String::from_utf8(first.stdout).unwrap();
    let image = transcript
        .strip_prefix("outputs q=42\nstate ")
        .unwrap()
        .trim_end();
    // ZCR1 header, "DRIVE 0010101011 00101010", then the log checksum.
    assert_eq!(
        image,
        concat!(
            "5a43523120643535346339366134393764373334370a",
            "445249564520303031303130313031312030303130313031300a",
            "34353131353863323835343837356162",
        )
    );
    let next = child(
        &args,
        &format!("restore_state {image}\nstep d=17 clk=1\nstep clk=0\nstep clk=1\nstep rst_n=0\n"),
    );
    assert!(next.status.success(), "{next:?}");
    assert_eq!(
        next.stdout,
        b"outputs q=42\noutputs q=42\noutputs q=42\noutputs q=17\noutputs q=0\n"
    );
}

#[test]
fn bad_sense_fails_with_diagnostic_only_on_stderr() {
    let args = "-s Dff --event --stop 0 --a2d clk:1 --a2d rst_n:1 --a2d d:8 --d2a q:8";
    let result = child(&args.split_whitespace().collect::<Vec<_>>(), "00000000z0\n");
    assert!(!result.status.success());
    assert_eq!(result.stdout, b"ZAMS_COSIM 0\n");
    assert!(String::from_utf8(result.stderr)
        .unwrap()
        .contains("two-state"));
}
