use std::process::Command;

#[test]
fn runner_metadata_without_design() {
    let run = |arg: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_veryl-cosim"))
            .arg(arg)
            .output()
            .unwrap();
        assert!(out.status.success());
        String::from_utf8(out.stdout).unwrap()
    };
    for arg in ["-V", "--version"] {
        assert_eq!(run(arg).trim(), include_str!("../../../VERSION"));
    }
    let help = run("--help");
    for flag in ["-I", "-D", "-f", "--lang"] {
        assert!(help.contains(flag));
    }
}
