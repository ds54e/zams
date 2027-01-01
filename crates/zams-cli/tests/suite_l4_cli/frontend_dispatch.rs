//! Exercise deck loading and dispatch through the public executable.
use std::{fs, path::Path, process::Command};

fn run(dir: &Path, args: &[&str], code: i32) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(code), "{args:?} {output:?}");
    String::from_utf8(output.stdout).unwrap()
}

fn direct(name: &str, deck: &str, options: &[&str], code: i32) -> String {
    let dir = super::scratch("frontend");
    fs::write(dir.join(name), deck).unwrap();
    let mut args = vec![name];
    args.extend_from_slice(options);
    let output = run(&dir, &args, code);
    fs::remove_dir_all(dir).unwrap();
    output
}

#[test]
fn spectre_measurements_are_directives_in_every_analysis() {
    for (source, analysis, probe, expected) in [
        (
            "dc=1",
            "dc dev=v1 start=0 stop=2 step=1",
            "dc vmax max v(in)",
            2.,
        ),
        (
            "mag=1",
            "ac start=1k stop=10k dec=1",
            "ac vmax max vm(in)",
            1.,
        ),
        (
            "type=sine ampl=1 freq=1M",
            "tran stop=1u step=0.25u",
            "tran vmax max v(in)",
            1.,
        ),
    ] {
        for keyword in [".meas", ".measure"] {
            let deck = format!("simulator lang=spectre\nv1 (in 0) vsource {source}\nr1 (in 0) resistor r=1k\na1 {analysis}\n{keyword} {probe}\n");
            let report = super::json::parse(&direct("a.scs", &deck, &["--json"], 0));
            let runs = report["runs"].array();
            assert_eq!(runs.len(), 1);
            assert!((runs[0]["measurements"]["vmax"].number() - expected).abs() < 1e-8);
            direct("a.scs", &deck.replace("(in)", "(nosuchnode)"), &[], 3);
        }
    }
}
