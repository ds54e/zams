use std::collections::BTreeSet;
use std::process::{Command, Output};

#[test]
fn help_groups_the_commands_in_six_domains() {
    let help = success(&["--help"]);
    let groups: Vec<_> = help
        .split("\n\n")
        .skip(1)
        .take_while(|group| !group.starts_with("Run zams"))
        .collect();
    assert_eq!(groups.len(), 6);
    let mut seen = BTreeSet::new();
    for (group, command) in groups
        .iter()
        .zip(["sim", "rf", "cosim", "mc", "check", "wave"])
    {
        let mut lines = group.lines();
        assert!(lines.next().unwrap().ends_with(':'));
        let names: Vec<_> = lines
            .map(|line| line.split_whitespace().next().unwrap())
            .collect();
        assert!(names.contains(&command));
        for name in names {
            assert!(seen.insert(name), "duplicate command {name}");
        }
    }
    let table = include_str!("../../src/help.rs")
        .split_once("const COMMANDS:")
        .unwrap()
        .1
        .split_once("];")
        .unwrap()
        .0;
    let expected: BTreeSet<_> = table.split('"').skip(1).step_by(4).collect();
    assert_eq!(seen, expected);
    assert!(seen.contains("char"));
    assert!(seen.contains("emir"));
    assert!(seen.contains("compat"));
    assert!(seen.contains("why") && seen.contains("wave"));
    assert!(help.contains("wave summary") && help.contains("--live --json"));
    let snapshot = concat!(env!("CARGO_MANIFEST_DIR"), "/../../docs/cli-help.txt");
    let transcript = std::fs::read_to_string(snapshot).unwrap();
    let (_, topic) = transcript
        .split_once("=== zams --help (exit=0) ===\n")
        .unwrap();
    let (saved, _) = topic.split_once("\n=== ").unwrap();
    assert_eq!(help, saved);
    assert!(seen.contains("mismatch") && seen.contains("demo"));
    for public in ["hb", "sp", "pss", "pac", "pnoise", "xf", "pz"] {
        assert!(seen.contains(public));
        assert!(success(&[public, "--help"]).starts_with("Usage: zams "));
    }
    for internal in ["compile", "tran"] {
        assert!(!seen.contains(internal));
        assert!(success(&[internal, "--help"]).starts_with("Usage: zams "));
    }
    assert_eq!(success(&["tran", "--help"]), success(&["sim", "--help"]));
    assert_eq!(help, success(&["-h"]));
}

#[test]
fn help_describes_compat_summary_and_live_json() {
    assert!(success(&["compat", "--help"]).contains("compat DECK [--json]"));
    let wave = success(&["wave", "--help"]);
    assert_eq!(wave, success(&["wave", "summary", "--help"]));
    assert!(wave.contains(
        "summary FILE [--signals A,B] [--max-signals N] [--from X] [--to Y] [--run N] [--json]"
    ));
    let why = success(&["why", "--live", "--json", "--help"]);
    assert!(why.contains("zams.why/1") && why.contains("--format json"));
}

#[test]
fn removed_commands_and_aliases_are_unknown() {
    let help = success(&["--help"]);
    for cmd in [
        "dbeta",
        "synthesize",
        "floquet",
        "forall",
        "symbolic-x",
        "ledger",
        "margin",
        "multiverse",
        "prove",
        "sar_zoom",
        "sar",
        "bench",
        "verify",
        "witness",
        "replay",
        "rerun",
        "rescue",
        "upset",
        "lab",
    ] {
        assert!(!help
            .lines()
            .any(|line| line.split_whitespace().next() == Some(cmd)));
        assert!(failure(&[cmd, "--help"]).contains(&format!("unknown subcommand {cmd:?}")));
    }
    assert!(!success(&["pvt", "--help"]).contains("upset"));
    assert!(failure(&["pvt", "upset", "--help"]).contains("pvt requires sim, mc or pss"));
}

#[test]
fn raw_output_help_explains_the_default_and_ascii_switch() {
    let overview = success(&["--help"]);
    assert!(overview.contains("--raw-out FILE.raw") && overview.contains("--raw-ascii"));
    for command in ["sim", "dc", "ac"] {
        let help = success(&[command, "--help"]);
        assert!(
            help.contains("SPICE3") && help.contains("one plot per run"),
            "{help}"
        );
        assert!(
            help.contains("--raw-out FILE.raw") && help.contains("binary by default"),
            "{help}"
        );
        assert!(
            help.lines()
                .any(|line| line.trim_start().starts_with("--raw-ascii")
                    && line.contains("ASCII")
                    && line.contains("Requires --raw-out")),
            "{help}"
        );
    }
}

#[test]
fn unknown_commands_suggest_only_within_two_edits() {
    for (typo, expected) in [
        ("copile", Some("compile")),
        ("compiletx", Some("compile")),
        ("cosi", Some("cosim")),
        ("cømpile", Some("compile")),
        ("compilexxx", None),
    ] {
        let error = failure(&[typo]);
        assert!(error.contains(&format!("unknown subcommand {typo:?}")));
        if let Some(name) = expected {
            assert!(
                error.contains(&format!("Did you mean '{name}'?")),
                "{error}"
            );
        } else {
            assert!(!error.contains("Did you mean"), "{error}");
        }
    }
}

fn invoke(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(args)
        .output()
        .unwrap()
}

fn success(args: &[&str]) -> String {
    let out = invoke(args);
    assert_eq!(out.status.code(), Some(0), "{args:?} {out:?}");
    assert!(out.stderr.is_empty(), "{args:?} {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn failure(args: &[&str]) -> String {
    failure_with_code(args, 1)
}

fn failure_with_code(args: &[&str], code: i32) -> String {
    let out = invoke(args);
    assert_eq!(out.status.code(), Some(code), "{args:?} {out:?}");
    assert!(out.stdout.is_empty(), "{args:?} {out:?}");
    let error = String::from_utf8(out.stderr).unwrap();
    assert!(
        error.starts_with("zams: ") && error.ends_with('\n'),
        "{args:?} {error:?}"
    );
    error
}

#[test]
fn release_identity_and_global_switches_are_exact() {
    for flag in ["-V", "--version"] {
        assert_eq!(
            success(&[flag]),
            concat!("zams ", env!("CARGO_PKG_VERSION"), "\n")
        );
        failure(&[flag, "sim"]);
        failure(&[flag, flag]);
    }
    let help = success(&["--help"]);
    assert!(help.starts_with("Usage: zams COMMAND [OPTIONS]\n"));
    assert!(help.contains("Zams") && help.contains("-V, --version"));
    assert_eq!(failure(&[]), "zams: missing subcommand (see --help)\n");
    for args in [["--help", "--bad"], ["-h", "--version"], ["sim", "-V"]] {
        failure(&args);
    }
}

#[test]
fn every_advertised_command_handles_help_and_invalid_arguments() {
    let help = success(&["--help"]);
    for line in help.lines().filter(|line| line.starts_with("  ")) {
        let name = line.split_whitespace().next().unwrap();
        if name.starts_with('-') {
            continue;
        }
        let usage = success(&[name, "--help"]);
        assert_eq!(usage, success(&[name, "-h"]), "{name}");
        let canonical = if name == "tran" { "sim" } else { name };
        assert!(
            usage.starts_with(&format!("Usage: zams {canonical} ")),
            "{name}: {usage}"
        );
        if name != canonical {
            assert_eq!(usage, success(&[canonical, "--help"]));
        }
        // Only check distinguishes usage errors from failed assertions.
        let usage_code = if name == "check" { 2 } else { 1 };
        failure_with_code(&[name, "--unknown-option"], usage_code);
        failure_with_code(&[name, "--netlist"], usage_code);
        // The CLI validates help and version flags before dispatch.
        failure(&[name, "--version"]);
        failure(&[name, "-V"]);
        failure(&[name, "--help", "--unknown-option"]);
        failure(&[name, "--unknown-option", "-h"]);
    }
}

#[test]
fn help_cannot_mask_an_invalid_mode_or_missing_operand() {
    for cmd in [
        &["pvt", "sim"][..],
        &["wave", "diff"],
        &["pdk", "doctor"],
        &["hb", "--envelope"],
        &["rf", "--engine", "envlp"],
    ] {
        assert!(success(&[cmd, &["--help"]].concat()).starts_with("Usage: zams "));
    }
    for args in [
        &["pdk"][..],
        &["pvt", "unknown", "--help"],
        &["pdk", "unknown", "-h"],
        &["wave", "unknown", "-h"],
        &["sim", "--netlist", "--help"],
        &["sim", "--netlist", "   "],
        &["cosim", "--save-at", "1", "state", "--help"],
        &["compile", "--cache-dir", "-V"],
        &["compile", "bad.vams", "--help"],
        &["__bench-vacask", "--help"],
        &["__bench-vacask", "deck", "model", "extra"],
    ] {
        failure(args);
    }
    assert!(failure(&["sim", "--profile", "--profile"]).contains("repeated option"));
}

#[cfg(unix)]
#[test]
fn invalid_utf8_is_a_cli_error() {
    use std::os::unix::ffi::OsStrExt;
    for args in [&[][..], &["sim", "--netlist"], &["--version"]] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(args)
            .arg(std::ffi::OsStr::from_bytes(b"\xff"))
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1));
        assert!(out.stdout.is_empty());
        assert_eq!(out.stderr, b"zams: arguments must be valid UTF-8\n");
    }
}

#[test]
fn benchmark_switches_cannot_be_swallowed_as_a_destination() {
    for args in [
        &["--out", "--verify"][..],
        &["--out", ""],
        &["--verify", "--verify"],
        &["--help", "extra"],
    ] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams-bench"))
            .args(args)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1), "{args:?} {out:?}");
        assert!(out.stdout.is_empty() && out.stderr.starts_with(b"zams-bench: "));
    }
}

#[test]
fn malformed_corner_diagnostics_are_identical_at_both_thread_budgets() {
    let run = |workers| {
        failure(&[
            "pvt",
            "sim",
            "--corner",
            "cold=unused.sp",
            "--corner",
            "hot=unused.sp",
            "--jobs",
            "2",
            "--threads",
            workers,
            "--unknown-option",
            "value",
        ])
    };
    let expected = "zams: [cold] unknown option --unknown-option\n\
                    zams: [hot] unknown option --unknown-option\n\
                    zams: failed corners: cold, hot\n";
    assert_eq!(run("1"), expected);
    assert_eq!(run("20"), expected);
}
