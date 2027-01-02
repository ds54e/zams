use std::collections::BTreeSet;
use std::process::{Command, Output};

#[test]
fn help_groups_the_commands_in_six_domains() {
    let help = success(&["--help"]);
    let groups: Vec<_> = help
        .split("\n\n")
        .skip(1)
        .take_while(|group| !group.starts_with("Run zams COMMAND --help"))
        .collect();
    assert_eq!(groups.len(), 6);
    let mut seen = BTreeSet::new();
    for (group, command) in groups
        .iter()
        .zip(["sim", "rf", "cosim", "mc", "check", "wave"])
    {
        let mut lines = group.lines();
        let heading = lines.next().unwrap();
        assert!(heading.ends_with(':'));
        let names: Vec<_> = lines
            .map(|line| line.split_whitespace().next().unwrap())
            .collect();
        assert!(names.contains(&command));
        for name in names {
            if name == "fom" {
                assert_eq!(heading, "Variation:");
            }
            assert!(seen.insert(name), "duplicate command {name}");
        }
    }
    assert_eq!(seen.len(), 33);
    assert!(seen.contains("cert"));
    assert!(seen.contains("eye"));
    assert!(seen.contains("pmic") && seen.contains("aging"));
    assert!(seen.contains("osc") && success(&["osc", "--help"]).contains("--sens"));
    assert!(seen.contains("swcap"));
    assert!(seen.contains("opt") && seen.contains("rpc") && seen.contains("delta"));
    assert!(seen.contains("study") && seen.contains("fom"));
    assert!(success(&["study", "--help"]).contains("study replay"));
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
    assert!(seen.contains("hb") && seen.contains("sp") && seen.contains("pss"));
    assert!(!seen.contains("tran"));
    assert!(failure(&["tran", "--help"]).contains("replaced_by sim"));
    let expert = success(&["help", "expert"]);
    assert_eq!(
        expert
            .lines()
            .filter(|s| s.trim_start().starts_with("--"))
            .count(),
        4
    );
    assert_eq!(help, success(&["-h"]));
}

#[test]
fn rpc_stdio_switch_takes_no_operand_before_help() {
    assert_eq!(
        success(&["rpc", "--stdio", "--threads", "2", "--help"]),
        success(&["rpc", "--help"])
    );
    failure(&["demo", "--stdio", "--help"]);
}

#[test]
fn reserved_commands_accept_help_after_operands() {
    assert_eq!(
        success(&["delta", "base.sp", "edited.sp", "--help"]),
        success(&["delta", "--help"])
    );
    assert_eq!(
        success(&["opt", "--objective", "gain", "--param", "width", "--help"]),
        success(&["opt", "--help"])
    );
}

fn assert_usage_error(args: &[&str], message: &str) {
    assert_json_error(args, message, 2, "USAGE");
}

fn assert_json_error(args: &[&str], message: &str, exit_code: i32, code: &str) {
    let out = invoke(args);
    let command = args[0];
    assert_eq!(out.status.code(), Some(exit_code), "{args:?} {out:?}");
    let report = super::json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["schema"].string(), "zams.result/3");
    assert_eq!(report["command"].string(), command);
    assert_eq!(report["status"].string(), "ERROR");
    assert_eq!(report["exit_code"].number(), f64::from(exit_code));
    assert!(report["runs"].array().is_empty());
    let diagnostic = &report["diagnostics"].array()[0];
    assert_eq!(diagnostic["code"].string(), code);
    assert_eq!(diagnostic["message"].string(), message);
}

#[test]
fn opt_json_reports_unavailable_engine() {
    assert_usage_error(
        &["opt", "--objective", "gain", "--param", "width", "--json"],
        "missing SPICE deck for zams opt",
    );
}

#[test]
fn rpc_json_reports_unavailable_engine() {
    assert_usage_error(&["rpc", "--json"], "zams rpc requires --stdio");
    assert!(success(&["rpc", "--stdio", "--json"]).is_empty());
}

#[test]
fn delta_json_reports_unavailable_engine() {
    let message = "expected a SPICE file at a.sp";
    assert_json_error(&["delta", "a.sp", "b.sp", "--json"], message, 3, "INPUT");
    assert_eq!(
        failure_with_code(&["delta", "a.sp", "b.sp"], 3),
        format!("zams: {message}\n")
    );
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
    assert!(why.contains("zams.why/1") && why.contains("--json") && !why.contains("--format json"));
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
    assert!(failure(&["pvt", "--help"]).contains("study"));
    assert!(failure(&["pvt", "upset", "--help"]).contains("study"));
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
        ("copile", None),
        ("compiletx", None),
        ("cosi", Some("cosim")),
        ("cømpile", None),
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
    failure_with_code(args, 2)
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
fn demo_reports_tree_state_without_changing_the_manifest_sha() {
    use crate::json::{parse, Json};
    let text = success(&["demo", "--json"]);
    let manifest = zams_api::result_v3::ResultV3::from_json(&text).unwrap();
    assert_eq!(manifest.git_sha.as_deref(), option_env!("BUILD_GIT_SHA"));
    let doc = parse(&text);
    assert!(matches!(
        (env!("ZAMS_GIT_DIRTY"), &doc["provenance"]["git_dirty"]),
        ("true", Json::True) | ("false", Json::False) | ("unknown", Json::Null)
    ));
}

#[test]
fn release_identity_and_global_switches_are_exact() {
    let release = concat!("zams ", include_str!("../../../../VERSION"));
    let expected = match (env!("ZAMS_GIT_DIRTY"), option_env!("BUILD_GIT_SHA")) {
        ("true", Some(sha)) => format!("{release} {sha}-dirty\n"),
        ("false", Some(_)) | ("unknown", _) => format!("{release}\n"),
        state => panic!("unexpected Git state {state:?}"),
    };
    let spoofed = Command::new(env!("CARGO_BIN_EXE_zams"))
        .env(
            "ZAMS_GIT_DIRTY",
            if env!("ZAMS_GIT_DIRTY") == "true" {
                "false"
            } else {
                "true"
            },
        )
        .arg("--version")
        .output()
        .unwrap();
    assert!(spoofed.status.success());
    assert_eq!(spoofed.stdout, expected.as_bytes());
    for flag in ["-V", "--version"] {
        assert_eq!(success(&[flag]), expected);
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
        let usage_code = 2;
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
        &["study", "sim"][..],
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
        &["cosim", "--save-at", "1ps", "--save-state", "--help"],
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
        assert_eq!(out.status.code(), Some(2));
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
            "study",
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

#[test]
fn command_local_switches_preserve_help_and_grouped_modes() {
    for (cmd, flags) in [
        ("char", &["--lvf", "--power"][..]),
        ("emir", &["--sens", "--self-heating"]),
        ("emir", &["--thermal-sens"]),
        ("delta", &["--pex-sens"]),
        ("ac", &["--recycle"]),
        ("hb", &["--imd3"]),
        ("sp", &["--sens"]),
        ("noise", &["--sens"]),
        ("pmic", &["--sens"]),
        ("aging", &["--sens"]),
        ("osc", &["--sens"]),
    ] {
        let args = [&[cmd][..], flags, &["--help"]].concat();
        assert_eq!(success(&args), success(&[cmd, "--help"]), "{args:?}");
    }
    for alias in ["six-sigma", "rom", "reduce"] {
        let message = failure(&[alias, "--help"]);
        assert!(message.contains("replaced_by") && message.lines().count() == 1);
    }
    assert!(success(&["fork", "tree", "--help"]).contains("--branch"));
    assert!(success(&["fom", "ldo", "--help"]).contains("--dropout"));
}
