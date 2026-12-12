use std::collections::BTreeSet;
use std::process::{Command, Output};

fn zams(arg: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .arg(arg)
        .output()
        .unwrap()
}

#[test]
fn help_groups_the_commands_in_six_domains() {
    let out = zams("--help");
    assert!(out.status.success());
    let help = String::from_utf8(out.stdout).unwrap();
    let groups: Vec<_> = help
        .split("\n\n")
        .skip(1)
        .take_while(|group| !group.starts_with("Run zams"))
        .collect();
    assert_eq!(groups.len(), 6);
    let mut seen = BTreeSet::new();
    for (group, command) in groups
        .iter()
        .zip(["sim", "hb", "cosim", "mc", "compile", "wave"])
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
    assert!(seen.contains("symbolic-x") && seen.contains("synthesize"));
    assert_eq!(help.as_bytes(), zams("-h").stdout);
}

#[test]
fn unknown_commands_suggest_only_within_two_edits() {
    for (typo, expected) in [
        ("floqet", Some("floquet")),
        ("floquettx", Some("floquet")),
        ("synthesiz", Some("synthesize")),
        ("fløquet", Some("floquet")),
        ("floquetxxx", None),
    ] {
        let out = zams(typo);
        assert!(!out.status.success() && out.stdout.is_empty());
        let error = String::from_utf8(out.stderr).unwrap();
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
