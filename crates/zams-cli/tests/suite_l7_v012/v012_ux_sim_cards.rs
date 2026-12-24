#[path = "../support/test_dir.rs"]
mod test_dir;

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

struct Deck(PathBuf);

impl Deck {
    fn new(cards: &str) -> Self {
        let dir = test_dir::create("sim-cards");
        fs::write(
            dir.join("dut.sp"),
            format!("divider\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\nC1 out 0 1f\n.tran 1n 3n\n{cards}\n.end\n"),
        )
        .unwrap();
        Self(dir)
    }

    fn command(&self) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&self.0)
            .args(["sim", "--netlist", "dut.sp"]);
        cmd
    }

    fn run(&self, args: &[&str]) -> (String, String) {
        success(self.command().args(args).output().unwrap())
    }
}

impl Drop for Deck {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn success(output: Output) -> (String, String) {
    let err = String::from_utf8(output.stderr).unwrap();
    assert!(output.status.success(), "{err}");
    (String::from_utf8(output.stdout).unwrap(), err)
}

#[test]
fn quiet_default_help_and_opt_in_statistics() {
    let deck = Deck::new(".save v(out)");
    let (help, _) = success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["sim", "--help"])
            .output()
            .unwrap(),
    );
    for key in [
        "MX environment controls",
        "ZAMS_MX_SOFT_CROSSING",
        "ZAMS_MX_FAST_PI",
    ] {
        assert!(!help.contains(key));
    }
    let (csv, log) = deck.run(&["--preset", "mx"]);
    assert!(log.is_empty(), "{log}");
    for flag in ["--profile", "--verbose"] {
        let (other, log) = deck.run(&["--preset", "mx", flag]);
        assert_eq!(csv, other);
        for key in ["fold_count=", "ticer ", "latent_hits="] {
            assert!(log.contains(key), "{log}");
        }
    }
}

#[test]
fn environment_is_checked_once_before_simulation() {
    let deck = Deck::new(".save v(out)\n.param x=0\n.step param x list 1 2");
    let (baseline, _) = deck.run(&[]);
    let (csv, log) = success(
        deck.command()
            .env("ZAMS_MX_MAX_STEP", "6")
            .env("ZAMS_AX_FROZEN_GATE", "1")
            .env("ZAMS_TRAL_LOCAL_WAKE", "0")
            .env("ZAMS_OSDI_BATCH", "0")
            .env("ZAMS_EXPERIMENTAL_ANCHOR", "0")
            .env("ZAMS_FAST_SOLVE", "0")
            .output()
            .unwrap(),
    );
    assert_eq!(csv, baseline);
    assert_eq!(log.lines().count(), 1, "{log}");
    assert!(
        log.contains("warning")
            && log.contains("ZAMS_AX_FROZEN_GATE")
            && log.contains("ZAMS_MX_MAX_STEP")
    );
    for (key, value) in [
        ("ZAMS_MX_FAST_PI", "0"),
        ("ZAMS_MX_SOFT_CROSSING", "NaN"),
        ("ZAMS_FAST_SOLVE", "2"),
        ("ZAMS_MX_DAMP_STEPS", "0"),
    ] {
        let output = deck.command().env(key, value).output().unwrap();
        assert!(!output.status.success() && output.stdout.is_empty());
        assert!(String::from_utf8_lossy(&output.stderr).contains(key));
    }
}

#[test]
fn transient_cards_select_and_protect_outputs() {
    for card in [".save v(out)", ".print tran v(out)", ".probe TRAN V(Out)"] {
        let deck = Deck::new(card);
        for preset in ["ax", "mx"] {
            let (csv, _) = deck.run(&["--preset", preset]);
            assert_eq!(csv.lines().next(), Some("time_s,v(out)"));
            assert_eq!(csv, deck.run(&["--preset", preset, "--probe", "v(out)"]).0);
            let (override_csv, _) = deck.run(&["--preset", preset, "--probe", "v(in)"]);
            assert_eq!(override_csv.lines().next(), Some("time_s,v(in)"));
        }
    }
}

#[test]
fn included_and_guarded_outputs_keep_deck_order_and_warn_once() {
    let deck = Deck::new(".print ac v(missing)\n.if 0\n.save v(missing)\n.else\n.include outputs.inc\n.endif\n.probe tran v(in)\n.save @r1[i] @r2[i]");
    fs::write(deck.0.join("outputs.inc"), ".save v(out)\n+ i(v1) V(OUT)").unwrap();
    for _ in 0..2 {
        let (csv, log) = deck.run(&[]);
        assert_eq!(
            csv.lines().next(),
            Some("time_s,v(out),i(v1),v(in),i(@r1[i]),i(@r2[i])")
        );
        assert!(log.is_empty(), "{log}");
    }
}

#[test]
fn differential_csv_is_one_field_and_samples_the_difference() {
    let deck = Deck::new(".print tran v(out,in) v(in)");
    let (csv, _) = deck.run(&["--preset", "mx"]);
    assert_eq!(csv.lines().next(), Some("time_s,\"v(out,in)\",v(in)"));
    for row in csv.lines().skip(1) {
        let fields: Vec<_> = row.split(',').collect();
        assert_eq!(fields.len(), 3);
        assert!((fields[1].parse::<f64>().unwrap() + 1.).abs() < 1e-6);
    }
    assert_eq!(
        csv,
        deck.run(&["--preset", "mx", "--probe", "V(out,in),v(in)"])
            .0
    );
}

#[test]
fn display_only_let_and_batch_commands_are_noops() {
    let deck = Deck::new(".control\nset noaskquit nopage nomoremode measdgt=8 color0=white hcopydevtype=svg\nunset color0\nreset\nlisting\nrusage\nrun\nlet gain = v(out)/v(in)\nplot gain\niplot gain\ngnuplot graph gain\nhardcopy plot.ps gain\necho hi\nprint gain\n.endc");
    let (csv, log) = deck.run(&[]);
    assert!(csv.is_empty() && log.is_empty(), "{csv} {log}");
    assert!(!deck.0.join("plot.ps").exists());
}

#[test]
fn uncomputed_vectors_cannot_reach_exports_or_measurements() {
    for command in [
        "write out.raw gain",
        "write out.raw",
        "write out.raw ALL",
        "wrdata out.raw GAIN",
        "meas tran peak max gain",
        "four 1g gain",
    ] {
        let deck = Deck::new(&format!(
            ".control\nrun\nlet gain = v(out)/v(in)\n.endc\n.control\n{command}\n.endc"
        ));
        let output = deck.command().output().unwrap();
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && output.stdout.is_empty(),
            "{command}"
        );
        assert!(
            log.contains("dut.sp:12:") && log.contains("let") && log.contains("gain"),
            "{log}"
        );
        assert!(!deck.0.join("out.raw").exists());
    }
    for clear in ["unlet GAIN", "destroy all", "run"] {
        let deck = Deck::new(&format!(
            ".control\nrun\nlet gain = 2\n{clear}\nwrite out.raw\n.endc"
        ));
        deck.run(&[]);
        assert!(deck.0.join("out.raw").is_file());
    }
}

#[test]
fn substitutions_redirection_and_shadowing_fail_at_the_source() {
    for command in [
        "write out.raw $vec",
        "write out.raw $&vec",
        "echo hi > out.txt",
        "print v(in) >> out.txt",
        "let out = 2",
        "let v(out) = 2",
        "let time = 2",
    ] {
        let deck = Deck::new(&format!(".control\nrun\n{command}\n.endc"));
        let output = deck.command().args(["--probe", "v(in)"]).output().unwrap();
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && output.stdout.is_empty(),
            "{command}"
        );
        assert!(log.contains("dut.sp:9:"), "{command}: {log}");
        assert!(!deck.0.join("out.raw").exists() && !deck.0.join("out.txt").exists());
    }
}

#[test]
fn singular_savecurrent_is_diagnosed_and_plural_still_selects_currents() {
    let (csv, log) = Deck::new(".option savecurrent\n.save v(out)").run(&[]);
    assert!(
        log.contains("savecurrent") && log.contains("compatibility"),
        "{log}"
    );
    assert!(csv.starts_with("time_s,v(out)\n"));
    let (csv, log) = Deck::new(".option savecurrents").run(&[]);
    assert!(
        log.is_empty() && csv.starts_with("time_s,v(in),v(out),i(v1)\n"),
        "{csv} {log}"
    );
}

#[test]
fn plot_does_not_clear_taint_and_unrelated_exports_still_work() {
    let deck = Deck::new(".control\nrun\nlet gain=2\nplot gain\nwrite out.raw all\n.endc");
    let run = deck.command().output().unwrap();
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("dut.sp:11:"));
    assert!(!deck.0.join("out.raw").exists());

    let deck = Deck::new(".control\nrun\nlet gain=2\nwrite gain.raw v(out)\n.endc");
    deck.run(&[]);
    assert!(deck.0.join("gain.raw").is_file());

    let deck = Deck::new(".control\nrun\nlet out=2\nplot out\n.endc");
    let run = deck.command().args(["--preset", "mx"]).output().unwrap();
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success() && log.contains("dut.sp:9:") && log.contains("shadows"),
        "{log}"
    );
}

#[test]
fn substitution_checks_respect_comments_and_continuations() {
    let deck = Deck::new(
        ".save v(out)\n.control\nrun\necho \"a > b\" $ comment\nprint v(out) /* $&unused */\n.endc",
    );
    assert!(deck.run(&[]).1.is_empty());
    let deck = Deck::new(".control\nrun\nwrite out.raw\n+ $&vec\n.endc");
    let run = deck.command().output().unwrap();
    let log = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success() && log.contains("dut.sp:10:") && log.contains("$&vec"),
        "{log}"
    );
}

#[test]
fn rejected_scripts_suggest_static_alternatives() {
    for (commands, hint) in [
        ("while foreach dowhile repeat if goto", ".step"),
        ("alter alterparam altermod", ".param"),
        ("compose linearize fft setplot", "wrdata"),
        ("shell source cd load", ".include"),
    ] {
        for command in commands.split_whitespace() {
            let deck = Deck::new(&format!(".control\n{command} x\n.endc"));
            let run = deck.command().output().unwrap();
            let log = String::from_utf8_lossy(&run.stderr);
            assert!(
                !run.status.success() && log.contains("dut.sp:8:") && log.contains(hint),
                "{log}"
            );
        }
    }
}

#[test]
fn guarded_unlet_is_applied_in_selected_command_order() {
    for enabled in [0, 1] {
        let deck = Deck::new(&format!(
            ".control\nrun\nlet gain=1\n.endc\n.if {enabled}\n.control\nunlet gain\n.endc\n.endif\n.control\nwrite out.raw\n.endc"
        ));
        let run = deck.command().output().unwrap();
        let log = String::from_utf8_lossy(&run.stderr);
        assert_eq!(run.status.success(), enabled == 1, "{log}");
        assert_eq!(deck.0.join("out.raw").is_file(), enabled == 1);
        if enabled == 0 {
            assert!(log.contains("dut.sp:17:") && log.contains("gain"), "{log}");
        }
    }
}
