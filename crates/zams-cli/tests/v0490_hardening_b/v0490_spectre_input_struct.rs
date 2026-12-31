//! Exercise the native reader, hierarchy specialization and seeded draws via the CLI.

use crate::test_dir;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

struct Deck(PathBuf);

impl Deck {
    fn new() -> Self {
        Self(test_dir::create("spectre-input-struct"))
    }

    fn write(&self, name: &str, text: &str) {
        fs::write(self.0.join(name), text).unwrap();
    }

    fn run(&self, body: &str, args: &[&str]) -> Output {
        self.write("deck.scs", &format!("simulator lang=spectre\n{body}\n"));
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .args(["--netlist", "deck.scs", "--probe", "v(out)"])
            .output()
            .unwrap()
    }

    fn dc(&self, body: &str) -> Output {
        self.run(body, &["dc", "--threads", "1"])
    }

    fn mc(&self, body: &str, runs: &str, seed: &str, threads: &str) -> Output {
        self.run(
            body,
            &[
                "mc",
                "--runs",
                runs,
                "--seed",
                seed,
                "--threads",
                threads,
                "--jobs",
                threads,
            ],
        )
    }
}

impl Drop for Deck {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn rejected(output: Output, code: i32, expected: &[&str]) {
    let err = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(code), "{expected:?} {output:?}");
    assert!(output.stdout.is_empty(), "{output:?}");
    for needle in expected {
        assert!(err.contains(needle), "missing {needle:?} in {err}");
    }
}

fn accepted(output: Output) -> Vec<u8> {
    assert!(output.status.success(), "{output:?}");
    assert!(output.stderr.is_empty(), "{output:?}");
    output.stdout
}

const DRIVER: &str = "drive (out 0) vsource dc=1";

#[test]
fn lexical_errors_keep_the_opening_location() {
    let deck = Deck::new();
    for (bad, detail) in [
        ("/* open\nends\n// no close", "unclosed block comment"),
        ("save \"unfinished // not a comment", "unterminated"),
        ("save 'unfinished /* not a comment", "unterminated"),
        ("parameters x=1 \\", "dangling continuation"),
        ("include \"missing.scs", "unterminated"),
        ("include ''", "empty include path"),
        ("include \"missing.scs\"", "missing.scs"),
        ("include \"file.scs\"suffix", "expected whitespace"),
    ] {
        rejected(
            deck.dc(&format!("{DRIVER}\n{bad}")),
            3,
            &["deck.scs:3:", detail],
        );
    }
    deck.write("part.scs", "// first\n/* open");
    rejected(
        deck.dc(&format!("{DRIVER}\ninclude \"part.scs\"\n*/")),
        3,
        &["deck.scs:3:", "part.scs:2:", "unclosed block comment"],
    );
    rejected(
        deck.dc("if (0) {\nsave \"oops\n}\nv (out 0) vsource dc=1"),
        3,
        &["deck.scs:3:", "unterminated"],
    );
    let escaped = r#"if (0) { save "\" // } /*" } else { v (out 0) vsource dc=1 }"#;
    assert_eq!(accepted(deck.dc(escaped)), b"v(out)\n1\n");
}

#[test]
fn selectors_require_one_complete_value_and_resolve_only_the_selected_section() {
    let deck = Deck::new();
    fs::create_dir(deck.0.join("kit")).unwrap();
    deck.write(
        "kit/parts=1,2.scs",
        r#"library kit
section off
include "absent.scs"
endsection
section tt
parameters k=2
endsection tt
endlibrary kit"#,
    );
    let include = r#"include "kit//parts=1,2.scs""#;
    let valid = format!("/* \" */ {include} // '\n+ section = tt\nv (out 0) vsource dc=k");
    assert_eq!(accepted(deck.dc(&valid)), b"v(out)\n2\n");
    for selector in [
        "section=",
        "section=,tt",
        "section=tt,",
        "section=\"\"",
        "section=tt section=off",
        "section==tt",
        "section=none",
    ] {
        rejected(
            deck.dc(&format!("{DRIVER}\n{include} {selector}")),
            3,
            &["deck.scs:3:", "section"],
        );
    }
    deck.write(
        "quoted.scs",
        "library kit,1\nsection \"a,b\"\nparameters k=2\nendsection\nendlibrary",
    );
    let quoted = "include \"quoted.scs\" section=\"a,b\"\nv (out 0) vsource dc=k";
    assert_eq!(accepted(deck.dc(quoted)), b"v(out)\n2\n");
}

#[test]
fn guarded_include_cycle_is_checked_only_when_instantiated() {
    let deck = Deck::new();
    deck.write("a.scs", "if (1) { include \"b.scs\" }");
    deck.write("b.scs", "if (1) { include \"./a.scs\" }");
    let body = r#"subckt cell (p)
if (0) { include "a.scs" }
source (p 0) vsource dc=1
ends
dut (out) cell"#;
    assert_eq!(accepted(deck.dc(body)), b"v(out)\n1\n");
    rejected(
        deck.dc(&body.replace("(0)", "(1)")),
        3,
        &["a.scs:1:", "cyclic"],
    );
}

#[test]
fn cycles_are_scoped_to_the_active_canonical_file_and_section() {
    let deck = Deck::new();
    deck.write(
        "a.scs",
        "section ok\nparameters x=1\nendsection\nsection bad\ninclude \"b.scs\"\nendsection",
    );
    deck.write("b.scs", "include \"./a.scs\" section=bad");
    let body = format!("{DRIVER}\ninclude \"a.scs\" section=ok");
    assert_eq!(
        accepted(deck.dc(&format!("{body}\ninclude \"./a.scs\" section=ok"))),
        b"v(out)\n1\n"
    );
    rejected(
        deck.dc(&format!("{body}\ninclude \"a.scs\" section=bad")),
        3,
        &[
            "deck.scs:4:",
            "a.scs:5:",
            "b.scs:1:",
            "cyclic include",
            "a.scs[bad] -> b.scs -> a.scs[bad]",
        ],
    );
}

#[test]
fn declaration_errors_survive_specialization_of_unused_cells() {
    let deck = Deck::new();
    // max() forces the hierarchy to specialize even with no statistical draws.
    for drive in [DRIVER, "drive (out 0) vsource dc=max(1,0)"] {
        for (bad, line, detail) in [
            ("ends stray", 3, "unmatched ends"),
            ("subckt Cell (p)\nends cell", 4, "expected ends Cell"),
            ("subckt Cell (p)", 3, "missing ends Cell"),
            (
                "subckt A (p)\nends A\nsubckt a (p)\nends a",
                5,
                "duplicate Spectre declaration",
            ),
            ("model D diode\nmodel d diode", 4, "duplicate model"),
            (
                "subckt unused (p)\nmodel D diode\nmodel d diode\nends",
                5,
                "duplicate model",
            ),
            ("subckt A (p)\nends\nmodel a diode", 5, "duplicate model"),
            (
                "inline subckt z (p)\n// empty\nends z",
                3,
                "requires a primary",
            ),
            ("if (1) {} else if ( ) {}", 3, "condition"),
        ] {
            rejected(
                deck.dc(&format!("{drive}\n{bad}")),
                3,
                &[&format!("deck.scs:{line}:"), detail],
            );
        }
    }
}

#[test]
fn independent_scopes_and_unselected_arms_do_not_conflict() {
    let deck = Deck::new();
    let body = r#"subckt spare (p) unused=1
ends spare
model local diode
subckt cell(p)
    if (1) { model local diode } else { model local diode }
    if (0) { include "absent.scs" }
    source (p 0) vsource dc=max(1,0)
ends cell
dut (out) cell"#;
    assert_eq!(accepted(deck.dc(body)), b"v(out)\n1\n");
}

#[test]
fn scs_duplicate_models_are_checked_in_the_selected_branch() {
    let deck = Deck::new();
    let dc = |models: &str, fast| {
        deck.dc(&format!(
            "subckt divider (s p) fast=0
{models}
upper (s p) load
lower (p 0) resistor r=1k
ends divider
supply (rail 0) vsource dc=1
dut (rail out) divider fast={fast}"
        ))
    };
    let arms = "if (fast) { model load resistor r=1k } else { model load resistor r=3k }";
    assert_eq!(accepted(dc(arms, 1)), b"v(out)\n0.5\n");
    assert_eq!(accepted(dc(arms, 0)), b"v(out)\n0.25\n");

    let duplicate = "model load resistor r=1k\nmodel load resistor r=3k";
    rejected(dc(duplicate, 1), 3, &["deck.scs:4: duplicate model load"]);
    let guarded = format!("if (fast) {{\n{duplicate}\n}} else {{ model load resistor r=3k }}");
    assert_eq!(accepted(dc(&guarded, 0)), b"v(out)\n0.25\n");
    rejected(dc(&guarded, 1), 3, &["deck.scs:5: duplicate model load"]);
}

fn law(options: &str) -> String {
    format!(
        "parameters p=1 width=0
statistics {{ process {{ vary p {options} }} }}
source (out 0) vsource dc=p"
    )
}

#[test]
fn invalid_distributions_never_emit_samples() {
    let deck = Deck::new();
    for options in [
        "dist=other std=1",
        "dist=gauss",
        "dist=gauss std=-1",
        "dist=gauss std=0",
        "dist=lnorm std=-0.0",
        "dist=gauss std=(1 - 1)",
        "std = (1 -\n  1) dist=gauss",
        "dist=gauss std=width",
        "dist=gauss std=NaN",
        "dist=gauss std=-Inf",
        "dist=gauss std=1e999",
        "dist=gauss std=1/0",
        "dist=unif N=0",
        "dist=unif N=-1",
        "dist=unif N=Inf",
    ] {
        rejected(deck.mc(&law(options), "4", "42", "4"), 3, &["deck.scs:3:"]);
    }
}

#[test]
fn check_declared_width_after_local_binding_and_before_percent_scaling() {
    let deck = Deck::new();
    let body = "statistics { mismatch { vary val dist=gauss std=scale/2 } }
subckt cell(p) val=1 scale=0
drv (p 0) vsource dc=val
ends
u (out) cell";
    rejected(deck.mc(body, "4", "42", "1"), 3, &["deck.scs:2:", "width"]);
    let sample = |src: &str| accepted(deck.mc(src, "4", "42", "1"));
    let overridden = format!("{body} scale=0.1");
    assert_eq!(
        sample(&overridden),
        sample(&overridden.replace("scale/2", "50m"))
    );
    let zero = law("dist=gauss std=2 percent=yes").replace("p=1", "p=0");
    assert_eq!(sample(&zero), b"run,v(out)\n0,0\n1,0\n2,0\n3,0\n");
}

#[test]
fn symbolic_width_keeps_the_expression_depth_budget() {
    let deck = Deck::new();
    let grouped = format!("{}width{}", "(".repeat(127), ")".repeat(127));
    let sum = format!("width{}", "+0".repeat(127));
    let run = |src: &str| deck.mc(src, "4", "42", "1");
    for expr in [&grouped, &sum] {
        let body = law(&format!("dist=gauss std={expr}"));
        assert_eq!(
            accepted(run(&body.replace("width=0", "width=0.1"))),
            accepted(run(&law("dist=gauss std=0.1")))
        );
        rejected(
            run(&body.replace("width=0", "width=-0.1")),
            3,
            &["deck.scs:3:", "width"],
        );
    }
    rejected(
        run(&law(&format!("dist=gauss std={grouped}"))),
        3,
        &["deck.scs:3:", "width"],
    );
}

#[test]
fn invalid_sample_counts_are_usage_errors() {
    let deck = Deck::new();
    for count in ["0", "-1", "NaN", "Inf", "1.5"] {
        rejected(
            deck.mc(&law("dist=gauss std=1"), count, "42", "1"),
            2,
            &["--runs", "positive"],
        );
    }
}

#[test]
fn seeded_draws_match_release_bytes_and_worker_counts() {
    let deck = Deck::new();
    let body = "parameters bias=1 width=25m
statistics {
    process { vary bias dist=gauss std=width }
    mismatch { vary delta dist=unif N=5m }
}
subckt stage (p) delta=0
    if (delta > 0) { drive (p 0) vsource dc=bias+delta }
    else { drive (p 0) vsource dc=bias-delta }
ends stage
dut (out) stage";
    let run = |seed, workers| accepted(deck.mc(body, "8", seed, workers));
    let serial = run("731", "1");
    // Full CSV from the v0.41.0 release with seed 731 and one worker.
    assert_eq!(
        serial,
        b"run,v(out)
0,1.0063577571903155
1,0.9779564511237185
2,1.0087716685703092
3,1.004208231024374
4,0.9914658278818396
5,0.9763579660111608
6,1.031120395455141
7,1.011371548492982
"
    );
    assert_eq!(serial, run("731", "1"));
    assert_eq!(serial, run("731", "4"));
    assert_ne!(serial, run("732", "4"));
    for width in ["25m", "(width *\n 0.5 + width/2)", "max(width,1m)"] {
        let equivalent = body.replace("std=width", &format!("STD = {width}"));
        assert_eq!(serial, accepted(deck.mc(&equivalent, "8", "731", "4")));
    }
}
