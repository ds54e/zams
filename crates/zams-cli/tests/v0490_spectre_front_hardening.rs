//! Exercise the Spectre reader and its selected hierarchy through the public CLI.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    process::{Command, Output},
};

const FILE: &str = "déck-Ω.scs";
const BASE: &str = "simulator lang=spectre
V1 (in 0) vsource dc=2 mag=1
R1 (in out) resistor r=1k
R2 (out 0) resistor r=1k
";

fn run(deck: &str, command: &str, threads: &str) -> Output {
    let dir = test_dir::create("spectre-front");
    fs::write(dir.join(FILE), deck).unwrap();
    let mut cli = Command::new(env!("CARGO_BIN_EXE_zams"));
    cli.current_dir(&dir);
    match command {
        "batch" => cli.arg(FILE),
        "json" => cli.args([FILE, "--json"]),
        _ => cli.args([command, "--netlist", FILE, "--probe", "v(out)"]),
    };
    let result = cli.args(["--threads", threads]).output().unwrap();
    fs::remove_dir_all(dir).unwrap();
    result
}

fn reject(command: &str, card: &str, line: usize, reason: &str) -> String {
    let out = run(&format!("{BASE}{card}\n"), command, "1");
    let error = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.code(), Some(3), "{card}: {error}");
    assert!(out.stdout.is_empty(), "{card}: {:?}", out.stdout);
    assert!(
        error.contains(&format!("{FILE}:{line}:")),
        "{card}: {error}"
    );
    assert!(error.contains(reason), "{card}: {error}");
    assert!(!error.contains("panicked") && !error.contains('\u{fffd}'));
    error
}

#[test]
fn malformed_directives_keep_their_source() {
    for (card, reason) in [
        ("simulator lang=", "unsupported simulator"),
        ("simulator lang=spice lang=spectre", "unsupported simulator"),
        ("simulator lang=Ω", "lang=Ω"),
        ("simulator lang=spectre trailing", "unsupported simulator"),
        ("parameters", "empty parameters"),
        ("parameters ()", "empty parameters"),
        ("parameters x=1 x=2", "duplicate parameter x"),
        ("parameters (x=1 X=2)", "case-distinct Spectre parameters"),
        ("parameters a=2 b=", "missing parameter value for b"),
        ("parameters x=,2", "missing parameter value for x"),
        ("parameters(a=1,,b=2)", "empty Spectre list entry"),
        ("parameters x=1, +2", "invalid parameter assignments"),
        ("parameters ø=2", "ø"),
        ("parameters x=1+😀", "😀"),
        (
            "model dev nmos level=1 level=2",
            "duplicate parameter level",
        ),
        (
            "cfg options bogus=42",
            "unsupported Spectre parameter bogus",
        ),
        ("cfg options save=bad", "unsupported save=bad"),
        ("cfg options pivrel=NaN", "pivrel must be finite"),
    ] {
        reject("dc", card, 5, reason);
    }
    // The multibyte probe name precedes the invalid character in the original law.
    let error = reject("dc", r#"b (x 0) bsource v="v(µ)+😀""#, 5, "v(µ)+😀");
    assert!(error.contains("character 6"), "{error}");
}

#[test]
fn batch_checks_options_before_consuming_save_and_advisory_keys() {
    for (card, reason) in [
        ("cfg options", "expected Spectre parameter assignments"),
        ("cfg options ()", "expected Spectre parameter assignments"),
        ("cfg options temp=", "missing parameter value"),
        ("cfg options temp=25 TEMP=30", "duplicate parameter TEMP"),
        (
            "cfg options save=selected,,scale=1u",
            "empty Spectre list entry",
        ),
        ("cfg options (scale=,1m)", "missing parameter value"),
    ] {
        reject("batch", &format!("{card}\nop dc"), 5, reason);
    }
}

#[test]
fn invalid_option_constants_cannot_disappear_behind_overrides() {
    for key in ["scale", "temp", "tnom"] {
        for bad in [
            "NaN",
            "+Inf",
            "(-Infinity)",
            "1+Inf",
            "1e309",
            "1e305M",
            "1/0",
            "1e300*1e300",
        ] {
            let card = format!("cfg options {key}={bad}");
            let error = reject("dc", &card, 5, "non-finite");
            assert!(error.contains(key), "{error}");
        }
        let body = format!(
            "subckt unit (p)\nbad options {key}=NaN\nok options {key}=1\nends unit\nx (out) unit"
        );
        reject("dc", &body, 6, "non-finite");
    }
    for bad in ["0", "-1u", "1e-500"] {
        reject("dc", &format!("cfg options scale={bad}"), 5, "positive");
    }
    for key in ["temp", "tnom"] {
        reject(
            "dc",
            &format!("cfg options {key}=-273.15"),
            5,
            "absolute zero",
        );
    }
}

#[test]
fn check_declarations_before_hierarchy_specialization() {
    for (card, line, reason) in [
        ("global rail", 5, "use global 0"),
        ("global 0 gnd", 5, "shorted to ground"),
        ("global 0 OUT", 5, "case-distinct Spectre nets"),
        ("ic OUT=1", 5, "case-distinct Spectre nets"),
        ("nodeset In=2", 5, "case-distinct Spectre nets"),
        ("subckt bad (p)\nglobal\nends", 6, "expected a node"),
        (
            "subckt bad (p,p)\nglobal rail\nends",
            5,
            "duplicate formal pin",
        ),
        ("subckt bad (p 0)\nends", 5, "formal pin 0"),
        ("subckt bad (p)\nglobal rail", 5, "missing ends bad"),
        (
            "subckt bad (p)\nglobal rail\nends bad\nends",
            8,
            "unmatched ends",
        ),
        ("subckt bad (p)\nends Bad", 6, "expected ends bad"),
        (
            "subckt bad (p)\nsimulator lang=spice\n.ends other",
            7,
            "expected ends bad",
        ),
        (
            "subckt λ (p)\nglobal rail\nends",
            5,
            "invalid Spectre subckt name",
        ),
    ] {
        reject("dc", card, line, reason);
    }
}

#[test]
fn duplicate_analyses_locate_both_declarations_in_one_run() {
    let sweep = "dc dev=V1 start=1 stop=2 step=1";
    let envelope = "envlp fund=1M harms=2 stop=40u";
    for (first, second, reason) in [
        ("dc", sweep, "duplicate dc analysis"),
        ("dc ()", sweep, "duplicate dc analysis"),
        (sweep, "dc ()", "duplicate dc analysis"),
        ("ac freq=1k", "ac freq=2k", "duplicate ac analysis"),
        ("tran stop=1n", "tran stop=2n", "duplicate tran analysis"),
        (
            "(out) xf freq=1k",
            "(in) xf freq=2k",
            "multiple XF analysis cards",
        ),
        (
            "hb fund=1k harms=1",
            "pss fund=2k harms=3",
            "multiple HB analysis cards",
        ),
        (envelope, envelope, "multiple envlp analysis cards"),
    ] {
        let error = reject("dc", &format!("one {first}\ntwo {second}"), 6, reason);
        assert!(error.contains(&format!("{FILE}:5)")), "{error}");
    }
}

#[test]
fn invalid_analysis_arguments_never_fall_through_to_devices() {
    for (card, reason) in [
        ("s ac freq=1k freq=2k", "duplicate parameter freq"),
        ("s ac (freq=)", "missing parameter value for freq"),
        ("s ac freq=1k stop=2k", "unsupported Spectre parameter stop"),
        ("s ac values=[1k,,2k]", "empty Spectre list entry"),
        ("s ac values=[1k, ,2k]", "empty Spectre list entry"),
        ("s ac values=[]", "empty frequency vector"),
        ("s ac start=1 stop=2 lin=0", "positive integer"),
        (
            "s dc dev=V1 stop=1 step=1 lin=2",
            "unsupported Spectre parameter step",
        ),
        ("s tran stop=2n skipdc=maybe", "skipdc requires"),
        ("s tran step=1n", "missing parameter stop"),
        ("s (out,,in) xf freq=1k", "empty Spectre terminal"),
        ("s (out,) tf iprobe=V1", "empty Spectre terminal"),
        (
            "s tf input=V1 input=V1 output=out",
            "duplicate parameter input",
        ),
        (r#"s (out) pz iprobe="""#, "empty Spectre iprobe"),
        (r#"s (out) pz iprobe="V1 V2""#, "invalid iprobe name"),
    ] {
        reject("dc", card, 5, reason);
    }
    for spacing in ["step=-1", "lin=4", "log=1", "dec=2", "oct=3"] {
        let card = format!("s ac values=[1k 2k] {spacing}");
        reject("ac", &card, 5, "requires a sweep range");
    }
}

// Release CSV and batch summaries are compared as bytes, including newlines.
fn parity(command: &str, deck: &str, expected: &str) {
    let one = run(deck, command, "1");
    let four = run(deck, command, "4");
    assert!(one.status.success(), "{deck}: {one:?}");
    assert!(four.status.success(), "{deck}: {four:?}");
    assert_eq!(one.stdout, expected.as_bytes(), "{deck}");
    assert_eq!(one.stdout, four.stdout, "{deck}");
    assert_eq!(one.stderr, four.stderr, "{deck}");
}

const DIVIDER: &str = "simulator lang=spectre
global 0 rail
parameters (supply=2, base=1k, ambient=30)
cfg options temp=ambient tnom=27 scale=1u
V1 (rail,0) vsource dc=supply mag=1
X1 (out) divider
subckt divider (gnd)
  parameters r=base
  R1 (rail,gnd) resistor r=r
  R2 gnd 0 resistor r=base
ends divider
save out
";

#[test]
fn scoped_divider_and_merged_grids_match_release_bytes_at_one_and_four_threads() {
    parity("dc", &format!("{DIVIDER}op dc"), "v(out)\n1\n");
    parity(
        "dc",
        &format!("{DIVIDER}scan dc dev=V1 start=0 stop=2 lin=4\nop dc annotate=status"),
        "source_value,v(out)\n0,0\n0.5,0.25\n1,0.5\n1.5,0.75\n2,1\n",
    );
    parity(
        "ac",
        &format!("{DIVIDER}scan ac start=1k stop=3k step=1k values=[2k, 1.5k]"),
        "frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg\n1000,0.5,0,0.5,0\n1500,0.5,0,0.5,0\n2000,0.5,0,0.5,0\n3000,0.5,0,0.5,0\n",
    );
    parity(
        "sim",
        &format!("{DIVIDER}t tran step=1n stop=2n"),
        "time_s,v(out)\n1.00000000000000006e-9,1.00000000000000000e0\n2.00000000000000012e-9,1.00000000000000000e0\n",
    );
}

#[test]
fn sweeps_bind_ground_formals_and_preserve_temperature_overlays() {
    for pin in ["p", "gnd", "Gnd"] {
        let cell = DIVIDER.replace("gnd", pin);
        let deck = format!("{cell}s sweep param=supply values=[2 4] {{\nop dc\n}}");
        parity("dc", &deck, "supply,v(out)\n2,1\n4,2\n");
    }
    let deck = "simulator lang=spectre
parameters (bias=1, ambient=30)
setup options temp=ambient tnom=27 scale=1u
bias2 options temp=35
V1 (in,0) vsource dc=bias+(temp-tnom)/8 mag=1
R1 in out resistor r=1k
R2 (out 0) resistor r=1k
s sweep param=bias values=[2 4] {
op dc
}";
    parity("dc", deck, "bias,v(out)\n2,1.5\n4,2.5\n");
}

#[test]
fn language_switches_keep_scale_case_parameter_overrides_and_lazy_branches() {
    // The milli suffix brings 1e310 back into range before rounding.
    let deck = "simulator lang = spectre
parameters (bias=4, large=1M)
parameters bias=6
settings options (scale=1e310m, temp=0?NaN:23, tnom=30)
V1 (in 0) vsource dc=bias
simulator lang=spice
R1 in out 1k
simulator lang=spectre
R2 (out,0) resistor r=large/1k
save out
op dc";
    parity("dc", deck, "v(out)\n3\n");
    parity("batch", deck, "op  1 point\n");
}

#[test]
fn batch_keeps_repeated_analyses_in_declaration_order() {
    let deck = format!("{DIVIDER}a ac freq=3k\nb dc\nc ac freq=1k\nd tran step=1n stop=2n");
    parity(
        "batch",
        &deck,
        "ac  1 point\nop  1 point\nac  1 point\ntran  3 points\n",
    );
    for threads in ["1", "4"] {
        let out = run(&deck, "json", threads);
        assert!(out.status.success(), "{out:?}");
        let body = String::from_utf8(out.stdout).unwrap();
        let mut rest = body.as_str();
        for marker in [
            r#""rows":[[3000,"#,
            r#""analysis":"op""#,
            r#""rows":[[1000,"#,
            r#""analysis":"tran""#,
        ] {
            rest = rest
                .split_once(marker)
                .unwrap_or_else(|| panic!("{marker} missing in {body}"))
                .1;
        }
    }
}
