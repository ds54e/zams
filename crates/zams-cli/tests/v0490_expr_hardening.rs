//! Exercise the public readers, elaboration and live device evaluator in a
//! subprocess. A panic or stack overflow must never count as an input error.
#[path = "support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    process::{Command, Output},
};

fn dc(deck: &str) -> Output {
    let dir = test_dir::create("zams-expr");
    let file = if deck.starts_with("simulator lang=spectre") {
        "deck.scs"
    } else {
        "deck.sp"
    };
    fs::write(dir.join(file), deck).unwrap();
    let run = |threads| {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "dc",
                "--netlist",
                file,
                "--probe",
                "v(out)",
                "--threads",
                threads,
            ])
            .output()
            .unwrap()
    };
    let serial = run("1");
    let parallel = run("4");
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(serial.status, parallel.status, "{deck}");
    assert_eq!(serial.stdout, parallel.stdout, "{deck}");
    assert_eq!(serial.stderr, parallel.stderr, "{deck}");
    serial
}

fn reject(deck: &str, diagnostic: &str) {
    let output = dc(deck);
    let error = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(3), "{deck}\n{output:?}");
    assert!(output.stdout.is_empty(), "{deck}\n{output:?}");
    assert!(error.contains(diagnostic), "{deck}\n{error}");
}

fn voltage(deck: &str, expected: f64) {
    let output = dc(deck);
    assert!(output.status.success(), "{deck}\n{output:?}");
    assert_eq!(
        output.stdout,
        format!("v(out)\n{expected}\n").as_bytes(),
        "{deck}"
    );
}

// The quoted group selects the CLI expression parser even for plain arithmetic.
fn parameter(expr: &str) -> String {
    format!("parameters\n.param gain={{ \"{expr}\" }}\nV1 out 0 {{gain}}\n.end\n")
}

fn behavior(expr: &str) -> String {
    format!("behavior\nV1 in 0 1\nB1 out 0 V={expr}\nR1 out 0 1k\n.end\n")
}

fn spectre(expr: &str) -> String {
    format!("simulator lang=spectre\nparameters gain=({expr})\ndrive (out 0) vsource dc=gain\n")
}

#[test]
fn nested_and_flat_expressions_stop_at_the_depth_limit() {
    let limit = "expression depth exceeds limit of 128";
    for (open, close) in [
        ("(", ")"),
        ("{", "}"),
        ("-", ""),
        ("!", ""),
        ("max(1,", ")"),
        ("0?1:", ""),
        ("", "+1"),
    ] {
        let expr = format!("{}1{}", open.repeat(16_384), close.repeat(16_384));
        reject(&parameter(&expr), limit);
        reject(&behavior(&expr), limit);
    }
    let groups = format!("{}1{}", "(".repeat(16_384), ")".repeat(16_384));
    reject(&spectre(&groups), "depth 128");
    voltage(&behavior(&format!("{}1", "-".repeat(127))), -1.);
    reject(&behavior(&format!("{}1", "-".repeat(128))), limit);
}

#[test]
fn malformed_calls_and_unicode_tails_have_bounded_diagnostics() {
    let fields = "1,".repeat(16_384);
    reject(
        &behavior(&format!("v({fields}in)")),
        "invalid probe expression",
    );
    reject(
        &behavior(&format!("pow({fields}1)")),
        "invalid function pow or argument count",
    );
    // The UTF-8 character crossing the preview boundary must stay intact.
    let tail = format!("@{}", "µ".repeat(8192));
    for (prefix, message) in [
        ("", "expected expression near"),
        ("1 ", "unexpected expression suffix"),
    ] {
        let output = dc(&behavior(&format!("{prefix}{tail}")));
        assert_eq!(output.status.code(), Some(3));
        assert!(output.stdout.is_empty());
        let error = std::str::from_utf8(&output.stderr).unwrap();
        let (_, excerpt) = error.split_once(message).unwrap();
        assert!(excerpt.len() < 128 && excerpt.trim_end().ends_with("..."));
    }
}

#[test]
fn measured_pwr_counts_the_extra_abs_only_on_the_base() {
    // PAR parses pwr directly, bypassing textual expansion of user functions.
    let measure = |body: &str| {
        format!("powers\nV1 out 0 1\n.dc V1 1 2 1\n.meas dc avg1 avg par('{body}')\n.end\n")
    };
    let power = |n| format!("{}-1{}", "pwr(".repeat(n), ",1)".repeat(n));
    let at_limit = dc(&measure(&power(63)));
    assert!(at_limit.status.success(), "{at_limit:?}");
    assert_eq!(at_limit.stderr, b"avg1 = 1.00000000000000000e0\n");
    reject(
        &measure(&power(64)),
        "deck.sp:4: expression depth exceeds limit of 128",
    );
    let exponent = dc(&measure(&format!("pwr(2,{}1)+1", "!".repeat(125))));
    assert!(exponent.status.success(), "{exponent:?}");
    assert_eq!(exponent.stderr, b"avg1 = 2.00000000000000000e0\n");
}

#[test]
fn parameter_and_function_cycles_report_the_closing_declaration() {
    for (declarations, diagnostic) in [
        (".param a=a", "deck.sp:2: .param dependency cycle: a -> a"),
        (
            ".param a={b+1}\n.param b={A+2}",
            "deck.sp:3: .param dependency cycle: a -> b -> a",
        ),
        (
            ".func f(x) {f(x)}\n.param a={f(2)}",
            "deck.sp:2: recursive .func cycle: f -> f",
        ),
        (
            ".func f(x) {g(x)}\n.func g(x) {F(x)}\n.param a={f(2)}",
            "deck.sp:3: recursive .func cycle: f -> g -> f",
        ),
    ] {
        reject(
            &format!("cycle\n{declarations}\nV1 out 0 {{a}}\n.end\n"),
            diagnostic,
        );
    }
}

#[test]
fn active_domain_errors_cannot_be_masked_by_the_parent() {
    for expr in [
        "1/0",
        "0/0",
        "1%(-0)",
        "sqrt(-1)",
        "log(0)",
        "asin(2)",
        "pow(-2,0.5)",
        "pow(0,-1)",
        "exp(1000)",
        "min(5,sqrt(-1))",
        "pow(log(0),0)",
        "sqrt(-1) ? 2 : 3",
        "1 && 1/0",
        "0 || 0%0",
    ] {
        reject(&parameter(expr), "deck.sp:2: non-finite value");
        reject(
            &behavior(expr),
            "deck.sp:3: b1: invalid initial device stamp",
        );
    }
    for expr in ["sqrt(-1)", "log(0)", "asin(2)", "pow(-2,0.5)"] {
        reject(&spectre(expr), "deck.scs:2: non-finite");
    }
}

#[test]
fn lazy_arms_preserve_precedence_and_still_require_valid_syntax() {
    for (expr, expected) in [
        ("0?sqrt(-1):2+3*4", 14.),
        ("1?0?2:3:1/0", 3.),
        ("0?1:1?2:log(0)", 2.),
        ("if(1,4,asin(2))", 4.),
        ("0 && 1%0 ? 2 : 3", 3.),
        ("1 || 1/0 && 0 ? 2 : 3", 2.),
        ("-7%3", -1.),
        ("-2**2", -4.),
        ("2**3**2", 64.),
        ("1==2<0.5", 1.),
    ] {
        voltage(&parameter(expr), expected);
        voltage(&behavior(expr), expected);
    }
    for (expr, expected) in [
        ("-2**2", 4.),
        ("2**3**2", 512.),
        ("1==2<0.5", 0.),
        ("1?3:log(0)", 3.),
    ] {
        voltage(&spectre(expr), expected);
    }
    reject(&parameter("1?2"), "missing : in conditional");
    reject(
        &behavior("1?2:abs(3,0)"),
        "invalid function abs or argument count",
    );
}

#[test]
fn scale_prefixes_and_quotes_preserve_the_dialect() {
    for (literal, expected) in [
        ("1m", 1e-3),
        ("1M", 1e-3),
        ("1MeGOhm", 1e6),
        ("1mil", 25.4e-6),
        ("0.1e1MiLs", 25.4e-6),
        ("1f", 1e-15),
        ("1p", 1e-12),
        ("1n", 1e-9),
        ("1u", 1e-6),
        ("1k", 1e3),
        ("1G", 1e9),
        ("1T", 1e12),
        ("1.0000000000000002e-3k", 1.0000000000000002),
    ] {
        voltage(&parameter(literal), expected);
    }
    voltage(&spectre("1M/1m"), 1e9);
    reject(&spectre("1mil"), "unsupported Spectre scale factor mil");
    reject(&parameter("1A"), "ambiguous standalone a/A");
    reject(&parameter("1e308k"), "non-finite scalar 1e308k");
    reject(&parameter("1e+"), "expected digits in the exponent");
    reject(&parameter("1.2.3m"), "invalid scalar 1.2.3m");
    for group in ["'2+3'", "{2+3}", r#"{ "2+3" }"#, "{ '2+3' }"] {
        voltage(&behavior(group), 5.);
    }
    reject(&behavior(r#""2+3""#), "expected expression near");
    reject(&behavior(r#"{"2"+3}"#), "missing }");
    reject(&behavior(r#"{"2 3"}"#), "unexpected expression suffix");
}

#[test]
fn finite_behavior_survives_overflow_in_intermediate_ratios() {
    // The remainder is zero and its divisor is constant. The quotient
    // overflows, but its product with the divisor's derivative is zero.
    voltage(&behavior("v(in) + (1e308 % 0.5)"), 1.);
    voltage(&behavior("pwl(v(in),-1e308,2,1e308,4)"), 3.);
}

#[test]
fn stepped_behavior_and_functions_match_the_release_csv_at_one_and_four_threads() {
    let output = dc(r#"Expression sweep
.param factor=1 base='1MeG/1k' delta={ "base * 1M" }
.func scale(x) {factor*x+delta}
.step param factor list 1 4
Vdrive in 0 0
B1 out 0 V={v(in)==0 ? scale(2) : v(in)<0 ? scale(1/v(in)) : scale(v(in)**2)}
R1 out 0 1k
.dc Vdrive -2 2 1
.end
"#);
    assert!(output.status.success(), "{output:?}");
    assert_eq!(
        output.stdout,
        b"factor,source_value,v(out)\n1,-2,0.5\n1,-1,0\n1,0,3\n1,1,2\n1,2,5\n4,-2,-1\n4,-1,-3\n4,0,9\n4,1,5\n4,2,17\n"
    );
}
