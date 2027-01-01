/// The DPI backend left in v0.83.0. Selecting it must fail with exit code 3 and
/// name this platform's replacements. A substitute simulator would either
/// finish the run or report its own name in place of this message.
pub fn check(out: &std::process::Output) {
    let text = [&out.stdout[..], &out.stderr].map(String::from_utf8_lossy);
    assert_eq!(out.status.code(), Some(3), "{text:?}");
    let (first, second) = match std::env::consts::OS {
        "linux" => ("celox", "xezim"),
        _ => ("icarus", "celox"),
    };
    for part in [
        "--digital-backend verilator was removed in v0.83.0",
        &format!("use --digital-backend {first}"),
        &format!("or --digital-backend {second}"),
    ] {
        assert!(text.iter().any(|s| s.contains(part)), "{part}: {text:?}");
    }
    assert!(!text[1].contains("auto-selected"), "{text:?}");
}
