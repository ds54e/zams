//! Rerun a test alone in a child process. Peak memory from the operating
//! system covers every test that shares the suite's process.

/// True in the child, which must run the body. The parent checks the child.
pub fn enter() -> bool {
    const CHILD: &str = "ZAMS_TEST_ISOLATED";
    let thread = std::thread::current();
    let name = thread.name().unwrap();
    if std::env::var(CHILD).as_deref() == Ok(name) {
        return true;
    }
    let output = std::process::Command::new(std::env::current_exe().unwrap())
        .args(["--exact", name, "--nocapture", "--include-ignored"])
        .env(CHILD, name)
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stdout}\n{stderr}");
    // A misspelled filter would also exit successfully.
    assert!(stdout.contains("1 passed"), "{stdout}");
    eprintln!("{stderr}");
    false
}
