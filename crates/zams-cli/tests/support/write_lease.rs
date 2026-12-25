//! Synchronize a reader with a regular file's first open on Linux.
use std::{
    io::{BufRead, BufReader},
    path::Path,
    process::{Command, Stdio},
};

// Keep SIGIO in a separate process. The first nonblocking open requests a
// lease break and gets WouldBlock. Publish any edit before releasing the
// lease, so even a fast reader must observe it when it retries.
pub fn with_lease<T>(path: &Path, edit: Option<(&Path, &Path)>, read: impl FnOnce() -> T) -> T {
    let mut command = Command::new("python3");
    command
        .args([
            "-I",
            "-c",
            r#"
import fcntl, os, signal, sys
signals = {signal.SIGIO}
signal.pthread_sigmask(signal.SIG_BLOCK, signals)
with open(sys.argv[1], "r+b") as file:
    fcntl.fcntl(file, fcntl.F_SETLEASE, fcntl.F_WRLCK)
    print("ready", flush=True)
    assert signal.sigtimedwait(signals, 10) is not None, "no reader requested the lease"
    if len(sys.argv) > 2:
        os.replace(sys.argv[2], sys.argv[3])
"#,
        ])
        .arg(path);
    if let Some((from, to)) = edit {
        command.arg(from).arg(to);
    }
    let mut writer = command.stdout(Stdio::piped()).spawn().unwrap();
    let mut ready = String::new();
    BufReader::new(writer.stdout.take().unwrap())
        .read_line(&mut ready)
        .unwrap();
    assert_eq!(ready, "ready\n");
    let result = read();
    assert!(writer.wait().unwrap().success());
    result
}
