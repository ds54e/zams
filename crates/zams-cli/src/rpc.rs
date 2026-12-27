use crate::{machine, outcome, Exit, Result};
use std::io::{self, BufRead, Write};
use zams_cli::{cosim_config::reader::Json, rpc_core::RpcServer};

const HELP: &str = "Usage: zams rpc --stdio [--threads N] [--json]
Reserved Phase 2 stub for stateful JSON-RPC 2.0 over stdin and stdout.
The RPC engine is unavailable. Only -h and --help succeed.
Other invocations exit 2 (usage). --json reports ERROR with exit_code 2.";

fn options(args: &[String]) -> Result<usize> {
    let mut stdio = false;
    let mut workers = None;
    let mut args = args.iter();
    while let Some(flag) = args.next() {
        match flag.as_str() {
            "--stdio" if !stdio => stdio = true,
            "--threads" if workers.is_none() => {
                let count = args
                    .next()
                    .and_then(|s| s.parse().ok())
                    .filter(|n| (1..=20).contains(n))
                    .ok_or_else(|| {
                        Exit::Usage.error("--threads requires an integer from 1 through 20")
                    })?;
                workers = Some(count);
            }
            "--stdio" | "--threads" => return Err(Exit::Usage.error(format!("duplicate {flag}"))),
            _ => return Err(Exit::Usage.error(format!("unknown option {flag}"))),
        }
    }
    if !stdio {
        return Err(Exit::Usage.error("zams rpc requires --stdio"));
    }
    Ok(workers.unwrap_or(1))
}

// The core takes its worker count at session.open. Supply the CLI default
// only for omitted or empty params, preserving explicit settings and raw IDs.
fn with_workers(line: &str, workers: usize) -> Option<String> {
    // Avoid parsing large inline decks twice. A method name can also
    // contain JSON Unicode escapes.
    if !line.contains("session.open") && !line.contains(r"\u") {
        return None;
    }
    let body = Json::new(line, "JSON-RPC").rest();
    let requests = if body.starts_with('[') {
        machine::array(body).ok()?
    } else {
        vec![body]
    };
    let mut result = String::new();
    let mut start = 0;
    for request in requests {
        let Ok(fields) = machine::object(request) else {
            continue;
        };
        let Some(method) = fields.get("method") else {
            continue;
        };
        if Json::new(method, "method").string().as_deref().ok() != Some("session.open") {
            continue;
        }
        let (object, insert) = match fields.get("params") {
            None => (request, format!(r#""params":{{"workers":{workers}}},"#)),
            Some(p) if machine::object(p).is_ok_and(|fields| fields.is_empty()) => {
                (*p, format!(r#""workers":{workers}"#))
            }
            _ => continue,
        };
        let at = line.substr_range(object.strip_prefix('{')?)?.start;
        result.push_str(&line[start..at]);
        result.push_str(&insert);
        start = at;
    }
    if start == 0 {
        return None;
    }
    result.push_str(&line[start..]);
    Some(result)
}

fn serve(mut input: impl BufRead, mut out: impl Write, workers: usize) -> io::Result<()> {
    let mut server = RpcServer::new();
    if workers == 1 {
        return server.serve(input, out);
    }
    // Keep malformed frames (including invalid UTF-8) on the core's error path.
    let mut frame = Vec::new();
    while input.read_until(b'\n', &mut frame)? != 0 {
        let adjusted = std::str::from_utf8(&frame)
            .ok()
            .and_then(|line| with_workers(line, workers));
        server.serve(
            adjusted.as_deref().map_or(&frame[..], str::as_bytes),
            &mut out,
        )?;
        frame.clear();
    }
    Ok(())
}

// For --json, main has already redirected fd 1 to stderr and retained the
// original stdout in a private File. Only use an unambiguous saved stream.
// In particular, fd 3 may already belong to the caller.
#[cfg(unix)]
fn saved_stdout() -> io::Result<std::fs::File> {
    use std::fs;

    #[cfg(target_os = "linux")]
    let descriptors = "/proc/self/fd";
    #[cfg(not(target_os = "linux"))]
    let descriptors = "/dev/fd";
    let mut saved = None;
    for item in fs::read_dir(descriptors)? {
        let entry = item?;
        let name = entry.file_name();
        if matches!(name.to_str(), Some("0" | "1" | "2")) || fs::metadata(entry.path())?.is_dir() {
            continue;
        }
        #[cfg(target_os = "linux")]
        let (append, position) = {
            // reserve_stdout duplicates with close-on-exec. Any inherited
            // descriptors necessarily had that flag clear at exec.
            const O_CLOEXEC: u32 = 0o2_000_000;
            const O_APPEND: u32 = 0o2_000;
            const O_ACCMODE: u32 = 0o3;
            let info = fs::read_to_string(std::path::Path::new("/proc/self/fdinfo").join(name))?;
            let field = |key| {
                info.lines()
                    .find_map(|line| line.strip_prefix(key).map(str::trim))
            };
            let flags = field("flags:")
                .and_then(|s| u32::from_str_radix(s, 8).ok())
                .ok_or_else(|| io::Error::other("missing descriptor flags"))?;
            if flags & O_CLOEXEC == 0 {
                continue;
            }
            // Opening a procfs link creates a new file description. Honor
            // the caller's access mode, append flag and starting offset.
            if !matches!(flags & O_ACCMODE, 1 | 2) {
                return Err(io::Error::other("reserved stdout is not writable"));
            }
            let position = field("pos:")
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| io::Error::other("missing descriptor position"))?;
            (flags & O_APPEND != 0, position)
        };
        #[cfg(not(target_os = "linux"))]
        let (append, position) = (false, 0);
        if saved.replace((entry.path(), append, position)).is_some() {
            return Err(io::Error::other("ambiguous reserved stdout"));
        }
    }
    let (path, append, position) =
        saved.ok_or_else(|| io::Error::other("missing reserved stdout"))?;
    let mut file = fs::File::options().write(true).append(append).open(path)?;
    if position != 0 && !append {
        io::Seek::seek(&mut file, io::SeekFrom::Start(position))?;
    }
    Ok(file)
}

pub fn run(args: &[String], mut out: impl Write) -> Result<()> {
    if matches!(args, [flag] if crate::help::is_help(flag)) {
        writeln!(out, "{HELP}")?;
        return Ok(());
    }
    let workers = match options(args) {
        Ok(n) => n,
        Err(e) => {
            // With --json the top-level result writer already reports usage.
            if !outcome::json() {
                let mut report = outcome::Outcome::default();
                report.record_error(e.as_ref());
                writeln!(out, "{}", machine::render("rpc", "", &report, true)?)?;
            }
            return Err(e);
        }
    };
    if outcome::json() {
        if !outcome::report().json_files.is_empty() {
            return Err(Exit::Usage.error("rpc --stdio does not accept output files"));
        }
        #[cfg(unix)]
        let stream = saved_stdout().map_err(|e| {
            outcome::output(format!(
                "cannot stream RPC replies with --json ({e}), use rpc --stdio"
            ))
        })?;
        #[cfg(not(unix))]
        let stream = io::stdout().lock();
        // Returning to main would append a zams.result/2 document to the
        // protocol. Finish only after the server and its streams have dropped.
        let status = match serve(io::stdin().lock(), stream, workers) {
            Ok(()) => Exit::Ok,
            Err(e) => outcome::classify(&e),
        };
        std::process::exit(status as i32);
    }
    serve(io::stdin().lock(), out, workers)?;
    Ok(())
}

#[test]
fn help_lists_stdio_and_worker_options() {
    let mut out = Vec::new();
    run(&["--help".into()], &mut out).unwrap();
    let help = String::from_utf8(out).unwrap();
    assert!(help.starts_with("Usage: zams rpc --stdio [--threads N] [--json]"));
    assert!(help.contains("JSON-RPC 2.0"));
}

#[test]
fn unavailable_engine_fails_closed() {
    for flags in [
        &[][..],
        &["--threads", "2"],
        &["--stdio", "--threads"],
        &["--stdio", "--threads", "0"],
        &["--stdio", "--threads", "21"],
        &["--stdio", "--threads", "1.5"],
        &["--stdio", "--threads", "1", "--threads", "4"],
        &["--stdio", "--stdio"],
        &["--stdio", "--no-such-option"],
    ] {
        let args: Vec<_> = flags.iter().map(|s| s.to_string()).collect();
        let mut out = Vec::new();
        let error = run(&args, &mut out).unwrap_err();
        assert_eq!(crate::outcome::classify(error.as_ref()), Exit::Usage);
        let text = std::str::from_utf8(&out).unwrap();
        assert_eq!(machine::object(text).unwrap()["exit_code"], "2");
    }
}

#[test]
fn cli_workers_default_only_session_opens_without_a_count() {
    let batch = r#"[{"method":"session.open","id":9007199254740993},{"params":{ },"method":"session\u002eopen"},{"method":"session.open","params":{"workers":2}},{"method":"sim.run","params":{}}]"#;
    assert_eq!(
        with_workers(batch, 4).unwrap(),
        r#"[{"params":{"workers":4},"method":"session.open","id":9007199254740993},{"params":{"workers":4 },"method":"session\u002eopen"},{"method":"session.open","params":{"workers":2}},{"method":"sim.run","params":{}}]"#
    );
}
