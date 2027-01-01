//! Deadline-bound stdio for controller and generated SV peers.
use super::{PeerStartError, PreparedSv, Result, Scratch, Session};
use crate::digital::{self, PeerOutput, Reply};
use std::{
    collections::VecDeque,
    io::{self, BufRead, BufReader, Error, ErrorKind::TimedOut, Read, Write},
    process::{Child, Command, ExitStatus, Output, Stdio},
    rc::Rc,
    sync::{
        mpsc::{self, Receiver, Sender},
        Arc, Mutex,
    },
    thread,
    time::{Duration, Instant},
};

// Only probes, writes and final EOF are cheap. Even the first layout
// can require a full wrapper build or RTL elaboration and JIT.
pub(super) const CONTROL: Duration = Duration::from_secs(5);
pub(super) const WORK: Duration = Duration::from_secs(300);
type Bytes = io::Result<Vec<u8>>;

const MESSAGE_LIMIT: usize = 8192;

pub(super) struct DutMessages {
    icarus: Option<IcarusReports>,
    tail: Option<VecDeque<u8>>,
}

impl DutMessages {
    pub(super) fn new(runner: &PreparedSv, scalar_only: bool) -> Self {
        Self {
            icarus: runner.is_icarus_harness().then(IcarusReports::default),
            tail: scalar_only.then(VecDeque::new),
        }
    }

    pub(super) fn observe(&mut self, bytes: &[u8]) -> Result<()> {
        // Keep the last diagnostics on a failed scalar trial without
        // mixing HDL output into CSV or retaining a verbose trace.
        if let Some(tail) = &mut self.tail {
            let part = &bytes[bytes.len().saturating_sub(MESSAGE_LIMIT)..];
            tail.drain(..(tail.len() + part.len()).saturating_sub(MESSAGE_LIMIT));
            tail.extend(part);
        }
        if let Some(reports) = &mut self.icarus {
            reports.observe(bytes, false)?;
        }
        Ok(())
    }

    pub(super) fn observe_replay(&mut self, bytes: &[u8]) -> Result<()> {
        if let Some(reports) = &mut self.icarus {
            reports.observe(bytes, true)?;
        }
        Ok(())
    }

    pub(super) fn report_failure(self) {
        if let Some(mut tail) = self.tail {
            let _ = io::stderr().write_all(tail.make_contiguous());
        }
    }
}

// vvp can exit successfully after $error. Require the source location
// and the simulator's time/scope footer so ordinary DUT text (including
// a $display starting with "ERROR:") is not itself a verdict.
#[derive(Default)]
pub(super) struct IcarusReports {
    line: Vec<u8>,
    pending: bool,
    muted: Vec<u8>,
}

impl IcarusReports {
    pub(super) fn observe(&mut self, bytes: &[u8], replay: bool) -> Result<()> {
        // A path or message can span several transport chunks. Only the
        // prefix is needed, even for an unbounded line of $write output.
        let take = bytes.len().min(MESSAGE_LIMIT - self.line.len());
        self.line.extend_from_slice(&bytes[..take]);
        if !bytes.ends_with(b"\n") {
            return Ok(());
        }
        let line = String::from_utf8_lossy(&self.line);
        if self.pending && line.starts_with("       Time: ") && line.contains("  Scope: ") {
            if !self.muted.is_empty() {
                let report = String::from_utf8_lossy(&self.muted);
                return Err(crate::outcome::execution(format!(
                    "Icarus reported a DUT error during replay\n{report}{line}"
                )));
            }
            return Err(crate::outcome::execution("Icarus reported a DUT error"));
        }
        if let Some((_, report)) = line.split_once("ERROR: ") {
            // A continuation can itself start with "ERROR: " without a location.
            self.pending |= report
                .split_once(": ")
                .and_then(|(location, _)| location.rsplit_once(':'))
                .is_some_and(|(path, number)| !path.is_empty() && number.parse::<u32>().is_ok());
        }
        // Replay suppresses ordinary DUT output. Retain just the bounded
        // diagnostic until its time/scope footer confirms an error.
        if replay && self.pending {
            let take = self.line.len().min(MESSAGE_LIMIT - self.muted.len());
            self.muted.extend_from_slice(&self.line[..take]);
        }
        self.line.clear();
        Ok(())
    }
}

fn receive<T>(rx: &Receiver<io::Result<T>>, end: Instant, phase: &str) -> io::Result<T> {
    let timeout = || Error::new(TimedOut, format!("timed out waiting for {phase}"));
    let left = end
        .checked_duration_since(Instant::now())
        .ok_or_else(timeout)?;
    rx.recv_timeout(left).map_err(|e| match e {
        mpsc::RecvTimeoutError::Timeout => timeout(),
        mpsc::RecvTimeoutError::Disconnected => Error::other("digital pipe worker stopped"),
    })?
}

enum Request {
    Read(usize),
    Write(Vec<u8>),
    Close,
}

struct Pipe {
    request: Sender<Request>,
    result: Receiver<Bytes>,
}

pub(super) struct Input {
    pipe: Rc<Pipe>,
    phase: &'static str,
    budget: Duration,
    progress: Arc<Mutex<Instant>>,
    final_eof: Option<Instant>,
}

impl Input {
    pub fn arm(&mut self, phase: &'static str) {
        self.phase = phase;
        *self.progress.lock().unwrap() = Instant::now();
    }

    pub fn finish(&mut self, phase: &'static str) {
        self.phase = phase;
        self.final_eof
            .get_or_insert_with(|| Instant::now() + CONTROL);
    }

    fn deadline(&self) -> Instant {
        self.final_eof
            .unwrap_or_else(|| *self.progress.lock().unwrap() + self.budget)
    }
}

impl Read for Input {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.pipe
            .request
            .send(Request::Read(buf.len()))
            .map_err(Error::other)?;
        // Stderr can advance the deadline during a blocked read. Wait for
        // the same request, never rearming on fragments of a protocol frame.
        let bytes = loop {
            let end = self.deadline();
            match receive(&self.pipe.result, end, self.phase) {
                Err(e) if e.kind() == TimedOut && self.deadline() > end => continue,
                result => break result?,
            }
        };
        buf[..bytes.len()].copy_from_slice(&bytes);
        Ok(bytes.len())
    }
}

// All protocol sends explicitly flush. Move each reply to the worker once,
// without a buffered writer retrying a failed or timed-out flush on drop.
struct Writer(Rc<Pipe>, Vec<u8>);

impl Write for Writer {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.1.extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0
            .request
            .send(Request::Write(std::mem::take(&mut self.1)))
            .map_err(Error::other)?;
        receive(
            &self.0.result,
            Instant::now() + CONTROL,
            "digital peer to read reply",
        )?;
        Ok(())
    }
}

impl Drop for Writer {
    fn drop(&mut self) {
        let _ = self.0.request.send(Request::Close);
    }
}

// Only one request can be outstanding. In particular we confirm writes before
// accepting the next frame, and close stdin before reading the final EOF.
// On timeout return directly to the kill/reap path. Joining a worker
// here could deadlock on the very descriptor we need the child to release.
fn connect(
    mut input: impl Read + Send + 'static,
    output: impl Write + Send + 'static,
    budget: Duration,
) -> io::Result<(BufReader<Input>, Writer)> {
    let (request, work) = mpsc::channel();
    let (done, result) = mpsc::channel();
    thread::Builder::new().spawn(move || {
        let mut output = Some(output);
        for op in work {
            let reply = match op {
                Request::Read(size) => {
                    let mut buf = vec![0; size];
                    input.read(&mut buf).map(|n| {
                        buf.truncate(n);
                        buf
                    })
                }
                Request::Write(buf) => output
                    .as_mut()
                    .ok_or(io::ErrorKind::BrokenPipe.into())
                    .and_then(|pipe| pipe.write_all(&buf))
                    .map(|()| Vec::new()),
                Request::Close => {
                    output.take();
                    continue;
                }
            };
            if done.send(reply).is_err() {
                break;
            }
        }
    })?;
    let pipe = Rc::new(Pipe { request, result });
    let reader = Input {
        pipe: pipe.clone(),
        phase: "digital layout",
        progress: Arc::new(Mutex::new(Instant::now())),
        final_eof: None,
        budget,
    };
    Ok((BufReader::new(reader), Writer(pipe, Vec::new())))
}

fn sv(
    limit: usize,
    input: &mut BufReader<Input>,
    output: impl Write + 'static,
    handle: &mut digital::Dispatch<'_>,
) -> Result<()> {
    let mut reply: Reply = Some(Box::new(output));
    let mut line = Vec::new();
    let mut streaming = false;
    loop {
        line.clear();
        let n = input
            .by_ref()
            .take(limit as u64 + 1)
            .read_until(b'\n', &mut line)?;
        if n == 0 {
            return if reply.is_none() {
                Ok(())
            } else {
                Err(digital::PeerEof::awaiting("SV protocol termination").into())
            };
        }
        if !streaming && line.starts_with(super::SV_TAG.as_bytes()) {
            if n > limit {
                return Err("SV protocol line exceeds frame size limit".into());
            }
            if !line.ends_with(b"\n") {
                return Err(digital::PeerEof::awaiting("a protocol frame ending in LF").into());
            }
            if !line.is_ascii() {
                return Err("expected an ASCII SV protocol frame".into());
            }
            handle(PeerOutput::Line(std::str::from_utf8(&line)?), &mut reply)?;
        } else if streaming || n > limit {
            streaming = !line.ends_with(b"\n");
            handle(PeerOutput::Chunk(&line), &mut reply)?;
        } else {
            handle(PeerOutput::Text(&line), &mut reply)?;
        }
        if reply.is_some() {
            input.get_mut().arm("SV frame");
        } else {
            input.get_mut().finish("EOF");
        }
    }
}

// A peer may leave descendants holding the pipes. Keep the leader unreaped
// until all required EOFs so a timeout can still stop the entire group.
fn run<T>(
    command: &mut Command,
    stdin: Stdio,
    exchange: impl FnOnce(&mut Child) -> Result<(T, Instant)>,
) -> Result<(T, ExitStatus)> {
    #[cfg(unix)]
    std::os::unix::process::CommandExt::process_group(command, 0);
    let mut child = command
        .stdin(stdin)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| PeerStartError(digital::start_error(command.get_program().as_ref(), e)))?;
    let result = exchange(&mut child).and_then(|(value, end)| loop {
        if let Some(status) = child.try_wait()? {
            return Ok((value, status));
        }
        if Instant::now() >= end {
            return Err("timed out waiting for runner exit".into());
        }
        thread::sleep(Duration::from_millis(2));
    });
    if result.is_err() {
        stop(&mut child);
    }
    result
}

fn forward(mut stderr: impl Read, mut out: impl Write, last: &Mutex<Instant>) -> io::Result<()> {
    let mut buf = [0; 8192];
    loop {
        let n = stderr.read(&mut buf)?;
        if n == 0 {
            return Ok(());
        }
        *last.lock().unwrap() = Instant::now();
        out.write_all(&buf[..n])?;
    }
}

pub(super) fn exchange(
    runner: &PreparedSv,
    isolated: bool,
    session: &Session,
    limit: usize,
    mut handle: impl FnMut(PeerOutput, &mut Reply) -> Result<()>,
) -> Result<()> {
    let dir = Scratch::new()?;
    let mut command = runner.command(&dir, isolated)?;
    // Transport is local to this stream, outside the checkpoint's peer identity.
    let controller = session.map.controller.as_ref();
    let binary_batch = controller.is_some_and(|c| c.binary_batch);
    if binary_batch {
        command.args(["--wire-format", "binary-batch"]);
    }
    // Keep premature EOF even if draining stderr or waiting for exit fails.
    let mut eof = None;
    let result = run(&mut command, Stdio::piped(), |child| {
        let (mut input, output) = connect(
            child.stdout.take().unwrap(),
            child.stdin.take().unwrap(),
            WORK,
        )?;
        let last = input.get_ref().progress.clone();
        let stderr = child.stderr.take().unwrap();
        let (done, drained) = mpsc::channel();
        thread::Builder::new().spawn(move || {
            let _ = done.send(forward(stderr, io::stderr(), &last));
        })?;
        let result = if let Some(controller) = controller {
            let layout = controller.layout(session.stop.0)?;
            layout.exchange(&mut input, output, binary_batch, &mut handle)
        } else {
            sv(limit, &mut input, output, &mut handle)
        };
        // Unexpected EOF can precede a crash. Keep its exchange context and
        // collect the exit status, but kill immediately on any other failure.
        if let Err(e) = result {
            eof = Some(e.downcast::<digital::PeerEof>()?);
        }
        // Once stdout closes, bound cleanup by the launcher's exit grace
        // without extending the final frame's deadline.
        let grace = Instant::now() + digital::EXIT_GRACE;
        let end = input
            .get_ref()
            .final_eof
            .map_or(grace, |end| end.min(grace));
        receive(&drained, end, "runner stderr")?;
        Ok(((), end))
    })
    .and_then(|((), status)| digital::check_peer_exit(status));
    if let Some(mut eof) = eof {
        eof.exit_error = result.err();
        return Err(eof);
    }
    result
}

// Probe and interface processes have no interactive protocol. Drain both
// streams concurrently with a byte limit and one deadline through exit.
pub(super) fn capture(command: &mut Command, limit: u64, budget: Duration) -> Result<Output> {
    fn drain(pipe: impl Read + Send + 'static, limit: u64) -> io::Result<Receiver<Bytes>> {
        let (tx, rx) = mpsc::channel();
        thread::Builder::new().spawn(move || {
            let mut data = Vec::new();
            let result = pipe.take(limit + 1).read_to_end(&mut data).and_then(|n| {
                if n as u64 > limit {
                    return Err(Error::other("runner protocol mismatch: oversized output"));
                }
                Ok(data)
            });
            let _ = tx.send(result);
        })?;
        Ok(rx)
    }

    let ((stdout, stderr), status) = run(command, Stdio::null(), |child| {
        let end = Instant::now() + budget;
        let stdout = drain(child.stdout.take().unwrap(), limit)?;
        let stderr = drain(child.stderr.take().unwrap(), 1024 * 1024)?;
        let stdout = receive(&stdout, end, "runner stdout")?;
        let stderr = receive(&stderr, end, "runner stderr")?;
        Ok(((stdout, stderr), end))
    })?;
    Ok(Output {
        status,
        stdout,
        stderr,
    })
}

// Only signal a private process group while its leader is unreaped.
pub(super) fn stop(child: &mut Child) {
    #[cfg(unix)]
    {
        let mut kill = crate::env_compat::child_command("/bin/kill");
        kill.arg("-KILL");
        #[cfg(not(target_os = "macos"))]
        kill.arg("--");
        let _ = kill
            .arg(format!("-{}", child.id()))
            .stderr(Stdio::null())
            .status();
    }
    let _ = child.kill();
    let _ = child.wait();
}

#[cfg(test)]
mod tests {
    use super::*;

    const SHORT: Duration = Duration::from_millis(200);

    #[test]
    fn stalled_layout_times_out() -> io::Result<()> {
        let (reader, _peer) = io::pipe()?;
        let start = Instant::now();
        let (mut input, _output) = connect(reader, io::sink(), SHORT)?;
        let err = input.fill_buf().unwrap_err();
        assert!(start.elapsed() >= SHORT);
        assert_eq!(err.kind(), TimedOut);
        assert!(err.to_string().contains("digital layout"));
        Ok(())
    }

    #[test]
    fn partial_frame_does_not_restart_the_budget() -> io::Result<()> {
        let (reader, mut peer) = io::pipe()?;
        let (mut input, _output) = connect(reader, io::sink(), SHORT)?;
        input.get_mut().arm("V4 Drive");
        let sender = thread::spawn(move || {
            for byte in b"abc\n" {
                thread::sleep(SHORT / 3);
                let _ = peer.write_all(&[*byte]);
            }
        });
        let err = input.read_line(&mut String::new()).unwrap_err();
        assert_eq!(err.kind(), TimedOut);
        assert!(err.to_string().contains("V4 Drive"));
        sender.join().unwrap();
        Ok(())
    }

    #[test]
    fn stderr_and_dut_text_extend_a_slow_sv_step() -> Result<()> {
        let budget = Duration::from_millis(600);
        let step = budget / 3;
        let (reader, mut peer) = io::pipe()?;
        let (mut input, output) = connect(reader, io::sink(), budget)?;
        let last = input.get_ref().progress.clone();
        let sender = thread::spawn(move || -> io::Result<()> {
            for _ in 0..4 {
                thread::sleep(step);
                forward(&b"."[..], io::sink(), &last)?;
            }
            for _ in 0..4 {
                thread::sleep(step);
                writeln!(peer, "progress")?;
            }
            writeln!(peer, "{} 0", super::super::SV_TAG)
        });
        sv(64, &mut input, output, &mut |event, reply| {
            if matches!(event, PeerOutput::Line(_)) {
                reply.take();
            }
            Ok(())
        })?;
        sender.join().unwrap()?;
        Ok(())
    }
}
