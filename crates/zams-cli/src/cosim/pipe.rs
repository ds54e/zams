//! Deadline-bound stdio for controller and generated SV peers.
use crate::{
    digital::{self, PeerOutput, Reply},
    Result,
};
use std::{
    io::{self, BufRead, BufReader, Error, ErrorKind::TimedOut, Read, Write},
    process::{Child, ChildStdin, ChildStdout, Command, Output, Stdio},
    rc::Rc,
    sync::mpsc::{self, Receiver, Sender},
    thread,
    time::{Duration, Instant},
};

const TIMEOUT: Duration = Duration::from_secs(5);
type Bytes = io::Result<Vec<u8>>;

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

impl Pipe {
    fn call(&self, op: Request, end: Instant, phase: &str) -> Bytes {
        self.request.send(op).map_err(Error::other)?;
        receive(&self.result, end, phase)
    }
}

pub(super) struct Input {
    pipe: Rc<Pipe>,
    end: Instant,
    phase: &'static str,
}

impl Input {
    pub fn arm(&mut self, phase: &'static str) {
        self.phase = phase;
        self.end = Instant::now() + TIMEOUT;
    }
}

impl Read for Input {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let op = Request::Read(buf.len());
        let bytes = self.pipe.call(op, self.end, self.phase)?;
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
        self.0.call(
            Request::Write(std::mem::take(&mut self.1)),
            Instant::now() + TIMEOUT,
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
// On timeout return directly to PreparedSv's kill/reap path. Joining a worker
// here could deadlock on the very descriptor we need the child to release.
pub(super) fn connect(
    mut input: BufReader<ChildStdout>,
    output: ChildStdin,
) -> io::Result<(BufReader<Input>, impl Write)> {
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
        end: Instant::now() + TIMEOUT,
        phase: "digital layout",
    };
    Ok((BufReader::new(reader), Writer(pipe, Vec::new())))
}

pub(super) struct Sv(pub usize);

impl digital::HostProtocol for Sv {
    fn exchange(
        &self,
        input: BufReader<ChildStdout>,
        output: ChildStdin,
        handle: &mut digital::Dispatch<'_>,
    ) -> Result<()> {
        let (mut input, output) = connect(input, output)?;
        let mut reply: Reply = Some(Box::new(output));
        let mut line = Vec::new();
        let mut streaming = false;
        loop {
            line.clear();
            let n = input
                .by_ref()
                .take(self.0 as u64 + 1)
                .read_until(b'\n', &mut line)?;
            if n == 0 {
                return if reply.is_none() {
                    Ok(())
                } else {
                    Err(digital::PeerEof::awaiting("SV protocol termination").into())
                };
            }
            if !streaming && line.starts_with(super::SV_TAG.as_bytes()) {
                if n > self.0 {
                    return Err("SV protocol line exceeds frame size limit".into());
                }
                if !line.ends_with(b"\n") {
                    return Err(digital::PeerEof::awaiting("a protocol frame ending in LF").into());
                }
                if !line.is_ascii() {
                    return Err("expected an ASCII SV protocol frame".into());
                }
                handle(PeerOutput::Line(std::str::from_utf8(&line)?), &mut reply)?;
                let phase = if reply.is_some() { "SV frame" } else { "EOF" };
                input.get_mut().arm(phase);
            } else if streaming || n > self.0 {
                streaming = !line.ends_with(b"\n");
                handle(PeerOutput::Chunk(&line), &mut reply)?;
            } else {
                handle(PeerOutput::Text(&line), &mut reply)?;
            }
        }
    }
}

// Probe and interface processes have no interactive protocol. Drain both
// streams concurrently with a byte limit and one deadline through exit.
pub(super) fn capture(command: &mut Command, limit: u64) -> Result<Output> {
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

    #[cfg(unix)]
    std::os::unix::process::CommandExt::process_group(command, 0);
    let mut child = command
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| digital::start_error(command.get_program().as_ref(), e))?;
    let end = Instant::now() + TIMEOUT;
    let result = (|| -> Result<_> {
        let stdout = drain(child.stdout.take().ok_or("missing runner stdout")?, limit)?;
        let stderr = drain(
            child.stderr.take().ok_or("missing runner stderr")?,
            1024 * 1024,
        )?;
        let stdout = receive(&stdout, end, "runner stdout")?;
        let stderr = receive(&stderr, end, "runner stderr")?;
        loop {
            if let Some(status) = child.try_wait()? {
                return Ok(Output {
                    status,
                    stdout,
                    stderr,
                });
            }
            if Instant::now() >= end {
                return Err("timed out waiting for runner exit".into());
            }
            thread::sleep(Duration::from_millis(2));
        }
    })();
    if result.is_err() {
        stop(&mut child);
    }
    result
}

// Only signal a private process group while its leader is unreaped.
pub(super) fn stop(child: &mut Child) {
    #[cfg(unix)]
    {
        let mut kill = Command::new("/bin/kill");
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
