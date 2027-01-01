//! VPI session transport. The general digital line callback only sees
//! complete lines, so this path owns the nonblocking reader from the banner on.
use super::{FrameReader, Frames};
use crate::{
    cosim::PeerStartError,
    digital::{vpi::private_dir, vpi_protocol::Schema, PeerOutput, PreparedSv},
    Result, Scratch,
};
use std::{
    fs::File,
    io::{self, BufRead, BufReader, ErrorKind, Read, Write},
    os::{
        fd::{AsRawFd, OwnedFd},
        unix::{
            net::{UnixListener, UnixStream},
            process::CommandExt,
        },
    },
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

// Use the same V1 banner and field checks with our deadline-aware line reader.
// The protocol's reader entry points are private to its parent module.
#[allow(
    clippy::duplicate_mod,
    reason = "V1 parser uses its parent module’s line reader"
)]
#[path = "../../digital/vpi_protocol.rs"]
mod protocol;

fn read_peer_output(
    mut reader: impl BufRead,
    limit: usize,
    mut handle: impl FnMut(PeerOutput<'_>) -> Result<()>,
) -> Result<()> {
    let mut line = Vec::new();
    loop {
        line.clear();
        let n = reader
            .by_ref()
            .take(limit as u64 + 1)
            .read_until(b'\n', &mut line)?;
        if n == 0 {
            return Ok(());
        }
        if n > limit {
            return Err("SV protocol line exceeds frame size limit".into());
        }
        handle(PeerOutput::Line(std::str::from_utf8(&line)?))?;
    }
}

const IDLE: Duration = Duration::from_secs(5);

struct Simulator(Child);

impl Drop for Simulator {
    fn drop(&mut self) {
        if !matches!(self.0.try_wait(), Ok(Some(_))) {
            crate::cosim::pipe::stop(&mut self.0);
        }
    }
}

enum Endpoint {
    Listener(UnixListener),
    Connected(UnixStream),
}

// Each accepted connection or partial banner advances the startup idle
// timeout. The absolute frame deadline applies only after the full banner.
fn startup_io<T>(child: &mut Child, mut op: impl FnMut() -> io::Result<T>) -> Result<T> {
    let start = Instant::now();
    loop {
        match op() {
            Ok(value) => return Ok(value),
            Err(e) if matches!(e.kind(), ErrorKind::WouldBlock | ErrorKind::Interrupted) => (),
            Err(e) => return Err(e.into()),
        }
        if let Some(status) = child.try_wait()? {
            return Err(format!("simulator exited with {status} before VPI handshake").into());
        }
        if start.elapsed() >= IDLE {
            return Err("timed out waiting for VPI shim".into());
        }
        std::thread::sleep(Duration::from_millis(2));
    }
}

impl Endpoint {
    fn connect(self, child: &mut Child) -> Result<File> {
        let mut stream = match self {
            Self::Listener(listener) => startup_io(child, || listener.accept())?.0,
            Self::Connected(stream) => stream,
        };
        stream.set_nonblocking(true)?;
        let mut banner = protocol::Banner::default();
        while !startup_io(child, || banner.read(&mut stream))? {}
        Ok(OwnedFd::from(stream).into())
    }
}

// Keep a descriptor for the shim to restore stdout at the replay cut.
fn mute_stdout(command: &mut Command, prefix: File) -> io::Result<()> {
    let saved = File::open("/dev/null")?;
    command
        .env("ZAMS_VPI_MUTE_STDOUT", "1")
        .env("ZAMS_VPI_STDOUT_FD", saved.as_raw_fd().to_string());
    unsafe extern "C" {
        fn dup2(old: i32, new: i32) -> i32;
    }
    // SAFETY: only async-signal-safe dup2 and errno access between fork and exec.
    unsafe {
        command.pre_exec(move || {
            if dup2(1, saved.as_raw_fd()) < 0 || dup2(prefix.as_raw_fd(), 1) < 0 {
                return Err(io::Error::last_os_error());
            }
            Ok(())
        });
    }
    Ok(())
}

struct Writer(File, Option<Instant>);

impl Write for Writer {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let start = *self.1.get_or_insert_with(Instant::now);
        loop {
            if start.elapsed() >= IDLE {
                return Err(io::Error::new(
                    ErrorKind::TimedOut,
                    "timed out waiting for VPI progress",
                ));
            }
            match self.0.write(buf) {
                Err(e) if matches!(e.kind(), ErrorKind::WouldBlock | ErrorKind::Interrupted) => (),
                result => return result,
            }
            super::backoff(start);
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        self.1 = None;
        self.0.flush()
    }
}

type Reply = Option<Box<dyn Write>>;

pub(in crate::cosim) struct Peer {
    // Fields drop in order. Reap the simulator before deleting its working directory.
    child: Simulator,
    reader: File,
    replay: Option<File>,
    dir: Scratch,
}

impl Peer {
    pub(in crate::cosim) fn start(runner: &PreparedSv, isolated: bool, mute: bool) -> Result<Self> {
        Self::launch(runner, isolated, mute)
            .map_err(|e| PeerStartError(format!("VPI startup failed: {e}")).into())
    }

    fn launch(runner: &PreparedSv, isolated: bool, mute: bool) -> Result<Self> {
        let dir = private_dir()?;
        let mut command = runner.command(&dir, isolated)?;
        let socket = dir.0.join("s");
        let endpoint = match UnixListener::bind(&socket) {
            Ok(listener) => {
                listener.set_nonblocking(true)?;
                command.env("ZAMS_VPI_SOCK", socket).stdin(Stdio::null());
                Endpoint::Listener(listener)
            }
            Err(e)
                if matches!(
                    e.kind(),
                    ErrorKind::PermissionDenied | ErrorKind::InvalidInput
                ) =>
            {
                let (host, peer) = UnixStream::pair()?;
                command
                    .env("ZAMS_VPI_SOCK", "inherited")
                    .stdin(OwnedFd::from(peer));
                Endpoint::Connected(host)
            }
            Err(e) => return Err(format!("VPI socket bind failed: {e}").into()),
        };
        command
            .env_remove("ZAMS_VPI_MUTE_STDOUT")
            .env_remove("ZAMS_VPI_STDOUT_FD");
        let mut replay = None;
        if mute {
            // The shim switches stdout at the cut. Only vvp can report a
            // failed assertion on the muted stream and still exit zero.
            let prefix = if runner.is_icarus_harness() {
                let path = dir.0.join("prefix");
                let file = File::create(&path)?;
                replay = Some(File::open(path)?);
                file
            } else {
                File::create("/dev/null")?
            };
            mute_stdout(&mut command, prefix)?;
        }
        // VPI frames travel over the socket. Stage the separate DUT output
        // for the SV diagnostic filter, even in scalar trials where vvp
        // can report an error solely on stdout.
        command.stdout(File::create(dir.0.join("stdout"))?);
        let mut child = Simulator(
            command
                .process_group(0)
                .spawn()
                .map_err(|e| format!("starting VPI peer: {e}"))?,
        );
        drop(command);
        let reader = endpoint.connect(&mut child.0)?;
        Ok(Self {
            child,
            reader,
            replay,
            dir,
        })
    }

    pub(in crate::cosim) fn exchange(
        mut self,
        frames: &Frames,
        schema: Schema,
        limit: usize,
        mut handle: impl FnMut(PeerOutput<'_>, &mut Reply) -> Result<()>,
    ) -> Result<()> {
        let mut reply: Reply = Some(Box::new(Writer(self.reader.try_clone()?, None)));
        let reader = BufReader::new(FrameReader {
            frames,
            source: self.reader,
        });
        let schema = protocol::Schema {
            event: schema.event,
            drives: schema.drives,
            split: schema.split,
            real_out: schema.real_out,
            adc: schema.adc,
            observe: schema.observe,
        };
        let result = schema.read_frames(reader, limit, |output| {
            frames.received()?;
            handle(output, &mut reply).inspect_err(|err| {
                // A held cut intentionally omits the pending ACK. Stop the
                // owned shim before closing its socket so it never sees EOF.
                if err.is::<crate::cosim::held::Detached>() {
                    let _ = self.child.0.kill();
                    let _ = self.child.0.wait();
                }
            })?;
            frames.handled(reply.is_none());
            Ok(())
        });
        if let Some(prefix) = self.replay {
            let mut reports = crate::cosim::pipe::IcarusReports::default();
            read_stdout(prefix, |bytes, _| reports.observe(bytes, true))?;
        }
        result?;
        drop(reply);
        let start = Instant::now();
        loop {
            if let Some(status) = self.child.0.try_wait()? {
                read_stdout(File::open(self.dir.0.join("stdout"))?, |bytes, whole| {
                    let text = if whole {
                        PeerOutput::Text(bytes)
                    } else {
                        PeerOutput::Chunk(bytes)
                    };
                    handle(text, &mut None)
                })?;
                if !status.success() {
                    return Err(format!("SV simulation exited with {status}").into());
                }
                return Ok(());
            }
            if start.elapsed() >= IDLE {
                return Err("timed out waiting for VPI peer to exit".into());
            }
            std::thread::sleep(Duration::from_millis(2));
        }
    }
}

fn read_stdout(file: File, mut handle: impl FnMut(&[u8], bool) -> Result<()>) -> Result<()> {
    let mut output = BufReader::new(file);
    let mut bytes = Vec::new();
    let mut continued = false;
    loop {
        bytes.clear();
        if output.by_ref().take(8192).read_until(b'\n', &mut bytes)? == 0 {
            return Ok(());
        }
        let complete = bytes.ends_with(b"\n");
        handle(&bytes, !continued && complete)?;
        continued = !complete;
    }
}
