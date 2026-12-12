//! The DSO lives as long as the prepared image. Every child has its own socket.
use super::*;
use std::{
    fs,
    io::{self, ErrorKind, Write},
    os::{
        fd::{AsRawFd, OwnedFd},
        unix::{
            fs::DirBuilderExt,
            net::{UnixListener, UnixStream},
            process::CommandExt,
        },
    },
    sync::atomic::{AtomicU32, Ordering},
    time::{Duration, Instant, SystemTime, UNIX_EPOCH},
};

pub(crate) fn private_dir() -> Result<Scratch> {
    static NEXT: AtomicU32 = AtomicU32::new(0);
    let id = NEXT.fetch_add(1, Ordering::Relaxed);
    let ns = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos() as u64;
    let path = std::path::absolute(std::env::temp_dir())?
        .join(format!("zv-{:x}-{ns:x}-{id:x}", std::process::id()));
    fs::DirBuilder::new().mode(0o700).create(&path)?;
    Ok(Scratch(path))
}

pub(crate) fn compile(
    dir: &Scratch,
    backend: &DigitalBackend,
    defines: &[String],
) -> Result<PathBuf> {
    let target = match backend {
        DigitalBackend::Icarus(_) => "-DZAMS_VPI_ICARUS",
        DigitalBackend::Xezim(_) => "-DZAMS_VPI_XEZIM",
        DigitalBackend::Cmd(_) => return Err("--sync vpi does not support cmd".into()),
    };
    let source = dir.0.join("vpi_shim.c");
    let library = dir.0.join("zams.vpi");
    fs::write(&source, include_bytes!("vpi_shim.c"))?;
    let build = Command::new("cc")
        .args(["-std=c99", "-shared", "-fPIC", "-O2", target])
        .args(defines)
        .arg(&source)
        .arg("-o")
        .arg(&library)
        .env("TMPDIR", &dir.0)
        .output()
        .map_err(|e| format!("--sync vpi requires cc: {e}"))?;
    if !build.status.success() || !library.is_file() {
        return Err(format!(
            "VPI shim compilation failed: {}",
            String::from_utf8_lossy(&build.stderr)
        )
        .into());
    }
    Ok(library)
}

enum Endpoint {
    Listener(UnixListener),
    Connected(UnixStream),
}

const IDLE: Duration = Duration::from_secs(5);

// Sandboxes can also deny SO_RCVTIMEO and SO_SNDTIMEO. Time only blocked
// socket operations, never the host's analog solve or checkpoint I/O.
struct Wire(fs::File);

fn progress(mut op: impl FnMut() -> io::Result<usize>) -> io::Result<usize> {
    let start = Instant::now();
    loop {
        match op() {
            Err(e) if e.kind() == ErrorKind::WouldBlock => (),
            result => return result,
        }
        let elapsed = start.elapsed();
        if elapsed >= IDLE {
            return Err(io::Error::new(
                ErrorKind::TimedOut,
                "timed out waiting for VPI progress",
            ));
        }
        if elapsed < Duration::from_micros(50) {
            std::thread::yield_now();
        } else {
            std::thread::sleep(Duration::from_micros(100));
        }
    }
}

impl Read for Wire {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        progress(|| self.0.read(buf))
    }
}

impl Write for Wire {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        progress(|| self.0.write(buf))
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

fn connect(mut endpoint: Endpoint, child: &mut Child) -> Result<fs::File> {
    const BANNER: &[u8] = b"ZAMS_COSIM_VPI_V1\n";
    let mut bytes = [0; BANNER.len()];
    let mut used = 0;
    let mut progress = Instant::now();
    loop {
        match &mut endpoint {
            Endpoint::Listener(listener) => match listener.accept() {
                Ok((socket, _)) => {
                    socket.set_nonblocking(true)?;
                    progress = Instant::now();
                    endpoint = Endpoint::Connected(socket);
                    continue;
                }
                Err(e) if e.kind() == ErrorKind::WouldBlock => (),
                Err(e) => return Err(e.into()),
            },
            Endpoint::Connected(stream) => match stream.read(&mut bytes[used..]) {
                Ok(0) => return Err("missing ZAMS_COSIM_VPI_V1 banner".into()),
                Ok(n) => {
                    progress = Instant::now();
                    used += n;
                    if bytes[..used] != BANNER[..used] {
                        return Err("invalid ZAMS_COSIM_VPI_V1 banner".into());
                    }
                    if used == BANNER.len() {
                        return Ok(OwnedFd::from(stream.try_clone()?).into());
                    }
                    continue;
                }
                Err(e) if e.kind() == ErrorKind::WouldBlock => (),
                Err(e) => return Err(e.into()),
            },
        }
        if let Some(status) = child.try_wait()? {
            return Err(format!("simulator exited with {status} before VPI handshake").into());
        }
        if progress.elapsed() >= IDLE {
            return Err("timed out waiting for VPI shim".into());
        }
        std::thread::sleep(Duration::from_millis(2));
    }
}

// Start muted even before the simulator loads the shim. Reserve the saved
// descriptor in the parent so it cannot collide with the socket or exec pipe.
fn mute_stdout(command: &mut Command) -> Result<()> {
    let saved = fs::File::open("/dev/null")?;
    let null = fs::File::create("/dev/null")?;
    command
        .env("ZAMS_VPI_MUTE_STDOUT", "1")
        .env("ZAMS_VPI_STDOUT_FD", saved.as_raw_fd().to_string());
    unsafe extern "C" {
        fn dup2(old: i32, new: i32) -> i32;
    }
    // SAFETY: only async-signal-safe dup2 and errno access between fork and exec.
    // dup2 clears close-on-exec on the saved copy, in the child alone.
    unsafe {
        command.pre_exec(move || {
            if dup2(1, saved.as_raw_fd()) < 0 || dup2(null.as_raw_fd(), 1) < 0 {
                return Err(std::io::Error::last_os_error());
            }
            Ok(())
        });
    }
    Ok(())
}

pub(super) fn exchange(
    peer: &PreparedSv,
    isolated: bool,
    mute: bool,
    limit: usize,
    mut handle: impl FnMut(PeerOutput, &mut Reply) -> Result<()>,
) -> Result<()> {
    let dir = private_dir()?;
    let socket = dir.0.join("s");
    let mut command = peer.command(&dir, isolated)?;
    let endpoint = match UnixListener::bind(&socket) {
        Ok(listener) => {
            listener.set_nonblocking(true)?;
            command.env("ZAMS_VPI_SOCK", socket).stdin(Stdio::null());
            Endpoint::Listener(listener)
        }
        // Sandboxes can permit private socket pairs but deny filesystem binds.
        // A long TMPDIR can also exceed sun_path. Keep both cases private.
        Err(e)
            if matches!(
                e.kind(),
                ErrorKind::PermissionDenied | ErrorKind::InvalidInput
            ) =>
        {
            let (host, peer) = UnixStream::pair()?;
            host.set_nonblocking(true)?;
            command
                .env("ZAMS_VPI_SOCK", "inherited")
                .stdin(OwnedFd::from(peer));
            Endpoint::Connected(host)
        }
        Err(e) => return Err(PeerStartError(format!("VPI socket bind failed: {e}")).into()),
    };
    command
        .env_remove("ZAMS_VPI_MUTE_STDOUT")
        .env_remove("ZAMS_VPI_STDOUT_FD");
    if mute {
        mute_stdout(&mut command)?;
    }
    let mut child = command
        .stdout(if isolated {
            Stdio::null()
        } else {
            Stdio::inherit()
        })
        .spawn()
        .map_err(|e| PeerStartError(format!("starting VPI peer: {e}")))?;
    drop(command);
    let result = (|| {
        let reader = connect(endpoint, &mut child)
            .map_err(|e| PeerStartError(format!("VPI startup failed: {e}")))?;
        let mut reply: Reply = Some(Box::new(Wire(reader.try_clone()?)));
        read_peer_output(BufReader::new(Wire(reader)), limit, |output| match output {
            PeerOutput::Line(line)
                if line == "ZAMS_COSIM_RENEW_V1\n"
                    || (line.starts_with("ZAMS_COSIM ") && line.ends_with('\n')) =>
            {
                handle(output, &mut reply)
            }
            _ => Err("invalid VPI frame".into()),
        })?;
        drop(reply);
        // A peer can close its socket without actually exiting.
        let start = Instant::now();
        while child.try_wait()?.is_none() {
            if start.elapsed() >= IDLE {
                return Err("timed out waiting for VPI peer to exit".into());
            }
            std::thread::sleep(Duration::from_millis(2));
        }
        Ok(())
    })();
    finish(child, result)
}

#[test]
fn stalled_frame_times_out_and_reaps_peer() -> Result<()> {
    let dir = private_dir()?;
    assert_eq!(
        dir.0.parent().unwrap(),
        std::path::absolute(std::env::temp_dir())?
    );
    let pid = dir.0.join("pid");
    let script = r#"
import os, socket, sys, time
path = os.environ["ZAMS_VPI_SOCK"]
if path == "inherited":
    fd = 0
else:
    s = socket.socket(socket.AF_UNIX)
    s.connect(path)
    fd = s.fileno()
with open(sys.argv[1], "w") as f:
    f.write(str(os.getpid()))
os.write(fd, b'ZAMS_COSIM_VPI_V1\nZAMS_COSIM 0')
time.sleep(30)
"#;
    let peer = PreparedSv {
        _dir: dir.into(),
        program: "python3".into(),
        args: vec!["-c".into(), script.into(), pid.clone().into()],
        xezim: false,
        vpi: true,
        harness_stop_fs: None,
    };
    let err = peer
        .exchange_lines(|_, _| panic!("partial frame"))
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("timed out waiting for VPI progress"),
        "{err}"
    );
    #[cfg(target_os = "linux")]
    assert!(!Path::new("/proc").join(fs::read_to_string(pid)?).exists());
    Ok(())
}
