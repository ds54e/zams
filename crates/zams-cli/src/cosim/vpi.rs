//! Session checks on top of the V1 socket's byte and field validation.
use super::{rnm, width, Mode, Session};
use crate::Result;
#[cfg(any(unix, test))]
use std::{
    cell::Cell,
    io::{self, Error, ErrorKind, Read},
    time::{Duration, Instant},
};

#[cfg(unix)]
mod socket;
#[cfg(unix)]
pub(super) use socket::Peer;
#[cfg(unix)]
pub(crate) use socket::PeerStartError;

#[cfg(any(unix, test))]
const FRAME_TIMEOUT: Duration = Duration::from_secs(5);

impl Session {
    // VPI carries no DUT stdout. Bound the line by the longest control or
    // DRIVE payload, including separators, a decimal u64 tick and the LF.
    pub(super) fn frame_limit(&self) -> usize {
        let map = &self.map;
        let copies = if map.io.is_empty() { 1 } else { 3 };
        let words = map.d2a_real.iter().flat_map(|p| p.source.ports()).count();
        let adc = if map.adc.is_some() { 56 } else { 0 };
        let payload = copies * width(&map.d2a).max(1) + 17 * words + adc;
        if !self.vpi {
            // The pipe also carries ordinary DUT messages and can use CRLF.
            return (64 + payload).max(8192);
        }
        let drive = copies + payload;
        "ZAMS_COSIM ".len() + 20 + drive.max(" UNSETTLED".len()) + 1
    }

    // A checkpoint supplies the actual reply bytes during replay. Check them
    // before writing anything: the shim's scanf can otherwise skip a newline,
    // consume a sign or accept a short real word and desynchronize the stream.
    pub(super) fn send_replay_reply(
        &self,
        pipe: &mut impl std::io::Write,
        answer: &str,
        tick: u64,
        ack: bool,
    ) -> Result<()> {
        if self.vpi {
            self.validate_vpi_reply(answer, tick, ack)?;
        }
        super::send_reply(pipe, answer, tick, self.quantum)
    }

    fn validate_vpi_reply(&self, answer: &str, tick: u64, ack: bool) -> Result<()> {
        if ack {
            if self.mode == Mode::Sampled {
                if answer != "0" {
                    return Err("invalid VPI sampled ACK".into());
                }
            } else {
                let digits = answer.strip_prefix('-').unwrap_or(answer);
                if digits.len() > 20 || !digits.bytes().all(|b| b.is_ascii_digit()) {
                    return Err("invalid VPI grant".into());
                }
                let target: u64 = digits.parse()?;
                if target <= tick
                    || target > self.stop.0
                    || (answer.starts_with('-') && target == self.stop.0)
                {
                    return Err("invalid VPI grant deadline".into());
                }
            }
            return Ok(());
        }
        let mut fields = answer.split(' ');
        let bits = fields.next().unwrap();
        let senses = width(&self.map.a2d);
        if (senses == 0 && bits != "0")
            || bits.len() != senses.max(1)
            || !bits.bytes().all(|b| b"01xz".contains(&b))
        {
            return Err("invalid VPI sense vector".into());
        }
        for _ in &self.map.a2d_real {
            rnm::hex64(fields.next().ok_or("missing VPI real word")?)?;
        }
        if fields.next().is_some() {
            return Err("extra field in VPI sense reply".into());
        }
        Ok(())
    }
}

// The reader and dispatch callback share one deadline. Only a completed
// handshake or a handled frame (including the analog solve and reply) arms it.
#[cfg(any(unix, test))]
pub(super) struct Frames {
    deadline: Cell<Instant>,
    finished: Cell<bool>,
}

#[cfg(any(unix, test))]
impl Frames {
    pub(super) fn new() -> Self {
        Self {
            deadline: Cell::new(Instant::now() + FRAME_TIMEOUT),
            finished: Cell::new(false),
        }
    }

    fn check_deadline(&self) -> io::Result<()> {
        if Instant::now() >= self.deadline.get() {
            return Err(Error::new(
                ErrorKind::TimedOut,
                "timed out waiting for complete VPI frame",
            ));
        }
        Ok(())
    }

    fn received(&self) -> Result<()> {
        if self.finished.get() {
            return Err("unexpected VPI frame after final ACK".into());
        }
        Ok(self.check_deadline()?)
    }

    fn handled(&self, finished: bool) {
        self.finished.set(finished);
        self.deadline.set(Instant::now() + FRAME_TIMEOUT);
    }

    #[cfg(unix)]
    pub(super) fn finish(self, result: Result<()>, awaiting_drives: bool) -> Result<()> {
        let expected = if awaiting_drives { "DRIVE" } else { "OPEN" };
        match result {
            Ok(()) if self.finished.get() => Ok(()),
            Ok(()) => Err(Error::new(
                ErrorKind::UnexpectedEof,
                format!("unexpected VPI EOF awaiting {expected}"),
            )
            .into()),
            Err(e) if self.finished.get() => {
                Err(format!("VPI failure after final ACK: {e}").into())
            }
            Err(e) if e.to_string() == "timed out waiting for VPI peer to exit" => {
                // The transport only waits for exit once it has seen EOF.
                Err(Error::new(
                    ErrorKind::UnexpectedEof,
                    format!("unexpected VPI EOF awaiting {expected}: {e}"),
                )
                .into())
            }
            Err(e)
                if e.downcast_ref::<Error>()
                    .is_some_and(|io| io.kind() == ErrorKind::TimedOut) =>
            {
                Err(Error::new(ErrorKind::TimedOut, format!("{e} awaiting {expected}")).into())
            }
            Err(e) => Err(e),
        }
    }
}

// Keep short request/reply exchanges responsive without spinning on stalls.
#[cfg(any(unix, test))]
fn backoff(start: Instant) {
    if start.elapsed() < Duration::from_micros(50) {
        std::thread::yield_now();
    } else {
        std::thread::sleep(Duration::from_micros(100));
    }
}

// Read only from nonblocking sources. Retrying an idle read and refilling
// the buffer after a short read must both use the original frame deadline.
#[cfg(any(unix, test))]
struct FrameReader<'a, R> {
    frames: &'a Frames,
    source: R,
}

#[cfg(any(unix, test))]
impl<R: Read> Read for FrameReader<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let start = Instant::now();
        loop {
            self.frames.check_deadline()?;
            match self.source.read(buf) {
                Err(e) if e.kind() == ErrorKind::WouldBlock => backoff(start),
                Err(e) if e.kind() == ErrorKind::Interrupted => continue,
                result => {
                    self.frames.check_deadline()?;
                    return result;
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vpi_partial_io_does_not_restart_the_frame_timeout() {
        let frames = Frames::new();
        frames.deadline.set(Instant::now());
        let err = frames.received().unwrap_err();
        assert_eq!(
            err.downcast_ref::<Error>().unwrap().kind(),
            ErrorKind::TimedOut
        );
        frames.handled(false);
        frames.received().unwrap();
    }

    #[test]
    fn vpi_reader_stops_between_fragments_without_consuming_more_bytes() {
        let frames = Frames::new();
        let mut reader = FrameReader {
            frames: &frames,
            source: b"0 1\n".as_slice(),
        };
        let mut byte = [0];
        let deadline = frames.deadline.get();
        reader.read_exact(&mut byte).unwrap();
        assert_eq!(frames.deadline.get(), deadline);
        frames.deadline.set(Instant::now());
        assert_eq!(
            reader.read(&mut byte).unwrap_err().kind(),
            ErrorKind::TimedOut
        );
        assert_eq!(reader.source, b" 1\n");
    }
}
