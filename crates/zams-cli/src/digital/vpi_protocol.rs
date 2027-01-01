//! V4 is a byte stream. Preserve each LF-terminated frame verbatim for replay.
//! The session owns tick ordering, grants and the meaning of X/Z and real values.
use super::{read_peer_output, BufRead, PeerOutput, Read, Result};

const BANNER: &[u8] = b"ZAMS_COSIM_RUNNER_V4\n";

#[derive(Default)]
pub(super) struct Banner {
    used: usize,
}

impl Banner {
    // Read at most the remaining banner, even when the peer has already
    // written its renewal advertisement and first OPEN in the same packet.
    pub(super) fn read(&mut self, reader: &mut impl Read) -> std::io::Result<bool> {
        use std::io::{Error, ErrorKind};
        let remaining = &BANNER[self.used..];
        let mut buf = [0; BANNER.len()];
        let n = reader.read(&mut buf[..remaining.len()])?;
        if n == 0 {
            return Err(Error::new(
                ErrorKind::UnexpectedEof,
                "missing ZAMS_COSIM_RUNNER_V4 banner",
            ));
        }
        if buf[..n] != remaining[..n] {
            return Err(Error::new(
                ErrorKind::InvalidData,
                "invalid ZAMS_COSIM_RUNNER_V4 banner",
            ));
        }
        self.used += n;
        Ok(self.used == BANNER.len())
    }
}

/// Peer-to-host fields fixed when compiling the harness and C shim.
#[derive(Clone, Copy, Default)]
pub(crate) struct Schema {
    pub event: bool,
    pub drives: usize,
    pub split: bool,
    pub real_out: usize,
    pub adc: bool,
    pub observe: bool,
}

impl Schema {
    pub(super) fn read_frames(
        self,
        reader: impl BufRead,
        limit: usize,
        mut handle: impl FnMut(PeerOutput<'_>) -> Result<()>,
    ) -> Result<()> {
        read_peer_output(reader, limit, |output| {
            let PeerOutput::Line(raw) = output else {
                return Err("invalid VPI frame".into());
            };
            self.validate(raw)
                .map_err(|why| format!("invalid VPI frame: {why}"))?;
            handle(output)
        })
    }

    fn validate(self, raw: &str) -> std::result::Result<(), &'static str> {
        let line = raw.strip_suffix('\n').ok_or("missing LF")?;
        if line.starts_with("ZAMS_COSIM_RUNNER_V4 ") {
            return Ok(());
        }
        if self.event && line == "ZAMS_COSIM_RENEW_V4" {
            return Ok(());
        }
        let body = line
            .strip_prefix("ZAMS_COSIM")
            .ok_or("expected ZAMS_COSIM")?;
        // The session checks the resolved schema and per-exchange OBS data.
        if self.observe && body.starts_with("_OBS ") {
            return Ok(());
        }
        if let Some(bits) = body.strip_prefix("_OSC ") {
            return if self.drives > 0
                && bits.len() == self.drives
                && bits.bytes().all(|b| b"01xz".contains(&b))
            {
                Ok(())
            } else {
                Err("invalid oscillation sample")
            };
        }
        let body = body.strip_prefix(' ').ok_or("missing frame separator")?;
        let (time, payload) = body
            .split_once(' ')
            .map_or((body, None), |(t, p)| (t, Some(p)));
        if !time.bytes().all(|b| b.is_ascii_digit()) || time.parse::<u64>().is_err() {
            return Err("expected unsigned tick");
        }
        let payload = match payload {
            None | Some("UNSETTLED") => return Ok(()),
            Some("RENEW") if self.event => return Ok(()),
            Some(payload) => payload,
        };
        let logic = |word: &str| word.bytes().all(|b| b"01xz".contains(&b));
        let mut fields = payload.split(' ');
        for _ in 0..if self.split { 3 } else { 1 } {
            let bits = fields.next().ok_or("missing logic vector")?;
            if self.drives == 0 {
                if bits != "0" {
                    return Err("expected empty drive placeholder 0");
                }
            } else if bits.len() != self.drives || !logic(bits) {
                return Err("invalid logic vector");
            }
        }
        for _ in 0..self.real_out {
            let word = fields.next().ok_or("missing real word")?;
            if word.len() != 16 || !word.bytes().all(|b| b.is_ascii_hexdigit()) {
                return Err("expected 16 hexadecimal digits");
            }
        }
        if self.adc {
            let strobe = fields.next().ok_or("missing ADC strobe")?;
            let code = fields.next().ok_or("missing ADC code")?;
            if strobe.len() != 1
                || !logic(strobe)
                || !(1..=53).contains(&code.len())
                || !logic(code)
            {
                return Err("invalid ADC fields");
            }
        }
        if fields.next().is_some() {
            return Err("unexpected field");
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufReader, ErrorKind};

    #[test]
    fn fragmented_banner_leaves_coalesced_frames_intact() -> Result<()> {
        let frames = "ZAMS_COSIM_RENEW_V4\nZAMS_COSIM 0\nZAMS_COSIM 0 xz\nZAMS_COSIM 9 RENEW\n";
        let input = [BANNER, frames.as_bytes()].concat();
        for chunk in 1..=input.len() {
            let (first, rest) = input.split_at(chunk);
            let mut stream = first.chain(rest);
            let mut banner = Banner::default();
            let complete = banner.read(&mut stream)?;
            assert_eq!(complete, chunk >= BANNER.len());
            if !complete {
                assert!(banner.read(&mut stream)?);
            }
            let stream = BufReader::with_capacity(chunk, stream);
            let schema = Schema {
                event: true,
                drives: 2,
                ..Default::default()
            };
            let mut seen = Vec::new();
            schema.read_frames(stream, 64, |output| {
                let PeerOutput::Line(raw) = output else {
                    panic!("non-frame output")
                };
                seen.push(raw.to_owned());
                Ok(())
            })?;
            assert!(seen
                .iter()
                .map(String::as_str)
                .eq(frames.split_inclusive('\n')));
        }
        Ok(())
    }

    #[test]
    fn wrong_or_truncated_banner_fails_before_payload() {
        for (mut input, kind) in [
            (&BANNER[..BANNER.len() - 1], ErrorKind::UnexpectedEof),
            (b"ZAMS_COSIM_VPI_V2\n".as_slice(), ErrorKind::InvalidData),
            (b"ZAMS_COSIM_RUNNER_V4\r\n", ErrorKind::InvalidData),
            (b"ZAMS_COSIM 0\n", ErrorKind::InvalidData),
        ] {
            let mut banner = Banner::default();
            let error = loop {
                match banner.read(&mut input) {
                    Ok(complete) => assert!(!complete),
                    Err(e) => break e,
                }
            };
            assert_eq!(error.kind(), kind);
        }
    }

    #[test]
    fn drive_schema_checks_order_width_and_field_count() {
        let schema = Schema {
            event: true,
            drives: 2,
            split: true,
            real_out: 1,
            adc: true,
            observe: false,
        };
        let check = |payload| schema.validate(&format!("ZAMS_COSIM {} {payload}\n", u64::MAX));
        assert!(check("xz 11 01 8000000000000000 0 xx").is_ok());
        assert!(check("UNSETTLED").is_ok());
        for bad in [
            "x 11 01 8000000000000000 0 xx",
            "xz 11 0g 8000000000000000 0 xx",
            "xz 11 8000000000000000 0 xx",
            "xz 11 01 1234 0 xx",
            "xz 11 01 800000000000000G 0 xx",
            "xz 11 01 8000000000000000 10 xx",
            "xz 11 01 8000000000000000 0",
            "xz 11 01 8000000000000000 0 xx extra",
        ] {
            assert!(check(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn sampled_stream_rejects_invalid_frames_before_dispatch() {
        let schema = Schema::default();
        let valid = "ZAMS_COSIM 0 0\n";
        assert!(schema.validate(valid).is_ok());
        assert!(schema
            .read_frames(b"ZAMS_COSIM 0 \xff\n".as_slice(), 64, |_| panic!(
                "invalid UTF-8"
            ))
            .is_err());
        for bad in [
            "ZAMS_COSIM_RENEW_V4\n",
            "ZAMS_COSIM 1 RENEW\n",
            "ZAMS_COSIM 0 1\n",
            "ZAMS_COSIM 0\r\n",
            "ZAMS_COSIM +1\n",
            "ZAMS_COSIM 18446744073709551616\n",
            "ZAMS_COSIM  0\n",
            "ZAMS_COSIM 0",
            "ZAMS_COSIM 0 \n",
            "stdout\n",
        ] {
            assert!(schema
                .read_frames(bad.as_bytes(), 64, |_| panic!("{bad}"))
                .is_err());
        }
        assert!(schema
            .read_frames(valid.as_bytes(), valid.len() - 1, |_| panic!("oversize"))
            .is_err());
    }
}
