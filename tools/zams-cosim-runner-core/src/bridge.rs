//! V4 transport. The layout is authenticated before the first public Sense.
use super::Result;
use crate::{
    portable_sha::{hex, sha256_bytes},
    wire,
    wire_v4_batch::BinaryFrameCodec,
    FrameV4, ProtocolCapabilities,
};
use std::io::{BufRead, Write};
pub fn digest(offer: &str) -> String {
    hex(&sha256_bytes(offer.as_bytes()))
}

fn capabilities(offer: &str) -> Result<ProtocolCapabilities> {
    let mut fields = offer.split(' ');
    if fields.next() != Some(crate::PROTOCOL_V4) {
        return Err(
            "COSIM-RUNNER-UPGRADE: invalid V4 layout, upgrade the host and runner to Zams 0.24+"
                .into(),
        );
    }
    let field = fields.next().ok_or("missing V4 capabilities")?;
    let mask = u8::from_str_radix(field, 16)?;
    if field != format!("{mask:02x}") || mask & !0x70 != 7 {
        return Err("unsupported V4 capabilities".into());
    }
    let multi_island = mask & 0x10 != 0;
    let observe = mask & 0x20 != 0;
    let snapshot = mask & 0x40 != 0;
    let mut count = 0;
    for spec in fields.skip(2) {
        if let Some(path) = spec.strip_prefix('#') {
            let (idx, hex) = path.split_once(':').ok_or("invalid observe path")?;
            if !observe || idx != count.to_string() || hex.is_empty() {
                return Err("unexpected observe path".into());
            }
            std::str::from_utf8(&wire::decode_hex(hex)?)?;
            count += 1;
        } else if count != 0 {
            return Err("ports after observe paths".into());
        }
    }
    if observe && count == 0 {
        return Err("missing observe paths".into());
    }
    Ok(ProtocolCapabilities {
        checkpoint: false,
        multi_island,
        observe,
        snapshot,
        ..ProtocolCapabilities::FULL
    })
}

/// Both endpoints select the data format before the unchanged ASCII handshake.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum WireFormat {
    #[default]
    Hex,
    BinaryBatch,
}

impl WireFormat {
    fn codec(self, caps: ProtocolCapabilities) -> Option<BinaryFrameCodec> {
        (self == Self::BinaryBatch).then(|| BinaryFrameCodec::for_bridge(caps))
    }
}

pub struct BridgeV4<R, W> {
    input: R,
    output: W,
    capabilities: ProtocolCapabilities,
    binary: Option<BinaryFrameCodec>,
}

impl<R: BufRead, W: Write> BridgeV4<R, W> {
    pub fn accept(input: R, output: W, offer: &str) -> Result<Self> {
        Self::accept_with_format(input, output, offer, WireFormat::Hex)
    }

    pub fn accept_with_format(
        mut input: R,
        mut output: W,
        offer: &str,
        format: WireFormat,
    ) -> Result<Self> {
        let capabilities = capabilities(offer)?;
        writeln!(output, "{offer}")?;
        output.flush()?;
        let expected = digest(offer);
        if wire::line(&mut input, 64, &mut Vec::new())? != Some(expected.as_str()) {
            return Err(
                "COSIM-RUNNER-UPGRADE: V4 layout digest mismatch, use a Zams 0.24+ host".into(),
            );
        }
        writeln!(output, "{expected}")?;
        output.flush()?;
        Ok(Self {
            input,
            output,
            capabilities,
            binary: format.codec(capabilities),
        })
    }

    pub fn connect(input: R, output: W, expected: &str) -> Result<Self> {
        Self::connect_with_format(input, output, expected, WireFormat::Hex)
    }

    pub fn connect_with_format(
        mut input: R,
        mut output: W,
        expected: &str,
        format: WireFormat,
    ) -> Result<Self> {
        let capabilities = capabilities(expected)?;
        if wire::line(&mut input, expected.len(), &mut Vec::new())? != Some(expected) {
            return Err("V4 layout mismatch".into());
        }
        let hash = digest(expected);
        writeln!(output, "{hash}")?;
        output.flush()?;
        if wire::line(&mut input, 64, &mut Vec::new())? != Some(hash.as_str()) {
            return Err("V4 digest mismatch".into());
        }
        Ok(Self {
            input,
            output,
            capabilities,
            binary: format.codec(capabilities),
        })
    }
    pub fn capabilities(&self) -> ProtocolCapabilities {
        self.capabilities
    }

    fn check(&mut self, frame: &FrameV4) -> Result<()> {
        let result = if self.capabilities.observe && matches!(frame, FrameV4::Drive { .. }) {
            Err("missing negotiated V4 observation section".into())
        } else {
            frame.validate(self.capabilities)
        };
        // Snapshot size and negotiated capabilities are checked before encoding.
        result.inspect_err(|_| {
            if let Some(codec) = &mut self.binary {
                codec.poison();
            }
        })
    }

    pub fn send(&mut self, frame: &FrameV4) -> Result<()> {
        self.check(frame)?;
        match &mut self.binary {
            Some(codec) => codec.send(frame, &mut self.output),
            None => frame.write_line(&mut self.output),
        }
    }

    /// Send one binary batch. Read its replies with one receive call per tick.
    pub fn send_batch(&mut self, frames: &[FrameV4]) -> Result<()> {
        for frame in frames {
            self.check(frame)?;
        }
        let codec = self.binary.as_mut().ok_or("batches require binary-batch")?;
        codec.encode_batch_into(frames, &mut self.output)?;
        codec.flush_writer(&mut self.output)
    }

    pub fn receive(&mut self) -> Result<Option<FrameV4>> {
        let frame = match &mut self.binary {
            Some(codec) => codec.decode_from(&mut self.input)?,
            None => FrameV4::read_line(&mut self.input)?,
        };
        if let Some(frame) = &frame {
            self.check(frame)?;
        }
        Ok(frame)
    }
}
