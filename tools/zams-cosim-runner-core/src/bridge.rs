//! V4 transport. The layout is authenticated before the first public Sense.
use crate::{
    portable_sha::{hex, sha256_bytes},
    wire, FrameV4, ProtocolCapabilities, Result,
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

pub struct BridgeV4<R, W> {
    input: R,
    output: W,
    capabilities: ProtocolCapabilities,
}

impl<R: BufRead, W: Write> BridgeV4<R, W> {
    pub fn accept(mut input: R, mut output: W, offer: &str) -> Result<Self> {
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
        })
    }
    pub fn connect(mut input: R, mut output: W, expected: &str) -> Result<Self> {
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
        })
    }
    pub fn capabilities(&self) -> ProtocolCapabilities {
        self.capabilities
    }

    fn check(&self, frame: &FrameV4) -> Result<()> {
        if self.capabilities.observe && matches!(frame, FrameV4::Drive { .. }) {
            return Err("missing negotiated V4 observation section".into());
        }
        frame.validate(self.capabilities)
    }

    pub fn send(&mut self, frame: &FrameV4) -> Result<()> {
        self.check(frame)?;
        frame.write_line(&mut self.output)
    }

    pub fn receive(&mut self) -> Result<Option<FrameV4>> {
        let frame = FrameV4::read_line(&mut self.input)?;
        if let Some(frame) = &frame {
            self.check(frame)?;
        }
        Ok(frame)
    }
}
