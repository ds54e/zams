//! V3 transport. The layout is authenticated before the first public Sense.
use crate::{
    portable_sha::{hex, sha256_bytes},
    wire, FrameV3, ProtocolCapabilities, Result,
};
use std::io::{BufRead, Write};
pub fn digest(offer: &str) -> String {
    hex(&sha256_bytes(offer.as_bytes()))
}

pub struct BridgeV3<R, W> {
    input: R,
    output: W,
    capabilities: ProtocolCapabilities,
}

impl<R: BufRead, W: Write> BridgeV3<R, W> {
    pub fn accept(mut input: R, mut output: W, offer: &str) -> Result<Self> {
        writeln!(output, "{offer}")?;
        output.flush()?;
        let expected = digest(offer);
        if wire::line(&mut input, 64, &mut Vec::new())? != Some(expected.as_str()) {
            return Err("V3 layout digest mismatch".into());
        }
        writeln!(output, "{expected}")?;
        output.flush()?;
        Ok(Self {
            input,
            output,
            capabilities: ProtocolCapabilities {
                checkpoint: false,
                ..ProtocolCapabilities::FULL
            },
        })
    }
    pub fn connect(mut input: R, mut output: W, expected: &str) -> Result<Self> {
        if wire::line(&mut input, expected.len(), &mut Vec::new())? != Some(expected) {
            return Err("V3 layout mismatch".into());
        }
        let hash = digest(expected);
        writeln!(output, "{hash}")?;
        output.flush()?;
        if wire::line(&mut input, 64, &mut Vec::new())? != Some(hash.as_str()) {
            return Err("V3 digest mismatch".into());
        }
        Ok(Self {
            input,
            output,
            capabilities: ProtocolCapabilities {
                checkpoint: false,
                ..ProtocolCapabilities::FULL
            },
        })
    }
    pub fn capabilities(&self) -> ProtocolCapabilities {
        self.capabilities
    }

    fn check(&self, frame: &FrameV3) -> Result<()> {
        frame.validate(self.capabilities)
    }

    pub fn send(&mut self, frame: &FrameV3) -> Result<()> {
        self.check(frame)?;
        frame.write_line(&mut self.output)
    }

    pub fn receive(&mut self) -> Result<Option<FrameV3>> {
        let frame = FrameV3::read_line(&mut self.input)?;
        if let Some(frame) = &frame {
            self.check(frame)?;
        }
        Ok(frame)
    }
}
