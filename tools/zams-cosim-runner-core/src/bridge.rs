//! OPEN, DRIVE and ACK framing for a zero-delay Zams peer.
use crate::{
    wire, DigitalBackend, Direction, Event, FrameV2, Layout, Machine, ProtocolCapabilities, Result,
};
use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::{BufRead, Write};

#[derive(Default, PartialEq)]
pub(crate) struct Bridge {
    pub stop: Option<u64>,
    pub period: Option<u64>,
    pub inputs: Vec<String>,
    pub outputs: Vec<String>,
    pub no_inputs: bool,
    pub no_outputs: bool,
    pub split: bool,
    pub renew: bool,
    pub adc: Option<(String, String)>,
}

impl Layout {
    fn bindings(&self, specs: &[String], dir: Direction) -> Result<Vec<usize>> {
        let mut ids = Vec::new();
        let mut seen = BTreeSet::new();
        for spec in specs {
            let (name, width) = spec.split_once(':').ok_or("expected PORT:WIDTH")?;
            let id = self.lookup(name, dir)?;
            let expected = self.ports[id].width;
            if wire::decimal(width).ok() != Some(u64::from(expected)) {
                return Err(format!("width mismatch for {spec}: expected {expected} bits").into());
            }
            if !seen.insert(id) {
                return Err(format!("duplicate binding for {name}").into());
            }
            ids.push(id);
        }
        if dir == Direction::Input && ids.len() != self.inputs.len() {
            let missing = self
                .inputs
                .iter()
                .filter(|id| !seen.contains(id))
                .map(|&id| self.ports[id].name.as_str())
                .collect::<Vec<_>>();
            return Err(format!("missing a2d binding for {}", missing.join(", ")).into());
        }
        Ok(ids)
    }
}

impl Bridge {
    pub fn run<B: DigitalBackend>(
        self,
        mut machine: Machine<B>,
        input: &mut impl BufRead,
        out: &mut impl Write,
    ) -> Result<()> {
        let stop = self.stop.ok_or("--event requires --stop")?;
        if self.period == Some(0) || (self.period.is_some() && self.renew) {
            return Err("sampled mode requires a positive period and no renewals".into());
        }
        let layout = &machine.layout;
        let inputs = layout.bindings(&self.inputs, Direction::Input)?;
        let outputs = layout.bindings(&self.outputs, Direction::Output)?;
        let width = layout.width(&inputs).max(1);
        let adc = if let Some((strobe, code)) = self.adc {
            let strobe = layout.lookup(&strobe, Direction::Output)?;
            let code = layout.lookup(&code, Direction::Output)?;
            if layout.ports[strobe].width != 1 || layout.ports[code].width > 53 {
                return Err("ADC requires a scalar strobe and a 1..53 bit code".into());
            }
            Some((strobe, code))
        } else {
            None
        };

        if self.renew {
            writeln!(out, "ZAMS_COSIM_RENEW_V1")?;
        }
        // Reserve for the widest sense or ACK (including LF), and the
        // full DRIVE with a 20-digit tick, optional split fields and ADC.
        let mut line = Vec::with_capacity(width.max(21) + 1);
        let mut levels = vec![0; layout.ports.len()];
        let drive_width = layout.width(&outputs).max(1);
        let mut split = self
            .split
            .then(|| String::with_capacity(2 * drive_width + 2));
        let mut frame = String::with_capacity(
            32 + drive_width + split.as_ref().map_or(0, String::capacity) + 56,
        );
        let mut tick = 0u64;
        loop {
            writeln!(out, "ZAMS_COSIM {tick}")?;
            out.flush()?;
            let bits = wire::line(input, width, &mut line)?.ok_or("EOF awaiting sense frame")?;
            machine
                .layout
                .unpack_sense(&inputs, bits, &mut levels, tick)?;
            machine.step(
                &levels,
                Some(Event {
                    tick,
                    split: split.as_mut().map(|samples| (outputs.as_slice(), samples)),
                }),
            )?;

            // Validate every sampled field before emitting any part of DRIVE.
            frame.clear();
            write!(frame, "ZAMS_COSIM {tick} ")?;
            machine.drives(&outputs, &mut frame)?;
            if let Some(samples) = &split {
                frame.push_str(samples);
            }
            if let Some((strobe, code)) = adc {
                let width = machine.layout.ports[code].width as usize;
                write!(
                    frame,
                    " {} {:0width$b}",
                    machine.output(strobe)?,
                    machine.output(code)?
                )?;
            }
            writeln!(out, "{frame}")?;
            out.flush()?;

            // A private grant advances only time. No new delivery or edge
            // occurs until the next public OPEN.
            let ack = loop {
                let grant = wire::line(input, 21, &mut line)?.ok_or("EOF awaiting ACK")?;
                if self.period.is_some() && grant != "0" {
                    return Err(format!("expected sampled ACK 0 at tick {tick}").into());
                }
                let Some(private) = grant.strip_prefix('-') else {
                    break wire::decimal(grant)?;
                };
                let until = wire::decimal(private)?;
                if !self.renew || until <= tick || until >= stop {
                    return Err(format!("invalid private deadline {until} at {tick}").into());
                }
                tick = until;
                writeln!(out, "ZAMS_COSIM {tick} RENEW")?;
                out.flush()?;
            };
            let next = if let Some(period) = self.period {
                tick.saturating_add(period).min(stop)
            } else {
                ack
            };
            if tick == stop && next == stop {
                return Ok(());
            }
            if next <= tick || next > stop {
                return Err(format!("invalid deadline {next} at {tick}").into());
            }
            tick = next;
        }
    }
}

/// Opt-in, negotiated V2 transport. The runner calls [`Self::accept`] and
/// the host calls [`Self::connect`]. Both peers must end the session on error.
/// Binding order and simulation scheduling are determined by the caller.
pub struct BridgeV2<R, W> {
    input: R,
    output: W,
    capabilities: ProtocolCapabilities,
}

impl<R: BufRead, W: Write> BridgeV2<R, W> {
    /// Advertise backend features before accepting any boundary values.
    pub fn accept(mut input: R, mut output: W, offered: ProtocolCapabilities) -> Result<Self> {
        FrameV2::Capabilities(offered).write_line(&mut output)?;
        let Some(FrameV2::Require(required)) = FrameV2::read_line(&mut input)? else {
            return Err("expected V2 capability request".into());
        };
        Ok(Self {
            input,
            output,
            capabilities: offered.negotiate(required)?,
        })
    }

    /// Request the same feature set on the wire even on mismatch, so both
    /// peers can report the missing capability without waiting for EOF.
    pub fn connect(mut input: R, mut output: W, required: ProtocolCapabilities) -> Result<Self> {
        let Some(FrameV2::Capabilities(offered)) = FrameV2::read_line(&mut input)? else {
            return Err("expected V2 capability advertisement".into());
        };
        FrameV2::Require(required).write_line(&mut output)?;
        Ok(Self {
            input,
            output,
            capabilities: offered.negotiate(required)?,
        })
    }

    pub fn capabilities(&self) -> ProtocolCapabilities {
        self.capabilities
    }

    fn check(&self, frame: &FrameV2) -> Result<()> {
        if matches!(frame, FrameV2::Capabilities(_) | FrameV2::Require(_)) {
            return Err("unexpected V2 renegotiation".into());
        }
        frame.validate(self.capabilities)
    }

    pub fn send(&mut self, frame: &FrameV2) -> Result<()> {
        self.check(frame)?;
        frame.write_line(&mut self.output)
    }

    pub fn receive(&mut self) -> Result<Option<FrameV2>> {
        let frame = FrameV2::read_line(&mut self.input)?;
        if let Some(frame) = &frame {
            self.check(frame)?;
        }
        Ok(frame)
    }
}
