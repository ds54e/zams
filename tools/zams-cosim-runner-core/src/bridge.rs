//! OPEN, DRIVE and ACK framing for a zero-delay Zams peer.
use crate::{wire, DigitalBackend, Direction, Layout, Machine, Result};
use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::{BufRead, Write};

#[derive(Default, PartialEq)]
pub(crate) struct Bridge {
    pub stop: Option<u64>,
    pub period: Option<u64>,
    pub inputs: Vec<String>,
    pub outputs: Vec<String>,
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
            if wire::decimal(width)? != u64::from(self.ports[id].width) || !seen.insert(id) {
                return Err(format!("duplicate binding or width mismatch for {spec}").into());
            }
            ids.push(id);
        }
        if dir == Direction::Input && ids.len() != self.inputs.len() {
            return Err("every input must have an a2d binding".into());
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
        let mut tick = 0u64;
        loop {
            writeln!(out, "ZAMS_COSIM {tick}")?;
            out.flush()?;
            let bits = wire::line(input, width)?.ok_or("EOF awaiting sense frame")?;
            let levels = machine
                .layout
                .unpack(&inputs, &bits)
                .map_err(|e| format!("{e} at tick {tick}"))?;
            let before = self.split.then(|| machine.drives(&outputs)).transpose()?;
            let immediate = machine.step(levels, self.split.then_some(&outputs))?;

            // Validate every sampled field before emitting any part of DRIVE.
            let mut frame = format!("ZAMS_COSIM {tick} {}", machine.drives(&outputs)?);
            if let (Some(pre), Some(post)) = (before, immediate) {
                write!(frame, " {pre} {post}")?;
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
                let grant = wire::line(input, 21)?.ok_or("EOF awaiting ACK")?;
                let Some(private) = grant.strip_prefix('-') else {
                    break wire::decimal(&grant)?;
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
                if ack != 0 {
                    return Err("expected sampled ACK 0".into());
                }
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
