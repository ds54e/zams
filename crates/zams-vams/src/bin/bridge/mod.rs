//! Zams two-state OPEN/DRIVE protocol.
pub(crate) mod harness;

use super::Result;
use std::{
    fmt::Write as _,
    io::{self, BufRead, Write},
};
use zams_vams::{PortDir, VerylPort, VerylRunner};

#[derive(Default)]
pub(crate) struct Bridge {
    renew: bool,
    pub(crate) stop: Option<u64>,
    pub(crate) period: Option<u64>,
    pub(crate) inputs: Vec<String>,
    pub(crate) outputs: Vec<String>,
    pub(crate) split: bool,
    pub(crate) adc: Option<(String, String)>,
}

fn layout(ports: &[VerylPort], specs: &[String], dir: PortDir) -> Result<Vec<usize>> {
    let mut ids = Vec::new();
    for spec in specs {
        let (name, width) = spec.split_once(':').ok_or("expected PORT:WIDTH")?;
        let width: u32 = width.parse()?;
        let id = ports
            .iter()
            .position(|p| p.name == name && p.direction == dir && p.width == width)
            .ok_or_else(|| format!("unknown {dir} or width mismatch on {spec}"))?;
        if ids.contains(&id) {
            return Err(format!("duplicate binding for {name}").into());
        }
        ids.push(id);
    }
    if dir == PortDir::Input && ids.len() != ports.iter().filter(|p| p.direction == dir).count() {
        return Err("every Veryl input must have an a2d binding".into());
    }
    Ok(ids)
}

// The first map entry occupies the least significant bits. Wire words
// are printed most significant bit first, even for the empty placeholder.
fn pack(ports: &[VerylPort], ids: &[usize], value: impl Fn(usize) -> u64) -> String {
    let mut bits = String::new();
    for &id in ids.iter().rev() {
        let width = ports[id].width as usize;
        write!(bits, "{:0width$b}", value(id)).unwrap();
    }
    if bits.is_empty() {
        bits.push('0');
    }
    bits
}

impl Bridge {
    pub(crate) fn run(&self, runner: &mut VerylRunner) -> Result<()> {
        let stop = self.stop.ok_or("--event requires --stop")?;
        if self.period == Some(0) {
            return Err("zero sample period".into());
        }
        let ports = runner.ports().to_vec();
        let inputs = layout(&ports, &self.inputs, PortDir::Input)?;
        let outputs = layout(&ports, &self.outputs, PortDir::Output)?;
        let width = inputs
            .iter()
            .map(|&i| ports[i].width as usize)
            .sum::<usize>();
        let drives =
            |r: &VerylRunner| pack(&ports, &outputs, |id| r.output(&ports[id].name).unwrap());
        let output_width = |name: &str| {
            ports
                .iter()
                .find(|p| p.direction == PortDir::Output && p.name == name)
                .map(|p| p.width)
        };
        let mut adc_width = 0;
        if let Some((strobe, code)) = &self.adc {
            if output_width(strobe) != Some(1) {
                return Err("ADC strobe must be a scalar output".into());
            }
            adc_width = output_width(code)
                .filter(|&w| w <= 53)
                .ok_or("ADC code must be a 1..53 bit output")? as usize;
        }
        let mut out = io::stdout().lock();
        let mut lines = io::stdin().lock().lines();
        let mut reply =
            || -> Result<String> { Ok(lines.next().ok_or("cosim reply pipe closed")??) };
        if self.renew {
            writeln!(out, "ZAMS_COSIM_RENEW_V1")?;
        }
        let mut tick = 0u64;
        loop {
            writeln!(out, "ZAMS_COSIM {tick}")?;
            out.flush()?;
            let bits = reply()?;
            if bits.len() != width.max(1)
                || !bits.bytes().all(|b| matches!(b, b'0' | b'1'))
                || (width == 0 && bits != "0")
            {
                return Err(format!("invalid two-state sense frame at tick {tick}").into());
            }
            let mut end = width;
            let mut changes = Vec::new();
            for &id in &inputs {
                let start = end - ports[id].width as usize;
                changes.push((
                    ports[id].name.as_str(),
                    u64::from_str_radix(&bits[start..end], 2)?,
                ));
                end = start;
            }
            let before = self.split.then(|| drives(runner));
            let after = runner.step_with_sample(&changes, |values| {
                self.split.then(|| pack(&ports, &outputs, |id| values[id]))
            })?;
            write!(out, "ZAMS_COSIM {tick} {}", drives(runner))?;
            if let (Some(pre), Some(post)) = (before, after) {
                write!(out, " {pre} {post}")?;
            }
            if let Some((strobe, code)) = &self.adc {
                write!(
                    out,
                    " {} {:0adc_width$b}",
                    runner.output(strobe).unwrap(),
                    runner.output(code).unwrap()
                )?;
            }
            writeln!(out)?;
            out.flush()?;
            let mut grant = reply()?;
            // A zero-delay controller has no autonomous events. A private
            // grant always expires without a new input delivery.
            while let Some(private) = grant.strip_prefix('-') {
                let until = private.parse::<u64>()?;
                if !self.renew || until <= tick || until >= stop {
                    return Err(format!("invalid private deadline {until} at {tick}").into());
                }
                tick = until;
                writeln!(out, "ZAMS_COSIM {tick} RENEW")?;
                out.flush()?;
                grant = reply()?;
            }
            let ack = grant.parse::<u64>()?;
            let deadline = if let Some(period) = self.period {
                if ack != 0 {
                    return Err("expected sampled ACK 0".into());
                }
                tick.saturating_add(period).min(stop)
            } else {
                ack
            };
            if tick == stop && deadline == stop {
                return Ok(());
            }
            if deadline <= tick || deadline > stop {
                return Err(format!("invalid deadline {deadline} at {tick}").into());
            }
            tick = deadline;
        }
    }
}
