//! Local fixture for historical scheduler tests. No process transport.
use crate::{
    cli::{interface, parse, HELP},
    standalone, Design, PROTOCOL,
};
use crate::{wire, DigitalBackend, Direction, Event, Layout, Machine, Result};
use std::collections::BTreeSet;
use std::ffi::OsString;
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
/// Run with injectable streams. Arguments exclude `argv[0]`. Each factory call
/// must create a pristine instance, including calls made during restore.
pub fn run<B: DigitalBackend>(
    args: impl IntoIterator<Item = impl Into<OsString>>,
    mut input: impl BufRead,
    mut out: impl Write,
    load: impl Fn(&Design) -> Result<B>,
) -> Result<()> {
    let args: Vec<OsString> = args.into_iter().map(Into::into).collect();
    if let [arg] = &args[..] {
        match arg.to_str() {
            Some("--protocol") => return Ok(writeln!(out, "{PROTOCOL}")?),
            Some("--help" | "-h") => return Ok(writeln!(out, "{HELP}")?),
            _ => {}
        }
    }
    let mut clean = Vec::new();
    let mut bridge = Bridge::default();
    let mut args = args.into_iter();
    let mut event = false;
    let mut seen = BTreeSet::new();
    while let Some(arg) = args.next() {
        let mut value = || {
            args.next()
                .and_then(|s| s.into_string().ok())
                .ok_or("missing test argument")
        };
        match arg.to_str() {
            Some("--event") => {
                event = true;
                clean.push("--stdio".into());
            }
            Some("--stop") => bridge.stop = Some(wire::decimal(&value()?)?),
            Some("--period") => bridge.period = Some(wire::decimal(&value()?)?),
            Some("--renew") => bridge.renew = true,
            Some("--adc") => bridge.adc = Some((value()?, value()?)),
            _ => {
                clean.push(arg);
                continue;
            }
        }
        if !seen.insert(arg) {
            return Err("duplicate test option".into());
        }
    }
    let (design, mode, pins) = parse(&clean)?;
    let mode = if event { "--event" } else { mode };
    bridge.inputs = pins.inputs;
    bridge.outputs = pins.outputs;
    bridge.split = pins.split;
    bridge.no_inputs = pins.no_inputs;
    bridge.no_outputs = pins.no_outputs;
    if mode != "--event" && bridge != Bridge::default() {
        return Err("bridge options require --event".into());
    }
    let backend = load(&design)?;
    match mode {
        "--emit-ports" => interface(
            &Layout::new(backend.ports())?.ports,
            |_| false,
            &design.top,
            &mut out,
        ),
        "--event" => bridge.run(Machine::new(backend)?, &mut input, &mut out),
        _ => standalone::run(
            Machine::new(backend)?,
            &design,
            || load(&design),
            &mut input,
            &mut out,
        ),
    }
}
