//! Standalone checkpoints are a versioned journal of complete deliveries.
//! Replaying them also restores edge history and hidden sequential state.
use crate::{wire, Design, DigitalBackend, Direction, Language, Machine, Result};
use std::fmt::Write as _;
use std::io::{BufRead, Write};

const MAX_COMMAND: usize = 64 * 1024 * 1024;
// Every accepted journal must fit back into one restore_state command
// after appending the 16-byte checksum and hex encoding the image.
const MAX_LOG: usize = (MAX_COMMAND - "restore_state ".len()) / 2 - 16;

enum Journal {
    Recording(String),
    Overflowed { steps: u64 },
}

impl Journal {
    fn record<B: DigitalBackend>(
        &mut self,
        machine: &Machine<B>,
        record_size: usize,
    ) -> Result<()> {
        let steps = machine.tick.expect("completed standalone step");
        let layout = &machine.layout;
        let log = match self {
            Self::Recording(log) if record_size <= MAX_LOG - log.len() => log,
            _ => {
                *self = Self::Overflowed { steps };
                return Ok(());
            }
        };
        log.push_str("DRIVE ");
        layout.pack(&layout.inputs, log, |id| Ok(machine.inputs[id]))?;
        log.push(' ');
        machine.drives(&layout.outputs, log)?;
        log.push('\n');
        Ok(())
    }

    fn contents(&self) -> Result<&str> {
        match self {
            Self::Recording(log) => Ok(log),
            Self::Overflowed { steps } => Err(format!(
                "cannot save_state after {steps} steps: standalone checkpoint journal limit of {MAX_LOG} bytes exceeded"
            ).into()),
        }
    }
}

// Stable FNV-1a for detecting accidental corruption and design mismatch.
fn checksum(text: &str) -> u64 {
    text.bytes().fold(0xcbf29ce484222325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
    })
}

fn header<B: DigitalBackend>(machine: &Machine<B>, design: &Design) -> Result<String> {
    let lang = match design.lang {
        Language::Sv => "sv",
        Language::Veryl => "veryl",
        Language::Mixed => "mixed",
    };
    let mut identity = format!("{lang} {}\n", design.top);
    for p in &machine.layout.ports {
        let tag = if p.direction == Direction::Input {
            'i'
        } else {
            'o'
        };
        writeln!(identity, "{tag} {} {}", p.name, p.width)?;
    }
    let id = machine.backend.design_id();
    if id.is_empty() {
        return Err("empty backend design identity".into());
    }
    identity.push('\0');
    identity.push_str(id);
    Ok(format!("ZCR3 {:016x}\n", checksum(&identity)))
}

fn save(log: &str, out: &mut impl Write) -> Result<()> {
    let tail = format!("{:016x}", checksum(log));
    let mut reply = String::from("state ");
    for byte in log.bytes().chain(tail.bytes()) {
        write!(reply, "{byte:02x}")?;
    }
    writeln!(out, "{reply}")?;
    Ok(())
}

fn restore<B: DigitalBackend>(
    hex: &str,
    expected_header: &str,
    design: &Design,
    load: &impl Fn() -> Result<B>,
) -> Result<(Machine<B>, String)> {
    if !hex.len().is_multiple_of(2) || !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err("invalid checkpoint hex".into());
    }
    let bytes = (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    if !bytes.is_ascii() || bytes.len() < 16 {
        return Err("invalid checkpoint".into());
    }
    let mut log = String::from_utf8(bytes)?;
    let tail = log.split_off(log.len() - 16);
    if tail != format!("{:016x}", checksum(&log)) || !log.ends_with('\n') {
        return Err("checkpoint checksum or framing mismatch".into());
    }
    let records = log
        .strip_prefix(expected_header)
        .ok_or("incompatible checkpoint")?;
    let mut fresh = Machine::new(load()?)?;
    if header(&fresh, design)? != expected_header {
        return Err("backend changed during restore".into());
    }
    let mut inputs = vec![0; fresh.inputs.len()];
    let mut drives = String::new();
    for (index, record) in records.split_terminator('\n').enumerate() {
        let (bits, expected) = record
            .strip_prefix("DRIVE ")
            .and_then(|s| s.split_once(' '))
            .ok_or("invalid checkpoint record")?;
        fresh
            .layout
            .unpack(&fresh.layout.inputs, bits, &mut inputs)?;
        fresh.step(&inputs, None)?;
        drives.clear();
        fresh.drives(&fresh.layout.outputs, &mut drives)?;
        if drives != expected {
            return Err(format!("checkpoint DRIVE mismatch at step {}", index + 1).into());
        }
    }
    Ok((fresh, log))
}

pub(crate) fn run<B: DigitalBackend>(
    mut machine: Machine<B>,
    design: &Design,
    load: impl Fn() -> Result<B>,
    input: &mut impl BufRead,
    out: &mut impl Write,
) -> Result<()> {
    let expected_header = header(&machine, design)?;
    // Packed widths are fixed by the design, including empty bus placeholders.
    // Check the size before allocating or formatting each complete record.
    let layout = &machine.layout;
    let record_size = "DRIVE  \n".len()
        + layout.width(&layout.inputs).max(1)
        + layout.width(&layout.outputs).max(1);
    let mut journal = Journal::Recording(expected_header.clone());
    let mut command = Vec::new();
    let mut reply = String::new();
    let mut levels = vec![0; machine.inputs.len()];
    let mut seen = vec![false; levels.len()];
    while let Some(line) = wire::line(input, MAX_COMMAND, &mut command)? {
        let mut words = line.split(' ');
        match words.next() {
            Some("quit") if words.next().is_none() => break,
            Some("outputs") if words.next().is_none() => (),
            Some("save_state") if words.next().is_none() => {
                let log = journal.contents()?;
                // Restore reports every output, even for an empty journal
                // before the first reset. Validate them before writing state.
                for &id in &machine.layout.outputs {
                    machine.output(id)?;
                }
                save(log, out)?;
                out.flush()?;
                continue;
            }
            Some("restore_state") => {
                let hex = words
                    .next()
                    .filter(|_| words.next().is_none())
                    .ok_or("expected restore_state HEX")?;
                let (fresh, log) = restore(hex, &expected_header, design, &load)?;
                machine = fresh;
                journal = Journal::Recording(log);
            }
            Some("step") => {
                let layout = &machine.layout;
                levels.copy_from_slice(&machine.inputs);
                seen.fill(false);
                for pair in words {
                    let (name, value) = pair.split_once('=').ok_or("expected INPUT=UINT")?;
                    let id = layout.lookup(name, Direction::Input)?;
                    if seen[id] {
                        return Err(format!("duplicate input {name}").into());
                    }
                    seen[id] = true;
                    levels[id] = layout.ports[id].check(wire::decimal(value)?)?;
                }
                machine.step(&levels, None)?;
                journal.record(&machine, record_size)?;
            }
            _ => return Err("invalid standalone command".into()),
        }
        reply.clear();
        reply.push_str("outputs");
        for &id in &machine.layout.outputs {
            write!(
                reply,
                " {}={}",
                machine.layout.ports[id].name,
                machine.output(id)?
            )?;
        }
        writeln!(out, "{reply}")?;
        out.flush()?;
    }
    Ok(())
}
