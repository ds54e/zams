//! Compatibility with the existing zams cosim command backend. It validates
//! ANSI port declarations before launching the peer, then passes a generated
//! harness as its last argument. Only read the pin layout and timing metadata
//! from that file. All executable logic comes from the sibling Veryl source.
use super::{Bridge, Result};
use std::{fmt::Write, fs, path::Path};
use zams_vams::VerylRunner;

pub(crate) fn interface(top: &str, runner: &VerylRunner) -> String {
    let mut text = format!("module {top}(");
    for (i, port) in runner.ports().iter().enumerate() {
        if i > 0 {
            text.push_str(", ");
        }
        write!(
            text,
            "{} [{}:0] {}",
            port.direction,
            port.width - 1,
            port.name
        )
        .unwrap();
    }
    text.push_str("); endmodule\n");
    text
}

pub(crate) fn run(ports: &Path, harness: &Path) -> Result<()> {
    if !ports.extension().is_some_and(|s| s == "ports") {
        return Err("expected a .ports file from --emit-ports".into());
    }
    let text = fs::read_to_string(harness)?;
    let (top, bridge) = parse(&text).map_err(|e| format!("{}: {e}", harness.display()))?;
    let mut runner = VerylRunner::load(ports.with_extension("veryl"), top)?;
    if fs::read_to_string(ports)?.trim() != interface(top, &runner).trim() {
        return Err(format!("{}: stale interface, rerun --emit-ports", ports.display()).into());
    }
    bridge.run(&mut runner)
}

fn parse(text: &str) -> Result<(&str, Bridge)> {
    if !text.contains("module zams_cosim_harness;")
        || text.contains("real_sense_")
        || text.contains("real_drive_")
        || text.contains("ZAMS_COSIM_UDN_V1")
    {
        return Err("expected a digital Zams command harness".into());
    }
    let field = |prefix: &str| {
        text.lines()
            .find_map(|line| line.trim().strip_prefix(prefix)?.strip_suffix(';'))
    };
    let period = field("localparam time period_ticks = 64'd")
        .map(str::parse)
        .transpose()?;
    let stop = field("stop_tick = 64'd")
        .ok_or("missing stop tick")?
        .parse()?;
    let (top, pins) = text
        .lines()
        .find_map(|line| line.trim().strip_suffix(");")?.split_once(" dut("))
        .ok_or("missing DUT connections")?;
    let mut bridge = Bridge {
        stop: Some(stop),
        period,
        split: text.contains("before_reply, after_reply"),
        renew: period.is_none() && text.contains("ZAMS_COSIM_RENEW_V1"),
        ..Bridge::default()
    };
    let mut sense_width = 0usize;
    let mut drive_width = 0usize;
    for pin in pins.split(',').filter(|s| !s.is_empty()) {
        let (name, binding) = pin
            .trim()
            .strip_prefix('.')
            .and_then(|s| s.strip_suffix("])"))
            .and_then(|s| s.split_once('('))
            .ok_or("invalid DUT pin")?;
        let (bus, range) = binding.split_once('[').ok_or("expected a digital bus")?;
        let (ports, offset) = match bus {
            "senses" => (&mut bridge.inputs, &mut sense_width),
            "drives" => (&mut bridge.outputs, &mut drive_width),
            _ => return Err(format!("unsupported binding {binding}").into()),
        };
        let (hi, lo) = range.split_once(':').ok_or("invalid bus range")?;
        let end = hi.parse::<usize>()?.checked_add(1).ok_or("bus overflow")?;
        if lo.parse::<usize>()? != *offset || end <= *offset {
            return Err(format!("invalid {bus} layout at {name}").into());
        }
        ports.push(format!("{name}:{}", end - *offset));
        *offset = end;
    }
    if let Some(strobe) = field("wire adc_strobe = dut.") {
        let code = text
            .lines()
            .find_map(|line| line.split_once(", adc_strobe, dut.")?.1.strip_suffix(");"))
            .ok_or("missing ADC code")?;
        bridge.adc = Some((strobe.into(), code.into()));
    }
    Ok((top, bridge))
}
