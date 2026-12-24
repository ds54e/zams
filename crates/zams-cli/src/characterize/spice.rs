//! Independent transistor reference. Only the stimulus is shared with Bench.
use super::{
    engine, external,
    verify::{Probe, Timing},
    Result, Spec,
};
use std::{fmt::Write, fs};

pub(super) fn measure(spec: &Spec, probes: &[Probe], pi: bool) -> Result<(Vec<Timing>, Vec<f64>)> {
    let c = spec.cells[0];
    let deck = fs::read_to_string(spec.deck.as_ref().ok_or("verification requires netlist")?)?;
    let stage = crate::Scratch::new()?;
    let body = deck
        .lines()
        .take_while(|line| !line.trim().eq_ignore_ascii_case(".end"))
        .collect::<Vec<_>>()
        .join("\n");
    let v = spec.rails[0];
    // Pi probes are only for driver delay, with no grid charge measurements.
    let (leakage, mut caps) = if pi {
        (Vec::new(), Vec::new())
    } else {
        (
            truth(spec, &stage, &body)?,
            vec![(0., 0usize); c.pins.len()],
        )
    };
    let mut results = Vec::new();
    for p in probes {
        let ramp = spec.ramp(p.slew);
        let engine::Window { stop, step, .. } = engine::Window::ramp(spec, ramp, p.arc.pin);
        let up = p.input_rise();
        let mut deck = format!("* timing\n{body}\nvrail vdd 0 {v}\n");
        if pi {
            let load = p.pi_load(spec);
            writeln!(
                deck,
                "cload y 0 {:e}\nrzams y zams_far {}\nczams zams_far 0 {:e}",
                load.near, load.ohms, load.far
            )?;
        } else {
            writeln!(deck, "cload y 0 {:e}", p.load)?;
        }
        for (i, pin) in c.pins.iter().enumerate() {
            if i == p.arc.pin {
                write!(deck, "vpin{i} {pin} 0 PWL(")?;
                for (time, value) in engine::edge(spec, ramp, ramp, v, up) {
                    write!(deck, " {time:e} {value:e}")?;
                }
                deck.push_str(")\n");
            } else {
                writeln!(
                    deck,
                    "vpin{i} {pin} 0 {}",
                    if p.arc.mask & (1 << i) != 0 { v } else { 0. }
                )?;
            }
        }
        writeln!(
            deck,
            ".options reltol=1e-5\n.tran {step:e} {stop:e} 0 {step:e}"
        )?;
        for (name, f) in [("lo", spec.lo), ("mid", 0.5), ("hi", spec.hi)] {
            writeln!(
                deck,
                ".meas tran {name} when v(y)={} {}=last",
                v * f,
                p.edge()
            )?;
        }
        let i = p.arc.pin;
        // Avoid rounding a FIND request past the last accepted sample.
        let end_sample = stop - step * 0.001;
        writeln!(
            deck,
            ".meas tran q integ i(vpin{i}) from=0 to={stop:e}
.meas tran y0 find v(y) at=0
.meas tran y1 find v(y) at={end_sample:e}
.end"
        )?;
        fs::write(stage.0.join("timing.sp"), deck)?;
        let log = external::run(&stage, "ngspice", &["-n", "-b", "timing.sp"])?;
        let read = |name: &str| -> Result<f64> {
            let mut rows = log
                .lines()
                .filter_map(|line| line.split_once('='))
                .filter(|(k, _)| k.trim() == name);
            let value = rows
                .next()
                .and_then(|(_, v)| v.split_whitespace().next())
                .ok_or_else(|| format!("missing ngspice {name} at {}\n{log}", p.key(spec)))?;
            if rows.next().is_some() {
                return Err("duplicate ngspice measurement".into());
            }
            external::finite(value)
        };
        let (start, end) = (read("y0")? / v, read("y1")? / v);
        let (low, high) = if p.rise { (start, end) } else { (end, start) };
        if low.abs() > 0.01 || (high - 1.).abs() > 0.01 {
            return Err(format!("pin.function spice {}", p.key(spec)).into());
        }
        if p.grid && !pi {
            let (before, after) = p.masks();
            let q = read("q")? - leakage[before][i] * ramp - leakage[after][i] * (stop - ramp);
            caps[i].0 += q / (if up { -v } else { v }) * 1e15;
            caps[i].1 += 1;
        }
        results.push(Timing {
            delay: (read("mid")? - ramp) * 1e12,
            slew: (read("hi")? - read("lo")?).abs() / spec.derate * 1e12,
        });
    }
    Ok((
        results,
        caps.into_iter().map(|(sum, n)| sum / n as f64).collect(),
    ))
}

// Include insensitive states too. DC input currents are the leakage terms
// for the two halves of the transient charge measurement.
fn truth(s: &Spec, stage: &crate::Scratch, body: &str) -> Result<Vec<Vec<f64>>> {
    let c = s.cells[0];
    let v = s.rails[0];
    let mut deck = format!("* truth\n{body}\nvrail vdd 0 {v}\n");
    for (i, pin) in c.pins.iter().enumerate() {
        writeln!(deck, "vpin{i} {pin} 0 0")?;
    }
    deck.push_str(".control\n");
    let states = 1 << c.pins.len();
    for mask in 0..states {
        for i in 0..c.pins.len() {
            writeln!(
                deck,
                "alter vpin{i} = {}",
                if mask & (1 << i) == 0 { 0. } else { v }
            )?;
        }
        deck.push_str("op\nprint v(y)\n");
        for i in 0..c.pins.len() {
            writeln!(deck, "print i(vpin{i})")?;
        }
    }
    deck.push_str("quit\n.endc\n.end\n");
    fs::write(stage.0.join("truth.sp"), deck)?;
    let log = external::run(stage, "ngspice", &["-n", "-b", "truth.sp"])?;
    let mut rows = log
        .lines()
        .filter(|l| l.starts_with("v(y)") || l.starts_with("i(vpin"));
    let mut read = |name: &str| -> Result<f64> {
        external::finite(
            rows.next()
                .and_then(|l| l.strip_prefix(name))
                .ok_or("missing DC measurement")?
                .trim(),
        )
    };
    let mut leakage = Vec::new();
    for mask in 0..states {
        let expected = if (c.logic)(mask) { 1. } else { 0. };
        if (read("v(y) =")? / v - expected).abs() > 0.01 {
            return Err(format!("pin.function spice {}/y/{v:.9}V mask {mask}", c.name).into());
        }
        leakage.push(
            (0..c.pins.len())
                .map(|i| read(&format!("i(vpin{i}) =")))
                .collect::<Result<_>>()?,
        );
    }
    if rows.next().is_some() {
        return Err("duplicate DC measurements".into());
    }
    Ok(leakage)
}
