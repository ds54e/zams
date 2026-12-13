use super::{
    plant::Plant,
    search::{cold, Conversion, Score},
    Settings,
};
use crate::{
    digital::{DigitalBackend, PreparedSv},
    Result, Scratch,
};
use std::{
    fs,
    io::{BufRead, BufReader, Write},
    path::Path,
};

pub(super) fn rtl(s: &Settings, policy: u8) -> String {
    include_str!("controller.sv.in")
        .replace("@MSB@", &(s.bits - 1).to_string())
        .replace("@BITS@", &s.bits.to_string())
        .replace("@POLICY@", &policy.to_string())
        .replace("@WINDOW_MASK@", &(1u16 << (s.window - 1)).to_string())
        .replace("@FIRST@", &(1u16 << (s.bits - 1)).to_string())
}

fn conversion(
    prepared: &PreparedSv,
    dir: &Path,
    ng: &Path,
    plant: &Plant,
    s: &Settings,
    input: f64,
) -> Result<Conversion> {
    let (_dir, mut child) = prepared.spawn(false)?;
    let result: Result<Conversion> = (|| {
        let mut pins = child.stdin.take().ok_or("missing Icarus stdin")?;
        let lines = BufReader::new(child.stdout.take().ok_or("missing Icarus stdout")?).lines();
        let mut trials = Vec::new();
        let mut bits_left = s.bits;
        let mut waits = 0;
        let mut decisions = 0;
        for line in lines {
            let line = line?;
            let fields: Vec<_> = line.split_whitespace().collect();
            match fields.as_slice() {
                ["TRIAL", trial, enable] if bits_left > 0 => {
                    let bit = bits_left - 1;
                    let trial: u16 = trial.parse()?;
                    if trial != decisions | (1 << bit) {
                        return Err(
                            format!("RTL drove incorrect SAR trial {trial} at bit {bit}").into(),
                        );
                    }
                    trials.push(trial);
                    let cmp = match *enable {
                        "0" if bit < s.window && waits & (1 << bit) == 0 => {
                            waits |= 1 << bit;
                            false
                        }
                        "1" => {
                            let high = plant.measure(ng, dir, s, input, &trials)?;
                            if high {
                                decisions = trial;
                            }
                            bits_left -= 1;
                            high
                        }
                        _ => {
                            return Err(
                                format!("invalid RTL sample enable at bit {bit}: {enable}").into()
                            )
                        }
                    };
                    writeln!(pins, "{}", u8::from(cmp))?;
                    pins.flush()?;
                }
                ["DONE", code, "1"] if bits_left == 0 => {
                    let code = code.parse()?;
                    if code != decisions {
                        return Err("RTL code disagrees with sampled pins".into());
                    }
                    return Ok(Conversion { code, waits });
                }
                _ => return Err(format!("unexpected Icarus output {line:?}").into()),
            }
        }
        Err("Icarus ended before conversion completed".into())
    })();
    if result.is_err() {
        let _ = child.kill();
    }
    let status = child.wait()?;
    let result = result?;
    if !status.success() {
        return Err(format!("Icarus vvp exited with {status}").into());
    }
    Ok(result)
}

pub(super) fn verify(
    backend: &DigitalBackend,
    dir: &Path,
    ng: &Path,
    plant: &Plant,
    s: &Settings,
    inputs: &[f64],
    policy: u8,
) -> Result<Score> {
    fs::write(dir.join("rescue.sv"), rtl(s, policy))?;
    fs::write(
        dir.join("bench.sv"),
        include_str!("bench.sv.in").replace("@MSB@", &(s.bits - 1).to_string()),
    )?;
    let prepared = backend.prepare(
        Scratch::in_dir(dir)?,
        "rescue_bench",
        &[&dir.join("rescue.sv"), &dir.join("bench.sv")],
        None,
    )?;
    let mut score = Score::default();
    for &input in inputs {
        let observed = conversion(&prepared, dir, ng, plant, s, input)?;
        let reference = cold(s, plant, input, policy)?;
        if observed != reference {
            return Err(format!(
                "ngspice-47/Icarus replay disagrees with internal cold-start reference at input {input:e}, policy {policy}: {observed:?} vs {reference:?}"
            ).into());
        }
        score.add(s, input, observed);
    }
    Ok(score)
}
