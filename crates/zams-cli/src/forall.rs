//! Exhaustive two-state SV executions at the AMS sampling boundary.
use crate::{
    digital::{PinProtocol, PreparedSv, SV_FLAGS},
    number, parse_flags,
    rerun::{pin_tick, Experiment},
    Result,
};
use std::{
    collections::BTreeMap,
    io::{BufRead, BufReader, Write},
    path::Path,
    sync::mpsc::{sync_channel, RecvTimeoutError},
    time::Duration,
};
use zams_api::{A2dTick, SvTick};
use zams_cli::replay::quotient::{World, WorldTree};
use zams_solve::Logic;

const HELP: &str = "Usage: zams forall --sv TOP.sv --bits N --netlist DECK --inputs NODE,...
  --rail NODE --output CMP --threshold VOLTS [--initial BITS] [--sv-backend icarus|xezim|cmd] [--sv-bin PATH]
  [--independent-mask HEX] [--a2d-tick both|nearest|floor] [--window LOW,HIGH]
  [--por NODE --por-window LOW,HIGH] [--max-worlds N] [--max-forks N]
The POR input accepts a bare node, V(node) or V(node,ref).
Explore all assignments of 0..16 configuration bits. Each ambiguous sample in
a voltage window forks into concrete 0 and 1. Both tick policies run by default.
Compare the timed drives and pins.result(value) while varying the mask (default all).
Print one CSV row per completed execution and the first dependence witness on stderr.
Timed samples and checks must fall on whole picoseconds.
See examples/forall.md for the SystemVerilog boundary tasks.";

#[derive(Clone, PartialEq, Eq)]
struct Observation {
    world: usize,
    value: u64,
    checks: Vec<(SvTick, bool)>,
}

impl PreparedSv {
    fn execute(
        &self,
        cfg: u16,
        stop: SvTick,
        mut world: World<'_>,
        choices: &mut Choices,
        guards: &[(usize, usize)],
    ) -> Result<Observation> {
        let (_dir, mut child) = self.spawn(false)?;
        // A simulation-time cutoff can hide a check after pins.result. Wait
        // for EOF instead, bounding only the wait for SV, never analog work.
        let stdout = child.stdout.take().unwrap();
        let (send, lines) = sync_channel(1);
        let reader = std::thread::spawn(move || -> std::io::Result<()> {
            for line in BufReader::new(stdout).lines() {
                let line = line?;
                if line.trim_start().starts_with("AMS_") && send.send(line).is_err() {
                    break;
                }
            }
            Ok(())
        });
        let mut checks = Vec::new();
        let run = (|| -> Result<u64> {
            let mut reply = child.stdin.take().unwrap();
            let mut result = None;
            loop {
                let line = match lines.recv_timeout(Duration::from_secs(5)) {
                    Ok(line) => line,
                    Err(RecvTimeoutError::Disconnected) => break,
                    Err(RecvTimeoutError::Timeout) => {
                        return Err("inconclusive: timed out waiting for SV completion".into());
                    }
                };
                let mut fields = line.split_whitespace();
                match fields.next() {
                    Some("AMS_CFG") => writeln!(reply, "{cfg}")?,
                    Some("AMS_SAMPLE") => {
                        let tick = pin_tick(fields.next().ok_or("missing tick")?)?;
                        let channel: usize = fields.next().ok_or("missing channel")?.parse()?;
                        let pins = fields
                            .next()
                            .ok_or("missing pins")?
                            .bytes()
                            .rev()
                            .map(|b| match b {
                                b'0' => Ok(false),
                                b'1' => Ok(true),
                                _ => Err("non-concrete D2A drive"),
                            })
                            .collect::<std::result::Result<Vec<_>, _>>()?;
                        let &(lo, hi) = guards.get(channel).ok_or("unbound sample channel")?;
                        let low = world.exchange(tick, &pins, lo)?;
                        let high = if hi == lo {
                            low
                        } else {
                            world.exchange(tick, &pins, hi)?
                        };
                        let bit = match (low, high) {
                            (Logic::Low, Logic::Low) => false,
                            (Logic::High, Logic::High) => true,
                            _ => choices.sample()?,
                        };
                        writeln!(reply, "{}", u8::from(bit))?;
                    }
                    Some("AMS_CHECK") => {
                        let tick = pin_tick(fields.next().ok_or("missing check time")?)?;
                        if tick > stop {
                            return Err(format!(
                                "pins.check at {} ps exceeds .tran stop {} ps",
                                tick.0, stop.0
                            )
                            .into());
                        }
                        let ok = match fields.next() {
                            Some("1") => true,
                            Some("0") => false,
                            _ => return Err("non-concrete SV check".into()),
                        };
                        checks.push((tick, ok));
                    }
                    Some("AMS_RESULT") => {
                        let fs: u64 = fields.next().ok_or("missing result time")?.parse()?;
                        if u128::from(fs) > u128::from(stop.0) * 1000 {
                            return Err(format!(
                                "pins.result at {fs} fs exceeds .tran stop {} ps",
                                stop.0
                            )
                            .into());
                        }
                        let value = u64::from_str_radix(fields.next().ok_or("missing result")?, 16)
                            .map_err(|_| format!("non-concrete SV result for config {cfg:#x}"))?;
                        if result.replace(value).is_some() {
                            return Err("duplicate SV result".into());
                        }
                    }
                    _ => continue,
                }
                if fields.next().is_some() {
                    return Err(format!("malformed boundary message: {line}").into());
                }
            }
            result.ok_or_else(|| "SV exited without pins.result".into())
        })();
        drop(lines);
        if run.is_err() {
            let _ = child.kill();
        }
        let status = child.wait()?;
        reader.join().map_err(|_| "SV reader panicked")??;
        let result = run?;
        if !status.success() {
            return Err(format!("SV config {cfg:#x} exited with {status}").into());
        }
        if choices.used != choices.path.len() {
            return Err("SV did not reproduce the sample prefix".into());
        }
        Ok(Observation {
            world: world.finish()?,
            value: result,
            checks,
        })
    }
}

struct Choices<'a> {
    path: Vec<bool>,
    used: usize,
    alternatives: &'a mut Vec<Vec<bool>>,
    limit: usize,
    forks: &'a mut usize,
}

impl Choices<'_> {
    fn sample(&mut self) -> Result<bool> {
        if self.used == self.path.len() {
            if *self.forks >= self.limit {
                return Err("inconclusive: ambiguous sample fork limit exceeded".into());
            }
            *self.forks += 1;
            let mut other = self.path.clone();
            other.push(true);
            self.alternatives.push(other);
            self.path.push(false);
        }
        let bit = self.path[self.used];
        self.used += 1;
        Ok(bit)
    }
}

fn window(s: &str) -> Result<(f64, f64)> {
    let (lo, hi) = s.split_once(',').ok_or("window needs LOW,HIGH")?;
    let (lo, hi) = (number("window low", lo)?, number("window high", hi)?);
    if lo >= hi {
        return Err("window needs LOW < HIGH".into());
    }
    Ok((lo, hi))
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let allowed: &[&str] = &[
        "--sv",
        "--netlist",
        "--inputs",
        "--rail",
        "--output",
        "--initial",
        "--threshold",
        "--bits",
        "--window",
        "--por",
        "--por-window",
        "--independent-mask",
        "--a2d-tick",
        "--max-worlds",
        "--max-forks",
    ];
    let Some(flags) = parse_flags(args, &[allowed, SV_FLAGS].concat())? else {
        println!("{HELP}");
        return Ok(());
    };
    let get = |key: &str| flags.get(key).ok_or_else(|| format!("missing {key}"));
    let bits: u32 = crate::integer(get("--bits")?)?;
    if bits > 16 {
        return Err("--bits exceeds 16".into());
    }
    let count = 1u32 << bits;
    let mask = match flags.get("--independent-mask") {
        Some(s) => u16::from_str_radix(s.trim_start_matches("0x"), 16)?,
        None => (count - 1) as u16,
    };
    if u32::from(mask) >= count {
        return Err("mask exceeds configuration width".into());
    }
    let policies: &[A2dTick] = match flags
        .get("--a2d-tick")
        .map(String::as_str)
        .unwrap_or("both")
    {
        "both" => &[A2dTick::Nearest, A2dTick::Floor],
        "nearest" => &[A2dTick::Nearest],
        "floor" => &[A2dTick::Floor],
        _ => return Err("invalid --a2d-tick".into()),
    };
    let limit = |key: &str, default: usize| -> Result<usize> {
        Ok(flags
            .get(key)
            .map(|s| crate::integer(s))
            .transpose()?
            .unwrap_or(default))
    };
    let max_worlds = limit("--max-worlds", 1024)?;
    let max_forks = limit("--max-forks", 1023)?;
    let exp = Experiment::parse(&flags)?;
    let mut channels = vec![(
        exp.output.as_str(),
        flags
            .get("--window")
            .map(|s| window(s))
            .transpose()?
            .unwrap_or((exp.threshold, exp.threshold)),
    )];
    match (flags.get("--por"), flags.get("--por-window")) {
        (Some(node), Some(range)) => {
            channels.push((node, window(range)?));
        }
        (None, None) => {}
        _ => return Err("use --por and --por-window together".into()),
    }
    let mut thresholds = Vec::new();
    let mut guards = Vec::new();
    for (name, (lo, hi)) in channels {
        let first = thresholds.len();
        thresholds.push((name, lo));
        if hi != lo {
            thresholds.push((name, hi));
        }
        guards.push((first, thresholds.len() - 1));
    }
    let mut tree = WorldTree::new(exp.bridge_with(&thresholds)?)?;
    let runner = exp.prepare(Path::new(get("--sv")?), PinProtocol::Forall)?;
    let mut witness = None;
    let mut runs = 0;
    let mut failing_runs = 0;
    println!("assignment,a2d_tick,choices,analog_world,result,failed_checks");
    let mut reference = BTreeMap::new();
    let mut tick_witness = None;
    for index in 0..count {
        let cfg = index as u16;
        let mut first_policy = None;
        for (axis, &policy) in policies.iter().enumerate() {
            let mut pending = vec![Vec::new()];
            let mut outcomes = BTreeMap::new();
            let mut forks = 0;
            while let Some(path) = pending.pop() {
                let mut choices = Choices {
                    path,
                    used: 0,
                    alternatives: &mut pending,
                    limit: max_forks,
                    forks: &mut forks,
                };
                let observation = runner
                    .execute(cfg, exp.stop, tree.begin(policy), &mut choices, &guards)
                    .map_err(|e| {
                        format!(
                            "cfg={cfg:#x} policy={policy:?} choices={:?}: {e}",
                            choices.path
                        )
                    })?;
                if tree.analog_worlds() > max_worlds {
                    return Err("inconclusive: analog world limit exceeded".into());
                }
                let path: String = choices
                    .path
                    .iter()
                    .map(|b| if *b { '1' } else { '0' })
                    .collect();
                let mut failures = observation.checks.iter().filter(|(_, ok)| !ok);
                let failed_count = failures.clone().count();
                if let Some((at, _)) = failures.next() {
                    if failing_runs == 0 {
                        eprintln!(
                            "check witness cfg={cfg:#x} tick={policy:?} choices={path} at={}ps",
                            at.0
                        );
                    }
                    failing_runs += 1;
                }
                println!(
                    "{cfg},{policy:?},{path},{},{},{}",
                    observation.world, observation.value, failed_count
                );
                outcomes.insert(choices.path, observation);
                runs += 1;
            }
            let base = cfg & !mask;
            if cfg == base {
                reference.insert((axis, base), outcomes.clone());
            } else if reference[&(axis, base)] != outcomes && witness.is_none() {
                witness = Some((base, cfg, policy));
            }
            if axis == 0 {
                first_policy = Some(outcomes);
            } else if first_policy.as_ref() != Some(&outcomes) && tick_witness.is_none() {
                tick_witness = Some(cfg);
            }
        }
    }
    if let Some((base, cfg, policy)) = witness {
        eprintln!("dependence witness {base:#x} {cfg:#x} {policy:?}");
    }
    if let Some(cfg) = tick_witness {
        eprintln!("tick witness cfg={cfg:#x} Nearest vs Floor");
    }
    let tick_independent = if policies.len() == 1 {
        "untested"
    } else if tick_witness.is_none() {
        "true"
    } else {
        "false"
    };
    eprintln!(
        "assignments={count} executions={runs} analog_worlds={} analog_steps={} failing_executions={failing_runs} config_independent={} tick_independent={tick_independent} independent={}",
        tree.analog_worlds(),
        tree.analog_steps(),
        witness.is_none(),
        witness.is_none() && tick_witness.is_none()
    );
    Ok(())
}
