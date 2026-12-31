//! Two independent adaptive integrations. Only the threshold interpolator
//! and the original SPICE input are common to the two solvers.
use super::*;
use crate::{characterize::segment_crossing, deck, sim, Scratch};
use std::process::Command;

pub struct Probe {
    pub node: String,
    pub rise: bool,
    pub level: f64,
}

#[derive(Debug)]
pub(super) struct NoCrossing {
    pub probe: usize,
    node: String,
}
impl std::fmt::Display for NoCrossing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "no crossing on {}", self.node)
    }
}
impl std::error::Error for NoCrossing {}

struct Crossings<'a> {
    probes: &'a [Probe],
    previous: Vec<f64>,
    time: f64,
    at: Vec<Option<f64>>,
    after: f64,
}
impl<'a> Crossings<'a> {
    fn new(probes: &'a [Probe], after: f64) -> Self {
        Self {
            probes,
            previous: vec![0.; probes.len()],
            time: -1.,
            at: vec![None; probes.len()],
            after,
        }
    }
    fn observe(&mut self, t: f64, read: impl Fn(usize) -> f64) -> Result<()> {
        if !t.is_finite() || t < self.time {
            return Err("invalid transient grid".into());
        }
        for (i, p) in self.probes.iter().enumerate() {
            let a = self.previous[i];
            let b = read(i);
            if !b.is_finite() {
                return Err("non-finite sample".into());
            }
            if self.time >= 0. {
                if let Some(crossing) = segment_crossing((self.time, a), (t, b), p.level, p.rise) {
                    if crossing >= self.after && self.at[i].replace(crossing).is_some() {
                        return Err(format!("ambiguous crossing on {}", p.node).into());
                    }
                }
            }
            self.previous[i] = b;
        }
        self.time = t;
        Ok(())
    }
    fn finish(self, stop: f64) -> Result<Vec<f64>> {
        if self.time < stop * (1. - 1e-8) {
            return Err("truncated transient".into());
        }
        self.at
            .into_iter()
            .zip(self.probes)
            .enumerate()
            .map(|(i, (at, p))| {
                let at = at.ok_or_else(|| NoCrossing {
                    probe: i,
                    node: p.node.clone(),
                })?;
                if (self.previous[i] > p.level) != p.rise {
                    return Err(format!("wrong final state on {}", p.node).into());
                }
                Ok(at)
            })
            .collect()
    }
}
pub struct Bench {
    pub scratch: Scratch,
    pub flags: BTreeMap<String, String>,
    pub ng: PathBuf,
    pub step: f64,
    pub launch: f64,
    pub stop: f64,
    pub header: String,
}
pub struct Trial {
    pub times: Vec<f64>,
    pub deck: String,
    after: f64,
}
impl Trial {
    pub fn delay(&self) -> f64 {
        self.times.last().unwrap() - self.times[0]
    }
}

impl Bench {
    // Keep the generated deck filename and line number, but never include
    // the per-process directory in deterministic diagnostics.
    pub fn reason(&self, error: impl std::fmt::Display) -> String {
        error
            .to_string()
            .replace(self.scratch.0.to_string_lossy().as_ref(), "<scratch>")
    }

    pub fn op(&self, cards: &str) -> Result<f64> {
        let file = self.scratch.0.join("op.sp");
        fs::write(&file, format!("{}{cards}.op\n.end\n", self.header))?;
        let deck = deck::load_deck(&file, &self.flags)?;
        let mut c = deck.circuit()?;
        let y = c.node("out").ok_or("missing .op output")?;
        let x = deck
            .resistances(&c)?
            .operating_point(&mut c, 0., None, None)?;
        Ok(zams_solve::voltage(&x, y))
    }
    fn tran(&self, step: f64) -> String {
        format!(".tran {:e} {:e} 0 {step:e}\n.end\n", self.step, self.stop)
    }
    pub fn run(&self, cards: &str, probes: &[Probe]) -> Result<Trial> {
        self.run_after(cards, probes, self.launch * 0.75)
    }

    pub fn run_after(&self, cards: &str, probes: &[Probe], after: f64) -> Result<Trial> {
        let file = self.scratch.0.join("path.sp");
        let save: BTreeSet<_> = probes.iter().map(|p| format!("v({})", p.node)).collect();
        let text = format!(
            "{}{cards}.save {}\n{}",
            self.header,
            save.into_iter().collect::<Vec<_>>().join(" "),
            self.tran(self.step)
        );
        fs::write(&file, &text)?;
        let deck = deck::load_transient_deck(&file, &self.flags)?;
        let mut c = deck.circuit()?;
        let nodes = probes
            .iter()
            .map(|p| c.node(&p.node).ok_or("missing probe"))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let options = crate::solver_options::Surface::Check.resolve(&self.flags)?;
        let (config, _) =
            super::super::transient_config(&deck, &mut c, &self.flags, &options, self.stop)?;
        let r = deck.resistances(&c)?;
        let mut solver = sim::start_transient(&deck, c, config, &r)?;
        let jumps = sim::prepare_transient(&mut solver, &deck, &r)?;
        let mut crossings = Crossings::new(probes, after);
        crossings.observe(0., |i| solver.voltage(nodes[i]))?;
        sim::advance(
            &mut solver,
            &deck,
            self.stop,
            &jumps,
            &r,
            &mut [],
            |_, step, _, _| {
                crossings.observe(step.end, |i| zams_solve::voltage(&step.last, nodes[i]))
            },
        )?;
        Ok(Trial {
            times: crossings.finish(self.stop)?,
            deck: text,
            after,
        })
    }

    fn reference(&self, text: &str, probes: &[Probe], after: f64) -> Result<f64> {
        let dir = &self.scratch.0.join("ngspice");
        fs::write(dir.join("reference.sp"), text)?;
        let raw = dir.join("reference.raw");
        if raw.exists() {
            fs::remove_file(&raw)?;
        }
        let mut cmd = Command::new(&self.ng);
        if self.flags.contains_key("--osdi") {
            cmd.env("HOME", dir);
        } else {
            cmd.arg("-n");
        }
        let result = cmd
            .current_dir(dir)
            .args(["-b", "-r", "reference.raw", "reference.sp"])
            .output()?;
        let log = self
            .reason(format_args!(
                "{}{}",
                String::from_utf8_lossy(&result.stdout),
                String::from_utf8_lossy(&result.stderr)
            ))
            .to_lowercase();
        if !result.status.success()
            || !raw.exists()
            || log.contains("aborted")
            || log.contains("error:")
        {
            let reason = log
                .lines()
                .find(|line| {
                    line.contains("error")
                        || line.contains("aborted")
                        || line.contains("no such command")
                })
                .unwrap_or("missing or incomplete raw plot");
            return Err(format!("standalone ngspice failed: {reason}").into());
        }
        let bytes = fs::read(raw)?;
        let marker = b"\nBinary:\n";
        let cut = bytes
            .windows(marker.len())
            .position(|w| w == marker)
            .ok_or("missing binary ngspice plot")?;
        let header = std::str::from_utf8(&bytes[..cut])?;
        let (meta, variables) = header
            .split_once("\nVariables:\n")
            .ok_or("missing variables")?;
        let field = |key: &str| {
            meta.lines()
                .find_map(|s| s.strip_prefix(key))
                .map(str::trim)
                .ok_or("missing raw field")
        };
        let width = field("No. Variables:")?.parse::<usize>()?;
        let points = field("No. Points:")?.parse::<usize>()?;
        let names: Vec<_> = variables
            .lines()
            .filter_map(|line| line.split_whitespace().nth(1))
            .collect();
        let data = &bytes[cut + marker.len()..];
        if names.len() != width
            || names.first() != Some(&"time")
            || field("Flags:")? != "real"
            || points.checked_mul(width).and_then(|n| n.checked_mul(8)) != Some(data.len())
        {
            return Err("invalid ngspice plot".into());
        }
        let cols = probes
            .iter()
            .map(|p| {
                let label = format!("v({})", p.node);
                names
                    .iter()
                    .position(|v| *v == label)
                    .ok_or("missing ngspice vector")
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let mut crossings = Crossings::new(probes, after);
        for row in data.chunks_exact(width * 8) {
            let read = |i: usize| f64::from_ne_bytes(row[i * 8..i * 8 + 8].try_into().unwrap());
            crossings.observe(read(0), |i| read(cols[i]))?;
        }
        let times = crossings.finish(self.stop)?;
        Ok(times.last().unwrap() - times[0])
    }
    pub fn gate(&self, trial: &Trial, probes: &[Probe]) -> Result<(Status, String)> {
        let z = trial.delay();
        let ng = self.reference(&trial.deck, probes, trial.after)?;
        let half = self.reference(
            &trial
                .deck
                .replace(&self.tran(self.step), &self.tran(self.step / 2.)),
            probes,
            trial.after,
        )?;
        let tol = (0.02 * ng).max(5e-12);
        let status = if (ng - half).abs() > tol / 2. {
            Status::Inconclusive
        } else if (z - ng).abs() > tol {
            Status::Fail
        } else {
            Status::Pass
        };
        Ok((
            status,
            format!(
                r#"{{"status":"{}","zams_delay":{z:e},"ngspice_delay":{ng:e},"half_step_delay":{half:e},"tolerance":{tol:e},"deck_sha256":"{}"}}"#,
                status.label(),
                digest(trial.deck.as_bytes())
            ),
        ))
    }
}
