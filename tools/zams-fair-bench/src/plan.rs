use crate::{workload::Workload, Result};
use std::collections::BTreeSet;

pub const HELP: &str = "\
zams-fair-bench [--netlist DECK] ADAPTER... [OPTIONS]

  --suite core|commercial|all Core input (default), five built-in decks, or both
  --zams EXE                  Run Zams sim with --wave-grid accepted
  --presets cx,ax,mx          Zams presets (default all)
  --threads 1,4,8             Worker counts for each preset and ngspice (default all)
  --osdi-override FILE        Pass a trusted library to Zams as --osdi
  --profile                   Include Zams startup timings inside each timed run
  --ngspice EXE               Batch transient, default solver and KLU
  --ngspice-modes default,klu Select one or both modes
  --ngspice-threads N         Override the ngspice worker count
  --command NAME THREADS EXE  Run EXE DECK OUTPUT THREADS, writing CSV or RAW
  --csv NAME THREADS FILE     Import CSV or RAW for accuracy only, never timed

  --reference NAME            Golden case (default cx-1t, or first selected cx)
  --runs N                    Runs per pair, alternating AB then BA (default 4)
  --probe NAME                Voltage column (default v(out)), time in seconds
  --threshold-v V             Interpolated crossing level (default 0.5 V)
  --code COLUMN               Compare integer codes on matching sample grids
  --bits MSB,...,LSB          Decode bit voltages at rising probe crossings
  --max-mv MV                 Peak absolute error limit (default 0)
  --rms-mv MV                 Time-weighted RMS error limit (default 0)
  --max-ps PS                 Peak absolute crossing shift limit (default 0)
                              Explicit limit requires at least one crossing
  --json FILE                 JSON destination (default stdout)
  --markdown-out FILE         Markdown leaderboard (alias --markdown, default stderr)

Commands and imports are repeatable. Timed core cases require --netlist.
Commercial decks use v(out) and deck-specific levels. For commercial or all,
use {workload} in each --csv path, e.g. waves/{workload}.csv.
Case names include worker counts, e.g. cx-1t, mx-8t, ngspice-klu-4t.
Every timed process includes setup, parsing, model load, solve and output.
See README.md for the accuracy contract and external adapter protocol.";

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Adapter {
    Zams(String),
    Ngspice(String),
    Command,
    Import,
}

impl Adapter {
    pub fn native(&self) -> bool {
        matches!(self, Self::Zams(_) | Self::Ngspice(_))
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Case {
    pub name: String,
    pub threads: usize,
    pub path: String,
    pub adapter: Adapter,
}

#[derive(Clone, Debug)]
pub(crate) struct Signals {
    pub workload: Workload,
    pub probe: String,
    pub threshold: f64,
    pub code: Option<String>,
    pub bits: Vec<String>,
}

impl Signals {
    pub fn new(workload: Workload) -> Self {
        Self {
            workload,
            probe: "v(out)".into(),
            threshold: workload.spec().1,
            code: None,
            bits: vec![],
        }
    }

    pub fn names(&self) -> impl Iterator<Item = &String> {
        std::iter::once(&self.probe)
            .chain(&self.code)
            .chain(&self.bits)
    }
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Limits {
    pub peak_mv: f64,
    pub rms_mv: f64,
    pub crossing_ps: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct Plan {
    pub(crate) suite: String,
    pub(crate) cases: Vec<Case>,
    pub(crate) reference: usize,
    pub(crate) netlist: Option<String>,
    pub(crate) osdi: Option<String>,
    pub(crate) profile: bool,
    pub(crate) runs: usize,
    pub(crate) signals: Signals,
    pub(crate) limits: Limits,
    pub json_path: Option<String>,
    pub markdown_path: Option<String>,
}

fn number(value: &str, flag: &str) -> Result<f64> {
    let n: f64 = value.parse()?;
    if !n.is_finite() || (flag != "--threshold-v" && n < 0.0) {
        return Err(format!("invalid {flag} {value}").into());
    }
    Ok(n)
}

fn count(value: &str) -> Result<usize> {
    let n = value.parse()?;
    if n == 0 {
        return Err("counts must be positive".into());
    }
    Ok(n)
}

fn selection(value: &str, allowed: &[&str]) -> Result<Vec<String>> {
    let mut selected = Vec::new();
    for item in value.split(',') {
        if !allowed.contains(&item) || selected.iter().any(|x| x == item) {
            return Err(format!("choose distinct entries from {}", allowed.join(",")).into());
        }
        selected.push(item.to_owned());
    }
    Ok(selected)
}

impl Plan {
    pub fn parse(args: impl IntoIterator<Item = String>) -> Result<Self> {
        let mut plan = Plan {
            suite: "core".into(),
            cases: Vec::new(),
            reference: 0,
            netlist: None,
            osdi: None,
            profile: false,
            runs: 4,
            signals: Signals::new(Workload::Core),
            limits: Limits::default(),
            json_path: None,
            markdown_path: None,
        };
        let mut reference = None;
        let mut zams = None;
        let mut ngspice = None;
        let mut threads = vec![1, 4, 8];
        let mut ng_threads = None;
        let mut presets = vec!["cx".to_owned(), "ax".to_owned(), "mx".to_owned()];
        let mut modes = vec!["default".to_owned(), "klu".to_owned()];
        let mut external = Vec::new();
        let mut seen = BTreeSet::new();
        let mut args = args.into_iter();
        while let Some(mut flag) = args.next() {
            if flag == "--markdown-out" {
                flag = "--markdown".into();
            }
            if !matches!(flag.as_str(), "--csv" | "--command") && !seen.insert(flag.clone()) {
                return Err(format!("duplicate {flag}").into());
            }
            let mut next = || {
                args.next()
                    .filter(|value| !value.is_empty() && !value.starts_with("--"))
                    .ok_or_else(|| format!("missing value for {flag}"))
            };
            match flag.as_str() {
                "--suite" => plan.suite = next()?,
                "--netlist" => plan.netlist = Some(next()?),
                "--reference" => reference = Some(next()?),
                "--runs" => plan.runs = count(&next()?)?,
                "--zams" => zams = Some(next()?),
                "--presets" => presets = selection(&next()?, &["cx", "ax", "mx"])?,
                "--threads" => {
                    threads = selection(&next()?, &["1", "4", "8"])?
                        .iter()
                        .map(|s| count(s))
                        .collect::<Result<_>>()?;
                }
                "--osdi-override" => plan.osdi = Some(next()?),
                "--profile" => plan.profile = true,
                "--ngspice" => ngspice = Some(next()?),
                "--ngspice-threads" => ng_threads = Some(vec![count(&next()?)?]),
                "--ngspice-modes" => modes = selection(&next()?, &["default", "klu"])?,
                "--csv" | "--command" => external.push(Case {
                    name: next()?,
                    threads: count(&next()?)?,
                    path: next()?,
                    adapter: if flag == "--command" {
                        Adapter::Command
                    } else {
                        Adapter::Import
                    },
                }),
                "--probe" => plan.signals.probe = next()?,
                "--code" => plan.signals.code = Some(next()?),
                "--bits" => plan.signals.bits = next()?.split(',').map(String::from).collect(),
                "--threshold-v" => plan.signals.threshold = number(&next()?, &flag)?,
                "--max-mv" => plan.limits.peak_mv = number(&next()?, &flag)?,
                "--rms-mv" => plan.limits.rms_mv = number(&next()?, &flag)?,
                "--max-ps" => plan.limits.crossing_ps = Some(number(&next()?, &flag)?),
                "--json" => plan.json_path = Some(next()?),
                "--markdown" => plan.markdown_path = Some(next()?),
                _ => return Err(format!("unknown option {flag}").into()),
            }
        }

        if !matches!(plan.suite.as_str(), "core" | "commercial" | "all") {
            return Err("expected --suite core, commercial or all".into());
        }
        let core_flags = ["--netlist", "--code", "--bits", "--threshold-v"];
        if plan.suite == "commercial"
            && (core_flags.iter().any(|f| seen.contains(*f)) || plan.signals.probe != "v(out)")
        {
            return Err("commercial supplies its own decks, v(out) probe and thresholds".into());
        }
        if plan.json_path.is_some() && plan.json_path == plan.markdown_path {
            return Err("use distinct report files".into());
        }
        if zams.is_none() && (plan.profile || plan.osdi.is_some() || seen.contains("--presets")) {
            return Err("Zams options require --zams".into());
        }
        if ngspice.is_none() && (ng_threads.is_some() || seen.contains("--ngspice-modes")) {
            return Err("ngspice options require --ngspice".into());
        }
        let native = zams.is_some() || ngspice.is_some();
        if !native && seen.contains("--threads") {
            return Err("--threads requires --zams or --ngspice".into());
        }
        if plan.signals.bits.len() > 64
            || (plan.signals.code.is_some() && !plan.signals.bits.is_empty())
        {
            return Err("choose --code or --bits (1 to 64 bits)".into());
        }
        let mut names = BTreeSet::new();
        for name in plan.signals.names() {
            if name.is_empty()
                || name.contains([',', '\n', '\r'])
                || name.trim() != name
                || !names.insert(name.to_ascii_lowercase())
            {
                return Err("expected distinct signal names".into());
            }
            if native {
                let node = name
                    .strip_prefix("v(")
                    .and_then(|s| s.strip_suffix(')'))
                    .unwrap_or("");
                if node.is_empty()
                    || !node
                        .chars()
                        .all(|c| c.is_ascii_alphanumeric() || "_.$:/-[]".contains(c))
                {
                    return Err(format!("expected a single-node voltage probe, got {name}").into());
                }
            }
        }
        if let Some(path) = zams {
            for preset in presets {
                for &n in &threads {
                    plan.cases.push(Case {
                        name: format!("{preset}-{n}t"),
                        threads: n,
                        path: path.clone(),
                        adapter: Adapter::Zams(preset.clone()),
                    });
                }
            }
        }
        if let Some(path) = ngspice {
            for mode in modes {
                for &n in ng_threads.as_ref().unwrap_or(&threads) {
                    plan.cases.push(Case {
                        name: format!("ngspice-{mode}-{n}t"),
                        threads: n,
                        path: path.clone(),
                        adapter: Adapter::Ngspice(mode.clone()),
                    });
                }
            }
        }
        plan.cases.extend(external);
        if plan.cases.len() < 2 {
            return Err("select at least two cases, see --help".into());
        }
        let mut labels = BTreeSet::new();
        for case in &plan.cases {
            if !case
                .name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || "._-".contains(c))
                || !labels.insert(&case.name)
            {
                return Err(format!("invalid or duplicate case name {}", case.name).into());
            }
            if matches!(case.adapter, Adapter::Import) {
                if plan.suite != "core" && !case.path.contains("{workload}") {
                    return Err("suite imports require {workload} in --csv paths".into());
                }
            } else if plan.netlist.is_none() && plan.suite != "commercial" {
                return Err("timed cases require --netlist".into());
            }
        }
        plan.reference = match reference {
            Some(label) => plan
                .cases
                .iter()
                .position(|c| c.name == label)
                .ok_or_else(|| format!("unknown reference {label}"))?,
            None => plan
                .cases
                .iter()
                .position(|c| c.name == "cx-1t" && matches!(c.adapter, Adapter::Zams(_)))
                .or_else(|| {
                    plan.cases
                        .iter()
                        .position(|c| matches!(&c.adapter, Adapter::Zams(p) if p == "cx"))
                })
                .ok_or("select --reference NAME when cx is absent")?,
        };
        Ok(plan)
    }
}
