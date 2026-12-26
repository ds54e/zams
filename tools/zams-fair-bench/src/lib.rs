//! Paired transient benchmarks. A report exists only after every run passes.

mod adapter;
mod metrics;
mod plan;
mod report;
mod sha256;
mod wave;
mod workload;

pub use plan::{Plan, HELP};
pub use report::Report;

use adapter::Profile;
use metrics::{compare, Accuracy};
use plan::Adapter;
use std::{collections::BTreeMap, fs, path::Path, rc::Rc};
use wave::Wave;

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Default)]
struct Row {
    wall_ns: Vec<u64>,
    profiles: Vec<Profile>,
    ratios: Vec<f64>,
    accuracy: Accuracy,
}

// Each measured comparison gets its own adjacent reference run. When the
// reference is imported, alternate whole blocks and suppress speedups.
fn schedule(
    timed: &[usize],
    reference: usize,
    runs: usize,
) -> impl Iterator<Item = Vec<usize>> + '_ {
    let paired = timed.contains(&reference) && timed.len() > 1;
    let runs = if timed.is_empty() { 0 } else { runs };
    (0..runs).flat_map(move |round| {
        let reverse = round % 2 == 1;
        (0..timed.len()).filter_map(move |i| {
            let case = timed[if reverse { timed.len() - 1 - i } else { i }];
            if !paired {
                Some(vec![case])
            } else if case == reference {
                None
            } else if reverse {
                Some(vec![case, reference])
            } else {
                Some(vec![reference, case])
            }
        })
    })
}

#[derive(Default)]
struct Gate<'a> {
    golden: Option<Rc<Wave>>,
    // Compare threads and repeats only within a single native preset/solver.
    by_mode: BTreeMap<&'a Adapter, (&'a str, Rc<Wave>)>,
}

impl<'a> Gate<'a> {
    fn import(&mut self, plan: &'a Plan, index: usize) -> Result<Accuracy> {
        let case = &plan.cases[index];
        let mut path = case.path.clone();
        if plan.suite != "core" {
            path = path.replace("{workload}", plan.signals.workload.spec().0);
        }
        let bytes = fs::read(&path).map_err(|e| format!("{path}: {e}"))?;
        self.check(plan, index, Wave::parse(&bytes, &plan.signals)?)
    }

    fn check(&mut self, plan: &'a Plan, index: usize, wave: Wave) -> Result<Accuracy> {
        let case = &plan.cases[index];
        let wave = Rc::new(wave);
        if case.adapter.native() {
            let (origin, baseline) = self
                .by_mode
                .entry(&case.adapter)
                .or_insert_with(|| (&case.name, wave.clone()));
            if !Rc::ptr_eq(baseline, &wave) && !baseline.identical(&wave) {
                return Err(format!("bit parity failed against {origin}").into());
            }
        }
        if index == plan.reference {
            let golden = self.golden.get_or_insert_with(|| wave.clone());
            if !golden.identical(&wave) {
                return Err("reference changed between runs".into());
            }
        }
        let golden = self.golden.as_ref().ok_or("missing golden waveform")?;
        compare(golden, &wave, &plan.signals, &plan.limits)
    }
}

impl Plan {
    fn timed(&self) -> Vec<usize> {
        self.cases
            .iter()
            .enumerate()
            .filter_map(|(i, c)| (!matches!(c.adapter, Adapter::Import)).then_some(i))
            .collect()
    }

    pub fn run(&self) -> Result<Report<'_>> {
        let mut plan = self.clone();
        let mut binaries = BTreeMap::new();
        let mut hashes = BTreeMap::new();
        for i in self.timed() {
            let case = &self.cases[i];
            let path = adapter::executable(&case.path)?;
            if !binaries.contains_key(&path) {
                let bytes = fs::read(&path).map_err(|e| format!("reading {}: {e}", case.path))?;
                binaries.insert(path.clone(), sha256::digest(&bytes));
            }
            hashes.insert(case.name.as_str(), binaries[&path].clone());
            plan.cases[i].path = path.to_str().ok_or("invalid executable path")?.into();
        }
        let mut boards = Vec::new();
        if self.suite != "commercial" {
            boards.push((self.signals.clone(), plan.run_deck()?));
        }
        if self.suite != "core" {
            let scratch = adapter::Scratch::new()?;
            for workload in workload::COMMERCIAL {
                let name = workload.spec().0;
                let path = scratch.0.join(format!("{name}.sp"));
                fs::write(&path, workload.deck())?;
                plan.netlist = Some(path.to_str().ok_or("invalid scratch path")?.into());
                plan.signals = plan::Signals::new(workload);
                let rows = plan.run_deck().map_err(|e| format!("{name} FAIL: {e}"))?;
                boards.push((plan.signals.clone(), rows));
            }
        }
        Ok(Report {
            plan: self,
            boards,
            hashes,
            host: report::host(),
        })
    }

    fn run_deck(&self) -> Result<Vec<Row>> {
        let timed = self.timed();
        if !timed.is_empty()
            && !self
                .netlist
                .as_ref()
                .is_some_and(|s| Path::new(s).is_file())
        {
            return Err("expected a regular netlist file".into());
        }
        let mut rows: Vec<_> = self.cases.iter().map(|_| Row::default()).collect();
        let mut gate = Gate::default();
        if !timed.contains(&self.reference) {
            rows[self.reference].accuracy = gate
                .import(self, self.reference)
                .map_err(|e| format!("{}: {e}", self.cases[self.reference].name))?;
        }

        for group in schedule(&timed, self.reference, self.runs) {
            for &i in &group {
                let case = &self.cases[i];
                let row = &mut rows[i];
                let context = |e| format!("{} run {}: {e}", case.name, row.wall_ns.len() + 1);
                let measurement = adapter::measure(self, case).map_err(context)?;
                let accuracy = gate.check(self, i, measurement.wave).map_err(context)?;
                row.accuracy.include(accuracy);
                row.wall_ns.push(measurement.wall_ns);
                row.profiles.extend(measurement.profile);
            }
            if let [a, b] = group[..] {
                let peer = if a == self.reference { b } else { a };
                let ratio = *rows[self.reference].wall_ns.last().unwrap() as f64
                    / *rows[peer].wall_ns.last().unwrap() as f64;
                rows[peer].ratios.push(ratio);
            }
        }
        for (i, case) in self.cases.iter().enumerate() {
            if matches!(case.adapter, Adapter::Import) && i != self.reference {
                rows[i].accuracy = gate
                    .import(self, i)
                    .map_err(|e| format!("{}: {e}", case.name))?;
            }
        }
        Ok(rows)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairs_are_adjacent_and_reverse_with_each_round() {
        let groups: Vec<_> = schedule(&[0, 1, 2], 1, 2).collect();
        assert_eq!(groups, [[1, 0], [1, 2], [2, 1], [0, 1]]);
        let groups: Vec<_> = schedule(&[0, 2], 1, 2).collect();
        assert_eq!(groups, [[0], [2], [2], [0]]);
    }
}
