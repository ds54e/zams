//! Paired transient and RF benchmarks. A report exists only after every run passes.

mod adapter;
#[path = "../../../crates/zams-api/src/canonical.rs"]
mod canonical;
mod cpu_regime;
pub mod k7;
mod metrics;
pub mod pex_mesh;
mod plan;
mod report;
mod sha256;
mod wave;
mod workload;

pub use cpu_regime::CpuRegimeGate;
pub use plan::{Plan, HELP};
pub use report::{MeasurementOrigin, PatchProvenance, Provenance, Report};

use adapter::Profile;
use k7::Noise;
use metrics::{compare, Accuracy};
use plan::{Adapter, Signals};
use std::{
    collections::{btree_map::Entry, BTreeMap},
    fs,
    path::Path,
    rc::Rc,
};
use wave::Wave;
use workload::Workload;

pub type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Default)]
struct Row {
    wall_ns: Vec<u64>,
    solve_only_s: Vec<Option<f64>>,
    resistor_draw_s: Vec<Option<f64>>,
    output_sha256: Option<String>,
    trajectory_hash: Option<u64>,
    s21: Option<k7::Gain>,
    clocked_v: Option<Vec<f64>>,
    flicker_peak_uv: Option<f64>,
    profiles: Vec<Profile>,
    ratios: Vec<f64>,
    accuracy: Accuracy,
}

impl Row {
    // Check modes of the same case and tier, in either selection order.
    fn check_noise(&mut self, other: &mut Self) -> Result<()> {
        if self.output_sha256 == other.output_sha256 {
            return Err("identical output across noise modes".into());
        }
        if let (Some(a), Some(b)) = (&self.clocked_v, &other.clocked_v) {
            let peak_uv = a
                .iter()
                .zip(b)
                .map(|(x, y)| (x - y).abs())
                .fold(0., f64::max)
                * 1e6;
            if peak_uv <= 1. {
                return Err(format!("clocked KF change produced only {peak_uv} µV peak").into());
            }
            self.flicker_peak_uv = Some(peak_uv);
            other.flicker_peak_uv = Some(peak_uv);
        }
        Ok(())
    }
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
    // On the mesh suite, the adjacent timing partner is independent of the
    // tighter, untimed accuracy reference.
    tight_cx: Option<Wave>,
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
        if case.adapter.native() || matches!(plan.signals.workload, Workload::K7c(..)) {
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
        if plan.signals.workload.rf() {
            // All RF cases share the same adapter. The bit check above covers
            // the complete frequency table, including derived quantities.
            return Ok(Accuracy::default());
        }
        compare(
            self.tight_cx.as_ref().unwrap_or(golden),
            &wave,
            &plan.signals,
            &plan.limits,
        )
    }
}

impl Plan {
    fn workloads(&self) -> Vec<Signals> {
        let mut jobs = Vec::new();
        if self.has_core() {
            jobs.push(self.signals.clone());
        }
        if matches!(self.suite.as_str(), "commercial" | "all") {
            jobs.extend(workload::COMMERCIAL.map(Signals::new));
        }
        if matches!(self.suite.as_str(), "v0430-engines" | "all") {
            jobs.extend(workload::ENGINES.map(Signals::new));
        }
        jobs.extend(
            self.meshes
                .iter()
                .map(|&mesh| Signals::new(Workload::PexMesh(mesh))),
        );
        jobs.extend(self.k7.iter().copied().map(Signals::new));
        jobs
    }

    fn timed(&self) -> Vec<usize> {
        self.cases
            .iter()
            .enumerate()
            .filter_map(|(i, c)| (!matches!(c.adapter, Adapter::Import)).then_some(i))
            .collect()
    }

    pub fn run(&self) -> Result<Report<'_>> {
        let workloads = self.workloads();
        let baseline = report::Baseline::load(self, &workloads)?;
        let mut plan = self.clone();
        let mut inspected = BTreeMap::new();
        let mut binaries = BTreeMap::new();
        for i in self.timed() {
            let case = &self.cases[i];
            let path = adapter::executable(&case.path)?;
            let key = (path.clone(), case.adapter.description().0);
            let binary = match inspected.entry(key) {
                Entry::Occupied(e) => e.into_mut(),
                Entry::Vacant(e) => e.insert(adapter::Binary::inspect(&path, &case.adapter, self)?),
            };
            binaries.insert(case.name.as_str(), binary.clone());
            plan.cases[i].path = path.to_str().ok_or("invalid executable path")?.into();
        }
        let mut boards: Vec<(Signals, Vec<Row>)> = Vec::new();
        let mut deltas = Vec::new();
        for signals in workloads {
            let name = signals.workload.spec().0;
            plan.signals = signals;
            let mut rows = plan.run_workload().map_err(|e| {
                if self.suite == "core" {
                    e
                } else {
                    format!("{name} FAIL: {e}").into()
                }
            })?;
            if let Workload::K7c(tier, _) = plan.signals.workload {
                for (signals, previous) in &mut boards {
                    if !matches!(signals.workload, Workload::K7c(t, _) if t == tier) {
                        continue;
                    }
                    for ((case, row), prior) in self.cases.iter().zip(&mut rows).zip(previous) {
                        row.check_noise(prior)
                            .map_err(|e| format!("{name} FAIL: {}: {e}", case.name))?;
                    }
                }
            }
            if let Some(previous) = &baseline {
                deltas.extend(previous.compare(self, name, &rows)?);
            }
            boards.push((plan.signals.clone(), rows));
        }
        Ok(Report {
            plan: self,
            boards,
            deltas,
            binaries,
            host: report::host(),
        })
    }

    fn run_workload(&mut self) -> Result<Vec<Row>> {
        let workload = self.signals.workload;
        if workload == Workload::Core {
            return self.run_deck(None);
        }
        let scratch = adapter::Scratch::new()?;
        let path = scratch.0.join(format!("{}.sp", workload.spec().0));
        let deck = workload.deck();
        if let Some(expected) = &self.signals.deck_sha256 {
            if &sha256::digest(deck.as_bytes()) != expected {
                return Err("generated deck SHA-256 mismatch".into());
            }
        }
        fs::write(&path, deck)?;
        let tight_cx = if let Workload::PexMesh(mesh) = workload {
            let mut reference = self.clone();
            let path = scratch.0.join("tight-cx.sp");
            fs::write(&path, mesh.tight().deck())?;
            reference.netlist = Some(path.to_str().ok_or("invalid scratch path")?.into());
            reference.signals.workload = Workload::PexMesh(mesh.tight());
            let zams = self
                .cases
                .iter()
                .find(|c| matches!(c.adapter, Adapter::Zams(_)))
                .ok_or("pex_mesh requires --zams for the tight cx reference")?;
            let case = plan::Case {
                name: "tight-cx".into(),
                path: zams.path.clone(),
                adapter: Adapter::Zams("cx".into()),
                threads: 1,
            };
            let wave = adapter::measure(&reference, &case)
                .map_err(|e| format!("tight cx: {e}"))?
                .wave;
            compare(&wave, &wave, &self.signals, &self.limits)
                .map_err(|e| format!("tight cx: {e}"))?;
            Some(wave)
        } else {
            None
        };
        self.netlist = Some(path.to_str().ok_or("invalid scratch path")?.into());
        self.run_deck(tight_cx)
    }

    fn run_deck(&self, tight_cx: Option<Wave>) -> Result<Vec<Row>> {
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
        let mut gate = Gate {
            tight_cx,
            ..Gate::default()
        };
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
                if !self.k7.is_empty() && row.output_sha256.is_none() {
                    row.output_sha256 = Some(measurement.wave.digest());
                    row.trajectory_hash = measurement.wave.trajectory_hash;
                    row.s21 = measurement.wave.s21;
                    if matches!(
                        self.signals.workload,
                        Workload::K7c(_, Noise::ClockedWhite | Noise::Clocked)
                    ) {
                        row.clocked_v = Some(metrics::clocked_samples(&measurement.wave)?);
                    }
                }
                let accuracy = gate.check(self, i, measurement.wave).map_err(context)?;
                row.accuracy.include(accuracy);
                row.wall_ns.push(measurement.wall_ns);
                row.solve_only_s.push(measurement.solve_only_s);
                if matches!(self.signals.workload, Workload::K7c(..)) {
                    row.resistor_draw_s.push(measurement.resistor_draw_s);
                }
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
