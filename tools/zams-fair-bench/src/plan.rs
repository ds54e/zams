use crate::{
    pex_mesh::{Mesh, Tier},
    workload::Workload,
    Provenance, Result,
};
use std::collections::BTreeSet;

mod options;
pub use options::HELP;
use options::{count, number, selection};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Ngspice {
    Generic,
    Legacy47,
    Pre48,
}

impl Ngspice {
    pub fn label(self) -> &'static str {
        match self {
            Self::Generic => "ngspice",
            Self::Legacy47 => "ngspice-47",
            Self::Pre48 => "ngspice-pre48",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum Adapter {
    Zams(String),
    Ngspice(Ngspice, String),
    Command,
    Import,
}

impl Adapter {
    pub fn native(&self) -> bool {
        matches!(self, Self::Zams(_) | Self::Ngspice(..))
    }

    pub fn description(&self) -> (&'static str, Option<&str>) {
        match self {
            Self::Zams(preset) => ("zams", Some(preset)),
            Self::Ngspice(engine, mode) => (engine.label(), Some(mode)),
            Self::Command => ("command", None),
            Self::Import => ("import", None),
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct Case {
    pub name: String,
    pub threads: usize,
    pub path: String,
    pub adapter: Adapter,
}

// Kept outside cases so a citation can never be scheduled, selected as a
// reference, paired with a timing or included in an accuracy or regression gate.
#[derive(Clone, Debug)]
pub(crate) struct Published {
    pub name: String,
    pub workload: String,
    pub solve_only_s: Option<f64>,
    pub e2e_s: Option<f64>,
    pub provenance: Provenance,
}

#[derive(Clone, Debug)]
pub(crate) struct Signals {
    pub workload: Workload,
    pub deck_sha256: Option<String>,
    pub reference_sha256: Option<String>,
    pub probe: String,
    pub threshold: f64,
    pub code: Option<String>,
    pub bits: Vec<String>,
}

impl Signals {
    pub fn new(workload: Workload) -> Self {
        let (deck_sha256, reference_sha256) = match workload {
            Workload::PexMesh(mesh) => (
                Some(crate::sha256::digest(mesh.deck().as_bytes())),
                Some(crate::sha256::digest(mesh.tight().deck().as_bytes())),
            ),
            _ => (workload.deck_sha256().map(String::from), None),
        };
        Self {
            workload,
            deck_sha256,
            reference_sha256,
            probe: "v(out)".into(),
            threshold: workload.spec().1,
            code: None,
            bits: vec![],
        }
    }

    pub fn names(&self) -> impl Iterator<Item = &str> {
        std::iter::once(&self.probe)
            .chain(&self.code)
            .chain(&self.bits)
            .map(String::as_str)
            .chain((self.workload == Workload::Grid).then_some("v(bounce)"))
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
    pub(crate) meshes: Vec<Mesh>,
    pub(crate) cases: Vec<Case>,
    pub(crate) published: Vec<Published>,
    pub(crate) zams_commit: Option<String>,
    pub(crate) pre48_commit: Option<String>,
    pub(crate) pre48_patches: Vec<String>,
    pub(crate) reference: usize,
    pub(crate) netlist: Option<String>,
    pub(crate) zams_sparse_lu_mode: Option<String>,
    pub(crate) osdi: Option<String>,
    pub(crate) profile: bool,
    pub(crate) runs: usize,
    pub(crate) signals: Signals,
    pub(crate) limits: Limits,
    pub(crate) baseline_json: Option<String>,
    pub(crate) max_regression_pct: Option<f64>,
    pub json_path: Option<String>,
    pub markdown_path: Option<String>,
}

impl Plan {
    pub(crate) fn has_core(&self) -> bool {
        matches!(self.suite.as_str(), "core" | "all")
    }

    pub fn parse(args: impl IntoIterator<Item = String>) -> Result<Self> {
        let mut plan = Plan {
            suite: "core".into(),
            meshes: Vec::new(),
            cases: Vec::new(),
            published: Vec::new(),
            zams_commit: None,
            pre48_commit: None,
            pre48_patches: Vec::new(),
            reference: 0,
            netlist: None,
            zams_sparse_lu_mode: None,
            osdi: None,
            profile: false,
            runs: 4,
            signals: Signals::new(Workload::Core),
            limits: Limits::default(),
            baseline_json: None,
            max_regression_pct: None,
            json_path: None,
            markdown_path: None,
        };
        let mut reference = None;
        let mut zams = None;
        let mut ngspice = Vec::new();
        let mut mesh = Mesh::default();
        let mut tiers = vec![Tier::Schematic, Tier::Medium, Tier::Large];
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
            if !matches!(
                flag.as_str(),
                "--csv" | "--command" | "--published" | "--ngspice-pre48-patch"
            ) && !seen.insert(flag.clone())
            {
                return Err(format!("duplicate {flag}").into());
            }
            let mut next = || {
                args.next()
                    .filter(|value| !value.is_empty() && !value.starts_with("--"))
                    .ok_or_else(|| format!("missing value for {flag}"))
            };
            match flag.as_str() {
                "--suite" => plan.suite = next()?,
                "--mesh-tiers" => tiers = options::tiers(&next()?)?,
                "--seed" => mesh.seed = next()?.parse()?,
                "--reltol" => mesh.reltol = options::positive(&next()?, &flag)?,
                "--abstol" => mesh.abstol = options::positive(&next()?, &flag)?,
                "--netlist" => plan.netlist = Some(next()?),
                "--reference" => reference = Some(next()?),
                "--runs" => plan.runs = count(&next()?)?,
                "--zams" => zams = Some(next()?),
                "--zams-commit" => plan.zams_commit = Some(next()?),
                "--zams-sparse-lu-mode" => {
                    let mode = next()?;
                    if !matches!(mode.as_str(), "cross-stage" | "full" | "stale-lu-gmres") {
                        return Err(format!(
                            "{flag} requires cross-stage, full or stale-lu-gmres, got {mode:?}"
                        )
                        .into());
                    }
                    plan.zams_sparse_lu_mode = Some(mode);
                }
                "--presets" => presets = selection(&next()?, &["cx", "ax", "mx"])?,
                "--threads" => {
                    threads = selection(&next()?, &["1", "4", "8", "16"])?
                        .iter()
                        .map(|s| count(s))
                        .collect::<Result<_>>()?;
                }
                "--osdi-override" => plan.osdi = Some(next()?),
                "--profile" => plan.profile = true,
                "--ngspice" => ngspice.push((Ngspice::Generic, next()?)),
                "--ngspice-47" => ngspice.push((Ngspice::Legacy47, next()?)),
                "--ngspice-pre48" => ngspice.push((Ngspice::Pre48, next()?)),
                "--ngspice-pre48-commit" => plan.pre48_commit = Some(next()?),
                "--ngspice-pre48-patch" => plan.pre48_patches.push(next()?),
                "--published" => plan.published.push(options::published(next)?),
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
                "--baseline-json" => plan.baseline_json = Some(next()?),
                "--max-regression-pct" => plan.max_regression_pct = Some(number(&next()?, &flag)?),
                "--json" => plan.json_path = Some(next()?),
                "--markdown" => plan.markdown_path = Some(next()?),
                _ => return Err(format!("unknown option {flag}").into()),
            }
        }

        if plan.max_regression_pct.is_some() && plan.baseline_json.is_none() {
            return Err("--max-regression-pct requires --baseline-json".into());
        }
        if !matches!(
            plan.suite.as_str(),
            "core" | "commercial" | "v0430-engines" | "all" | "pex_mesh"
        ) {
            return Err("expected --suite core, commercial, v0430-engines, all or pex_mesh".into());
        }
        if plan.suite == "pex_mesh" {
            if zams.is_none() {
                return Err("pex_mesh requires --zams for the tight cx reference".into());
            }
            plan.meshes = tiers
                .into_iter()
                .map(|tier| Mesh { tier, ..mesh })
                .collect();
            if !seen.contains("--rms-mv") {
                plan.limits.rms_mv = crate::CpuRegimeGate::MAX_RMS_UV / 1000.;
            }
            if !seen.contains("--max-mv") {
                plan.limits.peak_mv = 1.;
            }
            plan.limits.crossing_ps.get_or_insert(1.);
        } else if ["--mesh-tiers", "--seed", "--reltol", "--abstol"]
            .iter()
            .any(|f| seen.contains(*f))
        {
            return Err("mesh options require --suite pex_mesh".into());
        }
        let core_flags = ["--netlist", "--code", "--bits", "--threshold-v"];
        if !plan.has_core()
            && (core_flags.iter().any(|f| seen.contains(*f)) || plan.signals.probe != "v(out)")
        {
            return Err(format!(
                "{} supplies its own decks, v(out) probe and thresholds",
                plan.suite
            )
            .into());
        }
        if plan.json_path.is_some() && plan.json_path == plan.markdown_path {
            return Err("use distinct report files".into());
        }
        if zams.is_none()
            && (plan.profile
                || plan.osdi.is_some()
                || plan.zams_commit.is_some()
                || plan.zams_sparse_lu_mode.is_some()
                || seen.contains("--presets"))
        {
            return Err("Zams options require --zams".into());
        }
        if seen.contains("--ngspice-pre48") {
            if plan.pre48_commit.is_none() {
                return Err("--ngspice-pre48 requires --ngspice-pre48-commit".into());
            }
        } else if plan.pre48_commit.is_some() || !plan.pre48_patches.is_empty() {
            return Err("pre48 provenance requires --ngspice-pre48".into());
        }
        for sha in plan.pre48_commit.iter().chain(&plan.zams_commit) {
            crate::report::check_commit(sha)?;
        }
        if ngspice.is_empty() && (ng_threads.is_some() || seen.contains("--ngspice-modes")) {
            return Err("ngspice options require --ngspice".into());
        }
        let native = zams.is_some() || !ngspice.is_empty();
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
        for (engine, path) in ngspice {
            for mode in &modes {
                for &n in ng_threads.as_ref().unwrap_or(&threads) {
                    plan.cases.push(Case {
                        name: format!("{}-{mode}-{n}t", engine.label()),
                        threads: n,
                        path: path.clone(),
                        adapter: Adapter::Ngspice(engine, mode.clone()),
                    });
                }
            }
        }
        plan.cases.extend(external);
        if plan.max_regression_pct.is_some() && plan.timed().is_empty() {
            return Err("--max-regression-pct requires a timed case".into());
        }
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
            } else if plan.netlist.is_none() && plan.has_core() {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_lu_selects_one_explicit_policy_for_zams_only() {
        let flag = "--zams-sparse-lu-mode";
        let parse = |extra: &[&str]| {
            let args = ["--suite", "v0430-engines", "--zams", "sim"];
            Plan::parse(args.iter().chain(extra).map(|s| s.to_string()))
        };
        assert!(parse(&[]).unwrap().zams_sparse_lu_mode.is_none());
        for mode in ["cross-stage", "full", "stale-lu-gmres"] {
            let plan = parse(&[flag, mode]).unwrap();
            assert_eq!(plan.zams_sparse_lu_mode.as_deref(), Some(mode));
            assert_eq!(plan.cases[plan.reference].name, "cx-1t");
        }
        for args in [
            &[flag][..],
            &[flag, ""],
            &[flag, "--profile"],
            &[flag, "unknown"],
            &[flag, "FULL"],
            &[flag, "full,cross-stage"],
            &[flag, "full", flag, "cross-stage"],
        ] {
            assert!(
                parse(args).unwrap_err().to_string().contains(flag),
                "{args:?}"
            );
        }
        let args = ["--suite", "commercial", "--ngspice", "ng", flag, "full"];
        let error = Plan::parse(args.map(String::from)).unwrap_err();
        assert!(error.to_string().contains("require --zams"));
    }
}
