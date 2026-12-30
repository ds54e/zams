//! Research driver. No dispatch entry in the distributed CLI.
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
    sync::atomic::{AtomicU64, Ordering},
};
use zams_cli::{
    campaign::StartMode,
    cosim_config::reader::Json,
    pdk_install::{hex, sha256_bytes, sha256_file},
};
mod search;
pub use search::{optimize, Method, Outcome};

pub const BUDGET: f64 = 360.;
pub type VecF = Vec<f64>;
const BIN: &str = env!("CARGO_BIN_EXE_zams");

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Count {
    pub plain: u64,
    pub taped: u64,
    pub reverse: u64,
    pub stencil: u64,
    pub replay: u64,
    pub central: u64,
    pub accepted: u64,
    pub rejected: u64,
}
impl Count {
    pub fn cost(self, w: [f64; 4]) -> f64 {
        // Central FD solves are included in plain. Full tapes have no replay.
        (self.plain + self.replay) as f64 * w[0]
            + self.taped as f64 * w[1]
            + self.reverse as f64 * w[2]
            + self.stencil as f64 * w[3]
    }
    fn add(&mut self, c: Self) {
        self.plain += c.plain;
        self.taped += c.taped;
        self.reverse += c.reverse;
        self.stencil += c.stencil;
        self.replay += c.replay;
        self.central += c.central;
        self.accepted += c.accepted;
        self.rejected += c.rejected;
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Phase {
    Initial,
    Trial,
    Gradient,
    ForwardFd,
    Edge,
    Snap,
    Polish,
    Signoff,
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Ledger {
    pub count: Count,
    pub records: Vec<(Phase, usize, Count, bool)>,
    pub failures: Vec<(usize, String)>,
    pub rejected: usize,
}
impl Ledger {
    pub fn charge(&mut self, phase: Phase, k: usize, count: Count, failure: Option<String>) {
        self.count.add(count);
        self.records.push((phase, k, count, failure.is_some()));
        if let Some(msg) = failure {
            self.failures.push((k, msg));
        }
    }
}
#[derive(Clone, Default, Debug, PartialEq)]
pub struct Cell {
    pub model: String,
    pub bounds: VecF,
    pub width: f64,
    pub length: f64,
}
#[derive(Default, Clone, Debug)]
pub struct Reading {
    pub y: VecF,
    pub columns: Vec<VecF>,
    pub cells: Vec<Cell>,
    pub work: Count,
    pub methods: Vec<String>,
    pub inputs: Vec<Vec<String>>,
}
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
pub fn read_report(text: &str) -> Result<Reading> {
    zams_cli::json_envelope::validate_versions(text, "zams.sens.design/1")?;
    let mut r = Reading::default();
    Json::new(text, "sizing").object(|key, j| {
        if key != "payload" {
            return j.skip_value(64);
        }
        j.object(|key, j| {
            match key {
                "values" => r.y = j.array(|j| j.finite())?,
                "inputs" => r.inputs = j.array(|j| j.array(|j| j.string()))?,
                "parameters" => {
                    r.columns = j.array(|j| {
                        let mut d = Vec::new();
                        j.object(|key, j| {
                            match key {
                                "derivatives" => d = j.array(|j| j.finite())?,
                                "method" => r.methods.push(j.string()?),
                                _ => return j.skip_value(8),
                            }
                            Ok(())
                        })?;
                        Ok(d)
                    })?
                }
                "bins" => {
                    r.cells = j.array(|j| {
                        let mut c = Cell::default();
                        j.object(|key, j| {
                            match key {
                                "model" => c.model = j.string()?,
                                "bounds" => c.bounds = j.array(|j| j.finite())?,
                                "length" => c.length = j.finite()?,
                                "width" => c.width = j.finite()?,
                                _ => return j.skip_value(8),
                            }
                            Ok(())
                        })?;
                        Ok(c)
                    })?
                }
                "work" => j.object(|key, j| {
                    let n = j.number()?.parse()?;
                    match key {
                        "plain" => r.work.plain = n,
                        "taped" => r.work.taped = n,
                        "adjoints" => r.work.reverse = n,
                        "stencils" => r.work.stencil = n,
                        "fd" => r.work.central = n,
                        "accepted" => r.work.accepted = n,
                        "rejected" => r.work.rejected = n,
                        "replays" => r.work.replay = n,
                        _ => return Err("unknown charge".into()),
                    }
                    Ok(())
                })?,
                _ => return j.skip_value(64),
            }
            Ok(())
        })
    })?;
    if r.y.is_empty() || r.work.plain + r.work.taped == 0 {
        return Err("empty sizing report".into());
    }
    Ok(r)
}

#[derive(Clone, Debug)]
pub struct Var {
    pub key: String,
    pub start: f64,
    pub lo: f64,
    pub hi: f64,
}
impl Var {
    fn integer(&self) -> bool {
        matches!(self.key.as_str(), "nf" | "m" | "nfin")
    }
    fn span(&self) -> f64 {
        self.hi - self.lo
    }
    fn value(&self, x: f64) -> f64 {
        if x == self.unit(self.start) {
            self.start
        } else {
            self.lo + x * self.span()
        }
    }
    fn unit(&self, v: f64) -> f64 {
        (v - self.lo) / self.span()
    }
}
#[derive(Clone)]
pub struct Case {
    pub name: String,
    pub deck: PathBuf,
    pub source: String,
    pub vars: Vec<Var>,
    pub corners: Vec<(f64, f64, f64)>,
    pub analysis: String,
    pub probes: String,
    pub limits: Vec<[f64; 2]>,
    pub weights: [f64; 4],
    pub parasitics: Option<PathBuf>,
    pub threads: usize,
    pub budget: f64,
}
fn scalar(s: &str) -> f64 {
    for (suffix, scale) in [("p", 1e-12), ("u", 1e-6), ("k", 1e3), ("n", 1e-9)] {
        if let Some(v) = s.strip_suffix(suffix) {
            return v.parse::<f64>().unwrap() * scale;
        }
    }
    s.parse().unwrap()
}
impl Case {
    pub fn new(deck: &Path, row: &str, weights: [f64; 4]) -> Self {
        let mut words = row.split_whitespace();
        let name = words.next().unwrap().to_string();
        let analysis = words.next().unwrap().into();
        let probes = words.next().unwrap().to_owned();
        let limits: Vec<_> = words
            .map(|s| {
                let (lo, hi) = s.split_once(':').unwrap();
                [scalar(lo), scalar(hi)]
            })
            .collect();
        assert_eq!(limits.len(), probes.split(';').count());
        let source = fs::read_to_string(deck).unwrap();
        let mut vars: Vec<_> = source
            .lines()
            .nth(2)
            .unwrap()
            .split_whitespace()
            .skip(1)
            .map(|p| {
                let (key, v) = p.split_once('=').unwrap();
                let start = scalar(v);
                let mut var = Var {
                    key: key.into(),
                    start,
                    lo: start * 0.5,
                    hi: start * 2.,
                };
                if var.integer() {
                    var.lo = 1.;
                    var.hi = 4.;
                }
                var
            })
            .collect();
        vars.sort_by_key(Var::integer);
        let corners = [0.9, 1., 1.1]
            .into_iter()
            .flat_map(|p| [(p, 1.71, 80.), (p, 1.8, 27.), (p, 1.89, 0.)])
            .collect();
        Self {
            name,
            deck: deck.into(),
            source,
            vars,
            corners,
            analysis,
            probes,
            limits,
            weights,
            threads: 1,
            parasitics: None,
            budget: BUDGET,
        }
    }
    pub fn suite() -> Vec<Self> {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../bench/opt");
        let weights = fs::read_to_string(dir.join("weights.txt")).unwrap();
        include_str!("suite.txt")
            .lines()
            .map(|row| {
                let name = row.split_whitespace().next().unwrap();
                let w = weights
                    .lines()
                    .find(|line| line.split_whitespace().next() == Some(name))
                    .unwrap();
                let w: Vec<_> = w.split_whitespace().skip(2).map(scalar).collect();
                Self::new(&dir.join(format!("{name}.sp")), row, w.try_into().unwrap())
            })
            .collect()
    }
    pub fn n(&self) -> usize {
        self.vars.iter().take_while(|v| !v.integer()).count()
    }
    pub fn start(&self) -> VecF {
        self.vars.iter().map(|v| v.unit(v.start)).collect()
    }
    pub fn physical(&self, x: &[f64]) -> VecF {
        self.vars.iter().zip(x).map(|(v, &x)| v.value(x)).collect()
    }
    pub fn render(&self, x: &[f64]) -> String {
        let mut lines: Vec<_> = self.source.lines().map(str::to_string).collect();
        let mut params = String::from(".param");
        for (v, t) in self.vars.iter().zip(self.physical(x)) {
            params.push_str(&format!(" {}={t:e}", v.key));
        }
        lines[2] = params;
        lines.join("\n") + "\n"
    }
    pub fn position(&self, key: &str) -> Option<usize> {
        self.vars.iter().position(|v| v.key == key)
    }

    pub fn invoke(
        &self,
        path: &Path,
        k: usize,
        x: Option<&[f64]>,
        gradient: bool,
    ) -> std::result::Result<Reading, (Count, String)> {
        let (p, v, t) = self.corners[k];
        let mut cmd = Command::new(BIN);
        let names = self.vars[..self.n()]
            .iter()
            .map(|v| v.key.as_str())
            .collect::<Vec<_>>()
            .join(",");
        cmd.arg("sens").arg(path).args([
            "--analysis",
            &self.analysis,
            "--design",
            &names,
            "--probe",
            &self.probes,
            "--threads",
            &self.threads.to_string(),
            "--profile",
            "--set",
            &format!("proc={p}"),
            "--set",
            &format!("rail={v}"),
            "--temp",
            &t.to_string(),
        ]);
        if self.analysis == "ac" {
            cmd.args([
                "--start",
                if self.name == "filter" {
                    "2meg"
                } else {
                    "10meg"
                },
            ]);
        }
        if !gradient {
            cmd.arg("--values");
        }
        if let Some(file) = &self.parasitics {
            cmd.arg("--parasitics").arg(file);
        }
        if let Some(x) = x {
            for (v, t) in self.vars.iter().zip(self.physical(x)) {
                cmd.arg("--set").arg(format!("{}={t:e}", v.key));
            }
        }
        let output = cmd.output().expect("launch zams");
        if !output.status.success() {
            let err = String::from_utf8_lossy(&output.stderr);
            let line = err
                .lines()
                .find_map(|s| s.strip_prefix("design_failed_work "))
                .unwrap_or_else(|| panic!("missing work record {err}"));
            let c: Vec<u64> = line
                .split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect();
            return Err((
                Count {
                    plain: c[0],
                    taped: c[1],
                    reverse: c[2],
                    // Even a trial rejected during elaboration consumed a card build.
                    stencil: c[3] + u64::from(c[0] + c[1] == 0),
                    central: c[4],
                    accepted: c[5],
                    rejected: c[6],
                    replay: 0,
                },
                err.lines()
                    .filter(|l| !l.starts_with("design_failed_work"))
                    .collect::<Vec<_>>()
                    .join(" "),
            ));
        }
        let r = read_report(std::str::from_utf8(&output.stdout).unwrap()).unwrap();
        assert_eq!(r.y.len(), self.limits.len());
        assert_eq!(r.columns.len(), self.n());
        if gradient {
            assert!(r.columns.iter().all(|d| d.len() == r.y.len()))
        }
        Ok(r)
    }
}
#[derive(Clone, Debug)]
pub struct Point {
    pub x: VecF,
    pub readings: Vec<Reading>,
    pub g: VecF,
}
impl Point {
    pub fn worst(&self) -> (usize, f64) {
        self.g
            .iter()
            .copied()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
    }
    pub fn closed(&self) -> bool {
        self.worst().1 <= 0.
    }
    fn loss(&self) -> f64 {
        self.g.iter().map(|g| g.max(0.).powi(2)).sum()
    }
    pub fn active(&self, case: &Case) -> Vec<bool> {
        self.g
            .chunks_exact(2 * case.limits.len())
            .map(|g| g.iter().any(|&v| v >= -0.05))
            .collect()
    }
}
fn scales([l, h]: [f64; 2]) -> [f64; 2] {
    [l.abs().max(0.1 * (h - l)), h.abs().max(0.1 * (h - l))]
}
fn residuals(case: &Case, r: &Reading) -> VecF {
    case.limits
        .iter()
        .zip(&r.y)
        .flat_map(|(&bounds, &v)| {
            let [a, b] = scales(bounds);
            [(bounds[0] - v) / a, (v - bounds[1]) / b]
        })
        .collect()
}

static SERIAL: AtomicU64 = AtomicU64::new(0);
pub struct Temp(pub PathBuf);
impl Temp {
    pub fn write(body: &str) -> Self {
        let file = std::env::temp_dir().join(format!(
            "m35-{}-{}.sp",
            std::process::id(),
            SERIAL.fetch_add(1, Ordering::Relaxed)
        ));
        let mut out = fs::File::create_new(&file).unwrap();
        std::io::Write::write_all(&mut out, body.as_bytes()).unwrap();
        Self(file)
    }
}
impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

pub struct Evaluation<'a> {
    pub case: &'a Case,
    pub ledger: Ledger,
    pub best: Option<Point>,
    pub trace: Vec<String>,
    dependencies: Vec<Vec<String>>,
}
impl<'a> Evaluation<'a> {
    pub fn new(case: &'a Case) -> Self {
        Self {
            case,
            ledger: Ledger::default(),
            best: None,
            trace: vec![],
            dependencies: vec![],
        }
    }
    pub fn fe(&self) -> f64 {
        self.ledger.count.cost(self.case.weights)
    }
    fn budget(&self) -> bool {
        self.fe() < self.case.budget
    }
    fn one(
        &mut self,
        k: usize,
        x: &[f64],
        gradient: bool,
        phase: Phase,
        cold: Option<&Path>,
    ) -> Option<Reading> {
        let c = self.case;
        let result = c.invoke(
            cold.unwrap_or(&c.deck),
            k,
            cold.is_none().then_some(x),
            gradient,
        );
        self.record(k, phase, cold, result)
    }

    fn record(
        &mut self,
        k: usize,
        phase: Phase,
        cold: Option<&Path>,
        result: std::result::Result<Reading, (Count, String)>,
    ) -> Option<Reading> {
        let c = self.case;
        match result {
            Ok(r) => {
                self.ledger.charge(phase, k, r.work, None);
                let path = zams_api::clean_canonicalize(cold.unwrap_or(&c.deck)).unwrap();
                let mut deps = r.inputs.clone();
                let hash = if cold.is_some() {
                    sha256_file(&path).unwrap()
                } else {
                    hex(&sha256_bytes(c.source.as_bytes()))
                };
                assert!(
                    deps.iter()
                        .any(|d| Path::new(&d[0]) == path && d[1] == hash),
                    "main input changed"
                );
                deps.retain(|d| Path::new(&d[0]) != path);
                if self.ledger.records.len() == 1 {
                    self.dependencies = deps.clone()
                }
                assert_eq!(deps, self.dependencies, "input hashes changed");
                Some(r)
            }
            Err((count, e)) => {
                self.ledger.charge(phase, k, count, Some(e));
                None
            }
        }
    }
    // Read every corner, even if an earlier solve failed. Reduce by index.
    fn sweep(&mut self, x: &[f64], phase: Phase, cold: Option<&Path>) -> Option<Point> {
        let c = self.case;
        let mut results = Vec::new();
        let indices: Vec<_> = (0..c.corners.len()).collect();
        for group in indices.chunks(c.threads) {
            if group.len() == 1 {
                results.push(self.one(group[0], x, false, phase, cold));
                continue;
            }
            // One process per independent point, one solver thread per process.
            let mut worker = c.clone();
            worker.threads = 1;
            std::thread::scope(|scope| {
                let jobs: Vec<_> = group
                    .iter()
                    .map(|&k| {
                        let worker = &worker;
                        (
                            k,
                            scope.spawn(move || {
                                worker.invoke(
                                    cold.unwrap_or(&worker.deck),
                                    k,
                                    cold.is_none().then_some(x),
                                    false,
                                )
                            }),
                        )
                    })
                    .collect();
                for (k, job) in jobs {
                    results.push(self.record(k, phase, cold, job.join().unwrap()));
                }
            });
        }
        let readings = results.into_iter().collect::<Option<Vec<_>>>()?;
        let g = readings
            .iter()
            .flat_map(|r| residuals(self.case, r))
            .collect();
        let p = Point {
            x: x.to_vec(),
            readings,
            g,
        };
        self.trace.push(format!(
            "{phase:?} {:?} {:?} {}",
            p.x,
            p.active(c),
            self.fe()
        ));
        if cold.is_none() && self.best.as_ref().is_none_or(|b| p.worst().1 < b.worst().1) {
            self.best = Some(p.clone());
        }
        Some(p)
    }
    pub fn forward(&mut self, x: &[f64], phase: Phase) -> Option<Point> {
        self.sweep(x, phase, None)
    }
    pub fn cold(&mut self, x: &[f64], mode: StartMode) -> Option<Point> {
        assert_eq!(mode, StartMode::Cold);
        let text = self.case.render(x);
        let f = Temp::write(&text);
        let hash = hex(&sha256_bytes(text.as_bytes()));
        let p = self.sweep(x, Phase::Signoff, Some(&f.0));
        assert_eq!(sha256_file(&f.0).unwrap(), hash);
        p
    }
}
