mod baseline;
mod delta;
mod json;
mod markdown;
mod provenance;
mod regime;

pub(crate) use provenance::check_commit;
pub use provenance::{MeasurementOrigin, PatchProvenance, Provenance};

use super::{
    adapter::{Binary, STAGES},
    plan::{Adapter, Case, Signals},
    schedule, Plan, Row, Workload,
};
pub(crate) use baseline::Baseline;
use delta::Delta;
use std::{collections::BTreeMap, env, fmt::Write, fs};

pub struct Report<'a> {
    pub(crate) plan: &'a Plan,
    pub(crate) boards: Vec<(Signals, Vec<Row>)>,
    pub(crate) deltas: Vec<Delta<'a>>,
    pub(crate) binaries: BTreeMap<&'a str, Binary>,
    pub(crate) host: Vec<(&'static str, String)>,
}

// Capture once per report. No metadata service calls or credential discovery.
pub(crate) fn host() -> Vec<(&'static str, String)> {
    let read = |file| fs::read_to_string(file).unwrap_or_default();
    let cpu = read("/proc/cpuinfo");
    let model = cpu
        .lines()
        .filter_map(|s| s.split_once(':'))
        .find(|(k, _)| matches!(k.trim(), "model name" | "Hardware" | "Processor"))
        .map_or("unknown", |(_, v)| v.trim());
    let workers = std::thread::available_parallelism().map_or(1, usize::from);
    let var = |key| env::var(key).unwrap_or_default();
    let mut instance = var("AWS_INSTANCE_TYPE");
    if instance.is_empty() && read("/sys/class/dmi/id/sys_vendor").contains("Amazon EC2") {
        instance = read("/sys/class/dmi/id/product_name").trim().to_owned();
    }
    let region = env::var("AWS_REGION").unwrap_or_else(|_| var("AWS_DEFAULT_REGION"));
    let mut fields = vec![
        ("os", env::consts::OS.into()),
        ("arch", env::consts::ARCH.into()),
        ("cpu_model", model.into()),
        ("available_parallelism", workers.to_string()),
        ("aws_region", region),
        ("aws_availability_zone", var("AWS_AVAILABILITY_ZONE")),
        ("aws_instance_type", instance),
    ];
    fields.retain(|(_, value)| !value.trim().is_empty());
    fields
}

const SCHEMA: &str = "zams.fair-bench/1";
const SCOPE: &str = "End-to-end wall time includes setup, parsing, model load, elaboration, solve, output and teardown.";

#[derive(Debug, PartialEq)]
struct Stats {
    median: f64,
    q1: f64,
    q3: f64,
}

impl Stats {
    // Linear interpolation at (n - 1) p, also known as type 7 quantiles.
    fn of(values: impl IntoIterator<Item = f64>) -> Option<Self> {
        let mut v: Vec<_> = values.into_iter().collect();
        if v.is_empty() {
            return None;
        }
        v.sort_by(f64::total_cmp);
        let quantile = |p: f64| {
            let at = (v.len() - 1) as f64 * p;
            let left = v[at.floor() as usize];
            left + at.fract() * (v[at.ceil() as usize] - left)
        };
        Some(Self {
            median: quantile(0.5),
            q1: quantile(0.25),
            q3: quantile(0.75),
        })
    }

    fn json(&self) -> String {
        object(&[
            ("median", self.median.to_string()),
            ("q1", self.q1.to_string()),
            ("q3", self.q3.to_string()),
            ("iqr", (self.q3 - self.q1).to_string()),
        ])
    }
}

fn quote(value: &str) -> String {
    let mut out = String::from("\"");
    for c in value.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\x00'..='\x1f' => write!(out, "\\u{:04x}", c as u32).unwrap(),
            _ => out.push(c),
        }
    }
    out.push('"');
    out
}

fn optional(value: Option<String>) -> String {
    value.unwrap_or_else(|| "null".into())
}

fn seconds(value: Option<f64>) -> String {
    optional(value.map(|s| s.to_string()))
}

fn array(entries: impl Iterator<Item = String>) -> String {
    format!("[{}]", entries.collect::<Vec<_>>().join(","))
}

fn object(entries: &[(&str, String)]) -> String {
    let fields = entries
        .iter()
        .map(|(key, value)| format!("\"{key}\":{value}"))
        .collect::<Vec<_>>();
    format!("{{{}}}", fields.join(","))
}

impl Row {
    // Only timed, attributed draws can open the V13-2 gate. Take the
    // median of within-run shares, never a difference of solver timings.
    fn draw_pct(&self) -> Option<f64> {
        if self.resistor_draw_s.len() != self.wall_ns.len()
            || self.solve_only_s.len() != self.wall_ns.len()
            || self.resistor_draw_s.contains(&None)
            || self.solve_only_s.contains(&None)
        {
            return None;
        }
        Stats::of(
            self.resistor_draw_s
                .iter()
                .flatten()
                .zip(self.solve_only_s.iter().flatten())
                .map(|(draw, solve)| draw / solve * 100.),
        )
        .map(|s| s.median)
    }

    fn e2e_s(&self) -> Option<f64> {
        Stats::of(self.wall_ns.iter().map(|&n| n as f64)).map(|stats| stats.median / 1e9)
    }

    fn solve_only_s(&self) -> Option<f64> {
        if self.wall_ns.len() != self.solve_only_s.len() || self.solve_only_s.contains(&None) {
            return None;
        }
        Stats::of(self.solve_only_s.iter().flatten().copied()).map(|stats| stats.median)
    }

    fn wall(&self) -> Option<Stats> {
        Stats::of(self.wall_ns.iter().map(|&n| n as f64 * 1e-6))
    }

    fn speedup(&self) -> Option<Stats> {
        Stats::of(self.ratios.iter().copied())
    }

    fn codes(&self) -> Option<String> {
        self.accuracy.codes.map(|n| format!("{n}/{n}"))
    }
}

impl Report<'_> {
    fn parity(&self, case: &Case) -> Option<String> {
        if !case.adapter.native() && self.plan.suite != "k7c" {
            return None;
        }
        let threads: Vec<_> = self
            .plan
            .cases
            .iter()
            .filter(|c| c.adapter == case.adapter)
            .map(|c| c.threads.to_string())
            .collect();
        if threads.len() > 1 {
            Some(format!("{}T match", threads.join("/")))
        } else {
            None
        }
    }

    fn case_json(&self, case: &Case, row: &Row, signals: &Signals) -> String {
        let (adapter, mode) = case.adapter.description();
        let a = row.accuracy;
        let binary = self.binaries.get(case.name.as_str());
        let solve_source = match case.adapter {
            Adapter::Zams(_) => "startup_timings.solve_ns",
            Adapter::Ngspice(..) => "rusage trantime",
            Adapter::Command => "wrapper solve_only_s",
            Adapter::Import => "",
        };
        let rf = signals.workload.rf();
        let accuracy = if rf {
            let mut grid = vec![
                ("frequencies", crate::k7::POINTS.to_string()),
                (
                    "columns",
                    crate::k7::rf_columns(signals.workload).len().to_string(),
                ),
                ("start_hz", crate::k7::START_HZ.to_string()),
                ("stop_hz", crate::k7::STOP_HZ.to_string()),
                ("scale", quote("log")),
            ];
            if let Some(gain) = row.s21 {
                grid.extend([
                    ("s21_midband", gain.midband.to_string()),
                    ("s21_peak", gain.peak.to_string()),
                    ("s21_peak_hz", gain.peak_hz.to_string()),
                ]);
            }
            object(&grid)
        } else {
            object(&[
                ("max_abs_mv", a.peak_mv.to_string()),
                ("rms_mv", a.rms_mv.to_string()),
                ("crossings", a.crossings.to_string()),
                (
                    "max_crossing_ps",
                    optional(a.crossing_ps.map(|v| v.to_string())),
                ),
                ("codes", optional(row.codes().as_deref().map(quote))),
            ])
        };
        let profiles = array(row.profiles.iter().map(|profile| {
            let fields: Vec<_> = STAGES
                .iter()
                .zip(profile)
                .map(|(&k, v)| (k, v.to_string()))
                .collect();
            object(&fields)
        }));
        let mut fields = vec![
            ("name", quote(&case.name)),
            ("adapter", quote(adapter)),
            ("mode", optional(mode.map(quote))),
            ("source", quote(&case.path)),
            ("threads", case.threads.to_string()),
            ("wall_ns", array(row.wall_ns.iter().map(u64::to_string))),
            ("wall_ms", optional(row.wall().map(|s| s.json()))),
            ("paired_speedup", optional(row.speedup().map(|s| s.json()))),
            ("startup_timings", profiles),
            ("accuracy", accuracy),
            ("workload", quote(signals.workload.spec().0)),
            ("probe", quote(&signals.probe)),
            (
                "threshold_v",
                optional((!rf).then(|| signals.threshold.to_string())),
            ),
            ("accuracy_gate", quote(a.gate(&self.plan.limits))),
            ("binary_sha256", optional(binary.map(|b| quote(&b.sha256)))),
            ("provenance", optional(binary.map(|b| b.provenance.json()))),
            ("solve_only_s", seconds(row.solve_only_s())),
            ("e2e_s", seconds(row.e2e_s())),
            (
                "solve_only_source",
                optional(
                    row.solve_only_s
                        .iter()
                        .any(Option::is_some)
                        .then(|| quote(solve_source)),
                ),
            ),
            (
                "solve_only_samples_s",
                array(row.solve_only_s.iter().copied().map(seconds)),
            ),
            (
                "bit_parity",
                optional(self.parity(case).as_deref().map(quote)),
            ),
        ];
        if let Some(hash) = &signals.deck_sha256 {
            fields.push(("deck_sha256", quote(hash)));
        }
        if let Some(hash) = &row.output_sha256 {
            fields.push(("output_sha256", quote(hash)));
        }
        if let Workload::K7c(_, noise) = signals.workload {
            let share = row.draw_pct();
            if let Some(peak) = row.flicker_peak_uv {
                fields.push(("flicker_peak_uv", peak.to_string()));
            }
            fields.extend([
                ("noise_args", array(noise.args().iter().map(|s| quote(s)))),
                (
                    "trajectory_hash",
                    optional(
                        row.trajectory_hash
                            .map(|hash| quote(&format!("{hash:016x}"))),
                    ),
                ),
                (
                    "serial_resistor_draw_s",
                    array(row.resistor_draw_s.iter().copied().map(seconds)),
                ),
                (
                    "serial_resistor_draw_pct",
                    optional(share.map(|x| x.to_string())),
                ),
                (
                    "v13_2_gate",
                    optional(share.map(|x| (x >= 10.).to_string())),
                ),
            ]);
        }
        if let Workload::PexMesh(mesh) = signals.workload {
            let tight = mesh.tight();
            fields.extend([
                ("seed", mesh.seed.to_string()),
                ("reltol", mesh.reltol.to_string()),
                ("abstol", mesh.abstol.to_string()),
                (
                    "accuracy_reference",
                    object(&[
                        ("preset", quote("cx")),
                        ("threads", "1".into()),
                        ("reltol", tight.reltol.to_string()),
                        ("abstol", tight.abstol.to_string()),
                        (
                            "deck_sha256",
                            optional(signals.reference_sha256.as_deref().map(quote)),
                        ),
                    ]),
                ),
            ]);
        }
        if let Some(grid) = a.grid {
            fields.push(("ir_drop_mv", grid.drop_mv.to_string()));
            fields.push(("ground_bounce_mv", grid.bounce_mv.to_string()));
        }
        object(&fields)
    }

    pub fn json(&self) -> String {
        let p = self.plan;
        let reference = &p.cases[p.reference];
        let timed = p.timed();
        let order = self
            .boards
            .iter()
            .flat_map(|_| schedule(&timed, p.reference, p.runs))
            .map(|group| array(group.iter().map(|&i| quote(&p.cases[i].name))));
        let budgets = object(&[
            ("max_abs_mv", p.limits.peak_mv.to_string()),
            ("rms_mv", p.limits.rms_mv.to_string()),
            (
                "max_crossing_ps",
                p.limits.crossing_ps.unwrap_or_default().to_string(),
            ),
            (
                "require_crossing",
                p.limits.crossing_ps.is_some().to_string(),
            ),
        ]);
        let results = self.boards.iter().flat_map(|(signals, rows)| {
            p.cases
                .iter()
                .zip(rows)
                .map(move |(case, row)| self.case_json(case, row, signals))
        });
        let host: Vec<_> = self.host.iter().map(|(k, v)| (*k, quote(v))).collect();
        let mut fields = vec![
            ("schema", quote(SCHEMA)),
            ("reference", quote(&reference.name)),
            ("reference_threads", reference.threads.to_string()),
            ("netlist", optional(p.netlist.as_deref().map(quote))),
            ("timing_scope", quote(SCOPE)),
            (
                "rms_method",
                optional((!p.rf()).then(|| quote("time-weighted piecewise linear"))),
            ),
            ("runs_per_pair", p.runs.to_string()),
            ("order", array(order)),
            ("profile", p.profile.to_string()),
            ("osdi_override", optional(p.osdi.as_deref().map(quote))),
            (
                "probe",
                optional((!p.rf()).then(|| quote(&p.signals.probe))),
            ),
            (
                "threshold_v",
                optional((!p.rf()).then(|| p.signals.threshold.to_string())),
            ),
            ("code", optional(p.signals.code.as_deref().map(quote))),
            ("bits", array(p.signals.bits.iter().map(|s| quote(s)))),
            ("limits", optional((!p.rf()).then_some(budgets))),
            ("suite", quote(&p.suite)),
            ("host", object(&host)),
        ];
        if let Some(mode) = &p.zams_sparse_lu_mode {
            fields.push(("zams_sparse_lu_mode", quote(mode)));
        }
        if !p.published.is_empty() {
            fields.push((
                "published_quotes",
                array(p.published.iter().map(|q| {
                    object(&[
                        ("name", quote(&q.name)),
                        ("workload", quote(&q.workload)),
                        ("solve_only_s", seconds(q.solve_only_s)),
                        ("e2e_s", seconds(q.e2e_s)),
                        ("provenance", q.provenance.json()),
                    ])
                })),
            ));
        }
        if !p.meshes.is_empty() {
            fields.push((
                "cpu_regime_gates",
                array(self.regimes().iter().map(regime::Comparison::json)),
            ));
        }
        fields.push(("results", array(results)));
        if let Some(path) = &p.baseline_json {
            fields.push(("delta_summary", self.delta_json(path)));
        }
        object(&fields) + "\n"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quartiles_interpolate_between_ordered_samples() {
        let s = Stats::of([10., 4., 1., 2.]).unwrap();
        assert_eq!(
            s,
            Stats {
                median: 3.,
                q1: 1.75,
                q3: 5.5
            }
        );
        assert_eq!(s.q3 - s.q1, 3.75);
        assert_eq!(Stats::of([9., 1., 2.]).unwrap().median, 2.);
        assert_eq!(Stats::of([7.]).unwrap().q1, 7.);
        assert_eq!(Stats::of([]), None);
    }

    #[test]
    fn json_escapes_paths_and_control_characters() {
        assert_eq!(quote("a\"\\\n\tß"), r#""a\"\\\u000a\u0009ß""#);
    }
}
