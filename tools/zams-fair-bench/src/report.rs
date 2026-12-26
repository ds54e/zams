use super::{
    adapter::STAGES,
    plan::{Adapter, Case, Signals},
    schedule, Plan, Row,
};
use std::{collections::BTreeMap, env, fmt::Write, fs};

pub struct Report<'a> {
    pub(crate) plan: &'a Plan,
    pub(crate) boards: Vec<(Signals, Vec<Row>)>,
    pub(crate) hashes: BTreeMap<&'a str, String>,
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

const SCOPE: &str = "End-to-end wall time includes setup, parsing, model load, solve and output.";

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
        if !case.adapter.native() {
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
        let (adapter, mode) = match &case.adapter {
            Adapter::Zams(preset) => ("zams", Some(quote(preset))),
            Adapter::Ngspice(mode) => ("ngspice", Some(quote(mode))),
            Adapter::Command => ("command", None),
            Adapter::Import => ("import", None),
        };
        let a = row.accuracy;
        let hash = self.hashes.get(case.name.as_str()).map(|s| quote(s));
        let accuracy = object(&[
            ("max_abs_mv", a.peak_mv.to_string()),
            ("rms_mv", a.rms_mv.to_string()),
            ("crossings", a.crossings.to_string()),
            (
                "max_crossing_ps",
                optional(a.crossing_ps.map(|v| v.to_string())),
            ),
            ("codes", optional(row.codes().as_deref().map(quote))),
        ]);
        let profiles = array(row.profiles.iter().map(|profile| {
            let fields: Vec<_> = STAGES
                .iter()
                .zip(profile)
                .map(|(&k, v)| (k, v.to_string()))
                .collect();
            object(&fields)
        }));
        object(&[
            ("name", quote(&case.name)),
            ("adapter", quote(adapter)),
            ("mode", optional(mode)),
            ("source", quote(&case.path)),
            ("threads", case.threads.to_string()),
            ("wall_ns", array(row.wall_ns.iter().map(u64::to_string))),
            ("wall_ms", optional(row.wall().map(|s| s.json()))),
            ("paired_speedup", optional(row.speedup().map(|s| s.json()))),
            ("startup_timings", profiles),
            ("accuracy", accuracy),
            ("workload", quote(signals.workload.spec().0)),
            ("probe", quote(&signals.probe)),
            ("threshold_v", signals.threshold.to_string()),
            ("accuracy_gate", quote(a.gate(&self.plan.limits))),
            ("binary_sha256", optional(hash)),
            (
                "bit_parity",
                optional(self.parity(case).as_deref().map(quote)),
            ),
        ])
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
        object(&[
            ("schema", quote("zams.fair-bench/1")),
            ("reference", quote(&reference.name)),
            ("reference_threads", reference.threads.to_string()),
            ("netlist", optional(p.netlist.as_deref().map(quote))),
            ("timing_scope", quote(SCOPE)),
            ("rms_method", quote("time-weighted piecewise linear")),
            ("runs_per_pair", p.runs.to_string()),
            ("order", array(order)),
            ("profile", p.profile.to_string()),
            ("osdi_override", optional(p.osdi.as_deref().map(quote))),
            ("probe", quote(&p.signals.probe)),
            ("threshold_v", p.signals.threshold.to_string()),
            ("code", optional(p.signals.code.as_deref().map(quote))),
            ("bits", array(p.signals.bits.iter().map(|s| quote(s)))),
            ("limits", budgets),
            ("suite", quote(&p.suite)),
            ("host", object(&host)),
            ("results", array(results)),
        ]) + "\n"
    }

    pub fn markdown(&self) -> String {
        let p = self.plan;
        let reference = &p.cases[p.reference];
        let mut out = format!("# Transient comparison\n\nReference **{} ({}T)**. {SCOPE} Thread counts are requested or declared.\n\n",
            reference.name, reference.threads);
        if p.profile {
            out.push_str("Zams wall times include profiling.\n\n");
        }
        if p.cases.iter().any(|c| matches!(c.adapter, Adapter::Import)) {
            out.push_str("Imported waveforms are accuracy-only.\n\n");
        }
        writeln!(out, "Suite `{}`.\n", p.suite).unwrap();
        out.push_str("Paired × is the median reference/candidate time ratio. Errors are worst across runs. RMS is time-weighted. Δ is the largest absolute crossing shift.\n\n");
        for (key, value) in &self.host {
            let value = value.replace(['\n', '\r', '`'], " ");
            writeln!(out, "- {key} `{value}`").unwrap();
        }
        for (case, hash) in &self.hashes {
            writeln!(out, "- {case} SHA-256 `{hash}`").unwrap();
        }
        for (signals, rows) in &self.boards {
            writeln!(out, "\n## {}\n", signals.workload.spec().0).unwrap();
            self.table(&mut out, signals, rows);
        }
        out
    }

    fn table(&self, out: &mut String, signals: &Signals, rows: &[Row]) {
        let p = self.plan;
        let probe = signals.probe.replace('|', "\\|").replace('`', "&#96;");
        writeln!(
            out,
            "Probe `{probe}` at {} V. Limits are {} mV peak, {} mV RMS and {} ps.\n",
            signals.threshold,
            p.limits.peak_mv,
            p.limits.rms_mv,
            p.limits.crossing_ps.unwrap_or_default()
        )
        .unwrap();
        out.push_str("| Case | Threads | Runs | Median ms | IQR ms | Paired × | Max mV | RMS mV | Max Δ ps | Codes | Bit parity | Gate |\n\
                      |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|\n");
        for (case, row) in p.cases.iter().zip(rows) {
            let wall = row.wall().map_or_else(
                || "— | —".into(),
                |s| format!("{:.3} | {:.3}", s.median, s.q3 - s.q1),
            );
            let ratio = row
                .speedup()
                .map_or_else(|| "—".into(), |s| format!("{:.3}", s.median));
            let a = row.accuracy;
            let gate = a.gate(&p.limits);
            let ps = a.crossing_ps.map_or_else(|| "—".into(), display_error);
            let name = match case.adapter {
                Adapter::Import => format!("{} (import)", case.name),
                _ => case.name.clone(),
            };
            writeln!(
                out,
                "| {name} | {} | {} | {wall} | {ratio} | {} | {} | {ps} | {} | {} | {gate} |",
                case.threads,
                row.wall_ns.len(),
                display_error(a.peak_mv),
                display_error(a.rms_mv),
                row.codes().as_deref().unwrap_or("—"),
                self.parity(case).as_deref().unwrap_or("—")
            )
            .unwrap();
        }
        if p.profile {
            out.push_str("\n### Zams profile medians (ms)\n\n| Case | Parse | Model load | Qualify | Build | Solve |\n|---|---:|---:|---:|---:|---:|\n");
            for (case, row) in p
                .cases
                .iter()
                .zip(rows)
                .filter(|(_, r)| !r.profiles.is_empty())
            {
                write!(out, "| {} |", case.name).unwrap();
                for i in 0..STAGES.len() {
                    let stats = Stats::of(row.profiles.iter().map(|v| v[i] as f64 * 1e-6)).unwrap();
                    write!(out, " {:.6} |", stats.median).unwrap();
                }
                out.push('\n');
            }
        }
    }
}

fn display_error(value: f64) -> String {
    if value == 0.0 {
        "0".into()
    } else if value < 0.001 {
        format!("{value:.3e}")
    } else {
        format!("{value:.4}")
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
