use super::*;
use std::fmt::Write as _;
use std::io::Write as _;
use std::num::NonZeroU128;
use std::time::{SystemTime, UNIX_EPOCH};
use zams_cli::{quote_json, JSON_V1_PREFIX};

pub fn hash(s: &str) -> String {
    sha256::digest(s.as_bytes()).unwrap()
}

#[derive(Clone, Copy, PartialEq)]
pub enum State {
    Pass,
    Fail,
    Skip,
    Nonconverged,
}

#[derive(PartialEq)]
pub struct Row {
    pub group: String,
    pub name: String,
    pub state: State,
    pub phase_counters: Option<PhaseCounters>,
    input: String,
    pub metrics: Vec<(&'static str, f64)>,
}

impl Row {
    pub fn new(group: &str, name: &str) -> Self {
        Self {
            group: group.into(),
            name: name.into(),
            state: State::Pass,
            phase_counters: None,
            input: String::new(),
            metrics: vec![],
        }
    }

    pub fn input(&mut self, deck: &str) {
        self.input = hash(deck);
    }

    fn metric(&self, key: &str) -> Option<f64> {
        self.metrics
            .iter()
            .find(|(k, _)| *k == key)
            .map(|(_, v)| *v)
    }

    fn state_name(&self) -> &'static str {
        match self.state {
            State::Pass => "pass",
            State::Fail => "fail",
            State::Skip => "skip",
            State::Nonconverged => "nonconverged",
        }
    }

    fn display_name(&self) -> &str {
        if self.group == "DC divider" && self.name == "zams" {
            "Zams"
        } else {
            &self.name
        }
    }

    fn json(&self) -> String {
        let state = self.state_name();
        // Labels are from the compiled inventory. No process diagnostics or host paths.
        let mut s = format!(
            r#"{{"group":{},"name":{},"state":"{state}","input_sha256":"{}""#,
            quote_json(&self.group),
            quote_json(&self.name),
            self.input
        );
        for (name, value) in &self.metrics {
            write!(s, ",{}:{value}", quote_json(name)).unwrap();
        }
        if let Some(counters) = &self.phase_counters {
            write!(s, r#","phase_counters":{}"#, counters.json()).unwrap();
        }
        s.push('}');
        s
    }
}

#[derive(Default)]
pub struct Report {
    rows: Vec<Row>,
    comparisons: Vec<Row>,
    timings: Vec<Timing>,
    timing_error: Option<String>,
    warmup: usize,
    repeats: usize,
    pub vacask_absent: bool,
}

struct Provenance {
    captured_date: String,
    host_cpu: String,
    os: String,
    rustc: String,
}

// UTC calendar date without depending on a date utility in the runner's PATH.
fn utc_date(mut days: u64) -> String {
    for year in 1970..=9999 {
        let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
        let length = if leap { 366 } else { 365 };
        if days >= length {
            days -= length;
            continue;
        }
        let feb = if leap { 29 } else { 28 };
        let months = [31, feb, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
        for (i, length) in months.into_iter().enumerate() {
            if days < length {
                return format!("{year:04}-{:02}-{:02}", i + 1, days + 1);
            }
            days -= length;
        }
    }
    "unknown".into()
}

impl Provenance {
    fn capture() -> Self {
        let probe = |program: &str, arg: &str| -> Option<String> {
            let output = zams_cli::env_compat::child_command(program)
                .arg(arg)
                .output()
                .ok()?;
            let banner = stdout(output).ok()?;
            let line = banner.lines().next()?.trim();
            (!line.is_empty()).then(|| line.to_owned())
        };
        #[cfg(target_os = "linux")]
        let cpuinfo = fs::read_to_string("/proc/cpuinfo").unwrap_or_default();
        #[cfg(target_os = "linux")]
        let host_cpu = cpuinfo.lines().find_map(|line| {
            let (key, value) = line.split_once(':')?;
            let value = value.trim();
            (key.trim() == "model name" && !value.is_empty()).then(|| value.to_owned())
        });
        #[cfg(not(target_os = "linux"))]
        let host_cpu = env::var("PROCESSOR_IDENTIFIER").ok();
        #[cfg(unix)]
        let os = probe("uname", "-sr").unwrap_or_else(|| env::consts::OS.into());
        #[cfg(not(unix))]
        let os = env::consts::OS.into();
        Self {
            captured_date: SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map(|elapsed| utc_date(elapsed.as_secs() / 86_400))
                .unwrap_or_else(|_| "unknown".into()),
            host_cpu: host_cpu.unwrap_or_else(|| env::consts::ARCH.into()),
            os,
            rustc: probe("rustc", "--version").unwrap_or_else(|| "unknown".into()),
        }
    }
}

#[derive(Default)]
struct Timing {
    name: String,
    reference: String,
    runs: Vec<[NonZeroU128; 2]>,
    zams_ns: f64,
    reference_ns: f64,
    speedup: f64,
}

impl Timing {
    fn json(&self) -> String {
        let runs = self
            .runs
            .iter()
            .map(|[a, b]| format!("[{a},{b}]"))
            .collect::<Vec<_>>()
            .join(",");
        format!(
            r#"{{{JSON_V1_PREFIX}"case":{},"reference":{},"zams_ns":{},"reference_ns":{},"speedup":{},"runs_ns":[{runs}]}}"#,
            quote_json(&self.name),
            quote_json(&self.reference),
            self.zams_ns,
            self.reference_ns,
            self.speedup
        )
    }
}

const GROUPS: [&str; 4] = ["DC divider", "*match", "SG13G2", "SKY130"];
const FAULTS: usize = 6;

pub fn self_check() -> usize {
    let grid = [0., 1.];
    let clean = [vec![0., 0.], vec![1., 0.5]];
    let ok = |rows: &[Vec<f64>]| corpus::compare(rows, &clean, &grid).is_ok();
    if !ok(&clean) || !mismatch::passes(1., 1., 100.) {
        return 0;
    }
    let reject = |x, y| !ok(&[clean[0].clone(), vec![x, y]]);
    [
        reject(1., 0.503),
        reject(1., f64::NAN),
        reject(0.9, 0.5),
        !ok(&clean[..1]),
        !mismatch::passes(1., 1., 99.9),
        !mismatch::passes(1., 1.1, 100.),
    ]
    .into_iter()
    .filter(|b| *b)
    .count()
}

fn gate(ok: bool) -> &'static str {
    if ok {
        "Pass"
    } else {
        "Fail"
    }
}

impl Report {
    // Validate every round (including warmups) and the final publication. Rows
    // can also be recorded directly, outside measure's repeatability checks.
    fn validate(&self) -> Result<()> {
        if let Some(error) = &self.timing_error {
            return Err(error.clone().into());
        }
        for row in self.rows.iter().chain(&self.comparisons) {
            let mut keys = std::collections::BTreeSet::from([
                "group",
                "name",
                "state",
                "input_sha256",
                "phase_counters",
            ]);
            for &(key, value) in &row.metrics {
                if !keys.insert(key) {
                    return Err(format!("duplicate metric {key} for {}", row.display_name()).into());
                }
                if !value.is_finite()
                    || matches!(key, "max_error_v" | "vacask_max_error_v")
                        && !(value * 1e3).is_finite()
                {
                    return Err(format!("non-finite {key} for {}", row.display_name()).into());
                }
                if matches!(key, "points" | "runs")
                    && (value.fract() != 0. || !(0.0..usize::MAX as f64 + 1.).contains(&value))
                {
                    return Err(format!("invalid {key} count for {}", row.display_name()).into());
                }
            }
        }
        Ok(())
    }

    pub fn record(&mut self, mut row: Row, result: Result<()>) {
        if let Err(e) = result {
            row.state = State::Fail;
            let _ = writeln!(
                std::io::stderr(),
                "{} {}: {e}",
                row.group,
                row.display_name()
            );
        }
        self.rows.push(row);
    }
    pub fn three_way(&mut self, mut row: Row, result: Result<()>) {
        if let Err(e) = result {
            row.state = State::Fail;
            let _ = writeln!(std::io::stderr(), "VACASK {}: {e}", row.name);
        }
        if row.name == "DC divider" {
            let mut divider = Row::new("DC divider", "VACASK");
            divider.input.clone_from(&row.input);
            divider.state = row.state;
            if let Some(err) = row.metric("vacask_max_error_v") {
                divider.metrics.push(("max_error_v", err));
            }
            self.rows.push(divider);
        }
        self.comparisons.push(row);
    }
    pub fn measure(
        warmup: usize,
        repeats: usize,
        mut run: impl FnMut(&mut Self) -> Result<()>,
    ) -> Result<Self> {
        if repeats == 0 {
            return Err("--repeats must be positive".into());
        }
        let rounds = warmup
            .checked_add(repeats)
            .ok_or("--warmup + --repeats overflow")?;
        let mut previous = Self::default();
        for i in 0..rounds {
            let series = previous.timings.len();
            let mut round = Self {
                warmup,
                repeats,
                timings: std::mem::take(&mut previous.timings),
                ..Self::default()
            };
            run(&mut round)?;
            round.validate()?;
            if i > 0
                && (round.rows != previous.rows
                    || round.comparisons != previous.comparisons
                    || round.vacask_absent != previous.vacask_absent)
            {
                return Err(format!("non-repeatable benchmark results in round {}", i + 1).into());
            }
            // Keep the keys across warm-ups. A duplicate pair in one round
            // must not compensate for a missing pair in another.
            if i > 0 && round.timings.len() != series {
                return Err(format!("unexpected timing series in round {}", i + 1).into());
            }
            for t in &mut round.timings {
                if t.runs.len() != i.saturating_sub(warmup) + 1 {
                    return Err(format!(
                        "expected one timing for {} vs {} in round {}",
                        t.name,
                        t.reference,
                        i + 1
                    )
                    .into());
                }
                if i < warmup {
                    t.runs.clear();
                }
            }
            previous = round;
        }
        // The speed gate applies once to the two medians. A warm-up or a
        // single slow repeat must never decide the outcome.
        for row in &mut previous.rows {
            if row.group == "*match" && row.state == State::Pass {
                let timing = previous
                    .timings
                    .iter()
                    .find(|t| t.name == row.name && t.reference == "naive MC")
                    .ok_or("missing mismatch timing")?;
                if !mismatch::passes(
                    row.metric("sigma").ok_or("missing sigma")?,
                    row.metric("mc_sigma").ok_or("missing MC sigma")?,
                    timing.speedup,
                ) {
                    row.state = State::Fail;
                    let _ = writeln!(
                        std::io::stderr(),
                        "{} sigma error above 5% or speedup below 100x",
                        row.name
                    );
                }
            }
        }
        Ok(previous)
    }

    pub fn time(&mut self, name: &str, reference: &str, ns: u128, other: u128) {
        // A bad pair must fail the round even if another sample takes its place.
        let [Some(ns), Some(other)] = [ns, other].map(NonZeroU128::new) else {
            self.timing_error
                .get_or_insert_with(|| format!("zero timing for {name} vs {reference}"));
            return;
        };
        let timing = match self
            .timings
            .iter_mut()
            .find(|t| t.name == name && t.reference == reference)
        {
            Some(t) => t,
            None => {
                self.timings.push(Timing {
                    name: name.into(),
                    reference: reference.into(),
                    ..Timing::default()
                });
                self.timings.last_mut().unwrap()
            }
        };
        timing.runs.push([ns, other]);
        if timing.runs.len() < self.repeats {
            return;
        }
        let median = |column: usize| {
            let mut values: Vec<_> = timing.runs.iter().map(|pair| pair[column].get()).collect();
            values.sort_unstable();
            let n = values.len();
            (values[(n - 1) / 2] as f64 + values[n / 2] as f64) / 2.
        };
        timing.zams_ns = median(0);
        timing.reference_ns = median(1);
        timing.speedup = timing.reference_ns / timing.zams_ns;
    }

    fn counts(&self, group: &str) -> [usize; 3] {
        Self::tally(self.rows.iter().filter(|r| r.group == group))
    }
    fn tally<'a>(rows: impl IntoIterator<Item = &'a Row>) -> [usize; 3] {
        let mut n = [0; 3];
        for row in rows {
            n[match row.state {
                State::Pass => 0,
                State::Fail | State::Nonconverged => 1,
                State::Skip => 2,
            }] += 1;
        }
        n
    }
    pub fn passed(&self, faults: usize) -> bool {
        let foundry = self.counts("SG13G2")[0] + self.counts("SKY130")[0];
        faults == FAULTS
            && self.comparisons.iter().all(|row| {
                row.state == State::Pass || (self.vacask_absent && row.state == State::Skip)
            })
            && self.rows.iter().all(|r| match r.state {
                State::Skip => self.vacask_absent && r.name == "VACASK" && r.group == "DC divider",
                State::Fail => false,
                State::Nonconverged => matches!(r.group.as_str(), "SG13G2" | "SKY130"),
                State::Pass => true,
            })
            && foundry >= 57
            && self.counts("*match")[0] == 5
            && self.counts("DC divider")[0] >= 2
    }
    fn foundry_gates(&self) -> (bool, String, String) {
        let mut summary = String::new();
        let mut below = String::new();
        let mut all = true;
        for (kit, target, requirement) in [("SG13G2", 1., "above"), ("SKY130", 1.2, "at least")] {
            let cases: Vec<_> = self
                .timings
                .iter()
                .filter(|t| t.reference == corpus::NG)
                .filter_map(|t| {
                    t.name
                        .split_once('/')
                        .filter(|(k, _)| *k == kit)
                        .map(|(_, name)| (name, t))
                })
                .collect();
            let meets = |speed: f64| {
                if kit == "SG13G2" {
                    speed > target
                } else {
                    speed >= target
                }
            };
            let hits = cases.iter().filter(|(_, t)| meets(t.speedup)).count();
            let minimum = cases
                .iter()
                .min_by(|a, b| a.1.speedup.total_cmp(&b.1.speedup))
                .map_or_else(String::new, |(name, t)| {
                    format!(", minimum {:.6}× on `{name}`", t.speedup)
                });
            let ok = hits == 20 && cases.len() == 20;
            all &= ok;
            writeln!(
                summary,
                "| {kit} vs {} | 20/20 {requirement} {target:.2}× | {hits}/20{minimum} | {} |",
                corpus::NG,
                gate(ok)
            )
            .unwrap();
            if hits == cases.len() {
                continue;
            }
            writeln!(below, "\n### {kit} cases below {target:.2}×\n").unwrap();
            write!(below, "| Circuit |").unwrap();
            for i in 1..=self.repeats {
                write!(below, " Run {i} |").unwrap();
            }
            writeln!(below, " Median Zams | Median ngspice | Speedup |").unwrap();
            writeln!(below, "| --- |{}", " ---: |".repeat(self.repeats + 3)).unwrap();
            for (name, t) in cases.into_iter().filter(|(_, t)| !meets(t.speedup)) {
                write!(below, "| `{name}` |").unwrap();
                for &[a, b] in &t.runs {
                    write!(below, " {:.6}× |", b.get() as f64 / a.get() as f64).unwrap();
                }
                writeln!(
                    below,
                    " {:.6} ms | {:.6} ms | {:.6}× |",
                    t.zams_ns / 1e6,
                    t.reference_ns / 1e6,
                    t.speedup
                )
                .unwrap();
            }
        }
        (all, summary, below)
    }

    fn render(&self, faults: usize, provenance: &Provenance) -> Result<(String, String)> {
        self.validate()?;
        for t in &self.timings {
            if t.runs.is_empty()
                || (self.repeats != 0 && t.runs.len() != self.repeats)
                || [t.zams_ns, t.reference_ns, t.speedup]
                    .iter()
                    .any(|&v| !v.is_finite() || v <= 0.)
            {
                return Err(format!("invalid timing for {} vs {}", t.name, t.reference).into());
            }
        }
        let mut counts = Vec::new();
        let mut kits = String::new();
        let mut passed = 0;
        let (mut total_pass, mut total_fail, mut total_skip) = (0, 0, 0);
        for group in GROUPS {
            let [p, f, s] = self.counts(group);
            total_pass += p;
            total_fail += f;
            total_skip += s;
            counts.push(format!(r#""{group}":{{"pass":{p},"fail":{f},"skip":{s}}}"#));
            if matches!(group, "SG13G2" | "SKY130") {
                writeln!(kits, "| {group} | {p} | {f} | {s} |").unwrap();
                passed += p;
            }
        }
        let mut engines = String::new();
        let mut projections = String::new();
        let mut failures = String::new();
        let mut points = 0usize;
        let mut compared = 0;
        let mut worst = 0f64;
        let mut worst_case = "—".to_owned();
        for row in &self.rows {
            let name = row.display_name();
            let state = match row.state {
                State::Pass => "pass",
                State::Skip => "skipped (unavailable)",
                State::Nonconverged => "nonconverged",
                State::Fail => "fail",
            };
            if matches!(row.state, State::Fail | State::Nonconverged) {
                writeln!(failures, "\n`{} / {name}` — {state}", row.group).unwrap();
            }
            let metric = |key| row.metric(key);
            match row.group.as_str() {
                "DC divider" => writeln!(engines, "| {name} | {state} |").unwrap(),
                "*match" => {
                    let speed = self
                        .timings
                        .iter()
                        .find(|t| t.reference == "naive MC" && t.name == name)
                        .map_or_else(|| "—".into(), |t| format!("{:.6}×", t.speedup));
                    if let (Some(n), Some(a), Some(b)) =
                        (metric("runs"), metric("sigma"), metric("mc_sigma"))
                    {
                        writeln!(
                            projections,
                            "| `{name}` | {n} | {a:.6e} | {b:.6e} | {speed} | {state} |"
                        )
                        .unwrap();
                    } else {
                        writeln!(projections, "| `{name}` | — | — | — | {speed} | {state} |")
                            .unwrap();
                    }
                }
                "SG13G2" | "SKY130" => {
                    if let (Some(n), Some(err)) = (metric("points"), metric("max_error_v")) {
                        points = points
                            .checked_add(n as usize)
                            .ok_or("sample count overflow")?;
                        compared += 1;
                        if compared == 1 || err > worst {
                            worst = err;
                            worst_case = format!("{} mV on `{}/{name}`", 1e3 * err, row.group);
                        }
                    }
                }
                _ => return Err(format!("unknown benchmark group {:?}", row.group).into()),
            }
        }
        let [vac_pass, vac_fail, vac_skip] = Self::tally(&self.comparisons);
        let mut three_way = String::new();
        for row in &self.comparisons {
            let peak = |key| {
                row.metric(key)
                    .map_or_else(|| "—".into(), |x| format!("{x:.6e}"))
            };
            let state = match row.state {
                State::Pass => "pass",
                State::Skip => "skipped",
                _ => "fail",
            };
            writeln!(
                three_way,
                "| `{}` | {} | {} | {} | {} | {state} |",
                row.name,
                row.group,
                row.metric("points").unwrap_or_default(),
                peak("ngspice_max_error_v"),
                peak("vacask_max_error_v")
            )
            .unwrap();
        }
        let comparisons = self
            .comparisons
            .iter()
            .map(Row::json)
            .collect::<Vec<_>>()
            .join(",\n      ");
        let ok = self.passed(faults);
        let seed = mismatch::SEED;
        let zams_version = zams_cli::json_envelope::PACKAGE_VERSION;
        let warmup = self.warmup;
        let repeats = self.repeats;
        let cases = self
            .rows
            .iter()
            .map(Row::json)
            .collect::<Vec<_>>()
            .join(",\n    ");
        let counts = counts.join(",\n    ");
        let json = format!(
            r#"{{
  {JSON_V1_PREFIX}
  "schema":1,
  "provenance":{{
    "zams_version":{},
    "captured_date":{},
    "host_cpu":{},
    "os":{},
    "rustc":{},
    "warmup":{warmup},
    "repeats":{repeats}
  }},
  "passed":{ok},
  "totals":{{"pass":{total_pass},"fail":{total_fail},"skip":{total_skip}}},
  "detected_deliberate_faults":{faults},
  "mismatch":{{"seed":{seed},"min_speedup":100,"sigma_rtol":0.05,"repeats":{repeats}}},
  "tier_a":{{"passed":{passed},"total":60,"min_converged":57,"threads":[1,20],"voltage_passed":{compared},"samples":{points},"atol_v":0.002}},
  "three_way":{{
    "engines":["zams","ngspice-47 KLU","VACASK 0.3.4"],
    "threads":1,"atol_v":0.002,
    "counts":{{"pass":{vac_pass},"fail":{vac_fail},"skip":{vac_skip}}},
    "cases":[
      {comparisons}
    ]
  }},
  "counts":{{
    {counts}
  }},
  "cases":[
    {cases}
  ]
}}
"#,
            quote_json(zams_version),
            quote_json(&provenance.captured_date),
            quote_json(&provenance.host_cpu),
            quote_json(&provenance.os),
            quote_json(&provenance.rustc),
        );
        let peak = if compared > 0 {
            format!(" Peak absolute error was {worst:.6e} V.")
        } else {
            String::new()
        };
        let (speed_ok, speed_gates, below) = self.foundry_gates();
        let match_pass = self.counts("*match")[0];
        let match_min = self
            .timings
            .iter()
            .filter(|t| t.reference == "naive MC")
            .map(|t| t.speedup)
            .reduce(f64::min)
            .map_or_else(String::new, |x| format!(", minimum {x:.6}×"));
        let vac_peak = self
            .comparisons
            .iter()
            .filter_map(|row| Some((row.metric("vacask_max_error_v")?, &row.name)))
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .map_or_else(String::new, |(v, name)| {
                format!(" Peak error vs VACASK was {} mV on `{name}`.", v * 1e3)
            });
        let vac_ok = [vac_pass, vac_fail, vac_skip] == [41, 0, 0];
        let accurate = compared == 40 && worst <= 0.002;
        let promote = ok && passed == 60 && speed_ok && vac_ok && accurate;
        let cell = |s: &str| {
            s.replace('\\', "\\\\")
                .replace('|', "\\|")
                .replace('`', "\\`")
        };
        let mut md = format!(
            include_str!("status.md.in"),
            zams_version = zams_version,
            captured_date = provenance.captured_date,
            host_cpu = cell(&provenance.host_cpu),
            os = cell(&provenance.os),
            rustc = cell(&provenance.rustc),
            promotion = if promote { "passed" } else { "blocked" },
            complete = gate(passed == 60),
            speed_gates = speed_gates,
            below = below,
            worst_case = worst_case,
            accurate = gate(accurate),
            match_pass = match_pass,
            match_min = match_min,
            match_gate = gate(match_pass == 5),
            vac_gate = gate(vac_ok),
            vac_peak = vac_peak,
            fault_gate = gate(faults == FAULTS),
            warmup = warmup,
            repeats = repeats,
            verdict = if ok { "PASS" } else { "FAIL" },
            total_pass = total_pass,
            total_fail = total_fail,
            total_skip = total_skip,
            faults = faults,
            FAULTS = FAULTS,
            engines = engines,
            three_way = three_way,
            vac_pass = vac_pass,
            vac_fail = vac_fail,
            vac_skip = vac_skip,
            seed = seed,
            projections = projections,
            kits = kits,
            passed = passed,
            compared = compared,
            points = points,
            peak = peak,
            failures = failures,
            digest = hash(&json)
        );
        md.push('\n');
        writeln!(md, "<!-- sha256: {} -->", hash(&md)).unwrap();
        Ok((json, md))
    }

    /// One record per status.json case. Timed rows include the corresponding
    /// medians from timings.json. Unavailable measurements stay empty.
    pub fn csv(&self) -> String {
        const METRICS: [&str; 7] = [
            "points",
            "max_error_v",
            "ngspice_max_error_v",
            "vacask_max_error_v",
            "runs",
            "sigma",
            "mc_sigma",
        ];
        let field = |s: &str| {
            if s.contains([',', '"', '\n', '\r']) {
                format!("\"{}\"", s.replace('"', "\"\""))
            } else {
                s.to_owned()
            }
        };
        let mut out = format!(
            "section,group,name,state,input_sha256,{},reference,zams_ns,reference_ns,speedup\n",
            METRICS.join(",")
        );
        for (section, rows) in [("cases", &self.rows), ("three_way", &self.comparisons)] {
            for row in rows {
                write!(
                    out,
                    "{section},{},{},{},{}",
                    field(&row.group),
                    field(&row.name),
                    row.state_name(),
                    row.input
                )
                .unwrap();
                for key in METRICS {
                    out.push(',');
                    if let Some(value) = row.metric(key).filter(|v| v.is_finite()) {
                        write!(out, "{value}").unwrap();
                    }
                }
                // The divider VACASK status mirrors its three_way record.
                // Include each timing series just once.
                let (case, reference) = match (section, row.group.as_str()) {
                    ("three_way", _) => (row.name.clone(), vacask::NAME),
                    (_, "DC divider") => (row.group.clone(), row.name.as_str()),
                    (_, "*match") => (row.name.clone(), "naive MC"),
                    _ => (format!("{}/{}", row.group, row.name), corpus::NG),
                };
                if let Some(t) = self
                    .timings
                    .iter()
                    .find(|t| t.name == case && t.reference == reference)
                {
                    writeln!(
                        out,
                        ",{},{},{},{}",
                        field(&t.reference),
                        t.zams_ns,
                        t.reference_ns,
                        t.speedup
                    )
                    .unwrap();
                } else {
                    out.push_str(",,,,\n");
                }
            }
        }
        out
    }

    pub fn publish(&self, out: &Path, faults: usize) -> Result<(String, String)> {
        let (json, md) = self.render(faults, &Provenance::capture())?;
        let times = format!(
            "[\n  {}\n]\n",
            self.timings
                .iter()
                .map(Timing::json)
                .collect::<Vec<_>>()
                .join(",\n  ")
        );
        fs::create_dir_all(out)?;
        fs::write(out.join("status.json"), &json)?;
        fs::write(out.join("timings.json"), times)?;
        fs::write(out.join("status.md"), &md)?;
        fs::write(out.join("status.sha256"), seal(out)?)?;
        Ok((json, md))
    }
}

fn seal(out: &Path) -> Result<String> {
    let mut seal = String::new();
    for name in ["status.md", "status.json", "timings.json"] {
        writeln!(
            seal,
            "{}  {name}",
            hash(&fs::read_to_string(out.join(name))?)
        )?;
    }
    Ok(seal)
}

pub fn verify(out: &Path) -> Result<()> {
    if fs::read_to_string(out.join("status.sha256"))? != seal(out)? {
        return Err("SHA-256 mismatch".into());
    }
    let md = fs::read_to_string(out.join("status.md"))?;
    let (body, footer) = md
        .rsplit_once("<!-- sha256: ")
        .ok_or("missing Markdown seal")?;
    let digest = hash(&fs::read_to_string(out.join("status.json"))?);
    if footer != format!("{} -->\n", hash(body)) || !body.contains(&digest) {
        return Err("invalid Markdown seal or JSON digest".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_provenance() -> Provenance {
        Provenance {
            captured_date: "2026-01-02".into(),
            host_cpu: "Example CPU 3.0 GHz".into(),
            os: "Linux 6.8".into(),
            rustc: "rustc 1.90.0".into(),
        }
    }

    #[test]
    fn utc_date_handles_epoch_and_century_leap_years() {
        assert_eq!(utc_date(0), "1970-01-01");
        assert_eq!(utc_date(11_016), "2000-02-29");
        assert_eq!(utc_date(47_541), "2100-03-01");
    }

    #[test]
    fn provenance_matches_in_json_and_markdown() -> Result<()> {
        let report = Report::measure(2, 4, |_| Ok(()))?;
        let (data, md) = report.render(6, &test_provenance()).unwrap();
        let parsed = json::parse(&data);
        let provenance = &parsed["provenance"];
        for (key, value) in [
            ("zams_version", zams_cli::json_envelope::PACKAGE_VERSION),
            ("captured_date", "2026-01-02"),
            ("host_cpu", "Example CPU 3.0 GHz"),
            ("os", "Linux 6.8"),
            ("rustc", "rustc 1.90.0"),
        ] {
            assert_eq!(provenance[key].string(), value);
            let utc = if key == "captured_date" { " (UTC)" } else { "" };
            assert!(md.contains(&format!("| `{key}`{utc} | {value} |")));
        }
        for (key, count) in [("warmup", 2), ("repeats", 4)] {
            assert_eq!(provenance[key].number(), f64::from(count));
            assert!(md.contains(&format!("| `{key}` | {count} |")));
        }
        Ok(())
    }

    #[test]
    fn provenance_escapes_host_text_for_each_format() {
        let mut provenance = test_provenance();
        provenance.host_cpu = r#"CPU "A" | B"#.into();
        let (data, md) = fixture().render(6, &provenance).unwrap();
        assert!(data.contains(r#""host_cpu":"CPU \"A\" | B""#));
        assert!(md.contains(r#"| `host_cpu` | CPU "A" \| B |"#));
    }

    #[test]
    fn offline_verify_accepts_the_existing_published_seal() -> Result<()> {
        verify(&Path::new(env!("CARGO_MANIFEST_DIR")).join("../../docs"))
    }

    #[test]
    fn offline_verify_binds_provenance_to_the_markdown_report() -> Result<()> {
        let dir = env::temp_dir().join(format!("zams-provenance-test-{}", std::process::id()));
        fs::create_dir(&dir)?;
        let (data, _) = fixture().publish(&dir, 6)?;
        verify(&dir)?;

        // Refreshing the outer checksums cannot hide a change to the recorded run.
        let changed = data.replace(r#""warmup":0"#, r#""warmup":1"#);
        assert_ne!(data, changed);
        fs::write(dir.join("status.json"), changed)?;
        fs::write(dir.join("status.sha256"), seal(&dir)?)?;
        assert!(verify(&dir).is_err());
        fs::remove_dir_all(dir)?;
        Ok(())
    }

    fn fixture() -> Report {
        let mut report = Report {
            vacask_absent: true,
            repeats: 1,
            ..Report::default()
        };
        for name in ["zams", "ngspice-47 KLU", "VACASK"] {
            let mut row = Row::new("DC divider", name);
            if name == "VACASK" {
                row.state = State::Skip;
            }
            report.record(row, Ok(()));
        }
        for name in ["dcmatch", "acmatch", "stbmatch", "tranmatch", "hbmatch"] {
            let mut row = Row::new("*match", name);
            row.metrics
                .extend([("runs", 1024.), ("sigma", 0.01), ("mc_sigma", 0.0102)]);
            report.record(row, Ok(()));
        }
        for kit in ["SG13G2", "SKY130"] {
            for i in 0..30 {
                report.record(Row::new(kit, &i.to_string()), Ok(()));
            }
        }
        report
    }

    #[test]
    fn phase_counters_are_exact_and_part_of_repeatability() {
        let counts = PhaseCounters {
            newton_iterations: (1 << 53) + 1,
            lu_factorizations: 8,
            lu_refactorizations: 23,
            structural_nnz: 40,
            factor_nnz: 59,
            lte_rejections: 3,
        };
        let log = format!("setup\nphase_counters={}\nsim complete\n", counts.json());
        let read = || PhaseCounters::from_stderr(&log).unwrap();
        assert_eq!(read(), counts);
        for bad in [
            String::new(),
            log.repeat(2),
            log.replace(r#""fill_in":19"#, r#""fill_in":20"#),
            log.replace("lu_factorizations", "extra"),
            log.replace(":8,", ":NaN,"),
        ] {
            assert!(PhaseCounters::from_stderr(&bad).is_err(), "{bad}");
        }
        let mut report = fixture();
        report.rows[8].phase_counters = Some(read());
        let (data, _) = report.render(6, &test_provenance()).unwrap();
        let doc = json::parse(&data);
        assert_eq!(doc["schema_version"].number(), 1.);
        assert_eq!(doc["schema"].number(), 1.);
        let c = &doc["cases"].array()[8]["phase_counters"];
        assert_eq!(c["schema_version"].number(), 1.);
        assert_eq!(c["solver_phases"]["lu"]["calls"].number(), 31.);
        assert!(data.contains(r#""newton_iterations":9007199254740993"#));
        assert_eq!(c["fill_in"].number(), 19.);
        assert_eq!(c["lte_rejections"].number(), 3.);
        let mut round = 0;
        let result = Report::measure(0, 2, |r| {
            let mut row = Row::new("SG13G2", "transient");
            let mut c = read();
            c.lte_rejections += round;
            round += 1;
            row.phase_counters = Some(c);
            r.record(row, Ok(()));
            Ok(())
        });
        assert!(result.err().unwrap().to_string().contains("non-repeatable"));
    }

    #[test]
    fn json_and_markdown_agree_and_exclude_predictive_data() {
        let mut report = fixture();
        let (data, md) = report.render(6, &test_provenance()).unwrap();
        let parsed = json::parse(&data);
        assert_eq!(parsed["totals"]["pass"].number(), 67.);
        assert_eq!(parsed["counts"]["DC divider"]["skip"].number(), 1.);
        assert_eq!(parsed["tier_a"]["threads"].at(1), 20.);
        assert_eq!(parsed["cases"].array()[3]["name"].string(), "dcmatch");
        let engines = parsed["three_way"]["engines"].array();
        assert_eq!(
            engines.iter().map(json::Json::string).collect::<Vec<_>>(),
            ["zams", "ngspice-47 KLU", "VACASK 0.3.4"]
        );
        assert_eq!(parsed["cases"].array()[0]["name"].string(), "zams");
        assert!(md.starts_with("# Zams public benchmark"));
        assert!(md.contains("| Zams | pass |"));
        assert!(md.contains("## 3-way comparison of Zams, ngspice-47 KLU and VACASK 0.3.4"));
        assert!(!md.contains("| zams |"));
        assert!(md.contains("67 passed · 0 failed · 1 skipped"));
        assert!(md.contains("| SG13G2 | 30 | 0 | 0 |"));
        assert!(md.contains("| `dcmatch` | 1024 | 1.000000e-2 | 1.020000e-2 | — | pass |"));
        assert!(md.contains("| Deliberate faults | 6/6 detected | 6/6 detected | Pass |"));
        assert!(md.contains(&hash(&data)));
        let (body, seal) = md.split_once("<!-- sha256: ").unwrap();
        assert_eq!(seal, format!("{} -->\n", hash(body)));
        assert!(!md.contains("Tier-B") && !data.contains("Tier-B"));
        report.time("dcmatch", "naive MC", 2, 214);
        assert_eq!(
            json::parse(&report.timings[0].json())["speedup"].number(),
            107.
        );
        let (same_data, timed) = report.render(6, &test_provenance()).unwrap();
        assert_eq!(same_data, data);
        assert!(timed.contains("107.000000× | pass |"));
    }

    #[test]
    fn reports_escape_labels_and_keep_unavailable_metrics_empty() {
        let mut r = Report::default();
        let mut row = Row::new("DC divider", "zams");
        row.metrics.push(("points", 1001.));
        r.record(row, Ok(()));
        let name = "test,\"quoted\"\r\n";
        let mut comparison = Row::new("divider", name);
        comparison.metrics.push(("ngspice_max_error_v", 0.));
        r.three_way(comparison, Ok(()));
        r.time(name, vacask::NAME, 12, 30);
        assert_eq!(r.csv(), concat!(
            "section,group,name,state,input_sha256,points,max_error_v,ngspice_max_error_v,vacask_max_error_v,runs,sigma,mc_sigma,reference,zams_ns,reference_ns,speedup\n",
            "cases,DC divider,zams,pass,,1001,,,,,,,,,,\n",
            "three_way,divider,\"test,\"\"quoted\"\"\r\n\",pass,,,,0,,,,,VACASK 0.3.4,12,30,2.5\n",
        ));
        let escaped = r#""test,\"quoted\"\r\n""#;
        assert!(r.comparisons[0].json().contains(escaped));
        assert!(r.timings[0].json().contains(escaped));
        assert!(Row::new("divider", "a\0b").json().contains(r#"a\u0000b"#));
    }

    #[test]
    fn invalid_rounds_never_publish_partial_or_duplicate_timings() {
        for (warmup, repeats) in [(0, 0), (1, 0), (usize::MAX, 1)] {
            assert!(Report::measure(warmup, repeats, |_| panic!("unexpected run")).is_err());
        }
        for counts in [[2, 0], [0, 2], [1, 0], [0, 1]] {
            let mut pairs = counts.into_iter();
            assert!(
                Report::measure(0, 2, |r| {
                    for _ in 0..pairs.next().unwrap() {
                        r.time("DC divider", corpus::NG, 1, 2);
                    }
                    Ok(())
                })
                .is_err(),
                "{counts:?}"
            );
        }
        for [a, b] in [[0, 1], [1, 0]] {
            assert!(Report::measure(0, 1, |r| {
                r.time("DC divider", corpus::NG, a, b);
                Ok(())
            })
            .is_err());
        }
        for bad in [f64::NAN, f64::INFINITY] {
            assert!(Report::measure(0, 1, |r| {
                let mut row = Row::new("divider", "DC divider");
                row.metrics.push(("vacask_max_error_v", bad));
                r.three_way(row, Ok(()));
                Ok(())
            })
            .is_err());
        }
    }

    #[test]
    fn invalid_timings_fail_before_publication() {
        let out = env::temp_dir().join(format!("zams-invalid-report-{}", std::process::id()));
        for [a, b] in [[0, 0], [1, 0], [0, 1]] {
            let mut r = Report::default();
            r.time("SKY130/bad", corpus::NG, a, b);
            assert!(r.timings.is_empty());
            r.time("SKY130/bad", corpus::NG, 1, 2);
            assert!(r.publish(&out, 6).is_err());
            assert!(!out.exists());
        }
        let warmup = Report::measure(1, 1, |r| {
            r.time("test", corpus::NG, 0, 1);
            r.time("test", corpus::NG, 1, 1);
            Ok(())
        });
        assert!(warmup.err().unwrap().to_string().contains("zero timing"));
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut r = Report::default();
            r.time("SKY130/bad", corpus::NG, 1, 2);
            r.timings[0].speedup = bad;
            assert!(r.render(6, &test_provenance()).is_err());
        }
    }

    #[test]
    fn extreme_positive_timings_still_have_finite_speedups() -> Result<()> {
        let r = Report::measure(0, 2, |r| {
            r.time("SKY130/slow", corpus::NG, u128::MAX, 1);
            r.time("SKY130/fast", corpus::NG, 1, u128::MAX);
            Ok(())
        })?;
        let (_, md) = r.render(6, &test_provenance())?;
        assert!(!md.contains("inf×") && !md.contains("NaN"));
        for t in &r.timings {
            let speedup = json::parse(&t.json())["speedup"].number();
            assert!(speedup.is_finite() && speedup > 0.);
        }
        Ok(())
    }

    #[test]
    fn invalid_metrics_and_overflowing_totals_fail_cleanly() {
        let invalid = |r: &Report| assert!(r.render(6, &test_provenance()).is_err());
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut row = Row::new("SKY130", "bad");
            row.metrics.push(("max_error_v", bad));
            let mut r = Report::default();
            r.record(row, Ok(()));
            invalid(&r);
            assert!(!r.csv().contains(&bad.to_string()));
        }
        for metrics in [
            vec![("points", 1.5)],
            vec![("points", -1.)],
            vec![("points", f64::MAX)],
            vec![("points", 1.), ("points", 2.)],
            vec![("state", 1.)],
            vec![("max_error_v", f64::MAX)],
        ] {
            let mut r = Report::default();
            let mut row = Row::new("SG13G2", "bad");
            row.metrics = metrics;
            r.record(row, Ok(()));
            invalid(&r);
        }
        let mut r = Report::default();
        for name in ["a", "b"] {
            let mut row = Row::new("SKY130", name);
            let half_range = (1usize << (usize::BITS - 1)) as f64;
            row.metrics
                .extend([("points", half_range), ("max_error_v", 0.)]);
            r.record(row, Ok(()));
        }
        invalid(&r);
        let mut r = Report::default();
        r.record(Row::new("unknown", "bad"), Ok(()));
        invalid(&r);
    }

    #[test]
    fn empty_suite_has_zero_totals_and_no_speedups() -> Result<()> {
        let r = Report::measure(1, 2, |_| Ok(()))?;
        let (data, md) = r.render(6, &test_provenance())?;
        let doc = json::parse(&data);
        assert!(matches!(doc["passed"], json::Json::False));
        assert!(doc["cases"].array().is_empty() && r.timings.is_empty());
        for key in ["pass", "fail", "skip"] {
            assert_eq!(doc["totals"][key].number(), 0.);
        }
        assert!(md.contains("**FAIL** · 0 passed · 0 failed · 0 skipped"));
        assert!(!md.contains("minimum") && !md.contains("NaN") && !md.contains("inf×"));
        Ok(())
    }

    #[test]
    fn repeated_rendering_preserves_case_order_and_timing_bytes() -> Result<()> {
        let mut pairs = [[999, 1], [2, 20], [4, 10]].into_iter();
        let report = Report::measure(1, 2, |r| {
            let [a, b] = pairs.next().unwrap();
            for name in ["zeta", "alpha"] {
                let mut row = Row::new("SKY130", name);
                row.metrics
                    .extend([("points", 7.), ("max_error_v", 0.0001)]);
                r.record(row, Ok(()));
                r.time(&format!("SKY130/{name}"), corpus::NG, b, a);
            }
            Ok(())
        })?;
        let render = || {
            let (data, md) = report.render(6, &test_provenance()).unwrap();
            let times = report.timings.iter().map(Timing::json).collect::<Vec<_>>();
            (data, md, times, report.csv())
        };
        let expected = render();
        let (data, md, times, _) = &expected;
        assert_eq!(
            json::parse(data)["cases"].array()[0]["name"].string(),
            "zeta"
        );
        assert!(md.find("| `zeta` |").unwrap() < md.find("| `alpha` |").unwrap());
        assert!(md.contains("minimum 0.200000× on `zeta`"));
        assert_eq!(
            times[0],
            r#"{"schema_version":1,"case":"SKY130/zeta","reference":"ngspice-47 KLU","zams_ns":15,"reference_ns":3,"speedup":0.2,"runs_ns":[[20,2],[10,4]]}"#
        );
        std::thread::scope(|s| {
            let handles = (0..4).map(|_| s.spawn(render)).collect::<Vec<_>>();
            for handle in handles {
                assert_eq!(handle.join().unwrap(), expected);
            }
        });
        Ok(())
    }

    #[test]
    fn deliberate_faults_and_nonconvergence_budget_are_gating() {
        let mut report = fixture();
        assert_eq!(self_check(), 6);
        assert!(report.passed(6));
        assert!(!report.passed(5));
        for row in &mut report.rows[8..11] {
            row.state = State::Nonconverged;
        }
        assert!(report.passed(6));
        report.rows[11].state = State::Nonconverged;
        assert!(!report.passed(6));
        report.rows[11].state = State::Pass;
        report.rows[8].state = State::Fail;
        assert!(!report.passed(6));
        assert!(report
            .render(6, &test_provenance())
            .unwrap()
            .1
            .contains("**FAIL**"));
    }

    #[test]
    fn optional_comparisons_have_separate_counts_and_gate_real_failures() {
        let mut report = fixture();
        let mut row = Row::new("psp103.osdi", "SG13G2/transfer");
        row.input("load psp103.osdi");
        row.metrics.extend([
            ("points", 9.),
            ("ngspice_max_error_v", 1e-6),
            ("vacask_max_error_v", 2e-6),
        ]);
        report.three_way(row, Ok(()));
        let mut skip = Row::new("bsim4_ecl.osdi", "SKY130/bandgap");
        skip.state = State::Skip;
        report.three_way(skip, Ok(()));
        let (json, md) = report.render(6, &test_provenance()).unwrap();
        let data = json::parse(&json);
        assert!(report.passed(6));
        report.vacask_absent = false;
        report.rows[2].state = State::Pass;
        assert!(!report.passed(6), "a present VACASK must never skip ECL");
        report.comparisons[1].state = State::Pass;
        assert!(report.passed(6));
        assert_eq!(data["three_way"]["counts"]["pass"].number(), 1.);
        assert_eq!(data["three_way"]["counts"]["skip"].number(), 1.);
        assert_eq!(data["tier_a"]["total"].number(), 60.);
        assert_eq!(data["tier_a"]["passed"].number(), 60.);
        assert_eq!(data["tier_a"]["samples"].number(), 0.);
        assert!(md.contains("VACASK 0.3.4") && md.contains("SKY130/bandgap"));
        assert!(md.contains(&hash(&json)));
        report.three_way(
            Row::new("psp103.osdi", "SG13G2/buffer"),
            Err("/host/dir/dut.sim aborted".into()),
        );
        assert!(!report.passed(6));
        let (json, md) = report.render(6, &test_provenance()).unwrap();
        assert!(!json.contains("/host/") && !md.contains("/host/"));
        assert_eq!(
            json::parse(&json)["three_way"]["counts"]["fail"].number(),
            1.
        );
    }

    #[test]
    fn warmup_excluded_and_medians_use_independent_columns() -> Result<()> {
        let mut pairs = [[999, 1], [5, 900], [7, 100], [1, 600]].into_iter();
        let report = Report::measure(1, 3, |r| {
            let [a, b] = pairs.next().unwrap();
            let mut row = Row::new("*match", "dcmatch");
            row.metrics
                .extend([("runs", 100.), ("sigma", 1.), ("mc_sigma", 1.)]);
            r.record(row, Ok(()));
            r.time("dcmatch", "naive MC", a, b);
            r.time("SKY130/test", corpus::NG, a, a);
            Ok(())
        })?;
        let t = json::parse(&report.timings[0].json());
        assert_eq!(t["schema_version"].number(), 1.);
        assert_eq!(t["runs_ns"].array().len(), 3);
        assert_eq!(t["runs_ns"].array()[0].at(0), 5.);
        assert_eq!(t["runs_ns"].array()[1].at(1), 100.);
        assert_eq!(t["zams_ns"].number(), 5.);
        assert_eq!(t["reference_ns"].number(), 600.);
        assert_eq!(t["speedup"].number(), 120.);
        let (data, md) = report.render(6, &test_provenance()).unwrap();
        assert_eq!(json::parse(&data)["mismatch"]["repeats"].number(), 3.);
        for text in [
            "## Promotion gates",
            "### SKY130 cases below 1.20×",
            "| Run 1 | Run 2 | Run 3 | Median Zams",
            "120.000000× | pass |",
            "--warmup 1 --repeats 3",
            "reltol=1e-6",
            "abstol=1e-12",
            "reltol=5e-5",
        ] {
            assert!(md.contains(text), "{text}");
        }
        Ok(())
    }

    #[test]
    fn even_medians_and_repeat_failures() -> Result<()> {
        let mut r = Report::default();
        r.time("test", corpus::NG, 1, 4);
        r.time("test", corpus::NG, 2, 5);
        assert_eq!(r.timings[0].speedup, 3.);
        let mut index = 0;
        assert!(Report::measure(1, 1, |r| {
            index += 1;
            r.record(Row::new("SKY130", &index.to_string()), Ok(()));
            Ok(())
        })
        .is_err());
        Ok(())
    }

    #[test]
    fn changing_any_published_file_breaks_the_seal() -> Result<()> {
        let dir = env::temp_dir().join(format!("zams-seal-test-{}", std::process::id()));
        fs::create_dir(&dir)?;
        for file in ["status.md", "status.json", "timings.json"] {
            fixture().publish(&dir, 6)?;
            verify(&dir)?;
            fs::write(dir.join(file), "changed")?;
            assert!(verify(&dir).is_err());
        }
        fixture().publish(&dir, 6)?;
        fs::write(dir.join("status.md"), "missing seal")?;
        fs::write(dir.join("status.sha256"), seal(&dir)?)?;
        assert!(verify(&dir).is_err());
        fs::remove_dir_all(dir)?;
        Ok(())
    }
}
