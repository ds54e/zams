use super::*;
use std::fmt::Write as _;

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

pub struct Row {
    pub group: String,
    pub name: String,
    pub state: State,
    input: String,
    pub metrics: Vec<(&'static str, f64)>,
}

impl Row {
    pub fn new(group: &str, name: &str) -> Self {
        Self {
            group: group.into(),
            name: name.into(),
            state: State::Pass,
            input: String::new(),
            metrics: vec![],
        }
    }

    pub fn input(&mut self, deck: &str) {
        self.input = hash(deck);
    }

    fn json(&self) -> String {
        let state = match self.state {
            State::Pass => "pass",
            State::Fail => "fail",
            State::Skip => "skip",
            State::Nonconverged => "nonconverged",
        };
        // Labels are from the compiled inventory. No process diagnostics or host paths.
        let mut s = format!(
            r#"{{"group":{:?},"name":{:?},"state":"{state}","input_sha256":"{}""#,
            self.group, self.name, self.input
        );
        for (name, value) in &self.metrics {
            write!(s, ",\"{name}\":{value}").unwrap();
        }
        s.push('}');
        s
    }
}

#[derive(Default)]
pub struct Report {
    rows: Vec<Row>,
    timings: Vec<String>,
}

const GROUPS: [&str; 4] = ["DC divider", "*match", "SG13G2", "SKY130"];
const FAULTS: usize = 6;

pub fn self_check() -> usize {
    let grid = [0., 1.];
    let clean = [vec![0., 0.], vec![1., 0.5]];
    let ok = |rows: &[Vec<f64>]| corpus::compare(rows, &clean, &grid).is_ok();
    if !ok(&clean) || !mismatch::passes(1., 1., 10, 1000) {
        return 0;
    }
    let reject = |x, y| !ok(&[clean[0].clone(), vec![x, y]]);
    [
        reject(1., 0.503),
        reject(1., f64::NAN),
        reject(0.9, 0.5),
        !ok(&clean[..1]),
        !mismatch::passes(1., 1., 10, 999),
        !mismatch::passes(1., 1.1, 10, 1000),
    ]
    .into_iter()
    .filter(|b| *b)
    .count()
}

impl Report {
    pub fn record(&mut self, mut row: Row, result: Result<()>) {
        if let Err(e) = result {
            row.state = State::Fail;
            eprintln!("{} {}: {e}", row.group, row.name);
        }
        self.rows.push(row);
    }
    pub fn time(&mut self, name: &str, reference: &str, ns: u128, other: u128) {
        let ratio = other as f64 / ns as f64;
        self.timings.push(format!(r#"{{"case":{name:?},"reference":{reference:?},"zams_ns":{ns},"reference_ns":{other},"speedup":{ratio}}}"#));
    }
    fn counts(&self, group: &str) -> [usize; 3] {
        let mut n = [0; 3];
        for row in self.rows.iter().filter(|r| r.group == group) {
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
            && self.rows.iter().all(|r| match r.state {
                State::Skip => r.name == "VACASK",
                State::Fail => false,
                State::Nonconverged => matches!(r.group.as_str(), "SG13G2" | "SKY130"),
                State::Pass => true,
            })
            && foundry >= 57
            && self.counts("*match")[0] == 5
            && self.counts("DC divider")[0] >= 2
    }
    fn render(&self, faults: usize) -> (String, String) {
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
        let mut points = 0;
        let mut compared = 0;
        let mut worst = 0f64;
        for row in &self.rows {
            let name = &row.name;
            let state = match row.state {
                State::Pass => "pass",
                State::Skip => "skipped (unavailable)",
                State::Nonconverged => "nonconverged",
                State::Fail => "fail",
            };
            if matches!(row.state, State::Fail | State::Nonconverged) {
                writeln!(failures, "\n`{} / {name}` — {state}", row.group).unwrap();
            }
            let metric = |key| row.metrics.iter().find(|(k, _)| *k == key).map(|(_, v)| *v);
            match row.group.as_str() {
                "DC divider" => writeln!(engines, "| {name} | {state} |").unwrap(),
                "*match" => {
                    if let (Some(n), Some(a), Some(b)) =
                        (metric("runs"), metric("sigma"), metric("mc_sigma"))
                    {
                        writeln!(
                            projections,
                            "| `{name}` | {n} | {a:.6e} | {b:.6e} | {state} |"
                        )
                        .unwrap();
                    } else {
                        writeln!(projections, "| `{name}` | — | — | — | {state} |").unwrap();
                    }
                }
                "SG13G2" | "SKY130" => {
                    if let (Some(n), Some(err)) = (metric("points"), metric("max_error_v")) {
                        points += n as usize;
                        compared += 1;
                        worst = worst.max(err);
                    }
                }
                _ => unreachable!(),
            }
        }
        let ok = self.passed(faults);
        let seed = mismatch::SEED;
        let cases = self
            .rows
            .iter()
            .map(Row::json)
            .collect::<Vec<_>>()
            .join(",\n    ");
        let counts = counts.join(",\n    ");
        let json = format!(
            r#"{{
  "schema":1,
  "passed":{ok},
  "totals":{{"pass":{total_pass},"fail":{total_fail},"skip":{total_skip}}},
  "detected_deliberate_faults":{faults},
  "mismatch":{{"seed":{seed},"min_speedup":100,"sigma_rtol":0.05,"repeats":3}},
  "tier_a":{{"passed":{passed},"total":60,"min_converged":57,"threads":[1,20],"voltage_passed":{compared},"samples":{points},"atol_v":0.002}},
  "counts":{{
    {counts}
  }},
  "cases":[
    {cases}
  ]
}}
"#
        );
        let peak = if compared > 0 {
            format!(" Peak absolute error was {worst:.6e} V.")
        } else {
            String::new()
        };
        let mut md = format!(
            include_str!("status.md.in"),
            verdict = if ok { "PASS" } else { "FAIL" },
            total_pass = total_pass,
            total_fail = total_fail,
            total_skip = total_skip,
            faults = faults,
            FAULTS = FAULTS,
            engines = engines,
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
        (json, md)
    }

    pub fn publish(&self, out: &Path, faults: usize) -> Result<(String, String)> {
        let (json, md) = self.render(faults);
        let times = format!("[\n  {}\n]\n", self.timings.join(",\n  "));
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

    fn fixture() -> Report {
        let mut report = Report::default();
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
    fn json_and_markdown_agree_and_exclude_predictive_data() {
        let mut report = fixture();
        let (data, md) = report.render(6);
        let parsed = json::parse(&data);
        assert_eq!(parsed["totals"]["pass"].number(), 67.);
        assert_eq!(parsed["counts"]["DC divider"]["skip"].number(), 1.);
        assert_eq!(parsed["tier_a"]["threads"].at(1), 20.);
        assert_eq!(parsed["cases"].array()[3]["name"].string(), "dcmatch");
        assert!(md.contains("67 passed · 0 failed · 1 skipped"));
        assert!(md.contains("| SG13G2 | 30 | 0 | 0 |"));
        assert!(md.contains("| `dcmatch` | 1024 | 1.000000e-2 | 1.020000e-2 | pass |"));
        assert!(md.contains("detected deliberate faults: 6"));
        assert!(md.contains(&hash(&data)));
        let (body, seal) = md.split_once("<!-- sha256: ").unwrap();
        assert_eq!(seal, format!("{} -->\n", hash(body)));
        assert!(!md.contains("Tier-B") && !data.contains("Tier-B"));
        report.time("dcmatch", "naive MC", 2, 214);
        assert_eq!(json::parse(&report.timings[0])["speedup"].number(), 107.);
        assert_eq!(report.render(6), (data, md));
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
        assert!(report.render(6).1.contains("**FAIL**"));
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
