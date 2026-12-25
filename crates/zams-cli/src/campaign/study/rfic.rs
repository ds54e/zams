//! Deterministic two-port studies. Each named corner owns its bias and HB state.
use super::*;
use crate::{
    analysis::{large_signal, mc, sp, Table},
    deck::LoadedDeck,
    outcome::{self, Check, Exit},
};
use zams_solve::Complex64 as Z;

const HELP: &str = r#"Usage: zams study rfic PLAN.json [--threads N] [--osdi FILE] [--json] [-o FILE.json]
Run a zams.rfic/1 plan on DC-biased two-port decks, including SG13G2 HBT and CMOS.
For example
{"schema":"zams.rfic/1","corners":[{"name":"tt","temp_c":27,"set":{"vdd":1.2}}],
 "tests":[{"name":"rx","kind":"lna","netlist":"lna.sp","frequencies_hz":["1g","2g"],
           "limits":{"min_gain_db":8,"max_nf_db":4,"min_stable":1}},
          {"name":"tx","kind":"linearity","netlist":"pa.sp","f1_hz":"1g",
           "p1db":true,"f2_hz":"1.01g","start_dbm":-50,"stop_dbm":0,"step_db":2},
          {"name":"tuner","kind":"pa","netlist":"pa.sp","f1_hz":"1g",
           "supply":"Vdd","pin_dbm":-10,"loads_ohm":[[50,0],[35,10]],
           "limits":{"min_pae_pct":10,"min_efficiency_pct":15}}]}
Try crates/zams-cli/tests/rfic/native.json offline. For sg13g2.json, place the
trusted SG13G2 bundle at bundle/ beside the plan. Plan paths are relative to PLAN.
Each corner needs a name. Optional include (SPICE corner file), temp_c and set
(parameter overrides) apply to all its tests. Omit corners for nominal deck bias.
Use trusted libraries only. Supply osdi as a list of paths in PLAN or repeat --osdi.
P1 drives P2. rs_ohm and rl_ohm default to deck references. HB defaults to 9 harmonics.
LNA reports matched gain and NF (290 K), k, b1f, delta_mag, mu, mu_prime and stable
(K > 1 and B1f > 0, or both reflection magnitudes below one for unilateral devices).
Linearity measures P1dB and per-tone PAC IP3 (F1 side). Set p1db and/or f2_hz.
Use engine "hb" (default, harmonics 1..31) or "shooting" (samples 20..65536,
default 64, verified again at double density). PA always uses HB.
Default sweep -50..20 dBm by 3. Grade input_p1db_dbm, output_p1db_dbm, iip3_dbm,
oip3_dbm or gain_db. PA uses the available input power and an open tuner at DC.
Provide a DC return path and the collector/drain voltage supply. Use loads_ohm or
gamma as [real,imag] pairs with R > 0 or |Gamma| < 1 (default matched). loads_ohm
uses a series RLC load with XL=R+max(X,0) and |XC|=R+max(-X,0) at F1. gamma uses
the rf harmonic tuner with optional harmonic_loads. If a complex tuner cannot
establish Floquet stability, use a physical impedance sweep with loads_ohm.
pae_pct uses accepted input and net DC, pae_available_pct uses available input,
efficiency_pct uses fundamental output divided by the named supply's DC power.
Use min_ or max_ before a metric to check an inclusive limit at every row and corner.
For example, require min_stable=1 to grade unconditional small-signal stability.
Use --json for a preview (20 rows per table) or -o FILE.json for complete tables.
--threads distributes corner/test pairs. Each solve uses one worker.
Exit 1 on failed limits, 3 on bad input and 5 for unresolved measurements."#;

#[path = "rfic/measure.rs"]
mod measure;
#[path = "rfic/plan.rs"]
mod plan;
use measure::Measurement;
use plan::{Bias, Loads, Mode};

fn unit(metric: &str) -> &'static str {
    match metric {
        s if s.ends_with("_dbm") => "dBm",
        s if s.ends_with("_db") => "dB",
        s if s.ends_with("_w") => "W",
        s if s.ends_with("_pct") => "%",
        _ => "1",
    }
}

fn unresolved(metric: &str) -> &'static str {
    match metric {
        "input_p1db_dbm" | "output_p1db_dbm" => "power sweep did not bracket 1 dB compression",
        "iip3_dbm" | "oip3_dbm" => "no resolved small-signal cubic IM3 region in power sweep",
        "pae_pct" | "pae_available_pct" => "unresolved or nonpositive net DC power",
        "efficiency_pct" => "unresolved or nonpositive collector/drain supply power",
        _ => "undefined RFIC measurement",
    }
}

impl Mode {
    fn settings(&self) -> String {
        match self {
            Self::Lna(_) => String::new(),
            Self::Linearity {
                harmonics,
                samples,
                sweep: [lo, hi, step],
                ..
            } => {
                let engine = match harmonics {
                    Some(k) => format!(r#""engine":"hb","harmonics":{k}"#),
                    None => format!(r#""engine":"shooting","samples":{samples}"#),
                };
                format!(r#",{engine},"start_dbm":{lo},"stop_dbm":{hi},"step_db":{step}"#)
            }
            Self::Pa {
                harmonics,
                supply,
                loads,
                harmonic_loads,
                ..
            } => {
                let tuner = match loads {
                    Loads::Ohms(_) => "series_rlc",
                    Loads::Gamma(_) => "harmonic",
                };
                let extra = harmonic_loads.as_deref().map_or_else(String::new, |h| {
                    format!(r#","harmonic_loads":{}"#, quoted(h))
                });
                format!(
                    r#","engine":"hb","harmonics":{harmonics},"supply":{},"tuner":"{tuner}"{extra}"#,
                    quoted(supply)
                )
            }
        }
    }
}

impl Measurement {
    // Keep the first worst row on ties. A proven violation takes precedence
    // over an undefined value, which in turn precludes a passing verdict.
    fn grade(&self, bench: &plan::Bench, bias: &Bias, run_index: usize) -> Vec<Check> {
        let mut checks = vec![];
        for (i, metric) in bench.mode.columns().into_iter().enumerate() {
            let missing = self.rows.iter().position(|row| !row[i].is_finite());
            let mut bounded = false;
            for min in [true, false] {
                let key = format!("{}_{metric}", if min { "min" } else { "max" });
                let Some(&limit) = bench.limits.get(&key) else {
                    continue;
                };
                bounded = true;
                let margin = |x: f64| if min { x - limit } else { limit - x };
                let worst = self
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|(_, row)| row[i].is_finite())
                    .min_by(|(_, a), (_, b)| margin(a[i]).total_cmp(&margin(b[i])));
                let failed = worst.is_some_and(|(_, row)| margin(row[i]) < 0.);
                let exit = if failed {
                    Exit::Fail
                } else if missing.is_some() {
                    Exit::Inconclusive
                } else {
                    Exit::Ok
                };
                let mut check =
                    Check::new(format!("{}.{}.{key}", bias.name, bench.name), "rfic", exit);
                check.run_index = Some(run_index);
                check.unit = Some(unit(metric));
                if min {
                    check.min = Some(limit)
                } else {
                    check.max = Some(limit)
                }
                if let Some(row) = missing.filter(|_| !failed) {
                    check.point = Some(row);
                    check.reason = Some(unresolved(metric).into());
                    check.object = Some(self.location(row, &bench.mode));
                } else if let Some((index, row)) = worst {
                    check.point = Some(index);
                    check.value = Some(row[i]);
                    check.margin = Some(margin(row[i]));
                    check.object = Some(self.location(index, &bench.mode));
                }
                checks.push(check);
            }
            // Infinite K and mu can be meaningful limits for an ideal two-port.
            // Only require those auxiliary factors when the plan grades them.
            if let Some(row) =
                missing.filter(|_| !bounded && !matches!(metric, "k" | "mu" | "mu_prime"))
            {
                let mut check = Check::new(
                    format!("{}.{}.{metric}", bias.name, bench.name),
                    "rfic",
                    Exit::Inconclusive,
                );
                check.run_index = Some(run_index);
                check.point = Some(row);
                check.unit = Some(unit(metric));
                check.object = Some(self.location(row, &bench.mode));
                check.reason = Some(unresolved(metric).into());
                checks.push(check);
            }
        }
        checks
    }

    fn location(&self, index: usize, mode: &Mode) -> String {
        let row = &self.rows[index];
        let mut text = format!("row {index} at {} Hz", row[0]);
        if matches!(mode, Mode::Pa { .. }) {
            text.push_str(&format!(", Gamma=({},{})", row[2], row[3]));
        }
        text
    }

    fn publish(&self, bench: &plan::Bench, bias: &Bias, index: usize) -> Result<()> {
        let json = outcome::json();
        let mut table = Table::batch(json);
        table.columns(bench.mode.columns().into_iter().map(String::from))?;
        for row in &self.rows {
            table.numeric_row(row.iter().map(|&x| x.is_finite().then_some(x)));
        }
        let (columns, rows) = table.result();
        let (test, corner, mode) = (&bench.name, &bias.name, bench.mode.kind());
        if json {
            let set = bias
                .set
                .iter()
                .map(|(k, v)| format!("{}:{v}", quoted(k)))
                .collect::<Vec<_>>()
                .join(",");
            let cols = columns
                .iter()
                .map(|s| quoted(s))
                .collect::<Vec<_>>()
                .join(",");
            let settings = bench.mode.settings();
            let sep = if index == 0 { "" } else { "," };
            write!(
                outcome::stdout(),
                r#"{sep}{{"analysis":"{mode}","coordinates":{{"test":{},"corner":{},"temp_c":{},"set":{{{set}}},"rs_ohm":{},"rl_ohm":{}{settings}}},"columns":[{cols}],"rows":[{rows}]}}"#,
                quoted(test),
                quoted(corner),
                self.temp,
                self.rs,
                self.rl
            )?;
        } else {
            writeln!(
                outcome::stdout(),
                "{corner} {test} ({mode}, {} C)\n{}\n{rows}",
                self.temp,
                columns.join(",")
            )?;
        }
        for check in self.grade(bench, bias, index) {
            if !json {
                writeln!(
                    outcome::stdout(),
                    "{} {} {} {} {} {}",
                    check.exit.status(true),
                    check.name,
                    crate::json_number(check.value),
                    check.unit.unwrap_or(""),
                    check.object.as_deref().unwrap_or(""),
                    check.reason.as_deref().unwrap_or("")
                )?;
            }
            outcome::check(check);
        }
        Ok(())
    }
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    // The thread budget divides independent runs. As in MC, provenance
    // describes solver workers per run, including on input failures.
    outcome::report().threads = Some(1);
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(outcome::stdout(), "{HELP}")?;
        return Ok(ExitCode::SUCCESS);
    }
    let [input, rest @ ..] = args else {
        return Err(HELP.into());
    };
    if input.starts_with('-') {
        return Err(HELP.into());
    }
    let mut flags =
        crate::parse_flags(rest.iter().cloned(), &["--threads", "--osdi"])?.ok_or(HELP)?;
    let workers = crate::analysis::threads(&flags)?;
    flags.insert("--threads".into(), "1".into());
    flags.insert("--campaign".into(), String::new());
    outcome::phase(Exit::Input);
    let input = Path::new(input);
    let base = input.parent().unwrap_or(Path::new("."));
    let text = crate::source_text::read_input_text(input, crate::source_text::MAX_CONFIG_BYTES)?;
    let plan = plan::parse(&text)?;
    for lib in &plan.osdi {
        crate::collect_override(&mut flags, "--osdi".into(), &path(base, lib)?)?;
    }
    if let Some(paths) = flags.get("--osdi") {
        for lib in crate::osdi_paths(paths) {
            if !Path::new(lib).is_file() {
                return Err(Exit::Inconclusive
                    .error(format!("MODEL_UNAVAILABLE: missing OSDI library {lib}")));
            }
        }
    }

    let tests = plan.tests.len();
    let corners = plan.corners.len();
    let job = |i: usize| (&plan.tests[i % tests], &plan.corners[i / tests]);
    let batches = mc::trial_batches((tests * corners) as u64, workers, |range| {
        Ok(range
            .map(|i| {
                let (test, corner) = job(i as usize);
                test.solve(base, corner, &flags).map_err(|e| {
                    (
                        outcome::classify(e.as_ref()),
                        format!("RFIC {} / {}: {e}", corner.name, test.name),
                    )
                })
            })
            .collect::<Vec<_>>())
    })?;
    // Stage every solve before publishing. Report the first bad input in
    // manifest order irrespective of worker completion order.
    let results = batches
        .into_iter()
        .flatten()
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|(exit, message)| exit.error(message))?;
    if outcome::json() {
        write!(
            outcome::stdout(),
            r#"{{"rfic":{{"tests":{tests},"corners":{corners}}},"runs":["#
        )?;
    }
    for (i, measurement) in results.iter().enumerate() {
        let (test, corner) = job(i);
        measurement.publish(test, corner, i)?;
    }
    if outcome::json() {
        writeln!(outcome::stdout(), "]}}")?;
    }
    Ok(ExitCode::SUCCESS)
}
