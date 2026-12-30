//! Rare-event yield of a single parameterized SPICE operating point or transient.
use crate::{
    analysis::worker_count,
    cards::{self, Cards, Include, IncludeTarget},
    deck::voltage_terminals,
    expr::measurement_scalar,
    front, integer, json_number, limits, outcome, parse_flags_with, quoted, sample_number, Exit,
    Result,
};
use std::{io::Write, path::Path};
use zams_solve::six_sigma_e2e::{
    Objective, SixSigmaConfig, SixSigmaDesignAnalyzer, SixSigmaReport, Spec, Variation,
};
use zams_solve::SpiceLine;

const HELP: &str = "Usage: zams yield FILE.sp --node NODE --vary NAME=SD [OPTIONS]
       zams six-sigma --netlist FILE.sp --node NODE --vary NAME=SD [OPTIONS]
Estimate the probability that a node voltage reaches or crosses a limit.
  --node NODE         Voltage to ground.
  --probe 'v(NODE)'   Alternative to --node. Explicit ground 'v(NODE,0)' is valid.
  --analysis dc|tran  Operating point (default) or final voltage of the deck's .tran.
  --lower V           Fail at or below V. Specify at least one limit.
  --upper V           Fail at or above V. With both limits, sample both tails.
  --vary NAME=SD      Independent Gaussian offset in the .param's units.
  --lognormal NAME=SD Multiply a positive .param by exp(SD * u), u standard normal.
                      Repeat either option. MPP coordinates follow argument order.
  --target-sigma N    Require estimated sigma_equiv >= N (positive, default 6).
  --samples N         Fixed importance sample count (16 to 1000000, default 4096).
  --seed N            Unsigned sampling seed (default 63).
  --threads auto|N    Parallel searches and draws (1 through 256, default 1).
                      Each SPICE solve uses one worker.
  --json              Report both 95% intervals and the check in zams.result/2.

Bind top-level .param names directly to R, C, DC sources, MOS1 W/L/VTO/KP/LAMBDA
or diode IS. Use a single deck point with a strictly passing nominal voltage.
.include and .lib model files may use constant guards. Specify all random
variation on the command line.

FORM and Breitung SORM describe the closest failure mode. The check uses the
importance-sampled probability of failure across all limits. Neither confidence
interval changes the target check.

The empirical 95% CI uses the normal approximation p_fail +/- 1.96 * standard_error,
clipped to [0, 1]. The standard error is p_fail times the coefficient of variation
(cov). JSON reports these limits as empirical_ci_low and empirical_ci_high.
The conservative 95% Chernoff bound (ci_low and ci_high) can be much wider
for rare failures.

A missed target exits 1. A failed solve or insufficient sampling support
withholds the estimate and exits nonzero.

Try zams yield inv.sp --node out --vary vt=12m --lower 0.8 --target-sigma 5 --json";

struct Plan {
    node: String,
    analysis: &'static str,
    spec: Spec,
    variations: Vec<(String, Variation)>,
    target: f64,
    config: SixSigmaConfig,
}

fn scalar(flag: &str, value: &str) -> Result<f64> {
    measurement_scalar(value)
        .map_err(|_| format!("{flag} requires a finite SPICE number, got {value:?}").into())
}

fn variation(flag: &str, value: &str) -> Result<(String, Variation)> {
    let (name, scale) = value
        .split_once('=')
        .filter(|(name, _)| !name.trim().is_empty())
        .ok_or_else(|| format!("{flag} requires NAME=SD"))?;
    let sd = scalar(flag, scale)?;
    if sd <= 0. {
        return Err(format!("{flag} requires a positive standard deviation").into());
    }
    let draw = if flag == "--vary" {
        Variation::Normal(sd)
    } else {
        Variation::LogNormal(sd)
    };
    Ok((name.to_ascii_lowercase(), draw))
}

pub fn run(args: impl IntoIterator<Item = String>) -> Result<()> {
    // Each SPICE solve is serial. Workers partition independent starts and draws.
    if outcome::json() {
        outcome::report().threads = Some(1);
    }
    let mut draws = Vec::new();
    let Some(flags) = parse_flags_with(
        args,
        &[
            "--netlist",
            "--node",
            "--probe",
            "--analysis",
            "--lower",
            "--upper",
            "--vary",
            "--lognormal",
            "--target-sigma",
            "--samples",
            "--seed",
            "--threads",
        ],
        |flag, value| {
            if matches!(flag, "--vary" | "--lognormal") {
                draws.push(variation(flag, value));
                true
            } else {
                false
            }
        },
    )?
    else {
        writeln!(outcome::stdout(), "{HELP}")?;
        return Ok(());
    };
    let get = |flag: &str| flags.get(flag).map(String::as_str);
    let path = Path::new(get("--netlist").ok_or("zams yield requires a SPICE deck")?);
    let label = match (get("--node"), get("--probe")) {
        (Some(label), None) | (None, Some(label)) => label,
        _ => return Err("specify one --node NODE or --probe 'v(NODE)'".into()),
    };
    let (node, reference) = voltage_terminals(label)?;
    if reference.is_some_and(|name| !front::is_spice_ground(name)) {
        return Err("yield requires a single node voltage to ground".into());
    }
    let analysis = match get("--analysis") {
        None | Some("dc") => "dc",
        Some("tran") => "tran",
        _ => return Err("--analysis must be dc or tran".into()),
    };
    let bound = |flag| get(flag).map(|s| scalar(flag, s)).transpose();
    let spec = match (bound("--lower")?, bound("--upper")?) {
        (Some(lo), None) => Spec::Lower(lo),
        (None, Some(hi)) => Spec::Upper(hi),
        (Some(lower), Some(upper)) if lower < upper => Spec::Window { lower, upper },
        (Some(_), Some(_)) => return Err("--lower must be less than --upper".into()),
        _ => return Err("yield requires --lower V, --upper V or both".into()),
    };
    if draws.is_empty() {
        return Err(
            "yield requires a .param variation, use --vary NAME=SD or --lognormal NAME=SD".into(),
        );
    }
    let variations = draws.into_iter().collect::<Result<Vec<_>>>()?;
    let mut names = std::collections::BTreeSet::new();
    for (name, _) in &variations {
        if !names.insert(name) {
            return Err(format!("duplicate variation for {name}").into());
        }
    }
    let target = sample_number("--target-sigma", get("--target-sigma").unwrap_or("6"))?;
    if target <= 0. {
        return Err("--target-sigma must be positive".into());
    }
    let mut config = SixSigmaConfig::default();
    if let Some(value) = get("--samples") {
        config.samples = integer(value)
            .ok()
            .filter(|&n| n >= 16)
            .ok_or("--samples requires an integer of at least 16")?;
        limits::points("--samples", config.samples)?;
    }
    if let Some(value) = get("--seed") {
        config.seed = integer(value).map_err(|_| "--seed requires an unsigned integer")?;
    }
    if let Some(value) = get("--threads") {
        config.search.workers = worker_count("--threads", value)?;
    }
    Plan {
        node: node.to_ascii_lowercase(),
        analysis,
        spec,
        variations,
        target,
        config,
    }
    .execute(path)
}

// The reader expands top-level files eagerly but defers includes inside guards
// and subcircuits. Resolve those before checking for draws. Full elaboration
// would replace the symbolic .param bindings needed by the analyzer.
fn resolve_includes(
    cards: &mut Cards,
    lines: Vec<SpiceLine>,
    active: &mut Vec<IncludeTarget>,
) -> Result<()> {
    let mut conditions = front::MixedConditions::default();
    for line in lines {
        let (cmd, args) = cards::split(&line.text);
        match conditions.select(&cards::lowercase(cmd), args)? {
            front::MixedCard::Skip => continue,
            front::MixedCard::StartGuard => {
                return Err(front::located(&line, "yield requires constant .if conditions").into());
            }
            front::MixedCard::Keep => {}
        }
        if !cards::is_include(cmd) {
            cards.lines.push(line);
            continue;
        }
        let origin = line.source.as_ref().ok_or("missing include origin")?;
        let include = Include::search(&line.text, origin, &cards.preloaded.sourcepath)?;
        if let Some(message) = cards::include_cycle(active, &include.target) {
            return Err(front::located(&line, message).into());
        }
        if active.len() >= 128 {
            return Err(front::located(&line, "include depth exceeds 128").into());
        }
        let selected = Cards::included(&include, &mut cards.preloaded, &mut cards.replay)?;
        cards.control.present |= selected.control.present;
        active.push(include.target);
        resolve_includes(cards, selected.lines, active)?;
        active.pop();
    }
    conditions.finish()
}

fn load_netlist(path: &Path, analysis: &str) -> Result<String> {
    let mut cards = Cards::load_for_analysis(path, false, Some(analysis), false, None)?;
    if cards.has_deferred_cards() {
        cards.materialize_runs();
        let lines = std::mem::take(&mut cards.lines);
        resolve_includes(&mut cards, lines, &mut Vec::new())?;
    }
    if cards.rows.is_some() || cards.control.present {
        return Err("yield requires a single SPICE point without .control blocks".into());
    }
    // The shared draw check covers Gaussian and uniform calls, including
    // cached model bins. Also exclude the mc() spelling used by other decks.
    if cards.has_spice_draws()
        || cards.lines.iter().any(|line| {
            front::function_sites(cards::split(&line.text).1)
                .any(|(name, _)| name.eq_ignore_ascii_case("mc"))
        })
    {
        return Err("specify all random variations on the yield command line".into());
    }
    cards.prepare_spice_study()?;
    let mut netlist = String::new();
    for line in &cards.lines {
        netlist.push_str(&line.text);
        netlist.push('\n');
    }
    Ok(netlist)
}

impl Plan {
    fn execute(&self, path: &Path) -> Result<()> {
        outcome::phase(Exit::Input);
        let netlist = load_netlist(path, self.analysis)?;
        let objective = if self.analysis == "dc" {
            Objective::Dc(&self.node)
        } else {
            Objective::Terminal(&self.node)
        };
        let variations: Vec<_> = self
            .variations
            .iter()
            .map(|(name, v)| (name.as_str(), *v))
            .collect();
        let design: Vec<_> = variations.iter().map(|&(name, _)| name).collect();
        let analyzer =
            SixSigmaDesignAnalyzer::new(&netlist, &variations, &design, objective, self.spec)?;
        let nominal = analyzer.nominal_design();
        outcome::phase(Exit::Exec);
        let report = analyzer.analyze(nominal, &self.config)?;
        outcome::phase(Exit::Output);
        self.report(nominal, &report)
    }

    fn report(&self, nominal: &[f64], report: &SixSigmaReport) -> Result<()> {
        let mpp = &report.mpp;
        let sample = report.importance;
        let cov = report.standard_error / sample.p_union;
        let half_width = 1.96 * report.standard_error;
        let empirical_ci_low = (sample.p_union - half_width).max(0.);
        let empirical_ci_high = (sample.p_union + half_width).min(1.);
        let sigma = sample.beta_union;
        outcome::limit("sigma_equiv", "yield", Some(sigma), self.target, true);
        if outcome::json() {
            let (lower, upper) = match self.spec {
                Spec::Lower(v) => (Some(v), None),
                Spec::Upper(v) => (None, Some(v)),
                Spec::Window { lower, upper } => (Some(lower), Some(upper)),
            };
            let axes = self
                .variations
                .iter()
                .zip(nominal)
                .map(|((name, draw), p)| {
                    let (kind, sd) = match draw {
                        Variation::Normal(s) => ("normal", s),
                        Variation::LogNormal(s) => ("lognormal", s),
                    };
                    format!(
                        r#"{{"name":{},"nominal":{p},"distribution":"{kind}","sigma":{sd}}}"#,
                        quoted(name)
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            outcome::field("variations", format!("[{axes}]"));
            outcome::field("analysis", quoted(self.analysis));
            outcome::field("node", quoted(&self.node));
            outcome::field("lower", json_number(lower));
            outcome::field("upper", json_number(upper));
            let coordinates = mpp
                .u_star
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",");
            outcome::field("mpp", format!("[{coordinates}]"));
            outcome::field("p_sorm", json_number(mpp.pf_sorm_breitung));
            outcome::field("ci_method", quoted("chernoff"));
            outcome::field("empirical_ci_method", quoted("normal_approximation"));
            for (name, value) in [
                ("nominal_value", report.nominal_value),
                ("beta_form", mpp.beta),
                ("p_form", mpp.pf_form),
                ("p_fail", sample.p_union),
                ("sigma_equiv", sigma),
                ("ci_low", sample.ci_low),
                ("ci_high", sample.ci_high),
                ("empirical_ci_low", empirical_ci_low),
                ("empirical_ci_high", empirical_ci_high),
                ("confidence_level", 0.95),
                ("standard_error", report.standard_error),
                ("cov", cov),
                ("ess", sample.ess),
                ("failure_ess", sample.failure_ess),
                ("target_sigma", self.target),
            ] {
                outcome::field(name, value.to_string());
            }
            outcome::field("seed", self.config.seed.to_string());
            outcome::field("samples", self.config.samples.to_string());
            outcome::field("sample_failures", sample.failures.to_string());
            outcome::field("spice_evaluations", report.spice_evaluations.to_string());
        } else {
            let mut out = outcome::stdout();
            let status = outcome::report().exit.status(true);
            writeln!(
                out,
                "{status}  sigma_equiv={sigma:.8}  target_sigma={}",
                self.target
            )?;
            writeln!(
                out,
                "{} V({}) nominal={} V",
                self.analysis, self.node, report.nominal_value
            )?;
            write!(out, "MPP (sigma)")?;
            for ((name, _), u) in self.variations.iter().zip(&mpp.u_star) {
                write!(out, "  {name}={u:.8}")?;
            }
            writeln!(out)?;
            let sorm = mpp
                .pf_sorm_breitung
                .map_or_else(|| "unavailable".into(), |p| format!("{p:.8e}"));
            writeln!(
                out,
                "beta_form={:.8}  p_form={:.8e}  p_sorm={sorm}",
                mpp.beta, mpp.pf_form
            )?;
            writeln!(
                out,
                "p_fail={:.8e}  standard_error={:.8e}  CoV={cov:.4}",
                sample.p_union, report.standard_error
            )?;
            writeln!(
                out,
                "empirical 95% CI (normal approximation)=[{empirical_ci_low:.8e}, {empirical_ci_high:.8e}]"
            )?;
            writeln!(
                out,
                "conservative 95% CI (Chernoff)=[{:.8e}, {:.8e}]",
                sample.ci_low, sample.ci_high
            )?;
            writeln!(
                out,
                "SPICE evaluations={}  samples={}  seed={}",
                report.spice_evaluations, self.config.samples, self.config.seed
            )?;
        }
        Ok(())
    }
}
