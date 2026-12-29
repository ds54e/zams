//! Report the transient cycles actually resolved by the envelope follower.
use crate::{analysis::Table, deck::Probe, outcome, periodic, Exit, Result};
use std::{collections::BTreeMap, io::Write, path::Path};
use zams_solve::envelope::{run_fixed_clock, EnvelopeError, FixedClock};

pub(super) const FLAGS: &[&str] = &[
    "--netlist",
    "--fixed-clock",
    "--max-skip-cycles",
    "--probe",
    "--method",
    "--threads",
    "--uic",
    "--set",
    "--temp",
    "--param-seed",
    "--osdi",
    "--osdi-dir",
    "--json-out",
];

pub(super) fn run(flags: &BTreeMap<String, String>) -> Result<()> {
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let (probe, reference) = Probe::parse_pair(
        flags
            .get("--probe")
            .ok_or("--fixed-clock requires --probe v(NODE)")?,
    )?;
    if reference.is_some() {
        return Err("--fixed-clock cannot report differential extrema. Use --probe v(NODE)".into());
    }
    if !matches!(probe, Probe::Voltage(_)) {
        return Err("--fixed-clock requires one voltage probe v(NODE)".into());
    }
    let period = periodic::forced_period(&flags["--fixed-clock"])
        .map_err(|e| format!("--fixed-clock requires a positive period: {e}"))?;
    if let Some(method) = flags.get("--method") {
        if !matches!(method.to_ascii_lowercase().as_str(), "be" | "trbdf2") {
            return Err("--fixed-clock supports --method be or trbdf2".into());
        }
    }
    let max_skip = flags
        .get("--max-skip-cycles")
        .map(|s| {
            crate::integer::<std::num::NonZeroUsize>(s)
                .map_err(|_| "--max-skip-cycles requires a positive integer")
        })
        .transpose()?;
    let workers = periodic::shooting_workers(flags)?;
    outcome::report().threads = Some(workers);
    let csv = (!outcome::json() || outcome::report().sim_csv)
        .then(crate::reserve_stdout)
        .transpose()?;
    outcome::phase(Exit::Input);
    let deck = crate::deck::load_transient_deck(path, flags)?;
    if outcome::json() {
        let report = outcome::report();
        let inputs = deck
            .inputs
            .iter()
            .map(|p| super::output_collision_key(p))
            .collect();
        for path in report.csv_files.iter().chain(&report.json_files) {
            super::check_destination(path, &inputs)?;
        }
    }
    let (_, stop) = deck.tran.ok_or("--fixed-clock requires .tran")?;
    let cycles = (stop / period).round() as usize;
    crate::limits::points("--fixed-clock cycles", cycles)?;
    if deck.tran_start != 0.
        || cycles == 0
        || (cycles as f64 * period - stop).abs() > 8. * f64::EPSILON * stop
    {
        return Err(
            "--fixed-clock requires .tran from zero through a whole number of periods".into(),
        );
    }
    if !deck.measures.is_empty() || !deck.four.is_empty() {
        return Err("--fixed-clock cannot evaluate .meas or .four on skipped cycles".into());
    }
    let mut clock = FixedClock::new(period, cycles);
    if let Some(max) = max_skip {
        clock.max_skip_cycles = max.get();
    }
    let mut config = periodic::forced_config(&deck, period, flags)?;
    // At a discontinuous load threshold Newton can alternate between
    // branches on a fixed transient step. Allow the usual cutbacks inside
    // the cycle while keeping the strobe times and maximum step fixed.
    config.adaptive = deck.extra.iter().any(|(device, _)| {
        matches!(device, crate::devices::Extra::Behavior { expr, .. } if !expr.is_continuous_expr())
    });
    config.osdi_workers = workers;
    let circuit = deck.circuit()?;
    let node = deck.resolve(&probe, &circuit)?;
    if node == zams_solve::GROUND {
        return Err("--fixed-clock requires a non-ground voltage probe".into());
    }
    let resistances = deck.resistances(&circuit)?;
    crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
    outcome::phase(Exit::Exec);
    let mut sim = super::start_transient(&deck, circuit, config, &resistances)?;
    super::prepare_transient(&mut sim, &deck, &resistances)?;
    let envelope = run_fixed_clock(&sim, clock).map_err(|e| match e {
        EnvelopeError::InvalidClock
        | EnvelopeError::InvalidTolerance
        | EnvelopeError::UnsupportedHistory => outcome::input(e),
        _ => outcome::execution(e),
    })?;
    resistances.check_envelope(&envelope, period)?;
    if envelope.rejected > 0 && envelope.strobes.len() == cycles {
        let message = format!(
            "--fixed-clock rejected all {} skip attempts and resolved every cycle. Use --max-skip-cycles 1 to avoid retrying skips",
            envelope.rejected
        );
        writeln!(std::io::stderr(), "warning: {message}")?;
        outcome::report().diagnostic("NO_CLOCK_SKIPS", "warning", &message);
    }
    outcome::field("probe", crate::quoted(&probe.to_string()));
    outcome::field("period_s", period.to_string());
    outcome::field("cycles", cycles.to_string());
    outcome::field("max_skip_cycles", clock.max_skip_cycles.to_string());
    outcome::field("strobes", envelope.strobes.len().to_string());
    outcome::field("cycle_maps", envelope.cycle_maps.to_string());
    outcome::field("rejected_steps", envelope.rejected.to_string());
    let table = |json| -> Result<Table> {
        let mut table = Table::batch(json);
        table.columns(
            [
                "cycle",
                "time_s",
                "start_v",
                "end_v",
                "min_v",
                "max_v",
                "scaled_lte",
            ]
            .map(String::from),
        )?;
        for s in &envelope.strobes {
            let (lo, hi) = s.range[node.0];
            table.row_fmt(format_args!(
                "{},{:e},{:e},{:e},{lo:e},{hi:e},{:e}",
                s.cycle,
                s.cycle as f64 * period,
                s.state[node.0],
                s.next[node.0],
                s.scaled_lte
            ));
        }
        Ok(table)
    };
    outcome::phase(Exit::Output);
    if let Some(writer) = csv {
        table(false)?.write(writer)?;
    }
    if outcome::json() {
        table(true)?.write(outcome::stdout())?;
    }
    Ok(())
}
