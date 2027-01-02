mod trim;
use crate::{
    deck::{load_transient_deck, Probe},
    expr::scalar,
    outcome, parse_flags,
    periodic::autonomous,
    Exit, Result,
};
use std::io::Write as _;
use std::{collections::BTreeMap, fmt::Write, path::Path, thread};

fn parse(corner: &super::Corner) -> Result<BTreeMap<String, String>> {
    parse_flags(
        corner.args().cloned(),
        &[
            "--threads",
            "--temp",
            "--set",
            "--probe",
            "--start",
            "--period",
            "--typed-vams",
            "--top",
            "--osdi",
            "--parasitics",
            "--max-newton",
            "--source",
            "--vctrl",
            "--autonomous",
            "--trim",
            "--engine",
            "--fit-order",
            "--ref-temp",
            "--bits",
            "--code-param",
            "--band",
            "--major-carry-only",
            "--fund",
            "--harmonics",
            "--initial-amplitude",
            "--cross-check",
        ],
    )?
    .ok_or_else(|| "unexpected PVT help option".into())
}

// The boxed CLI error cannot cross a worker boundary. Classify it before
// formatting the corner or trim coordinate into the diagnostic.
fn worker_error(prefix: String, e: Box<dyn std::error::Error>) -> (Exit, String) {
    (outcome::classify(e.as_ref()), format!("{prefix}: {e}"))
}

pub(super) fn run(corners: &[super::Corner], jobs: usize) -> Result<()> {
    // Parse the same expanded values that were checked before dispatch.
    let plans = corners
        .iter()
        .map(|corner| Ok((corner, parse(corner)?)))
        .collect::<Result<Vec<_>>>()?;
    let header = trim::header(&plans[0].1)?;
    let mut curves = Vec::with_capacity(corners.len());
    for batch in plans.chunks(jobs) {
        thread::scope(|scope| -> Result<()> {
            let runs: Vec<_> = batch
                .iter()
                .map(|(corner, flags)| {
                    scope.spawn(move || {
                        curve(flags, &corner.name, &corner.file)
                            .map_err(|e| worker_error(format!("corner {}", corner.name), e))
                    })
                })
                .collect();
            for run in runs {
                curves.push(
                    run.join()
                        .map_err(|_| outcome::execution("corner worker panicked"))?
                        .map_err(|(exit, message)| exit.error(message))?,
                );
            }
            Ok(())
        })?;
    }

    if crate::outcome::json() && plans[0].1.contains_key("--trim") {
        let mut table = crate::analysis::Table::default();
        table.json = true;
        table.columns(header.split(',').map(String::from))?;
        for rows in curves {
            for row in rows.lines() {
                table.row(row);
            }
        }
        return table.write(crate::outcome::stdout());
    }
    writeln!(crate::outcome::stdout(), "{header}")?;
    for rows in curves {
        write!(crate::outcome::stdout(), "{rows}")?;
    }
    Ok(())
}

fn curve(flags: &BTreeMap<String, String>, name: &str, file: &str) -> Result<String> {
    if flags.contains_key("--trim") {
        return trim::curve(flags, name, file);
    }
    let mut options = autonomous::Options::parse(flags)?;
    if !matches!(options.probe, Probe::Voltage(_)) {
        return Err("study pss requires a voltage probe".into());
    }
    let volts = flags
        .get("--vctrl")
        .ok_or("missing --vctrl V1,V2,...")?
        .split(',')
        .map(|v| scalar(v.trim()))
        .collect::<Result<Vec<_>>>()?;
    if volts.len() < 2
        || !(volts.windows(2).all(|p| p[0] < p[1]) || volts.windows(2).all(|p| p[0] > p[1]))
    {
        return Err("--vctrl requires at least two strictly monotone voltages".into());
    }
    let source = flags.get("--source").map_or("Vctrl", String::as_str);
    let mut deck = load_transient_deck(Path::new(file), flags).map_err(outcome::input_source)?;
    crate::periodic::require_dc_start(&deck, "study pss")?;
    options.validated_stop(&deck)?;
    let source = deck.element_name(source)?.to_owned();
    if !deck.elements().iter().any(|e| {
        e.kind == 'v'
            && e.name.eq_ignore_ascii_case(&source)
            && crate::deck::dc_source_value(&e.args).is_some()
    }) {
        return Err(format!(
            "expected an independent voltage source with a DC value for Vctrl: {source}"
        )
        .into());
    }
    // Check each requested bias once, independently of mesh refinement.
    // Return failures to the parent in corner order.
    if deck.soa.iter().any(|m| m.assertion) {
        for &v in &volts {
            deck.set_dc_source(&source, v)?;
            crate::soa::check_assertions(&deck, crate::soa::Scope::Campaign)
                .map_err(|e| outcome::classify(e.as_ref()).error(format!("Vctrl={v} V: {e}")))?;
        }
    }
    // Agreement in frequency alone can hide a mesh error larger than
    // the tuning shift. Compare the same derivative on both meshes and
    // refine the whole curve together so common errors cancel.
    const MAX_INTERVALS: usize = 4096;
    let mut previous_gap = vec![0.; volts.len()];
    let (points, slopes) = loop {
        let mut points = Vec::with_capacity(volts.len());
        let mut coarse = Vec::with_capacity(volts.len());
        let mut fine = Vec::with_capacity(volts.len());
        let mut meshes = Vec::with_capacity(volts.len());
        for &v in &volts {
            deck.set_dc_source(&source, v)?;
            let (orbit, probe) = options.shoot(&deck).map_err(|e| {
                // Shooting validates the circuit and probe before solving.
                let exit = if e.is::<outcome::CliError>() || e.is::<outcome::CodedError>() {
                    outcome::classify(e.as_ref())
                } else {
                    Exit::Exec
                };
                exit.error(format!("Vctrl={v} V: {e}"))
            })?;
            meshes.push(orbit.samples().count() / 2);
            coarse.push(orbit.coarse_period.recip());
            fine.push(orbit.period.recip());
            points.push((orbit.period.recip(), autonomous::swing(&orbit, probe)));
        }
        // A change in the step-derived mesh must not look like a tuning
        // shift. Use the finest requested mesh throughout the stencil.
        let intervals = *meshes.iter().max().unwrap();
        if meshes.iter().any(|&n| n != intervals) {
            options.intervals = Some(intervals);
            continue;
        }
        let mut slopes = Vec::with_capacity(volts.len());
        let mut resolved = true;
        for i in 0..volts.len() {
            let mut slope = derivative(&volts, &fine, i);
            let gap = slope - derivative(&volts, &coarse, i);
            if gap.abs() > 0.01_f64.max(0.005 * slope.abs()) {
                // Near an extremum the error is set by the frequency
                // resolution divided by the control voltage spacing.
                // Keep refining weak gains before using that floor.
                let start = stencil_start(i, volts.len());
                let dv = volts[start..]
                    .windows(2)
                    .take(2)
                    .map(|pair| (pair[1] - pair[0]).abs())
                    .fold(f64::INFINITY, f64::min);
                if intervals < MAX_INTERVALS || gap.abs() > 5e-8 * fine[i] / dv {
                    resolved = false;
                } else if (7.0..=9.0).contains(&(previous_gap[i] / gap)) {
                    // AM-to-PM conversion of TR-BDF2 amplitude damping
                    // has cubic mesh error. Extrapolate only when two
                    // successive halvings exhibit that convergence.
                    slope += gap / 7.;
                }
            }
            previous_gap[i] = gap;
            slopes.push(slope);
        }
        if resolved {
            break (points, slopes);
        }
        if intervals >= MAX_INTERVALS {
            return Err(Exit::Inconclusive
                .error("unresolved tuning gain: autonomous shooting meshes disagree"));
        }
        options.intervals = Some(2 * intervals);
    };

    let mut rows = String::new();
    for (i, &(hz, swing)) in points.iter().enumerate() {
        let slope = slopes[i];
        if !hz.is_finite() || !swing.is_finite() || !slope.is_finite() {
            return Err(outcome::execution(format!(
                "non-finite tuning result at Vctrl={} V",
                volts[i]
            )));
        }
        writeln!(
            rows,
            "{name},{:.15e},{hz:.15e},{swing:.15e},{:.15e},{slope:.15e}",
            volts[i],
            swing / 2.
        )?;
    }
    Ok(rows)
}

fn stencil_start(i: usize, n: usize) -> usize {
    i.saturating_sub(1).min(n.saturating_sub(3))
}

// Derivative of the local quadratic interpolant, also one-sided at the ends.
// For a two-voltage sweep only the secant is determined.
fn derivative(v: &[f64], points: &[f64], i: usize) -> f64 {
    let j = stencil_start(i, v.len());
    let left = (points[j + 1] - points[j]) / (v[j + 1] - v[j]);
    if v.len() == 2 {
        return left;
    }
    let right = (points[j + 2] - points[j + 1]) / (v[j + 2] - v[j + 1]);
    left + (right - left) * ((v[i] - v[j]) + (v[i] - v[j + 1])) / (v[j + 2] - v[j])
}
