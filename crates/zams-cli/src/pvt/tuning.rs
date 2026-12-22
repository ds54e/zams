use crate::{
    deck::{load_transient_deck, Probe},
    expr::scalar,
    parse_flags,
    periodic::autonomous,
    Result,
};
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
        ],
    )?
    .ok_or_else(|| "unexpected PVT help option".into())
}

pub(super) fn run(corners: &[super::Corner], jobs: usize) -> Result<()> {
    // Parse the same expanded values that were checked before dispatch.
    let plans = corners
        .iter()
        .map(|corner| Ok((corner, parse(corner)?)))
        .collect::<Result<Vec<_>>>()?;
    let mut curves = Vec::with_capacity(corners.len());
    for batch in plans.chunks(jobs) {
        thread::scope(|scope| -> Result<()> {
            let runs: Vec<_> = batch
                .iter()
                .map(|(corner, flags)| {
                    scope.spawn(move || {
                        curve(flags, &corner.name, &corner.file)
                            .map_err(|e| format!("corner {}: {e}", corner.name))
                    })
                })
                .collect();
            for run in runs {
                curves.push(run.join().map_err(|_| "corner worker panicked")??);
            }
            Ok(())
        })?;
    }

    println!("corner,vctrl_v,f0_hz,swing_vpp,amplitude_v,kvco_hz_per_v");
    for rows in curves {
        print!("{rows}");
    }
    Ok(())
}

fn curve(flags: &BTreeMap<String, String>, name: &str, file: &str) -> Result<String> {
    let options = autonomous::Options::parse(flags)?;
    if !matches!(options.probe, Probe::Voltage(_)) {
        return Err("pvt pss requires a voltage probe".into());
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
    let mut deck = load_transient_deck(Path::new(file), flags)?;
    crate::periodic::require_dc_start(&deck, "pvt pss")?;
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
    let points = volts
        .iter()
        .map(|&v| -> Result<_> {
            deck.set_dc_source(&source, v)?;
            let (orbit, probe) = options
                .shoot(&deck)
                .map_err(|e| format!("Vctrl={v} V: {e}"))?;
            Ok((orbit.period.recip(), autonomous::swing(&orbit, probe)))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut rows = String::new();
    for (i, &(hz, swing)) in points.iter().enumerate() {
        let slope = derivative(&volts, &points, i);
        if !hz.is_finite() || !swing.is_finite() || !slope.is_finite() {
            return Err(format!("non-finite tuning result at Vctrl={} V", volts[i]).into());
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

// Derivative of the local quadratic interpolant, also one-sided at the ends.
// For a two-voltage sweep only the secant is determined.
fn derivative(v: &[f64], points: &[(f64, f64)], i: usize) -> f64 {
    let j = i.saturating_sub(1).min(v.len().saturating_sub(3));
    let left = (points[j + 1].0 - points[j].0) / (v[j + 1] - v[j]);
    if v.len() == 2 {
        return left;
    }
    let right = (points[j + 2].0 - points[j + 1].0) / (v[j + 2] - v[j + 1]);
    left + (right - left) * ((v[i] - v[j]) + (v[i] - v[j + 1])) / (v[j + 2] - v[j])
}
