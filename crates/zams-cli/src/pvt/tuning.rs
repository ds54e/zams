use crate::{
    deck::{load_analysis_deck, Probe},
    expr::scalar,
    parse_flags,
    periodic::autonomous,
    Result,
};
use std::{path::Path, thread};

pub(super) fn run(args: &[String], corners: &[(String, String)], jobs: usize) -> Result<()> {
    let flags = parse_flags(
        args.iter().cloned(),
        &[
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
    .expect("PVT help handled before dispatch");
    let options = autonomous::Options::parse(&flags)?;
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
    let curve = |file: &str| -> Result<Vec<(f64, f64)>> {
        let mut deck = load_analysis_deck(Path::new(file), &flags, false)?;
        let source = deck.name(source).to_owned();
        if !deck
            .elements()
            .iter()
            .any(|e| e.kind == 'v' && e.name.eq_ignore_ascii_case(&source))
        {
            return Err(
                format!("expected an independent voltage source for Vctrl: {source}").into(),
            );
        }
        volts
            .iter()
            .map(|&v| {
                deck.set_dc_source(&source, v)?;
                let (orbit, probe) = options
                    .shoot(&deck)
                    .map_err(|e| format!("Vctrl={v} V: {e}"))?;
                Ok((orbit.period.recip(), autonomous::swing(&orbit, probe)))
            })
            .collect()
    };

    let mut curves = Vec::with_capacity(corners.len());
    for batch in corners.chunks(jobs) {
        thread::scope(|scope| -> Result<()> {
            let runs: Vec<_> = batch
                .iter()
                .map(|(name, file)| {
                    scope.spawn(move || curve(file).map_err(|e| format!("corner {name}: {e}")))
                })
                .collect();
            for run in runs {
                curves.push(run.join().map_err(|_| "corner worker panicked")??);
            }
            Ok(())
        })?;
    }

    println!("corner,vctrl_v,f0_hz,swing_vpp,amplitude_v,kvco_hz_per_v");
    for ((name, _), points) in corners.iter().zip(curves) {
        for (i, &(hz, swing)) in points.iter().enumerate() {
            let slope = derivative(&volts, &points, i);
            println!(
                "{name},{:.15e},{hz:.15e},{swing:.15e},{:.15e},{slope:.15e}",
                volts[i],
                swing / 2.
            );
        }
    }
    Ok(())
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
