//! Driven single-tone sensitivities use the solver's normalized Fourier coefficients.
use super::{quoted, LoadedDeck, Result, Table};
use zams_solve::SensitivityTable;

pub(super) fn order_hint(needed: usize) -> String {
    if needed <= 31 {
        format!("retry with --harmonics {needed} or higher")
    } else {
        format!("required order {needed} exceeds the --harmonics limit 31")
    }
}

pub(in crate::analysis) fn harmonics(flag: &str, list: &str, k: usize) -> Result<Vec<usize>> {
    let harmonics = list
        .split(',')
        .map(|s| crate::integer::<usize>(s.trim()))
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|_| format!("{flag} expects comma-separated nonnegative integers"))?;
    if let Some(&highest) = harmonics.iter().max().filter(|&&h| h > k) {
        return Err(format!(
            "{flag} requests {highest} at K={k}, {}",
            order_hint(highest)
        )
        .into());
    }
    Ok(harmonics)
}

pub(super) fn report(
    deck: &LoadedDeck,
    probe: &str,
    harmonics: &[usize],
    result: SensitivityTable,
    floor: f64,
    table: &mut Table,
) -> Result<()> {
    table.columns(
        [
            "probe",
            "harmonic",
            "frequency_hz",
            "parameter",
            "value",
            "output_real",
            "output_imag",
            "derivative_real",
            "derivative_imag",
            "derivative_db",
            "derivative_phase_deg",
        ]
        .map(String::from),
    )?;
    let probe = quoted(probe, table.json);
    let parameters: Vec<_> = result
        .parameters
        .iter()
        .map(|(name, value)| {
            let label = super::super::sens::parameter_label(deck, name);
            (quoted(&label, table.json), value)
        })
        .collect();
    for (h, point) in harmonics.iter().zip(result.points) {
        let hz = point.frequency_hz.expect("HB point has a frequency");
        let y = point.output;
        let unresolved = y.abs() <= floor;
        for ((name, value), dy) in parameters.iter().zip(point.derivatives) {
            let polar = if unresolved {
                if table.json { "null,null" } else { "," }.to_owned()
            } else {
                // d(log Y)/dp = Y'/Y. Scaled complex division also works when |Y|² underflows.
                let slope = dy / y;
                let db = slope.re * (20. / std::f64::consts::LN_10);
                let phase = slope.im.to_degrees();
                if !db.is_finite() || !phase.is_finite() {
                    return Err(
                        format!("non-finite polar sensitivity for {name} at harmonic {h}").into(),
                    );
                }
                format!("{db},{phase}")
            };
            table.row(&format!(
                "{probe},{h},{hz},{name},{value},{},{},{},{},{polar}",
                y.re, y.im, dy.re, dy.im
            ));
        }
    }
    Ok(())
}
