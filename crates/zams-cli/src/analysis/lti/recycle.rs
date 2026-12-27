//! AC sweeps with one DC linearization and fixed, independently scheduled bands.
use super::{Backend, Circuit, Complex64 as Z, LoadedDeck, Result, Table, GROUND, TAU};
use crate::outcome::{execution, input};
use std::collections::BTreeMap;
use zams_solve::{
    ac_recycling::{AcPencil, Frequency, SweepConfig},
    AcPoint,
};

// Use the elaborated phasors (already scaled by instance multiplicity), including
// file sources registered outside SpiceDeck. A named drive replaces all of them.
fn excitation(deck: &LoadedDeck, c: &Circuit, source: Option<&str>, dim: usize) -> Result<Vec<Z>> {
    let mut drives = BTreeMap::new();
    let node = |pin: &str| {
        c.node(pin)
            .ok_or_else(|| input(format!("unknown AC terminal {pin}")))
    };
    let mut bind = |name: &str, voltage: bool, pins: &[String], ac: Z| -> Result<()> {
        let value = match source {
            Some(s) if s.eq_ignore_ascii_case(name) => Z::new(1., 0.),
            Some(_) => return Ok(()),
            None if ac == Z::default() => return Ok(()),
            None => ac,
        };
        let rows = if voltage {
            (
                c.branch(name)
                    .ok_or_else(|| input(format!("missing AC branch {name}")))?,
                GROUND,
            )
        } else {
            // A positive source current leaves the first terminal.
            (node(&pins[1])?, node(&pins[0])?)
        };
        drives.insert(name.to_ascii_lowercase(), (rows, value));
        Ok(())
    };
    for e in deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'v' | 'i'))
    {
        bind(&e.name, e.kind == 'v', &e.nodes, e.ac.unwrap_or_default())?;
    }
    for (device, _) in &deck.extra {
        if let crate::devices::Extra::FileSource {
            name,
            pins,
            voltage,
            ac,
            ..
        } = device
        {
            bind(name, *voltage, pins, *ac)?;
        }
    }
    if drives.is_empty() {
        return Err(input(
            "AC sweep requires a nonzero AC excitation or a named unit source",
        ));
    }

    // Match the direct solver's lexical source order and two-sum correction in
    // both quadratures. Nonzero sources can cancel to a valid zero drive.
    let mut rhs = vec![Z::default(); dim];
    let mut tail = vec![Z::default(); dim];
    for ((p, n), value) in drives.into_values() {
        for (row, v) in [(p, value), (n, value * -1.)] {
            if row != GROUND {
                let old = rhs[row.0];
                let sum = old + v;
                let part = sum - old;
                tail[row.0] += (old - (sum - part)) + (v - part);
                rhs[row.0] = sum;
            }
        }
    }
    for (sum, correction) in rhs.iter_mut().zip(tail) {
        *sum += correction;
        if !sum.is_finite() {
            return Err(input("non-finite sum of AC excitations"));
        }
    }
    Ok(rhs)
}

pub(super) fn sweep<T>(
    deck: &LoadedDeck,
    mut c: Circuit,
    frequencies: &[f64],
    source: Option<&str>,
    config: SweepConfig,
    table: &mut Table,
    project: impl Fn(AcPoint) -> T,
) -> Result<Vec<T>> {
    if frequencies.contains(&0.) {
        return Err(input("--recycle requires positive AC frequencies"));
    }
    if c.has_delay_history() {
        return Err(input(
            "--recycle does not support transmission lines, delay taps or scattering channels",
        ));
    }
    // ac_jacobians also rejects native absdelay and BJT excess phase.
    let bias = c
        .operating_point(None, None, &Backend::Auto)
        .map_err(execution)?;
    let rhs = excitation(deck, &c, source, bias.len())?;
    let (g, charge) = c
        .ac_jacobians(0., &bias)
        .map_err(|e| input(format!("--recycle: {e}")))?;
    let pencil = AcPencil::new(&g, &charge).map_err(execution)?;
    let mut points = Vec::with_capacity(frequencies.len());
    let (mut lu, mut hits, mut worst) = (0, 0, 0_f64);
    // Project one band per worker at a time to bound full MNA storage. Batch
    // boundaries always coincide with anchor boundaries, regardless of budget.
    for batch in frequencies.chunks(config.band_size * config.workers) {
        let grid: Vec<_> = batch
            .iter()
            .map(|&hz| Frequency {
                omega: TAU * hz,
                forward: Some(&rhs),
                transpose: None,
            })
            .collect();
        let report = pencil.sweep(&grid, config).map_err(execution)?;
        lu += report.lu_factorizations;
        hits += report.recycled_subspace_hits;
        worst = worst.max(report.max_backward_error);
        for (&frequency_hz, point) in batch.iter().zip(report.points) {
            let x = point
                .forward
                .ok_or_else(|| execution("missing recycled AC solution"))?
                .x;
            points.push(project(AcPoint { frequency_hz, x }));
        }
    }
    if table.json {
        table.summaries.push((
            "ac_recycling",
            format!(
                r#"{{"point":{},"frequencies":{},"lu_factorizations":{lu},"recycled_hits":{hits},"max_backward_error":{worst}}}"#,
                table.run, points.len(),
            ),
        ));
    }
    Ok(points)
}
