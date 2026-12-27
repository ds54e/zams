//! AC sweeps with one DC linearization and fixed, independently scheduled bands.
use super::{Backend, Circuit, Complex64 as Z, LoadedDeck, Result, Table, GROUND};
use crate::devices::Extra;
use crate::outcome::{execution, input};
use std::collections::BTreeMap;
use zams_solve::{
    ac_recycling::{AcExcitation, AcPencil, SweepConfig},
    AcPoint,
};

// Use the elaborated phasors (already scaled by instance multiplicity), including
// file sources registered outside SpiceDeck. A named drive replaces all of them.
pub(super) fn prepare(
    deck: &LoadedDeck,
    source: Option<&str>,
    frequencies: &[f64],
) -> Result<(Circuit, AcExcitation)> {
    if frequencies.is_empty() || frequencies.contains(&0.) {
        return Err(input("--recycle requires positive AC frequencies"));
    }
    let mut builder = deck.builder()?;
    let mut drives = BTreeMap::new();
    let node = |pin: &str| {
        builder
            .existing_node(pin)
            .ok_or_else(|| input(format!("unknown AC terminal {pin}")))
    };
    let mut bind = |name: &str, voltage: bool, pins: &[String], ac: Z| -> Result<()> {
        let rows = if voltage {
            (builder.lookup_branch(name)?, GROUND)
        } else {
            // A positive source current leaves the first terminal.
            (node(&pins[1])?, node(&pins[0])?)
        };
        if drives
            .insert(name.to_ascii_lowercase(), (rows, ac))
            .is_some()
        {
            return Err(input(format!("duplicate AC excitation for {name}")));
        }
        Ok(())
    };
    for (i, e) in deck.elements().iter().enumerate() {
        let declared = deck
            .ac_polar(i)
            .map(|(mag, phase)| Z::unit_degrees(phase) * mag);
        if declared != e.ac || (e.ac.is_some() && !matches!(e.kind, 'v' | 'i')) {
            return Err(input(format!("AC excitation mismatch for {}", e.name)));
        }
        if matches!(e.kind, 'v' | 'i') {
            bind(&e.name, e.kind == 'v', &e.nodes, e.ac.unwrap_or_default())?;
        }
    }
    for (device, _) in &deck.extra {
        if let Extra::FileSource {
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
    let excitation = AcExcitation::bind(&mut builder, drives, source).map_err(input)?;
    Ok((deck.finish_circuit(builder)?, excitation))
}

pub(super) fn sweep<T>(
    deck: &LoadedDeck,
    mut c: Circuit,
    frequencies: &[f64],
    excitation: AcExcitation,
    config: SweepConfig,
    table: &mut Table,
    project: impl Fn(AcPoint) -> T,
) -> Result<Vec<T>> {
    if c.has_delay_history() {
        return Err(input(
            "--recycle does not support transmission lines, delay taps or scattering channels",
        ));
    }
    // Both front ends lower rational filters to auxiliary MNA states.
    // Check their order here while the original transfer is still available.
    if deck.extra.iter().any(
        |(device, _)| matches!(device, Extra::Laplace { transfer, .. } if transfer.order() > 0),
    ) || deck.typed.iter().any(|(law, _)| {
        law.ir
            .laplace_sites()
            .iter()
            .any(|s| s.denominator.len() > 1)
    }) {
        return Err(input("--recycle does not support dynamic LAPLACE sources"));
    }
    // ac_jacobians also rejects native absdelay and BJT excess phase.
    let bias = c
        .operating_point(None, None, &Backend::Auto)
        .map_err(execution)?;
    let (g, charge) = c
        .ac_jacobians(0., &bias)
        .map_err(|e| input(format!("--recycle: {e}")))?;
    let pencil = AcPencil::new(&g, &charge).map_err(execution)?;
    let mut points = Vec::with_capacity(frequencies.len());
    let (rhs, mut lu) = excitation
        .checked_rhs(&c, &bias, frequencies[0])
        .map_err(input)?;
    let (mut hits, mut worst) = (0, 0_f64);
    // Project one band per worker at a time to bound full MNA storage. Batch
    // boundaries always coincide with anchor boundaries, regardless of budget.
    for batch in frequencies.chunks(config.band_size * config.workers) {
        let report = pencil.sweep_hz(batch, &rhs, config).map_err(execution)?;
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
