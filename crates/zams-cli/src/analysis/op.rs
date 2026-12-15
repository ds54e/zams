use super::{circuit, Circuit, LoadedDeck, Result, SourceSweep, Table, NESTED_COLUMNS};
use std::fmt::Write;

pub(super) fn table(
    deck: &LoadedDeck,
    command: &str,
    selected: Option<&str>,
    sweep: Option<SourceSweep>,
    table: &mut Table,
) -> Result<()> {
    let specs = if command == "dc" {
        &deck.measures[..]
    } else {
        &[]
    };
    let axes: &[&str] = match &sweep {
        None => &[],
        Some(SourceSweep::Nested { .. }) => &NESTED_COLUMNS,
        Some(SourceSweep::Single { label, .. }) => &[label],
    };
    let axes = axes.iter().copied().map(str::to_owned);
    if selected.is_none() && matches!(command, "dc" | "op") && deck.save_currents() {
        let c = circuit(deck)?;
        let currents = deck.saved_currents(&c);
        if currents.is_empty() {
            return Err(".option savecurrents: no named branch currents available".into());
        }
        table.columns(axes.chain(currents.iter().map(|(probe, _)| probe.to_string())))?;
        return biases(deck, c, specs, sweep, table, |table, _, x, coordinates| {
            let mut out = coordinates.to_owned();
            for (i, (_, node)) in currents.iter().enumerate() {
                let value = zams_solve::voltage(x, *node);
                if !value.is_finite() {
                    return Err("non-finite analysis result".into());
                }
                if i > 0 {
                    out.push(',');
                }
                write!(out, "{value}")?;
            }
            table.row(&out);
            Ok(())
        });
    }
    let instances: Vec<_> = deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'n' | 'm'))
        .enumerate()
        .filter(|(_, e)| selected.is_none_or(|s| e.name.eq_ignore_ascii_case(deck.name(s))))
        .collect();
    if instances.is_empty() {
        return Err(match selected {
            Some(name) => format!("unknown OSDI instance {name}"),
            None => "no OSDI instances for operating-point table".into(),
        }
        .into());
    }
    let columns = [
        "instance",
        "gm_S",
        "gds_S",
        "vth_V",
        "vdsat_V",
        "cgg_F",
        "region",
        "id_A",
        "gm_over_id_per_V",
    ];
    table.columns(axes.chain(columns.map(str::to_owned)))?;
    let emit = |table: &mut Table, c: &Circuit, x: &[f64], coordinates: &str| -> Result<()> {
        for &(index, element) in &instances {
            let op = c
                .mos_operating_point(index, x)
                .map_err(|e| format!("operating point for {}: {e}", element.name))?;
            let mut out = coordinates.to_owned();
            if table.json {
                out.push_str(&crate::quoted(deck.display_name(&element.name)));
            } else {
                write!(
                    out,
                    "\"{}\"",
                    deck.display_name(&element.name).replace('"', "\"\"")
                )?;
            }
            for field in [
                op.gm,
                op.gds,
                op.vth,
                op.vdsat,
                op.cgg,
                op.region,
                op.id,
                op.gm_over_id,
            ] {
                out.push(',');
                if let Some(v) = field {
                    write!(out, "{v}")?;
                } else if table.json {
                    out.push_str("null");
                }
            }
            table.row(&out);
        }
        Ok(())
    };
    biases(deck, circuit(deck)?, specs, sweep, table, emit)
}

fn biases(
    deck: &LoadedDeck,
    mut c: Circuit,
    specs: &[crate::measure::Measure],
    sweep: Option<SourceSweep>,
    table: &mut Table,
    emit: impl Fn(&mut Table, &Circuit, &[f64], &str) -> Result<()>,
) -> Result<()> {
    match sweep {
        Some(SourceSweep::Nested { inner, outer }) => {
            super::nested_dc(deck, &c, specs, &inner, &outer, table, |table, p| {
                emit(table, &c, &p.x, &format!("{},{},", p.outer, p.inner))
            })?;
        }
        Some(SourceSweep::Single { source, values, .. }) => {
            let resistances = deck.resistances(&c)?;
            let mut measures = crate::measure::start(specs, "dc", &c)?;
            let mut previous = None;
            for value in values {
                let x = super::counted_dc(&mut c, &mut table.counters, |c| {
                    resistances.operating_point(
                        c,
                        0.,
                        previous.as_deref(),
                        Some(deck.source_bias(&source, value)),
                    )
                })?;
                deck.check_swept_bias(&c, &x)?;
                emit(table, &c, &x, &format!("{value},"))?;
                for m in &mut measures {
                    m.sample(value, |n| zams_solve::voltage(&x, n));
                }
                previous = Some(x);
            }
            crate::measure::report(&measures, &mut table.diagnostics)?;
        }
        None => {
            let resistances = deck.resistances(&c)?;
            let x = super::counted_dc(&mut c, &mut table.counters, |c| {
                resistances.operating_point(c, 0., None, None)
            })?;
            deck.check_swept_bias(&c, &x)?;
            emit(table, &c, &x, "")?;
            super::measure_dc_bias(specs, &c, &x, table)?;
        }
    }
    Ok(())
}
