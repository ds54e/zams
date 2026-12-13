use super::{circuit, Circuit, LoadedDeck, Result, SourceSweep, Table, NESTED_COLUMNS};
use std::fmt::Write;

pub(super) fn table(
    deck: &LoadedDeck,
    selected: Option<&str>,
    specs: &[crate::measure::Measure],
    sweep: Option<SourceSweep>,
    table: &mut Table,
) -> Result<()> {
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
    let axes: &[&str] = match &sweep {
        None => &[],
        Some(s) if s.outer.is_some() => &NESTED_COLUMNS,
        Some(_) => &["source_value"],
    };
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
    table.columns(axes.iter().copied().chain(columns).map(str::to_owned))?;
    let mut c = circuit(deck)?;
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
    match sweep {
        Some(SourceSweep {
            inner,
            outer: Some(outer),
        }) => {
            super::nested_dc(deck, &c, specs, &inner, &outer, table, |table, p| {
                emit(table, &c, &p.x, &format!("{},{},", p.outer, p.inner))
            })?;
        }
        Some(SourceSweep { inner, outer: None }) => {
            let resistances = deck.resistances(&c)?;
            let mut measures = crate::measure::start(specs, "dc", &c)?;
            let mut previous = None;
            for value in inner.values()? {
                let x = resistances.operating_point(
                    &mut c,
                    0.,
                    previous.as_deref(),
                    Some((&inner.source, value)),
                )?;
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
            let x = deck
                .resistances(&c)?
                .operating_point(&mut c, 0., None, None)?;
            deck.check_swept_bias(&c, &x)?;
            emit(table, &c, &x, "")?;
            super::measure_dc_bias(specs, &c, &x, table)?;
        }
    }
    Ok(())
}
