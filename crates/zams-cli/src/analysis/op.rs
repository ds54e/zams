#![forbid(unsafe_code)]

use super::{circuit, Circuit, LoadedDeck, Result, SourceSweep, Table, NESTED_COLUMNS};
use crate::deck::osdi_instance;
use std::fmt::Write;
use zams_solve::MosOperatingPoint;

const MOS_COLUMNS: [&str; 9] = [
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
        .filter(|e| osdi_instance(deck, e))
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
    table.columns(axes.chain(MOS_COLUMNS.map(str::to_owned)))?;
    let emit = |table: &mut Table, c: &Circuit, x: &[f64], coordinates: &str| -> Result<()> {
        for &(index, element) in &instances {
            let op = c
                .mos_operating_point(index, x)
                .map_err(|e| format!("operating point for {}: {e}", element.name))?;
            mos_row(table, coordinates, deck.display_name(&element.name), op);
        }
        Ok(())
    };
    biases(deck, circuit(deck)?, specs, sweep, table, emit)
}

fn mos_row(table: &mut Table, coordinates: &str, name: &str, op: MosOperatingPoint) {
    let fields = [
        op.gm,
        op.gds,
        op.vth,
        op.vdsat,
        op.cgg,
        op.region,
        op.id,
        op.gm_over_id,
    ];
    let missing = table.missing();
    let json = table.json;
    table.row_with(|out| {
        out.push_str(coordinates);
        if json {
            zams_cli::append_json_string(out, name);
        } else {
            write!(out, "\"{}\"", name.replace('"', "\"\"")).unwrap();
        }
        out.push(',');
        super::write_numbers(out, fields.map(|v| v.filter(|n| n.is_finite())), missing);
    });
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

#[cfg(test)]
mod tests {
    use super::*;

    fn report(json: bool, points: &[(&str, MosOperatingPoint)]) -> Result<String> {
        let mut table = Table {
            json,
            ..Table::default()
        };
        table.columns(
            ["source_value"]
                .into_iter()
                .chain(MOS_COLUMNS)
                .map(String::from),
        )?;
        for &(name, op) in points {
            mos_row(&mut table, "0.75,", name, op);
        }
        let mut bytes = Vec::new();
        table.write(&mut bytes)?;
        Ok(String::from_utf8(bytes)?)
    }

    fn check_rows(points: &[(&str, MosOperatingPoint)], csv: &str, json: &str) -> Result<()> {
        let header =
            "source_value,instance,gm_S,gds_S,vth_V,vdsat_V,cgg_F,region,id_A,gm_over_id_per_V";
        assert_eq!(report(false, points)?, format!("{header}\n{csv}\n"));
        let columns = header.replace(',', r#"",""#);
        assert_eq!(
            report(true, points)?,
            format!("{{\"schema_version\":1,\"columns\":[\"{columns}\"],\"rows\":[{json}\n]}}\n")
        );
        Ok(())
    }

    #[test]
    fn gm_id_schema_preserves_native_signs_and_column_order() -> Result<()> {
        let nmos = MosOperatingPoint {
            gm: Some(0.004),
            gds: Some(0.0001),
            vth: Some(0.4),
            vdsat: Some(0.35),
            cgg: Some(2e-15),
            region: Some(2.),
            id: Some(0.001),
            gm_over_id: Some(4.),
        };
        let pmos = MosOperatingPoint {
            vth: Some(-0.4),
            id: Some(-0.002),
            gm_over_id: Some(2.),
            ..nmos
        };
        check_rows(
            &[("mn", nmos), ("mp", pmos)],
            r#"0.75,"mn",0.004,0.0001,0.4,0.35,0.000000000000002,2,0.001,4
0.75,"mp",0.004,0.0001,-0.4,0.35,0.000000000000002,2,-0.002,2"#,
            r#"[0.75,"mn",0.004,0.0001,0.4,0.35,0.000000000000002,2,0.001,4]
,[0.75,"mp",0.004,0.0001,-0.4,0.35,0.000000000000002,2,-0.002,2]"#,
        )
    }

    #[test]
    fn gm_id_non_finite_and_missing_cells_keep_their_positions() -> Result<()> {
        let op = MosOperatingPoint {
            gm: Some(f64::NAN),
            gds: Some(f64::INFINITY),
            vth: Some(f64::NEG_INFINITY),
            vdsat: None,
            cgg: Some(0.),
            region: Some(1.),
            id: Some(-0.),
            gm_over_id: Some(f64::NEG_INFINITY),
        };
        let invalid_current = MosOperatingPoint {
            gm: Some(-0.004),
            gds: Some(0.0001),
            vth: None,
            vdsat: Some(f64::NAN),
            cgg: Some(f64::NEG_INFINITY),
            region: Some(f64::INFINITY),
            id: Some(f64::NEG_INFINITY),
            gm_over_id: None,
        };
        check_rows(
            &[("m,\"p\"\\x", op), ("mn", invalid_current)],
            r#"0.75,"m,""p""\x",,,,,0,1,-0,
0.75,"mn",-0.004,0.0001,,,,,,"#,
            r#"[0.75,"m,\"p\"\\x",null,null,null,null,0,1,-0,null]
,[0.75,"mn",-0.004,0.0001,null,null,null,null,null,null]"#,
        )
    }
}
