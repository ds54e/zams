#![forbid(unsafe_code)]

use super::{circuit, Circuit, LoadedDeck, Result, SourceSweep, Table, NESTED_COLUMNS};
use crate::deck::{osdi_instance, ModelCache};
use std::collections::BTreeSet;
use std::fmt::Write;
use std::path::Path;
use zams_osdi::ModelInfo;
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

const INFO_COLUMNS: [&str; 5] = [
    "model",
    "descriptor",
    "osdi_version",
    "descriptor_size",
    "opvar_count",
];

fn text(out: &mut String, json: bool, value: &str) {
    if json {
        zams_cli::append_json_string(out, value);
    } else {
        write!(out, "\"{}\"", value.replace('"', "\"\"")).unwrap();
    }
}

fn descriptor_fields(json: bool, source: &str, info: ModelInfo<'_>) -> String {
    let mut out = String::new();
    text(&mut out, json, source);
    out.push(',');
    text(&mut out, json, info.name);
    write!(
        out,
        ",\"{}\",{},{}",
        info.version,
        info.descriptor_size,
        info.opvars.len()
    )
    .unwrap();
    out
}

fn warn_extensions(table: &mut Table, info: ModelInfo<'_>) {
    for extension in info.unsupported_extensions {
        let warning = format!(
            r#"{{{}"severity":"warning","code":"osdi_unsupported_extension","osdi_version":"{}","descriptor":{},"extension":{},"action":"ignored"}}"#,
            crate::JSON_V1_PREFIX,
            info.version,
            crate::quoted(info.name),
            crate::quoted(extension)
        );
        if !table.osdi_warnings.contains(&warning) {
            table.osdi_warnings.push(warning);
        }
    }
}

/// Inspect trusted libraries using the same receipt checks and loader as a deck.
pub(crate) fn inspect(flags: &super::Flags) -> Result<()> {
    let mut table = Table::for_flags(flags)?;
    let mut seen = BTreeSet::new();
    let mut paths = Vec::new();
    for file in super::required(flags, "--osdi")?.split(',') {
        let path = Path::new(file)
            .canonicalize()
            .map_err(|e| format!("OSDI library {file}: {e}"))?;
        if seen.insert(path.clone()) {
            crate::compile::verify_osdi_digest(&path, false)?;
            paths.push(path);
        }
    }
    let writer = crate::result_output()?;
    let libraries =
        crate::front::ModelRouter::libraries(&paths, &ModelCache::default(), |_, _| {})?;
    table.columns(
        ["library"]
            .into_iter()
            .chain(INFO_COLUMNS[1..].iter().copied())
            .chain(["uses_abstime", "opvar", "units", "description"])
            .map(str::to_owned),
    )?;
    for (path, library) in paths.iter().zip(libraries) {
        for info in library.model_info() {
            warn_extensions(&mut table, info);
            let mut prefix = descriptor_fields(table.json, &path.to_string_lossy(), info);
            write!(prefix, ",{}", info.uses_abstime)?;
            // Keep descriptors with no outputs visible as a single empty row.
            for i in 0..info.opvars.len().max(1) {
                let var = info.opvars.get(i);
                let json = table.json;
                let missing = table.missing();
                table.row_with(|out| {
                    out.push_str(&prefix);
                    for cell in [
                        var.map(|v| v.name.as_str()),
                        var.and_then(|v| v.units.as_deref()),
                        var.and_then(|v| v.description.as_deref()),
                    ] {
                        out.push(',');
                        match cell {
                            Some(value) => text(out, json, value),
                            None => out.push_str(missing),
                        }
                    }
                });
            }
        }
    }
    table.write(writer)
}

pub(super) fn table(
    deck: &LoadedDeck,
    command: &str,
    selected: Option<&str>,
    op_info: bool,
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
    if !op_info && selected.is_none() && matches!(command, "dc" | "op") && deck.save_currents() {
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
    let selected = selected.map(|s| deck.element_name(s)).transpose()?;
    let mut instances = deck
        .elements()
        .iter()
        .filter(|e| osdi_instance(deck, e))
        .enumerate()
        .filter(|(_, e)| selected.is_none_or(|s| e.name.eq_ignore_ascii_case(s)))
        .peekable();
    if instances.peek().is_none() {
        return Err(match selected {
            Some(name) => format!("unknown OSDI instance {name}"),
            None => "no OSDI instances for operating-point table".into(),
        }
        .into());
    }
    let metadata = if op_info { &INFO_COLUMNS[..] } else { &[] };
    let columns = MOS_COLUMNS[..1]
        .iter()
        .chain(metadata)
        .chain(&MOS_COLUMNS[1..]);
    table.columns(axes.chain(columns.copied().map(str::to_owned)))?;
    let c = circuit(deck)?;
    let mut devices = Vec::new();
    for (index, element) in instances {
        let name = deck.display_name(&element.name);
        let info = c
            .osdi_model_info(index)
            .ok_or_else(|| format!("missing OSDI descriptor for {name}"))?;
        warn_extensions(table, info);
        let fields = op_info.then(|| descriptor_fields(table.json, &element.args[0], info));
        devices.push((index, name, fields));
    }
    let emit = |table: &mut Table, c: &Circuit, x: &[f64], coordinates: &str| -> Result<()> {
        for (index, name, fields) in &devices {
            let op = c
                .mos_operating_point(*index, x)
                .map_err(|e| format!("operating point for {name}: {e}"))?;
            mos_row(table, coordinates, name, fields.as_deref(), op);
        }
        Ok(())
    };
    biases(deck, c, specs, sweep, table, emit)
}

fn mos_row(
    table: &mut Table,
    coordinates: &str,
    name: &str,
    metadata: Option<&str>,
    op: MosOperatingPoint,
) {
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
        text(out, json, name);
        if let Some(info) = metadata {
            out.push(',');
            out.push_str(info);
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
            let mut prev_bias = None;
            for value in values {
                let bias = deck.source_bias(&source, value);
                let x = super::counted_dc(&mut c, &mut table.counters, |c| {
                    resistances.operating_point_with_prev_bias(
                        c,
                        0.,
                        previous.as_deref(),
                        Some(bias),
                        prev_bias,
                    )
                })?;
                deck.check_swept_bias(&c, &x)?;
                emit(table, &c, &x, &format!("{value},"))?;
                for m in &mut measures {
                    m.sample(value, |n| zams_solve::voltage(&x, n));
                }
                previous = Some(x);
                prev_bias = Some(bias.1);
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

    fn fixture() -> ModelInfo<'static> {
        ModelInfo {
            name: "mos,\"5\"",
            version: zams_osdi::AbiVersion::V0_5,
            descriptor_size: 400,
            uses_abstime: true,
            opvars: &[],
            unsupported_extensions: &["accept"],
        }
    }

    #[test]
    fn op_info_preserves_escaped_names_signed_zero_and_adjacent_floats() {
        let op = MosOperatingPoint {
            gm: Some(1.0),
            gds: Some(1.0_f64.next_up()),
            vth: None,
            vdsat: None,
            cgg: Some(f64::NAN),
            region: None,
            id: Some(-0.0),
            gm_over_id: None,
        };
        for (json, expected) in [
            (
                false,
                r#"-0,"m1","a\b","mos,""5""","0.5",400,0,1,1.0000000000000002,,,,,-0,"#,
            ),
            (
                true,
                r#"[-0,"m1","a\\b","mos,\"5\"","0.5",400,0,1,1.0000000000000002,null,null,null,null,-0,null]"#,
            ),
        ] {
            let mut table = Table {
                json,
                ..Default::default()
            };
            let fields = descriptor_fields(json, r"a\b", fixture());
            mos_row(&mut table, "-0,", "m1", Some(&fields), op);
            assert_eq!(table.rows, format!("{expected}\n"));
        }
    }

    #[test]
    fn optional_extension_warnings_are_escaped_and_deduplicated() {
        let mut table = Table::default();
        warn_extensions(&mut table, fixture());
        warn_extensions(&mut table, fixture());
        warn_extensions(
            &mut table,
            ModelInfo {
                unsupported_extensions: &[],
                ..fixture()
            },
        );
        assert_eq!(
            table.osdi_warnings,
            [
                r#"{"schema_version":1,"severity":"warning","code":"osdi_unsupported_extension","osdi_version":"0.5","descriptor":"mos,\"5\"","extension":"accept","action":"ignored"}"#
            ]
        );
        assert!(table.rows.is_empty());
    }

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
            mos_row(&mut table, "0.75,", name, None, op);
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
