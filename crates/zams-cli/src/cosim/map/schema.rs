//! One schema walk for the backend pre-scan and full elaboration.
use super::{BTreeMap, Json, Result};
use std::fmt::Write;

const SECTIONS: &[(&str, &[&str])] = &[
    (
        "structure/ports",
        &[
            "host", "a2d", "d2a", "io", "inout", "acmi", "a2d_real", "d2a_real", "io_real",
            "io_udn",
        ],
    ),
    (
        "structure",
        &[
            "auto_connect",
            "instance",
            "portable_udn",
            "sample_ps",
            "timing_max_step_ps",
            "islands",
            "connectmodules",
            "vams",
            "power_rails",
            "domains",
            "rules",
        ],
    ),
    ("structure/captures", &["adc"]),
    ("observe", &["rtl", "probes"]),
    (
        "checks",
        &["setup_hold", "pulse", "non_overlap", "rnm_drift"],
    ),
    (
        "report",
        &["worst", "report_only", "jitter", "adc_spectrum"],
    ),
];

fn section(name: &str) -> &'static str {
    SECTIONS
        .iter()
        .find(|(_, keys)| keys.contains(&name))
        .map_or("structure/settings", |s| s.0)
}

fn canonical(j: &mut Json<'_>, depth: usize) -> Result<String> {
    let d = depth.checked_sub(1).ok_or("JSON nesting too deep")?;
    Ok(match j.rest().as_bytes().first() {
        Some(b'{') => {
            let mut fields = BTreeMap::new();
            j.object(|k, j| {
                fields.insert(crate::quoted(k), canonical(j, d)?);
                Ok(())
            })?;
            format!(
                "{{{}}}",
                fields
                    .into_iter()
                    .map(|(k, v)| format!("{k}:{v}"))
                    .collect::<Vec<_>>()
                    .join(",")
            )
        }
        Some(b'[') => format!("[{}]", j.array(|j| canonical(j, d))?.join(",")),
        Some(b'"') => crate::quoted(&j.string()?),
        Some(b't' | b'f') => j.boolean()?.to_string(),
        Some(b'n') => {
            j.skip_value(1)?;
            "null".into()
        }
        _ => format!("{:016x}", j.finite()?.to_bits()),
    })
}

pub(in crate::cosim) struct Document<'a> {
    pub fields: BTreeMap<String, &'a str>,
    pub structure: String,
    pub observe: String,
}

pub(in crate::cosim) fn parse(text: &str) -> Result<Document<'_>> {
    let mut json = Json::new(text, "connect map");
    let mut version = None;
    let mut roots = BTreeMap::new();
    let mut obsolete = String::new();
    json.object(|key, j| {
        let start = j.rest();
        j.skip_value(32)?;
        let value = &start[..start.len() - j.rest().len()];
        match key {
            "schema_version" => version = Some(value.trim()),
            "structure" | "observe" | "checks" | "report" => {
                roots.insert(key.to_owned(), value);
            }
            _ => {
                let name = if key == "timing_checks" {
                    "setup_hold"
                } else {
                    key
                };
                let dest = format!("/{}/{name}", section(name));
                writeln!(
                    obsolete,
                    "  /{} -> {dest}",
                    key.replace('~', "~0").replace('/', "~1")
                )?;
                if key == "timing_checks" {
                    let mut items = Json::new(value, "timing_checks");
                    let _ = items.array(|j| {
                        j.object(|_, j| {
                            let path = j.pointer();
                            writeln!(obsolete, "  /timing_checks{path} -> {dest}{path}")?;
                            j.skip_value(16)
                        })
                    });
                }
                if key == "adc_spectrum" {
                    for k in ["code", "strobe"] {
                        writeln!(
                            obsolete,
                            "  /adc_spectrum/{k} -> /structure/captures/adc/{k}"
                        )?;
                    }
                }
            }
        }
        Ok(())
    })?;
    if !json.rest().is_empty() {
        return Err("trailing data after connect map".into());
    }
    if version != Some("3") || !obsolete.is_empty() {
        return Err(crate::outcome::input(format!("MAP-SCHEMA-V3: schema_version {} requires MAP v3 (expected integer 3 and nested fields)\n{obsolete}",version.unwrap_or("missing"))));
    }
    let mut doc = Document {
        fields: BTreeMap::new(),
        structure: String::new(),
        observe: "{}".into(),
    };
    for (root, src) in roots {
        let mut j = Json::new(src, "connect map");
        match root.as_str() {
            "structure" => doc.structure = canonical(&mut j, 32)?,
            "observe" => doc.observe = canonical(&mut j, 32)?,
            _ => (),
        }
        collect(&root, &mut Json::new(src, "connect map"), &mut doc.fields)?;
    }
    if doc.structure.is_empty() {
        return Err("MAP-SCHEMA-V3: missing /structure".into());
    }
    Ok(doc)
}

fn collect<'a>(
    parent: &str,
    j: &mut Json<'a>,
    fields: &mut BTreeMap<String, &'a str>,
) -> Result<()> {
    j.object(|k, j| {
        if parent == "structure" && matches!(k, "settings" | "ports" | "captures") {
            return collect(&format!("structure/{k}"), j, fields);
        }
        if section(k) != parent {
            return Err(format!(
                "MAP-SCHEMA-V3: unknown connect field /{parent}/{k}, expected /{}/{k}",
                section(k)
            )
            .into());
        }
        let start = j.rest();
        j.skip_value(30)?;
        fields.insert(k.to_owned(), &start[..start.len() - j.rest().len()]);
        Ok(())
    })
}
