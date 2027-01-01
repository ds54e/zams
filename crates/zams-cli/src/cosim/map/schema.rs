//! One schema walk for the backend pre-scan and full elaboration.
use super::{BTreeMap, Json, Result};
use std::fmt::Write;
use zams_cli::map_v4::{REASON_MAP_SCHEMA_TOO_NEW, REASON_MAP_UNKNOWN_KEY};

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
            "snapshots",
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
    (
        "power_domains",
        &[
            "rail",
            "isolation",
            "hysteresis_v",
            "hysteresis_i",
            "four_state",
        ],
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
    pub bindings: crate::cosim::project::InputPolicy,
    pub structure: String,
    pub observe: String,
}

pub(in crate::cosim) fn parse(text: &str) -> Result<Document<'_>> {
    let mut json = Json::new(text, "connect map");
    let mut version = None;
    let mut roots = BTreeMap::new();
    let mut power_domains = None;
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
            "power_domains" => power_domains = Some(value),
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
    let v4 = version == Some("4");
    if v4 && !obsolete.is_empty() {
        return Err(crate::outcome::input(format!(
            "{REASON_MAP_UNKNOWN_KEY}: MAP v4 requires nested fields\n{obsolete}"
        )));
    }
    if !v4 && (version != Some("3") || !obsolete.is_empty()) {
        return Err(crate::outcome::input(format!("MAP-SCHEMA-V3: schema_version {} requires MAP v3 (expected integer 3, or 4 for snapshots and power_domains, and nested fields)\n{obsolete}",version.unwrap_or("missing"))));
    }
    if !v4 && power_domains.is_some() {
        return Err(too_new("/power_domains"));
    }
    let mut doc = Document {
        fields: BTreeMap::new(),
        bindings: Default::default(),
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
        collect(v4, &root, &mut Json::new(src, "connect map"), &mut doc)?;
    }
    if doc.structure.is_empty() {
        return Err(format!("MAP-SCHEMA-V{}: missing /structure", version.unwrap_or("3")).into());
    }
    if !v4 && doc.fields.contains_key("snapshots") {
        return Err(too_new("/structure/snapshots"));
    }
    if let Some(value) = power_domains {
        // Declared rails join the binding, so they belong to its identity.
        // Maps without the section keep the same digest in v3 and v4.
        doc.structure.push_str("\0power_domains=");
        doc.structure
            .push_str(&canonical(&mut Json::new(value, "connect map"), 32)?);
        doc.fields.insert("power_domains".into(), value);
    }
    Ok(doc)
}

fn too_new(path: &str) -> Box<dyn std::error::Error> {
    crate::outcome::input(format!(
        "{REASON_MAP_SCHEMA_TOO_NEW}: {path} requires schema_version 4"
    ))
}

fn collect<'a>(v4: bool, parent: &str, j: &mut Json<'a>, doc: &mut Document<'a>) -> Result<()> {
    j.object(|k, j| {
        // The binding policy is a typed object with port names as keys.
        // Keep it separate from the flattened electrical settings.
        if parent == "structure" && k == "bindings" {
            doc.bindings = crate::cosim::project::InputPolicy::parse(j)?;
            return Ok(());
        }
        if parent == "structure" && matches!(k, "settings" | "ports" | "captures") {
            return collect(v4, &format!("structure/{k}"), j, doc);
        }
        // Only the version-checked root declaration may enter the flat field map.
        if k == "power_domains" {
            let path = format!("/{parent}/{k}");
            if !v4 {
                return Err(too_new(&path));
            }
            return Err(crate::outcome::input(format!(
                "{REASON_MAP_UNKNOWN_KEY}: misplaced {path}, expected /power_domains"
            )));
        }
        if section(k) != parent {
            let code = if v4 {
                REASON_MAP_UNKNOWN_KEY
            } else {
                "MAP-SCHEMA-V3"
            };
            return Err(format!(
                "{code}: unknown connect field /{parent}/{k}, expected /{}/{k}",
                section(k)
            )
            .into());
        }
        let start = j.rest();
        j.skip_value(30)?;
        doc.fields
            .insert(k.to_owned(), &start[..start.len() - j.rest().len()]);
        Ok(())
    })
}
