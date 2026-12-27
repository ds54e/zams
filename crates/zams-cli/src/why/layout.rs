//! A paired PEX solve selects each candidate once in isolation. Keep its
//! layout in the invocation until leave-one-out scoring has sorted the rows.
//! Use the whole escaped name array as the key, including differential pairs.
use crate::{machine, outcome, quoted, quoted_list, rc::WireMap, Result};
use std::io::Write;

pub(crate) fn pex_layout(map: &WireMap, names: &[String]) {
    if !outcome::active() {
        return;
    }
    let location = map.net_location(names);
    let group = format!("[{}]", quoted_list(names));
    if outcome::json() {
        let layer = location.layer.map_or_else(|| "null".into(), quoted);
        outcome::field(
            &format!("pex{group}"),
            format!(r#"{},"layer":{layer}"#, location.fields()),
        );
    } else if let Some(text) = location.text() {
        // Preserve the standalone JSON document on stdout.
        let _ = writeln!(std::io::stderr(), "PEX {group} {text}");
    }
}

pub(super) fn run(args: impl Iterator<Item = String>) -> Result<()> {
    let result = crate::analysis::pex::run(args);
    if !outcome::json() {
        return result;
    }
    let mut report = outcome::report();
    let locations = report
        .fields
        .extract_if(.., |k, _| k.starts_with("pex["))
        .collect::<std::collections::BTreeMap<_, _>>();
    result?;
    if locations.is_empty() {
        return Ok(());
    }
    let body = std::mem::take(&mut report.body);
    let mut fields = machine::object(std::str::from_utf8(&body)?)?;
    let mut rows = Vec::new();
    for row in machine::array(fields.remove("nets").ok_or("missing PEX nets")?)? {
        let names = machine::object(row)?["nets"];
        let location = locations
            .get(&format!("pex{names}"))
            .ok_or("missing PEX group")?;
        let prefix = row.strip_suffix('}').ok_or("invalid PEX row")?;
        rows.push(format!("{prefix},{location}}}"));
    }
    report
        .fields
        .extend(fields.into_iter().map(|(k, v)| (k, v.to_owned())));
    report
        .fields
        .insert("nets".into(), format!("[{}]", rows.join(",")));
    Ok(())
}
