//! Validate instance IE cards after explicit and inferred pins have their scopes.
use super::{Config, Map, Result, Source};
use std::collections::BTreeMap;

// JSON and amsd accept both design-qualified and relative instance paths.
// The design root itself supplies defaults to every scoped pin.
fn relative(path: &str) -> &str {
    if path == "top" {
        ""
    } else {
        path.strip_prefix("top.").unwrap_or(path)
    }
}

pub(super) fn check_ie_scopes(map: &Map, config: &Config) -> Result<()> {
    // The wildcard is stored separately as default_ie. Keep the original
    // spelling of each explicit card for diagnostics.
    let mut unmatched: BTreeMap<_, _> = config
        .ie_cards
        .keys()
        .map(|name| (relative(name), name))
        .collect();
    let logic = map.d2a.iter().chain(&map.a2d).filter_map(|p| p.instance());
    // Inferred real voltage drivers can also inherit their resistance.
    let real = map
        .d2a_real
        .iter()
        .filter(|p| matches!(p.source, Source::Voltage { .. }))
        .filter_map(|p| p.instance.as_deref());
    for scope in logic.chain(real) {
        if unmatched.is_empty() {
            return Ok(());
        }
        unmatched.remove("");
        for path in
            std::iter::successors(Some(relative(scope)), |p| p.rsplit_once('.').map(|x| x.0))
        {
            unmatched.remove(path);
        }
    }
    if let Some(name) = unmatched.values().next() {
        return Err(format!(
            "instance IE card {name:?} matches no boundary pins. Set structure.instance or the pin's instance"
        )
        .into());
    }
    Ok(())
}
