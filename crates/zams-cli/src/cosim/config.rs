//! Validate instance IE cards after explicit and inferred pins have their scopes.
use super::{Config, Map, Result, Source};
use std::collections::BTreeMap;

pub(super) fn check_ie_scopes(map: &Map, config: &Config) -> Result<()> {
    // The wildcard is stored separately as default_ie. Keep the original
    // spelling of each explicit card for diagnostics.
    let mut unmatched: BTreeMap<_, _> = config
        .ie_cards
        .keys()
        .map(|name| (config.relative_scope(name), name))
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
        // The design root supplies defaults to every scoped pin.
        unmatched.remove("");
        let relative = config.relative_scope(scope);
        for path in std::iter::successors(Some(relative), |p| p.rsplit_once('.').map(|x| x.0)) {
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::front::views;

    #[test]
    fn design_root_and_relative_card_reach_qualified_pins() -> Result<()> {
        let config = views::parse("config c; design work.chip; default liblist spice; endconfig")?
            .with_embedded("amsd { ie scope=chip rhi=80; ie scope=X1 rhi=1000 }")?;
        let check = |instance: &str| {
            let src = r#"{"schema_version":3,"structure":{"ports":{"a2d":[
                {"port":"sense","node":"n","instance":"X1"}
            ]}}}"#;
            let map = Map::parse(&src.replace("X1", instance))?;
            check_ie_scopes(&map, &config)
        };
        check("X1.pad")?;
        check("chip.X1.pad")?;
        for instance in ["chip2.X1", "chip.chip.X1"] {
            let err = check(instance).unwrap_err().to_string();
            assert!(
                err.contains(r#"IE card "X1" matches no boundary pins"#),
                "{err}"
            );
        }
        Ok(())
    }
}
