//! Bind the MAP v4 sections to the transient engine.
//!
//! A snapshot becomes one FIND ... AT measurement per probe. A power domain
//! declares a live supply rail, which must exist and cannot be driven by the
//! DUT. Settings without an implementation are errors, never ignored.
use super::{Json, Map, Result, Snapshot};
use crate::{
    cosim::{islands, NodeProbe},
    measure::Measure,
};
use std::collections::{BTreeSet, HashSet};
use zams_cli::map_v4::{
    self, Capabilities, MapV4, SnapshotPoint, StructureV4, REASON_BACKEND_UNSUPPORTED,
    REASON_MAP_INVALID,
};

const CAPABILITIES: Capabilities = Capabilities {
    snapshots: true,
    four_state_power: false,
};

// A failed reader keeps the pointer of the offending value.
fn read<T>(
    j: &mut Json<'_>,
    root: &str,
    parse: impl FnOnce(&mut Json<'_>) -> Result<T>,
) -> Result<T> {
    parse(j).map_err(|e| {
        let path = j.pointer();
        if let Some(reason) = e.downcast_ref::<map_v4::ParseError>() {
            return crate::outcome::input(format!("{reason}: {root}{path}"));
        }
        invalid(format!("{root}{}: {e}", path.trim_end_matches('/')))
    })
}

fn invalid(message: String) -> Box<dyn std::error::Error> {
    crate::outcome::input(format!("{REASON_MAP_INVALID}: {message}"))
}

pub(super) fn snapshots(j: &mut Json<'_>) -> Result<Vec<SnapshotPoint>> {
    let points = read(j, "/structure/snapshots", map_v4::parse_snapshots)?;
    for (i, point) in points.iter().enumerate() {
        if point.t < 0. {
            return Err(invalid(format!(
                "/structure/snapshots/{i}/t: expected nonnegative seconds"
            )));
        }
    }
    Ok(points)
}

pub(super) fn power_domains(j: &mut Json<'_>) -> Result<Vec<String>> {
    let power_domains = read(j, "/power_domains", map_v4::parse_power_domains)?;
    let map = MapV4 {
        schema_version: 4,
        structure: StructureV4::default(),
        power_domains,
    };
    if let Some(reason) = map_v4::check_backend_capabilities(&map, &CAPABILITIES) {
        return Err(crate::outcome::input(format!(
            "{reason}: /power_domains: cosim has no four_state supply model"
        )));
    }
    let mut seen = BTreeSet::new();
    let mut rails = Vec::new();
    for (i, domain) in map.power_domains.into_iter().enumerate() {
        for (field, used) in [
            ("isolation", domain.isolation.is_some()),
            ("hysteresis_v", domain.hysteresis_v != 0.),
            ("hysteresis_i", domain.hysteresis_i != 0.),
        ] {
            if used {
                return Err(crate::outcome::input(format!(
                    "{REASON_BACKEND_UNSUPPORTED}: /power_domains/{i}/{field}: cosim cannot simulate this setting"
                )));
            }
        }
        if !seen.insert(domain.rail.to_ascii_lowercase()) {
            return Err(invalid(format!(
                "/power_domains/{i}/rail: duplicate rail {:?}",
                domain.rail
            )));
        }
        rails.push(domain.rail);
    }
    Ok(rails)
}

impl Map {
    pub(super) fn add_snapshot_measures(
        &self,
        decks: &mut [(String, crate::cosim::LoadedDeck)],
    ) -> Result<Vec<Snapshot>> {
        let mut snapshots = Vec::new();
        if self.snapshots.is_empty() {
            return Ok(snapshots);
        }
        // Typed drivers can add nodes, so probe the same netlist as the run.
        let nodes = decks
            .iter()
            .map(|(name, deck)| {
                deck.node_probe(name, |name, builder| {
                    self.bind_drivers(name, builder, 0).map(drop)
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let mut columns: Vec<HashSet<_>> = decks
            .iter()
            .map(|(_, deck)| {
                deck.measures
                    .iter()
                    .filter(|m| m.analysis == "tran")
                    .map(|m| m.name.to_ascii_lowercase())
                    .collect()
            })
            .collect();
        let mut next: Vec<_> = decks
            .iter()
            .map(|(_, deck)| {
                deck.measures
                    .iter()
                    .filter(|m| m.analysis == "tran")
                    .count()
            })
            .collect();
        let stop = decks.iter().find_map(|(_, deck)| deck.tran).map(|t| t.1);
        for (i, point) in self.snapshots.iter().enumerate() {
            if let Some(stop) = stop.filter(|&stop| point.t > stop) {
                return Err(invalid(format!(
                    "/structure/snapshots/{i}/t: {:e} s is after the transient stop {stop:e} s",
                    point.t
                )));
            }
            for (k, label) in point.probes.iter().enumerate() {
                let (owner, measure) = snapshot(decks, &nodes, point.t, label)
                    .map_err(|e| invalid(format!("/structure/snapshots/{i}/probes/{k}: {e}")))?;
                if !columns[owner].insert(measure.name.to_ascii_lowercase()) {
                    return Err(invalid(format!(
                        "/structure/snapshots/{i}/probes/{k}: duplicate column {:?}",
                        measure.name
                    )));
                }
                if !self.power_domains.is_empty() {
                    snapshots.push(Snapshot {
                        group: owner,
                        reading: next[owner],
                        time_s: point.t,
                    });
                    next[owner] += 1;
                }
                decks[owner].1.measures.push(measure);
            }
        }
        Ok(snapshots)
    }
}

fn snapshot(
    decks: &[(String, crate::cosim::LoadedDeck)],
    nodes: &[NodeProbe],
    t: f64,
    label: &str,
) -> Result<(usize, Measure)> {
    let (p, n) = crate::deck::voltage_terminals(label)?;
    let resolve = |name, context| {
        let names = decks.iter().map(|(name, _)| name.as_str());
        let (i, name) = islands::address(names, name, context, |i, name| nodes[i](name))?;
        if !nodes[i](name)? {
            return Err(format!("unknown analog node {name:?} in island {:?}", decks[i].0).into());
        }
        Ok::<_, Box<dyn std::error::Error>>((i, name))
    };
    let (owner, p) = resolve(p, None)?;
    let n = n.map(|n| resolve(n, Some(owner))).transpose()?;
    if n.is_some_and(|(other, _)| other != owner) {
        return Err("differential probe crosses islands".into());
    }
    let deck = &decks[owner].1;
    let positive = deck.node_name(p)?;
    let negative = n.map(|(_, n)| deck.node_name(n)).transpose()?;
    // Bind fixed operands so node names never pass through the card grammar.
    let (card, column) = match n {
        Some((_, n)) => (
            "tran snapshot find v(p,n) at t",
            format!("v({p},{n})@{t:e}"),
        ),
        None => ("tran snapshot find v(p) at t", format!("v({p})@{t:e}")),
    };
    let mut measure = Measure::parse(
        card,
        |name| match negative.filter(|_| name == "n") {
            Some(n) => n.to_owned(),
            None => positive.to_owned(),
        },
        str::to_owned,
        |_| Ok(t),
    )?;
    measure.name = column;
    Ok((owner, measure))
}

#[cfg(test)]
mod tests {
    use super::*;

    const PORTS: &str = r#""ports":{"a2d":[{"port":"a","node":"a"}]}"#;

    fn map(version: u32, structure: &str, roots: &str) -> Result<Map> {
        Map::parse(&format!(
            r#"{{"schema_version":{version},"structure":{{{PORTS}{structure}}}{roots}}}"#
        ))
    }

    fn error(version: u32, structure: &str, roots: &str) -> String {
        let error = map(version, structure, roots).err();
        error.expect("accepted an invalid map").to_string()
    }

    #[test]
    fn v4_extends_v3_without_changing_shared_bindings() -> Result<()> {
        let old = map(3, "", "")?;
        let new = map(4, "", "")?;
        assert_eq!(old.structure_sha256, new.structure_sha256);
        assert_eq!(old.declared_rails, new.declared_rails);
        let snap = map(
            4,
            r#","snapshots":[{"t":0,"probes":["a"]},{"t":2e-12,"probes":["V(a,b)","b"]}]"#,
            r#","observe":{"probes":["a"]},"report":{"worst":1}"#,
        )?;
        assert_eq!(snap.snapshots.len(), 2);
        assert_eq!(snap.snapshots[1].probes, ["V(a,b)", "b"]);
        assert_ne!(snap.structure_sha256, new.structure_sha256);
        let rail = map(4, "", r#","power_domains":[{"rail":"vdd"}]"#)?;
        assert!(rail.declared_rails.contains(&[Some("vdd".into()), None]));
        assert_ne!(rail.structure_sha256, new.structure_sha256);
        Ok(())
    }

    #[test]
    fn older_schemas_reject_v4_sections() {
        for (structure, roots, path) in [
            (r#","snapshots":[]"#, "", "/structure/snapshots"),
            ("", r#","power_domains":[]"#, "/power_domains"),
        ] {
            let e = error(3, structure, roots);
            assert!(e.contains("MAP_SCHEMA_TOO_NEW") && e.contains(path), "{e}");
        }
        for version in [1, 2, 5] {
            assert!(error(version, "", "").contains("MAP-SCHEMA-V3"));
        }
    }

    #[test]
    fn v3_settings_cannot_bypass_the_power_domains_gate() {
        let e = error(3, r#","settings":{"power_domains":[{"rail":"vdd"}]}"#, "");
        assert!(
            e.contains("MAP_SCHEMA_TOO_NEW") && e.contains("/structure/settings/power_domains"),
            "{e}"
        );
    }

    #[test]
    fn v4_root_cannot_overwrite_nested_power_domains() {
        for parent in [
            "structure",
            "structure/settings",
            "structure/ports",
            "structure/captures",
            "observe",
            "checks",
            "report",
        ] {
            let nested = parent.split('/').rev().fold(
                r#""power_domains":[{"rail":"lost"}]"#.to_owned(),
                |body, key| format!(r#""{key}":{{{body}}}"#),
            );
            for root in ["", r#","power_domains":[{"rail":"vdd"}]"#] {
                let src = format!(r#"{{"schema_version":4,{nested}{root}}}"#);
                let e = Map::parse(&src)
                    .err()
                    .expect("accepted nested power_domains")
                    .to_string();
                assert!(
                    e.contains("MAP_UNKNOWN_KEY")
                        && e.contains(&format!("/{parent}/power_domains")),
                    "{e}"
                );
            }
        }
    }

    #[test]
    fn invalid_v4_sections_name_the_reason_and_location() {
        for (structure, roots, reason, path) in [
            (
                r#","snapshots":[{"t":1,"probes":["a"],"ghost":1}]"#,
                "",
                "MAP_UNKNOWN_KEY",
                "/structure/snapshots/0/ghost",
            ),
            (
                "",
                r#","power_domains":[{"rail":"vdd","ghost":1}]"#,
                "MAP_UNKNOWN_KEY",
                "/power_domains/0/ghost",
            ),
            ("", r#","ghost":1"#, "MAP_UNKNOWN_KEY", "/ghost"),
            (r#","ghost":1"#, "", "MAP_UNKNOWN_KEY", "/structure/ghost"),
            (
                r#","snapshots":[{"t":-1,"probes":["a"]}]"#,
                "",
                "MAP_INVALID",
                "/structure/snapshots/0/t",
            ),
            (
                r#","snapshots":[{"t":1,"probes":[]}]"#,
                "",
                "MAP_INVALID",
                "/structure/snapshots/0",
            ),
            (
                r#","snapshots":[{"t":1,"probes":["a"]},{"t":1,"probes":["a"]}]"#,
                "",
                "MAP_INVALID",
                "strictly increasing",
            ),
            (
                "",
                r#","power_domains":[{"rail":"1x"}]"#,
                "MAP_INVALID",
                "/power_domains/0",
            ),
            (
                "",
                r#","power_domains":[{"rail":"v"},{"rail":"V"}]"#,
                "MAP_INVALID",
                "/power_domains/1/rail",
            ),
            (
                "",
                r#","power_domains":[{"rail":"v","four_state":true}]"#,
                "BACKEND_LACKS_4STATE_POWER",
                "/power_domains",
            ),
            (
                "",
                r#","power_domains":[{"rail":"v","isolation":"iso"}]"#,
                "BACKEND_UNSUPPORTED",
                "/power_domains/0/isolation",
            ),
            (
                "",
                r#","power_domains":[{"rail":"v","hysteresis_v":0.1}]"#,
                "BACKEND_UNSUPPORTED",
                "/power_domains/0/hysteresis_v",
            ),
        ] {
            let e = error(4, structure, roots);
            assert!(
                e.contains(reason) && e.contains(path),
                "{reason} {path}: {e}"
            );
        }
    }
}
